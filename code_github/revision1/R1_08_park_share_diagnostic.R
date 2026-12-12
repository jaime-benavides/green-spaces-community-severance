rm(list = ls())

# R1_08_park_share_diagnostic.R
# Purpose: (1) Tract park share (% of tract area covered by qualifying PAD-US AR
#          polygons) and presence of any qualifying polygon, modeled on CSI per
#          city with the primary-model structure, retaining zero-share tracts. (2) Cross-check of the
#          presence indicator against eligibility for the neighboring-home (NH)
#          analysis.
# Input:   PAD-US AR polygons larger than 400 m^2 saved by R1_rerun_06 (the same
#          polygons that define NH eligibility; not re-selected here);
#          generated tract geometries krieger_ice_{la,nyc}.rds (as in 08b1).

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))
library(sf)

crs_proj <- 2163   # CRS of the saved polygons (as in 03 and R1_rerun_06)
padus_big <- readRDS(paste0(r1.generated.folder, "padus_ar_min400m2_study_area.rds"))
stopifnot(sf::st_crs(padus_big) == sf::st_crs(crs_proj))

# ---- Tract park share from the saved PAD-US AR polygons --------------------
# Recomputed on every run; the saved .rds is an output, never read back
park_cache <- paste0(r1.generated.folder, "R1_08_tract_park_share.rds")
ov_all <- lapply(c(LA = "la", NYC = "nyc"), function(ct) {
  tr <- readRDS(paste0(generated.data.folder, "krieger_ice_", ct, ".rds")) |>
    sf::st_transform(crs_proj) |> sf::st_make_valid()
  tr <- tr |> dplyr::transmute(
    GEOID11 = stringr::str_pad(as.character(GEOID), 11, "left", "0"))
  tr$tract_area_m2 <- as.numeric(sf::st_area(tr))
  # Saved polygons near this city's tracts; geometry repaired for the union only
  pad <- padus_big[lengths(sf::st_intersects(
    padus_big, sf::st_as_sfc(sf::st_bbox(tr)))) > 0, ] |> sf::st_make_valid()
  u <- sf::st_union(pad)
  tr$overlap_m2 <- vapply(seq_len(nrow(tr)), function(i) {
    x <- suppressWarnings(sf::st_intersection(tr[i, ], u))
    if (nrow(x) == 0) 0 else sum(as.numeric(sf::st_area(x)))
  }, numeric(1))
  sf::st_drop_geometry(tr)
})
park <- dplyr::bind_rows(ov_all) |>
  dplyr::mutate(pc_park = 100 * overlap_m2 / tract_area_m2,
                park_present = as.integer(pc_park > 0)) |>
  dplyr::select(GEOID11, pc_park, park_present)
saveRDS(park, park_cache)
stopifnot(!anyDuplicated(park$GEOID11))

# ---- Analytic sample (NDVI/distance data, complete covariates) --------------
dm <- r1_analytic("distance") |> dplyr::left_join(park, by = "GEOID11")
stopifnot("pc_park" %in% names(dm), !anyNA(dm$pc_park))

# ---- Models: same structure as the primary NDVI model ------------------------
# Park share (%) uses the manuscript NDVI fitter (Gaussian, identity; s(CSI) +
# s(neighborhood, bs = "re") + perc.black + perc.hisp + perc.pov + pop_dens +
# building_density; REML) with the outcome column replaced. Park presence uses
# the same right-hand side with a binomial-logit family. Contrasts are Q75 vs Q25
# of CSI, fitted on the full CSI range (primary sample).
presence_formula <- stats::as.formula(paste(
  "park_present ~ s(community_severance_index, fx = FALSE) +",
  "s(neighborhood, bs = 're') +", paste(ADJ_COVARS, collapse = " + ")))

desc <- list(); rows <- list()
for (ct in CITIES) {
  dc <- dm |> dplyr::filter(city == ct)
  desc[[length(desc) + 1]] <- tibble(
    city = ct, n = nrow(dc), n_zero_park_share = sum(dc$pc_park == 0),
    pct_zero_park_share = 100 * mean(dc$pc_park == 0),
    median_pc_park = median(dc$pc_park),
    median_pc_park_positive = median(dc$pc_park[dc$pc_park > 0]))
  {
    d <- as.data.frame(dc)
    q <- unname(quantile(d$community_severance_index, c(0.25, 0.75)))
    for (spec in c("park_share_all_tracts", "park_share_positive_only",
                   "park_presence")) {
      if (spec == "park_presence") {
        m <- mgcv::gam(presence_formula, family = binomial(link = "logit"),
                       data = d, method = "REML")
        dd <- d
        res <- r1_csi_contrast(m, r1_template(m, dd, "distance"), q[2], q[1])
      } else {
        dd <- if (spec == "park_share_positive_only") d[d$pc_park > 0, ] else d
        dd$NDVI <- dd$pc_park
        m <- model_gam_mixed_ndvi(dd, family_type = "linear")
        qq <- unname(quantile(dd$community_severance_index, c(0.25, 0.75)))
        res <- r1_csi_contrast(m, r1_template(m, dd, "ndvi"), qq[2], qq[1])
      }
      if (spec == "park_presence") qq <- q
      sm <- r1_smooth_stats(m)
      rows[[length(rows) + 1]] <- dplyr::bind_cols(
        tibble(city = ct, outcome = spec, n = nrow(dd),
               n_outcome_positive = sum(dd$pc_park > 0)),
        res, tibble(csi_q25 = qq[1], csi_q75 = qq[2],   # quartiles used by this contrast
                    smooth_edf = sm$edf, smooth_p = sm$p_value))
    }
  }
}

# ---- Cross-check: presence vs NH eligibility (all tracts) -------------------
nh <- readRDS(paste0(r1.generated.folder,
                     "data_models_neighbor_visits_annual_average_", NH_PERIOD, ".rds"))
nh$GEOID11 <- stringr::str_pad(as.character(nh$GEOID), 11, "left", "0")
chk <- nh |> sf::st_drop_geometry() |>
  dplyr::mutate(nh_eligible = !is.na(neighbor_visit_count_annual_avg)) |>
  dplyr::select(GEOID11, city, nh_eligible) |>
  dplyr::left_join(park, by = "GEOID11") |>
  dplyr::group_by(city, nh_eligible) |>
  dplyr::summarise(n = dplyr::n(), n_zero_park_share = sum(pc_park == 0),
                   n_park_present = sum(park_present),
                   pct_park_present = 100 * mean(park_present), .groups = "drop")

r1_write_csv(dplyr::bind_rows(desc), "R1_08_park_share_descriptives.csv")
r1_write_csv(dplyr::bind_rows(rows), "R1_08_park_vs_csi_models.csv")
r1_write_csv(chk, "R1_08_park_presence_vs_nh_eligibility.csv")
print(as.data.frame(dplyr::bind_rows(desc)))
print(as.data.frame(dplyr::bind_rows(rows)))
print(as.data.frame(chk))
