rm(list = ls())

# R1_10_dag_adjustment_sets.R
# Purpose: Hypothesized DAG for CSI and the three green-space outcomes (Supplementary Figure S#).
#          The DAG encodes assumed relationships, not relationships established by the cross-sectional
#          analysis. Reports the minimal adjustment sets and whether the measured covariates
#          (percent Black/Hispanic, poverty, population density, building density) satisfy the
#          backdoor criterion. Figure: output/revision1/R1_10_dag.{pdf,png} and DAGitty code
#          output/revision1/R1_10_dag.dagitty, both from the same dagify() object.
#          Sensitivity: 2019 parcel functional land-use entropy (K = 5; LA SCAG 2019 ALU, NYC PLUTO
#          19v2; open space, transportation/utilities and parking excluded); mix is a descendant of CSI in the DAG.
#          Writes Supplementary Table S9 (supp_table_landuse.tex).

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))
library(dagitty)
library(ggdag)
library(ggplot2)

# =============================================================================
# DAG
# =============================================================================
# RaceEthnicity stands for both percent Black and percent Hispanic, which are entered separately.
# Planning-area/UHF random intercepts represent area clustering, not measured or unmeasured confounders.
# A. Historical development and historical land use/planning: possible common causes of CSI and
#    the outcomes (unmeasured).
# B. Contemporary functional land-use mix (unmeasured in the primary models): hypothesized mediator
#    of CSI for all three outcomes: NH (co-located non-park uses in destination CBGs attract stops),
#    NDVI (node C) and distance (mix of built uses competes with, or accompanies, public green space).
# C. NDVI: physical land cover (developed surfaces displace vegetation) is not drawn as a node.
#    Its causes act on NDVI directly: historical development, historical land use, functional
#    mix and CSI (road surfaces) -> NDVI.
# D. Population and building density: shaped by historical land use/zoning as well as historical
#    development; they support contemporary non-residential uses (density -> functional mix).
#    Assumed absent: functional mix -> density (density mostly reflects older building stock); with
#    that arrow, density would be a descendant of CSI and its adjustment would block part of the effect.
covs <- ~ HistoricalLandUse + RaceEthnicity + Poverty + PopulationDensity + BuildingDensity
g <- ggdag::dagify(
  RaceEthnicity         ~ HistoricalDevelopment,
  Poverty               ~ HistoricalDevelopment,
  PopulationDensity     ~ HistoricalDevelopment + HistoricalLandUse,
  BuildingDensity       ~ HistoricalDevelopment + HistoricalLandUse,
  HistoricalLandUse     ~ HistoricalDevelopment,
  CSI                   ~ HistoricalDevelopment + HistoricalLandUse + RaceEthnicity + Poverty +
                          PopulationDensity + BuildingDensity,
  FunctionalLandUseMix  ~ CSI + HistoricalLandUse + PopulationDensity + BuildingDensity,
  NeighboringHomeVisits ~ CSI + HistoricalLandUse + FunctionalLandUseMix + RaceEthnicity + Poverty +
                          PopulationDensity + BuildingDensity,
  NDVI                  ~ CSI + HistoricalDevelopment + HistoricalLandUse + FunctionalLandUseMix +
                          RaceEthnicity + Poverty + PopulationDensity + BuildingDensity,
  DistanceToGreenSpace  ~ CSI + HistoricalLandUse + FunctionalLandUseMix + RaceEthnicity + Poverty +
                          PopulationDensity + BuildingDensity,
  exposure = "CSI",
  outcome  = "NeighboringHomeVisits",
  latent   = c("HistoricalDevelopment", "HistoricalLandUse", "FunctionalLandUseMix"),
  labels   = c(
    HistoricalDevelopment = "Historical urban\ndevelopment*",
    HistoricalLandUse     = "Historical land use,\nplanning and park siting*",
    FunctionalLandUseMix  = "Contemporary functional\nland-use mix\u2020",
    RaceEthnicity         = "Racial/ethnic\ncomposition",
    Poverty               = "Neighborhood\npoverty",
    PopulationDensity     = "Population\ndensity",
    BuildingDensity       = "Building\ndensity",
    CSI                   = "Community Severance\nIndex (CSI)",
    NeighboringHomeVisits = "Neighboring-home visits\nto park-intersecting CBGs",
    NDVI                  = "NDVI\n(all vegetation)",
    DistanceToGreenSpace  = "Distance to nearest\npublic green space"),
  coords = list(
    x = c(HistoricalDevelopment = 0, HistoricalLandUse = 0,
          BuildingDensity = 1, RaceEthnicity = 1, Poverty = 1, PopulationDensity = 1,
          CSI = 2, FunctionalLandUseMix = 3,
          DistanceToGreenSpace = 4, NDVI = 4, NeighboringHomeVisits = 4),
    y = c(HistoricalDevelopment = 3.5, HistoricalLandUse = 0.5,
          BuildingDensity = 5, RaceEthnicity = 3, Poverty = 1, PopulationDensity = -1,
          CSI = 2, FunctionalLandUseMix = -2.5,
          DistanceToGreenSpace = 4.5, NDVI = 2, NeighboringHomeVisits = -1)))

observed_adjustment <- c("RaceEthnicity", "Poverty", "PopulationDensity", "BuildingDensity")
stopifnot(!any(observed_adjustment %in% dagitty::descendants(g, "CSI")))
outcomes <- c("NeighboringHomeVisits", "NDVI", "DistanceToGreenSpace")
fmt_sets <- function(sets) if (length(sets)) paste(vapply(sets, paste, "", collapse = " + "), collapse = " | ") else "none"
g_all_observed <- g; dagitty::latents(g_all_observed) <- character(0)

res <- lapply(outcomes, function(o) {
  sets <- dagitty::adjustmentSets(g, exposure = "CSI", outcome = o, effect = "total", type = "minimal")
  tibble::tibble(
    outcome = o,
    n_minimal_sets = length(sets),
    minimal_sets = if (length(sets)) fmt_sets(sets) else "none (unmeasured common causes)",
    measured_set_valid = dagitty::isAdjustmentSet(g, Z = observed_adjustment, exposure = "CSI", outcome = o),
    functional_mix_on_csi_path = "FunctionalLandUseMix" %in% dagitty::ancestors(g, o),
    minimal_sets_if_all_nodes_measured = fmt_sets(dagitty::adjustmentSets(
      g_all_observed, exposure = "CSI", outcome = o, effect = "total", type = "minimal")))
})
res <- dplyr::bind_rows(res)
print(as.data.frame(res))
r1_write_csv(res, "R1_10_dag_adjustment_sets.csv")

# Edge list and DAGitty code, both from g; the code is re-parsed and must give the same DAG
edges_g <- as.data.frame(dagitty::edges(g))[, c("v", "w", "e")]
r1_write_csv(edges_g, "R1_10_dag_edges.csv")
dag_code_path <- paste0(r1.output.folder, "R1_10_dag.dagitty")
writeLines(as.character(g), dag_code_path)
g_back <- dagitty::dagitty(paste(readLines(dag_code_path), collapse = "\n"))
ekey <- function(e) sort(paste(e$v, e$w, e$e))
stopifnot(identical(ekey(as.data.frame(dagitty::edges(g_back))), ekey(edges_g)),
          setequal(names(g_back), names(g)), setequal(dagitty::latents(g_back), dagitty::latents(g)),
          identical(dagitty::exposures(g_back), "CSI"))
message("Saved: ", dag_code_path)

# Figure: drawn from the same DAG object (unmeasured nodes dashed, sensitivity-only node dotted, CSI -> outcome edges highlighted)
UNM <- "Unmeasured"; SENS <- "Sensitivity analysis"
role <- c(HistoricalDevelopment = UNM, HistoricalLandUse = UNM, FunctionalLandUseMix = SENS,
          RaceEthnicity = "Measured covariate", Poverty = "Measured covariate",
          PopulationDensity = "Measured covariate", BuildingDensity = "Measured covariate",
          CSI = "Exposure", NeighboringHomeVisits = "Outcome", NDVI = "Outcome",
          DistanceToGreenSpace = "Outcome")
stopifnot(setequal(names(role), names(g)))
td <- ggdag::tidy_dagitty(g)
td$data$role     <- role[td$data$name]
td$data$csi_path <- td$data$name == "CSI" & td$data$to %in% c("NeighboringHomeVisits", "NDVI", "DistanceToGreenSpace")
stopifnot(sum(td$data$csi_path) == 3)
# The drawn edges are the edges of g
drawn <- td$data[!is.na(td$data$to), ]
stopifnot(identical(sort(paste(drawn$name, drawn$to)), sort(paste(edges_g$v, edges_g$w))))
nodes <- dplyr::distinct(td$data, name, x, y, label, role)
fills <- c(setNames(c("#FDF1E3", "#EFE6F6"), c(UNM, SENS)), "Measured covariate" = "#EEF1F5",
           "Exposure" = "#DCE5F7", "Outcome" = "#E8F3EA")
lines <- c(setNames(c("dashed", "dotted"), c(UNM, SENS)), "Measured covariate" = "solid", "Exposure" = "solid", "Outcome" = "solid")

p <- ggplot(td$data, aes(x = x, y = y, xend = xend, yend = yend)) +
  ggdag::geom_dag_edges(aes(edge_colour = csi_path, edge_width = csi_path),
                        start_cap = ggraph::rectangle(26, 9, "mm"),
                        end_cap   = ggraph::rectangle(26, 9, "mm"),
                        arrow_directed = grid::arrow(length = grid::unit(2.2, "mm"), type = "closed")) +
  ggraph::scale_edge_colour_manual(values = c(`FALSE` = "grey65", `TRUE` = "#2F5597"), guide = "none") +
  ggraph::scale_edge_width_manual(values = c(`FALSE` = 0.35, `TRUE` = 0.9), guide = "none") +
  geom_label(data = nodes, aes(x = x, y = y, label = label, fill = role, linetype = role),
             inherit.aes = FALSE, size = 3, lineheight = 0.9, key_glyph = "rect",
             label.padding = unit(2.5, "mm"), label.r = unit(1.5, "mm")) +
  scale_fill_manual(values = fills, name = NULL) +
  scale_linetype_manual(values = lines, guide = "none") +
  scale_x_continuous(expand = expansion(mult = 0.10)) +
  scale_y_continuous(expand = expansion(mult = 0.08)) +
  labs(caption = paste("*Unmeasured. \u2020Not in the primary models; measured in a sensitivity analysis as 2019",
                       "parcel land-use entropy.")) +
  ggdag::theme_dag() +
  theme(legend.position = "bottom", plot.caption = element_text(hjust = 0, size = 9))
ggsave(paste0(r1.output.folder, "R1_10_dag.pdf"), p, width = 12, height = 7, encoding = "WinAnsi.enc")  # WinAnsi has the dagger
ggsave(paste0(r1.output.folder, "R1_10_dag.png"), p, width = 12, height = 7, dpi = 300, bg = "white")
message("Saved: ", r1.output.folder, "R1_10_dag.{pdf,png}")

# =============================================================================
# Land-use covariates: CSI association with and without one land-use covariate, on the
# primary rows. Descriptive comparison, not a test of confounding: 2019 parcel functional
# land-use entropy (sensitivity).
# =============================================================================
library(sf)
SEED <- 20261125   # k.check simulation
qa_rows <- list()
qa <- function(src, ct, item, value)
  qa_rows[[length(qa_rows) + 1]] <<- tibble(source = src, city = ct, item = item, value = as.numeric(value))
ice_tracts <- list(LA  = readRDS(paste0(generated.data.folder, "krieger_ice_la.rds")),
                   NYC = readRDS(paste0(generated.data.folder, "krieger_ice_nyc.rds")))
pad11 <- function(x) stringr::str_pad(as.character(x), 11, side = "left", pad = "0")

dm_all <- readRDS(paste0(r1.generated.folder, "data_models.rds")) |>
  dplyr::mutate(GEOID11 = pad11(GEOID), city = as.character(city))
stopifnot(!anyDuplicated(dm_all$GEOID11))
qs <- function(x, pre) { x <- x[!is.na(x)]
  tibble(metric = paste0(pre, c("_n", "_min", "_q1", "_median", "_q3", "_max", "_iqr")),
         value = c(length(x), min(x), stats::quantile(x, c(.25, .5, .75), names = FALSE), max(x), stats::IQR(x))) }

# ---- 1. Models: M0 primary vs M1 = M0 + s(covariate), same rows ---------------------------
# Term specification: s(var) with mgcv defaults.
q08c <- readr::read_csv(paste0(r1.output.folder, "numeric_results_quartile_contrasts.csv"),
                        show_col_types = FALSE) |> dplyr::filter(contrast == "Q75_vs_Q25")
conv_ok <- function(m) isTRUE(m$converged) && (is.null(m$outer.info$conv) || m$outer.info$conv == "full convergence")
fam_ok  <- function(m, pm) sub("\\(.*", "", family(m)$family) == sub("\\(.*", "", family(pm)$family) &&
                           family(m)$link == family(pm)$link
landuse_models <- function(src, lu_tab, var, cities = CITIES) {
  lu_term <- paste0("s(", var, ")")
  ctr_rows <- list(); dg_rows <- list()
  for (key in names(OUTCOMES)) for (ct in cities) {
    pm   <- r1_saved(key, ct, "full")
    prim <- r1_analytic(key) |> dplyr::filter(city == ct)
    stopifnot(nrow(prim) == nobs(pm))
    j <- prim |> dplyr::left_join(lu_tab |> dplyr::select(GEOID11, city_lu = city, dplyr::all_of(var)),
                                  by = "GEOID11", relationship = "many-to-one")
    stopifnot(nrow(j) == nrow(prim), all(is.na(j$city_lu) | j$city_lu == ct))
    n_unmatched <- sum(is.na(j$city_lu)); n_lu_na <- sum(!is.na(j$city_lu) & is.na(j[[var]]))
    d <- j[!is.na(j[[var]]), ]                        # matched sample if any primary row lacks the covariate
    qa(src, ct, paste0("join_", key, "_primary_n"), nrow(prim))
    qa(src, ct, paste0("join_", key, "_unmatched"), n_unmatched)
    qa(src, ct, paste0("join_", key, "_covariate_na"), n_lu_na)
    qa(src, ct, paste0("join_", key, "_model_n"), nrow(d))
    for (p in c(0, .25, .5, .75, 1)) qa(src, ct, sprintf("model_%s_p%02d", key, p * 100), stats::quantile(d[[var]], p))

    # CSI Q25/Q75 of the saved primary model (08c, Table S2), used for M0 and M1
    q  <- unname(quantile(pm$model$community_severance_index, c(.25, .75)))
    q8 <- q08c[q08c$outcome == OUTCOMES[[key]]$csi_outcome & q08c$city == ct, ]
    stopifnot(nrow(q8) == 1, abs(q8$csi_q25 - q[1]) < 1e-4, abs(q8$csi_q75 - q[2]) < 1e-4)

    # Check only: the primary specification refit on the primary rows reproduces the saved model
    pm_refit <- r1_fit(key, prim)
    stopifnot(nobs(pm_refit) == nobs(pm), isTRUE(all.equal(coef(pm_refit), coef(pm), tolerance = 1e-6)))

    m0 <- r1_fit(key, d); m1 <- r1_fit(key, d, extra = lu_term)
    m0_ml <- r1_fit(key, d, method = "ML"); m1_ml <- r1_fit(key, d, extra = lu_term, method = "ML")
    ms <- list(m0, m1, m0_ml, m1_ml)
    stopifnot(all(vapply(ms, nobs, 1) == nrow(d)), all(vapply(ms, fam_ok, TRUE, pm = pm)),
              m0$method == "REML", m1$method == "REML", m0_ml$method == "ML", m1_ml$method == "ML",
              identical(setdiff(attr(terms(formula(m1)), "term.labels"), attr(terms(formula(m0)), "term.labels")),
                        lu_term))
    tm <- r1_template(m1, d, key, stats::setNames(list(mean(d[[var]])), var))
    c_pm <- r1_csi_contrast(pm, r1_template(pm, prim, key), q[2], q[1])
    # Primary estimate unchanged: equals 08c (Table S2) at its stored precision
    # (compute_quartile_contrasts rounds identity-link contrasts to 5 dp, log-link ratios to 4 dp)
    tol8 <- 0.5 * 10^-(if (c_pm$scale == "difference") 5 else 4) + 1e-12
    stopifnot(abs(c_pm$estimate - q8$estimate) <= tol8, abs(c_pm$ci_low - q8$ci_low_95) <= tol8,
              abs(c_pm$ci_high - q8$ci_high_95) <= tol8)
    c0 <- r1_csi_contrast(m0, tm, q[2], q[1]); c1 <- r1_csi_contrast(m1, tm, q[2], q[1])
    ctr_rows[[length(ctr_rows) + 1]] <- tibble(
      covariate = var, outcome = key, city = ct, scale = c1$scale, n_primary = nobs(pm), n_model = nrow(d),
      n_excluded = nobs(pm) - nrow(d), csi_q25 = q[1], csi_q75 = q[2],
      est_primary = c_pm$estimate, ci_low_primary = c_pm$ci_low, ci_high_primary = c_pm$ci_high,
      est_m0 = c0$estimate, ci_low_m0 = c0$ci_low, ci_high_m0 = c0$ci_high,
      est_m1 = c1$estimate, ci_low_m1 = c1$ci_low, ci_high_m1 = c1$ci_high,
      link_est_m0 = c0$link_est, link_est_m1 = c1$link_est,
      change_link = c1$link_est - c0$link_est,                 # NDVI: difference; ratios: log scale
      change_reported_scale = c1$estimate - c0$estimate,       # NDVI: difference; ratios: ratio units
      change_pct_ratio = if (c1$scale == "ratio") 100 * (exp(c1$link_est - c0$link_est) - 1) else NA_real_,
      aic_ml_m0 = AIC(m0_ml), aic_ml_m1 = AIC(m1_ml), delta_aic_ml = AIC(m0_ml) - AIC(m1_ml))

    set.seed(SEED)
    kc <- mgcv::k.check(m1)
    cf <- mgcv::concurvity(m1, full = TRUE)["worst", ]
    cp <- mgcv::concurvity(m1, full = FALSE)$worst
    dg_rows[[length(dg_rows) + 1]] <- tibble(
      covariate = var, outcome = key, city = ct, n_model = nrow(d),
      converged_m0 = conv_ok(m0), converged_m1 = conv_ok(m1),
      converged_m0_ml = conv_ok(m0_ml), converged_m1_ml = conv_ok(m1_ml),
      landuse_edf = kc[lu_term, "edf"], landuse_k_prime = kc[lu_term, "k'"],
      landuse_k_index = kc[lu_term, "k-index"], landuse_k_p = kc[lu_term, "p-value"],
      csi_edf_m0 = r1_smooth_stats(m0)$edf, csi_edf_m1 = r1_smooth_stats(m1)$edf,
      concurvity_worst_csi = unname(cf["s(community_severance_index)"]),
      concurvity_worst_landuse = unname(cf[lu_term]),
      concurvity_pair_csi_landuse = cp["s(community_severance_index)", lu_term],
      spearman_csi_landuse = stats::cor(d$community_severance_index, d[[var]], method = "spearman"))
  }
  ctr <- dplyr::bind_rows(ctr_rows); dg <- dplyr::bind_rows(dg_rows)
  stopifnot(nrow(ctr) == 3 * length(cities), nrow(dg) == 3 * length(cities), all(ctr$n_excluded >= 0),
            all(abs(ctr$change_link - (ctr$link_est_m1 - ctr$link_est_m0)) < 1e-12),
            all(dg$converged_m0 & dg$converged_m1 & dg$converged_m0_ml & dg$converged_m1_ml),
            all(is.finite(c(ctr$aic_ml_m0, ctr$aic_ml_m1))))
  list(ctr = ctr, dg = dg)
}


# =============================================================================
# 2. Contemporary functional land-use entropy, 2019 parcels (sensitivity)
# =============================================================================
# LA: SCAG 2019 Annual Land Use (ALU v2019.1), field LU19, parcels intersecting the study-area
#     envelope (data/raw/land_use/SCAG_ALU_2019/, PROVENANCE.md). NYC: DCP PLUTO 19v2, fields
#     LandUse, LotArea, CT2010 (data/raw/land_use/NYC_PLUTO_19v2/). Both classify assessor records.
# Common categories (K = 5), weighted by lot area: residential, mixed residential-commercial,
# commercial/office, industrial, public facilities/institutions.
# Not in the mix: open space/recreation (overlaps the green-space outcomes), transportation,
# utilities and parking (overlap the road infrastructure in CSI), vacant, water, agriculture,
# under construction and unknown/unclassified.
# H = -sum p ln p / ln 5 over area shares; tract with no included area: H = NA, not 0.
# LA tract = 2010 tract containing the parcel's point on surface (EPSG 3310); records sharing an
# identical polygon (condominium stacks; each record carries the full lot ACRES) split its area equally.
# NYC tract = borough county FIPS + CT2010 (2010 tract).
K_LU19 <- 5
LU19_CATS <- c("residential", "mixed_res_com", "commercial", "industrial", "public")
scag_cat <- function(code) {
  x <- suppressWarnings(as.integer(code))
  dplyr::case_when(
    x %in% c(1100, 1110:1113, 1120:1125, 1130:1132, 1140, 1150) ~ "residential",
    x %in% c(1600, 1610, 1620)                                ~ "mixed_res_com",
    x %in% c(1200, 1210:1213, 1220:1223, 1230:1233, 1500)     ~ "commercial",   # 1500 mixed commercial-industrial
    x %in% c(1300, 1310:1314, 1320:1325, 1330:1332, 1340)     ~ "industrial",
    x %in% c(1240:1246, 1250:1253, 1260:1266, 1270, 1271, 1274) ~ "public",     # incl. built-up military
    x %in% c(1247)                                            ~ "excluded: parking",
    x %in% c(1400, 1410:1418, 1420, 1430:1438, 1440:1442, 1450, 1460, 1273, 1276) ~ "excluded: transportation/utility",
    x %in% c(1800, 1810:1890)                                 ~ "excluded: open space/recreation",
    x %in% c(1900, 3000, 3100, 3200, 3300, 3400, 1272, 1275)  ~ "excluded: vacant",
    x %in% c(2000, 2100, 2110, 2120, 2200:2700)               ~ "excluded: agriculture",
    x %in% c(4000, 4100:4500)                                 ~ "excluded: water",
    x %in% c(1700, 7777, 8888, 9999) | is.na(x)               ~ "excluded: under construction/unknown",
    TRUE ~ NA_character_)
}
pluto_cat <- c(`01` = "residential", `02` = "residential", `03` = "residential", `04` = "mixed_res_com",
               `05` = "commercial", `06` = "industrial", `07` = "excluded: transportation/utility",
               `08` = "public", `09` = "excluded: open space/recreation", `10` = "excluded: parking",
               `11` = "excluded: vacant")

# ---- 2a. LA parcels (SCAG) -> 2010 tracts ---------------------------------------------------
scag_dir <- paste0(raw.data.folder, "land_use/SCAG_ALU_2019/pages/")
scag_ids <- jsonlite::fromJSON(paste0(scag_dir, "object_ids.json"))
scag_fs  <- sort(list.files(scag_dir, "^page_[0-9]{5}\\.geojson\\.gz$", full.names = TRUE))
stopifnot(length(scag_fs) == ceiling(length(scag_ids) / 2000))
la_tr <- sf::st_transform(ice_tracts$LA |> dplyr::transmute(GEOID11 = pad11(GEOID)), 3310)
scag <- dplyr::bind_rows(lapply(scag_fs, function(f) {
  x <- sf::st_read(paste0("/vsigzip/", f), quiet = TRUE)
  emp <- sf::st_is_empty(x)
  x <- sf::st_transform(x[!emp, ], 3310)
  inv <- !sf::st_is_valid(x)
  if (any(inv)) x[inv, ] <- sf::st_make_valid(x[inv, ])
  pos <- suppressWarnings(sf::st_point_on_surface(sf::st_geometry(x)))
  xy  <- sf::st_coordinates(pos)
  hit <- sf::st_intersects(pos, la_tr)
  tibble(OBJECTID = x$OBJECTID, LU19 = x$LU19, ACRES = x$ACRES, STACK = x$STACK,
         geom_key = paste(round(xy[, 1], 2), round(xy[, 2], 2), round(x$ACRES, 6)),
         GEOID11 = vapply(hit, function(h) if (length(h)) la_tr$GEOID11[h[1]] else NA_character_, ""),
         n_tract_hits = lengths(hit), invalid_fixed = inv)
}))
stopifnot(!anyDuplicated(scag$OBJECTID), all(scag$OBJECTID %in% scag_ids),
          all(scag$n_tract_hits <= 1), all(!is.na(scag_cat(scag$LU19))))
qa("PARCEL_2019", "LA", "scag_object_ids", length(scag_ids))
qa("PARCEL_2019", "LA", "scag_records_read", nrow(scag))
qa("PARCEL_2019", "LA", "scag_records_empty_geometry", length(scag_ids) - nrow(scag))
qa("PARCEL_2019", "LA", "scag_records_invalid_geometry_fixed", sum(scag$invalid_fixed))
qa("PARCEL_2019", "LA", "scag_records_in_study_tracts", sum(!is.na(scag$GEOID11)))
qa("PARCEL_2019", "LA", "scag_records_acres_na", sum(is.na(scag$ACRES)))
scag <- scag |> dplyr::filter(!is.na(GEOID11), !is.na(ACRES)) |>
  dplyr::add_count(geom_key, name = "n_same_polygon") |>
  dplyr::mutate(city = "LA", code = LU19, category = scag_cat(LU19), area_m2 = ACRES * 4046.8564224 / n_same_polygon)
qa("PARCEL_2019", "LA", "scag_records_sharing_polygon", sum(scag$n_same_polygon > 1))
qa("PARCEL_2019", "LA", "scag_records_polygon_group_ne_STACK", sum(scag$n_same_polygon != scag$STACK, na.rm = TRUE))

# ---- 2b. NYC tax lots (PLUTO) -> 2010 tracts ------------------------------------------------
pluto <- data.table::fread(paste0(raw.data.folder, "land_use/NYC_PLUTO_19v2/pluto_19v2.csv"),
                           select = c("bbl", "borough", "ct2010", "landuse", "lotarea"),
                           colClasses = "character") |> tibble::as_tibble()
boro_fips <- c(BX = "005", BK = "047", MN = "061", QN = "081", SI = "085")
stopifnot(!anyDuplicated(pluto$bbl), all(pluto$landuse %in% c("", names(pluto_cat))))
qa("PARCEL_2019", "NYC", "pluto_lots", nrow(pluto))
qa("PARCEL_2019", "NYC", "pluto_lots_borough_invalid", sum(!pluto$borough %in% names(boro_fips)))
pluto <- pluto[pluto$borough %in% names(boro_fips), ]
ct_parts <- stringr::str_split_fixed(pluto$ct2010, stringr::fixed("."), 2)
pluto <- pluto |> dplyr::mutate(
  GEOID11 = ifelse(ct2010 == "", NA_character_,
                   paste0("36", boro_fips[borough], sprintf("%04d", suppressWarnings(as.integer(ct_parts[, 1]))),
                          stringr::str_pad(ct_parts[, 2], 2, side = "right", pad = "0"))),
  lotarea = suppressWarnings(as.numeric(lotarea)))
stopifnot(all(nchar(pluto$GEOID11[!is.na(pluto$GEOID11)]) == 11))
nyc_ids <- pad11(ice_tracts$NYC$GEOID)
qa("PARCEL_2019", "NYC", "pluto_lots_no_ct2010", sum(is.na(pluto$GEOID11)))
qa("PARCEL_2019", "NYC", "pluto_lots_ct2010_not_study_tract", sum(!is.na(pluto$GEOID11) & !pluto$GEOID11 %in% nyc_ids))
qa("PARCEL_2019", "NYC", "pluto_lots_landuse_blank", sum(pluto$landuse == ""))
qa("PARCEL_2019", "NYC", "pluto_lots_lotarea_na_or_0", sum(is.na(pluto$lotarea) | pluto$lotarea == 0))
pluto <- pluto |> dplyr::filter(GEOID11 %in% nyc_ids, !is.na(lotarea)) |>
  dplyr::mutate(city = "NYC", code = landuse,
                category = ifelse(landuse == "", "excluded: under construction/unknown", unname(pluto_cat[landuse])),
                area_m2 = lotarea * 0.09290304)
stopifnot(!anyNA(pluto$category))

# ---- 2c. Crosswalk, tract entropy, summary --------------------------------------------------
parcels <- dplyr::bind_rows(scag |> dplyr::select(city, GEOID11, code, category, area_m2),
                            pluto |> dplyr::select(city, GEOID11, code, category, area_m2))
lu19_xwalk <- parcels |> dplyr::group_by(city, code, category) |>
  dplyr::summarise(n_parcels = dplyr::n(), area_km2 = sum(area_m2) / 1e6, .groups = "drop") |>
  dplyr::group_by(city) |> dplyr::mutate(pct_area_city = 100 * area_km2 / sum(area_km2)) |> dplyr::ungroup() |>
  dplyr::mutate(source = ifelse(city == "LA", "SCAG ALU 2019 LU19", "DCP PLUTO 19v2 LandUse"), .before = 1)
stopifnot(setequal(unique(lu19_xwalk$category[!grepl("^excluded", lu19_xwalk$category)]), LU19_CATS))
r1_write_csv(lu19_xwalk, "R1_10_parcel_lu2019_crosswalk.csv")

area_wide <- parcels |> dplyr::mutate(cat = ifelse(grepl("^excluded", category), "excluded", category)) |>
  dplyr::group_by(city, GEOID11, cat) |> dplyr::summarise(a = sum(area_m2), n = dplyr::n(), .groups = "drop") |>
  tidyr::pivot_wider(id_cols = c(city, GEOID11), names_from = cat, values_from = c(a, n), values_fill = 0)
for (cg in c(LU19_CATS, "excluded")) for (pre in c("a_", "n_"))
  if (!paste0(pre, cg) %in% names(area_wide)) area_wide[[paste0(pre, cg)]] <- 0
A <- as.matrix(area_wide[, paste0("a_", LU19_CATS)]); at <- rowSums(A); P <- A / at
lu19_tract <- dplyr::bind_rows(lapply(CITIES, function(cy)
  tibble(GEOID11 = pad11(ice_tracts[[cy]]$GEOID), city = cy))) |>
  dplyr::left_join(area_wide |> dplyr::select(-city) |>
                     dplyr::mutate(area_included_m2 = at,
                                   landuse_entropy_2019 = ifelse(at > 0, -rowSums(ifelse(P > 0, P * log(P), 0)) / log(K_LU19), NA_real_),
                                   n_categories_2019 = rowSums(A > 0)),
                   by = "GEOID11") |>
  dplyr::mutate(dplyr::across(paste0("a_", LU19_CATS), ~ ifelse(area_included_m2 > 0, .x / area_included_m2, NA_real_),
                              .names = "share_{sub('^a_', '', .col)}"),
                share_area_excluded = a_excluded / (area_included_m2 + a_excluded))
stopifnot(!anyDuplicated(lu19_tract$GEOID11),
          all(lu19_tract$landuse_entropy_2019 >= 0 & lu19_tract$landuse_entropy_2019 <= 1 + 1e-12, na.rm = TRUE),
          all(abs(rowSums(lu19_tract[, paste0("share_", LU19_CATS)]) - 1) < 1e-9, na.rm = TRUE),
          all(is.na(lu19_tract$landuse_entropy_2019) == !(lu19_tract$area_included_m2 > 0) | is.na(lu19_tract$area_included_m2)))
# Brute-force check of the entropy formula on one tract per city
for (cy in CITIES) {
  i <- which(lu19_tract$city == cy & lu19_tract$n_categories_2019 >= 2)[1]
  v <- unlist(lu19_tract[i, paste0("a_", LU19_CATS)]); v <- v[v > 0]; pp <- v / sum(v)
  stopifnot(abs(lu19_tract$landuse_entropy_2019[i] - (-sum(pp * log(pp)) / log(K_LU19))) < 1e-12)
}
saveRDS(lu19_tract, paste0(r1.generated.folder, "R1_10_parcel_lu2019_tract.rds"))
r1_write_csv(lu19_tract, "R1_10_parcel_lu2019_tract.csv")

l19x <- lu19_tract |> dplyr::filter(GEOID11 %in% dm_all$GEOID11)
lsum <- dplyr::bind_rows(lapply(CITIES, function(cy) {
  h <- l19x[l19x$city == cy, ]; e <- h$landuse_entropy_2019; u <- !is.na(e)
  dplyr::bind_rows(
    tibble(metric = c("tracts_study", "tracts_with_parcels", "tracts_usable (>0 included area)",
                      "tracts_entropy_zero (one category)", "parcels_total", "parcels_included",
                      "pct_area_excluded_city", "pct_tracts_commercial_ge_residential_area"),
           value = c(sum(dm_all$city == cy), sum(!is.na(h$area_included_m2)), sum(u), sum(e == 0, na.rm = TRUE),
                     sum(rowSums(h[, c(paste0("n_", LU19_CATS), "n_excluded")]), na.rm = TRUE),
                     sum(rowSums(h[, paste0("n_", LU19_CATS)]), na.rm = TRUE),
                     100 * sum(h$a_excluded, na.rm = TRUE) / sum(h$a_excluded + h$area_included_m2, na.rm = TRUE),
                     100 * mean(h$share_commercial[u] >= h$share_residential[u]))),
    tibble(metric = paste0("city_area_share_", LU19_CATS),
           value = colSums(as.matrix(h[, paste0("a_", LU19_CATS)]), na.rm = TRUE) / sum(h$area_included_m2, na.rm = TRUE)),
    qs(e, "entropy"), qs(h$share_residential, "share_residential"), qs(h$share_commercial, "share_commercial"),
    qs(h$share_area_excluded, "share_area_excluded")) |> dplyr::mutate(city = cy, .before = 1)
}))
stopifnot(!anyNA(lsum$value))
r1_write_csv(lsum, "R1_10_parcel_lu2019_summary.csv")

# ---- 2d. Spearman correlations with covariates (study tracts, pairwise complete) -------------
l19c <- l19x |> dplyr::select(GEOID11, city, landuse_entropy_2019) |>
  dplyr::left_join(dm_all |> dplyr::select(GEOID11, community_severance_index, pop_dens, building_density, NDVI,
                                           closest_greenspace), by = "GEOID11")
cor19 <- c(community_severance_index = "CSI", pop_dens = "Population density", building_density = "Building density",
           NDVI = "NDVI", closest_greenspace = "Distance to green space")
lcor <- dplyr::bind_rows(lapply(CITIES, function(cy) dplyr::bind_rows(lapply(names(cor19), function(v) {
  h <- l19c[l19c$city == cy, ]; ok <- !is.na(h$landuse_entropy_2019) & !is.na(h[[v]])
  r <- stats::cor.test(h$landuse_entropy_2019[ok], h[[v]][ok], method = "spearman", exact = FALSE)
  tibble(city = cy, variable = v, label = cor19[[v]], n = sum(ok), spearman_rho = unname(r$estimate), p_value = r$p.value)
}))))
stopifnot(nrow(lcor) == 2 * length(cor19), all(abs(lcor$spearman_rho) <= 1))
r1_write_csv(lcor, "R1_10_parcel_lu2019_correlations.csv")

# ---- 2e. Maps --------------------------------------------------------------------------------
pm19 <- patchwork::wrap_plots(lapply(CITIES, function(cy) {
  gm <- ice_tracts[[cy]] |> dplyr::transmute(GEOID11 = pad11(GEOID)) |>
    dplyr::left_join(lu19_tract |> dplyr::select(GEOID11, landuse_entropy_2019), by = "GEOID11")
  ggplot(gm) + geom_sf(aes(fill = landuse_entropy_2019), colour = NA) +
    scale_fill_viridis_c(name = "Entropy 2019\n(K = 5)", na.value = "grey80", limits = c(0, 1)) +
    labs(title = cy) + theme_void()
}), ncol = 2) + patchwork::plot_layout(guides = "collect")
ggsave(paste0(r1.output.folder, "R1_10_parcel_lu2019_map.pdf"), pm19, width = 11, height = 6)
ggsave(paste0(r1.output.folder, "R1_10_parcel_lu2019_map.png"), pm19, width = 11, height = 6, dpi = 200, bg = "white")

# ---- 2f. Models: M0 vs M1 = M0 + s(landuse_entropy_2019), same rows, both cities -------------
# DAG: contemporary functional mix is a descendant of CSI (CSI -> FunctionalLandUseMix), so M1
# conditions on a mediator: its CSI contrast is not the total effect.
g_mix <- g; dagitty::latents(g_mix) <- setdiff(dagitty::latents(g), "FunctionalLandUseMix")
mix_valid <- vapply(c(nh = "NeighboringHomeVisits", ndvi = "NDVI", distance = "DistanceToGreenSpace"), function(o)
  dagitty::isAdjustmentSet(g_mix, c(observed_adjustment, "FunctionalLandUseMix"), exposure = "CSI", outcome = o), TRUE)
parcel_res <- landuse_models("PARCEL_2019", lu19_tract, "landuse_entropy_2019")
stopifnot("FunctionalLandUseMix" %in% dagitty::descendants(g, "CSI"))
pctr <- parcel_res$ctr |> dplyr::mutate(mix_is_descendant_of_csi = TRUE,
                                        dag_valid_total_effect_if_mix_measured = unname(mix_valid[outcome]))
r1_write_csv(pctr, "R1_10_parcel_lu2019_contrasts.csv")
# Formatted sensitivity table (CSI Q75 vs Q25; M0 and M1 on the same rows): ratios 2 dp, NDVI differences 3 dp
fmt_ci <- function(e, lo, hi, sc) ifelse(sc == "difference",
  sprintf("%.3f (%.3f to %.3f)", e, lo, hi), sprintf("%.2f (%.2f-%.2f)", e, lo, hi))
ptab <- pctr |>
  dplyr::mutate(outcome = factor(outcome, levels = c("nh", "ndvi", "distance")), city = factor(city, levels = CITIES)) |>
  dplyr::arrange(outcome, city) |>
  dplyr::transmute(Outcome = c(nh = "Neighboring-home visits (RR)", ndvi = "NDVI (difference)",
                               distance = "Distance to green space (ratio)")[as.character(outcome)],
                   City = as.character(city), `Tracts (n)` = n_model,
                   `Without land-use entropy (95% CI)` = fmt_ci(est_m0, ci_low_m0, ci_high_m0, scale),
                   `With land-use entropy (95% CI)` = fmt_ci(est_m1, ci_low_m1, ci_high_m1, scale))
stopifnot(nrow(ptab) == 6, !anyNA(ptab))
r1_write_csv(ptab, "R1_10_parcel_lu2019_table.csv")
# Supplementary table (LaTeX): same rows as the letter's land-use table, from pctr
tm_ <- function(x) gsub("-", "$-$", x, fixed = TRUE)
fci_tex <- function(e, lo, hi, sc) tm_(ifelse(sc == "difference",
  sprintf("%.3f (%.3f, %.3f)", e, lo, hi), sprintf("%.2f (%.2f, %.2f)", e, lo, hi)))
lu_lab <- c(nh = "Neighboring-home visits (RR)", ndvi = "NDVI (difference)", distance = "Distance to green space (ratio)")
lu_rows <- character(0)
for (key in names(lu_lab)) for (ct in CITIES) {
  r <- pctr[pctr$outcome == key & pctr$city == ct, ]
  stopifnot(nrow(r) == 1, r$n_model + r$n_excluded == r$n_primary)
  lu_rows <- c(lu_rows, paste0(if (ct == CITIES[1]) lu_lab[[key]] else "", " & ", ct, " & ",
    formatC(r$n_model, format = "d", big.mark = ","), " & ",
    fci_tex(r$est_m0, r$ci_low_m0, r$ci_high_m0, r$scale), " & ",
    fci_tex(r$est_m1, r$ci_low_m1, r$ci_high_m1, r$scale), " \\\\"))
}
stopifnot(length(lu_rows) == 6)
lu_tex <- c(
  "\\begin{tableorg}[h]", "\\centering",
  "\\caption{Associations between the Community Severance Index (CSI) and green space accessibility before and after adjustment for 2019 functional land-use entropy, Los Angeles (LA) and New York City (NYC).\\label{tab:supp_landuse}}",
  "\\footnotesize",
  "\\setlength{\\tabcolsep}{3pt}",
  "\\begin{tabular}{@{}llrrr@{}}",
  "\\toprule",
  "Outcome & City & $n$ & Primary model (95\\% CI) & With land-use entropy (95\\% CI) \\\\",
  "\\midrule",
  lu_rows,
  "\\bottomrule", "\\end{tabular}", "\\par\\vspace{0.5em}",
  paste0("{\\footnotesize Note: Estimates compare CSI at the 75th versus 25th percentile within each city. ",
         "Both models were fitted on the same tracts with available land-use entropy; $n$ is the number of these tracts.}"),
  "\\end{tableorg}")
writeLines(lu_tex, paste0(r1.output.folder, "supp_table_landuse.tex"))
r1_write_csv(parcel_res$dg, "R1_10_parcel_lu2019_model_diagnostics.csv")
r1_write_csv(dplyr::bind_rows(qa_rows) |> dplyr::filter(source == "PARCEL_2019"), "R1_10_parcel_lu2019_qa.csv")
print(as.data.frame(lsum), digits = 4); print(as.data.frame(lcor), digits = 3)
print(as.data.frame(pctr), digits = 4); print(as.data.frame(parcel_res$dg), digits = 3)
