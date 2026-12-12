rm(list = ls())

# R1_29c_nh_cbg_bg2010_build.R
# Purpose: Parallel NH CBG files with 2010-geography neighbor sets, and size of the
#          2010/2020 GEOID leak in the current NH numerator, for each reference of
#          R1_29a: acs2019 (upstream geometry chain, 2010 geography) and acs2023
#          (upstream geometry chain, 2020 geography; control).
#          - Annual CBG averages from the R1_29b monthly rows as upstream
#            (compute_neighbor_home_annual_average.R: mean over monthly rows,
#            months_present = distinct months), same columns as
#            2019_full_year_neighbor_home_nyc_la_cbg_combined.csv, five NYC boroughs and
#            LA County, nh_source = "<kind>".
#          - Validation: parsed total and DEVICE_COUNTS row total equal the combined
#            file (they do not depend on N(d)); destinations whose N(d) holds the same
#            Advan home-origin GEOIDs under both references have the same numerator;
#            acs2023 reproduces the numerator of every primary-source combined-file CBG.
#          - Leak size: neighbor pairs kept/lost/gained by GEOID vintage; CBG and tract
#            numerators (current vs 2010 geography); green-space CBG coverage; Census
#            2020-2010 block-group relationship-file cross-check of the lost 2020-only
#            neighbors.
# Inputs:  R1_29 pairs (R1_29a) and monthly numerators (R1_29b); R1_28 pairs, origin keys
#          and ACS block-group lists (R1_28a/b); combined CBG NH file;
#          nh_cbg_has_greenspace_2019.rds; data_models.rds (study tracts with a CSI).
# Outputs: data/generated/revision1/R1_29_nh_cbg_combined_{acs2023,acs2019}.csv,
#          output/revision1/R1_29_nh_leak_validation.csv,
#          output/revision1/R1_29_nh_leak_pairs.csv,
#          output/revision1/R1_29_nh_leak_numerator.csv,
#          output/revision1/R1_29_nh_leak_destination_universe.csv,
#          output/revision1/R1_29_nh_leak_results.txt.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))

pad <- function(x, w) stringr::str_pad(gsub("[^0-9]", "", as.character(x)), w, "left", "0")
tol <- 1e-6
KINDS <- c("acs2023", "acs2019")
study_counties <- c("36005", "36047", "36061", "36081", "36085", "06037")
rel_url <- "https://www2.census.gov/geo/docs/maps-data/data/rel2020/blkgrp/tab20_blkgrp20_blkgrp10_natl.txt"

# ---- Inputs ------------------------------------------------------------------------
pairs_new <- readr::read_csv(paste0(r1.generated.folder, "R1_29_nh_neighbor_pairs_acs.csv"),
                             col_types = readr::cols(.default = "c"))
mon <- readr::read_csv(paste0(r1.generated.folder, "R1_29_nh_numerator_acs_cbg_month.csv"),
                       col_types = readr::cols(AREA = "c", source_file = "c", .default = "d")) |>
  mutate(AREA = pad(AREA, 12))
pairs_old <- readr::read_csv(paste0(r1.generated.folder, "R1_28_nh_neighbor_pairs.csv"),
                             col_types = readr::cols(.default = "c"))
keys <- readr::read_csv(paste0(r1.generated.folder, "R1_28_nh_origin_keys.csv"),
                        col_types = readr::cols(ORIGIN = "c", .default = "d"))
bg10 <- readRDS(paste0(r1.generated.folder, "R1_28_nh_origin_cbg_population_acs2019.rds"))$GEOID_CBG
bg20 <- readRDS(paste0(r1.generated.folder, "R1_28_nh_origin_cbg_population_acs2020.rds"))$GEOID_CBG
cur <- readr::read_csv(paste0(raw.data.folder, "neigh_home/",
  "2019_full_year_neighbor_home_nyc_la_cbg_combined.csv"), show_col_types = FALSE) |>
  mutate(GEOID_CBG = pad(GEOID_CBG, 12), TRACT_GEOID = pad(TRACT_GEOID, 11),
         ref = ifelse(nh_source == "primary", "primary", "supplementary")) |>
  filter(substr(GEOID_CBG, 1, 5) %in% study_counties)
gs <- readRDS(paste0(r1.generated.folder, "nh_cbg_has_greenspace_2019.rds")) |>
  sf::st_drop_geometry() |> mutate(GEOID_CBG = pad(GEOID_CBG, 12))
gsf <- gs |> filter(has_greenspace) |> select(GEOID_CBG)
tracts <- readRDS(paste0(r1.generated.folder, "data_models.rds")) |>
  filter(!is.na(community_severance_index)) |>   # study tracts with a CSI
  transmute(GEOID11 = pad(GEOID, 11), city_chr = as.character(city))
stopifnot(!anyDuplicated(tracts[, c("GEOID11", "city_chr")]))
dest_tab <- readr::read_csv(paste0(r1.generated.folder, "R1_29_nh_destinations_acs.csv"),
                            col_types = readr::cols(empty_polygon = "l", .default = "c"))
metro <- c("New York-Newark-Jersey City, NY-NJ-PA", "Los Angeles-Long Beach-Anaheim, CA")
stopifnot(all(substr(mon$AREA, 1, 5) %in% study_counties),
          !anyDuplicated(pairs_new), !anyDuplicated(cur$GEOID_CBG))

rel_tf <- tempfile(fileext = ".txt"); download.file(rel_url, rel_tf, quiet = TRUE)
rel <- readr::read_delim(rel_tf, delim = "|", col_types = readr::cols(.default = "c")) |>
  transmute(bg20 = GEOID_BLKGRP_20, bg10 = GEOID_BLKGRP_10,
            area = as.numeric(AREALAND_PART) + as.numeric(AREAWATER_PART)) |>
  filter(area > 0)   # land or water parts (some 2020 block groups overlap 2010 ones in water only)

# Current neighbor sets of the combined-file destinations (R1_28 rebuild, matching reference).
po <- pairs_old |> semi_join(cur |> select(GEOID_CBG, ref), by = c("AREA" = "GEOID_CBG", "ref")) |>
  select(AREA, ORIGIN)
vint <- function(g) ifelse(g %in% bg10 & g %in% bg20, "both", ifelse(g %in% bg10, "2010 only",
                    ifelse(g %in% bg20, "2020 only", "outside ACS county lists")))
key_set <- function(p) p |> filter(ORIGIN %in% keys$ORIGIN) |> group_by(AREA) |>
  summarise(s = paste(sort(ORIGIN), collapse = ","), .groups = "drop")
qs <- function(x) c(min = min(x), q25 = unname(quantile(x, .25)), median = median(x),
                    q75 = unname(quantile(x, .75)), max = max(x))
num_rows <- function(d, level, sample, cur_v, new_v) bind_rows(lapply(CITIES, function(ct) {
  x <- d[d$city == ct, ]; r <- x[[new_v]] / x[[cur_v]]; r <- r[is.finite(r)]
  tibble(level = level, sample = sample, city = ct, n = nrow(x),
         sum_current = sum(x[[cur_v]]), sum_rebuilt = sum(x[[new_v]]),
         ratio_of_sums = sum(x[[new_v]]) / sum(x[[cur_v]]),
         n_increased = sum(x[[new_v]] > x[[cur_v]] + tol), n_decreased = sum(x[[new_v]] < x[[cur_v]] - tol),
         n_change_gt_5pct = sum(abs(r - 1) > 0.05), !!!setNames(qs(r), paste0("ratio_", names(qs(r)))),
         spearman = cor(x[[cur_v]], x[[new_v]], method = "spearman"))
}))

res <- list(valid = list(), pairs = list(), num = list(), univ = list())
for (kind in KINDS) {
  # ---- Annual CBG averages (upstream rule) -----------------------------------------
  new <- mon |> group_by(AREA) |>
    summarise(months_present = n_distinct(MONTH),
              avg_neighbor_home_device_counts = mean(.data[[paste0("neighbor_count_", kind)]]),
              avg_home_device_counts_total_parsed = mean(total_parsed),
              avg_device_counts_row_total = mean(device_counts_row), .groups = "drop") |>
    transmute(GEOID_CBG = AREA, TRACT_GEOID = substr(AREA, 1, 11),
              city = ifelse(substr(AREA, 1, 2) == "36", "NYC", "LA"), nh_source = kind,
              months_present, avg_neighbor_home_device_counts, avg_home_device_counts_total_parsed,
              avg_device_counts_row_total)
  stopifnot(identical(names(new), setdiff(names(cur), "ref")))

  # ---- Validation: N(d)-independent columns equal the combined file -----------------
  cmp <- cur |> inner_join(new, by = "GEOID_CBG", suffix = c("_cur", "_new"))
  v_ok <- cmp$months_present_cur == cmp$months_present_new &
    abs(cmp$avg_home_device_counts_total_parsed_cur - cmp$avg_home_device_counts_total_parsed_new) < tol &
    abs(cmp$avg_device_counts_row_total_cur - cmp$avg_device_counts_row_total_new) < tol &
    cmp$city_cur == cmp$city_new & cmp$TRACT_GEOID_cur == cmp$TRACT_GEOID_new
  stopifnot(all(cur$GEOID_CBG %in% new$GEOID_CBG), all(v_ok))

  # ---- Neighbor sets: current vs 2010 geography -------------------------------------
  pn <- pairs_new |> filter(geom == kind, AREA %in% cur$GEOID_CBG) |> select(AREA, ORIGIN)
  pc <- full_join(po |> mutate(in_old = TRUE), pn |> mutate(in_new = TRUE), by = c("AREA", "ORIGIN")) |>
    mutate(in_old = !is.na(in_old), in_new = !is.na(in_new), vintage = vint(ORIGIN),
           advan_origin = ORIGIN %in% keys$ORIGIN,
           status = ifelse(in_old & in_new, "kept", ifelse(in_old, "lost", "gained")),
           city = ifelse(substr(AREA, 1, 2) == "36", "NYC", "LA"))
  res$pairs[[kind]] <- pc |> count(city, status, vintage, advan_origin, name = "n_pairs") |>
    mutate(geom = kind, .before = 1)

  # Same Advan-matchable neighbors under both references -> same numerator.
  ks <- full_join(key_set(po), key_set(pn), by = "AREA", suffix = c("_old", "_new")) |>
    mutate(same_keys = coalesce(s_old, "") == coalesce(s_new, ""))
  cmp <- cmp |> left_join(ks |> select(AREA, same_keys), by = c("GEOID_CBG" = "AREA")) |>
    mutate(same_keys = coalesce(same_keys, TRUE), city = city_cur,
           d_nbr = avg_neighbor_home_device_counts_new - avg_neighbor_home_device_counts_cur)
  stopifnot(all(abs(cmp$d_nbr[cmp$same_keys]) < tol))
  ctrl <- cmp$ref == "primary"   # control: upstream geometry chain reproduces the primary numerator
  if (kind == "acs2023") stopifnot(all(abs(cmp$d_nbr[ctrl]) < tol))

  # ---- CBG and tract numerators (current combined-file CBGs only) -------------------
  cbg12 <- cmp |> filter(months_present_cur == 12)
  tr <- function(v) cbg12 |> semi_join(gsf, by = "GEOID_CBG") |> group_by(TRACT_GEOID_cur, city_cur) |>
    summarise(x = sum(.data[[v]]), .groups = "drop")
  # study tracts with a CSI (data_models.rds) and at least one green-space 12-month combined-file CBG
  tract <- tracts |>
    inner_join(tr("avg_neighbor_home_device_counts_cur") |> rename(y_cur = x),
               by = c("GEOID11" = "TRACT_GEOID_cur", "city_chr" = "city_cur")) |>
    inner_join(tr("avg_neighbor_home_device_counts_new") |> rename(y_new = x),
               by = c("GEOID11" = "TRACT_GEOID_cur", "city_chr" = "city_cur")) |>
    mutate(city = city_chr)
  gs_tr <- cbg12 |> semi_join(gsf, by = "GEOID_CBG") |>
    semi_join(tract, by = c("TRACT_GEOID_cur" = "GEOID11", "city_cur" = "city_chr"))
  cv <- "avg_neighbor_home_device_counts_cur"; nv <- "avg_neighbor_home_device_counts_new"
  res$num[[kind]] <- bind_rows(
    num_rows(cbg12, "CBG", "all 12-month study-county CBGs", cv, nv),
    num_rows(gs_tr, "CBG", "green-space CBGs of the study tracts", cv, nv),
    num_rows(tract, "tract", "study tracts with a green-space CBG (full range)", "y_cur", "y_new")) |>
    mutate(geom = kind, .before = 1)

  # ---- Green-space CBG coverage (12 months) ----------------------------------------
  cov_cur <- gsf$GEOID_CBG %in% cur$GEOID_CBG[cur$months_present == 12]
  cov_new <- gsf$GEOID_CBG %in% new$GEOID_CBG[new$months_present == 12]

  # ---- Upstream destination universe (CBSA_NAME_REF in NY/LA) -----------------------
  # empty polygon -> no CBSA (excluded upstream); GEOID in the upstream reference -> its
  # CBSA_NAME_REF; other GEOIDs (2010 only) -> CBSA not determined by upstream data.
  dt <- dest_tab |> filter(geom == kind) |>
    mutate(univ = ifelse(empty_polygon, "excluded: empty polygon",
                  ifelse(is.na(upstream_cbsa_name), ifelse(grepl("|", cbsa_intersected, fixed = TRUE) |
                           !cbsa_intersected %in% metro, "undetermined: not in upstream reference, other CBSA intersected",
                           "included: not in upstream reference, NY/LA CBSA only"),
                  ifelse(upstream_cbsa_name %in% metro, "included: upstream NY/LA CBSA",
                         "excluded: upstream CBSA other than NY/LA"))))
  g12 <- gsf$GEOID_CBG[cov_new]
  univ_tab <- dt |> filter(GEOID_REF %in% g12) |> count(univ)
  res$univ[[kind]] <- bind_rows(dt |> count(univ) |> mutate(set = "all study-county destinations"),
    univ_tab |> mutate(set = "green-space CBGs with 12 months"),
    dt |> filter(GEOID_REF %in% gsf$GEOID_CBG[cov_new & !cov_cur]) |> count(univ) |>
      mutate(set = "green-space CBGs with 12 months, absent from the combined file")) |>
    mutate(geom = kind, .before = 1) |> select(geom, set, univ, n)

  # ---- Relationship-file cross-check -----------------------------------------------
  # For each lost 2020-only neighbor, the 2010 block groups sharing land or water with it: share
  # in the rebuilt N(d) or equal to d.
  lost20 <- pc |> filter(status == "lost", vintage == "2020 only") |> select(AREA, ORIGIN)
  stopifnot(all(lost20$ORIGIN %in% rel$bg20))
  xw <- lost20 |> inner_join(rel, by = c("ORIGIN" = "bg20"), relationship = "many-to-many") |>
    distinct(AREA, bg10) |>
    mutate(in_new = paste(AREA, bg10) %in% paste(pn$AREA, pn$ORIGIN) | bg10 == AREA)

  res$valid[[kind]] <- tibble(geom = kind, check = c(
    "Study-county destination CBG-months without a non-empty N(d) (numerator 0)",
    "Combined-file primary-source CBGs with equal numerator (|diff| < 1e-6)",
    "Study-county destination CBGs in the rebuilt file (any months)",
    "  of which with 12 months",
    "Study-county destination CBGs in the combined file (any months)",
    "  of which with 12 months",
    "Combined-file CBGs with equal months, parsed total, row total, city and tract",
    "Combined-file CBGs whose N(d) holds the same Advan home-origin GEOIDs under both references",
    "  of which with equal numerator (|diff| < 1e-6)",
    "Green-space study CBGs (R1_rerun_06 flag)",
    "  with 12 months in the combined file",
    "  with 12 months in the rebuilt file",
    "  with 12 months in the rebuilt file only",
    "    of which absent from the combined file",
    "    of which 2010-only GEOIDs (ACS 2015-2019, not ACS 2020)",
    "Study tracts with a CSI (data_models.rds) and a green-space 12-month combined-file CBG",
    "Lost 2020-only neighbor pairs (relationship-file cross-check)",
    "  2010 block groups sharing land or water with them (destination-block group pairs)",
    "  of which in the rebuilt N(d) or the destination itself"),
    value = c(sum(mon[[paste0("has_nd_", kind)]] == 0), sum(ctrl & abs(cmp$d_nbr) < tol), nrow(new), sum(new$months_present == 12), nrow(cur), sum(cur$months_present == 12),
              sum(v_ok), sum(cmp$same_keys), sum(cmp$same_keys & abs(cmp$d_nbr) < tol),
              nrow(gsf), sum(cov_cur), sum(cov_new), sum(cov_new & !cov_cur),
              sum(cov_new & !cov_cur & !gsf$GEOID_CBG %in% cur$GEOID_CBG),
              sum(cov_new & !cov_cur & vint(gsf$GEOID_CBG) == "2010 only"),
              nrow(tract), nrow(lost20), nrow(xw), sum(xw$in_new)))

  readr::write_csv(new, paste0(r1.generated.folder, "R1_29_nh_cbg_combined_", kind, ".csv"))
}
valid    <- bind_rows(res$valid)
pair_tab <- bind_rows(res$pairs) |> arrange(geom, city, status, vintage)
num_tab  <- bind_rows(res$num)
univ_tab <- bind_rows(res$univ)

r1_write_csv(valid,    "R1_29_nh_leak_validation.csv")
r1_write_csv(pair_tab, "R1_29_nh_leak_pairs.csv")
r1_write_csv(num_tab,  "R1_29_nh_leak_numerator.csv")
r1_write_csv(univ_tab, "R1_29_nh_leak_destination_universe.csv")
print(as.data.frame(valid)); print(as.data.frame(pair_tab)); print(as.data.frame(num_tab), width = 250)

# ---- Plain-text results ------------------------------------------------------------
big <- function(x) format(round(x), big.mark = ",", trim = TRUE)
f3  <- function(x) formatC(x, format = "f", digits = 3)
txt <- c(
  "R1_29 - NH numerator with 2010-geography neighbor sets (parallel version)",
  paste0("Generated by code_github/revision1/R1_29c_nh_cbg_bg2010_build.R on ", Sys.Date(), "."),
  "",
  "N(d) rebuilt with the upstream geometry chain (tidycensus ACS block groups, st_make_valid, EPSG 5070)",
  "and the same 0.5-mile rule: acs2019 = 2010 geography (as the Advan 2019 GEOIDs); acs2023 = upstream",
  "geometry (control). Numerator recomputed from raw DEVICE_HOME_AREAS (R1_29b). Offset unchanged.",
  "",
  "VALIDATION",
  paste0("- [", valid$geom, "] ", valid$check, ": ", big(valid$value)),
  "",
  "NEIGHBOR PAIRS (combined-file destinations; current = R1_28 rebuild of the upstream sets)",
  paste0("- [", pair_tab$geom, "] ", pair_tab$city, " | ", pair_tab$status, " | ", pair_tab$vintage,
         " | Advan origin ", pair_tab$advan_origin, ": ", big(pair_tab$n_pairs)),
  "",
  "DESTINATION UNIVERSE (upstream rule: CBSA_NAME_REF in NY/LA)",
  paste0("- [", univ_tab$geom, "] ", univ_tab$set, " | ", univ_tab$univ, ": ", big(univ_tab$n)),
  "",
  "NUMERATOR (rebuilt / current)",
  paste0("- [", num_tab$geom, "] ", num_tab$level, ", ", num_tab$sample, ", ", num_tab$city,
         " (n = ", big(num_tab$n), "): ratio of sums ", f3(num_tab$ratio_of_sums), "; per-unit ratio median ",
         f3(num_tab$ratio_median), " (IQR ", f3(num_tab$ratio_q25), "-", f3(num_tab$ratio_q75), ", range ",
         f3(num_tab$ratio_min), "-", f3(num_tab$ratio_max), "); increased ", big(num_tab$n_increased),
         ", decreased ", big(num_tab$n_decreased), ", change > 5% ", big(num_tab$n_change_gt_5pct),
         "; Spearman ", f3(num_tab$spearman)))
writeLines(txt, paste0(r1.output.folder, "R1_29_nh_leak_results.txt"))
message("Saved: ", r1.output.folder, "R1_29_nh_leak_results.txt")
