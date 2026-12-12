# R1_29_nh_helpers.R
# Purpose: Shared functions of R1_29d-h (sourced after R1_00_helpers.R).
#   r1_29_build_nh(cbg_file): tract NH modeling dataset from a CBG NH file in the
#     combined-file schema, with the Step 6 aggregation (12-month green-space CBGs
#     flagged by R1_rerun_06, sums per tract) and join to data_models.rds (R1_rerun_05) and the nh_analytic rule.
#   r1_29_analytic_nh(dt): r1_analytic("nh") applied to a given NH modeling dataset.
#   r1_29_acs2019_file(): acs2019 CBG NH file (R1_29c) restricted to the destination
#     universe: upstream CBSA rule of R1_29c (empty polygons and upstream CBSA other than
#     NY/LA excluded; not-in-upstream destinations included), counts checked against
#     R1_29_nh_leak_destination_universe.csv.
#   r1_29_self_cbg(): annual mean of the destination CBG's own devices (R1_27a) per CBG.
#   r1_29_offsets(f, self_cbg): study-county CBG file with the offset as is (with_self)
#     and with the destination CBG's own devices removed (without_self).

r1_29_cbg_cols <- c("GEOID_CBG", "TRACT_GEOID", "city", "nh_source", "avg_neighbor_home_device_counts",
                    "avg_home_device_counts_total_parsed", "avg_device_counts_row_total")
r1_29_pad <- function(x, w) stringr::str_pad(gsub("[^0-9]", "", as.character(x)), w, "left", "0")
r1_29_bg_sf <- readRDS(paste0(r1.generated.folder, "nh_cbg_has_greenspace_2019.rds"))
r1_29_base  <- readRDS(paste0(r1.generated.folder, "data_models.rds"))

r1_29_build_nh <- function(cbg_file) {
  cbg_all <- cbg_file |> dplyr::filter(months_present == 12) |> dplyr::select(dplyr::all_of(r1_29_cbg_cols))
  tract_gs <- cbg_all |>
    dplyr::left_join(dplyr::select(r1_29_bg_sf, GEOID_CBG, has_greenspace), by = "GEOID_CBG") |>
    dplyr::filter(!is.na(has_greenspace), has_greenspace) |>
    dplyr::group_by(TRACT_GEOID, city) |>
    dplyr::summarise(
      neighbor_visit_count_annual_avg = sum(avg_neighbor_home_device_counts, na.rm = TRUE),
      home_device_counts_total_parsed_annual_avg = sum(avg_home_device_counts_total_parsed, na.rm = TRUE),
      device_counts_row_total_annual_avg = sum(avg_device_counts_row_total, na.rm = TRUE),
      neighbor_home_cbg_count_annual_avg = dplyr::n(),
      nh_source = dplyr::first(nh_source), .groups = "drop") |>
    dplyr::mutate(neighbor_visit_share_annual_avg = dplyr::if_else(
      device_counts_row_total_annual_avg > 0,
      neighbor_visit_count_annual_avg / device_counts_row_total_annual_avg, NA_real_))
  r1_29_base |>
    dplyr::mutate(GEOID = r1_29_pad(GEOID, 11), city = as.character(city)) |>
    dplyr::left_join(tract_gs, by = c("GEOID" = "TRACT_GEOID", "city" = "city")) |>
    dplyr::mutate(
      has_greenspace_tract = !is.na(neighbor_visit_count_annual_avg),
      nh_analytic = !is.na(neighbor_visit_count_annual_avg) &
        !is.na(home_device_counts_total_parsed_annual_avg) &
        home_device_counts_total_parsed_annual_avg > 0)
}

r1_29_analytic_nh <- function(dt) {
  o <- OUTCOMES[["nh"]]
  dt <- dt |> dplyr::filter(nh_analytic)
  dt$city <- as.factor(dt$city); dt$neighborhood <- as.factor(dt$neighborhood)
  dt$GEOID11 <- stringr::str_pad(as.character(dt$GEOID), 11, side = "left", pad = "0")
  vars <- c(o$var, "community_severance_index", ADJ_COVARS, "neighborhood", o$offset)
  dt[stats::complete.cases(as.data.frame(dt)[, vars]), ]
}

r1_29_acs2019_file <- function() {
  metro <- c("New York-Newark-Jersey City, NY-NJ-PA", "Los Angeles-Long Beach-Anaheim, CA")
  dest_tab <- readr::read_csv(paste0(r1.generated.folder, "R1_29_nh_destinations_acs.csv"),
                              col_types = readr::cols(empty_polygon = "l", .default = "c")) |>
    dplyr::filter(geom == "acs2019") |>
    dplyr::mutate(univ = ifelse(empty_polygon, "excluded: empty polygon",
                  ifelse(is.na(upstream_cbsa_name), ifelse(grepl("|", cbsa_intersected, fixed = TRUE) |
                           !cbsa_intersected %in% metro, "undetermined: not in upstream reference, other CBSA intersected",
                           "included: not in upstream reference, NY/LA CBSA only"),
                  ifelse(upstream_cbsa_name %in% metro, "included: upstream NY/LA CBSA",
                         "excluded: upstream CBSA other than NY/LA"))),
           in_universe = !startsWith(univ, "excluded"))
  univ_saved <- readr::read_csv(paste0(r1.output.folder, "R1_29_nh_leak_destination_universe.csv"),
                                show_col_types = FALSE) |>
    dplyr::filter(geom == "acs2019", set == "all study-county destinations")
  univ_chk <- dest_tab |> dplyr::count(univ) |>
    dplyr::full_join(univ_saved, by = "univ", suffix = c("", "_saved"))
  stopifnot(!anyDuplicated(dest_tab$GEOID_REF), all(univ_chk$n == univ_chk$n_saved))
  f <- readr::read_csv(paste0(r1.generated.folder, "R1_29_nh_cbg_combined_acs2019.csv"),
                       col_types = readr::cols(GEOID_CBG = "c", TRACT_GEOID = "c", city = "c",
                                               nh_source = "c", .default = "d"))
  stopifnot(all(f$GEOID_CBG %in% dest_tab$GEOID_REF))
  f |> dplyr::semi_join(dest_tab |> dplyr::filter(in_universe), by = c("GEOID_CBG" = "GEOID_REF"))
}

r1_29_study_counties <- c("36005", "36047", "36061", "36081", "36085", "06037")

r1_29_self_cbg <- function() {
  readr::read_csv(paste0(r1.generated.folder, "R1_27_nh_self_origin_cbg_month.csv"),
                  col_types = readr::cols(AREA = "c", source_file = "c", .default = "d")) |>
    dplyr::mutate(AREA = r1_29_pad(AREA, 12)) |>
    dplyr::group_by(AREA) |>
    dplyr::summarise(months = dplyr::n_distinct(MONTH), avg_total = mean(total_parsed),
                     avg_self = mean(self_count), .groups = "drop")
}

r1_29_offsets <- function(f, self_cbg) {
  f <- f |> dplyr::mutate(GEOID_CBG = r1_29_pad(GEOID_CBG, 12), TRACT_GEOID = r1_29_pad(TRACT_GEOID, 11)) |>
    dplyr::filter(substr(GEOID_CBG, 1, 5) %in% r1_29_study_counties) |>
    dplyr::left_join(self_cbg, by = c("GEOID_CBG" = "AREA"))
  stopifnot(!anyNA(f$avg_self), all(f$months == f$months_present),
            all(abs(f$avg_total - f$avg_home_device_counts_total_parsed) < 1e-6))
  list(with_self = f |> dplyr::select(-months, -avg_total, -avg_self),
       without_self = f |> dplyr::mutate(avg_home_device_counts_total_parsed =
                                           avg_home_device_counts_total_parsed - avg_self) |>
         dplyr::select(-months, -avg_total, -avg_self))
}
