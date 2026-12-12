rm(list = ls())

# R1_17_r42_exposure_assignment.R
# Purpose: R4.2 audit of NH exposure assignment, from saved datasets and fits
#          (no model is fitted): (a) CSI of each NH row equals the CSI of the same
#          tract in data_models.rds; (b) CSI of tracts common to the original and
#          revision 1 NH datasets; (c) the tract NH count and offset equal the sum
#          over that tract's own green-space destination CBGs (repeats the
#          R1_29_nh_helpers.R aggregation from the acs2019 CBG file with the
#          offset without self, R1_29e); (d) CSI term, offset and N of the saved
#          primary NH fits.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))
source(paste0(project.folder, "code_github/revision1/R1_29_nh_helpers.R"))

pad <- function(x, w) stringr::str_pad(gsub("[^0-9]", "", as.character(x)), w, "left", "0")
nh_file <- paste0("data_models_neighbor_visits_annual_average_", NH_PERIOD, ".rds")
prep <- function(x) sf::st_drop_geometry(x) |> as.data.frame() |>
  dplyr::mutate(GEOID = pad(GEOID, 11), city = as.character(city))
nh_r <- prep(readRDS(paste0(r1.generated.folder, nh_file)))
dm_r <- prep(readRDS(paste0(r1.generated.folder, "data_models.rds")))
nh_o <- prep(readRDS(paste0(generated.data.folder, nh_file)))
same <- function(a, b) (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & abs(a - b) < 1e-12)

# ---- (a) Revision 1: NH-row CSI = data_models CSI of the same tract ----------
a <- dplyr::inner_join(nh_r[, c("GEOID", "city", "community_severance_index")],
                       dm_r[, c("GEOID", "city", "community_severance_index")],
                       by = c("GEOID", "city"), suffix = c("_nh", "_dm"))
csi_r <- a |> dplyr::group_by(city) |> dplyr::summarise(
  nh_rows = dplyr::n(),
  csi_equal = sum(same(community_severance_index_nh, community_severance_index_dm)),
  .groups = "drop")
stopifnot(nrow(a) == nrow(nh_r), nrow(nh_r) == nrow(dm_r), !anyDuplicated(nh_r[, c("GEOID", "city")]),
          csi_r$csi_equal == csi_r$nh_rows)

# ---- (b) Original vs revision 1 NH datasets, common tracts -------------------
b <- dplyr::inner_join(nh_o[, c("GEOID", "city", "community_severance_index")],
                       nh_r[, c("GEOID", "city", "community_severance_index")],
                       by = c("GEOID", "city"), suffix = c("_o", "_r"))
csi_or <- b |> dplyr::group_by(city) |> dplyr::summarise(
  common_tracts = dplyr::n(),
  csi_identical = sum(same(community_severance_index_o, community_severance_index_r)),
  csi_differs = common_tracts - csi_identical, .groups = "drop")

# ---- (c) Tract NH count and offset = sum over the tract's green-space CBGs ---
# acs2019 CBG file in the destination universe, offset without self (R1_29e)
cbg <- r1_29_offsets(r1_29_acs2019_file(), r1_29_self_cbg())$without_self |>
  dplyr::filter(months_present == 12) |>
  dplyr::mutate(GEOID_CBG = pad(GEOID_CBG, 12), TRACT_GEOID = pad(TRACT_GEOID, 11))
flag <- readRDS(paste0(r1.generated.folder, "nh_cbg_has_greenspace_2019.rds"))
gs <- cbg |> dplyr::inner_join(flag[flag$has_greenspace, c("GEOID_CBG", "city")],
                               by = c("GEOID_CBG", "city"))
agg <- gs |> dplyr::group_by(GEOID = TRACT_GEOID, city) |> dplyr::summarise(
  nh_sum = sum(avg_neighbor_home_device_counts, na.rm = TRUE),
  offset_sum = sum(avg_home_device_counts_total_parsed, na.rm = TRUE),
  n_dest_cbg = dplyr::n(), .groups = "drop")
el <- nh_r[!is.na(nh_r$neighbor_visit_count_annual_avg), ] |> dplyr::left_join(agg, by = c("GEOID", "city"))
outc <- el |> dplyr::group_by(city) |> dplyr::summarise(
  eligible_tracts = dplyr::n(),
  nh_equals_own_cbg_sum = sum(abs(neighbor_visit_count_annual_avg - nh_sum) < 1e-8, na.rm = TRUE),
  offset_equals_own_cbg_sum = sum(abs(home_device_counts_total_parsed_annual_avg - offset_sum) < 1e-8, na.rm = TRUE),
  dest_cbg_min = min(n_dest_cbg), dest_cbg_median = stats::median(n_dest_cbg), dest_cbg_max = max(n_dest_cbg),
  .groups = "drop")
stopifnot(all(substr(cbg$GEOID_CBG, 1, 11) == cbg$TRACT_GEOID),   # destination CBG nests in its tract
          outc$nh_equals_own_cbg_sum == outc$eligible_tracts,
          outc$offset_equals_own_cbg_sum == outc$eligible_tracts)

# ---- (d) Saved primary NH fits (full CSI range) -------------------------------
fits <- dplyr::bind_rows(lapply("full", function(k) dplyr::bind_rows(lapply(CITIES, function(ct) {
  m <- r1_saved("nh", ct, k)
  f <- paste(deparse(stats::formula(m)), collapse = " ")
  tibble(sample = "full_range", city = ct, formula = gsub("\\s+", " ", f),
         csi_smooth = grepl("s(community_severance_index", f, fixed = TRUE),
         offset_log_total_parsed = grepl("offset(log(home_device_counts_total_parsed_annual_avg))", f, fixed = TRUE),
         n_model = stats::nobs(m))
}))))
stopifnot(fits$csi_smooth, fits$offset_log_total_parsed)
n_fit <- function(smp) fits$n_model[fits$sample == smp]

counts <- tibble(city = c(CITIES, "combined"),
  tracts = c(sapply(CITIES, function(ct) sum(nh_r$city == ct)), nrow(nh_r)),
  nh_eligible = c(outc$eligible_tracts, sum(outc$eligible_tracts)),
  model_n_full_range = c(n_fit("full_range"), sum(n_fit("full_range")))) |>
  dplyr::mutate(pct_eligible = 100 * nh_eligible / tracts)
nh_a <- r1_analytic("nh")
stopifnot(counts$tracts[3] == nrow(dm_r), counts$nh_eligible[3] == sum(!is.na(nh_r$neighbor_visit_count_annual_avg)),
          counts$model_n_full_range[3] == nrow(nh_a))

r1_write_csv(csi_r,  "R1_17_nh_csi_equals_data_models.csv")
r1_write_csv(csi_or, "R1_17_nh_csi_original_vs_revision1.csv")
r1_write_csv(outc,   "R1_17_nh_outcome_own_destination_cbgs.csv")
r1_write_csv(fits,   "R1_17_nh_primary_fit_terms.csv")
r1_write_csv(counts, "R1_17_nh_counts.csv")
print(as.data.frame(csi_r)); print(as.data.frame(csi_or)); print(as.data.frame(outc))
print(as.data.frame(fits[, -3])); print(as.data.frame(counts))
