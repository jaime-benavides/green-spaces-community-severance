rm(list = ls())

# R1_14_r410_outlier_counts.R
# Purpose: CSI (+/-2 SD) exclusion counts of the original submission for R4.10, read
#          from saved outputs only (no model is fitted, nothing re-estimated):
#          (a) the 117 (Methods) vs 138 (Results) NH counts; (b) per outcome and
#          city, the 08d counts against nobs() of the saved original full-range and
#          +/-2 SD models, and the revision 1 primary model N (full CSI range, no
#          exclusion); (c) the LA 1,108 (Table S3) vs 1,123 (Table 1) totals.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))

rd  <- function(folder, f) readr::read_csv(paste0(folder, f), show_col_types = FALSE)
val <- function(d, m, ct) { v <- d$value[d$metric == m & d$city == ct]; stopifnot(length(v) == 1); v }
tc12 <- rd(r1.output.folder, "R1_12_nh_tract_counts.csv")
t12 <- function(ct, q, v) { x <- tc12[[v]][tc12$city == ct & tc12$quantity == q]; stopifnot(length(x) == 1); x }

# Saved fit for one outcome/city in either version (original = data/generated/)
saved_fit <- function(version, key, ct, kind) {
  if (kind == "trim") { stopifnot(version == "original"); return(r1_original_submitted(key, ct)) }
  path <- OUTCOMES[[key]][[paste0("saved_", kind)]]
  if (version == "original") path <- sub(r1.generated.folder, generated.data.folder, path, fixed = TRUE)
  if (grepl("%s", path, fixed = TRUE)) path <- sprintf(path, tolower(ct))
  m <- readRDS(path)
  if (!inherits(m, "gam")) m <- m[[paste0("fit_city_", tolower(ct))]]
  m
}

# ---- (a) NH: Methods 117 (08d) vs Results 138 (08k), original -------------------
d08_o <- rd(output.folder, "numeric_results_outlier_exclusion_counts.csv")
mk_o  <- rd(output.folder, "numeric_results_misc_counts.csv")
nh <- dplyr::bind_rows(lapply(CITIES, function(ct) {
  eligible   <- val(mk_o, "nh_analytic_sample_n", ct)
  retained   <- val(mk_o, "nh_primary_retained_n_by_city", ct)
  csi_miss   <- t12(ct, "csi_missing", "original")
  out_08d    <- d08_o$Outlier[d08_o$outcome == "Neighboring-home visits" & d08_o$city == ct]
  tibble(city = ct, eligible = eligible, csi_missing = csi_miss,
         outliers_methods_08d = out_08d,
         retained_results_08k = retained,
         excluded_results_08k = eligible - retained,
         outliers_08k = eligible - csi_miss - retained,
         n_full_saved = stats::nobs(saved_fit("original", "nh", ct, "full")),
         n_trim_saved = stats::nobs(saved_fit("original", "nh", ct, "trim")))
}))
nh <- nh |> dplyr::mutate(outliers_saved_models = n_full_saved - n_trim_saved,
                          outliers_08d_minus_08k = outliers_methods_08d - outliers_08k)
nh <- dplyr::bind_rows(nh, nh |> dplyr::summarise(city = "combined", dplyr::across(where(is.numeric), sum)))
gap <- rd(r1.output.folder, "R1_12_nh_1880_vs_1846.csv")
stopifnot(nh$outliers_methods_08d[nh$city == "combined"] == 117,          # Methods line 129
          nh$excluded_results_08k[nh$city == "combined"] == 138,          # 2,018 - 1,880
          nh$excluded_results_08k == nh$csi_missing + nh$outliers_08k,
          nh$outliers_saved_models == nh$outliers_methods_08d,            # 08d = saved fits
          nh$outliers_08d_minus_08k == gap$reference_difference[match(nh$city, gap$city)])

# ---- (b) Counts per outcome and city vs saved models; revision 1 primary N ---------
flow  <- rd(r1.output.folder, "R1_01_sample_flow_by_outcome_city.csv")
lab   <- c(ndvi = "NDVI", distance = "Distance to green space", nh = "Neighboring-home visits")
cnt <- dplyr::bind_rows(lapply(names(lab), function(k) dplyr::bind_rows(lapply(CITIES, function(ct) {
  o <- d08_o[d08_o$outcome == lab[[k]] & d08_o$city == ct, ]
  f <- flow[flow$outcome == k & flow$city == ct, ]
  fo <- stats::nobs(saved_fit("original", k, ct, "full")); to <- stats::nobs(saved_fit("original", k, ct, "trim"))
  fr <- stats::nobs(saved_fit("revision1", k, ct, "full"))
  tibble(outcome = k, city = ct,
         original_08d_outlier = o$Outlier, original_08d_within = o$Within,
         original_saved_full_n = fo, original_saved_trim_n = to,
         original_saved_outliers = fo - to,
         original_08d_within_minus_saved_trim = o$Within - to,
         revision1_saved_full_n = fr,
         revision1_flow_covariates_complete = f$n_covariates_complete)
}))))
stopifnot(cnt$original_saved_outliers == cnt$original_08d_outlier,
          # revision 1 primary model = all complete-case rows (R1_01)
          cnt$revision1_flow_covariates_complete == cnt$revision1_saved_full_n)

# ---- (c) LA 1,108 (Table S3) vs 1,123 (Table 1) ---------------------------------------
tex_n <- function(path) {
  x <- readLines(path, warn = FALSE)
  as.integer(gsub(",", "", regmatches(x, gregexpr("\\(\\$n\\$ = [0-9,]+\\)", x)) |>
                    unlist() |> gsub(pattern = "[^0-9,]", replacement = "")))
}
tab1_n <- function(path) {
  x <- paste(readLines(path, warn = FALSE), collapse = " ")
  as.integer(gsub(",", "", regmatches(x, regexec("LA \\(\\$n\\$ = ([0-9,]+)\\) & NYC \\(\\$n\\$ = ([0-9,]+)\\)", x))[[1]][2:3]))
}
tab1_csi_missing <- function(path) {
  x <- paste(readLines(path, warn = FALSE), collapse = " ")
  as.integer(regmatches(x, regexec("Missing Community Severance Index: LA \\$n\\$ = ([0-9]+), NYC \\$n\\$ = ([0-9]+)", x))[[1]][2:3])
}
s3_tot <- function(path) {          # LA: outlier + within; NYC: high + low + within
  n <- tex_n(path); stopifnot(length(n) == 5); c(sum(n[1:2]), sum(n[3:5]))
}
csi_n <- function(d) sapply(CITIES, function(ct) sum(d$city == ct & !is.na(d$community_severance_index)))
dm_o  <- readRDS(paste0(generated.data.folder, "data_models.rds"))
nh_o  <- readRDS(paste0(generated.data.folder, "data_models_neighbor_visits_annual_average_", NH_PERIOD, ".rds"))
dm_r  <- readRDS(paste0(r1.generated.folder, "data_models.rds"))
t17   <- rd(r1.output.folder, "R1_13_original_only_tracts.csv")
p_s3_o <- paste0(project.folder, "manuscript/tables/supp_table_outlier_geography.tex")
p_t1_o <- paste0(project.folder, "manuscript/tables/table1_descriptives_2019_full_year.tex")
p_t1_r <- paste0(r1.output.folder, "table1_descriptives_2019_full_year.tex")
totals <- tibble(
  city = CITIES,
  original_table_s3_total = s3_tot(p_s3_o),
  original_table1_n = tab1_n(p_t1_o),
  original_table1_csi_missing = tab1_csi_missing(p_t1_o),
  original_data_models_csi_n = unname(csi_n(dm_o)),
  original_nh_dataset_csi_n = unname(csi_n(nh_o)),
  original_only_tracts_with_csi = sapply(CITIES, function(ct) sum(t17$city == ct & t17$csi_non_missing)),
  revision1_table1_n = tab1_n(p_t1_r),
  revision1_table1_csi_missing = tab1_csi_missing(p_t1_r),
  revision1_data_models_csi_n = unname(csi_n(dm_r))) |>
  dplyr::mutate(original_table1_implied_csi_n = original_table1_n - original_table1_csi_missing,
                revision1_table1_implied_csi_n = revision1_table1_n - revision1_table1_csi_missing)
stopifnot(totals$original_table_s3_total == totals$original_data_models_csi_n,
          totals$original_table1_implied_csi_n == totals$original_nh_dataset_csi_n,
          totals$original_table1_implied_csi_n - totals$original_table_s3_total ==
            totals$original_only_tracts_with_csi,
          totals$revision1_table1_implied_csi_n == totals$revision1_data_models_csi_n,
          totals$original_data_models_csi_n == totals$revision1_data_models_csi_n)

# Table S3 outlier / within n vs the saved models (the flag is shared by all outcomes;
# Table S3 counts all data_models tracts with CSI, the distance model has the same CSI set)
s3_parts <- function(path) { n <- tex_n(path)
  tibble(city = CITIES, s3_outliers = c(n[1], n[3] + n[4]), s3_within = c(n[2], n[5])) }
dist <- cnt[cnt$outcome == "distance", ]
fl_d <- flow[flow$outcome == "distance", ]
s3m <- s3_parts(p_s3_o) |> dplyr::mutate(version = "original",
    distance_saved_outliers = dist$original_saved_outliers, distance_saved_trim_n = dist$original_saved_trim_n) |>
  dplyr::mutate(s3_within_minus_distance_trim = s3_within - distance_saved_trim_n,
                distance_csi_tracts_with_incomplete_covariates =
                  (fl_d$n_csi_non_missing - fl_d$n_covariates_complete)[match(city, fl_d$city)]) |>
  dplyr::relocate(version)
stopifnot(s3m$s3_outliers == s3m$distance_saved_outliers,
          s3m$s3_within_minus_distance_trim == s3m$distance_csi_tracts_with_incomplete_covariates)

r1_write_csv(nh,     "R1_14_nh_117_vs_138.csv")
r1_write_csv(s3m,    "R1_14_table_s3_vs_saved_models.csv")
r1_write_csv(cnt,    "R1_14_outlier_counts_vs_saved_models.csv")
r1_write_csv(totals, "R1_14_table_s3_vs_table1_totals.csv")
print(as.data.frame(nh)); print(as.data.frame(cnt)); print(as.data.frame(totals))
