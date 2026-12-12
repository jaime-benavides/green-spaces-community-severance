rm(list = ls())

# R1_22_distance_zero_audit.R
# Purpose: Read-only audit of the zero-distance tracts and the R1_06 zero-distance
#          sensitivity outputs. No model is fitted. Reads the Step 3 distance
#          files, the original and revision1 data_models.rds, the saved distance
#          models, the 08c and 08k outputs (original and revision1) and the R1_06
#          outputs; writes Supplementary Table S7 (zero distances).

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))

key   <- "distance"
orig.generated.folder <- sub("revision1/$", "", r1.generated.folder)
orig.output.folder    <- sub("revision1/$", "", r1.output.folder)
pad11 <- function(x) stringr::str_pad(as.character(x), 11, side = "left", pad = "0")

# ---- 1. Freshness: R1_06 outputs newer than their inputs ---------------------
r106_out <- paste0(r1.output.folder, c("R1_06_zero_distance_counts.csv",
                                       "R1_06_zero_sensitivity_contrasts.csv"))
r106_in  <- c(paste0(r1.generated.folder, "data_models.rds"),
              OUTCOMES[[key]]$saved_full,
              paste0(project.folder, "code_github/revision1/R1_00_helpers.R"),
              paste0(functions.folder, "functions.R"),
              paste0(project.folder, "code_github/revision1/R1_06_distance_zero_sensitivity.R"))
fresh <- tibble(file = c(r106_out, r106_in),
                role = rep(c("R1_06 output", "R1_06 input"), c(length(r106_out), length(r106_in))),
                mtime = file.mtime(c(r106_out, r106_in)))
stopifnot(!anyNA(fresh$mtime),
          min(fresh$mtime[fresh$role == "R1_06 output"]) > max(fresh$mtime[fresh$role == "R1_06 input"]))
fresh$file <- sub(project.folder, "", fresh$file, fixed = TRUE)
r1_write_csv(fresh, "R1_22_freshness.csv")

# ---- 2. Zero distances by stage ------------------------------------------------
# Step 3 distance files (all tracts, before the 05 merge)
step3 <- dplyr::bind_rows(lapply(c(LA = "la", NYC = "nyc"), function(c)
  readRDS(paste0(orig.generated.folder, "cs_access_euclidean_", c, ".rds"))), .id = "city") |>
  mutate(GEOID11 = pad11(GEOID))
stopifnot(!anyDuplicated(step3[, c("city", "GEOID11")]), !anyNA(step3$closest_greenspace))

dm_orig <- readRDS(paste0(orig.generated.folder, "data_models.rds")) |> mutate(GEOID11 = pad11(GEOID))
dm_r1   <- readRDS(paste0(r1.generated.folder, "data_models.rds"))   |> mutate(GEOID11 = pad11(GEOID))
# revision1 data_models carries the original distance values unchanged
chk <- dplyr::inner_join(dm_orig[, c("GEOID11", "city", "closest_greenspace")],
                         dm_r1[, c("GEOID11", "city", "closest_greenspace")],
                         by = c("GEOID11", "city"), suffix = c("_orig", "_r1"))
stopifnot(nrow(chk) == nrow(dm_orig), nrow(chk) == nrow(dm_r1),
          identical(is.na(chk$closest_greenspace_orig), is.na(chk$closest_greenspace_r1)),
          all(chk$closest_greenspace_orig == chk$closest_greenspace_r1, na.rm = TRUE))
# data_models distance equals the Step 3 distance for every merged tract
chk3 <- dplyr::inner_join(dm_r1[!is.na(dm_r1$closest_greenspace), c("GEOID11", "city", "closest_greenspace")],
                          step3[, c("GEOID11", "city", "closest_greenspace")],
                          by = c("GEOID11", "city"), suffix = c("_dm", "_step3"))
stopifnot(nrow(chk3) == sum(!is.na(dm_r1$closest_greenspace)),
          all(abs(chk3$closest_greenspace_dm - chk3$closest_greenspace_step3) < 1e-9))

full <- r1_analytic(key, zero_eps = 1)          # complete cases, full CSI range (primary)
stage_n <- function(d, stage, zero) d |> group_by(city) |>
  summarise(n = n(), n_zero = sum(zero(pick(everything()))), .groups = "drop") |>
  mutate(stage = stage, city = as.character(city))
stages <- dplyr::bind_rows(
  stage_n(step3, "1_step3_distance_file_all_tracts", function(d) d$closest_greenspace == 0),
  stage_n(dm_r1 |> filter(!is.na(closest_greenspace)), "2_data_models_non_missing_distance",
          function(d) d$closest_greenspace == 0),
  stage_n(full, "3_complete_case_full_range_primary", function(d) d$closest_greenspace_raw == 0)) |>
  mutate(pct_zero = round(100 * n_zero / n, 2)) |>
  select(stage, city, n, n_zero, pct_zero) |> arrange(city, stage)

# Checks against 08k (Methods count, original and revision1) and R1_06 counts
misc_r1   <- readr::read_csv(paste0(r1.output.folder, "numeric_results_misc_counts.csv"), show_col_types = FALSE)
misc_orig <- readr::read_csv(paste0(orig.output.folder, "numeric_results_misc_counts.csv"), show_col_types = FALSE)
r106_cnt  <- readr::read_csv(r106_out[1], show_col_types = FALSE)
for (ct in CITIES) {
  s2 <- stages$n_zero[stages$city == ct & stages$stage == "2_data_models_non_missing_distance"]
  stopifnot(s2 == misc_r1$value[misc_r1$metric == "gamma_zero_distance_reassigned_n" & misc_r1$city == ct],
            s2 == misc_orig$value[misc_orig$metric == "gamma_zero_distance_reassigned_n" & misc_orig$city == ct])
  st <- "3_complete_case_full_range_primary"
  r <- r106_cnt[r106_cnt$city == ct & r106_cnt$sample == "full_range", ]
  stopifnot(nrow(r) == 1,
            r$n_analytic      == stages$n[stages$city == ct & stages$stage == st],
            r$n_zero_distance == stages$n_zero[stages$city == ct & stages$stage == st])
}
stopifnot(nrow(r106_cnt) == length(CITIES))
r1_write_csv(stages, "R1_22_zero_counts_by_stage.csv")

# ---- 3. Where each zero-distance tract leaves the sample, and centroid type -----
vars_cc <- c("closest_greenspace", "community_severance_index", ADJ_COVARS, "neighborhood")
dm_df <- as.data.frame(dm_r1)
zero_tracts <- step3 |> filter(closest_greenspace == 0) |>
  select(city, GEOID11, centroid_type, n_points) |>
  left_join(dm_df |> select(GEOID11, city, closest_greenspace) |>
              mutate(in_data_models = TRUE), by = c("GEOID11", "city")) |>
  mutate(in_data_models = !is.na(in_data_models),
         in_full = GEOID11 %in% full$GEOID11[full$closest_greenspace_raw == 0])
miss_vars <- vapply(seq_len(nrow(zero_tracts)), function(i) {
  if (!zero_tracts$in_data_models[i]) return(NA_character_)
  r <- dm_df[dm_df$GEOID11 == zero_tracts$GEOID11[i] & dm_df$city == zero_tracts$city[i], vars_cc]
  stopifnot(nrow(r) == 1)
  v <- names(r)[is.na(unlist(r))]
  if (length(v)) paste(v, collapse = ";") else ""
}, character(1))
zero_tracts$missing_model_vars <- miss_vars
zero_tracts <- zero_tracts |> mutate(stage_lost = dplyr::case_when(
  !in_data_models ~ "not_in_data_models",
  !in_full        ~ "complete_case",
  TRUE            ~ "in_primary_model"))
stopifnot(all((zero_tracts$stage_lost == "complete_case") == (zero_tracts$missing_model_vars != "" &
                                                               !is.na(zero_tracts$missing_model_vars))))
r1_write_csv(zero_tracts |> select(city, GEOID11, centroid_type, n_points, stage_lost, missing_model_vars),
             "R1_22_zero_distance_tracts.csv")

zero_summary <- zero_tracts |>
  count(city, stage_lost, centroid_type, missing_model_vars, name = "n_tracts") |>
  arrange(city, stage_lost)
for (ct in CITIES) {
  n_st <- sum(zero_tracts$city == ct & zero_tracts$stage_lost == "in_primary_model")
  stopifnot(n_st == stages$n_zero[stages$city == ct & stages$stage == "3_complete_case_full_range_primary"])
}
r1_write_csv(zero_summary, "R1_22_zero_distance_attrition.csv")

# Centroid type (Step 3: population-weighted, or geometric fallback when no 2020
# population centre falls in the tract) and number of points averaged per tract
# (n_points) for all tracts in each model sample
ctype <- step3 |> select(city, GEOID11, centroid_type, n_points)
centroid_by_sample <- dplyr::bind_rows(
  dm_r1 |> filter(!is.na(closest_greenspace)) |> mutate(sample = "data_models_non_missing_distance"),
  full |> mutate(sample = "full_range", city = as.character(city))) |>
  select(city, GEOID11, sample, closest_greenspace) |>
  left_join(ctype, by = c("city", "GEOID11"))
stopifnot(!anyNA(centroid_by_sample$centroid_type), !anyNA(centroid_by_sample$n_points),
          all(centroid_by_sample$n_points[centroid_by_sample$centroid_type == "geometric"] == 1))
centroid_by_sample <- centroid_by_sample |>
  count(city, sample, centroid_type, n_points, name = "n_tracts") |>
  arrange(city, sample, centroid_type, n_points)
r1_write_csv(centroid_by_sample, "R1_22_centroid_type_by_sample.csv")

# ---- 4. R1_06 contrasts: checks, quartile basis, own-row quartiles --------------
ctr <- readr::read_csv(r106_out[2], show_col_types = FALSE)
q08c_r1   <- readr::read_csv(paste0(r1.output.folder, "numeric_results_quartile_contrasts.csv"), show_col_types = FALSE) |>
  filter(outcome == "closest_greenspace", contrast == "Q75_vs_Q25")
q08c_orig <- readr::read_csv(paste0(orig.output.folder, "numeric_results_quartile_contrasts.csv"), show_col_types = FALSE) |>
  filter(outcome == "closest_greenspace", contrast == "Q75_vs_Q25")
basis <- list()
for (ct in CITIES) for (smp in "full_range") {
  b  <- full |> filter(city == ct)
  bx <- b |> filter(closest_greenspace_raw > 0)
  m1 <- r1_saved(key, ct, "full")
  stopifnot(nobs(m1) == nrow(b),
            isTRUE(all.equal(sort(m1$model$community_severance_index), sort(b$community_severance_index))))
  qb <- unname(quantile(b$community_severance_index,  c(.25, .75)))
  qx <- unname(quantile(bx$community_severance_index, c(.25, .75)))
  rows <- ctr[ctr$city == ct & ctr$sample == smp, ]
  stopifnot(nrow(rows) == 4,
            all(abs(rows$csi_q25 - qb[1]) < 1e-12), all(abs(rows$csi_q75 - qb[2]) < 1e-12),
            all(rows$n[rows$specification != "zero_distance_excluded"] == nrow(b)),
            rows$n[rows$specification == "zero_distance_excluded"] == nrow(bx))
  # 1 m row equals the 08c primary contrast (Table S2)
  r8 <- q08c_r1[q08c_r1$city == ct, ]
  r1m <- rows[rows$specification == "zero_replaced_1m", ]
  stopifnot(nrow(r8) == 1, abs(r8$csi_q25 - qb[1]) < 1e-5, abs(r8$csi_q75 - qb[2]) < 1e-5,
            abs(r1m$estimate - r8$estimate) < 6e-5, abs(r1m$ci_low - r8$ci_low_95) < 6e-5,
            abs(r1m$ci_high - r8$ci_high_95) < 6e-5)
  basis[[length(basis) + 1]] <- tibble(
    city = ct, sample = smp, n_with_zeros = nrow(b), n_zero_excluded = nrow(bx),
    csi_q25_used_all_specs = qb[1], csi_q75_used_all_specs = qb[2],
    csi_q25_own_rows_zero_excluded = qx[1], csi_q75_own_rows_zero_excluded = qx[2],
    shift_q25 = qx[1] - qb[1], shift_q75 = qx[2] - qb[2])
}
r1_write_csv(dplyr::bind_rows(basis), "R1_22_quartile_basis.csv")

# ---- 5. Sensitivity summary (2 dp, as reported) and differences vs 1 m -----------
f2 <- function(x) formatC(round(x, 2), format = "f", digits = 2)
sens <- ctr |> group_by(city, sample) |>
  mutate(log_ratio_minus_1m = link_est - link_est[specification == "zero_replaced_1m"],
         pct_change_vs_1m   = round(100 * (exp(log_ratio_minus_1m) - 1), 2)) |>
  ungroup() |>
  transmute(city, sample, specification, n, csi_q25, csi_q75,
            estimate = round(estimate, 4), ci_low = round(ci_low, 4), ci_high = round(ci_high, 4),
            p_value = signif(p_value, 3), ci_excludes_1 = ci_high < 1 | ci_low > 1,
            pct_change_vs_1m, smooth_edf = round(smooth_edf, 2),
            reported_2dp = paste0(f2(estimate), " (", f2(ci_low), ", ", f2(ci_high), ")"))
stopifnot(nrow(sens) == 4 * length(CITIES))
r1_write_csv(sens, "R1_22_zero_sensitivity_summary.csv")

# Supplementary table (LaTeX), same rows and note as Table R5 (checked R1_06 contrasts)
fmt_n <- function(x) formatC(x, format = "d", big.mark = ",")
tab_lab <- c(zero_replaced_0.1m = "Replace with 0.1 m", zero_replaced_1m = "Replace with 1 m (primary)",
             zero_replaced_10m = "Replace with 10 m", zero_distance_excluded = "Exclude zero-distance tracts")
stopifnot(setequal(names(tab_lab), unique(ctr$specification)))
get_r <- function(ct, s) { r <- ctr[ctr$city == ct & ctr$sample == "full_range" & ctr$specification == s, ]
                           stopifnot(nrow(r) == 1); r }
tab_rows <- vapply(names(tab_lab), function(s) paste0(tab_lab[[s]], " & ", paste(vapply(CITIES, function(ct) {
  r <- get_r(ct, s); paste0(f2(r$estimate), " (", f2(r$ci_low), ", ", f2(r$ci_high), ")") }, ""), collapse = " & "),
  " \\\\"), "")
n_rep <- vapply(CITIES, function(ct) { n <- unique(vapply(names(tab_lab)[1:3], function(s) get_r(ct, s)$n, 0))
                                       stopifnot(length(n) == 1); n }, 0)
n_exc <- vapply(CITIES, function(ct) get_r(ct, "zero_distance_excluded")$n, 0)
stopifnot(identical(CITIES, c("LA", "NYC")))
tex <- c(
  "\\begin{tableorg}[h]", "\\centering",
  "\\caption{Sensitivity of CSI--distance associations to the treatment of zero distances in Los Angeles and New York City.\\label{tab:supp_zero_distance}}",
  "\\footnotesize",
  "\\begin{tabular}{@{}lrr@{}}",
  "\\toprule",
  paste0("Zero-distance treatment & ", paste0(CITIES, " ratio (95\\% CI)", collapse = " & "), " \\\\"),
  "\\midrule",
  unname(tab_rows),
  "\\bottomrule", "\\end{tabular}", "\\par\\vspace{0.5em}",
  paste0("{\\footnotesize Note: Values are ratios of predicted mean distance (95\\% CI), comparing CSI at the 75th ",
         "versus 25th percentile. Sample sizes were ", fmt_n(n_rep[["LA"]]), " in LA and ", fmt_n(n_rep[["NYC"]]),
         " in NYC for the zero-replacement specifications, and ", fmt_n(n_exc[["LA"]]), " and ", fmt_n(n_exc[["NYC"]]),
         ", respectively, after excluding zero-distance tracts. All models included the full CSI range and used ",
         "the same CSI quartile values within each city.}"),
  "\\end{tableorg}")
writeLines(tex, paste0(r1.output.folder, "supp_table_zero_distance.tex"))

# ---- 6. Submitted (original 08c) vs revision1 primary 1 m contrast ----------------
cmp <- dplyr::inner_join(
  q08c_orig |> select(city, csi_q25, csi_q75, estimate, ci_low_95, ci_high_95),
  q08c_r1   |> select(city, csi_q25, csi_q75, estimate, ci_low_95, ci_high_95),
  by = "city", suffix = c("_submitted", "_revision1")) |>
  mutate(reported_submitted = paste0(f2(estimate_submitted), " (", f2(ci_low_95_submitted), ", ",
                                     f2(ci_high_95_submitted), ")"),
         reported_revision1 = paste0(f2(estimate_revision1), " (", f2(ci_low_95_revision1), ", ",
                                     f2(ci_high_95_revision1), ")"))
stopifnot(nrow(cmp) == 2)
r1_write_csv(cmp, "R1_22_submitted_vs_revision1_primary.csv")

print(as.data.frame(stages)); print(as.data.frame(zero_summary))
print(as.data.frame(dplyr::bind_rows(basis))); print(as.data.frame(sens)); print(as.data.frame(cmp))
