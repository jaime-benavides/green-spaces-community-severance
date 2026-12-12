rm(list = ls())

# R1_02_full_range_influence.R
# Purpose: Leverage and Cook's distance for the primary models (full CSI range; R3.9,
#          R4.4); CSI Q75-vs-Q25 contrasts and curves of the saved primary models, with
#          a check against Supplementary Table S2 (08c). NH: primary NH model (R1_29e
#          dataset, fitted by R1_rerun_07). No model is refitted.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))

contrast_rows <- list(); influence_rows <- list(); top_rows <- list(); curve_rows <- list()
check_rows <- list(); recon_rows <- list()
s2_all <- readr::read_csv(paste0(r1.output.folder, "numeric_results_quartile_contrasts.csv"), show_col_types = FALSE)

for (key in names(OUTCOMES)) {
  for (ct in CITIES) {
    d <- r1_analytic(key) |> filter(city == ct)
    m <- r1_saved(key, ct, "full")   # saved primary model (R1_rerun_05 / R1_rerun_07)

    # Check: the saved primary model was fitted on the rows used here
    same_rows <- nobs(m) == nrow(d) &&
      isTRUE(all.equal(as.numeric(m$model$community_severance_index), d$community_severance_index))
    check_rows[[length(check_rows) + 1]] <- tibble(
      outcome = key, city = ct, n_saved_model = nobs(m), n_data = nrow(d), csi_rows_identical = same_rows)
    stopifnot(same_rows)

    q  <- unname(quantile(d$community_severance_index, c(.25, .5, .75)))
    tm <- r1_template(m, d, key)
    con <- dplyr::bind_cols(
      tibble(outcome = key, city = ct, n = nobs(m), csi_q25 = q[1], csi_q75 = q[3]),
      r1_csi_contrast(m, tm, q[3], q[1]),
      r1_smooth_stats(m) |> dplyr::rename_with(~ paste0("smooth_", .x)))
    contrast_rows[[length(contrast_rows) + 1]] <- con
    grid <- seq(min(d$community_severance_index), max(d$community_severance_index), length.out = 100)
    curve_rows[[length(curve_rows) + 1]] <- dplyr::bind_cols(
      tibble(outcome = key, city = ct), r1_curve(m, tm, grid, q[2]))

    # Reconciliation with Supplementary Table S2 (numeric_results_quartile_contrasts.csv, 08c)
    s2 <- s2_all |> filter(outcome == OUTCOMES[[key]]$csi_outcome, city == as.character(ct),
                           contrast == "Q75_vs_Q25")
    stopifnot(nrow(s2) == 1)
    recon_rows[[length(recon_rows) + 1]] <- tibble(
      outcome = key, city = ct, table_s2_q25 = s2$csi_q25, table_s2_q75 = s2$csi_q75,
      table_s2_estimate = s2$estimate, table_s2_low = s2$ci_low_95, table_s2_high = s2$ci_high_95,
      this_script_q25 = con$csi_q25, this_script_q75 = con$csi_q75,
      this_script_estimate = con$estimate, this_script_low = con$ci_low, this_script_high = con$ci_high)

    # Influence diagnostics of the saved primary model
    hat <- as.numeric(influence(m)); ck <- as.numeric(cooks.distance(m))
    n <- length(hat); p_eff <- sum(hat)
    hat_flag <- hat > 2 * p_eff / n; ck_flag <- ck > 4 / n
    influence_rows[[length(influence_rows) + 1]] <- tibble(
      outcome = key, city = ct, n = n, sum_hat = p_eff,
      hat_median = median(hat), hat_max = max(hat), n_hat_gt_2p_over_n = sum(hat_flag),
      cooks_median = median(ck), cooks_max = max(ck),
      n_cooks_gt_4_over_n = sum(ck_flag), n_cooks_gt_1 = sum(ck > 1))
    top <- order(ck, decreasing = TRUE)[1:10]
    top_rows[[length(top_rows) + 1]] <- tibble(
      outcome = key, city = ct, rank = 1:10, GEOID11 = d$GEOID11[top],
      csi = d$community_severance_index[top], leverage = hat[top], cooks_distance = ck[top])
  }
}

recon <- dplyr::bind_rows(recon_rows)
r1_write_csv(dplyr::bind_rows(contrast_rows),  "R1_02_primary_contrasts.csv")
r1_write_csv(dplyr::bind_rows(influence_rows), "R1_02_influence_summary.csv")
r1_write_csv(dplyr::bind_rows(top_rows),       "R1_02_top10_cooks_by_model.csv")
r1_write_csv(dplyr::bind_rows(curve_rows),     "R1_02_primary_curves.csv")
r1_write_csv(dplyr::bind_rows(check_rows),     "R1_02_check_saved_model_rows.csv")
r1_write_csv(recon,                            "R1_02_check_vs_table_s2.csv")

print(as.data.frame(dplyr::bind_rows(check_rows)))
print(as.data.frame(recon), digits = 5)
print(as.data.frame(dplyr::bind_rows(influence_rows)))
