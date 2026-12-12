rm(list = ls())

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))

# Revision 1 run: reads the saved ICE Q1/Q5 models; inputs and outputs in the
# revision1 folders. No sample is rebuilt.
generated.data.folder <- paste0(generated.data.folder, "revision1/")
output.folder         <- paste0(output.folder, "revision1/")

library(mgcv)
library(dplyr)
library(tibble)
library(readr)

# 08h_extract_ice_distance_quartile_contrasts.R
# Purpose: Quantifies the CSI-distance-to-green-space slope within each ICE
#          stratum (Q1 vs Q5) per city, for the Secondary analysis text.


# extract_csi_lpblock() and compute_csi_contrast_se() come from functions.R

compute_q75_q25_ratio <- function(model, dt_stratum, ice_stratum_label, city_label) {

  if (is.null(model)) {
    warning("Model is NULL for ", ice_stratum_label, " ", city_label, " — skipping.")
    return(NULL)
  }

  csi <- dt_stratum$community_severance_index[!is.na(dt_stratum$community_severance_index)]
  q25 <- as.numeric(quantile(csi, 0.25))
  q50 <- as.numeric(quantile(csi, 0.50))
  q75 <- as.numeric(quantile(csi, 0.75))

  adj_cols <- c("pop_dens", "perc.black", "perc.hisp", "perc.pov", "building_density")
  means <- setNames(
    lapply(adj_cols, function(v) {
      if (v %in% names(dt_stratum)) mean(dt_stratum[[v]], na.rm = TRUE) else NA_real_
    }),
    adj_cols
  )

  ref_neigh <- levels(model$model$neighborhood)[1]

  template <- data.frame(
    community_severance_index = NA_real_,
    pop_dens         = means[["pop_dens"]],
    perc.black       = means[["perc.black"]],
    perc.hisp        = means[["perc.hisp"]],
    perc.pov         = means[["perc.pov"]],
    building_density = means[["building_density"]],
    neighborhood     = ref_neigh,
    stringsAsFactors = FALSE
  )

  lp_at  <- extract_csi_lpblock(model, c(q25, q50, q75), template)
  lp_cen <- extract_csi_lpblock(model, rep(q50, 3), template)

  x_mat <- lp_at$X - lp_cen$X  # rows: Q25-Q50, Q50-Q50 (=0), Q75-Q50

  beta_csi <- coef(model)[lp_at$coef_names]
  v_csi    <- vcov(model)[lp_at$coef_names, lp_at$coef_names, drop = FALSE]

  fit_all <- as.numeric(x_mat %*% beta_csi)

  est_lp <- c(
    q50_q25 = -fit_all[1],
    q75_q50 =  fit_all[3],
    q75_q25 =  fit_all[3] - fit_all[1]
  )
  se_lp <- c(
    q50_q25 = compute_csi_contrast_se(x_mat, v_csi, i = 2, j = 1),
    q75_q50 = compute_csi_contrast_se(x_mat, v_csi, i = 3, j = 2),
    q75_q25 = compute_csi_contrast_se(x_mat, v_csi, i = 3, j = 1)
  )
  lo_lp <- est_lp - 1.96 * se_lp
  hi_lp <- est_lp + 1.96 * se_lp

  edf <- summary(model)$s.table["s(community_severance_index)", "edf"]

  tibble(
    ice_stratum = ice_stratum_label,
    city        = city_label,
    n_tracts    = nrow(dt_stratum),
    csi_q25     = round(q25, 3),
    csi_q75     = round(q75, 3),
    edf         = round(edf, 3),
    contrast    = c("Q50_vs_Q25", "Q75_vs_Q50", "Q75_vs_Q25"),
    ratio       = round(exp(est_lp), 4),
    ci_low_95   = round(exp(lo_lp), 4),
    ci_high_95  = round(exp(hi_lp), 4)
  )
}

# =============================================================================
# Load the saved Q1/Q5-stratified proximity models (07c rerun) and compute the
# contrasts per city on each model's own rows (model$model)
# =============================================================================

fits <- readRDS(paste0(generated.data.folder, "greenspace_ice_q1_q5_fit.rds"))

results_all <- bind_rows(
  compute_q75_q25_ratio(
    fits$q1$fit_city_la, fits$q1$fit_city_la$model,
    "Q1 (Most Disadvantaged)", "LA"
  ),
  compute_q75_q25_ratio(
    fits$q1$fit_city_nyc, fits$q1$fit_city_nyc$model,
    "Q1 (Most Disadvantaged)", "NYC"
  ),
  compute_q75_q25_ratio(
    fits$q5$fit_city_la, fits$q5$fit_city_la$model,
    "Q5 (Most Advantaged)", "LA"
  ),
  compute_q75_q25_ratio(
    fits$q5$fit_city_nyc, fits$q5$fit_city_nyc$model,
    "Q5 (Most Advantaged)", "NYC"
  )
) |>
  dplyr::arrange(city, ice_stratum, contrast)

print(results_all, n = Inf)

write_csv(results_all,
          paste0(output.folder, "numeric_results_ice_distance_quartile_contrasts.csv"))

message("Saved: output/numeric_results_ice_distance_quartile_contrasts.csv")
