rm(list = ls())

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))

# Revision 1 run: reads the saved ICE Q1/Q5 models and the 08c quartiles;
# inputs and outputs in the revision1 folders. No sample is rebuilt.
generated.data.folder <- paste0(generated.data.folder, "revision1/")
output.folder         <- paste0(output.folder, "revision1/")

library(mgcv)
library(dplyr)
library(tibble)
library(readr)

# 08i_extract_ice_effect_modification_contrasts.R
# Purpose: Quantifies the Q1-vs-Q5 ICE gap for each outcome and city at CSI
#          Q25/Q50/Q75. Diagnostic only — not cited in the manuscript.


# =============================================================================
# Helper: intercept + s(CSI) lpmatrix block (all other covariates at 0)
# =============================================================================

extract_intercept_csi_lpblock <- function(model, csi_at, newdata_template) {
  nd <- newdata_template[rep(1L, length(csi_at)), ]
  nd$community_severance_index <- csi_at
  rownames(nd) <- NULL

  Xp <- mgcv::predict.gam(model, newdata = nd, type = "lpmatrix")

  keep_cols <- c(
    "(Intercept)",
    grep("s(community_severance_index)", colnames(Xp), fixed = TRUE, value = TRUE)
  )
  keep_cols <- intersect(keep_cols, colnames(Xp))

  list(X = Xp[, keep_cols, drop = FALSE], coef_names = keep_cols)
}


# =============================================================================
# Main function: Q1 vs Q5 gap at Q25/Q50/Q75 of pooled city CSI, one outcome
# =============================================================================

compute_ice_gap_contrasts <- function(mod_q1, mod_q5, csi_quartiles,
                                       outcome_label, city_label,
                                       offset_var = NULL) {

  if (is.null(mod_q1) || is.null(mod_q5)) {
    warning("Missing Q1 or Q5 model for ", outcome_label, " ", city_label)
    return(NULL)
  }

  # newdata template: adjustment covariates at the stratum's own means
  # (rather than zero), matching the convention in gam_reference_level()
  # (functions.R) used to render Figure 4 / fig:ice_combined
  adj_cols <- c("pop_dens", "perc.black", "perc.hisp", "perc.pov", "building_density")

  build_template <- function(model) {
    dt <- model$model
    ref_neigh <- levels(dt$neighborhood)[1]
    tmpl <- data.frame(
      community_severance_index = NA_real_,
      pop_dens         = mean(dt$pop_dens, na.rm = TRUE),
      perc.black       = mean(dt$perc.black, na.rm = TRUE),
      perc.hisp        = mean(dt$perc.hisp, na.rm = TRUE),
      perc.pov         = mean(dt$perc.pov, na.rm = TRUE),
      building_density = mean(dt$building_density, na.rm = TRUE),
      neighborhood     = ref_neigh,
      stringsAsFactors = FALSE
    )
    if (!is.null(offset_var)) tmpl[[offset_var]] <- 1  # offset(log(1)) = 0
    tmpl
  }

  lp_q1 <- extract_intercept_csi_lpblock(mod_q1, csi_quartiles, build_template(mod_q1))
  lp_q5 <- extract_intercept_csi_lpblock(mod_q5, csi_quartiles, build_template(mod_q5))

  beta_q1 <- coef(mod_q1)[lp_q1$coef_names]
  v_q1    <- vcov(mod_q1)[lp_q1$coef_names, lp_q1$coef_names, drop = FALSE]
  beta_q5 <- coef(mod_q5)[lp_q5$coef_names]
  v_q5    <- vcov(mod_q5)[lp_q5$coef_names, lp_q5$coef_names, drop = FALSE]

  eta_q1 <- as.numeric(lp_q1$X %*% beta_q1)
  eta_q5 <- as.numeric(lp_q5$X %*% beta_q5)

  se_eta_q1 <- sqrt(pmax(diag(lp_q1$X %*% v_q1 %*% t(lp_q1$X)), 0))
  se_eta_q5 <- sqrt(pmax(diag(lp_q5$X %*% v_q5 %*% t(lp_q5$X)), 0))

  fam_name <- family(mod_q1)$family
  link     <- family(mod_q1)$link
  quartile_labels <- c("Q25", "Q50", "Q75")

  rows <- lapply(seq_along(csi_quartiles), function(k) {
    if (link == "identity") {
      # Gaussian: gap on the natural (absolute) scale, independent models
      gap    <- eta_q5[k] - eta_q1[k]
      se_gap <- sqrt(se_eta_q5[k]^2 + se_eta_q1[k]^2)
      tibble(
        outcome        = outcome_label,
        city           = city_label,
        csi_value      = round(csi_quartiles[k], 3),
        csi_quantile   = quartile_labels[k],
        pred_q1        = round(eta_q1[k], 5),
        pred_q5        = round(eta_q5[k], 5),
        gap_q5_minus_q1 = round(gap, 5),
        gap_ci_low_95  = round(gap - 1.96 * se_gap, 5),
        gap_ci_high_95 = round(gap + 1.96 * se_gap, 5),
        gap_scale      = "absolute_difference",
        family         = fam_name,
        link           = link
      )
    } else if (link == "log") {
      # Gamma / NB: back-transform to response scale, delta method for the
      # absolute gap (Var(exp(a)-exp(b)) ~ exp(a)^2*Var(a) + exp(b)^2*Var(b)),
      # plus a ratio summary (Q1/Q5) analogous to the RR/ratio scale already
      # used for the primary quartile contrasts in Table S2.
      resp_q1   <- exp(eta_q1[k])
      resp_q5   <- exp(eta_q5[k])
      gap_resp  <- resp_q1 - resp_q5
      se_gap_resp <- sqrt((resp_q1 * se_eta_q1[k])^2 + (resp_q5 * se_eta_q5[k])^2)

      log_ratio    <- eta_q1[k] - eta_q5[k]   # Q1 / Q5 on log scale
      se_log_ratio <- sqrt(se_eta_q1[k]^2 + se_eta_q5[k]^2)

      tibble(
        outcome        = outcome_label,
        city           = city_label,
        csi_value      = round(csi_quartiles[k], 3),
        csi_quantile   = quartile_labels[k],
        pred_q1        = round(resp_q1, 5),
        pred_q5        = round(resp_q5, 5),
        gap_q1_minus_q5 = round(gap_resp, 5),
        gap_ci_low_95  = round(gap_resp - 1.96 * se_gap_resp, 5),
        gap_ci_high_95 = round(gap_resp + 1.96 * se_gap_resp, 5),
        ratio_q1_vs_q5 = round(exp(log_ratio), 4),
        ratio_ci_low_95  = round(exp(log_ratio - 1.96 * se_log_ratio), 4),
        ratio_ci_high_95 = round(exp(log_ratio + 1.96 * se_log_ratio), 4),
        gap_scale      = "absolute_difference_response_scale_plus_ratio",
        family         = fam_name,
        link           = link
      )
    } else {
      warning("Unhandled link '", link, "' — skipping.")
      NULL
    }
  })

  bind_rows(rows)
}


# =============================================================================
# Load ICE Q1/Q5 fits
# =============================================================================

ndvi_ice  <- readRDS(paste0(generated.data.folder, "ndvi_ice_q1_q5_fit.rds"))
gs_ice    <- readRDS(paste0(generated.data.folder, "greenspace_ice_q1_q5_fit.rds"))
nh_ice    <- readRDS(paste0(generated.data.folder,
                             "neighbor_visit_ice_q1_q5_fit_2019_full_year.rds"))


# =============================================================================
# City-specific CSI Q25/Q50/Q75 of the full-range primary models, read from the
# Table S2 output of 08c (not recomputed), so the ICE-gap contrasts are
# evaluated at the CSI values reported for the primary analysis.
# =============================================================================

csi_quartiles <- read_csv(paste0(output.folder, "numeric_results_quartile_contrasts.csv"),
                          show_col_types = FALSE) |>
  dplyr::distinct(outcome, city, csi_q25, csi_q50, csi_q75)
stopifnot(!anyDuplicated(csi_quartiles[, c("outcome", "city")]))

get_quartiles <- function(outcome_label, city_label) {
  row <- csi_quartiles[csi_quartiles$outcome == outcome_label &
                         csi_quartiles$city == city_label, ]
  stopifnot(nrow(row) == 1)
  c(row$csi_q25, row$csi_q50, row$csi_q75)
}


# =============================================================================
# Compute contrasts
# =============================================================================

offset_nh <- "home_device_counts_total_parsed_annual_avg"

results_all <- bind_rows(

  compute_ice_gap_contrasts(ndvi_ice$q1$fit_city_la,  ndvi_ice$q5$fit_city_la,
                             get_quartiles("NDVI", "LA"),
                             "NDVI", "LA"),
  compute_ice_gap_contrasts(ndvi_ice$q1$fit_city_nyc, ndvi_ice$q5$fit_city_nyc,
                             get_quartiles("NDVI", "NYC"),
                             "NDVI", "NYC"),

  compute_ice_gap_contrasts(gs_ice$q1$fit_city_la,    gs_ice$q5$fit_city_la,
                             get_quartiles("closest_greenspace", "LA"),
                             "closest_greenspace", "LA"),
  compute_ice_gap_contrasts(gs_ice$q1$fit_city_nyc,   gs_ice$q5$fit_city_nyc,
                             get_quartiles("closest_greenspace", "NYC"),
                             "closest_greenspace", "NYC"),

  compute_ice_gap_contrasts(nh_ice$q1$fit_city_la,    nh_ice$q5$fit_city_la,
                             get_quartiles("neighbor_visit_count_annual_avg", "LA"),
                             "neighbor_visit_count_annual_avg", "LA",
                             offset_var = offset_nh),
  compute_ice_gap_contrasts(nh_ice$q1$fit_city_nyc,   nh_ice$q5$fit_city_nyc,
                             get_quartiles("neighbor_visit_count_annual_avg", "NYC"),
                             "neighbor_visit_count_annual_avg", "NYC",
                             offset_var = offset_nh)

) |>
  dplyr::arrange(outcome, city, csi_quantile)


# =============================================================================
# Save
# =============================================================================

write_csv(results_all,
          paste0(output.folder, "numeric_results_ice_effect_modification.csv"))

message("Saved: output/numeric_results_ice_effect_modification.csv")
print(results_all, n = Inf, width = Inf)
