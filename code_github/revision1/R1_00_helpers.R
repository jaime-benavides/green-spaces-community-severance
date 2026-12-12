# R1_00_helpers.R
# Purpose: Shared helpers for the first-revision scripts (R1_01 to R1_10).
#          Reuses the manuscript fitters (model_gam_mixed_ndvi / _greenspace /
#          _neighbor_visits), the saved primary models, and the quartile-contrast
#          helpers in code_github/functions/functions.R; adds only what the manuscript
#          code does not provide (arbitrary-CSI contrasts with interaction
#          terms, curves, smooth statistics).
# Usage:   source() after code_github/init_directory_structure.R and script_initiate.R.

library(dplyr)
library(mgcv)
library(tibble)
library(readr)

r1.output.folder    <- paste0(output.folder, "revision1/")
r1.generated.folder <- paste0(generated.data.folder, "revision1/")
dir.create(r1.output.folder,    showWarnings = FALSE, recursive = TRUE)
dir.create(r1.generated.folder, showWarnings = FALSE, recursive = TRUE)

CITIES     <- c("LA", "NYC")
ADJ_COVARS <- c("perc.black", "perc.hisp", "perc.pov", "pop_dens", "building_density")
NH_PERIOD  <- "2019_full_year"

# Outcome specifications. `saved_*` are the saved full-range models, all in
# data/generated/revision1/: NDVI/distance adjusted and crude (R1_rerun_05) and
# NH adjusted and crude (R1_rerun_07).
OUTCOMES <- list(
  ndvi = list(
    label = "NDVI", var = "NDVI", offset = NULL, csi_outcome = "NDVI",
    saved_full = paste0(r1.generated.folder, "ndvi_model_objects_city_adjusted_linear.rds"),
    saved_crude = paste0(r1.generated.folder, "ndvi_model_objects_city_crude_linear.rds")
  ),
  distance = list(
    label = "Distance to nearest green space", var = "closest_greenspace", offset = NULL,
    csi_outcome = "closest_greenspace",
    saved_full = paste0(r1.generated.folder, "greenspace_model_objects_city_adjusted_linear.rds"),
    saved_crude = paste0(r1.generated.folder, "greenspace_model_objects_city_crude_linear.rds")
  ),
  nh = list(
    label = "Neighboring-home visits", var = "neighbor_visit_count_annual_avg",
    offset = "home_device_counts_total_parsed_annual_avg",
    csi_outcome = "neighbor_visit_count_annual_avg",
    saved_full = paste0(r1.generated.folder, "neighbor_visit_primary_fit_city_%s_", NH_PERIOD, ".rds"),
    saved_crude = paste0(r1.generated.folder, "neighbor_visit_primary_crude_fit_city_%s_", NH_PERIOD, ".rds")
  )
)

# Original submission primary models (+/-2 SD sample, data/generated/, original
# pipeline): read only to compare revision 1 with the submitted results.
ORIGINAL_SUBMITTED <- list(
  ndvi     = paste0(generated.data.folder, "ndvi_outl_city_adjusted_linear.rds"),
  distance = paste0(generated.data.folder, "greenspace_outl_city_adjusted_linear.rds"),
  nh       = paste0(generated.data.folder, "neighbor_visit_outl_city_adjusted_", NH_PERIOD, ".rds"))
r1_original_submitted <- function(key, ct) {
  m <- readRDS(ORIGINAL_SUBMITTED[[key]])
  if (!inherits(m, "gam")) m <- m[[paste0("fit_city_", tolower(ct))]]
  m
}

# Saved manuscript model for one outcome/city. kind: "full" | "crude".
r1_saved <- function(key, ct, kind = c("full", "crude")) {
  kind <- match.arg(kind)
  path <- OUTCOMES[[key]][[paste0("saved_", kind)]]
  if (grepl("%s", path, fixed = TRUE)) path <- sprintf(path, tolower(ct))
  m <- readRDS(path)
  if (!inherits(m, "gam")) m <- m[[paste0("fit_city_", tolower(ct))]]
  m
}

# ---------------------------------------------------------------------------
# Analytic data: full CSI range, complete cases on every variable in the
# primary formula. NH: the primary NH dataset (R1_29e), nh_analytic rows.
# `zero_eps` is the replacement for zero distances (original analysis: 1 m).
# ---------------------------------------------------------------------------
r1_analytic <- function(key, zero_eps = 1) {
  o <- OUTCOMES[[key]]
  if (key %in% c("ndvi", "distance")) {
    dt <- readRDS(paste0(r1.generated.folder, "data_models.rds"))
  } else {
    dt <- readRDS(paste0(r1.generated.folder,
                         "data_models_neighbor_visits_annual_average_", NH_PERIOD, ".rds"))
    dt <- dt |> filter(nh_analytic)   # saved NH analytic flag
  }
  dt$city         <- as.factor(dt$city)
  dt$neighborhood <- as.factor(dt$neighborhood)
  dt$GEOID11      <- stringr::str_pad(as.character(dt$GEOID), 11, side = "left", pad = "0")
  if (key == "distance") {
    dt$closest_greenspace_raw <- dt$closest_greenspace
    dt$closest_greenspace <- recode_zero_distance(dt$closest_greenspace, eps = zero_eps)
  }
  vars <- c(o$var, "community_severance_index", ADJ_COVARS, "neighborhood", o$offset)
  dt[stats::complete.cases(as.data.frame(dt)[, vars]), ]
}

# ---------------------------------------------------------------------------
# Model fitting through the manuscript fitters in functions.R (same formula,
# family and REML as the primary models). `extra` appends terms (spatial smooth,
# ICE terms); `ice_cont` adds the manuscript te(CSI, ICE) term; `crude` is the
# manuscript crude specification.
# ---------------------------------------------------------------------------
r1_fit <- function(key, data, extra = NULL, method = "REML", ice_cont = NULL, crude = FALSE) {
  o <- OUTCOMES[[key]]
  switch(key,
    ndvi = model_gam_mixed_ndvi(data, family_type = "linear", ice_cont = ice_cont,
                                crude = crude, extra_terms = extra, method = method),
    distance = model_gam_mixed_greenspace(data, family_type = "gamma", ice_cont = ice_cont,
                                crude = crude, extra_terms = extra, method = method),
    nh = model_gam_mixed_neighbor_visits(data, outcome_var = o$var, family_type = "nb",
                                ice_cont = ice_cont, crude = crude, offset_var = o$offset,
                                extra_terms = extra, method = method))
}

# ---------------------------------------------------------------------------
# Prediction template: covariates at the city-sample mean, reference
# neighborhood, offset = 1. Extra columns (e.g., ICE) set via `extra_vals`.
# ---------------------------------------------------------------------------
r1_template <- function(model, data, key, extra_vals = list()) {
  o  <- OUTCOMES[[key]]
  nd <- data.frame(community_severance_index = NA_real_)
  for (v in ADJ_COVARS) nd[[v]] <- mean(data[[v]], na.rm = TRUE)
  lv <- levels(model$model$neighborhood)
  nd$neighborhood <- factor(lv[1], levels = lv)
  if (!is.null(o$offset)) nd[[o$offset]] <- 1
  for (nm in names(extra_vals)) nd[[nm]] <- extra_vals[[nm]]
  nd
}

# Link-scale contrast L %*% beta between two prediction rows, delta-method CI.
r1_lp_contrast <- function(model, nd_hi, nd_lo) {
  X <- mgcv::predict.gam(model, newdata = rbind(nd_hi, nd_lo), type = "lpmatrix")
  d <- X[1, ] - X[2, ]
  est <- sum(d * coef(model))
  se  <- sqrt(max(as.numeric(t(d) %*% vcov(model) %*% d), 0))
  link <- family(model)$link
  tibble(
    scale    = if (link == "identity") "difference" else "ratio",
    estimate = if (link == "identity") est else exp(est),
    ci_low   = if (link == "identity") est - 1.96 * se else exp(est - 1.96 * se),
    ci_high  = if (link == "identity") est + 1.96 * se else exp(est + 1.96 * se),
    link_est = est, link_se = se,
    p_value  = 2 * stats::pnorm(-abs(est / se))
  )
}

# CSI contrast (hi vs lo) holding covariates at the template values. Without
# extra covariate changes it reuses extract_csi_lpblock() and
# compute_csi_contrast_se() from functions.R (the Table S2 machinery); with
# `extra_*` (e.g., ICE value) it uses the full lpmatrix, since those terms are
# not part of the s(CSI) block.
r1_csi_contrast <- function(model, template, csi_hi, csi_lo, extra_hi = list(), extra_lo = list()) {
  if (length(extra_hi) == 0 && length(extra_lo) == 0) {
    lp_hi <- extract_csi_lpblock(model, csi_hi, template)
    lp_lo <- extract_csi_lpblock(model, csi_lo, template)
    x_mat <- rbind(lp_hi$X, lp_lo$X)
    cn <- lp_hi$coef_names
    est <- sum((x_mat[1, ] - x_mat[2, ]) * coef(model)[cn])
    se  <- compute_csi_contrast_se(x_mat, vcov(model)[cn, cn, drop = FALSE], 1, 2)
    link <- family(model)$link
    f <- if (link == "identity") identity else exp
    return(tibble(
      scale = if (link == "identity") "difference" else "ratio",
      estimate = f(est), ci_low = f(est - 1.96 * se), ci_high = f(est + 1.96 * se),
      link_est = est, link_se = se, p_value = 2 * stats::pnorm(-abs(est / se))))
  }
  nd_hi <- template; nd_hi$community_severance_index <- csi_hi
  nd_lo <- template; nd_lo$community_severance_index <- csi_lo
  for (nm in names(extra_hi)) nd_hi[[nm]] <- extra_hi[[nm]]
  for (nm in names(extra_lo)) nd_lo[[nm]] <- extra_lo[[nm]]
  r1_lp_contrast(model, nd_hi, nd_lo)
}

# Manuscript Q25-to-Q75 contrast (compute_quartile_contrasts, as in 08c / Table S2)
# on the sample `d`, for a saved or refitted model.
r1_quartile_contrast <- function(model, d, key, ct) {
  o <- OUTCOMES[[key]]
  compute_quartile_contrasts(model, as.data.frame(d), o$csi_outcome, as.character(ct),
                             offset_var = o$offset)
}

# Curve of the CSI association relative to a reference CSI value (link scale).
r1_curve <- function(model, template, csi_grid, csi_ref, extra = list()) {
  nd <- template[rep(1L, length(csi_grid)), , drop = FALSE]
  nd$community_severance_index <- csi_grid
  for (nm in names(extra)) nd[[nm]] <- extra[[nm]]
  rf <- template; rf$community_severance_index <- csi_ref
  for (nm in names(extra)) rf[[nm]] <- extra[[nm]]
  Xg <- mgcv::predict.gam(model, newdata = nd, type = "lpmatrix")
  Xr <- mgcv::predict.gam(model, newdata = rf, type = "lpmatrix")
  D  <- sweep(Xg, 2, Xr[1, ], "-")
  est <- as.numeric(D %*% coef(model))
  se  <- sqrt(pmax(rowSums((D %*% vcov(model)) * D), 0))
  link <- family(model)$link
  f <- if (link == "identity") identity else exp
  tibble(csi = csi_grid, estimate = f(est), ci_low = f(est - 1.96 * se), ci_high = f(est + 1.96 * se))
}

# Approximate test for a smooth term (edf, ref.df, statistic, p-value).
r1_smooth_stats <- function(model, term = "s(community_severance_index)") {
  st <- summary(model)$s.table
  stopifnot(term %in% rownames(st))
  tibble(edf = unname(st[term, "edf"]), ref_df = unname(st[term, "Ref.df"]),
         statistic = unname(st[term, 3]), p_value = unname(st[term, ncol(st)]))
}

# Family used by the manuscript fitters (for nested comparisons fit outside them).
r1_family <- function(key) switch(key, ndvi = gaussian(link = "identity"),
                                  distance = Gamma(link = "log"), nh = mgcv::nb(link = "log"))

r1_effect_scale <- function(key) if (key == "ndvi") "difference" else "ratio"

r1_write_csv <- function(x, name) {
  path <- paste0(r1.output.folder, name)
  readr::write_csv(x, path)
  message("Saved: ", path)
  invisible(path)
}

# Tract geometries (EPSG 2163); GEOID11 is the 11-digit tract GEOID.
r1_tract_geometry <- function() {
  nyc <- readRDS(paste0(generated.data.folder, "krieger_ice_nyc.rds")) |>
    dplyr::select(GEOID, geometry) |> dplyr::mutate(city = "NYC")
  la  <- readRDS(paste0(generated.data.folder, "krieger_ice_la.rds")) |>
    dplyr::select(GEOID, geometry) |> dplyr::mutate(city = "LA")
  out <- dplyr::bind_rows(nyc, la)
  out$GEOID11 <- stringr::str_pad(as.character(out$GEOID), 11, side = "left", pad = "0")
  sf::st_transform(dplyr::select(out, GEOID11, city, geometry), 2163)
}
