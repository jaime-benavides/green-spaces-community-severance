rm(list = ls())

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))

# Revision 1 run: reads the saved full-range primary models (R1_rerun_05,
# R1_rerun_07); inputs and outputs in the revision1 folders. No sample is rebuilt.
generated.data.folder <- paste0(generated.data.folder, "revision1/")
output.folder         <- paste0(output.folder, "revision1/")

library(mgcv)
library(dplyr)
library(tibble)
library(readr)

# 08c_extract_numeric_results.R
# Purpose: Extracts Q25-to-Q75 quartile contrasts (NDVI, distance, NH visits)
#          from the full-range primary GAMs (Supplementary Table S2) and from
#          the crude models (Results, Sensitivity analyses).


# Helpers extract_csi_lpblock(), compute_csi_contrast_se() and
# compute_quartile_contrasts() are defined in code_github/functions/functions.R.


# =============================================================================
# Load full-range primary adjusted models
# =============================================================================

ndvi_pm <- readRDS(paste0(generated.data.folder,
                          "ndvi_model_objects_city_adjusted_linear.rds"))
gs_pm   <- readRDS(paste0(generated.data.folder,
                          "greenspace_model_objects_city_adjusted_linear.rds"))
nh_pm   <- lapply(c(fit_city_la = "la", fit_city_nyc = "nyc"), function(ct)
  readRDS(paste0(generated.data.folder, "neighbor_visit_primary_fit_city_", ct,
                 "_2019_full_year.rds")))


# =============================================================================
# Compute quartile contrasts — full-range adjusted models. CSI quartiles
# and covariate means are taken from each saved model's own rows (model$model)
# =============================================================================

offset_nh <- "home_device_counts_total_parsed_annual_avg"

results_all <- bind_rows(

  compute_quartile_contrasts(ndvi_pm$fit_city_la,  ndvi_pm$fit_city_la$model,
                             "NDVI", "LA"),
  compute_quartile_contrasts(ndvi_pm$fit_city_nyc, ndvi_pm$fit_city_nyc$model,
                             "NDVI", "NYC"),

  compute_quartile_contrasts(gs_pm$fit_city_la,    gs_pm$fit_city_la$model,
                             "closest_greenspace", "LA"),
  compute_quartile_contrasts(gs_pm$fit_city_nyc,   gs_pm$fit_city_nyc$model,
                             "closest_greenspace", "NYC"),

  compute_quartile_contrasts(nh_pm$fit_city_la,    nh_pm$fit_city_la$model,
                             "neighbor_visit_count_annual_avg", "LA",
                             offset_var = offset_nh),
  compute_quartile_contrasts(nh_pm$fit_city_nyc,   nh_pm$fit_city_nyc$model,
                             "neighbor_visit_count_annual_avg", "NYC",
                             offset_var = offset_nh)

) |>
  dplyr::arrange(outcome, city, contrast)


# =============================================================================
# Save
# =============================================================================

write_csv(results_all,
          paste0(output.folder, "numeric_results_quartile_contrasts.csv"))

message("Saved: output/numeric_results_quartile_contrasts.csv")
print(results_all, n = Inf)


# =============================================================================
# Crude models (CSI + population density + neighborhood random intercept;
# Results, Sensitivity analyses): same contrasts, same rows as adjusted models
# =============================================================================

ndvi_cm <- readRDS(paste0(generated.data.folder,
                          "ndvi_model_objects_city_crude_linear.rds"))
gs_cm   <- readRDS(paste0(generated.data.folder,
                          "greenspace_model_objects_city_crude_linear.rds"))
nh_cm   <- lapply(c(fit_city_la = "la", fit_city_nyc = "nyc"), function(ct)
  readRDS(paste0(generated.data.folder, "neighbor_visit_primary_crude_fit_city_", ct,
                 "_2019_full_year.rds")))

pairs <- list(NDVI = list(ndvi_pm, ndvi_cm), closest_greenspace = list(gs_pm, gs_cm),
              neighbor_visit_count_annual_avg = list(nh_pm, nh_cm))
for (o in names(pairs)) for (k in c("fit_city_la", "fit_city_nyc"))
  stopifnot(identical(pairs[[o]][[1]][[k]]$model$community_severance_index,
                      pairs[[o]][[2]][[k]]$model$community_severance_index))

results_crude <- bind_rows(
  compute_quartile_contrasts(ndvi_cm$fit_city_la,  ndvi_cm$fit_city_la$model,  "NDVI", "LA"),
  compute_quartile_contrasts(ndvi_cm$fit_city_nyc, ndvi_cm$fit_city_nyc$model, "NDVI", "NYC"),
  compute_quartile_contrasts(gs_cm$fit_city_la,    gs_cm$fit_city_la$model,    "closest_greenspace", "LA"),
  compute_quartile_contrasts(gs_cm$fit_city_nyc,   gs_cm$fit_city_nyc$model,   "closest_greenspace", "NYC"),
  compute_quartile_contrasts(nh_cm$fit_city_la,    nh_cm$fit_city_la$model,
                             "neighbor_visit_count_annual_avg", "LA",  offset_var = offset_nh),
  compute_quartile_contrasts(nh_cm$fit_city_nyc,   nh_cm$fit_city_nyc$model,
                             "neighbor_visit_count_annual_avg", "NYC", offset_var = offset_nh)
) |>
  dplyr::arrange(outcome, city, contrast)

key <- c("outcome", "city", "contrast", "csi_q25", "csi_q50", "csi_q75")
stopifnot(identical(results_crude[key], results_all[key]))

write_csv(results_crude,
          paste0(output.folder, "numeric_results_quartile_contrasts_crude.csv"))
message("Saved: output/numeric_results_quartile_contrasts_crude.csv")
print(results_crude, n = Inf)
