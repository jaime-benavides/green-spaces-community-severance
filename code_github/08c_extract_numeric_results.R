rm(list = ls())

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))

library(mgcv)
library(dplyr)
library(tibble)
library(readr)

# 08c_extract_numeric_results.R
# Purpose: Extracts Q25-to-Q75 quartile contrasts (NDVI, distance, NH visits)
#          from the outlier-excluded primary GAMs, for Supplementary Table S2.


# Helpers extract_csi_lpblock(), compute_csi_contrast_se() and
# compute_quartile_contrasts() are defined in code_github/functions/functions.R.


# =============================================================================
# Load outlier-excluded primary adjusted models
# =============================================================================

ndvi_outl <- readRDS(paste0(generated.data.folder,
                             "ndvi_outl_city_adjusted_linear.rds"))
gs_outl   <- readRDS(paste0(generated.data.folder,
                             "greenspace_outl_city_adjusted_linear.rds"))
nh_outl   <- readRDS(paste0(generated.data.folder,
                             "neighbor_visit_outl_city_adjusted_2019_full_year.rds"))


# =============================================================================
# Load outlier-excluded datasets (for city-specific CSI quantiles and covariate means)
# =============================================================================

# NDVI / proximity: derive outlier flags from data_models.rds
dt_gs_full <- readRDS(paste0(generated.data.folder, "data_models.rds"))
dt_gs_full$closest_greenspace[dt_gs_full$closest_greenspace == 0] <- 1
dt_gs_full <- dt_gs_full |>
  dplyr::group_by(city) |>
  dplyr::mutate(
    z_csi        = (community_severance_index - mean(community_severance_index, na.rm = TRUE)) /
                    sd(community_severance_index, na.rm = TRUE),
    outlier_flag = ifelse(abs(z_csi) > 2, "Outlier", "Within")
  ) |>
  dplyr::ungroup()

dt_la_gs  <- dplyr::filter(dt_gs_full, city == "LA",  outlier_flag == "Within")
dt_nyc_gs <- dplyr::filter(dt_gs_full, city == "NYC", outlier_flag == "Within")

# NH: outlier flags already applied in 07c_generate_linear_ice_outl_figures.R logic
dt_nh_full <- readRDS(paste0(generated.data.folder,
  "data_models_neighbor_visits_annual_average_2019_full_year.rds"))
dt_nh_full <- dt_nh_full |>
  dplyr::filter(
    !is.na(neighbor_visit_count_annual_avg),
    !is.na(home_device_counts_total_parsed_annual_avg),
    home_device_counts_total_parsed_annual_avg > 0
  ) |>
  dplyr::group_by(city) |>
  dplyr::mutate(
    z_csi        = (community_severance_index - mean(community_severance_index, na.rm = TRUE)) /
                    sd(community_severance_index, na.rm = TRUE),
    outlier_flag = ifelse(abs(z_csi) > 2, "Outlier", "Within")
  ) |>
  dplyr::ungroup()

dt_la_nh  <- dplyr::filter(dt_nh_full, city == "LA",  outlier_flag == "Within")
dt_nyc_nh <- dplyr::filter(dt_nh_full, city == "NYC", outlier_flag == "Within")


# =============================================================================
# Compute quartile contrasts — outlier-excluded adjusted models
# =============================================================================

offset_nh <- "home_device_counts_total_parsed_annual_avg"

results_all <- bind_rows(

  compute_quartile_contrasts(ndvi_outl$fit_city_la,  dt_la_gs,
                             "NDVI", "LA"),
  compute_quartile_contrasts(ndvi_outl$fit_city_nyc, dt_nyc_gs,
                             "NDVI", "NYC"),

  compute_quartile_contrasts(gs_outl$fit_city_la,    dt_la_gs,
                             "closest_greenspace", "LA"),
  compute_quartile_contrasts(gs_outl$fit_city_nyc,   dt_nyc_gs,
                             "closest_greenspace", "NYC"),

  compute_quartile_contrasts(nh_outl$fit_city_la,    dt_la_nh,
                             "neighbor_visit_count_annual_avg", "LA",
                             offset_var = offset_nh),
  compute_quartile_contrasts(nh_outl$fit_city_nyc,   dt_nyc_nh,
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
