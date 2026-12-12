rm(list = ls())

# 07c_generate_linear_ice_outl_figures.R
# Purpose: Fits the NDVI and proximity ICE Q1/Q5 stratified models (Fig 4).

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))

# Revision 1 run: data_models.rds (R1_rerun_05) and every other input and output
# are in the revision1 folders. Full CSI range (no +/-2 SD exclusion).
data_models_path      <- paste0(generated.data.folder, "revision1/data_models.rds")
generated.data.folder <- paste0(generated.data.folder, "revision1/")
output.folder         <- paste0(output.folder, "revision1/")

library(mgcv)
library(ggplot2)
library(patchwork)
library(dplyr)

save_png <- function(plot_list, path, width = 1400, height = 600, ncol = NULL) {
  if (length(plot_list) == 0) {
    warning("No plots to save: ", path)
    return(invisible(NULL))
  }
  png(path, width = width, height = height, type = "quartz")
  if (is.null(ncol)) {
    print(patchwork::wrap_plots(plot_list))
  } else {
    print(patchwork::wrap_plots(plot_list, ncol = ncol))
  }
  dev.off()
  message("Saved: ", basename(path))
}

dt <- readRDS(data_models_path)

dt <- dt |>
  mutate(
    city         = as.factor(city),
    neighborhood = as.factor(neighborhood)
  )

# Recode zero distances to 1m for Gamma models
dt <- dt |>
  mutate(closest_greenspace = recode_zero_distance(closest_greenspace))

# ---- ICE Q1/Q5: NDVI (Fig 4, middle row) ----
message("Fitting NDVI ICE Q1/Q5 city models...")
dt_ndvi_q1 <- dt |> filter(ICE_inc_quintile == "Q1 (Most Disadvantaged)",
                                     !is.na(NDVI))
dt_ndvi_q5 <- dt |> filter(ICE_inc_quintile == "Q5 (Most Advantaged)",
                                     !is.na(NDVI))

fits_ndvi_q1 <- lapply(
  split(dt_ndvi_q1, droplevels(dt_ndvi_q1$city)),
  function(x) model_gam_mixed_ndvi(x, family_type = "linear")
)
names(fits_ndvi_q1) <- paste0("fit_city_", tolower(names(fits_ndvi_q1)))

fits_ndvi_q5 <- lapply(
  split(dt_ndvi_q5, droplevels(dt_ndvi_q5$city)),
  function(x) model_gam_mixed_ndvi(x, family_type = "linear")
)
names(fits_ndvi_q5) <- paste0("fit_city_", tolower(names(fits_ndvi_q5)))

saveRDS(list(q1 = fits_ndvi_q1, q5 = fits_ndvi_q5),
        paste0(generated.data.folder, "ndvi_ice_q1_q5_fit.rds"))

save_png(
  plot_ice_overlay(fits_ndvi_q1, fits_ndvi_q5, rug = TRUE),
  paste0(output.folder, "models_result_q1_q5_ICE_inc_linear.png"),
  ncol = 2
)

# ---- ICE Q1/Q5: Proximity (Fig 4, bottom row) ----
message("Fitting proximity ICE Q1/Q5 city models...")
dt_gs_q1 <- dt |> filter(ICE_inc_quintile == "Q1 (Most Disadvantaged)",
                                   !is.na(closest_greenspace))
dt_gs_q5 <- dt |> filter(ICE_inc_quintile == "Q5 (Most Advantaged)",
                                   !is.na(closest_greenspace))

fits_gs_q1 <- lapply(
  split(dt_gs_q1, droplevels(dt_gs_q1$city)),
  function(x) model_gam_mixed_greenspace(x, family_type = "gamma", include_city = FALSE)
)
names(fits_gs_q1) <- paste0("fit_city_", tolower(names(fits_gs_q1)))

fits_gs_q5 <- lapply(
  split(dt_gs_q5, droplevels(dt_gs_q5$city)),
  function(x) model_gam_mixed_greenspace(x, family_type = "gamma", include_city = FALSE)
)
names(fits_gs_q5) <- paste0("fit_city_", tolower(names(fits_gs_q5)))

saveRDS(list(q1 = fits_gs_q1, q5 = fits_gs_q5),
        paste0(generated.data.folder, "greenspace_ice_q1_q5_fit.rds"))

save_png(
  plot_ice_overlay(fits_gs_q1, fits_gs_q5, rug = TRUE),
  paste0(output.folder, "models_result_q1_q5_ICE_inc_green_dist_linear.png"),
  ncol = 2
)

message("ICE Q1/Q5 models and figures done.")
