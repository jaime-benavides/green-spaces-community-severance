rm(list = ls())

# R1_rerun_05_models_linear.R
# Purpose: Revision 1 modeling dataset and the full-range NDVI (Gaussian) and
#          proximity (Gamma) models of 05. data_models.rds is the Step 5 file
#          with building_density replaced by the whole-tract values of
#          R1_rerun_04; every other column is unchanged. All models use the
#          full CSI range (no +/-2 SD exclusion). The crude fitter uses the rows
#          of the adjusted model (crude_model_rows() in functions.R).

project.folder = paste0(print(here::here()), '/')
source(paste0(project.folder, 'code_github/init_directory_structure.R'))
source(paste0(functions.folder, 'script_initiate.R'))

# Revision 1 run: the Step 5 data_models.rds is read from data/generated/;
# every other input and output is in the revision1 folders.
base_data_models_path <- paste0(generated.data.folder, "data_models.rds")
generated.data.folder <- paste0(generated.data.folder, "revision1/")
output.folder         <- paste0(output.folder, "revision1/")

library(mgcv)
library(dplyr)

dt_base <- readRDS(base_data_models_path)

# ICE quintiles are assigned per city over all modelling tracts, before any
# CSI outlier exclusion (05): stored quintiles must equal ntile() over all rows
ice_q_check <- dt_base |>
  dplyr::group_by(city) |>
  dplyr::mutate(q_all = dplyr::ntile(ICE_inc, 5)) |>
  dplyr::ungroup()
stopifnot(identical(as.integer(ice_q_check$ICE_inc_quintile), ice_q_check$q_all))

# Whole-tract building density (R1_rerun_04); LA GEOIDs drop the leading 0 as in 05
build_dens <- dplyr::bind_rows(
  readRDS(paste0(generated.data.folder, "building_dens_la.rds")) |>
    mutate(city = "LA", GEOID = substring(GEOID, 2)),
  readRDS(paste0(generated.data.folder, "building_dens_nyc.rds")) |>
    mutate(city = "NYC"))
stopifnot(!anyDuplicated(build_dens[, c("city", "GEOID")]))

idx <- match(paste(dt_base$city, dt_base$GEOID), paste(build_dens$city, build_dens$GEOID))
stopifnot(!anyNA(idx))

dt <- dt_base
dt$building_density <- build_dens$building_density[idx]

# Only building_density differs from the Step 5 file
stopifnot(identical(dim(dt), dim(dt_base)),
          identical(dt[, setdiff(names(dt), "building_density")],
                    dt_base[, setdiff(names(dt_base), "building_density")]),
          !anyNA(dt$building_density))

saveRDS(dt, paste0(generated.data.folder, "data_models.rds"))
message("Saved: ", generated.data.folder, "data_models.rds")

# NDVI full-range adjusted and crude models (as in 05) ------------------------
ndvi_adjusted <- fit_by(dt, by = "city", family_type = "linear", model_fun = model_gam_mixed_ndvi)
saveRDS(ndvi_adjusted, paste0(generated.data.folder, "ndvi_model_objects_city_adjusted_linear.rds"))

ndvi_crude <- fit_by(dt, by = "city", family_type = "linear", crude = TRUE, model_fun = model_gam_mixed_ndvi)
saveRDS(ndvi_crude, paste0(generated.data.folder, "ndvi_model_objects_city_crude_linear.rds"))

# Proximity full-range adjusted and crude models (as in 05; zero distances set to 1 m)
dt$closest_greenspace <- recode_zero_distance(dt$closest_greenspace)
gs_adjusted <- fit_by(dt, by = "city", model_fun = model_gam_mixed_greenspace, family_type = "gamma",
                      include_city = FALSE)
saveRDS(gs_adjusted, paste0(generated.data.folder, "greenspace_model_objects_city_adjusted_linear.rds"))

gs_crude <- fit_by(dt, by = "city", model_fun = model_gam_mixed_greenspace, family_type = "gamma", crude = TRUE,
                   include_city = FALSE)
saveRDS(gs_crude, paste0(generated.data.folder, "greenspace_model_objects_city_crude_linear.rds"))

for (nm in names(ndvi_adjusted)) message("NDVI adjusted ", nm, ": n = ", nobs(ndvi_adjusted[[nm]]))
for (nm in names(ndvi_crude))    message("NDVI crude ", nm, ": n = ", nobs(ndvi_crude[[nm]]))
for (nm in names(gs_adjusted))   message("Proximity adjusted ", nm, ": n = ", nobs(gs_adjusted[[nm]]))
for (nm in names(gs_crude))      message("Proximity crude ", nm, ": n = ", nobs(gs_crude[[nm]]))
