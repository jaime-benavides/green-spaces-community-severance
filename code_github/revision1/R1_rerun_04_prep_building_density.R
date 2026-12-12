rm(list = ls())

# R1_rerun_04_prep_building_density.R
# Purpose: Step 4 building density over the whole census tract: total building
#          footprint area (Heris et al. rasters) / tract area. Step 4 masked
#          the rasters to the 500 Cities city boundary, which set tracts lying
#          mostly outside the boundary to ~0 (R1_11); no mask is applied here.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))

# Revision 1 run: tract polygons (ses_ice_{la,nyc}.rds, Step 1) are read from
# data/generated/; outputs go to data/generated/revision1/.
input.folder          <- generated.data.folder
generated.data.folder <- paste0(generated.data.folder, "revision1/")

# Heris et al. 2020 building footprint rasters (README "Data" > "geometry" > "buildings")
buildings_dir <- Sys.getenv("R1_BUILDINGS_DIR",
                            paste0(raw.data.folder, "geometry/buildings/"))

specs <- list(
  la  = "California/California_sum.tif",
  nyc = "NewYork/NewYork_sum.tif")

for (key in names(specs)) {
  r  <- terra::rast(paste0(buildings_dir, specs[[key]]))
  tr <- sf::st_transform(readRDS(paste0(input.folder, "ses_ice_", key, ".rds")),
                         terra::crs(r))
  r_tracts <- terra::crop(r, terra::vect(tr))

  # Total building area within each tract (sum of cell values)
  building_sum <- terra::extract(r_tracts, terra::vect(tr), fun = sum, na.rm = TRUE)[, 2]

  out <- data.frame(GEOID = tr$GEOID,
                    building_density = building_sum / as.numeric(sf::st_area(tr)))
  # Every tract lies within the raster extent (no NA)
  stopifnot(nrow(out) == nrow(tr), !anyNA(out$building_density),
            !anyDuplicated(out$GEOID))

  saveRDS(out, paste0(generated.data.folder, "building_dens_", key, ".rds"))
  message("Saved: ", generated.data.folder, "building_dens_", key, ".rds")
}
