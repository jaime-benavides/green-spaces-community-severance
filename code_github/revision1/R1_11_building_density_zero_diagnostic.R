rm(list = ls())

# R1_11_building_density_zero_diagnostic.R
# Purpose: Classifies tracts with building_density = 0 (Step 4): buildings
#          present outside the 500 Cities boundary mask vs raster showing no
#          buildings in the tract. Diagnostic only; no saved dataset is changed.
# Inputs:  Heris et al. building rasters and 500 Cities boundaries (Step 4
#          sources; R1_BUILDINGS_DIR / R1_CITY_BOUNDARIES override the paths),
#          ses_ice_{la,nyc}.rds and building_dens_{la,nyc}.rds (Step 4),
#          data_models.rds (Step 5) and the saved primary models.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))

buildings_dir <- Sys.getenv("R1_BUILDINGS_DIR",
                            paste0(raw.data.folder, "geometry/buildings/"))
boundaries_shp <- Sys.getenv("R1_CITY_BOUNDARIES",
                             paste0(raw.data.folder,
                                    "demography/500Cities_City_11082016/CityBoundaries.shp"))

city_boundaries <- sf::read_sf(boundaries_shp)
pad11 <- function(x) stringr::str_pad(as.character(x), 11, side = "left", pad = "0")
n_valid <- function(x, ...) sum(!is.na(x))

# Same raster, boundary, crop, mask and extract(sum, na.rm = TRUE) as Step 4
specs <- list(
  LA  = list(raster = "California/California_sum.tif", boundary = "Los Angeles", key = "la"),
  NYC = list(raster = "NewYork/NewYork_sum.tif",       boundary = "New York",    key = "nyc"))

tracts <- dplyr::bind_rows(lapply(names(specs), function(ct) {
  s  <- specs[[ct]]
  r  <- terra::rast(paste0(buildings_dir, s$raster))
  cb <- sf::st_transform(city_boundaries[city_boundaries$NAME == s$boundary, ], terra::crs(r))
  r_crop <- terra::crop(r, cb)
  r_city <- terra::mask(r_crop, cb)
  tr <- sf::st_transform(readRDS(paste0(generated.data.folder, "ses_ice_", s$key, ".rds")),
                         terra::crs(r_city))
  area <- as.numeric(sf::st_area(tr))
  ext  <- function(x, f) terra::extract(x, terra::vect(tr), fun = f, na.rm = TRUE)[, 2]
  tibble(
    city                 = ct,
    GEOID11              = pad11(tr$GEOID),
    tract_area_m2        = area,
    building_sum_in_city = ext(r_city, sum),
    n_cells_in_city      = ext(r_city, n_valid),
    n_cells_raster       = ext(r_crop, n_valid),
    building_sum_raster  = ext(r_crop, sum))
}))

# Reproduces the saved Step 4 building_density (NA set to 0 as in Step 4)
saved <- dplyr::bind_rows(lapply(names(specs), function(ct) {
  b <- readRDS(paste0(generated.data.folder, "building_dens_", specs[[ct]]$key, ".rds"))
  tibble(city = ct, GEOID11 = pad11(b$GEOID), building_density_saved = b$building_density)
}))
tracts <- tracts |>
  left_join(saved, by = c("city", "GEOID11")) |>
  mutate(building_density_recomputed = dplyr::coalesce(building_sum_in_city / tract_area_m2, 0),
         crosses_city_boundary = n_cells_in_city < n_cells_raster,
         matches_saved = abs(building_density_recomputed - building_density_saved) < 1e-9)
stopifnot(!anyNA(tracts$building_density_saved))

# Agreement of the recomputation with the saved Step 4 file
r1_write_csv(
  tracts |>
    group_by(city) |>
    summarise(n_tracts = n(),
              n_match = sum(matches_saved),
              n_mismatch = sum(!matches_saved),
              n_mismatch_crossing_boundary = sum(!matches_saved & crosses_city_boundary),
              n_crossing_boundary = sum(crosses_city_boundary),
              n_zero_saved = sum(building_density_saved == 0),
              n_zero_recomputed = sum(building_density_recomputed == 0),
              terra_version = as.character(packageVersion("terra")), .groups = "drop"),
  "R1_11_building_density_reproduction.csv")

# Tracts in data_models.rds and in each saved primary model
dm <- readRDS(paste0(generated.data.folder, "data_models.rds"))
dm <- tibble(city = dm$city, GEOID11 = pad11(dm$GEOID), population = dm$population,
             pop_dens = dm$pop_dens, in_data_models = TRUE)

# ---- Zero-density tracts, classified ----------------------------------------
zero <- tracts |>
  filter(building_density_saved == 0) |>
  left_join(dm, by = c("city", "GEOID11")) |>
  mutate(
    in_data_models = dplyr::coalesce(in_data_models, FALSE),
    share_tract_in_city = n_cells_in_city / n_cells_raster,
    zero_reason = dplyr::case_when(
      n_cells_raster == 0     ~ "outside raster extent",
      building_sum_raster > 0 ~ "buildings outside the city boundary mask",
      TRUE                    ~ "raster shows no buildings in tract"),
    building_density_unmasked = building_sum_raster / tract_area_m2) |>
  arrange(city, zero_reason, GEOID11)
r1_write_csv(zero, "R1_11_building_density_zero_tracts.csv")

summary_tbl <- zero |>
  filter(in_data_models) |>
  count(city, zero_reason, populated = dplyr::coalesce(population > 0, FALSE), name = "n_tracts")
r1_write_csv(summary_tbl, "R1_11_building_density_zero_summary.csv")

# ---- Zero-density rows in each saved primary model --------------------------
model_tbl <- dplyr::bind_rows(lapply(names(OUTCOMES), function(key) {
  dplyr::bind_rows(lapply(CITIES, function(ct) {
    m <- r1_saved(key, ct, "full")
    tibble(outcome = key, city = ct, n_model = nobs(m),
           n_building_density_zero = sum(m$model$building_density == 0))
  }))
}))
r1_write_csv(model_tbl, "R1_11_building_density_zero_in_models.csv")

print(as.data.frame(summary_tbl))
print(as.data.frame(model_tbl))
