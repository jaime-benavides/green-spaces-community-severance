rm(list = ls())

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))

# Revision 1 run: the Step 1 tract polygons are read from data/generated/ and
# restricted to the revision 1 study population (data/generated/revision1/
# data_models.rds); the output is written to output/revision1/.
output.folder <- paste0(output.folder, "revision1/")
r1.generated.folder <- paste0(generated.data.folder, "revision1/")

library(sf)
library(dplyr)
library(readr)

# 08e_extract_tract_area_by_city.R
# Purpose: Quantifies how much smaller NYC tracts are than LA tracts in land
#          area, for context on the LA-vs-NYC distance comparison.

pad11 <- function(x) stringr::str_pad(as.character(x), 11, "left", "0")
study <- readRDS(paste0(r1.generated.folder, "data_models.rds")) |>
  sf::st_drop_geometry()
study_geoids <- split(pad11(study$GEOID), study$city)
stopifnot(!anyDuplicated(pad11(study$GEOID)))

keep_study <- function(tr, ct) {
  tr <- tr[pad11(tr$GEOID) %in% study_geoids[[ct]], ]
  # Every study tract has a polygon
  stopifnot(nrow(tr) == length(study_geoids[[ct]]))
  tr
}
la  <- keep_study(readRDS(paste0(generated.data.folder, "krieger_ice_la.rds")), "LA")
nyc <- keep_study(readRDS(paste0(generated.data.folder, "krieger_ice_nyc.rds")), "NYC")

area_summary <- function(sf_obj, city_name) {
  area_km2 <- as.numeric(sf::st_area(sf_obj)) / 1e6
  tibble::tibble(
    city          = city_name,
    n_tracts      = nrow(sf_obj),
    median_km2    = median(area_km2, na.rm = TRUE),
    q25_km2       = quantile(area_km2, 0.25, na.rm = TRUE),
    q75_km2       = quantile(area_km2, 0.75, na.rm = TRUE)
  )
}

results <- dplyr::bind_rows(
  area_summary(la, "LA"),
  area_summary(nyc, "NYC")
)

write_csv(results, paste0(output.folder, "numeric_results_tract_area_by_city.csv"))
print(results)
