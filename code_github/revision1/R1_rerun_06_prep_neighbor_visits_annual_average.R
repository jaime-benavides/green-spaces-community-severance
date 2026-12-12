rm(list = ls())

# R1_rerun_06_prep_neighbor_visits_annual_average.R
# Purpose: 06 green-space step with NH eligibility from PAD-US AR polygons larger
#          than 400 m^2: flags the study-area 2019 CBGs that intersect such a polygon.
#          The tract NH modeling dataset is built by R1_29e (2010-geography numerator,
#          offset without the destination CBG) from these flags.
# Input:   padus_ar.shp (data/raw/green_infrastructure/ or R1_PADUS_AR),
#          krieger_ice_{la,nyc}.rds.
# Outputs: data/generated/revision1/nh_cbg_has_greenspace_2019.rds,
#          padus_ar_min400m2_study_area.rds.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
library(sf)
library(tigris)
options(tigris_use_cache = TRUE)

# Revision 1 run: outputs go to data/generated/revision1/; inputs are read from
# data/generated/.
r1.generated.folder <- paste0(generated.data.folder, "revision1/")

MIN_SIZE_M2 <- 400
crs_proj    <- 2163
padus_path  <- Sys.getenv("R1_PADUS_AR",
                          paste0(raw.data.folder, "green_infrastructure/padus_ar.shp"))
stopifnot(file.exists(padus_path))
pad_geoid <- function(x, width) {
  stringr::str_pad(gsub("[^0-9]", "", as.character(x)), width = width,
                   side = "left", pad = "0")
}

# ---- Study-area CBGs ---------------------------------------------------------
nyc_ice <- readRDS(paste0(generated.data.folder, "krieger_ice_nyc.rds")) |>
  sf::st_transform(crs_proj)
la_ice  <- readRDS(paste0(generated.data.folder, "krieger_ice_la.rds")) |>
  sf::st_transform(crs_proj)
nyc_boundary <- sf::st_union(nyc_ice)
la_boundary  <- sf::st_union(la_ice)
bg_nyc <- tigris::block_groups(state = "NY",
  county = c("005", "047", "061", "081", "085"), year = 2019,
  progress_bar = FALSE) |> sf::st_transform(crs_proj)
bg_la <- tigris::block_groups(state = "CA", county = "037", year = 2019,
  progress_bar = FALSE) |> sf::st_transform(crs_proj)
in_nyc <- sapply(sf::st_intersects(bg_nyc, nyc_boundary), function(x) length(x) > 0)
in_la  <- sapply(sf::st_intersects(bg_la,  la_boundary),  function(x) length(x) > 0)
bg_sf <- dplyr::bind_rows(dplyr::mutate(bg_nyc[in_nyc, ], city = "NYC"),
                          dplyr::mutate(bg_la[in_la, ],   city = "LA")) |>
  dplyr::mutate(GEOID_CBG = pad_geoid(GEOID, 12)) |>
  dplyr::select(GEOID_CBG, city, geometry)

# ---- Green-space CBG flag: PAD-US AR polygons > 400 m^2 ----------------------
# Area in CRS 2163 as in 03; direct intersection equals intersection with the
# polygon union
shp_crs <- sf::st_crs(sf::read_sf(padus_path, query = paste(
  "select * from", tools::file_path_sans_ext(basename(padus_path)), "limit 1")))
bb <- sf::st_as_text(sf::st_as_sfc(sf::st_bbox(sf::st_transform(bg_sf, shp_crs))))
padus <- sf::read_sf(padus_path, wkt_filter = bb) |> sf::st_transform(crs_proj)
padus$area_m2 <- as.numeric(sf::st_area(sf::st_make_valid(padus)))
big <- padus[padus$area_m2 > MIN_SIZE_M2, ]
# Saved PAD-US AR polygons > 400 m^2 (CRS 2163), read by R1_08 (park share)
saveRDS(big[, "area_m2"], paste0(r1.generated.folder, "padus_ar_min400m2_study_area.rds"))
bg_sf$has_greenspace <- lengths(sf::st_intersects(bg_sf, big)) > 0
sf::st_geometry(bg_sf) <- NULL
# Saved CBG green-space flags, read by R1_29_nh_helpers.R (NH dataset, R1_29c-h) and the 08b1 rerun
saveRDS(bg_sf, paste0(r1.generated.folder, "nh_cbg_has_greenspace_2019.rds"))

stopifnot(!anyDuplicated(bg_sf$GEOID_CBG), !anyNA(bg_sf$has_greenspace))
message("Study-area CBGs: ", nrow(bg_sf), "; with green space: ", sum(bg_sf$has_greenspace))
