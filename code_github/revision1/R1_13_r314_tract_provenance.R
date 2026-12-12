rm(list = ls())

# R1_13_r314_tract_provenance.R
# Purpose: Why the original NH dataset has 3,312 tracts and data_models.rds
#          (and every revision 1 dataset) 3,295 (R3.14). Compares the tract sets
#          of krieger_ice (Step 1), the original NH dataset (Jun 9), the Step 5
#          data_models.rds (Jul 15) and the revision 1 NH dataset; reruns only
#          the 05 neighbourhood-assignment step (st_intersection, same code as
#          05) and checks it returns exactly the data_models.rds tracts and
#          neighbourhoods; checks how the stored CSI z-score and ICE quintiles
#          of the original NH dataset were defined (the original 07 reads
#          ICE_inc_quintile from that dataset). No model is fitted.
# Inputs:  neighbourhood shapefiles as read by 05; set R1_NEIGH_LA / R1_NEIGH_NYC
#          if they are not under data/raw/demography/.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))
library(sf)

crs <- 2163   # as in 05
neigh_la_path  <- Sys.getenv("R1_NEIGH_LA",
  paste0(raw.data.folder, "demography/Community_Plan_Areas_la/Community_Plan_Areas.shp"))
neigh_nyc_path <- Sys.getenv("R1_NEIGH_NYC",
  paste0(raw.data.folder, "demography/uhf42_dohmh_2009/UHF_42_DOHMH_2009.shp"))

key <- function(city, geoid) paste(as.character(city), sub("^0", "", as.character(geoid)))

# ---- Tract sets ------------------------------------------------------------------
kr_la  <- readRDS(paste0(generated.data.folder, "krieger_ice_la.rds"))
kr_nyc <- readRDS(paste0(generated.data.folder, "krieger_ice_nyc.rds"))
nh_o   <- readRDS(paste0(generated.data.folder,
                         "data_models_neighbor_visits_annual_average_", NH_PERIOD, ".rds"))
dm     <- readRDS(paste0(generated.data.folder, "data_models.rds"))
nh_r   <- readRDS(paste0(r1.generated.folder,
                         "data_models_neighbor_visits_annual_average_", NH_PERIOD, ".rds"))

k_kr  <- c(key("LA", kr_la$GEOID), key("NYC", kr_nyc$GEOID))
k_nho <- key(nh_o$city, nh_o$GEOID)
k_dm  <- key(dm$city, dm$GEOID)
k_nhr <- key(nh_r$city, nh_r$GEOID)
stopifnot(!anyDuplicated(k_kr), !anyDuplicated(k_nho), !anyDuplicated(k_dm), !anyDuplicated(k_nhr))

sets <- dplyr::bind_rows(lapply(CITIES, function(ct) {
  s <- function(k) k[startsWith(k, paste0(ct, " "))]
  tibble(city = ct,
         krieger_ice = length(s(k_kr)),
         original_nh_dataset = length(s(k_nho)),
         data_models = length(s(k_dm)),
         revision1_nh_dataset = length(s(k_nhr)),
         original_nh_not_in_data_models = length(setdiff(s(k_nho), s(k_dm))),
         data_models_not_in_original_nh = length(setdiff(s(k_dm), s(k_nho))))
}))
# Original NH dataset = all krieger_ice tracts; data_models = a subset of them;
# revision 1 NH dataset = data_models
stopifnot(setequal(k_nho, k_kr), all(k_dm %in% k_kr), setequal(k_nhr, k_dm),
          sets$data_models_not_in_original_nh == 0)
extra <- setdiff(k_nho, k_dm)

# ---- 05 neighbourhood step, as in 05 (krieger geometry + NDVI, st_intersection) ----
neigh_la  <- sf::st_transform(sf::st_read(neigh_la_path,  quiet = TRUE), crs)
neigh_nyc <- sf::st_transform(sf::st_read(neigh_nyc_path, quiet = TRUE), crs)

assign_neigh <- function(ndvi, geom, neigh, name_col) {
  x <- sf::st_as_sf(dplyr::left_join(geom, ndvi, by = "GEOID"))
  x <- sf::st_transform(x, crs)
  x$id <- seq_len(nrow(x))
  inter <- sf::st_intersection(x, neigh[name_col])
  inter$int_area <- as.numeric(sf::st_area(inter))
  out <- inter |>
    dplyr::group_by(id) |>
    dplyr::slice_max(order_by = int_area, n = 1, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::distinct(id, .keep_all = TRUE)
  out <- sf::st_drop_geometry(out)
  list(n_in = nrow(x),
       n_intersecting_polygons = lengths(sf::st_intersects(x, neigh)),
       geoid_in = x$GEOID,
       out = tibble(GEOID = out$GEOID, neighborhood = as.character(out[[name_col]]),
                    largest_overlap_m2 = out$int_area))
}
la_geom  <- kr_la |> dplyr::mutate(GEOID = substring(as.character(GEOID), 2)) |> dplyr::select(GEOID, geometry)
nyc_geom <- kr_nyc |> dplyr::select(GEOID, geometry)
a_la  <- assign_neigh(readRDS(paste0(generated.data.folder, "ndvi_la_census_tract.rds")),
                      la_geom, neigh_la, "NAME_ALF")
a_nyc <- assign_neigh(readRDS(paste0(generated.data.folder, "ndvi_nyc_census_tract.rds")),
                      nyc_geom, neigh_nyc, "UHF_NEIGH")

step <- dplyr::bind_rows(a_la$out |> dplyr::mutate(city = "LA"),
                         a_nyc$out |> dplyr::mutate(city = "NYC"))
step$k <- key(step$city, step$GEOID)
dm_nb <- tibble(k = k_dm, neighborhood_dm = as.character(dm$neighborhood))
cmp <- dplyr::inner_join(step, dm_nb, by = "k")
# The 05 step returns exactly the data_models tracts with the same neighbourhoods
stopifnot(setequal(step$k, k_dm),
          identical(is.na(cmp$neighborhood), is.na(cmp$neighborhood_dm)),
          all(cmp$neighborhood == cmp$neighborhood_dm, na.rm = TRUE))

no_poly <- c(key("LA", a_la$geoid_in[a_la$n_intersecting_polygons == 0]),
             key("NYC", a_nyc$geoid_in[a_nyc$n_intersecting_polygons == 0]))
# Every tract dropped by the step intersects no neighbourhood polygon. Tracts kept
# although st_intersects() finds no polygon have only a zero-area boundary contact
# (st_intersection() returns a line) and are kept by 05 with that neighbourhood.
edge <- step[step$k %in% setdiff(no_poly, extra), ]
stopifnot(all(extra %in% no_poly), all(edge$largest_overlap_m2 == 0),
          all(step$largest_overlap_m2[!step$k %in% no_poly] > 0))

step_check <- tibble(
  city = CITIES,
  tracts_into_step = c(a_la$n_in, a_nyc$n_in),
  tracts_intersecting_no_polygon = c(sum(a_la$n_intersecting_polygons == 0),
                                     sum(a_nyc$n_intersecting_polygons == 0)),
  tracts_kept_with_zero_area_boundary_contact = c(sum(edge$city == "LA"), sum(edge$city == "NYC")),
  tracts_dropped = c(sum(startsWith(extra, "LA ")), sum(startsWith(extra, "NYC "))),
  tracts_out_of_step = c(nrow(a_la$out), nrow(a_nyc$out)),
  data_models_tracts = c(sum(dm$city == "LA"), sum(dm$city == "NYC")),
  same_tracts_as_data_models = TRUE,
  same_neighbourhoods_as_data_models = TRUE)
stopifnot(step_check$tracts_out_of_step == step_check$data_models_tracts,
          step_check$tracts_into_step - step_check$tracts_dropped == step_check$tracts_out_of_step,
          step_check$tracts_intersecting_no_polygon - step_check$tracts_kept_with_zero_area_boundary_contact ==
            step_check$tracts_dropped)
r1_write_csv(edge |> dplyr::select(city, GEOID, neighborhood, largest_overlap_m2),
             "R1_13_zero_area_boundary_tracts.csv")

# ---- The tracts in the original NH dataset only --------------------------------------
exc_o <- readr::read_csv(paste0(output.folder, "nh_exclusion_reason_diagnosis.csv"),
                         show_col_types = FALSE, col_types = readr::cols(GEOID = "c"))
x <- nh_o[k_nho %in% extra, ]
dist_poly <- function(ct, g) {
  geom <- if (ct == "LA") la_geom[la_geom$GEOID == sub("^0", "", g), ] else nyc_geom[nyc_geom$GEOID == g, ]
  nb <- if (ct == "LA") neigh_la else neigh_nyc
  min(as.numeric(sf::st_distance(sf::st_transform(geom, crs), nb)))
}
tracts17 <- tibble(
  city = as.character(x$city), GEOID = as.character(x$GEOID),
  neighborhood_original = as.character(x$neighborhood),
  nh_eligible_original = !is.na(x$neighbor_visit_count_annual_avg) &
    !is.na(x$home_device_counts_total_parsed_annual_avg) &
    x$home_device_counts_total_parsed_annual_avg > 0,
  csi_non_missing = !is.na(x$community_severance_index),
  original_exclusion_reason = exc_o$exclusion_reason[match(
    key(x$city, x$GEOID), key(exc_o$city, exc_o$GEOID))]) |>
  dplyr::mutate(
    original_excluded = key(city, GEOID) %in% key(exc_o$city, exc_o$GEOID),
    distance_to_nearest_neighbourhood_polygon_m = mapply(dist_poly, city, GEOID))
no_advan <- exc_o[is.na(exc_o$exclusion_reason), ]
stopifnot(all(is.na(tracts17$neighborhood_original)),
          tracts17$distance_to_nearest_neighbourhood_polygon_m > 0,
          # the original "no Advan" tracts are all among these tracts
          all(key(no_advan$city, no_advan$GEOID) %in% extra),
          # eligible + excluded partition these tracts
          xor(tracts17$nh_eligible_original, tracts17$original_excluded))

# ---- Original full-range NH models: tracts lost to incomplete covariates ---------
# Eligible tracts with CSI and at least one missing variable of the saved fit's
# formula (read from the saved fit; no refit); mgcv drops these rows.
elig_o <- !is.na(nh_o$neighbor_visit_count_annual_avg) &
  !is.na(nh_o$home_device_counts_total_parsed_annual_avg) &
  nh_o$home_device_counts_total_parsed_annual_avg > 0
incomplete <- dplyr::bind_rows(lapply(CITIES, function(ct) {
  fit <- readRDS(paste0(generated.data.folder, sprintf(
    "neighbor_visit_primary_fit_city_%s_%s.rds", tolower(ct), NH_PERIOD)))
  v <- intersect(all.vars(formula(fit)), names(nh_o))
  r <- nh_o[nh_o$city == ct & elig_o & !is.na(nh_o$community_severance_index), ]
  inc <- !stats::complete.cases(as.data.frame(r)[, v])
  tibble(city = ct, eligible = sum(nh_o$city == ct & elig_o),
         eligible_with_csi = nrow(r), incomplete_covariates = sum(inc),
         incomplete_neighbourhood_missing_original_only_tract = sum(inc & is.na(r$neighborhood) &
                                                                      key(r$city, r$GEOID) %in% extra),
         incomplete_neighbourhood_missing_also_in_data_models = sum(inc & is.na(r$neighborhood) &
                                                                      !key(r$city, r$GEOID) %in% extra),
         incomplete_other_variable_missing = sum(inc & !is.na(r$neighborhood)),
         saved_full_range_nobs = stats::nobs(fit))
}))
stopifnot(incomplete$eligible_with_csi - incomplete$incomplete_covariates ==
            incomplete$saved_full_range_nobs,
          incomplete$incomplete_neighbourhood_missing_original_only_tract ==
            sapply(CITIES, function(ct) sum(tracts17$city == ct & tracts17$nh_eligible_original &
                                               tracts17$csi_non_missing)))
r1_write_csv(incomplete, "R1_13_original_full_range_incomplete.csv")

# ---- Definition of the stored z-score and ICE quintiles (original NH dataset) -----
csi <- nh_o$community_severance_index
z_pooled  <- (csi - mean(csi, na.rm = TRUE)) / sd(csi, na.rm = TRUE)
z_by_city <- ave(csi, nh_o$city, FUN = function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE))
q_pooled  <- dplyr::ntile(nh_o$ICE_inc, 5)
q_by_city <- ave(nh_o$ICE_inc, nh_o$city, FUN = function(v) dplyr::ntile(v, 5))
q_stored  <- as.integer(nh_o$ICE_inc_quintile)
defn <- tibble(
  stored_column = c("z_csi", "z_csi", "ICE_inc_quintile", "ICE_inc_quintile"),
  definition = c("pooled over both cities, all 3,312 tracts", "per city, all 3,312 tracts",
                 "pooled over both cities, all 3,312 tracts", "per city, all 3,312 tracts"),
  rows_differing = c(sum(abs(nh_o$z_csi - z_pooled) > 1e-9, na.rm = TRUE),
                     sum(abs(nh_o$z_csi - z_by_city) > 1e-9, na.rm = TRUE),
                     sum(q_stored != q_pooled, na.rm = TRUE),
                     sum(q_stored != q_by_city, na.rm = TRUE)))

stopifnot(defn$rows_differing[defn$definition == defn$definition[1]] == 0)

# Q1 / Q5 membership: stored (pooled) quintile vs per-city quintile, by city
q_lab <- function(q) ifelse(q == 1, "Q1", ifelse(q == 5, "Q5", "Q2-Q4"))
qx <- tibble(city = as.character(nh_o$city), pooled = q_lab(q_stored), per_city = q_lab(q_by_city)) |>
  dplyr::filter(!is.na(pooled)) |>
  dplyr::count(city, pooled, per_city, name = "tracts")
stopifnot(sum(qx$tracts) == sum(!is.na(q_stored)))
r1_write_csv(qx, "R1_13_ice_quintile_pooled_vs_per_city.csv")

r1_write_csv(sets,       "R1_13_tract_sets.csv")
r1_write_csv(step_check, "R1_13_neighbourhood_step_check.csv")
r1_write_csv(tracts17,   "R1_13_original_only_tracts.csv")
r1_write_csv(defn,       "R1_13_original_nh_dataset_definitions.csv")
print(as.data.frame(sets)); print(as.data.frame(step_check))
print(as.data.frame(tracts17)); print(as.data.frame(defn)); print(as.data.frame(qx))
