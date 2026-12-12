rm(list = ls())

# R1_29a_nh_reference_bg2010.R
# Purpose: 2010-geography block-group reference for the NH neighbor sets (parallel
#          version of the NH numerator). Advan 2019 home-origin and destination GEOIDs
#          are 2010 block groups; the primary upstream reference is 2020 geography.
#          The upstream reference geometry is barrier_factor_us_cities/data/generated/cbg_sf.rds,
#          built by barrier_factor_us_cities/code/data_prep/a_01_prep_cbg_spatial_units.R:
#          tidycensus::get_acs(block group, acs5, year = 2023, geometry = TRUE,
#          keep_geo_vars = TRUE) -> pivot_wider -> st_as_sf -> st_make_valid -> st_transform(5070).
#          This script applies the same chain with year = 2023 (control) and year = 2019
#          (ACS 2015-2019, 2010 geography; the only change), NY, NJ, CT and CA, keeps the
#          block groups intersecting the 0.5-mile buffer of the study counties (all possible
#          neighbors), prepares them as upstream (normalized GEOID, no empty/duplicated
#          GEOID) and builds N(d) for every study-county block group with the rule of
#          derive_neighbor_home_device_metrics.R (reference polygons intersecting the
#          0.5-mile buffer of d, d removed).
#          Checks (stop if not met): the 2023 rebuild has binary-identical polygons to cbg_sf.rds;
#          its N(d) pairs equal the R1_28 primary-reference pairs (upstream N(d)); its empty
#          polygons are the upstream destinations with a blank CBSA name; every R1_rerun_06
#          study block group has a 2019 polygon.
# Inputs:  tidycensus downloads; barrier_factor_us_cities/data/generated/cbg_sf.rds and
#          data/raw/geometry/tl_2019_us_cbsa.shp, dewey_barrier_geoid_reference.rds (read-only);
#          R1_28 pairs, numerators and origin keys; nh_cbg_has_greenspace_2019.rds.
# Outputs: data/generated/revision1/R1_29_nh_reference_acs.rds (list: acs2023, acs2019),
#          data/generated/revision1/R1_29_nh_neighbor_pairs_acs.csv (geom, AREA, ORIGIN),
#          data/generated/revision1/R1_29_nh_destinations_acs.csv (destination universe flags),
#          output/revision1/R1_29_nh_reference_checks.csv.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))
library(sf)
options(tigris_use_cache = TRUE)

study_counties <- c("36005", "36047", "36061", "36081", "36085", "06037")
states   <- c("NY", "NJ", "CT", "CA")
buffer_m <- as.numeric(units::set_units(units::set_units(0.5, "miles"), "m"))
barrier_cbg <- file.path(dirname(project.folder), "barrier_factor_us_cities/data/generated/cbg_sf.rds")
normalize_geoid <- function(x) gsub("[^0-9]", "", as.character(x))

# ---- Upstream geometry chain (a_01_prep_cbg_spatial_units.R), one ACS variable ------
get_ref <- function(yr) {
  bg <- purrr::map_dfr(states, ~ tidycensus::get_acs(geography = "block group",
          variables = c(total_pop = "B01003_001"), survey = "acs5", year = yr, state = .x,
          geometry = TRUE, keep_geo_vars = TRUE))
  bg |> select(GEOID, variable, estimate, geometry) |>
    tidyr::pivot_wider(names_from = variable, values_from = estimate) |>
    st_as_sf() |> st_make_valid() |> st_transform(5070) |>
    mutate(GEOID_REF = normalize_geoid(GEOID)) |> select(GEOID_REF)
}
acs <- list(acs2023 = get_ref(2023), acs2019 = get_ref(2019))

# ---- Reference and N(d) (derive_neighbor_home_device_metrics.R) ----------------------
build <- function(p) {
  study_u <- p[substr(p$GEOID_REF, 1, 5) %in% study_counties, ] |>
    mutate(cty = substr(GEOID_REF, 1, 5)) |> group_by(cty) |> summarise(.groups = "drop")
  # study-county block groups always kept (upstream reference is national, unfiltered)
  ref <- p[substr(p$GEOID_REF, 1, 5) %in% study_counties |
           lengths(st_intersects(p, st_buffer(study_u, dist = 1.1 * buffer_m))) > 0, ]
  ref <- ref[nzchar(ref$GEOID_REF) & !duplicated(ref$GEOID_REF), ]
  dest <- ref$GEOID_REF[substr(ref$GEOID_REF, 1, 5) %in% study_counties]
  hits <- st_intersects(st_buffer(ref[match(dest, ref$GEOID_REF), ], dist = buffer_m), ref)
  pairs <- tibble(AREA = rep(dest, lengths(hits)), ORIGIN = ref$GEOID_REF[unlist(hits)]) |>
    filter(AREA != ORIGIN)
  stopifnot(!anyDuplicated(pairs))
  list(ref = ref, dest = dest, pairs = pairs)
}
B <- lapply(acs, build)

# ---- Control 1: 2023 rebuild = upstream geometry (binary identity) -------------------
up <- readRDS(barrier_cbg)
up <- up[substr(up$GEOID, 1, 2) %in% c("36", "34", "09", "06"), ]
stopifnot(st_crs(up) == st_crs(acs$acs2023), setequal(up$GEOID, acs$acs2023$GEOID_REF))
g_up <- st_geometry(up)[match(acs$acs2023$GEOID_REF, up$GEOID)]
same_geom <- vapply(seq_len(nrow(acs$acs2023)), function(i)
  identical(st_as_binary(g_up[i])[[1]], st_as_binary(st_geometry(acs$acs2023)[i])[[1]]), logical(1))
stopifnot(all(same_geom))

# ---- Control 2: 2023 N(d) = upstream N(d) (R1_28 primary-reference pairs) -------------
p28 <- readr::read_csv(paste0(r1.generated.folder, "R1_28_nh_neighbor_pairs.csv"),
                       col_types = readr::cols(.default = "c")) |> filter(ref == "primary")
p23 <- B$acs2023$pairs
# (destinations with an empty N(d) have no pair row, upstream and here alike)
up_dest <- up$GEOID[substr(up$GEOID, 1, 5) %in% study_counties]
stopifnot(setequal(up_dest, B$acs2023$dest), nrow(dplyr::setdiff(p28 |> select(AREA, ORIGIN), p23)) == 0,
          nrow(dplyr::setdiff(p23, p28 |> select(AREA, ORIGIN))) == 0)

# ---- Destination universe (export_neighbor_home_2019_full_year_nyc_la.R) -------------
# Upstream keeps destinations whose CBSA_NAME_REF is the NY or LA CBSA. CBSA_NAME_REF
# comes from the barrier-factor runs: block groups intersecting the 2019 CBSA polygons,
# one CBSA kept per block group (collect_completed_aces_barrier_outputs_sf.R). Per
# reference: empty polygon (st_make_valid output), CBSAs the polygon intersects, and the
# upstream CBSA_NAME_REF of the GEOID (when it exists in the upstream reference).
cbsa <- st_read(file.path(dirname(project.folder), "barrier_factor_us_cities/data/raw/geometry/tl_2019_us_cbsa.shp"),
                quiet = TRUE) |> st_transform(5070)
up_ref <- readRDS(file.path(dirname(project.folder), "dewey_dta_walking/data/reference/dewey_barrier_geoid_reference.rds")) |>
  st_drop_geometry() |> mutate(GEOID_REF = normalize_geoid(GEOID_REF))
dest_tab <- bind_rows(lapply(names(B), function(k) {
  d <- B[[k]]$ref[match(B[[k]]$dest, B[[k]]$ref$GEOID_REF), ]
  hit <- st_intersects(d, cbsa)
  tibble(geom = k, GEOID_REF = d$GEOID_REF, empty_polygon = st_is_empty(d),
         cbsa_intersected = vapply(hit, function(h) paste(sort(cbsa$NAME[h]), collapse = " | "), ""),
         upstream_cbsa_name = up_ref$CBSA_NAME_REF[match(d$GEOID_REF, up_ref$GEOID_REF)])
}))
# Control: upstream blank CBSA_NAME_REF = empty polygon in the acs2023 rebuild.
d23 <- dest_tab |> filter(geom == "acs2023")
stopifnot(!anyNA(d23$upstream_cbsa_name),
          identical(d23$empty_polygon, !nzchar(d23$upstream_cbsa_name)),
          all(d23$cbsa_intersected[d23$empty_polygon] == ""))

# ---- Coverage of the Advan GEOIDs and study block groups (2019 reference) ------------
num  <- readr::read_csv(paste0(r1.generated.folder, "R1_28_nh_numerator_rebuilt_cbg_month.csv"),
                        col_types = readr::cols(.default = "c"))
keys <- readr::read_csv(paste0(r1.generated.folder, "R1_28_nh_origin_keys.csv"),
                        col_types = readr::cols(ORIGIN = "c", .default = "d"))
adv_dest <- unique(num$AREA)
ref_counties <- sort(unique(substr(B$acs2019$ref$GEOID_REF, 1, 5)))
keys_ref <- keys |> filter(substr(ORIGIN, 1, 5) %in% ref_counties)
gs <- readRDS(paste0(r1.generated.folder, "nh_cbg_has_greenspace_2019.rds")) |>
  st_drop_geometry() |> mutate(GEOID_CBG = normalize_geoid(GEOID_CBG))
stopifnot(all(gs$GEOID_CBG %in% B$acs2019$dest))

# ---- Outputs -----------------------------------------------------------------------
per_kind <- bind_rows(lapply(names(B), function(k) {
  x <- B[[k]]; dt <- dest_tab[dest_tab$geom == k, ]; gsg <- gs$GEOID_CBG[gs$has_greenspace]
  oth <- vapply(strsplit(dt$cbsa_intersected, " | ", fixed = TRUE), function(n)
    any(!n %in% c("New York-Newark-Jersey City, NY-NJ-PA", "Los Angeles-Long Beach-Anaheim, CA")), logical(1))
  tibble(check = paste0(k, ": ", c(
    "block groups downloaded (NY, NJ, CT, CA)",
    "reference block groups (within the 0.5-mile buffer of the study counties)",
    "destination block groups (study counties)",
    "destination-neighbor pairs, N(d)",
    "distinct neighbor block groups",
    "Advan destination GEOIDs (R1_28 numerators) with a polygon",
    "Advan home-origin GEOIDs in the reference counties with a polygon",
    "  destination polygons of type GEOMETRYCOLLECTION (st_make_valid output)",
    "  destinations with an empty N(d)",
    "R1_rerun_06 study block groups with a polygon",
    "  of which green-space block groups",
    "  green-space block groups with an empty N(d)",
    "  destinations with an empty polygon (no CBSA; outside the upstream destination set)",
    "    of which green-space block groups",
    "  destinations whose polygon intersects a CBSA other than NY or LA",
    "    of which green-space block groups")),
    value = c(nrow(acs[[k]]), nrow(x$ref), length(x$dest), nrow(x$pairs), n_distinct(x$pairs$ORIGIN),
              sum(adv_dest %in% x$dest), sum(keys_ref$ORIGIN %in% x$ref$GEOID_REF),
              sum(st_geometry_type(x$ref[x$ref$GEOID_REF %in% x$dest, ]) == "GEOMETRYCOLLECTION"),
              sum(!x$dest %in% x$pairs$AREA),
              sum(gs$GEOID_CBG %in% x$dest), sum(gs$GEOID_CBG[gs$has_greenspace] %in% x$dest),
              sum(gs$GEOID_CBG[gs$has_greenspace] %in% setdiff(x$dest, x$pairs$AREA)),
              sum(dt$empty_polygon), sum(dt$empty_polygon & dt$GEOID_REF %in% gsg),
              sum(oth), sum(oth & dt$GEOID_REF %in% gsg)))
}))
checks <- bind_rows(tibble(check = c(
  "Upstream cbg_sf.rds block groups (NY, NJ, CT, CA)",
  "  binary-identical polygons in the acs2023 rebuild",
  "R1_28 primary-reference pairs (upstream N(d))",
  "  reproduced by acs2023 N(d)",
  "Advan destination GEOIDs (R1_28 numerators)",
  "Advan home-origin GEOIDs in the reference counties",
  "R1_rerun_06 study block groups",
  "  of which green-space block groups"),
  value = c(nrow(up), sum(same_geom), nrow(p28),
            nrow(dplyr::intersect(p28 |> select(AREA, ORIGIN), p23)),
            length(adv_dest), nrow(keys_ref), nrow(gs), sum(gs$has_greenspace))), per_kind)

pairs <- bind_rows(lapply(names(B), function(k) B[[k]]$pairs |> mutate(geom = k))) |>
  select(geom, AREA, ORIGIN)
saveRDS(lapply(B, `[[`, "ref"), paste0(r1.generated.folder, "R1_29_nh_reference_acs.rds"))
readr::write_csv(pairs, paste0(r1.generated.folder, "R1_29_nh_neighbor_pairs_acs.csv"))
readr::write_csv(dest_tab, paste0(r1.generated.folder, "R1_29_nh_destinations_acs.csv"))
r1_write_csv(checks, "R1_29_nh_reference_checks.csv")
print(as.data.frame(checks))
