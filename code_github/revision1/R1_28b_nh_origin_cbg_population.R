rm(list = ls())

# R1_28b_nh_origin_cbg_population.R
# Purpose: Downloads ACS 2015-2019 5-year block-group total population (B01003_001,
#          2010 block-group geography, as the Advan home-origin GEOIDs) for every county that
#          contains an origin CBG of the rebuilt 0.5-mile neighbor sets (R1_28a pairs).
#          Saves data/generated/revision1/R1_28_nh_origin_cbg_population_acs2019.rds.
#          Also saves the ACS 2016-2020 block-group list (2020 geography) of the same
#          counties, used only to classify GEOID vintage (R1_28_nh_origin_cbg_population_acs2020.rds).
#          Needs CENSUS_API_KEY.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))

pairs <- readr::read_csv(paste0(r1.generated.folder, "R1_28_nh_neighbor_pairs.csv"),
                         col_types = readr::cols(.default = "c"))
stopifnot(all(nchar(pairs$ORIGIN) == 12))
cty <- sort(unique(substr(pairs$ORIGIN, 1, 5)))

get_bg <- function(yr) dplyr::bind_rows(lapply(cty, function(cc) {
  tidycensus::get_acs(geography = "block group", variables = "B01003_001", year = yr,
                      survey = "acs5", state = substr(cc, 1, 2), county = substr(cc, 3, 5))
})) |>
  transmute(GEOID_CBG = GEOID, pop_acs = estimate, pop_moe = moe)
for (yr in c(2019, 2020)) {
  pop <- get_bg(yr)
  stopifnot(!anyDuplicated(pop$GEOID_CBG), all(nchar(pop$GEOID_CBG) == 12),
            setequal(unique(substr(pop$GEOID_CBG, 1, 5)), cty))
  message("ACS ", yr, " 5-year - counties: ", length(cty), "; block groups: ", nrow(pop))
  saveRDS(pop, paste0(r1.generated.folder, "R1_28_nh_origin_cbg_population_acs", yr, ".rds"))
}
