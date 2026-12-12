rm(list = ls())

# 08b1_diagnose_nh_exclusion_reason.R
# Purpose: Classifies each excluded NH tract's reason (structural, data-gap,
#          no CBG data); output feeds Supplementary Table S1. Revision 1: CBG file
#          and NH dataset of the primary NH model (R1_29c-e).

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))
source(paste0(project.folder, "code_github/revision1/R1_29_nh_helpers.R"))

# Revision 1 run: data_models.rds (R1_rerun_05) and every other input and output
# are in the revision1 folders.
generated.data.folder <- paste0(generated.data.folder, "revision1/")
output.folder         <- paste0(output.folder, "revision1/")

library(dplyr)
library(readr)
library(stringr)
library(sf)
library(tigris)

options(tigris_use_cache = TRUE)

pad_geoid <- function(x, width) {
  stringr::str_pad(gsub("[^0-9]", "", as.character(x)), width, "left", "0")
}

# ---- Load inputs -------------------------------------------------------------

# CBG NH file of the primary NH model: acs2019 numerator (R1_29c) in the
# destination universe of R1_29d (R1_29_nh_helpers.R), all months
cbg_all_raw <- r1_29_acs2019_file() |>
  mutate(GEOID_CBG = pad_geoid(GEOID_CBG, 12), TRACT_GEOID = pad_geoid(TRACT_GEOID, 11)) |>
  select(GEOID_CBG, TRACT_GEOID, city, months_present)

# Study-area CBG green-space flags (PAD-US AR polygons > 400 m^2), saved by
# R1_rerun_06; not recomputed here
bg_sf <- r1_29_bg_sf

# ---- Join green-space match status onto every CBG, regardless of months ------
# has_greenspace is TRUE/FALSE only when the CBG geometry matched a TIGER
# block group inside the study-area boundary; NA means the geometry match
# itself failed (not evidence about proximity to green space either way).

cbg_gs_flag <- cbg_all_raw |>
  left_join(select(bg_sf, GEOID_CBG, has_greenspace), by = "GEOID_CBG")

# ---- Classify each tract's exclusion reason unambiguously --------------------

tract_summary <- cbg_gs_flag |>
  group_by(TRACT_GEOID, city) |>
  summarise(
    n_cbgs                 = n(),
    n_matched               = sum(!is.na(has_greenspace)),
    n_unmatched             = sum(is.na(has_greenspace)),
    n_confirmed_greenspace  = sum(has_greenspace, na.rm = TRUE),
    n_confirmed_no_greenspace = sum(!has_greenspace & !is.na(has_greenspace)),
    n_greenspace_cbg_12mo   = sum(has_greenspace & months_present == 12, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(
    exclusion_reason = case_when(
      n_confirmed_greenspace > 0 & n_greenspace_cbg_12mo == 0 ~
        "data_gap_greenspace_cbg_incomplete_months",
      n_confirmed_greenspace == 0 & n_unmatched == 0 ~
        "structural_no_greenspace_cbg_confirmed",
      n_confirmed_greenspace == 0 & n_unmatched > 0 ~
        "indeterminate_unmatched_geometry",
      TRUE ~ "included_has_greenspace_12mo"
    )
  )

# ---- Restrict to tracts actually excluded from the NH analytic sample --------
# Primary NH modeling dataset saved by R1_29e

model_dt <- readRDS(paste0(
  generated.data.folder,
  "data_models_neighbor_visits_annual_average_2019_full_year.rds"
)) |>
  mutate(GEOID = pad_geoid(GEOID, 11))

excluded <- model_dt |>
  filter(is.na(neighbor_visit_count_annual_avg)) |>
  select(GEOID, city) |>
  left_join(tract_summary, by = c("GEOID" = "TRACT_GEOID", "city" = "city"))

cat("Excluded tracts (NA neighboring-home visits):", nrow(excluded), "\n\n")
cat("Exclusion reason breakdown:\n")
print(table(excluded$exclusion_reason, useNA = "always"))

write_csv(
  excluded,
  paste0(output.folder, "nh_exclusion_reason_diagnosis.csv")
)

message("Exclusion-reason diagnosis saved to: ",
        output.folder, "nh_exclusion_reason_diagnosis.csv")
