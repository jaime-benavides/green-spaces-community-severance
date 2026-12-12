rm(list = ls())

# R1_27_nh_self_origin_check.R
# Purpose: Reads the ACES output of R1_27a (raw DEVICE_HOME_AREAS, one row per
#          destination CBG-month and raw file) and reports how often the destination
#          CBG appears as its own home origin and its share of the NH offset (total
#          parsed home-origin device counts). Rebuilds the CBG annual-average offset
#          from the raw rows exactly as upstream (mean over monthly rows) and checks
#          it against the acs2019 CBG file of the primary NH model (R1_29c, destination
#          universe of R1_29d), then against the tract offset with self (R1_29d dataset)
#          of the primary NH analytic sample (same tracts as r1_analytic("nh"), R1_29e).
#          No model is fitted.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))
source(paste0(project.folder, "code_github/revision1/R1_29_nh_helpers.R"))

pad <- function(x, w) stringr::str_pad(gsub("[^0-9]", "", as.character(x)), w, "left", "0")

raw <- readr::read_csv(paste0(r1.generated.folder, "R1_27_nh_self_origin_cbg_month.csv"),
                       col_types = readr::cols(AREA = "c", source_file = "c", .default = "d")) |>
  mutate(AREA = pad(AREA, 12))
stopifnot(nrow(raw) > 0, setequal(unique(raw$MONTH), 1:12), all(raw$n_self_keys <= 1),
          all(raw$self_count <= raw$total_parsed))

# ---- CBG annual averages, as in compute_neighbor_home_annual_average.R --------
cbg_raw <- raw |> group_by(AREA) |>
  summarise(months_present_raw = n_distinct(MONTH), n_rows_raw = n(),
            avg_total_parsed_raw = mean(total_parsed), avg_self_count = mean(self_count),
            n_months_self_present = n_distinct(MONTH[self_present == 1]), .groups = "drop")

cbg <- r1_29_acs2019_file() |>
  filter(months_present == 12) |>
  mutate(GEOID_CBG = pad(GEOID_CBG, 12))
# The acs2019 file covers the metro areas; only CBGs in the five NYC boroughs and
# LA County (the R1_27a extract) can enter the study-area NH data.
study_counties <- c("36005", "36047", "36061", "36081", "36085", "06037")
n_cbg_outside <- sum(!substr(cbg$GEOID_CBG, 1, 5) %in% study_counties)
cbg <- cbg |> filter(substr(GEOID_CBG, 1, 5) %in% study_counties) |>
  left_join(cbg_raw, by = c("GEOID_CBG" = "AREA"))
stopifnot(!anyNA(cbg$avg_total_parsed_raw), all(cbg$months_present_raw == 12),
          all(abs(cbg$avg_total_parsed_raw - cbg$avg_home_device_counts_total_parsed) < 1e-6),
          # the destination's own devices are never in the numerator
          all(cbg$avg_neighbor_home_device_counts <=
                cbg$avg_home_device_counts_total_parsed - cbg$avg_self_count + 1e-6))

# ---- Green-space CBGs of the primary NH analytic sample ------------------------
gs <- readRDS(paste0(r1.generated.folder, "nh_cbg_has_greenspace_2019.rds")) |>
  mutate(GEOID_CBG = pad(GEOID_CBG, 12)) |> select(GEOID_CBG, has_greenspace)
# Offset with self: R1_29d dataset; tracts = primary NH analytic sample (R1_29e)
nh <- r1_29_analytic_nh(readRDS(paste0(r1.generated.folder, "R1_29_data_models_neighbor_visits_acs2019.rds"))) |>
  mutate(city = as.character(city))
nh_primary <- r1_analytic("nh")
stopifnot(identical(nh$GEOID11, nh_primary$GEOID11))
o  <- OUTCOMES[["nh"]]$offset
cbg_gs <- cbg |> inner_join(gs, by = "GEOID_CBG") |> filter(has_greenspace) |>
  mutate(TRACT_GEOID = pad(TRACT_GEOID, 11))

tract <- cbg_gs |> group_by(TRACT_GEOID, city) |>
  summarise(offset_rebuilt = sum(avg_total_parsed_raw), self_sum = sum(avg_self_count),
            n_cbg = n(), .groups = "drop") |>
  inner_join(nh |> select(GEOID11, city, offset = all_of(o)),
             by = c("TRACT_GEOID" = "GEOID11", "city"))
stopifnot(nrow(tract) == nrow(nh), all(abs(tract$offset_rebuilt - tract$offset) < 1e-6))

samples <- list(full_range = tract)
cbg_in <- function(t) cbg_gs |> semi_join(t, by = c("TRACT_GEOID", "city"))

# ---- Outputs -------------------------------------------------------------------
smry <- dplyr::bind_rows(lapply(names(samples), function(s) {
  t <- samples[[s]]; cg <- cbg_in(t)
  mo <- raw |> semi_join(cg, by = c("AREA" = "GEOID_CBG")) |>
    left_join(cg |> select(GEOID_CBG, city), by = c("AREA" = "GEOID_CBG"))
  dplyr::bind_rows(lapply(CITIES, function(ct) {
    tc <- t[t$city == ct, ]; cc <- cg[cg$city == ct, ]; mc <- mo[mo$city == ct, ]
    share_c <- cc$avg_self_count / cc$avg_home_device_counts_total_parsed
    share_t <- tc$self_sum / tc$offset
    tibble(sample = s, city = ct, n_tracts = nrow(tc), n_cbgs = nrow(cc),
      n_cbg_month_rows = nrow(mc), n_cbg_month_rows_self_present = sum(mc$self_present == 1),
      pct_cbg_month_rows_self_present = 100 * mean(mc$self_present == 1),
      n_cbgs_self_all_12_months = sum(cc$n_months_self_present == 12),
      n_cbgs_self_never = sum(cc$n_months_self_present == 0),
      cbg_self_share_median = median(share_c), cbg_self_share_q25 = quantile(share_c, .25),
      cbg_self_share_q75 = quantile(share_c, .75), cbg_self_share_max = max(share_c),
      tract_self_share_median = median(share_t), tract_self_share_q25 = quantile(share_t, .25),
      tract_self_share_q75 = quantile(share_t, .75), tract_self_share_min = min(share_t),
      tract_self_share_max = max(share_t),
      pooled_self_share = sum(tc$self_sum) / sum(tc$offset))
  }))
}))
valid <- tibble(check = c("CBGs (12-month) in acs2019 file outside the study counties (not used)",
                          "CBGs (12-month) in acs2019 file, study counties, matched to raw rows",
                          "CBGs with rebuilt offset = acs2019-file offset (|diff| < 1e-6)",
                          "CBG-month raw rows (NYC 5 boroughs + LA County, all files)",
                          "AREA-months with more than one raw row",
                          "NH analytic tracts with rebuilt offset = offset with self (|diff| < 1e-6)"),
                value = c(n_cbg_outside, nrow(cbg), sum(abs(cbg$avg_total_parsed_raw - cbg$avg_home_device_counts_total_parsed) < 1e-6),
                          nrow(raw), sum(duplicated(raw[, c("AREA", "MONTH")])),
                          sum(abs(tract$offset_rebuilt - tract$offset) < 1e-6)))
r1_write_csv(smry,  "R1_27_nh_self_origin_summary.csv")
r1_write_csv(valid, "R1_27_nh_self_origin_validation.csv")
print(as.data.frame(valid)); print(as.data.frame(smry), width = 250)

# ---- Plain-text results ------------------------------------------------------------
pct <- function(x, d = 1) formatC(100 * x, format = "f", digits = d)
big <- function(x) format(x, big.mark = ",")
v <- setNames(valid$value, valid$check)
txt <- c(
  "R1_27 - Destination CBG as its own home origin in the NH offset (Reviewer 4, Comment 1)",
  paste0("Generated by code_github/revision1/R1_27_nh_self_origin_check.R on ", Sys.Date(), "."),
  "Raw extract: data/generated/revision1/R1_27_nh_self_origin_cbg_month.csv (R1_27a, run on ACES).",
  "",
  "QUESTION",
  "Does the destination CBG's own GEOID appear as a home origin in Advan DEVICE_HOME_AREAS, and",
  "is it excluded from the neighboring-home numerator but included in the offset?",
  "",
  "CODE (dewey_dta_walking/scripts/derive_neighbor_home_device_metrics.R; ACES copy byte-identical)",
  "- Numerator: origins in the neighbor set; the destination is removed from that set",
  "  (setdiff(reference_proj$GEOID_REF[hits], active_geoid), line 146).",
  "- Offset (HOME_DEVICE_COUNTS_TOTAL_PARSED): sum of all parsed home-origin counts, no filter (line 180).",
  "- Units: monthly device counts per home CBG (not stops); annual value = mean of 12 monthly values;",
  "  numerator and offset are both summed over the same green-space CBGs of the tract (R1_29_nh_helpers.R).",
  "",
  "VALIDATION",
  paste0("- Raw CBG-month rows read (5 NYC boroughs + LA County, 12 months): ", big(v[[4]]),
         "; AREA-months with more than one row: ", v[[5]]),
  paste0("- Study-county 12-month CBGs in the acs2019 file (R1_29c/d): ", big(v[[2]]),
         "; offset rebuilt from raw equals the file value for ", big(v[[3]]), " (|diff| < 1e-6)"),
  paste0("- acs2019-file CBGs outside the study counties (not used by the models): ", big(v[[1]])),
  paste0("- Primary NH analytic tracts (full range) whose rebuilt offset equals the offset with self: ", big(v[[6]]),
         " of ", big(nrow(tract))),
  "- The numerator never exceeds offset minus the destination's own devices (checked for every CBG).",
  "",
  "RESULTS (self share = destination's own devices / offset)",
  unlist(lapply(seq_len(nrow(smry)), function(i) with(smry[i, ], paste0(
    "- ", sample, " ", city, ": tracts ", big(n_tracts), ", CBGs ", big(n_cbgs),
    "; CBG-months with a self entry ", big(n_cbg_month_rows_self_present), " / ", big(n_cbg_month_rows),
    " (", pct(pct_cbg_month_rows_self_present / 100), "%); CBGs never with a self entry ", n_cbgs_self_never,
    "; tract self share median ", pct(tract_self_share_median), "% (IQR ", pct(tract_self_share_q25), "-",
    pct(tract_self_share_q75), "%), max ", pct(tract_self_share_max), "%, pooled ", pct(pooled_self_share), "%")))),
  "",
  "CONCLUSION",
  "The destination CBG appears as its own home origin in almost all CBG-months. Those devices are",
  "excluded from the neighboring-home numerator and included in the upstream offset; the primary NH",
  "model (R1_29e) removes them from the offset as well.")
writeLines(txt, paste0(r1.output.folder, "R1_27_nh_self_origin_results.txt"))
message("Saved: ", r1.output.folder, "R1_27_nh_self_origin_results.txt")
