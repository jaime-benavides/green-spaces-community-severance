rm(list = ls())

# 08b2_generate_supp_table_nh_missingness.R
# Purpose: Builds Supplementary Table S1 comparing NH-missing tracts to
#          the NH analytic sample.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))

# Revision 1 run: data_models.rds (R1_rerun_05) and every other input and output
# are in the revision1 folders.
generated.data.folder <- paste0(generated.data.folder, "revision1/")
output.folder         <- paste0(output.folder, "revision1/")

library(dplyr)
library(readr)
library(mgcv)

dt <- readRDS(paste0(
  generated.data.folder,
  "data_models_neighbor_visits_annual_average_2019_full_year.rds"
))

fmt_med_iqr <- function(x) {
  med <- median(x, na.rm = TRUE)
  q1  <- quantile(x, 0.25, na.rm = TRUE)
  q3  <- quantile(x, 0.75, na.rm = TRUE)
  # pick decimal places based on magnitude (max 2)
  dp <- if (abs(med) >= 100) 0 else if (abs(med) >= 1) 1 else 2
  sprintf(paste0("%.", dp, "f (%.", dp, "f, %.", dp, "f)"), med, q1, q3)
}

fmt_n_pct <- function(n, total) {
  sprintf("%d (%.1f\\%%)", n, n / total * 100)
}

cont_vars <- list(
  "Population density (per km\\textsuperscript{2})" = "pop_dens",  # popn/area_km2 (01_prep_ses.R)
  "Total population"                      = "TotPop",
  "Building density"                      = "building_density",
  "Community Severance Index"             = "community_severance_index",
  "NDVI"                                  = "NDVI",
  "Distance to nearest green space (m)"  = "closest_greenspace",
  "ICE income"                            = "ICE_inc",
  "\\% Poverty"                           = "perc.pov",
  "\\% Black"                             = "perc.black",
  "\\% Hispanic"                          = "perc.hisp"
)

quintile_levels <- c(
  "Q1 (Most Disadvantaged)", "Q2", "Q3", "Q4", "Q5 (Most Advantaged)"
)
# display labels (data levels above are matched, not printed)
quintile_display <- c(
  "Q1 (Most disadvantaged)", "Q2", "Q3", "Q4", "Q5 (Most advantaged)"
)
stopifnot(all(quintile_levels %in% unique(as.character(dt$ICE_inc_quintile))))

# exclusion-reason breakdown, traced to output/nh_exclusion_reason_diagnosis.csv
# (code_github/08b1_diagnose_nh_exclusion_reason.R), split by city
excl_reason <- read_csv(
  paste0(output.folder, "nh_exclusion_reason_diagnosis.csv"),
  show_col_types = FALSE
)

build_city_subtable <- function(city_label, city_name, label_suffix) {
  missing <- filter(dt, city == city_label, is.na(neighbor_visit_count_annual_avg))
  present <- filter(dt, city == city_label, !is.na(neighbor_visit_count_annual_avg))

  n_miss <- nrow(missing)
  n_pres <- nrow(present)

  rows <- list()

  for (label in names(cont_vars)) {
    v <- cont_vars[[label]]
    rows[[label]] <- c(fmt_med_iqr(missing[[v]]), fmt_med_iqr(present[[v]]))
  }

  for (i in seq_along(quintile_levels)) {
    ql <- quintile_levels[i]
    rows[[paste0("\\hspace{1em}", quintile_display[i])]] <- c(
      fmt_n_pct(sum(missing$ICE_inc_quintile == ql, na.rm = TRUE), n_miss),
      fmt_n_pct(sum(present$ICE_inc_quintile == ql, na.rm = TRUE), n_pres)
    )
  }

  header <- c(
    "\\begin{subtable}{\\textwidth}",
    "\\centering",
    paste0("\\subcaption{", city_name, "}"),
    paste0("\\label{tab:nh_missingness_", label_suffix, "}"),
    "\\footnotesize",  # fits both city panels and the notes on one page
    "\\begin{tabular}{lcc}",
    "\\toprule",
    "Characteristic & Ineligible tracts & Eligible tracts \\\\",
    paste0(
      " & ($n$ = ", n_miss, ") & ($n$ = ", n_pres, ") \\\\"
    ),
    "\\midrule",
    "\\multicolumn{3}{c}{\\textit{Continuous variables, median (Q1, Q3)}} \\\\"
  )

  body <- character(0)
  quintile_started <- FALSE

  for (label in names(rows)) {
    vals <- rows[[label]]
    if (grepl("Q1", label) && !quintile_started) {
      body <- c(
        body,
        "\\multicolumn{3}{c}{\\textit{ICE income quintile, N (\\%)}} \\\\"
      )
      quintile_started <- TRUE
    }
    body <- c(body, paste0(label, " & ", vals[1], " & ", vals[2], " \\\\"))
  }

  city_excl <- filter(excl_reason, city == city_label)
  n_structural <- sum(city_excl$exclusion_reason ==
    "structural_no_greenspace_cbg_confirmed", na.rm = TRUE)
  n_data_gap <- sum(is.na(city_excl$exclusion_reason))
  stopifnot(nrow(city_excl) == n_miss, n_structural + n_data_gap == n_miss)

  # the table note states this for all ineligible tracts
  stopifnot(n_data_gap == 0, n_structural == n_miss)

  footer <- c(
    "\\bottomrule",
    "\\end{tabular}",
    "\\end{subtable}"
  )

  c(header, body, footer)
}

la_subtable  <- build_city_subtable("LA", "Los Angeles", "la")
nyc_subtable <- build_city_subtable("NYC", "New York City", "nyc")

# tableorg (sn-jnl's saved table env, no threeparttable) with the label inside
# the caption, so the label resolves to the table number, not the subtable
outer_header <- c(
  "\\begin{tableorg}[h]",
  "\\centering",
  paste0(
    "\\caption{Characteristics of census tracts ineligible and eligible for the ",
    "neighboring-home visits analysis, ",
    "Los Angeles and New York City, 2019\\label{tab:supp_eligibility}}"
  )
)

# Tracts with missing ICE income quintile, by city and group (from the data)
n_ice_na <- function(city_label, excluded) {
  sum(dt$city == city_label &
      is.na(dt$neighbor_visit_count_annual_avg) == excluded &
      is.na(dt$ICE_inc_quintile))
}

# Eligible tracts excluded from the primary NH model for missing CSI or a model
# covariate (ADJ_COVARS + neighborhood random intercept); final n must equal the
# saved primary NH model (R1_rerun_07)
model_vars <- c("community_severance_index", "perc.black", "perc.hisp", "perc.pov",
                "pop_dens", "building_density", "neighborhood")
n_model_excl <- function(city_label) {
  d <- filter(dt, city == city_label, !is.na(neighbor_visit_count_annual_avg))
  n_ex <- sum(!stats::complete.cases(as.data.frame(d)[, model_vars]))
  fit <- readRDS(paste0(generated.data.folder, "neighbor_visit_primary_fit_city_",
                        tolower(city_label), "_2019_full_year.rds"))
  stopifnot(nrow(d) - n_ex == stats::nobs(fit))
  n_ex
}
n_city <- function(city_label, excluded) {
  sum(dt$city == city_label & is.na(dt$neighbor_visit_count_annual_avg) == excluded)
}
fmt_k <- function(x) formatC(x, big.mark = ",", format = "d")

outer_footer <- c(
  "\\par\\vspace{0.5em}",
  paste0(
    "{\\footnotesize Values are median (Q1, Q3) or N (\\%). Ineligible tracts ",
    "lacked a destination census block group intersecting qualifying accessible ",
    "green space larger than 400~m\\textsuperscript{2} (LA: ",
    fmt_k(n_city("LA", TRUE)), "/", fmt_k(sum(dt$city == "LA")), " tracts; NYC: ",
    fmt_k(n_city("NYC", TRUE)), "/", fmt_k(sum(dt$city == "NYC")), " tracts). ",
    "Among eligible tracts, an additional ", n_model_excl("LA"), " in LA and ",
    n_model_excl("NYC"), " in NYC were excluded from the final adjusted models ",
    "because of missing CSI or covariate information. ICE income quintile was ",
    "missing for ", n_ice_na("LA", TRUE), " ineligible and ", n_ice_na("LA", FALSE),
    " eligible tracts in LA and ", n_ice_na("NYC", TRUE), " ineligible and ",
    n_ice_na("NYC", FALSE), " eligible tracts in NYC. Quintile percentages were ",
    "calculated using the total number of tracts in each column; therefore, counts ",
    "do not sum to the column totals and percentages do not sum to 100\\%. ",
    "Poverty and Black and Hispanic population shares are reported as proportions.}"
  ),
  "\\end{tableorg}"
)

latex_lines <- c(
  outer_header,
  la_subtable, "", "\\vspace{1em}", "",
  nyc_subtable,
  outer_footer
)

out_path <- paste0(output.folder, "supp_table_nh_missingness.tex")
writeLines(latex_lines, out_path)
message("Supplementary missingness table saved to: ", out_path)
