rm(list = ls())

# R1_34_table_r6_sample_selection.R
# Purpose: Tract-level (GEOID) verification of the sample selection of the six
#          primary models (R3.14 Table R6): initial population, eligibility, CSI and
#          covariate exclusions, NH construction stages, and reconciliation with the
#          saved model objects. Read-only: reads saved data and models, writes CSVs
#          and the supplementary sample-selection table (LaTeX).

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))
source(paste0(project.folder, "code_github/revision1/R1_29_nh_helpers.R"))

pad11 <- function(x) r1_29_pad(x, 11)
COV   <- c(ADJ_COVARS, "neighborhood")
geo_list <- function(x) if (length(x)) paste(sort(x), collapse = ";") else ""

# ---- 1. Initial population (Q1-Q3) -----------------------------------------------
dm <- readRDS(paste0(r1.generated.folder, "data_models.rds"))
nh <- readRDS(paste0(r1.generated.folder, "data_models_neighbor_visits_annual_average_", NH_PERIOD, ".rds"))
dm$GEOID11 <- pad11(dm$GEOID); dm$city <- as.character(dm$city)
nh$GEOID11 <- pad11(nh$GEOID); nh$city <- as.character(nh$city)
stopifnot(!anyDuplicated(dm$GEOID11), !anyDuplicated(nh$GEOID11),
          setequal(paste(dm$city, dm$GEOID11), paste(nh$city, nh$GEOID11)))

# Shared columns of the NDVI/distance dataset and the NH dataset are identical by GEOID
nh_m   <- nh[match(dm$GEOID11, nh$GEOID11), ]
shared <- setdiff(intersect(names(dm), names(nh)), c("GEOID", "city", "GEOID11"))
shared_diff <- shared[!vapply(shared, function(v) identical(dm[[v]], nh_m[[v]]), logical(1))]
stopifnot(length(shared_diff) == 0, identical(dm$city, nh_m$city))

src_geo <- function(f, ct) {
  x <- readRDS(paste0(generated.data.folder, sprintf(f, tolower(ct))))
  if (inherits(x, "sf")) x <- sf::st_drop_geometry(x)
  x$GEOID11 <- pad11(x$GEOID); x
}
r13_drop <- readr::read_csv(paste0(r1.output.folder, "R1_13_original_only_tracts.csv"), show_col_types = FALSE)
r13_step <- readr::read_csv(paste0(r1.output.folder, "R1_13_neighbourhood_step_check.csv"), show_col_types = FALSE)
r13_geo_col <- intersect(c("GEOID11", "GEOID"), names(r13_drop))[1]

init_rows <- list(); dropped_rows <- list()
for (ct in CITIES) {
  ice  <- src_geo("krieger_ice_%s.rds", ct)
  ndvf <- src_geo("ndvi_%s_census_tract.rds", ct)
  csif <- src_geo("community_severance_%s_census_tract.rds", ct)
  sesf <- src_geo("ses_ice_%s.rds", ct)
  d    <- dm[dm$city == ct, ]
  drop <- setdiff(ice$GEOID11, d$GEOID11)
  r13  <- pad11(r13_drop[[r13_geo_col]][r13_drop$city == ct])
  stopifnot(!anyDuplicated(ice$GEOID11), all(d$GEOID11 %in% ice$GEOID11), setequal(drop, r13),
            all(d$GEOID11 %in% ndvf$GEOID11), all(d$GEOID11 %in% csif$GEOID11),
            all(d$GEOID11 %in% sesf$GEOID11))
  init_rows[[ct]] <- tibble(
    city = ct, n_krieger_ice_tracts = nrow(ice), n_modeling_dataset = nrow(d),
    n_dropped_step5 = length(drop), dropped_equal_R1_13 = setequal(drop, r13),
    geoid_unique_data_models = !anyDuplicated(d$GEOID11),
    geoid_unique_nh_dataset = !anyDuplicated(nh$GEOID11[nh$city == ct]),
    nh_dataset_same_geoids = setequal(d$GEOID11, nh$GEOID11[nh$city == ct]),
    n_shared_columns_compared = length(shared), n_shared_columns_differing = length(shared_diff),
    all_found_in_ndvi_file = all(d$GEOID11 %in% ndvf$GEOID11),
    all_found_in_csi_file = all(d$GEOID11 %in% csif$GEOID11),
    all_found_in_ses_file = all(d$GEOID11 %in% sesf$GEOID11),
    n_ndvi_na_in_source = sum(is.na(ndvf$NDVI[match(d$GEOID11, ndvf$GEOID11)])),
    n_ndvi_and_population_na_in_source = sum(is.na(ndvf$NDVI[match(d$GEOID11, ndvf$GEOID11)]) &
                                             is.na(ndvf$population[match(d$GEOID11, ndvf$GEOID11)])),
    n_csi_na_in_source = sum(is.na(csif$community_severance_index[match(d$GEOID11, csif$GEOID11)])))
  dropped_rows[[ct]] <- tibble(city = ct, GEOID11 = sort(drop))
}
init_tbl <- dplyr::bind_rows(init_rows)

# NDVI-missing tracts in the raw Brochu et al. file read by 03 (GEOID19, NDVI2019)
NDVI_RAW <- Sys.getenv("R1_NDVI_RAW", paste0(raw.data.folder,
                       "green_infrastructure/NDVI_US_MajorCities_Tracts_2000_2010_2019.csv"))
ndvi_raw <- readr::read_csv(NDVI_RAW, col_types = readr::cols(.default = "c"))
ndvi_raw <- ndvi_raw |> dplyr::mutate(dplyr::across(c(GEOID10, GEOID19), pad11))
ndvi_na <- dm |> dplyr::filter(is.na(NDVI)) |> dplyr::select(city, GEOID11) |>
  dplyr::mutate(in_raw_geoid19 = GEOID11 %in% ndvi_raw$GEOID19,
                in_raw_geoid10 = GEOID11 %in% ndvi_raw$GEOID10,
                raw_ndvi2019 = ndvi_raw$NDVI2019[match(GEOID11, ndvi_raw$GEOID19)],
                raw_pop2019 = ndvi_raw$POP2019[match(GEOID11, ndvi_raw$GEOID19)])
ndvi_ok_chk <- dm |> dplyr::filter(!is.na(NDVI)) |>
  dplyr::mutate(raw = as.numeric(ndvi_raw$NDVI2019[match(GEOID11, ndvi_raw$GEOID19)]))
stopifnot(!anyDuplicated(ndvi_raw$GEOID19), isTRUE(all.equal(ndvi_ok_chk$NDVI, ndvi_ok_chk$raw)))
r1_write_csv(ndvi_na, "R1_34_ndvi_missing_raw_source.csv")
init_tbl <- init_tbl |> dplyr::left_join(
  ndvi_na |> dplyr::group_by(city) |>
    dplyr::summarise(n_ndvi_missing_absent_from_raw = sum(!in_raw_geoid19),
                     n_ndvi_missing_present_raw_ndvi_na = sum(in_raw_geoid19 & is.na(raw_ndvi2019)),
                     n_ndvi_missing_present_raw_ndvi_non_na = sum(in_raw_geoid19 & !is.na(raw_ndvi2019)),
                     .groups = "drop"), by = "city")
r1_write_csv(init_tbl, "R1_34_initial_population.csv")
r1_write_csv(dplyr::bind_rows(dropped_rows) |>
               dplyr::left_join(r13_drop |> dplyr::mutate(GEOID11 = pad11(.data[[r13_geo_col]])) |>
                                  dplyr::select(-dplyr::any_of(c("GEOID", "city"))), by = "GEOID11"),
             "R1_34_dropped_step5_tracts.csv")

# ---- 2. NH construction stages (Q5, Q17-Q19) ----------------------------------------
cbg_raw <- readr::read_csv(paste0(r1.generated.folder, "R1_29_nh_cbg_combined_acs2019.csv"),
                           col_types = readr::cols(GEOID_CBG = "c", TRACT_GEOID = "c", city = "c",
                                                   nh_source = "c", .default = "d"))
cbg_f  <- r1_29_offsets(r1_29_acs2019_file(), r1_29_self_cbg())$without_self
nh_rb  <- r1_29_build_nh(cbg_f)
nh_rb$GEOID11 <- pad11(nh_rb$GEOID)
nh_rb  <- nh_rb[match(nh$GEOID11, nh_rb$GEOID11), ]
rb_cols <- setdiff(names(nh), "GEOID11")
stopifnot(all(vapply(rb_cols, function(v) isTRUE(all.equal(nh[[v]], nh_rb[[v]], check.attributes = FALSE)),
                     logical(1))))
stopifnot(all(cbg_raw$nh_source == "acs2019"),
          all(substr(r1_29_pad(cbg_f$GEOID_CBG, 12), 1, 11) == pad11(cbg_f$TRACT_GEOID)))

gs_cbg  <- r1_29_bg_sf |> dplyr::filter(has_greenspace) |>
  dplyr::mutate(GEOID_CBG = r1_29_pad(GEOID_CBG, 12), tract = substr(GEOID_CBG, 1, 11))
cbg_gs  <- cbg_f |> dplyr::mutate(GEOID_CBG = r1_29_pad(GEOID_CBG, 12)) |>
  dplyr::filter(GEOID_CBG %in% gs_cbg$GEOID_CBG)
cbg_raw_gs <- cbg_raw |> dplyr::mutate(GEOID_CBG = r1_29_pad(GEOID_CBG, 12)) |>
  dplyr::filter(GEOID_CBG %in% gs_cbg$GEOID_CBG)
t_gs_any    <- unique(gs_cbg$tract)
t_raw_any   <- unique(pad11(cbg_raw_gs$TRACT_GEOID))
t_univ_any  <- unique(pad11(cbg_gs$TRACT_GEOID))
t_univ_12   <- unique(pad11(cbg_gs$TRACT_GEOID[cbg_gs$months_present == 12]))

o_nh <- OUTCOMES$nh
nh$nh_stage <- dplyr::case_when(
  !nh$GEOID11 %in% t_gs_any   ~ "a: no green-space CBG (PAD-US AR > 400 m2)",
  !nh$GEOID11 %in% t_raw_any  ~ "b: green-space CBG(s), none in the Advan CBG file",
  !nh$GEOID11 %in% t_univ_any ~ "c: green-space CBG(s) in Advan file, none in the destination universe",
  !nh$GEOID11 %in% t_univ_12  ~ "d: green-space CBG(s) in universe, none with 12 months",
  TRUE                        ~ "e: >= 1 green-space CBG with 12 months")
nh$nh_outcome_ok <- !is.na(nh[[o_nh$var]])
nh$nh_offset_ok  <- !is.na(nh[[o_nh$offset]]) & nh[[o_nh$offset]] > 0
stopifnot(identical(nh$has_greenspace_tract, startsWith(nh$nh_stage, "e")),
          identical(nh$nh_analytic, nh$has_greenspace_tract & nh$nh_outcome_ok & nh$nh_offset_ok))

nh_stage_tbl <- nh |> dplyr::count(city, nh_stage, name = "n_tracts") |>
  dplyr::group_by(city) |> dplyr::mutate(n_city = sum(n_tracts)) |> dplyr::ungroup()
nh_valid_tbl <- nh |> dplyr::filter(has_greenspace_tract) |> dplyr::group_by(city) |>
  dplyr::summarise(n_destination_eligible = dplyr::n(),
                   n_outcome_na = sum(!nh_outcome_ok),
                   n_offset_na = sum(is.na(.data[[o_nh$offset]])),
                   n_offset_le0 = sum(!is.na(.data[[o_nh$offset]]) & .data[[o_nh$offset]] <= 0),
                   n_outcome_zero = sum(.data[[o_nh$var]] == 0, na.rm = TRUE),
                   n_nh_analytic = sum(nh_analytic),
                   n_incomplete_month_cbgs_dropped_in_eligible_tracts =
                     sum(cbg_gs$months_present < 12 & pad11(cbg_gs$TRACT_GEOID) %in% GEOID11),
                   .groups = "drop")
r1_write_csv(nh_stage_tbl, "R1_34_nh_construction_stages.csv")
r1_write_csv(nh_valid_tbl |>
               dplyr::mutate(nh_dataset_rebuilt_identical = TRUE, cbg_geography = "acs2019 (2010 CBG)",
                             offset = "without self (R1_29e)"),
             "R1_34_nh_outcome_offset_validity.csv")

# ---- 3. Tract flags --------------------------------------------------------------------
fl <- dm |> dplyr::select(city, GEOID11) |>
  dplyr::mutate(
    ndvi_ok = !is.na(dm$NDVI),
    dist_ok = !is.na(dm$closest_greenspace),
    dist_zero = dm$closest_greenspace %in% 0,
    nh_stage = nh$nh_stage[match(dm$GEOID11, nh$GEOID11)],
    nh_eligible = nh$nh_analytic[match(dm$GEOID11, nh$GEOID11)],
    csi_ok = !is.na(dm$community_severance_index),
    z_csi = dm$z_csi)
for (v in COV) fl[[paste0("cov_ok_", v)]] <- !is.na(dm[[v]])
fl$cov_ok <- stats::complete.cases(as.data.frame(dm)[, COV])
fl$cov_missing_vars <- apply(is.na(as.data.frame(dm)[, COV]), 1, function(r) paste(COV[r], collapse = ";"))
stopifnot(identical(fl$nh_eligible, nh_m$nh_analytic))

ELIG <- list(ndvi = "ndvi_ok", distance = "dist_ok", nh = "nh_eligible")

# Model reconciliation: saved model frame equals the analytic rows, column by column
model_geoids <- list(); recon <- list()
for (key in names(OUTCOMES)) for (ct in CITIES) {
  o  <- OUTCOMES[[key]]
  m  <- r1_saved(key, ct)
  an <- r1_analytic(key) |> dplyr::filter(as.character(city) == ct)
  mf <- m$model
  cols_eq <- c(
    outcome = isTRUE(all.equal(as.numeric(mf[[o$var]]), as.numeric(an[[o$var]]))),
    csi = isTRUE(all.equal(mf$community_severance_index, an$community_severance_index)),
    covariates = all(vapply(ADJ_COVARS, function(v) isTRUE(all.equal(mf[[v]], an[[v]])), logical(1))),
    neighborhood = identical(as.character(mf$neighborhood), as.character(an$neighborhood)))
  if (!is.null(o$offset)) {
    off_col <- grep("^offset\\(", names(mf), value = TRUE)
    cols_eq["offset"] <- length(off_col) == 1 &&
      isTRUE(all.equal(as.numeric(mf[[off_col]]), log(an[[o$offset]])))
  }
  f   <- fl[fl$city == ct, ]
  rec <- f$GEOID11[f[[ELIG[[key]]]] & f$csi_ok & f$cov_ok]
  model_geoids[[paste(key, ct)]] <- tibble(outcome = key, city = ct, GEOID11 = an$GEOID11)
  inm <- f$GEOID11 %in% an$GEOID11
  z_in <- f$z_csi[inm]
  cc_csi <- dm$community_severance_index[dm$city == ct & dm$GEOID11 %in% rec]
  recon[[paste(key, ct)]] <- tibble(
    outcome = key, city = ct, saved_model_nobs = nobs(m), n_analytic_rows = nrow(an),
    n_reconstructed_complete_case = length(rec),
    model_frame_matches_analytic_rows = all(cols_eq), columns_checked = paste(names(cols_eq), collapse = ";"),
    model_geoids_equal_reconstructed = setequal(an$GEOID11, rec),
    csi_min_model = min(mf$community_severance_index), csi_max_model = max(mf$community_severance_index),
    csi_min_complete_case = min(cc_csi), csi_max_complete_case = max(cc_csi),
    n_model_tracts_abs_z_gt_2 = sum(abs(z_in) > 2))
  stopifnot(nobs(m) == nrow(an), all(cols_eq), setequal(an$GEOID11, rec),
            min(mf$community_severance_index) == min(cc_csi),
            max(mf$community_severance_index) == max(cc_csi))
  fl[[paste0("in_model_", key)]][fl$city == ct] <- inm
}
recon_tbl <- dplyr::bind_rows(recon)
r1_write_csv(recon_tbl, "R1_34_model_reconciliation.csv")
r1_write_csv(fl |> dplyr::select(-z_csi), "R1_34_tract_flags.csv")

# ---- 4. Sample-selection table: sequential and marginal (Q9, Q14, Q21, Q26) ------------
sel <- list(); csi_geo <- list(); cov_geo <- list(); marg <- list()
for (key in names(OUTCOMES)) for (ct in CITIES) {
  f  <- fl[fl$city == ct, ]
  el <- f[[ELIG[[key]]]]
  s2 <- el & f$csi_ok
  s3 <- s2 & f$cov_ok
  fm <- recon_tbl$saved_model_nobs[recon_tbl$outcome == key & recon_tbl$city == ct]
  sel[[paste(key, ct)]] <- tibble(
    outcome = key, city = ct,
    n_initial = nrow(f),
    n_not_eligible_or_outcome_missing = sum(!el), n_eligible = sum(el),
    n_csi_missing_sequential = sum(el & !f$csi_ok), n_after_csi = sum(s2),
    n_covariate_missing_sequential = sum(s2 & !f$cov_ok), n_final = sum(s3),
    saved_model_nobs = fm, final_equals_nobs = sum(s3) == fm,
    n_csi_missing_marginal_initial = sum(!f$csi_ok),
    n_csi_missing_marginal_eligible = sum(el & !f$csi_ok),
    n_covariate_missing_marginal_initial = sum(!f$cov_ok),
    n_covariate_missing_marginal_eligible = sum(el & !f$cov_ok),
    n_eligible_missing_csi_and_covariate = sum(el & !f$csi_ok & !f$cov_ok))
  stopifnot(nrow(f) - sum(!el) - sum(el & !f$csi_ok) - sum(s2 & !f$cov_ok) == fm)
  csi_geo[[paste(key, ct)]] <- tibble(outcome = key, city = ct, GEOID11 = f$GEOID11[el & !f$csi_ok])
  cov_geo[[paste(key, ct)]] <- tibble(
    outcome = key, city = ct,
    stage_excluded = dplyr::case_when(!el ~ "eligibility/outcome", !f$csi_ok ~ "CSI", TRUE ~ "covariates"),
    GEOID11 = f$GEOID11, cov_missing_vars = f$cov_missing_vars)[!f$cov_ok, ]
  for (st in c("initial", "eligible", "eligible_csi")) {
    idx <- switch(st, initial = rep(TRUE, nrow(f)), eligible = el, eligible_csi = s2)
    d <- dm[dm$city == ct, ][idx, ]
    marg[[paste(key, ct, st)]] <- tibble(
      outcome = key, city = ct, stage = st, n_at_stage = sum(idx),
      variable = c("community_severance_index", COV),
      n_missing = vapply(c("community_severance_index", COV), function(v) sum(is.na(d[[v]])), numeric(1)))
  }
}
sel_tbl <- dplyr::bind_rows(sel)
r1_write_csv(sel_tbl, "R1_34_sample_selection_table.csv")
r1_write_csv(dplyr::bind_rows(cov_geo), "R1_34_covariate_missing_geoids.csv")
r1_write_csv(dplyr::bind_rows(marg), "R1_34_missing_by_variable_stage.csv")
stopifnot(all(sel_tbl$final_equals_nobs))

# Agreement with R1_01 (independent recount)
r101 <- readr::read_csv(paste0(r1.output.folder, "R1_01_sample_flow_by_outcome_city.csv"), show_col_types = FALSE)
chk <- sel_tbl |> dplyr::left_join(r101, by = c("outcome", "city"))
stopifnot(all(chk$n_eligible == chk$n_outcome_and_offset_valid),
          all(chk$n_after_csi == chk$n_csi_non_missing),
          all(chk$n_final == chk$n_full_range_analytic))

# ---- 4b. Supplementary table (LaTeX), same rows and note as Table R6 ----------------
fmt_n <- function(x) formatC(x, format = "d", big.mark = ",")
tab_lab <- c(nh = "Neighboring-home visits", ndvi = "NDVI", distance = "Distance to green space")
stopifnot(setequal(names(tab_lab), sel_tbl$outcome), all(sel_tbl$n_not_eligible_or_outcome_missing[sel_tbl$outcome == "distance"] == 0))
tab_rows <- character(0)
for (key in names(tab_lab)) for (ct in CITIES) {
  r <- sel_tbl[sel_tbl$outcome == key & sel_tbl$city == ct, ]
  stopifnot(nrow(r) == 1)
  tab_rows <- c(tab_rows, paste0(
    if (ct == CITIES[1]) tab_lab[[key]] else "", " & ", ct, " & ",
    paste(fmt_n(c(r$n_initial, r$n_not_eligible_or_outcome_missing, r$n_eligible,
                  r$n_csi_missing_sequential, r$n_covariate_missing_sequential, r$n_final)),
          collapse = " & "), " \\\\"))
}
ndvi_abs <- setNames(init_tbl$n_ndvi_missing_absent_from_raw, init_tbl$city)
ndvi_exc <- setNames(sel_tbl$n_not_eligible_or_outcome_missing[sel_tbl$outcome == "ndvi"],
                     sel_tbl$city[sel_tbl$outcome == "ndvi"])
stopifnot(all(ndvi_abs[CITIES] == ndvi_exc[CITIES]))
tex <- c(
  "\\begin{tableorg}[h]", "\\centering",
  "\\caption{Sample selection for the primary models of green space accessibility in Los Angeles and New York City.\\label{tab:supp_sample_selection}}",
  "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
  "\\begin{tabular}{@{}llrrrrrr@{}}",
  "\\toprule",
  paste0("Outcome & City & \\shortstack[r]{Initial\\\\$n$} & \\shortstack[r]{Excluded: outcome\\\\unavailable or\\\\ineligible} & ",
         "\\shortstack[r]{Eligible\\\\tracts} & \\shortstack[r]{Missing\\\\CSI} & \\shortstack[r]{Missing\\\\covariates} & \\shortstack[r]{Final\\\\model $n$} \\\\"),
  "\\midrule",
  tab_rows,
  "\\bottomrule", "\\end{tabular}", "\\par\\vspace{0.5em}",
  paste0("{\\footnotesize\\raggedright Note: Exclusions are sequential, so each tract is counted only once. ",
         "Neighboring-home visits eligibility required at least one destination CBG intersecting a PAD-US AR ",
         "green-space polygon larger than 400~m\\textsuperscript{2}. For NDVI, ", ndvi_abs[["LA"]], " LA and ",
         ndvi_abs[["NYC"]], " NYC tracts had no record in the source dataset. Distance was available for all tracts. ",
         "Missing CSI and covariate counts represent additional exclusions after outcome eligibility was established. ",
         "All primary models include the full CSI range.\\par}"),
  "\\end{tableorg}")
writeLines(tex, paste0(r1.output.folder, "supp_table_sample_selection.tex"))

# ---- 5. CSI-missing GEOIDs and cross-tab (Q8-Q12) ----------------------------------------
csi_miss <- fl |> dplyr::filter(!csi_ok) |>
  dplyr::transmute(city, GEOID11, ndvi_ok, dist_ok, nh_stage, nh_eligible,
                   excluded_for_csi_in_ndvi = ndvi_ok, excluded_for_csi_in_distance = dist_ok,
                   excluded_for_csi_in_nh = nh_eligible, cov_missing_vars)
r1_write_csv(csi_miss, "R1_34_csi_missing_geoids.csv")

xt <- fl |> dplyr::group_by(city, nh_eligible, ndvi_ok, csi_ok) |>
  dplyr::summarise(n_tracts = dplyr::n(),
                   GEOIDs = if (dplyr::n() <= 200) geo_list(GEOID11) else "n > 200: see R1_34_tract_flags.csv",
                   .groups = "drop")
r1_write_csv(xt, "R1_34_missingness_crosstab.csv")

nh_sub <- fl |> dplyr::group_by(city) |>
  dplyr::summarise(n_nh_eligible = sum(nh_eligible), n_nh_eligible_ndvi_missing = sum(nh_eligible & !ndvi_ok),
                   nh_eligible_ndvi_missing_geoids = geo_list(GEOID11[nh_eligible & !ndvi_ok]),
                   n_dist_missing = sum(!dist_ok), n_dist_zero_recoded_1m = sum(dist_zero),
                   n_csi_missing = sum(!csi_ok), n_csi_missing_ndvi_missing = sum(!csi_ok & !ndvi_ok),
                   n_csi_missing_nh_ineligible = sum(!csi_ok & !nh_eligible),
                   n_csi_missing_ndvi_missing_nh_eligible = sum(!csi_ok & !ndvi_ok & nh_eligible),
                   n_neighborhood_missing = sum(!cov_ok_neighborhood), .groups = "drop")
r1_write_csv(nh_sub, "R1_34_eligibility_overlap.csv")

print(as.data.frame(init_tbl)); print(as.data.frame(nh_stage_tbl)); print(as.data.frame(nh_valid_tbl))
print(as.data.frame(sel_tbl)); print(as.data.frame(recon_tbl)); print(as.data.frame(nh_sub))
print(as.data.frame(xt |> dplyr::select(-GEOIDs)))
