rm(list = ls())

# R1_12_r314_sample_reconciliation.R
# Purpose: Neighboring-home (NH) tract counts and estimates for R3.14, original
#          submission vs revision 1, read from saved outputs only (CSVs in
#          output/ and output/revision1/; nobs() of saved models). No model is
#          fitted and no flag, quartile or estimate is recomputed. Every count is
#          checked against the other saved outputs that report it. Original
#          submission: +/-2 SD model as submitted; revision 1: full CSI range (primary).

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))

orig_out <- output.folder
r1_out   <- r1.output.folder
orig_gen <- generated.data.folder
r1_gen   <- r1.generated.folder
rd <- function(folder, f) readr::read_csv(paste0(folder, f), show_col_types = FALSE)

# ---- Saved outputs ------------------------------------------------------------
misc_o <- rd(orig_out, "numeric_results_misc_counts.csv")
misc_r <- rd(r1_out,   "numeric_results_misc_counts.csv")
exc_o  <- rd(orig_out, "nh_exclusion_reason_diagnosis.csv")
exc_r  <- rd(r1_out,   "nh_exclusion_reason_diagnosis.csv")
out_o  <- rd(orig_out, "numeric_results_outlier_exclusion_counts.csv")
flow_r <- rd(r1_out,   "R1_01_sample_flow_by_outcome_city.csv")
qc_o   <- rd(orig_out, "numeric_results_quartile_contrasts.csv")
qc_r   <- rd(r1_out,   "numeric_results_quartile_contrasts.csv")
ice_o  <- rd(orig_out, "numeric_results_ice_nh_quartile_contrasts.csv")
ice_r  <- rd(r1_out,   "numeric_results_ice_nh_quartile_contrasts.csv")
pc_r   <- rd(r1_out,   "R1_02_primary_contrasts.csv")

m_val <- function(d, metric, ct) {
  v <- d$value[d$metric == metric & d$city == ct]
  stopifnot(length(v) == 1)
  v
}
nh_fit <- function(folder, kind, ct) {
  f <- switch(kind,
    full  = sprintf("neighbor_visit_primary_fit_city_%s_%s.rds", tolower(ct), NH_PERIOD),
    trim  = paste0("neighbor_visit_outl_city_adjusted_", NH_PERIOD, ".rds"),   # original submission only
    crude = sprintf("neighbor_visit_primary_crude_fit_city_%s_%s.rds", tolower(ct), NH_PERIOD))
  m <- readRDS(paste0(folder, f))
  if (!inherits(m, "gam")) m <- m[[paste0("fit_city_", tolower(ct))]]
  m
}
ice_fit_n <- function(folder, ct, q) {
  m <- readRDS(paste0(folder, "neighbor_visit_ice_q1_q5_fit_", NH_PERIOD, ".rds"))
  nobs(m[[paste0("q", q)]][[paste0("fit_city_", tolower(ct))]])
}

# ---- Tract counts by city -------------------------------------------------------
counts_one <- function(ct) {
  eo <- exc_o[exc_o$city == ct, ]
  er <- exc_r[exc_r$city == ct, ]
  oo <- out_o[out_o$outcome == "Neighboring-home visits" & out_o$city == ct, ]
  fr <- flow_r[flow_r$outcome == "nh" & flow_r$city == ct, ]

  o <- list(
    eligible           = m_val(misc_o, "nh_analytic_sample_n", ct),
    excluded           = nrow(eo),
    excluded_structural = sum(eo$exclusion_reason %in% "structural_no_greenspace_cbg_confirmed"),
    excluded_no_advan  = sum(is.na(eo$exclusion_reason)),
    csi_missing        = oo$`NA`,
    outliers_08d       = oo$Outlier,
    within_08d         = oo$Within,
    retained_08k       = m_val(misc_o, "nh_primary_retained_n_by_city", ct),
    n_full_saved       = nobs(nh_fit(orig_gen, "full", ct)),
    n_trim_saved       = nobs(nh_fit(orig_gen, "trim", ct)),
    n_crude_saved      = nobs(nh_fit(orig_gen, "crude", ct)),
    n_ice_q1_saved     = ice_fit_n(orig_gen, ct, 1),
    n_ice_q5_saved     = ice_fit_n(orig_gen, ct, 5),
    # original 08h n_tracts = rows of its recomputed stratum data, not nobs()
    n_ice_q1_08h_csv   = ice_o$n_tracts[ice_o$city == ct & grepl("^Q1", ice_o$ice_stratum)],
    n_ice_q5_08h_csv   = ice_o$n_tracts[ice_o$city == ct & grepl("^Q5", ice_o$ice_stratum)])
  o$dataset <- o$eligible + o$excluded
  o$csi_valid <- o$outliers_08d + o$within_08d

  r <- list(
    dataset            = fr$n_tracts_in_dataset,
    eligible           = m_val(misc_r, "nh_eligible_with_offset_n", ct),
    excluded           = nrow(er),
    excluded_structural = sum(er$exclusion_reason %in% "structural_no_greenspace_cbg_confirmed"),
    excluded_no_advan  = sum(is.na(er$exclusion_reason)),
    csi_valid          = fr$n_csi_non_missing,
    csi_missing        = fr$n_outcome_and_offset_valid - fr$n_csi_non_missing,
    covariates_complete = fr$n_covariates_complete,
    retained_08k       = m_val(misc_r, "nh_primary_retained_n_by_city", ct),
    n_full_saved       = nobs(nh_fit(r1_gen, "full", ct)),
    n_crude_saved      = nobs(nh_fit(r1_gen, "crude", ct)),
    n_ice_q1_saved     = ice_fit_n(r1_gen, ct, 1),
    n_ice_q5_saved     = ice_fit_n(r1_gen, ct, 5))

  # Original: internal consistency of the saved outputs
  stopifnot(
    o$excluded == o$excluded_structural + o$excluded_no_advan,
    o$eligible == o$csi_valid + o$csi_missing)
  # Revision 1: one sample definition (full CSI range); every saved output gives the same N
  stopifnot(
    r$dataset == r$eligible + r$excluded,
    r$excluded == r$excluded_structural, r$excluded_no_advan == 0,
    r$eligible == fr$n_green_space_eligible,
    r$n_full_saved == r$covariates_complete, r$n_full_saved == fr$saved_model_n_full_range,
    r$retained_08k == r$n_full_saved, r$n_crude_saved == r$n_full_saved,
    r$n_ice_q1_saved == ice_r$n_tracts[ice_r$city == ct & grepl("^Q1", ice_r$ice_stratum)],
    r$n_ice_q5_saved == ice_r$n_tracts[ice_r$city == ct & grepl("^Q5", ice_r$ice_stratum)])

  keys <- union(names(o), names(r))
  tibble(city = ct, quantity = keys,
         original   = vapply(keys, function(k) if (is.null(o[[k]])) NA_real_ else as.numeric(o[[k]]), 0),
         revision1  = vapply(keys, function(k) if (is.null(r[[k]])) NA_real_ else as.numeric(r[[k]]), 0))
}

counts <- dplyr::bind_rows(lapply(CITIES, counts_one))
comb <- counts |> group_by(quantity) |>
  summarise(city = "combined", original = sum(original), revision1 = sum(revision1), .groups = "drop")
counts <- dplyr::bind_rows(counts, comb)
g <- function(q, ct, v) counts[[v]][counts$quantity == q & counts$city == ct]

# Combined totals equal the 08k denominators and counts
stopifnot(
  g("dataset", "combined", "original") ==
    m_val(misc_o, "nh_primary_retained_n", "combined") + m_val(misc_o, "nh_primary_excluded_n", "combined"),
  g("dataset", "combined", "revision1") == m_val(misc_r, "denominator_tracts_nh_dataset", "combined"),
  g("dataset", "combined", "revision1") == m_val(misc_r, "denominator_tracts_data_models", "combined"),
  g("retained_08k", "combined", "revision1") == m_val(misc_r, "nh_primary_retained_n", "combined"))

# ---- Original submission: 08k retained N vs saved +/-2 SD model N -----------
# 08k within minus 08d within = tracts flagged by the 08d/07c reference (all NH
# dataset rows) but not by the 08k reference (NH-eligible rows); 08d within minus
# saved nobs = within-range tracts with incomplete covariates/neighbourhood.
gap <- dplyr::bind_rows(lapply(c(CITIES, "combined"), function(ct) {
  tibble(city = ct,
         retained_08k        = g("retained_08k", ct, "original"),
         n_trim_saved        = g("n_trim_saved", ct, "original"),
         gap                 = retained_08k - n_trim_saved,
         reference_difference = retained_08k - g("within_08d", ct, "original"),
         incomplete_covariates = g("within_08d", ct, "original") - n_trim_saved,
         full_minus_outliers_08d = g("n_full_saved", ct, "original") - g("outliers_08d", ct, "original"))
}))
stopifnot(gap$gap == gap$reference_difference + gap$incomplete_covariates,
          gap$reference_difference >= 0, gap$incomplete_covariates >= 0,
          # every 08d outlier is a tract of the saved full-range model
          gap$full_minus_outliers_08d == gap$n_trim_saved)

# ---- NH Q75 vs Q25 estimates -----------------------------------------------------
pick <- function(d, ct) d[d$outcome == "neighbor_visit_count_annual_avg" & d$city == ct &
                            d$contrast == "Q75_vs_Q25", ]
est <- dplyr::bind_rows(lapply(CITIES, function(ct) {
  a <- pick(qc_o, ct); b <- pick(qc_r, ct)
  f <- pc_r[pc_r$outcome == "nh" & pc_r$city == ct, ]
  stopifnot(nrow(a) == 1, nrow(b) == 1, nrow(f) == 1,
            abs(f$estimate - b$estimate) < 5e-5,      # R1_02 reproduces 08c
            f$n == g("n_full_saved", ct, "revision1"),
            abs(f$smooth_edf - m_val(misc_r, "nh_primary_csi_spline_edf", ct)) < 1e-9)
  dplyr::bind_rows(
    tibble(city = ct, version = "original", sample = "trim_2sd", n = g("n_trim_saved", ct, "original"),
           csi_q25 = a$csi_q25, csi_q75 = a$csi_q75, rr = a$estimate, ci_low = a$ci_low_95,
           ci_high = a$ci_high_95, edf = m_val(misc_o, "nh_primary_csi_spline_edf", ct),
           source = "output/numeric_results_quartile_contrasts.csv"),
    tibble(city = ct, version = "revision1", sample = "full_range", n = f$n,
           csi_q25 = b$csi_q25, csi_q75 = b$csi_q75, rr = b$estimate, ci_low = b$ci_low_95,
           ci_high = b$ci_high_95, edf = m_val(misc_r, "nh_primary_csi_spline_edf", ct),
           source = "output/revision1/numeric_results_quartile_contrasts.csv"))
}))
est <- est |> mutate(pct_lower = 100 * (1 - rr))

# ---- Derived percentages (denominator = NH dataset tracts) --------------------
# primary model N: original = saved +/-2 SD model (submitted); revision 1 = full range
model_q <- c(original = "n_trim_saved", revision1 = "n_full_saved")
pct <- dplyr::bind_rows(lapply(c("original", "revision1"), function(v) {
  den <- g("dataset", "combined", v)
  tibble(version = v, denominator = den,
         eligible_n = g("eligible", "combined", v),
         eligible_pct = 100 * eligible_n / den,
         excluded_n = g("excluded", "combined", v),
         excluded_pct = 100 * excluded_n / den,
         primary_model = model_q[[v]],
         model_n = g(model_q[[v]], "combined", v),
         model_pct = 100 * model_n / den,
         not_in_model_n = den - model_n,
         not_in_model_pct = 100 * not_in_model_n / den)
}))

r1_write_csv(counts, "R1_12_nh_tract_counts.csv")
r1_write_csv(gap,    "R1_12_nh_1880_vs_1846.csv")
r1_write_csv(est,    "R1_12_nh_estimates.csv")
r1_write_csv(pct,    "R1_12_nh_percentages.csv")
print(as.data.frame(counts)); print(as.data.frame(gap)); print(as.data.frame(est)); print(as.data.frame(pct))
