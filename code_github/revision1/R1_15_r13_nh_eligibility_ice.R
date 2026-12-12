rm(list = ls())

# R1_15_r13_nh_eligibility_ice.R
# Purpose: NH eligibility by city and ICE quintile for R1.3, original vs revision 1,
#          read from the saved NH datasets, Table S1 (.tex) and saved models (no
#          model is fitted): (a) exclusion by ICE quintile, checked against Table S1;
#          (b) on the tracts common to both datasets, the change in eligibility
#          (400 m^2 rule) separated from the change in quintile definition;
#          (c) Table S1 medians, both versions; (d) ICE Q1/Q5 tracts through
#          eligibility to the saved ICE-stratified NH models; (e) revision 1 eligible
#          tracts by ICE quintile (missing included) into the primary NH model, with
#          the reason for exclusion (CSI or covariate; ICE is not a primary covariate).

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))

nh_file <- paste0("data_models_neighbor_visits_annual_average_", NH_PERIOD, ".rds")
nh_o <- readRDS(paste0(generated.data.folder, nh_file))
nh_r <- readRDS(paste0(r1.generated.folder, nh_file))
mk_o <- readr::read_csv(paste0(output.folder, "numeric_results_misc_counts.csv"), show_col_types = FALSE)
QL   <- c("Q1 (Most Disadvantaged)", "Q2", "Q3", "Q4", "Q5 (Most Advantaged)")
qshort <- function(q) ifelse(is.na(q), "missing", substr(as.character(q), 1, 2))

# Eligible = NH outcome present (Table S1 definition); equals the 08k / 06 rule
prep <- function(d) tibble(city = as.character(d$city), GEOID = d$GEOID,
  eligible = !is.na(d$neighbor_visit_count_annual_avg),
  quintile = qshort(d$ICE_inc_quintile),
  nh = d$neighbor_visit_count_annual_avg, n_cbg = d$neighbor_home_cbg_count_annual_avg)
o <- prep(nh_o); r <- prep(nh_r)
stopifnot(!anyDuplicated(paste(o$city, o$GEOID)), !anyDuplicated(paste(r$city, r$GEOID)),
          all(qshort(QL) == paste0("Q", 1:5)),
          r$eligible == nh_r$nh_analytic,
          sapply(CITIES, function(ct) sum(o$eligible & o$city == ct)) ==
            sapply(CITIES, function(ct) mk_o$value[mk_o$metric == "nh_analytic_sample_n" & mk_o$city == ct]))

# ---- (a) Exclusion by city and ICE quintile, as published in each version -------
by_q <- function(d, version) d |>
  dplyr::group_by(city, quintile) |>
  dplyr::summarise(n_tracts = dplyr::n(), n_excluded = sum(!eligible), n_eligible = sum(eligible), .groups = "drop") |>
  dplyr::group_by(city) |>
  dplyr::mutate(pct_of_excluded_tracts = 100 * n_excluded / sum(n_excluded),
                pct_of_eligible_tracts = 100 * n_eligible / sum(n_eligible),
                pct_of_quintile_excluded = 100 * n_excluded / n_tracts,
                pct_of_city_excluded = 100 * sum(n_excluded) / sum(n_tracts)) |>
  dplyr::ungroup() |> dplyr::mutate(version = version, .before = 1)
q_pub <- dplyr::bind_rows(
  by_q(o, "original (stored pooled quintiles)"),
  by_q(r, "revision1 (stored per-city quintiles)"))

# Table S1 counts (.tex): column n, ICE quintile rows, missing-ICE footnote
s1_parse <- function(path) {
  x <- readLines(path, warn = FALSE)
  coln <- regmatches(x, regexec("^ & \\(\\$n\\$ = ([0-9]+)\\) & \\(\\$n\\$ = ([0-9]+)\\)", x))
  coln <- do.call(rbind, lapply(coln[lengths(coln) == 3], function(m) as.integer(m[2:3])))
  qr <- grep("^\\\\hspace\\{1em\\}Q", x, value = TRUE)
  qn <- do.call(rbind, lapply(regmatches(qr, gregexpr("& ([0-9]+) \\(", qr)),
                              function(m) as.integer(gsub("[^0-9]", "", m))))
  fn <- regmatches(x, regexec("LA: ([0-9]+) (?:excluded|ineligible), ([0-9]+) (?:analytic|eligible); NYC: ([0-9]+) (?:excluded|ineligible), ([0-9]+) (?:analytic|eligible)", x, perl = TRUE))
  fn <- fn[lengths(fn) == 5]
  if (length(fn) == 0) {  # revision 1 note wording
    fn <- regmatches(x, regexec("missing for ([0-9]+) ineligible and ([0-9]+) eligible tracts in LA and ([0-9]+) ineligible and ([0-9]+) eligible tracts in NYC", x))
    fn <- fn[lengths(fn) == 5]
  }
  stopifnot(length(fn) == 1)
  fn <- as.integer(fn[[1]][2:5])
  stopifnot(nrow(coln) == 2, nrow(qn) == 10)
  tibble(city = rep(CITIES, each = 6), quintile = rep(c(paste0("Q", 1:5), "missing"), 2),
         s1_excluded = c(qn[1:5, 1], fn[1], qn[6:10, 1], fn[3]),
         s1_eligible = c(qn[1:5, 2], fn[2], qn[6:10, 2], fn[4]),
         s1_col_n_excluded = rep(coln[, 1], each = 6), s1_col_n_eligible = rep(coln[, 2], each = 6))
}
s1 <- dplyr::bind_rows(
  s1_parse(paste0(project.folder, "manuscript/tables/supp_table_nh_missingness.tex")) |>
    dplyr::mutate(version = "original (stored pooled quintiles)"),
  s1_parse(paste0(r1.output.folder, "supp_table_nh_missingness.tex")) |>
    dplyr::mutate(version = "revision1 (stored per-city quintiles)"))
q_pub <- dplyr::left_join(q_pub, s1, by = c("version", "city", "quintile"))
tot <- q_pub |> dplyr::group_by(version, city) |>
  dplyr::summarise(ex = sum(n_excluded), el = sum(n_eligible),
                   s1x = dplyr::first(s1_col_n_excluded), s1e = dplyr::first(s1_col_n_eligible), .groups = "drop")
stopifnot(!anyNA(q_pub$s1_excluded),
          q_pub$n_excluded == q_pub$s1_excluded, q_pub$n_eligible == q_pub$s1_eligible,
          tot$ex == tot$s1x, tot$el == tot$s1e)

# ---- (b) Common tracts: eligibility change vs quintile-definition change ---------
key <- function(d) paste(d$city, d$GEOID)
cm <- dplyr::inner_join(o, r, by = c("city", "GEOID"), suffix = c("_o", "_r"))
stopifnot(nrow(cm) == nrow(r))                       # revision 1 tracts are a subset
trans <- cm |>
  dplyr::mutate(transition = dplyr::case_when(
    eligible_o & eligible_r ~ "eligible_both",
    eligible_o & !eligible_r ~ "eligible_original_only",
    !eligible_o & eligible_r ~ "eligible_revision1_only",
    TRUE ~ "excluded_both")) |>
  dplyr::count(city, quintile = quintile_r, transition) |>
  tidyr::pivot_wider(names_from = transition, values_from = n, values_fill = 0)
for (v in c("eligible_both", "eligible_original_only", "eligible_revision1_only", "excluded_both"))
  if (!v %in% names(trans)) trans[[v]] <- 0L
trans <- trans |>
  dplyr::mutate(n_tracts = eligible_both + eligible_original_only + eligible_revision1_only + excluded_both,
                pct_excluded_original_eligibility = 100 * (eligible_revision1_only + excluded_both) / n_tracts,
                pct_excluded_revision1_eligibility = 100 * (eligible_original_only + excluded_both) / n_tracts) |>
  dplyr::relocate(n_tracts, .after = quintile)

# Same CBG inputs in both runs: tracts eligible in both have identical NH values,
# except where revision 1 keeps fewer green-space CBGs
both <- cm[cm$eligible_o & cm$eligible_r, ]
inputs <- both |> dplyr::group_by(city) |> dplyr::summarise(
  eligible_both = dplyr::n(),
  same_cbg_count_same_nh = sum(n_cbg_o == n_cbg_r & abs(nh_o - nh_r) < 1e-9),
  same_cbg_count_different_nh = sum(n_cbg_o == n_cbg_r & abs(nh_o - nh_r) >= 1e-9),
  fewer_cbgs_revision1 = sum(n_cbg_r < n_cbg_o),
  more_cbgs_revision1 = sum(n_cbg_r > n_cbg_o), .groups = "drop")

# Tracts in the original dataset only (R1_13), by original eligibility and quintile
o_only <- dplyr::anti_join(o, r, by = c("city", "GEOID")) |>
  dplyr::count(city, quintile_original = quintile, eligible_original = eligible, name = "n_tracts")
t17 <- readr::read_csv(paste0(r1.output.folder, "R1_13_original_only_tracts.csv"), show_col_types = FALSE)
stopifnot(sum(o_only$n_tracts) == nrow(t17))

# City summary: original eligible = eligible in both + lost on common tracts +
# eligible original-only tracts; revision 1 eligible = eligible in both + gained
trans <- trans |> dplyr::group_by(city) |>
  dplyr::mutate(pct_of_city_lost_tracts = 100 * eligible_original_only / sum(eligible_original_only)) |>
  dplyr::ungroup()
summ <- trans |> dplyr::group_by(city) |> dplyr::summarise(
  common_tracts = sum(n_tracts), eligible_both = sum(eligible_both),
  lost_common = sum(eligible_original_only), gained_common = sum(eligible_revision1_only),
  excluded_both = sum(excluded_both), .groups = "drop") |>
  dplyr::mutate(
    eligible_original_only_tracts = sapply(city, function(ct) sum(o_only$n_tracts[o_only$city == ct & o_only$eligible_original])),
    eligible_original = sapply(city, function(ct) sum(o$eligible & o$city == ct)),
    eligible_revision1 = sapply(city, function(ct) sum(r$eligible & r$city == ct)))
stopifnot(summ$eligible_original == summ$eligible_both + summ$lost_common + summ$eligible_original_only_tracts,
          summ$eligible_revision1 == summ$eligible_both + summ$gained_common,
          summ$eligible_both == inputs$eligible_both[match(summ$city, inputs$city)])

# ---- (c) Table S1 continuous rows, both versions -------------------------------------
s1_cont <- function(path, version) {
  x <- readLines(path, warn = FALSE)
  starts <- grep("textit\\{Continuous variables", x); ends <- grep("textit\\{(Categorical variables|ICE income quintile)", x)
  stopifnot(length(starts) == 2, length(ends) == 2)
  dplyr::bind_rows(lapply(1:2, function(i) {
    rows <- x[(starts[i] + 1):(ends[i] - 1)]
    p <- strsplit(sub(" \\\\\\\\$", "", rows), " & ", fixed = TRUE)
    tibble(version = version, city = CITIES[i],
           characteristic = gsub("\\\\textsuperscript\\{2\\}", "²", gsub("\\\\%", "%", sapply(p, `[`, 1))),
           excluded_median_iqr = sapply(p, `[`, 2), eligible_median_iqr = sapply(p, `[`, 3))
  }))
}
cont <- dplyr::bind_rows(
  s1_cont(paste0(project.folder, "manuscript/tables/supp_table_nh_missingness.tex"), "original"),
  s1_cont(paste0(r1.output.folder, "supp_table_nh_missingness.tex"), "revision1"))
stopifnot(nrow(cont) == 40, !anyNA(cont$eligible_median_iqr))

# ---- (d) ICE Q1/Q5 tracts: dataset -> eligible -> saved ICE-stratified NH model --------
ice_fit_file <- paste0("neighbor_visit_ice_q1_q5_fit_", NH_PERIOD, ".rds")
flow <- dplyr::bind_rows(lapply(c("original", "revision1"), function(v) {
  d   <- if (v == "original") o else r
  fit <- readRDS(paste0(if (v == "original") generated.data.folder else r1.generated.folder, ice_fit_file))
  dplyr::bind_rows(lapply(CITIES, function(ct) dplyr::bind_rows(lapply(c("Q1", "Q5"), function(q) {
    tibble(version = v, city = ct, quintile = q,
           n_tracts = sum(d$city == ct & d$quintile == q),
           n_eligible = sum(d$city == ct & d$quintile == q & d$eligible),
           n_ice_model = stats::nobs(fit[[tolower(q)]][[paste0("fit_city_", tolower(ct))]]))
  }))))
})) |> dplyr::mutate(pct_eligible = 100 * n_eligible / n_tracts,
                     pct_in_ice_model = 100 * n_ice_model / n_tracts)
stopifnot(flow$n_ice_model <= flow$n_eligible,
          flow$n_tracts == q_pub$n_tracts[match(paste(ifelse(flow$version == "original",
            "original (stored pooled quintiles)", "revision1 (stored per-city quintiles)"), flow$city, flow$quintile),
            paste(q_pub$version, q_pub$city, q_pub$quintile))])

# ---- (e) Revision 1 eligible tracts by ICE quintile -> primary NH model ------------
stopifnot(!"ICE" %in% ADJ_COVARS, !any(grepl("ICE", ADJ_COVARS)))
nh_a <- r1_analytic("nh")
r$csi_ok <- !is.na(nh_r$community_severance_index)
r$cov_ok <- stats::complete.cases(as.data.frame(nh_r)[, c(ADJ_COVARS, "neighborhood")])
r$in_primary <- paste(r$city, r$GEOID) %in% paste(nh_a$city, nh_a$GEOID)
prim <- r |> dplyr::filter(eligible) |>
  dplyr::group_by(city, quintile) |>
  dplyr::summarise(n_eligible = dplyr::n(), n_in_primary_nh_model = sum(in_primary),
                   n_excluded = sum(!in_primary),
                   n_excluded_csi_missing = sum(!in_primary & !csi_ok),
                   n_excluded_covariate_only = sum(!in_primary & csi_ok & !cov_ok),
                   n_excluded_csi_and_covariate = sum(!in_primary & !csi_ok & !cov_ok), .groups = "drop")
prim <- dplyr::bind_rows(prim, prim |> dplyr::group_by(city) |>
  dplyr::summarise(quintile = "all", dplyr::across(where(is.numeric), sum), .groups = "drop")) |>
  dplyr::arrange(city, quintile)
for (ct in CITIES) {
  a <- prim[prim$city == ct & prim$quintile == "all", ]
  stopifnot(a$n_in_primary_nh_model == stats::nobs(r1_saved("nh", ct)),
            a$n_excluded == a$n_excluded_csi_missing + a$n_excluded_covariate_only,
            a$n_eligible == q_pub$n_eligible[q_pub$version == "revision1 (stored per-city quintiles)" &
                                               q_pub$city == ct] |> sum())
}

r1_write_csv(q_pub,  "R1_15_nh_exclusion_by_ice_quintile.csv")
r1_write_csv(trans,  "R1_15_nh_eligibility_change_common_tracts.csv")
r1_write_csv(inputs, "R1_15_nh_eligible_both_input_check.csv")
r1_write_csv(summ,   "R1_15_nh_eligibility_change_summary.csv")
r1_write_csv(o_only, "R1_15_original_only_tracts_by_eligibility.csv")
r1_write_csv(cont,   "R1_15_table_s1_characteristics.csv")
r1_write_csv(flow,   "R1_15_ice_q1_q5_flow.csv")
r1_write_csv(prim,   "R1_15_eligible_to_primary_nh_by_ice.csv")
print(as.data.frame(q_pub[, 1:10]), digits = 3); print(as.data.frame(trans), digits = 3)
print(as.data.frame(summ)); print(as.data.frame(inputs)); print(as.data.frame(o_only)); print(as.data.frame(flow), digits = 3); print(as.data.frame(prim))
