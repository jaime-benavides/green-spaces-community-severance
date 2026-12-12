rm(list = ls())

# R1_21_ice_effect_modification.R
# Purpose: ICE effect-modification audit, read from saved models and saved outputs
#          (no model is fitted): (a) 08h, 08j and R1_05 outputs are newer than their
#          inputs; (b) ICE Q1/Q5 model sample sizes from the saved fits, checked
#          against the 08h outputs, the data and R1_15, with the stored ICE
#          quintile definition and Q1/Q5 boundaries per city; (c) Q25-to-Q75 CSI
#          contrasts within ICE Q1 and Q5 at stratum-specific quartiles (as 08h)
#          and at the city primary-model quartiles (08c, Table S2), with the
#          stratum CSI support; (d) Q5-vs-Q1 ratio of ratios (distance, NH) or
#          difference of differences (NDVI) with 95% CI and z-test p-value, checked
#          against 08j; (e) the same for the original (submitted) ICE fits;
#          (f) R1_05 CSI x ICE interaction tests and the P90-vs-P10 ICE contrast of contrasts.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))

rd <- function(f, folder = r1.output.folder) readr::read_csv(paste0(folder, f), show_col_types = FALSE)
ICE_FIT <- c(ndvi = "ndvi_ice_q1_q5_fit.rds", distance = "greenspace_ice_q1_q5_fit.rds",
             nh = paste0("neighbor_visit_ice_q1_q5_fit_", NH_PERIOD, ".rds"))
H08 <- c(ndvi = "numeric_results_ice_ndvi_quartile_contrasts.csv",
         distance = "numeric_results_ice_distance_quartile_contrasts.csv",
         nh = "numeric_results_ice_nh_quartile_contrasts.csv")
LABEL_08C <- c(ndvi = "NDVI", distance = "closest_greenspace", nh = "neighbor_visit_count_annual_avg")
STRATA <- c(Q1 = "Q1 (Most Disadvantaged)", Q5 = "Q5 (Most Advantaged)")
FOLDER <- c(original = generated.data.folder, revision1 = r1.generated.folder)
OUT_FOLDER <- c(original = output.folder, revision1 = r1.output.folder)
DATA_NH <- paste0("data_models_neighbor_visits_annual_average_", NH_PERIOD, ".rds")

# ---- (a) Outputs newer than their inputs ------------------------------------
r1s <- function(f) paste0(project.folder, "code_github/revision1/", f, ".R")
dep <- list(
  list(out = paste0(r1.output.folder, H08), inp = c(paste0(r1.generated.folder, ICE_FIT),
       r1s(paste0("R1_rerun_08h_extract_ice_", c("ndvi", "distance", "nh"), "_quartile_contrasts")))),
  list(out = paste0(r1.output.folder, "numeric_results_ice_effect_modification_difference_contrasts.csv"),
       inp = c(paste0(r1.output.folder, H08), r1s("R1_rerun_08j_extract_ice_effect_modification_difference_contrasts"))),
  list(out = paste0(r1.output.folder, c("R1_05_ice_interaction_tests.csv", "R1_05_csi_contrast_by_ice.csv",
                                        "R1_05_contrast_of_contrasts.csv")),
       inp = c(paste0(r1.generated.folder, c("data_models.rds", DATA_NH)), r1s("R1_00_helpers"),
               r1s("R1_05_ice_interaction"), paste0(functions.folder, "functions.R"))),
  list(out = paste0(r1.output.folder, "R1_15_ice_q1_q5_flow.csv"),
       inp = c(paste0(r1.generated.folder, c(ICE_FIT[["nh"]], DATA_NH)), r1s("R1_15_r13_nh_eligibility_ice"))))
fresh <- dplyr::bind_rows(lapply(seq_along(dep), function(i) dplyr::bind_rows(
  tibble(group = i, role = "output", file = dep[[i]]$out),
  tibble(group = i, role = "input",  file = dep[[i]]$inp)))) |>
  dplyr::mutate(modified = file.mtime(file)) |>
  dplyr::group_by(group) |>
  dplyr::mutate(output_newer_than_inputs = min(modified[role == "output"]) > max(modified[role == "input"])) |>
  dplyr::ungroup()
stopifnot(!anyNA(fresh$modified), all(fresh$output_newer_than_inputs))
fresh$file <- sub(project.folder, "", fresh$file, fixed = TRUE)

# ---- (b) Quintile definition, boundaries and sample sizes -------------------
quint <- dplyr::bind_rows(lapply(names(FOLDER), function(v) dplyr::bind_rows(lapply(
  c(data_models = "data_models.rds", nh_data = DATA_NH), function(f) {
    d <- readRDS(paste0(FOLDER[[v]], f)) |> sf::st_drop_geometry() |> as.data.frame()
    d <- d[!is.na(d$ICE_inc), ]
    stored <- as.integer(d$ICE_inc_quintile)
    dplyr::bind_rows(lapply(CITIES, function(ct) {
      k <- d$city == ct
      tibble(version = v, dataset = f, city = ct, n_tracts_with_ice = sum(k),
             rows_differing_from_per_city_ntile = sum(stored[k] != dplyr::ntile(d$ICE_inc[k], 5)),
             rows_differing_from_pooled_ntile = sum(stored[k] != dplyr::ntile(d$ICE_inc, 5)[k]),
             n_q1 = sum(stored[k] == 1), n_q5 = sum(stored[k] == 5),
             q1_upper_ice = max(d$ICE_inc[k & stored == 1]), q5_lower_ice = min(d$ICE_inc[k & stored == 5]))
    }))
  }), .id = "file_role")))
stopifnot(all(quint$rows_differing_from_per_city_ntile[quint$version == "revision1"] == 0),
          all(quint$rows_differing_from_per_city_ntile[quint$dataset == "data_models.rds"] == 0),
          all(quint$rows_differing_from_pooled_ntile[quint$version == "original" & quint$dataset == DATA_NH] == 0))

read_ice_fit <- function(key, v, q, ct) {
  f <- readRDS(paste0(FOLDER[[v]], ICE_FIT[[key]]))
  stopifnot(identical(sort(names(f)), c("q1", "q5")))
  m <- f[[tolower(q)]][[paste0("fit_city_", tolower(ct))]]
  stopifnot(inherits(m, "gam"))
  m
}
grid <- expand.grid(version = names(FOLDER), key = names(OUTCOMES), city = CITIES, stratum = names(STRATA),
                    stringsAsFactors = FALSE)
fits <- lapply(seq_len(nrow(grid)), function(i) read_ice_fit(grid$key[i], grid$version[i], grid$stratum[i], grid$city[i]))

# Common CSI values: city primary-model quartiles (08c, Table S2) of the same version
common_q <- function(key, v, ct) {
  x <- rd("numeric_results_quartile_contrasts.csv", OUT_FOLDER[[v]]) |>
    dplyr::filter(outcome == LABEL_08C[[key]], city == ct) |> dplyr::distinct(csi_q25, csi_q75)
  stopifnot(nrow(x) == 1)
  c(x$csi_q25, x$csi_q75)
}

# ---- (c) Within-stratum Q25-to-Q75 contrasts --------------------------------
within <- dplyr::bind_rows(lapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i, ]; m <- fits[[i]]
  csi <- m$model$community_severance_index
  tm <- r1_template(m, m$model, g$key)
  bases <- list(stratum_quartiles = unname(stats::quantile(csi, c(.25, .75))),
                city_primary_quartiles = common_q(g$key, g$version, g$city))
  dplyr::bind_rows(lapply(names(bases), function(b) dplyr::bind_cols(
    tibble(version = g$version, outcome = g$key, city = g$city, ice_stratum = g$stratum, n = stats::nobs(m),
           edf = unname(summary(m)$s.table["s(community_severance_index)", "edf"]),
           stratum_csi_min = min(csi), stratum_csi_max = max(csi),
           quartile_basis = b, csi_q25 = bases[[b]][1], csi_q75 = bases[[b]][2],
           quartiles_inside_stratum_support = bases[[b]][1] >= min(csi) & bases[[b]][2] <= max(csi)),
    r1_csi_contrast(m, tm, bases[[b]][2], bases[[b]][1]))))
}))

# Sample sizes: saved fits = 08h outputs; revision 1 = data; NH = R1_15
h08 <- dplyr::bind_rows(lapply(names(FOLDER), function(v) dplyr::bind_rows(lapply(names(H08), function(key) {
  x <- rd(H08[[key]], OUT_FOLDER[[v]])
  if (key == "distance") x <- x[x$contrast == "Q75_vs_Q25", ]
  est <- if (key == "ndvi") x$estimate else if (key == "distance") x$ratio else x[[intersect(c("rr", "irr"), names(x))]]
  tibble(version = v, outcome = key, city = x$city, ice_stratum = substr(x$ice_stratum, 1, 2),
         n_08h = x$n_tracts, csi_q25_08h = x$csi_q25, csi_q75_08h = x$csi_q75, edf_08h = x$edf,
         estimate_08h = est, ci_low_08h = x$ci_low_95, ci_high_08h = x$ci_high_95)
}))))
sq <- within |> dplyr::filter(quartile_basis == "stratum_quartiles") |>
  dplyr::inner_join(h08, by = c("version", "outcome", "city", "ice_stratum"))
dig <- ifelse(sq$outcome == "ndvi", 5, ifelse(sq$outcome == "distance", 4, 3))
tol <- 0.6 * 10^-dig
sq$n_matches_08h <- sq$n == sq$n_08h
# Original 08h (NH) rebuilt each stratum from the data (code_github/08h_extract_ice_nh_quartile_contrasts.R:
# outcome and offset filters, z re-estimated on that sample, |z| <= 2) without the
# complete-case filter on the covariates that gam() applies; its n and quartiles
# are of that rebuilt stratum. Rebuilt here to identify the rows absent from the fit.
o_nh <- OUTCOMES$nh
nh0 <- readRDS(paste0(generated.data.folder, DATA_NH)) |> sf::st_drop_geometry() |> as.data.frame()
nh0 <- nh0[!is.na(nh0[[o_nh$var]]) & !is.na(nh0[[o_nh$offset]]) & nh0[[o_nh$offset]] > 0, ]
nh0$z <- stats::ave(nh0$community_severance_index, nh0$city, FUN = function(x)
  (x - mean(x, na.rm = TRUE)) / stats::sd(x, na.rm = TRUE))
nh0 <- nh0[!is.na(nh0$z) & abs(nh0$z) <= 2, ]
model_vars <- c(o_nh$var, "community_severance_index", ADJ_COVARS, "neighborhood", o_nh$offset)
rebuild <- dplyr::bind_rows(lapply(CITIES, function(ct) dplyr::bind_rows(lapply(names(STRATA), function(q) {
  r <- nh0[nh0$city == ct & nh0$ICE_inc_quintile %in% STRATA[[q]], ]
  cc <- stats::complete.cases(r[, model_vars])
  tibble(version = "original", outcome = "nh", city = ct, ice_stratum = q, n_rebuilt_08h = nrow(r),
         n_rebuilt_complete_cases = sum(cc),
         vars_missing_in_dropped_rows = paste(model_vars[colSums(is.na(r[!cc, model_vars, drop = FALSE])) > 0],
                                              collapse = ";"))
  }))))
sq <- sq |> dplyr::left_join(rebuild, by = c("version", "outcome", "city", "ice_stratum"))
r0 <- sq$version == "original" & sq$outcome == "nh"
stopifnot(all(sq$n_rebuilt_08h[r0] == sq$n_08h[r0]), all(sq$n_rebuilt_complete_cases[r0] == sq$n[r0]))
mismatch_08h <- sq |> dplyr::filter(!n_matches_08h) |>
  dplyr::select(version, outcome, city, ice_stratum, n_fit = n, n_08h, n_rebuilt_08h, n_rebuilt_complete_cases,
                vars_missing_in_dropped_rows, csi_q25_fit = csi_q25, csi_q25_08h, csi_q75_fit = csi_q75, csi_q75_08h,
                estimate_fit_quartiles = estimate, estimate_08h)
sq <- sq |> dplyr::filter(n_matches_08h)
dig <- ifelse(sq$outcome == "ndvi", 5, ifelse(sq$outcome == "distance", 4, 3))
tol <- 0.6 * 10^-dig
stopifnot(nrow(sq) + nrow(mismatch_08h) == nrow(grid), all(mismatch_08h$version == "original"),
          all(mismatch_08h$outcome == "nh"),
          all(abs(sq$csi_q25 - sq$csi_q25_08h) < 6e-4), all(abs(sq$csi_q75 - sq$csi_q75_08h) < 6e-4),
          all(abs(sq$edf - sq$edf_08h) < 6e-4), all(abs(sq$estimate - sq$estimate_08h) < tol),
          all(abs(sq$ci_low - sq$ci_low_08h) < tol), all(abs(sq$ci_high - sq$ci_high_08h) < tol))

n_data <- dplyr::bind_rows(lapply(names(OUTCOMES), function(key) {
  a <- r1_analytic(key)
  dplyr::bind_rows(lapply(CITIES, function(ct) dplyr::bind_rows(lapply(names(STRATA), function(q)
    tibble(outcome = key, city = ct, ice_stratum = q,
           n_data = sum(a$city == ct & a$ICE_inc_quintile %in% STRATA[[q]]))))))
}))
n_tab <- within |> dplyr::filter(quartile_basis == "stratum_quartiles") |>
  dplyr::select(version, outcome, city, ice_stratum, n) |>
  tidyr::pivot_wider(names_from = version, values_from = n, names_prefix = "n_") |>
  dplyr::left_join(n_data, by = c("outcome", "city", "ice_stratum")) |>
  dplyr::left_join(rd("R1_15_ice_q1_q5_flow.csv") |>
                     dplyr::filter(grepl("^revision1", version)) |>
                     dplyr::transmute(outcome = "nh", city, ice_stratum = quintile, n_r1_15 = n_ice_model),
                   by = c("outcome", "city", "ice_stratum"))
stopifnot(all(n_tab$n_revision1 == n_tab$n_data),
          all(n_tab$n_revision1[n_tab$outcome == "nh"] == n_tab$n_r1_15[n_tab$outcome == "nh"]))

# ---- (d, e) Q5 vs Q1 contrast, both versions and both quartile bases --------
q5q1 <- within |>
  dplyr::select(version, outcome, city, quartile_basis, ice_stratum, scale, link_est, link_se, estimate) |>
  tidyr::pivot_wider(names_from = ice_stratum, values_from = c(link_est, link_se, estimate)) |>
  dplyr::mutate(
    contrast = ifelse(scale == "ratio", "ratio of ratios (Q5 / Q1)", "difference of differences (Q5 - Q1)"),
    link_diff = link_est_Q5 - link_est_Q1,
    link_diff_se = sqrt(link_se_Q5^2 + link_se_Q1^2),          # independent strata (separate fits)
    f = ifelse(scale == "ratio", exp(1), NA),
    q5_vs_q1 = ifelse(scale == "ratio", exp(link_diff), link_diff),
    ci_low = ifelse(scale == "ratio", exp(link_diff - 1.96 * link_diff_se), link_diff - 1.96 * link_diff_se),
    ci_high = ifelse(scale == "ratio", exp(link_diff + 1.96 * link_diff_se), link_diff + 1.96 * link_diff_se),
    z = link_diff / link_diff_se, p_value = 2 * stats::pnorm(-abs(z))) |>
  dplyr::select(-f)

# Revision 1 common-quartile rows reproduce 08j (formal Q5-vs-Q1 comparison, city
# primary-model quartiles in both strata; 08j rounds to 3 or 5 decimals)
j08 <- rd("numeric_results_ice_effect_modification_difference_contrasts.csv") |>
  dplyr::mutate(outcome = names(LABEL_08C)[match(outcome, LABEL_08C)]) |>
  dplyr::select(outcome, city, csi_q25_08j = csi_q25, csi_q75_08j = csi_q75, est_08j = q5_vs_q1,
                low_08j = ci_low_95, high_08j = ci_high_95, p_08j = p_value)
cj <- q5q1 |> dplyr::filter(version == "revision1", quartile_basis == "city_primary_quartiles") |>
  dplyr::inner_join(j08, by = c("outcome", "city")) |>
  dplyr::left_join(within |> dplyr::filter(version == "revision1", quartile_basis == "city_primary_quartiles",
                                           ice_stratum == "Q1") |> dplyr::select(outcome, city, csi_q25, csi_q75),
                   by = c("outcome", "city"))
tj <- ifelse(cj$scale == "ratio", 6e-4, 6e-6)
stopifnot(nrow(cj) == 6, all(cj$csi_q25 == cj$csi_q25_08j), all(cj$csi_q75 == cj$csi_q75_08j),
          all(abs(cj$q5_vs_q1 - cj$est_08j) < tj), all(abs(cj$ci_low - cj$low_08j) < tj),
          all(abs(cj$ci_high - cj$high_08j) < tj), all(abs(cj$p_value - cj$p_08j) < 1e-10))

# Original vs revision 1, wide
changes <- within |>
  dplyr::select(version, outcome, city, ice_stratum, quartile_basis, n, edf, csi_q25, csi_q75,
                estimate, ci_low, ci_high, p_value) |>
  tidyr::pivot_wider(names_from = version, values_from = c(n, edf, csi_q25, csi_q75, estimate, ci_low, ci_high, p_value))

# ---- (f) R1_05 continuous CSI x ICE results ---------------------------------
it <- rd("R1_05_ice_interaction_tests.csv")
cc <- rd("R1_05_contrast_of_contrasts.csv")
stopifnot(nrow(it) == 6, nrow(cc) == 6, all(it$sample == "full_range"), all(cc$sample == "full_range"),
          all(abs(cc$link_est - (cc$link_est_p90 - cc$link_est_p10)) < 1e-10))
n18 <- rd("R1_18_influence_summary.csv") |> dplyr::select(outcome, city, n_main_model = n)
cont <- cc |>
  dplyr::select(outcome, city, sample, csi_q25, csi_q75, ice_p10, ice_p90, contrast_scale,
                p90_vs_p10 = estimate, ci_low, ci_high, p90_vs_p10_p_value = p_value,
                supported_p10, supported_p90) |>
  dplyr::left_join(it, by = c("outcome", "city", "sample")) |>
  dplyr::left_join(n18, by = c("outcome", "city")) |>
  dplyr::mutate(n_missing_ice = n_main_model - n)
stopifnot(nrow(cont) == 6, !anyNA(cont$n_main_model), all(cont$n_missing_ice >= 0))

r1_write_csv(fresh,   "R1_21_freshness.csv")
r1_write_csv(quint,   "R1_21_ice_quintile_definition.csv")
r1_write_csv(n_tab,   "R1_21_ice_stratum_sample_sizes.csv")
r1_write_csv(mismatch_08h, "R1_21_original_08h_n_mismatch.csv")
r1_write_csv(within,  "R1_21_within_stratum_contrasts.csv")
r1_write_csv(q5q1,    "R1_21_q5_vs_q1_contrasts.csv")
r1_write_csv(changes, "R1_21_within_stratum_original_vs_revision1.csv")
r1_write_csv(cont,    "R1_21_continuous_interaction.csv")
print(as.data.frame(quint), digits = 4); print(as.data.frame(n_tab))
print(as.data.frame(within |> dplyr::select(version, outcome, city, ice_stratum, quartile_basis, n, edf,
  csi_q25, csi_q75, quartiles_inside_stratum_support, estimate, ci_low, ci_high, p_value)), digits = 4)
print(as.data.frame(q5q1 |> dplyr::select(version, outcome, city, quartile_basis, estimate_Q1, estimate_Q5,
  q5_vs_q1, ci_low, ci_high, p_value)), digits = 4)
print(as.data.frame(cont |> dplyr::select(outcome, city, sample, n, n_missing_ice, ti_edf, ti_p_value,
  delta_aic_ice, delta_aic_interaction, p90_vs_p10, ci_low, ci_high, p90_vs_p10_p_value, supported_p10, supported_p90)), digits = 4)
