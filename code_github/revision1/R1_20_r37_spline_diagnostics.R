rm(list = ls())

# R1_20_r37_spline_diagnostics.R
# Purpose: R3.7 audit of the CSI smooth diagnostics, read from saved models and
#          saved outputs (no model is fitted): (a) R1_03 outputs are newer than
#          their inputs; (b) edf and approximate p-value of s(CSI) in every saved
#          revision 1 model (full CSI range) and original model (full-range
#          adjusted, submitted +/-2 SD adjusted and crude), with the smoothing basis,
#          family, test statistic and smoothing method, checked against
#          R1_03_smooth_stats.csv; (c) the R1_03 linear-vs-smooth comparison
#          with each row's edf difference, the NH chi-square p-value recomputed
#          from the saved deviance and df, and rows where the test is
#          undefined; (d) departure from a straight line, on the link scale, of
#          every R1_02 primary curve (full CSI range).

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))

rd <- function(f) readr::read_csv(paste0(r1.output.folder, f), show_col_types = FALSE)
model_path <- function(key, ct, kind, folder) {
  p <- sub(r1.generated.folder, folder, OUTCOMES[[key]][[paste0("saved_", kind)]], fixed = TRUE)
  if (grepl("%s", p, fixed = TRUE)) p <- sprintf(p, tolower(ct))
  p
}
read_fit <- function(path, ct) {
  m <- readRDS(path)
  if (!inherits(m, "gam")) m <- m[[paste0("fit_city_", tolower(ct))]]
  m
}
grid <- expand.grid(key = names(OUTCOMES), ct = CITIES, kind = c("full", "crude"),
                    stringsAsFactors = FALSE)
model_of  <- c(full = "adjusted", crude = "crude")
# Every model, with its sample: revision 1 saved models are full CSI range; original
# models are the full-range adjusted model, and the submitted +/-2 SD adjusted and crude models
specs <- dplyr::bind_rows(
  dplyr::bind_rows(lapply(seq_len(nrow(grid)), function(i) tibble(
    analysis = "revision1", outcome = grid$key[i], city = grid$ct[i], sample = "full_range",
    model = model_of[[grid$kind[i]]], path = model_path(grid$key[i], grid$ct[i], grid$kind[i], r1.generated.folder)))),
  dplyr::bind_rows(lapply(seq_len(nrow(grid)), function(i) tibble(
    analysis = "original", outcome = grid$key[i], city = grid$ct[i],
    sample = if (grid$kind[i] == "full") "full_range" else "trim_2sd",
    model = model_of[[grid$kind[i]]], path = model_path(grid$key[i], grid$ct[i], grid$kind[i], generated.data.folder)))),
  dplyr::bind_rows(lapply(names(OUTCOMES), function(k) tibble(
    analysis = "original", outcome = k, city = CITIES, sample = "trim_2sd", model = "adjusted",
    path = ORIGINAL_SUBMITTED[[k]]))))
stopifnot(nrow(specs) == 2 * nrow(grid) + length(OUTCOMES) * length(CITIES), !any(duplicated(specs[, c("analysis", "outcome", "city", "sample", "model")])))
term <- "s(community_severance_index)"

# ---- (a) R1_03 outputs newer than their inputs -------------------------------
r1_03_out <- paste0(r1.output.folder, c("R1_03_smooth_stats.csv", "R1_03_linear_vs_smooth.csv"))
r1_03_in  <- unique(c(sapply(seq_len(nrow(grid)), function(i)
                        model_path(grid$key[i], grid$ct[i], grid$kind[i], r1.generated.folder)),
                      paste0(r1.generated.folder, c("data_models.rds",
                        paste0("data_models_neighbor_visits_annual_average_", NH_PERIOD, ".rds"))),
                      paste0(project.folder, "code_github/revision1/", c("R1_00_helpers.R", "R1_03_smooth_stats_linearity.R")),
                      paste0(functions.folder, "functions.R")))
fresh <- tibble(file = c(r1_03_out, r1_03_in), role = rep(c("output", "input"), c(length(r1_03_out), length(r1_03_in))),
                modified = file.mtime(file))
stopifnot(!anyNA(fresh$modified),
          min(fresh$modified[fresh$role == "output"]) > max(fresh$modified[fresh$role == "input"]))
fresh$file <- sub(project.folder, "", fresh$file, fixed = TRUE)

# ---- (b) Smooth statistics of every saved model, original and revision 1 ----
smooth_info <- function(m) {
  st <- summary(m)$s.table
  sm <- m$smooth[[which(sapply(m$smooth, `[[`, "label") == term)]]
  fam <- family(m)$family
  tibble(n = stats::nobs(m), family = fam, smoothing_method = m$method,
         basis = class(sm)[1], basis_dim_k = sm$bs.dim, null_space_dim = sm$null.space.dim,
         n_penalties = length(sm$S),
         edf = unname(st[term, "edf"]), ref_df = unname(st[term, "Ref.df"]),
         statistic_type = colnames(st)[3], statistic = unname(st[term, 3]),
         p_value = unname(st[term, ncol(st)]),
         nb_theta = if (grepl("^Negative Binomial", fam)) m$family$getTheta(TRUE) else NA_real_)
}
smooth <- dplyr::bind_rows(lapply(seq_len(nrow(specs)), function(i) {
  g <- specs[i, ]
  dplyr::bind_cols(g |> dplyr::select(-path) |>
                     dplyr::mutate(model_file = sub(project.folder, "", g$path, fixed = TRUE)),
                   smooth_info(read_fit(g$path, g$city)))
}))
# Revision 1 rows equal R1_03 (saved models) and the R1_18 sample sizes
r1_03_sm <- rd("R1_03_smooth_stats.csv")
chk <- smooth |> dplyr::filter(analysis == "revision1") |>
  dplyr::inner_join(r1_03_sm, by = c("outcome", "city", "sample", "model"), suffix = c("", "_r1_03"))
stopifnot(nrow(chk) == nrow(grid),
          all(chk$n == chk$n_r1_03), max(abs(chk$edf - chk$edf_r1_03)) < 1e-8,
          max(abs(chk$ref_df - chk$ref_df_r1_03)) < 1e-8, max(abs(chk$p_value - chk$p_value_r1_03)) < 1e-12)
n18 <- rd("R1_18_influence_summary.csv") |> dplyr::select(outcome, city, n_r1_18 = n)
chk18 <- smooth |> dplyr::filter(analysis == "revision1", model == "adjusted") |>
  dplyr::inner_join(n18, by = c("outcome", "city"))
stopifnot(nrow(chk18) == length(OUTCOMES) * length(CITIES), all(chk18$n == chk18$n_r1_18))
# Every CSI smooth is the same basis: thin plate, k = 10, one penalty, and after the centring
# constraint a one-dimensional unpenalized null space (the linear CSI term); REML
stopifnot(all(smooth$basis == "tprs.smooth"), all(smooth$basis_dim_k == 10), all(smooth$null_space_dim == 1),
          all(smooth$n_penalties == 1), all(smooth$smoothing_method == "REML"))

smooth_wide <- smooth |>
  dplyr::select(analysis, outcome, city, sample, model, n, edf, statistic_type, statistic, p_value) |>
  tidyr::pivot_wider(names_from = analysis, values_from = c(n, edf, statistic_type, statistic, p_value),
                     names_glue = "{analysis}_{.value}") |>
  dplyr::mutate(edf_change = revision1_edf - original_edf)

# ---- (c) Linear vs smooth (R1_03: ML refits, anova.gam test = "Chisq") -------
lin <- rd("R1_03_linear_vs_smooth.csv")
stopifnot(nrow(lin) == length(OUTCOMES) * length(CITIES), all(lin$sample == "full_range"))
reml <- smooth |> dplyr::filter(analysis == "revision1", model == "adjusted") |>
  dplyr::select(outcome, city, sample, n_reml = n, edf_reml = edf)
lin <- lin |> dplyr::left_join(reml, by = c("outcome", "city", "sample"))
stopifnot(all(lin$n == lin$n_reml))
lin <- lin |> dplyr::mutate(
  # NB is an extended family: anova.gam uses a GLRT, p = P(chi2_df > deviance) with scale 1
  p_recomputed_nh = ifelse(outcome == "nh", stats::pchisq(lrt_deviance, lrt_df, lower.tail = FALSE), NA_real_),
  edf_difference_ml = edf_smooth - 1,
  test_defined = !is.na(lrt_p_value) & lrt_deviance > 0,
  edf_difference_below_0_1 = lrt_df < 0.1)
nh <- lin$outcome == "nh"
# anova df is the difference in smoothing-parameter-corrected edf (edf2), not edf_smooth - 1
stopifnot(max(abs(lin$p_recomputed_nh[nh] - lin$lrt_p_value[nh])) < 1e-10, all(lin$lrt_df > 0))

# ---- (d) Departure of each fitted curve from a straight line (link scale) ----
cur <- rd("R1_02_primary_curves.csv") |> dplyr::mutate(sample = "full_range")
keys <- unique(cur[, c("outcome", "city", "sample")])
shape <- dplyr::bind_rows(lapply(seq_len(nrow(keys)), function(i) {
  k <- keys[i, ]
  d <- cur[cur$outcome == k$outcome & cur$city == k$city & cur$sample == k$sample, ]
  stopifnot(nrow(d) == 100)
  y <- if (k$outcome == "ndvi") d$estimate else log(d$estimate)
  r <- stats::residuals(stats::lm(y ~ d$csi))
  tibble(outcome = k$outcome, city = k$city, sample = k$sample, csi_min = min(d$csi), csi_max = max(d$csi),
         link_scale = if (k$outcome == "ndvi") "NDVI units" else "log ratio",
         link_range = diff(range(y)), max_abs_departure_from_line = max(abs(r)),
         departure_pct_of_range = 100 * max(abs(r)) / diff(range(y)))
})) |> dplyr::left_join(reml, by = c("outcome", "city", "sample"))

r1_write_csv(fresh,       "R1_20_r1_03_freshness.csv")
r1_write_csv(smooth,      "R1_20_smooth_stats_all_models.csv")
r1_write_csv(smooth_wide, "R1_20_smooth_stats_original_vs_revision1.csv")
r1_write_csv(lin,         "R1_20_linear_vs_smooth_assessment.csv")
r1_write_csv(shape,       "R1_20_curve_departure_from_linear.csv")
print(as.data.frame(smooth_wide), digits = 4)
print(as.data.frame(lin |> dplyr::select(outcome, city, sample, n, edf_reml, edf_smooth, lrt_df, lrt_deviance,
                                         lrt_p_value, delta_aic_linear_minus_smooth, test_defined)), digits = 4)
print(as.data.frame(shape), digits = 3)
print(unique(smooth[, c("analysis", "outcome", "family", "statistic_type")]))
