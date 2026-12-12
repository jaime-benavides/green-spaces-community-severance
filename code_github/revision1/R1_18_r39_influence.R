rm(list = ls())

# R1_18_r39_influence.R
# Purpose: R3.9 / R4.4 audit of the primary (full CSI range) models, read from saved
#          outputs and saved models (no model is fitted): (a) R1_02 outputs are
#          newer than the saved revision 1 models and code they read; (b) R1_02 N
#          equals the saved-model N verified in R1_14, and the R1_02 contrasts equal
#          revision 1 Table S2; (c) original submitted Q75-vs-Q25 contrasts (+/-2 SD
#          models) vs revision 1, split into the change from the quartile definition,
#          from the full CSI range (original full-range models) and from data and code
#          corrections; (d) influence summary; (e) curve end points and CI widths from
#          the saved R1_02 curves; (f) model variables that differ between the original
#          and revision 1 full-range fits; (g) writes Supplementary Table S6 (influence).

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))

rd <- function(f, folder = r1.output.folder) readr::read_csv(paste0(folder, f), show_col_types = FALSE)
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
grid <- expand.grid(key = names(OUTCOMES), ct = CITIES, stringsAsFactors = FALSE)
s2_tol <- function(key) if (key == "ndvi") 6e-6 else 6e-5   # Table S2 rounding: 5 dp (NDVI), 4 dp (ratios)

# ---- (a) R1_02 outputs newer than their inputs -------------------------------
r1_02_out <- paste0(r1.output.folder, c("R1_02_primary_contrasts.csv", "R1_02_influence_summary.csv",
                    "R1_02_top10_cooks_by_model.csv", "R1_02_primary_curves.csv",
                    "R1_02_check_saved_model_rows.csv", "R1_02_check_vs_table_s2.csv"))
r1_02_in <- unique(c(vapply(seq_len(nrow(grid)), function(i)
                       model_path(grid$key[i], grid$ct[i], "full", r1.generated.folder), ""),
                     paste0(r1.generated.folder, c("data_models.rds",
                       paste0("data_models_neighbor_visits_annual_average_", NH_PERIOD, ".rds"))),
                     paste0(r1.output.folder, "numeric_results_quartile_contrasts.csv"),
                     paste0(project.folder, "code_github/revision1/", c("R1_00_helpers.R", "R1_02_full_range_influence.R")),
                     paste0(functions.folder, "functions.R")))
fresh <- tibble(file = c(r1_02_out, r1_02_in),
                role = rep(c("R1_02 output", "R1_02 input"), c(length(r1_02_out), length(r1_02_in))),
                mtime = file.mtime(c(r1_02_out, r1_02_in)))
stopifnot(!anyNA(fresh$mtime),
          min(fresh$mtime[fresh$role == "R1_02 output"]) > max(fresh$mtime[fresh$role == "R1_02 input"]))

# ---- (b) R1_02 N vs R1_14 saved N; R1_02 contrasts vs Table S2 ---------------
con <- rd("R1_02_primary_contrasts.csv")
r14 <- rd("R1_14_outlier_counts_vs_saved_models.csv")
s2r <- rd("numeric_results_quartile_contrasts.csv") |> dplyr::filter(contrast == "Q75_vs_Q25")
nchk <- dplyr::bind_rows(lapply(seq_len(nrow(grid)), function(i) {
  key <- grid$key[i]; ct <- grid$ct[i]
  x <- con[con$outcome == key & con$city == ct, ]; stopifnot(nrow(x) == 1)
  r <- r14[r14$outcome == key & r14$city == ct, ]; stopifnot(nrow(r) == 1)
  s <- s2r[s2r$outcome == OUTCOMES[[key]]$csi_outcome & s2r$city == ct, ]; stopifnot(nrow(s) == 1)
  tol <- s2_tol(key)
  tibble(outcome = key, city = ct,
         r1_02_n = x$n, r1_14_saved_full_n = r$revision1_saved_full_n,
         equals_table_s2 = abs(x$estimate - s$estimate) < tol &
           abs(x$ci_low - s$ci_low_95) < tol & abs(x$ci_high - s$ci_high_95) < tol &
           abs(x$csi_q25 - s$csi_q25) < 6e-6 & abs(x$csi_q75 - s$csi_q75) < 6e-6)
}))
stopifnot(nchk$r1_02_n == nchk$r1_14_saved_full_n, nchk$equals_table_s2,
          rd("R1_02_check_saved_model_rows.csv")$csi_rows_identical)

# ---- (c) Original submitted vs revision 1 Q75-vs-Q25 contrasts ---------------
# Original Table S2 (output/numeric_results_quartile_contrasts.csv, original 08c):
# +/-2 SD models, quartiles from all within-+/-2 SD tracts of data_models.rds (NDVI
# and distance share one set) or of the NH dataset. Revision 1 (R1_rerun_08c): full
# CSI range, quartiles of each saved model's own rows. The contrast uses only the
# s(CSI) columns, so the covariate template does not affect it.
s2o <- rd("numeric_results_quartile_contrasts.csv", output.folder) |> dplyr::filter(contrast == "Q75_vs_Q25")
own_contrast <- function(m, key) {
  tm <- r1_template(m, m$model, key)
  q  <- unname(quantile(m$model$community_severance_index, c(.25, .75)))
  dplyr::bind_cols(tibble(n = stats::nobs(m), q25 = q[1], q75 = q[2]),
                   r1_csi_contrast(m, tm, q[2], q[1]) |> dplyr::select(estimate, ci_low, ci_high, link_est))
}
pref <- function(d, p) dplyr::rename_with(d, ~ paste0(p, .x))
compare <- dplyr::bind_rows(lapply(seq_len(nrow(grid)), function(i) {
  key <- grid$key[i]; ct <- grid$ct[i]
  s <- s2o[s2o$outcome == OUTCOMES[[key]]$csi_outcome & s2o$city == ct, ]; stopifnot(nrow(s) == 1)
  mt <- r1_original_submitted(key, ct)                                   # submitted, +/-2 SD
  mf <- read_fit(model_path(key, ct, "full", generated.data.folder), ct)  # original, full range
  mr <- r1_saved(key, ct, "full")                                        # revision 1 primary
  sub <- r1_csi_contrast(mt, r1_template(mt, mt$model, key), s$csi_q75, s$csi_q25)
  tol <- s2_tol(key)
  stopifnot(abs(sub$estimate - s$estimate) < tol, abs(sub$ci_low - s$ci_low_95) < tol,
            abs(sub$ci_high - s$ci_high_95) < tol)   # original saved models reproduce original Table S2
  dplyr::bind_cols(
    tibble(outcome = key, city = ct, submitted_n = stats::nobs(mt), submitted_q25 = s$csi_q25,
           submitted_q75 = s$csi_q75, submitted_estimate = s$estimate, submitted_low = s$ci_low_95,
           submitted_high = s$ci_high_95, submitted_link = sub$link_est),
    pref(own_contrast(mt, key), "original_trim_own_"),
    pref(own_contrast(mf, key), "original_full_own_"),
    pref(own_contrast(mr, key), "revision1_"),
    tibble(revision1_edf = con$smooth_edf[con$outcome == key & con$city == ct]))
})) |>
  dplyr::mutate(link_change_total = revision1_link_est - submitted_link,
                link_change_quartile_definition = original_trim_own_link_est - submitted_link,
                link_change_full_range = original_full_own_link_est - original_trim_own_link_est,
                link_change_data_code = revision1_link_est - original_full_own_link_est)
r1c <- con[match(paste(compare$outcome, compare$city), paste(con$outcome, con$city)), ]
stopifnot(nrow(compare) == 6, !anyNA(compare$revision1_estimate),
          abs(compare$revision1_link_est - r1c$link_est) < 1e-10,   # = R1_02 contrasts
          abs(compare$link_change_total - (compare$link_change_quartile_definition +
            compare$link_change_full_range + compare$link_change_data_code)) < 1e-10)

# ---- (d) Influence: R1_02 summary --------------------------------------------
inf <- rd("R1_02_influence_summary.csv")
influence <- inf |> dplyr::mutate(pct_cooks_gt_4_over_n = 100 * n_cooks_gt_4_over_n / n,
                                  pct_hat_gt_2p_over_n = 100 * n_hat_gt_2p_over_n / n)
stopifnot(nrow(influence) == 6, all(influence$n_cooks_gt_1 == 0),
          influence$n == nchk$r1_14_saved_full_n[match(paste(influence$outcome, influence$city),
                                                       paste(nchk$outcome, nchk$city))])

# ---- (e) Curve end points (R1_02, reference = city median CSI) ---------------
cur <- rd("R1_02_primary_curves.csv")
ends <- cur |> dplyr::group_by(outcome, city) |>
  dplyr::summarise(csi_min = min(csi), csi_max = max(csi),
                   est_at_max = estimate[which.max(csi)], low_at_max = ci_low[which.max(csi)],
                   high_at_max = ci_high[which.max(csi)],
                   est_at_min = estimate[which.min(csi)], low_at_min = ci_low[which.min(csi)],
                   high_at_min = ci_high[which.min(csi)], .groups = "drop") |>
  dplyr::mutate(ci_width_at_max = ifelse(outcome == "ndvi", high_at_max - low_at_max, high_at_max / low_at_max),
                ci_width_at_min = ifelse(outcome == "ndvi", high_at_min - low_at_min, high_at_min / low_at_min),
                width_scale = ifelse(outcome == "ndvi", "difference (high - low)", "ratio (high / low)"))
stopifnot(nrow(ends) == 6)

# ---- (f) Original vs revision 1 model variables, rows of the full-range fits ---
# Rows of each model variable compared position by position when the original
# and revision 1 fits have the same N; NA otherwise (N differs).
# Zero differences in outcome, CSI and the other covariates show the row order matches.
vars_of <- function(m) setdiff(names(m$model), c("neighborhood"))
vdiff <- dplyr::bind_rows(lapply(seq_len(nrow(grid)), function(i) {
  key <- grid$key[i]; ct <- grid$ct[i]
  mo <- read_fit(model_path(key, ct, "full", generated.data.folder), ct)
  mr <- r1_saved(key, ct, "full")
  v  <- intersect(vars_of(mo), vars_of(mr))
  same_n <- nrow(mo$model) == nrow(mr$model)
  tibble(outcome = key, city = ct, original_n = nrow(mo$model), revision1_n = nrow(mr$model),
         variable = v,
         rows_differing = if (same_n) vapply(v, function(x)
           sum(abs(as.numeric(mo$model[[x]]) - as.numeric(mr$model[[x]])) > 1e-10), numeric(1)) else NA_real_,
         formula_identical = identical(deparse(stats::formula(mo)), deparse(stats::formula(mr))))
}))
stopifnot(nrow(vdiff) > 0)

# ---- (g) Supplementary table (LaTeX), same rows and note as Table R3 --------
fmt_n <- function(x) formatC(x, format = "d", big.mark = ",")
tab_lab <- c(nh = "Neighboring-home visits", ndvi = "NDVI", distance = "Distance to green space")
stopifnot(setequal(names(tab_lab), unique(influence$outcome)))
tab_rows <- character(0)
for (key in names(tab_lab)) for (ct in CITIES) {
  r <- influence[influence$outcome == key & influence$city == ct, ]
  stopifnot(nrow(r) == 1)
  tab_rows <- c(tab_rows, paste0(if (ct == CITIES[1]) tab_lab[[key]] else "", " & ", ct, " & ",
                                 fmt_n(r$n), " & ", sprintf("%.3f", r$cooks_max), " & ",
                                 fmt_n(r$n_cooks_gt_4_over_n), " & ", sprintf("%.2f", r$hat_max), " \\\\"))
}
tex <- c(
  "\\begin{tableorg}[h]", "\\centering",
  "\\caption{Influence diagnostics for the primary CSI models in Los Angeles and New York City.\\label{tab:supp_influence}}",
  "\\footnotesize",
  "\\begin{tabular}{@{}llrrrr@{}}",
  "\\toprule",
  paste0("Outcome & City & Model $n$ & \\shortstack[r]{Maximum\\\\Cook's D} & ",
         "\\shortstack[r]{Tracts with\\\\Cook's D $>$ 4/$n$} & \\shortstack[r]{Maximum\\\\leverage} \\\\"),
  "\\midrule",
  tab_rows,
  "\\bottomrule", "\\end{tabular}", "\\par\\vspace{0.5em}",
  paste0("{\\footnotesize Note: Cook's distance and leverage were calculated from the fitted primary models. ",
         "The threshold of 4/$n$ was used as a diagnostic criterion, not to exclude observations.}"),
  "\\end{tableorg}")
writeLines(tex, paste0(r1.output.folder, "supp_table_influence.tex"))

r1_write_csv(fresh,     "R1_18_r1_02_freshness.csv")
r1_write_csv(nchk,      "R1_18_n_and_table_s2_check.csv")
r1_write_csv(compare,   "R1_18_original_vs_revision1_contrasts.csv")
r1_write_csv(influence, "R1_18_influence_summary.csv")
r1_write_csv(ends,      "R1_18_curve_endpoints.csv")
r1_write_csv(vdiff,     "R1_18_model_variables_original_vs_revision1.csv")
print(as.data.frame(vdiff), digits = 4)
print(as.data.frame(nchk))
print(as.data.frame(compare |> dplyr::select(outcome, city, submitted_n, submitted_estimate,
  original_trim_own_estimate, original_full_own_n, original_full_own_estimate,
  revision1_n, revision1_estimate, revision1_ci_low, revision1_ci_high,
  link_change_total, link_change_quartile_definition, link_change_full_range, link_change_data_code)), digits = 4)
print(as.data.frame(influence), digits = 4)
print(as.data.frame(ends), digits = 4)
