rm(list = ls())

# R1_03_smooth_stats_linearity.R
# Purpose: edf and p-values of the CSI smooth for every model, and a nested
#          comparison of a linear CSI term vs the smooth (ML, AIC, LRT); writes the
#          supplementary spline table (LaTeX).

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))

smooth_rows <- list(); lin_rows <- list()

for (key in names(OUTCOMES)) {
  for (ct in CITIES) {
    full <- r1_analytic(key) |> filter(city == ct)
    samples <- list(full_range = full)
    for (s in names(samples)) {
      d <- samples[[s]]

      # Adjusted and crude smooth statistics (REML), saved full-range manuscript models
      adj <- r1_saved(key, ct, "full")
      cru <- r1_saved(key, ct, "crude")
      stopifnot(nobs(adj) == nrow(d))
      # Crude and adjusted models are fitted on the same tracts
      stopifnot(nobs(cru) == nobs(adj),
                isTRUE(all.equal(as.numeric(cru$model$community_severance_index),
                                 as.numeric(adj$model$community_severance_index))))
      for (mt in c("adjusted", "crude")) {
        m <- if (mt == "adjusted") adj else cru
        smooth_rows[[length(smooth_rows) + 1]] <- dplyr::bind_cols(
          tibble(outcome = key, city = ct, sample = s, model = mt, n = nobs(m)),
          r1_smooth_stats(m))
      }

      # Linear vs smooth, adjusted, ML fits
      sm <- r1_fit(key, d, method = "ML")
      f_lin <- as.formula(gsub("s\\(community_severance_index, fx = FALSE\\)",
                               "community_severance_index",
                               deparse1(formula(sm))))
      li <- mgcv::gam(f_lin, family = r1_family(key), data = d, method = "ML")
      # Linear and smooth fits use identical analytic rows
      stopifnot(stats::nobs(li) == stats::nobs(sm), stats::nobs(sm) == nrow(d))
      an <- suppressWarnings(anova(li, sm, test = "Chisq"))
      lin_rows[[length(lin_rows) + 1]] <- tibble(
        outcome = key, city = ct, sample = s, n = nobs(sm),
        edf_smooth = r1_smooth_stats(sm)$edf,
        aic_linear = AIC(li), aic_smooth = AIC(sm),
        delta_aic_linear_minus_smooth = AIC(li) - AIC(sm),
        reml_score_linear = li$gcv.ubre, reml_score_smooth = sm$gcv.ubre,
        lrt_df = an$Df[2], lrt_deviance = an$Deviance[2],
        lrt_p_value = an[["Pr(>Chi)"]][2])
    }
  }
}

smooth_tbl <- dplyr::bind_rows(smooth_rows)
lin_tbl    <- dplyr::bind_rows(lin_rows)
r1_write_csv(smooth_tbl, "R1_03_smooth_stats.csv")
r1_write_csv(lin_tbl,    "R1_03_linear_vs_smooth.csv")

# Supplementary table (LaTeX): adjusted rows, same rows and note as Table R2
fmt_n <- function(x) formatC(x, format = "d", big.mark = ",")
fmt_p <- function(p) ifelse(p < 0.001, "$<$0.001", sprintf("%.2f", p))
tab_lab <- c(nh = "Neighboring-home visits", ndvi = "NDVI", distance = "Distance to green space")
stopifnot(setequal(names(tab_lab), unique(smooth_tbl$outcome)))
tab_rows <- character(0)
for (key in names(tab_lab)) for (ct in CITIES) {
  r <- smooth_tbl[smooth_tbl$outcome == key & smooth_tbl$city == ct & smooth_tbl$model == "adjusted", ]
  stopifnot(nrow(r) == 1)
  tab_rows <- c(tab_rows, paste0(if (ct == CITIES[1]) tab_lab[[key]] else "", " & ", ct, " & ",
                                 fmt_n(r$n), " & ", sprintf("%.2f", r$edf), " & ", fmt_p(r$p_value), " \\\\"))
}
tex <- c(
  "\\begin{tableorg}[h]", "\\centering",
  "\\caption{Effective degrees of freedom (edf) and p-values for CSI smooth terms in the fully adjusted primary generalized additive mixed models.\\label{tab:supp_spline}}",
  "\\footnotesize",
  "\\begin{tabular}{@{}llrrr@{}}",
  "\\toprule",
  "Outcome & City & Model $n$ & edf & p-value \\\\",
  "\\midrule",
  tab_rows,
  "\\bottomrule", "\\end{tabular}", "\\par\\vspace{0.5em}",
  paste0("{\\footnotesize Note: All models retain the full observed CSI range and were fitted using restricted ",
         "maximum likelihood (REML). Values of edf close to 1 indicate an approximately linear association; larger ",
         "values indicate greater curvature. The p-values test the overall association between CSI and each of the outcomes.}"),
  "\\end{tableorg}")
writeLines(tex, paste0(r1.output.folder, "supp_table_spline.tex"))

print(as.data.frame(smooth_tbl))
print(as.data.frame(lin_tbl))
