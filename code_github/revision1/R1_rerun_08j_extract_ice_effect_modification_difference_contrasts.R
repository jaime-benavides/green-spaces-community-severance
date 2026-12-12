rm(list = ls())

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))

# Revision 1 run: reads the saved ICE Q1/Q5 models and the 08c quartiles;
# inputs and outputs in the revision1 folders. No sample is rebuilt.
generated.data.folder <- paste0(generated.data.folder, "revision1/")
output.folder         <- paste0(output.folder, "revision1/")

library(mgcv)
library(dplyr)
library(tibble)
library(readr)

# 08j_extract_ice_effect_modification_difference_contrasts.R
# Purpose: Formal Q5-vs-Q1 comparison of the Q25-to-Q75 CSI contrast, cited in
#          the Secondary analysis text. Both strata are evaluated at the SAME CSI
#          values: the Q25 and Q75 of the city's full-range primary, outcome-
#          specific adjusted model, read from the 08c output (Table S2). The
#          descriptive within-stratum contrasts at each stratum's own quartiles
#          are the 08h outputs. Ratio of ratios (NH visits, distance) or
#          difference of differences (NDVI), delta-method 95% CI and z-test
#          p-value, with Q1 and Q5 independent (separately fitted models on
#          non-overlapping tracts).

# extract_csi_lpblock() and compute_csi_contrast_se() come from functions.R

offset_nh <- "home_device_counts_total_parsed_annual_avg"
adj_cols  <- c("pop_dens", "perc.black", "perc.hisp", "perc.pov", "building_density")

# Q25-to-Q75 CSI contrast on the link scale at given CSI values (as in 08h)
csi_contrast_link <- function(model, q25, q75, offset_var = NULL) {
  dt <- model$model
  template <- data.frame(community_severance_index = NA_real_)
  for (v in adj_cols) template[[v]] <- mean(dt[[v]], na.rm = TRUE)
  template$neighborhood <- levels(dt$neighborhood)[1]
  if (!is.null(offset_var)) template[[offset_var]] <- 1
  lp <- extract_csi_lpblock(model, c(q25, q75), template)
  b  <- coef(model)[lp$coef_names]
  v  <- vcov(model)[lp$coef_names, lp$coef_names, drop = FALSE]
  c(est = sum((lp$X[2, ] - lp$X[1, ]) * b), se = compute_csi_contrast_se(lp$X, v, i = 2, j = 1))
}

# City CSI Q25/Q75 of the primary models (08c, Table S2)
csi_quartiles <- read_csv(paste0(output.folder, "numeric_results_quartile_contrasts.csv"),
                          show_col_types = FALSE) |>
  dplyr::distinct(outcome, city, csi_q25, csi_q75)
stopifnot(!anyDuplicated(csi_quartiles[, c("outcome", "city")]))

q5_vs_q1 <- function(fits, outcome_label, city_label, offset_var = NULL) {
  q <- csi_quartiles[csi_quartiles$outcome == outcome_label & csi_quartiles$city == city_label, ]
  stopifnot(nrow(q) == 1)
  m1 <- fits$q1[[paste0("fit_city_", tolower(city_label))]]
  m5 <- fits$q5[[paste0("fit_city_", tolower(city_label))]]
  stopifnot(inherits(m1, "gam"), inherits(m5, "gam"))
  for (m in list(m1, m5)) {   # common CSI values inside each stratum's CSI range
    stopifnot(q$csi_q25 >= min(m$model$community_severance_index),
              q$csi_q75 <= max(m$model$community_severance_index))
  }
  c1 <- csi_contrast_link(m1, q$csi_q25, q$csi_q75, offset_var)
  c5 <- csi_contrast_link(m5, q$csi_q25, q$csi_q75, offset_var)
  d  <- c5[["est"]] - c1[["est"]]
  se <- sqrt(c1[["se"]]^2 + c5[["se"]]^2)
  ratio <- family(m1)$link == "log"
  f  <- if (ratio) exp else identity
  tibble(
    outcome          = outcome_label,
    city             = city_label,
    quartile_basis   = "city primary-model CSI Q25/Q75 (08c), both strata",
    csi_q25          = q$csi_q25,
    csi_q75          = q$csi_q75,
    n_q1             = stats::nobs(m1),
    n_q5             = stats::nobs(m5),
    contrast_q1      = f(c1[["est"]]),
    contrast_q1_ci_low_95  = f(c1[["est"]] - 1.96 * c1[["se"]]),
    contrast_q1_ci_high_95 = f(c1[["est"]] + 1.96 * c1[["se"]]),
    contrast_q5      = f(c5[["est"]]),
    contrast_q5_ci_low_95  = f(c5[["est"]] - 1.96 * c5[["se"]]),
    contrast_q5_ci_high_95 = f(c5[["est"]] + 1.96 * c5[["se"]]),
    contrast_scale   = if (ratio) "ratio_of_quartile_contrast_ratios" else "difference_of_quartile_contrast_estimates",
    q5_vs_q1         = f(d),
    ci_low_95        = f(d - 1.96 * se),
    ci_high_95       = f(d + 1.96 * se),
    p_value          = 2 * stats::pnorm(-abs(d / se))
  )
}

ndvi_ice <- readRDS(paste0(generated.data.folder, "ndvi_ice_q1_q5_fit.rds"))
gs_ice   <- readRDS(paste0(generated.data.folder, "greenspace_ice_q1_q5_fit.rds"))
nh_ice   <- readRDS(paste0(generated.data.folder, "neighbor_visit_ice_q1_q5_fit_2019_full_year.rds"))

results_all <- bind_rows(
  q5_vs_q1(nh_ice,   "neighbor_visit_count_annual_avg", "LA",  offset_nh),
  q5_vs_q1(nh_ice,   "neighbor_visit_count_annual_avg", "NYC", offset_nh),
  q5_vs_q1(ndvi_ice, "NDVI", "LA"),
  q5_vs_q1(ndvi_ice, "NDVI", "NYC"),
  q5_vs_q1(gs_ice,   "closest_greenspace", "LA"),
  q5_vs_q1(gs_ice,   "closest_greenspace", "NYC")
)

print(results_all, n = Inf, width = Inf)

write_csv(results_all,
          paste0(output.folder,
                 "numeric_results_ice_effect_modification_difference_contrasts.csv"))

message("Saved: output/revision1/numeric_results_ice_effect_modification_difference_contrasts.csv")

# Supplementary table (LaTeX): stratum contrasts and Q5-vs-Q1 contrasts from results_all
stopifnot(nrow(results_all) == 6)
fmt_n  <- function(x) formatC(x, format = "d", big.mark = ",")
fmt_e  <- function(x, d) sub("^-", "$-$", sprintf(paste0("%.", d, "f"), x))
fmt_ci <- function(e, lo, hi, d) paste0(fmt_e(e, d), " (", fmt_e(lo, d), ", ", fmt_e(hi, d), ")")
out_lab <- c(neighbor_visit_count_annual_avg = "Neighboring-home visits (RR)",
             NDVI = "NDVI (difference)",
             closest_greenspace = "Distance to nearest green space (ratio)")
tab_rows <- unlist(lapply(seq_len(nrow(results_all)), function(i) {
  r <- results_all[i, ]
  d <- if (r$outcome == "NDVI") 3 else 2
  head_row <- if (i == match(r$outcome, results_all$outcome))
    paste0("\\multicolumn{5}{@{}l}{\\textit{", out_lab[[r$outcome]], "}} \\\\") else character(0)
  c(head_row,
    paste0(r$city, " & ", fmt_n(r$n_q1), " / ", fmt_n(r$n_q5), " & ",
           fmt_ci(r$contrast_q1, r$contrast_q1_ci_low_95, r$contrast_q1_ci_high_95, d), " & ",
           fmt_ci(r$contrast_q5, r$contrast_q5_ci_low_95, r$contrast_q5_ci_high_95, d), " & ",
           fmt_ci(r$q5_vs_q1, r$ci_low_95, r$ci_high_95, d), " \\\\"))
}))
tex <- c(
  "\\begin{tableorg}[h]", "\\centering",
  paste0("\\caption{Associations between the Community Severance Index (CSI) and green space accessibility in census tracts ",
         "in the lowest (Q1, most economically deprived) and highest (Q5, most economically advantaged) quintiles of the ",
         "Index of Concentration at the Extremes (ICE), and Q5-versus-Q1 contrasts, Los Angeles (LA) and New York City (NYC), 2019.",
         "\\label{tab:supp_ice_q1_q5}}"),
  "\\footnotesize", "\\setlength{\\tabcolsep}{3pt}",
  "\\begin{tabular}{@{}lrrrr@{}}", "\\toprule",
  "City & $n$ (Q1 / Q5) & Q1 (95\\% CI) & Q5 (95\\% CI) & Q5 versus Q1 (95\\% CI) \\\\",
  "\\midrule", tab_rows, "\\bottomrule", "\\end{tabular}", "\\par\\vspace{0.5em}",
  paste0("{\\footnotesize Note: Estimates compare model predictions at the 75th and 25th percentiles of CSI from the ",
         "city's primary outcome-specific model, applied to both strata. Models were fitted separately in each stratum, ",
         "with the covariates and neighborhood random intercepts of the primary models. Q5 versus Q1 is the ratio of ",
         "the stratum ratios (neighboring-home visits and distance) or the difference of the stratum differences (NDVI), ",
         "with 95\\% CIs from the delta method assuming independent strata.}"),
  "\\end{tableorg}")
writeLines(tex, paste0(output.folder, "supp_table_ice_q1_q5.tex"))
message("Saved: output/revision1/supp_table_ice_q1_q5.tex")
