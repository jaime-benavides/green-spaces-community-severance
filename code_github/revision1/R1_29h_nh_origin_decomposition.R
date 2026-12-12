rm(list = ls())

# R1_29h_nh_origin_decomposition.R
# Purpose: Same-source alternative to the device offset for the NH model (Reviewer 4,
#          Comment 1), on the updated primary NH model (R1_29e: acs2019 numerator, offset
#          without the destination CBG's own devices). T = home-origin devices without self
#          (the primary offset). The fixed offset log(T) (coefficient 1) is replaced by the
#          covariate log(T) with a free coefficient; same GAMM and covariates otherwise.
#          A: primary (neighbor devices, offset log(T)).
#          D: neighbor devices, covariate log(T), no offset.
#          E: other home-origin devices (T - neighbor devices), covariate log(T), no offset.
#          CSI Q75 vs Q25 RR at the A quartiles; log(T) coefficient with 95% CI and the
#          Wald test of coefficient = 1 (proportional scaling, i.e. the A offset).
#          Status: exploratory; not reported in the response letter or manuscript.
# Controls: A refit equals R1_29e (acs2019, without self); the unrounded template-based
#           contrast (R1_00 r1_csi_contrast) rounds to compute_quartile_contrasts for A; other
#           devices are non-negative.
# Requires: R1_00_helpers.R, R1_29_nh_helpers.R.
# Inputs:  data/generated/revision1/R1_27_nh_self_origin_cbg_month.csv,
#          R1_29_nh_cbg_combined_acs2019.csv, R1_29_nh_destinations_acs.csv,
#          nh_cbg_has_greenspace_2019.rds, data_models.rds;
#          output/revision1/R1_29_nh_leak_destination_universe.csv,
#          R1_29_nh_offset_noself_contrasts.csv.
# Outputs: data/generated/revision1/R1_29_nh_origin_decomposition_models.rds;
#          output/revision1/R1_29_nh_origin_decomposition_contrasts.csv,
#          R1_29_nh_origin_decomposition_validation.csv,
#          R1_29_nh_origin_decomposition_results.txt.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))
source(paste0(project.folder, "code_github/revision1/R1_29_nh_helpers.R"))

o   <- OUTCOMES[["nh"]]
tol <- 1e-6

# ---- Updated primary NH dataset (R1_29e: acs2019 numerator, offset without self) -----
prim_file <- r1_29_offsets(r1_29_acs2019_file(), r1_29_self_cbg())$without_self
nh <- r1_29_analytic_nh(r1_29_build_nh(prim_file)) |>
  mutate(city_chr = as.character(city),
         log_T = log(.data[[o$offset]]),
         other_devices = .data[[o$offset]] - .data[[o$var]])
stopifnot(all(is.finite(nh$log_T)), all(nh$other_devices >= -tol))
nh$other_devices <- pmax(nh$other_devices, 0)

# ---- Models ------------------------------------------------------------------------
ana <- list(A = list(outcome = o$var,           offset = o$offset, extra = NULL),
            D = list(outcome = o$var,           offset = NULL,     extra = "log_T"),
            E = list(outcome = "other_devices", offset = NULL,     extra = "log_T"))
fits <- list(); res <- list(); ctl <- list()
for (s in "full_range") for (ct in CITIES) {
  d <- nh |> filter(city_chr == ct)
  qa <- NULL
  for (a in names(ana)) {
    m <- model_gam_mixed_neighbor_visits(d, outcome_var = ana[[a]]$outcome, family_type = "nb",
                                         offset_var = ana[[a]]$offset, extra_terms = ana[[a]]$extra)
    stopifnot(nobs(m) == nrow(d), isTRUE(m$converged))
    fits[[paste(s, ct, a)]] <- m
    tm <- r1_template(m, d, "nh", extra_vals = list(log_T = mean(d$log_T)))
    if (a == "A") {
      qa <- compute_quartile_contrasts(m, m$model, o$var, ct, offset_var = o$offset) |>
        filter(contrast == "Q75_vs_Q25")
      cc <- r1_csi_contrast(m, tm, qa$csi_q75, qa$csi_q25)
      ctl[[paste(s, ct)]] <- tibble(sample = s, city = ct, rr_qc = qa$estimate, rr_tm = cc$estimate,
                                    lo_qc = qa$ci_low_95, lo_tm = cc$ci_low, hi_qc = qa$ci_high_95, hi_tm = cc$ci_high)
    }
    cc <- r1_csi_contrast(m, tm, qa$csi_q75, qa$csi_q25)
    pt <- summary(m)$p.table; st <- summary(m)$s.table
    b  <- if (is.null(ana[[a]]$extra)) c(NA_real_, NA_real_) else pt["log_T", c("Estimate", "Std. Error")]
    res[[length(res) + 1]] <- tibble(sample = s, city = ct, analysis = a, outcome = ana[[a]]$outcome,
      offset = if (is.null(ana[[a]]$offset)) "none" else ana[[a]]$offset,
      covariate_log_T = !is.null(ana[[a]]$extra), n = nobs(m),
      csi_q25 = qa$csi_q25, csi_q75 = qa$csi_q75, rr = cc$estimate, ci_low = cc$ci_low, ci_high = cc$ci_high,
      edf_csi = st[grepl("community_severance_index", rownames(st)), "edf"],
      beta_log_T = b[1], beta_ci_low = b[1] - 1.96 * b[2], beta_ci_high = b[1] + 1.96 * b[2],
      p_beta_eq_1 = 2 * stats::pnorm(-abs((b[1] - 1) / b[2])), aic = AIC(m))
  }
}
res <- bind_rows(res); ctl <- bind_rows(ctl)

# ---- Controls ----------------------------------------------------------------------
# compute_quartile_contrasts (08c, R1_29e) rounds to 4 decimals; the unrounded template values must round to them
stopifnot(all(round(ctl$rr_tm, 4) == ctl$rr_qc), all(round(ctl$lo_tm, 4) == ctl$lo_qc),
          all(round(ctl$hi_tm, 4) == ctl$hi_qc))
r29e <- readr::read_csv(paste0(r1.output.folder, "R1_29_nh_offset_noself_contrasts.csv"), show_col_types = FALSE) |>
  filter(numerator == "acs2019", offset == "without_self")
chk <- res |> filter(analysis == "A") |> inner_join(r29e, by = c("sample", "city"), suffix = c("", ".e"))
stopifnot(nrow(chk) == length(CITIES), all(chk$n == chk$n.e), all(round(chk$rr, 4) == chk$rr.e),
          all(round(chk$ci_low, 4) == chk$ci_low.e), all(round(chk$ci_high, 4) == chk$ci_high.e))

valid <- tibble(check = c(
  "NH analytic tracts (full range)",
  "  with T = home-origin devices without self > 0",
  "  with other devices (T - neighbor devices) >= 0",
  "Primary (A) template contrast rounding to compute_quartile_contrasts (4 decimals)",
  "Primary (A) RRs equal to R1_29e acs2019 without self"),
  value = c(nrow(nh), sum(nh[[o$offset]] > 0), sum(nh$other_devices >= 0), nrow(ctl), nrow(chk)))

r1_write_csv(res,   "R1_29_nh_origin_decomposition_contrasts.csv")
r1_write_csv(valid, "R1_29_nh_origin_decomposition_validation.csv")
saveRDS(fits, paste0(r1.generated.folder, "R1_29_nh_origin_decomposition_models.rds"))
print(as.data.frame(valid)); print(as.data.frame(res), width = 250)

# ---- Plain-text results ------------------------------------------------------------
f3  <- function(x) formatC(x, format = "f", digits = 3)
big <- function(x) format(round(x), big.mark = ",", trim = TRUE)
lab <- c(A = "A neighbor devices, offset log(T) (primary)",
         D = "D neighbor devices, covariate log(T)",
         E = "E other home-origin devices (T - neighbor), covariate log(T)")
line_rr <- function(r) paste0("- ", r$city, " (n = ", big(r$n), "): ", lab[[r$analysis]], ": RR ",
  f3(r$rr), " (", f3(r$ci_low), "-", f3(r$ci_high), "), CSI edf ", formatC(r$edf_csi, format = "f", digits = 2),
  if (r$covariate_log_T) paste0("; log(T) coefficient ", f3(r$beta_log_T), " (", f3(r$beta_ci_low), "-",
                                f3(r$beta_ci_high), "), p(coefficient = 1) ", format.pval(r$p_beta_eq_1, digits = 2)) else "")
txt <- c(
  "R1_29h - NH model with log(T) as a covariate instead of a fixed offset (Reviewer 4, Comment 1)",
  paste0("Generated by code_github/revision1/R1_29h_nh_origin_decomposition.R on ", Sys.Date(), "."),
  "EXPLORATORY: not reported in the response letter or manuscript.",
  "",
  "Updated primary NH dataset (R1_29e: acs2019 numerator, offset without self).",
  "T = home-origin devices without the destination CBG's own devices (the primary offset).",
  "A fixes the log(T) coefficient at 1; D and E estimate it. CSI Q75 vs Q25 at the A quartiles.",
  "",
  "VALIDATION",
  paste0("- ", valid$check, ": ", big(valid$value)),
  "",
  "RESULTS (CSI Q75 vs Q25 RR), full CSI range",
  vapply(seq_len(nrow(res)), function(i) line_rr(res[i, ]), ""))
writeLines(txt, paste0(r1.output.folder, "R1_29_nh_origin_decomposition_results.txt"))
message("Saved: ", r1.output.folder, "R1_29_nh_origin_decomposition_results.txt")
