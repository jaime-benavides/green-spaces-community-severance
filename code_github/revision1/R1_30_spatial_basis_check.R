rm(list = ls())

# R1_30_spatial_basis_check.R
# Purpose: Spatial sensitivity on the current primary models (Reviewer 4, Comment 3).
#          NDVI and distance: revision 1 analytic data. NH: primary NH dataset (written by
#          R1_29e: acs2019 numerator, offset without the destination CBG's own devices).
#          Full CSI range. Per outcome and city, three models on the same rows: base
#          (primary, no spatial term), primary + te(x_km, y_km, k = 16) and
#          primary + te(x_km, y_km, k = 20). For each model: CSI Q75 vs Q25 contrast at the
#          primary-model quartiles, AIC, REML score, residual Moran's I with its p-value;
#          for the spatial models also the te edf, k' and mgcv::k.check (k-index, p-value).
#          k = 16 vs k = 20: delta AIC (AIC k16 - AIC k20, positive favours k = 20) and
#          changes in te edf, k-index, Moran's I and the CSI contrast.
#          Authoritative spatial analysis of the revision.
# Controls: base reproduces the saved primary model (n, coefficients) and, for NH, the
#           R1_29e contrast (n, RR and CI to 4 decimals); CSI Q25/Q75 equal the 08c
#           quartiles; no analytic tract lacks coordinates; all fits converge on the same
#           rows; k' equals k x k - 1.
# Requires: R1_00_helpers.R; R1_29e outputs; 08c output.
# Inputs:  revision 1 data_models.rds and NH dataset (via r1_analytic);
#          krieger_ice_{nyc,la}.rds (via r1_tract_geometry);
#          output/revision1/R1_29_nh_offset_noself_contrasts.csv,
#          output/revision1/numeric_results_quartile_contrasts.csv.
# Outputs: output/revision1/R1_30_spatial_basis_models.csv, R1_30_spatial_basis_kcheck.csv,
#          R1_30_spatial_basis_k16_vs_k20.csv, R1_30_spatial_basis_table.csv,
#          R1_30_spatial_basis_validation.csv, R1_30_spatial_basis_results.txt,
#          supp_table_spatial.tex (Supplementary Table S8).

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))
library(sf)
library(spdep)

K_SPATIAL <- c(16, 20)   # te(x_km, y_km, k) basis dimensions compared
SEED <- 20261125
SAMPLES <- "full_range"
r29e   <- readr::read_csv(paste0(r1.output.folder, "R1_29_nh_offset_noself_contrasts.csv"), show_col_types = FALSE) |>
  filter(numerator == "acs2019", offset == "without_self")
q08c   <- readr::read_csv(paste0(r1.output.folder, "numeric_results_quartile_contrasts.csv"), show_col_types = FALSE) |>
  dplyr::distinct(outcome, city, csi_q25, csi_q75)
conv_ok <- function(m) isTRUE(m$converged) && (is.null(m$outer.info$conv) || m$outer.info$conv == "full convergence")

# ---- Analytic data -------------------------------------------------------------------------
analytic <- lapply(setNames(nm = names(OUTCOMES)), r1_analytic)

# ---- Coordinates (tract centroids) -------------------------------------------------------------
geom <- r1_tract_geometry()
geom <- geom[!duplicated(paste(geom$city, geom$GEOID11)), ]
cent <- sf::st_coordinates(sf::st_centroid(sf::st_geometry(geom)))
geom$x_km <- cent[, 1] / 1000
geom$y_km <- cent[, 2] / 1000

moran_one <- function(res, g) {
  nb <- spdep::poly2nb(g, queen = TRUE)
  lw <- spdep::nb2listw(nb, style = "W", zero.policy = TRUE)
  mt <- spdep::moran.test(res, lw, zero.policy = TRUE)
  tibble(moran_i = unname(mt$estimate["Moran I statistic"]),
         moran_expected = unname(mt$estimate["Expectation"]),
         moran_z = unname(mt$statistic), moran_p = mt$p.value,
         n_islands = sum(spdep::card(nb) == 0))
}
te_term <- function(k) paste0("te(x_km, y_km, k = ", k, ")")

prep <- function(key, ct, smp) {
  d0 <- analytic[[key]] |> filter(as.character(city) == ct)
  gc <- geom[geom$city == ct, c("GEOID11", "x_km", "y_km")]
  d  <- d0 |> left_join(sf::st_drop_geometry(gc), by = "GEOID11")
  j  <- tibble(outcome = key, city = ct, sample = smp, n = nrow(d0), n_no_coordinates = sum(is.na(d$x_km)))
  d  <- d[!is.na(d$x_km), ]
  # base = saved primary model: same rows (CSI values in the same order) and CSI Q25/Q75 (08c)
  pm <- r1_saved(key, ct, "full")
  q  <- unname(quantile(pm$model$community_severance_index, c(.25, .75)))
  q8 <- q08c[q08c$outcome == OUTCOMES[[key]]$csi_outcome & q08c$city == ct, ]
  stopifnot(nrow(d) == nobs(pm), identical(unname(as.numeric(d$community_severance_index)), unname(as.numeric(pm$model$community_severance_index))),
            nrow(q8) == 1, abs(q8$csi_q25 - q[1]) < 1e-4, abs(q8$csi_q75 - q[2]) < 1e-4)
  list(d = d, g = gc[match(d$GEOID11, gc$GEOID11), ], join = j, pm = pm, q = q,
       tv = list(x_km = mean(d$x_km), y_km = mean(d$y_km)))
}
fit_one <- function(key, ct, smp, p, k) {
  mt <- if (is.na(k)) "base" else paste0("te_k", k)
  d <- p$d
  m <- r1_fit(key, d, extra = if (is.na(k)) NULL else te_term(k))
  stopifnot(nobs(m) == nrow(d), conv_ok(m))
  if (is.na(k)) stopifnot(isTRUE(all.equal(coef(m), coef(p$pm), tolerance = 1e-6)))
  cs <- r1_csi_contrast(m, r1_template(m, d, key, if (is.na(k)) list() else p$tv), p$q[2], p$q[1])
  te <- tibble(te_k_prime = NA_real_, te_edf = NA_real_, te_k_index = NA_real_, te_k_p = NA_real_)
  kc <- NULL
  if (!is.na(k)) {
    set.seed(SEED)
    kc <- mgcv::k.check(m)
    kc <- tibble(term = rownames(kc), k_prime = kc[, "k'"], edf = kc[, "edf"],
                 k_index = kc[, "k-index"], p_value = kc[, "p-value"])
    r <- kc[kc$term == "te(x_km,y_km)", ]
    te <- tibble(te_k_prime = r$k_prime, te_edf = r$edf, te_k_index = r$k_index, te_k_p = r$p_value)
    kc <- tibble(outcome = key, city = ct, sample = smp, model = mt, n = nobs(m)) |> bind_cols(kc)
  }
  row <- tibble(outcome = key, city = ct, sample = smp, model = mt,
    te_k = as.integer(k), n = nobs(m), n_coef = length(coef(m)), csi_q25 = p$q[1], csi_q75 = p$q[2],
    est = cs$estimate, ci_low = cs$ci_low, ci_high = cs$ci_high, p_csi = cs$p_value,
    edf_csi = r1_smooth_stats(m)$edf, aic = AIC(m), reml_score = unname(m$gcv.ubre),
    link_est = cs$link_est, link_se = cs$link_se, converged = conv_ok(m)) |>
    bind_cols(te, moran_one(as.numeric(residuals(m, type = "deviance")), p$g))
  list(row = row, kc = kc)
}

mod_rows <- list(); kc_rows <- list(); join_rows <- list(); preps <- list()
for (key in names(OUTCOMES)) for (ct in CITIES) for (smp in SAMPLES) {
  p <- prep(key, ct, smp); preps[[paste(key, ct, smp)]] <- p
  join_rows[[length(join_rows) + 1]] <- p$join
  for (k in c(NA, K_SPATIAL)) {
    f <- fit_one(key, ct, smp, p, k)
    mod_rows[[length(mod_rows) + 1]] <- f$row; kc_rows[[length(kc_rows) + 1]] <- f$kc
  }
}

mods <- bind_rows(mod_rows); kc_tbl <- bind_rows(kc_rows); joins <- bind_rows(join_rows)

# ---- Controls ------------------------------------------------------------------------------
stopifnot(all(joins$n_no_coordinates == 0))
# NH: base equals R1_29e (compute_quartile_contrasts rounds to 4 decimals)
nhb <- mods |> filter(outcome == "nh", model == "base") |>
  inner_join(r29e, by = c("sample", "city"), suffix = c("", ".e"))
stopifnot(nrow(nhb) == length(CITIES), all(nhb$n == nhb$n.e), all(round(nhb$est, 4) == nhb$rr),
          all(round(nhb$ci_low, 4) == nhb$ci_low.e), all(round(nhb$ci_high, 4) == nhb$ci_high.e))
sp <- !is.na(mods$te_k)
stopifnot(nrow(mods) == nrow(joins) * (1 + length(K_SPATIAL)), all(mods$converged),
          all(mods$te_k_prime[sp] == mods$te_k[sp]^2 - 1),
          all(is.finite(c(mods$aic, mods$moran_i, mods$moran_p))),
          all(is.finite(c(mods$te_edf[sp], mods$te_k_index[sp], mods$te_k_p[sp]))),
          # same rows and CSI reference values across the three models of a stratum
          all(tapply(mods$n, paste(mods$outcome, mods$city), function(x) length(unique(x)) == 1)),
          all(tapply(mods$csi_q25, paste(mods$outcome, mods$city), function(x) length(unique(x)) == 1)),
          all(tapply(mods$csi_q75, paste(mods$outcome, mods$city), function(x) length(unique(x)) == 1)))

valid <- tibble(check = c(
  "Outcome x city strata (base, k = 16, k = 20 on the same rows)",
  "  analytic tracts without centroid coordinates",
  "Base fits equal to the saved primary model (n, coefficients)",
  "NH base fits equal to R1_29e acs2019 without self (n, RR and CI to 4 decimals)",
  "Fits converged",
  "Spatial models with te k' = k x k - 1"),
  value = c(nrow(joins), sum(joins$n_no_coordinates), sum(mods$model == "base"),
            nrow(nhb), sum(mods$converged), sum(sp)))

# k = 16 vs k = 20 (and each vs base)
k_lo <- paste0("te_k", K_SPATIAL[1]); k_hi <- paste0("te_k", K_SPATIAL[2])
wide <- mods |>
  tidyr::pivot_wider(id_cols = c(outcome, city, sample, n, csi_q25, csi_q75), names_from = model,
                     values_from = c(est, ci_low, ci_high, link_est, edf_csi, aic, reml_score, te_edf,
                                     te_k_prime, te_k_index, te_k_p, moran_i, moran_p), names_sep = "_")
g <- function(v, m) wide[[paste0(v, "_", m)]]
wide <- wide |> mutate(
  delta_aic_base_k16 = aic_base - g("aic", k_lo),            # positive favours k = 16 over base
  delta_aic_20_16    = g("aic", k_lo) - g("aic", k_hi),       # positive favours k = 20
  aic_lower_k20      = delta_aic_20_16 > 0,
  te_edf_change_20_16  = g("te_edf", k_hi) - g("te_edf", k_lo),
  k_index_change_20_16 = g("te_k_index", k_hi) - g("te_k_index", k_lo),
  k_check_p_below_05_k16 = g("te_k_p", k_lo) < 0.05,
  k_check_p_below_05_k20 = g("te_k_p", k_hi) < 0.05,
  moran_i_change_20_16 = g("moran_i", k_hi) - g("moran_i", k_lo),
  moran_p_below_05_k16 = g("moran_p", k_lo) < 0.05,
  moran_p_below_05_k20 = g("moran_p", k_hi) < 0.05,
  csi_link_change_20_16 = g("link_est", k_hi) - g("link_est", k_lo),   # NDVI difference; ratios log scale
  csi_link_change_k20_base = g("link_est", k_hi) - link_est_base)
stopifnot(nrow(wide) == nrow(joins))

# Combined table (formatted)
f2 <- function(x) formatC(x, format = "f", digits = 2)
f3 <- function(x) formatC(x, format = "f", digits = 3)
f4 <- function(x) formatC(x, format = "f", digits = 4)
fp <- function(x) format.pval(x, digits = 2, eps = 1e-4)
fe <- function(r) { f <- if (r$outcome == "ndvi") f4 else f3
  paste0(f(r$est), " (", f(r$ci_low), ", ", f(r$ci_high), ")") }
tab <- dplyr::bind_rows(lapply(seq_len(nrow(mods)), function(i) { r <- mods[i, ]
  tibble(outcome = r$outcome, city = r$city, n = r$n,
         model = if (is.na(r$te_k)) "Base" else paste0("k = ", r$te_k),
         csi_estimate_ci = fe(r), aic = f2(r$aic),
         moran_i_p = paste0(f3(r$moran_i), " (", fp(r$moran_p), ")"),
         spatial_edf = if (is.na(r$te_k)) "—" else paste0(f2(r$te_edf), " of ", r$te_k_prime),
         k_index_p = if (is.na(r$te_k)) "—" else paste0(f2(r$te_k_index), " (", fp(r$te_k_p), ")")) }))

# Supplementary table (LaTeX), same rows and note as Table R7
tm  <- function(x) gsub("-", "$-$", x, fixed = TRUE)
fpt <- function(p) ifelse(p < 0.001, "p $<$ 0.001", formatC(signif(p, 2), format = "fg", digits = 2, flag = "#"))
fes <- function(r) { f <- if (r$outcome == "ndvi") f3 else f2
  tm(paste0(f(r$est), " (", f(r$ci_low), ", ", f(r$ci_high), ")")) }
tab_lab <- c(nh = "Neighboring-home visits", ndvi = "NDVI", distance = "Distance to green space")
stopifnot(setequal(names(tab_lab), unique(mods$outcome)))
tab_rows <- character(0)
for (key in names(tab_lab)) for (ct in CITIES) for (mt in c("base", paste0("te_k", K_SPATIAL))) {
  r <- mods[mods$outcome == key & mods$city == ct & mods$model == mt, ]
  stopifnot(nrow(r) == 1)
  tab_rows <- c(tab_rows, paste0(
    if (ct == CITIES[1] && mt == "base") tab_lab[[key]] else "", " & ",
    if (mt == "base") ct else "", " & ",
    if (mt == "base") "Base" else paste0("$k$ = ", r$te_k), " & ", fes(r), " & ",
    tm(formatC(round(r$aic), format = "d", big.mark = ",")), " & ", tm(f3(r$moran_i)), " & ",
    fpt(r$moran_p), " \\\\"))
}
tex <- c(
  "\\begin{tableorg}[h]", "\\centering",
  "\\caption{CSI associations, model fit, and residual spatial autocorrelation before and after spatial adjustment in Los Angeles and New York City.\\label{tab:supp_spatial}}",
  "\\footnotesize",
  "\\setlength{\\tabcolsep}{4pt}",
  "\\begin{tabular}{@{}lllrrrr@{}}",
  "\\toprule",
  "Outcome & City & Model & CSI estimate (95\\% CI) & AIC & Moran's I & Moran p-value \\\\",
  "\\midrule",
  tab_rows,
  "\\bottomrule", "\\end{tabular}", "\\par\\vspace{0.5em}",
  paste0("{\\footnotesize Note: Estimates compare the 75th and 25th percentiles of CSI within each city and ",
         "outcome-specific analytic sample. Neighboring-home visits and distance estimates are ratios; NDVI ",
         "estimates are absolute differences. Spatial models included a tensor-product smooth of projected ",
         "tract-centroid coordinates and retained all covariates and neighborhood random effects from the primary ",
         "models. Moran's I was calculated using queen-contiguity, row-standardized spatial weights.}"),
  "\\end{tableorg}")
writeLines(tex, paste0(r1.output.folder, "supp_table_spatial.tex"))

r1_write_csv(mods,   "R1_30_spatial_basis_models.csv")
r1_write_csv(kc_tbl, "R1_30_spatial_basis_kcheck.csv")
r1_write_csv(wide,   "R1_30_spatial_basis_k16_vs_k20.csv")
r1_write_csv(tab,    "R1_30_spatial_basis_table.csv")
r1_write_csv(valid,  "R1_30_spatial_basis_validation.csv")
print(as.data.frame(valid)); print(as.data.frame(tab))

# ---- Plain-text results --------------------------------------------------------------------
line_one <- function(r) paste0("  ", r$model, ": CSI ", fe(r),
  ", AIC ", f2(r$aic), ", Moran's I ", f3(r$moran_i), " (p ", fp(r$moran_p), ")",
  if (!is.na(r$te_k)) paste0(", te edf ", f2(r$te_edf), " of k' ", r$te_k_prime,
                             ", k-index ", f2(r$te_k_index), " (p ", fp(r$te_k_p), ")") else "")
cmp_one <- function(w) paste0("  k = ", K_SPATIAL[2], " vs ", K_SPATIAL[1],
  ": delta AIC ", f2(w$delta_aic_20_16), " (AIC ", if (w$aic_lower_k20) "lower" else "not lower", " at k = ", K_SPATIAL[2], ")",
  "; te edf ", sprintf("%+.2f", w$te_edf_change_20_16),
  "; k-index ", sprintf("%+.3f", w$k_index_change_20_16),
  " (k.check p < 0.05 at k = ", K_SPATIAL[1], ": ", w$k_check_p_below_05_k16, "; at k = ", K_SPATIAL[2], ": ", w$k_check_p_below_05_k20, ")",
  "; Moran's I ", sprintf("%+.3f", w$moran_i_change_20_16),
  " (p < 0.05 at k = ", K_SPATIAL[2], ": ", w$moran_p_below_05_k20, ")",
  "; CSI contrast change ", if (w$outcome == "ndvi") sprintf("%+.4f (difference)", w$csi_link_change_20_16)
                            else sprintf("%+.4f (log ratio)", w$csi_link_change_20_16))
blocks <- unlist(lapply(seq_len(nrow(wide)), function(i) { w <- wide[i, ]
  s <- mods[mods$outcome == w$outcome & mods$city == w$city, ]
  c(paste0("- ", w$outcome, " ", w$city, " (n = ", w$n, ")"),
    vapply(seq_len(nrow(s)), function(j) line_one(s[j, ]), ""), cmp_one(w)) }))
txt <- c(
  "R1_30 - Spatial sensitivity on the current primary models (Reviewer 4, Comment 3)",
  paste0("Generated by code_github/revision1/R1_30_spatial_basis_check.R on ", Sys.Date(), "."),
  "NH: primary NH dataset (R1_29e: acs2019 numerator, offset without self). Full CSI range.",
  paste0("Models on the same rows: base (primary); primary + te(x_km, y_km, k = ", K_SPATIAL[1],
         "); primary + te(x_km, y_km, k = ", K_SPATIAL[2], ")."),
  "Authoritative spatial analysis of the revision.",
  "Contrast: CSI Q75 vs Q25 at the primary-model quartiles (difference for NDVI, ratio for distance and NH), covariates at sample means.",
  "Moran's I: spdep::moran.test on deviance residuals, queen contiguity, row-standardised, randomisation, one-sided.",
  paste0("k.check: mgcv k-index and simulation p-value (seed ", SEED, "); p < 0.05 indicates the basis may be too small."),
  "k.check (basis adequacy) and Moran's I (residual spatial autocorrelation) are separate diagnostics.",
  "",
  "VALIDATION",
  paste0("- ", valid$check, ": ", valid$value),
  "",
  blocks)
writeLines(txt, paste0(r1.output.folder, "R1_30_spatial_basis_results.txt"))
message("Saved: ", r1.output.folder, "R1_30_spatial_basis_results.txt")
