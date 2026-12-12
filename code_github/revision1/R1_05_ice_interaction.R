rm(list = ls())

# R1_05_ice_interaction.R
# Purpose: Continuous CSI x ICE (income) effect modification. Three nested models on
#          the same tracts (primary full-range sample with non-missing ICE), same family,
#          covariates, offset and neighborhood random effect as the primary model:
#            M0 primary s(CSI); M1 = M0 + s(ICE); M2 = M1 + ti(CSI, ICE).
#          ML AIC for M0, M1, M2 (delta_aic_ice = M0 - M1, delta_aic_interaction =
#          M1 - M2; positive favours the larger model; the interaction comparison is
#          M1 vs M2); ti edf and approximate test from REML M2. CSI Q75-vs-Q25
#          contrasts across ICE P10-P90 from the REML M2, with CSI support per ICE
#          window; P90-vs-P10 contrast of contrasts from the same M2 with its own SE.
#          Contrasts at ICE deciles P10-P90 tabulated (rows of the P10-P90 curve) and
#          the six curves in one panel figure (rows city, columns outcome) with the
#          deciles marked and a horizontal line at the CSI Q75-vs-Q25 contrast from the
#          REML M1 (no interaction) on the same ICE-complete tracts.
#          Full CSI range. Q1 vs Q5 stratified results: 07c/08h/08j.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))
library(ggplot2)

ICE_EXTRA_MAIN <- "s(ICE_inc, k = 6)"
ICE_EXTRA_INT  <- c(ICE_EXTRA_MAIN, "ti(community_severance_index, ICE_inc, k = c(6, 6))")
ICE_GRID_P     <- seq(10, 90, by = 1) / 100  # ICE percentiles P10-P90 for the contrast curve
ICE_CC_P       <- c(lo = 0.10, hi = 0.90)    # contrast of contrasts: P90 vs P10
WINDOW_HALF    <- 0.10   # support window: tracts within +/-10 ICE percentile points
MIN_TAIL_N     <- 10     # supported if >= this many window tracts at/below CSI Q25 and at/above Q75

q08c <- readr::read_csv(paste0(r1.output.folder, "numeric_results_quartile_contrasts.csv"),
                        show_col_types = FALSE) |>
  dplyr::distinct(outcome, city, csi_q25, csi_q75)

# Link-scale CSI Q75-vs-Q25 contrast at each ICE value: rows of L %*% beta
csi_contrast_rows <- function(m, tm, q25, q75, ice) {
  nd_hi <- tm[rep(1L, length(ice)), , drop = FALSE]; nd_hi$ICE_inc <- ice
  nd_lo <- nd_hi
  nd_hi$community_severance_index <- q75; nd_lo$community_severance_index <- q25
  mgcv::predict.gam(m, newdata = nd_hi, type = "lpmatrix") -
    mgcv::predict.gam(m, newdata = nd_lo, type = "lpmatrix")
}
to_scale <- function(est, se, link) {
  f <- if (link == "identity") identity else exp
  tibble(scale = if (link == "identity") "difference" else "ratio",
         estimate = f(est), ci_low = f(est - 1.96 * se), ci_high = f(est + 1.96 * se),
         link_est = est, link_se = se, p_value = 2 * stats::pnorm(-abs(est / se)))
}

int_rows <- list(); ctr_rows <- list(); cc_rows <- list(); sup_rows <- list(); m1_rows <- list()

for (key in names(OUTCOMES)) {
  for (ct in CITIES) {
    full <- r1_analytic(key) |> filter(city == ct, !is.na(ICE_inc))
    samples <- list(full_range = full)

    for (s in names(samples)) {
      d <- samples[[s]]
      # CSI Q25/Q75 of the city primary model (08c, Table S2)
      csi_pm <- r1_saved(key, ct, "full")$model$community_severance_index
      q <- unname(quantile(csi_pm, c(.25, .75)))
      q8 <- q08c[q08c$outcome == OUTCOMES[[key]]$csi_outcome & q08c$city == ct, ]
      stopifnot(nrow(q8) == 1, abs(q8$csi_q25 - q[1]) < 1e-4, abs(q8$csi_q75 - q[2]) < 1e-4)

      # Check only: the primary specification refit on the primary rows reproduces the saved
      # full-range primary model (which is read, never replaced). M0 itself is refit below on
      # the ICE-complete rows d, as M1 and M2, so the three AICs are comparable.
      pm <- r1_saved(key, ct, "full")
      pm_refit <- r1_fit(key, r1_analytic(key) |> filter(city == ct))
      stopifnot(nobs(pm_refit) == nobs(pm), isTRUE(all.equal(coef(pm_refit), coef(pm), tolerance = 1e-6)))

      # M0, M1, M2: same rows, covariates, family, offset, random effect
      m2      <- r1_fit(key, d, extra = ICE_EXTRA_INT)                 # REML: ti test, contrasts
      m1      <- r1_fit(key, d, extra = ICE_EXTRA_MAIN)                # REML: reference contrast
      m0_ml   <- r1_fit(key, d, method = "ML")
      m1_ml   <- r1_fit(key, d, extra = ICE_EXTRA_MAIN, method = "ML")
      m2_ml   <- r1_fit(key, d, extra = ICE_EXTRA_INT,  method = "ML")
      stopifnot(all(vapply(list(m2, m1, m0_ml, m1_ml, m2_ml), nobs, 1) == nrow(d)),
                # family name without the per-fit NB theta, e.g. "Negative Binomial(10.69)"
                all(vapply(list(m2, m1, m0_ml, m1_ml, m2_ml), function(m)
                  sub("\\(.*", "", family(m)$family) == sub("\\(.*", "", family(pm)$family) &&
                    family(m)$link == family(pm)$link, TRUE)))
      ti_term <- grep("^ti\\(", rownames(summary(m2)$s.table), value = TRUE)
      stopifnot(length(ti_term) == 1)
      int_rows[[length(int_rows) + 1]] <- dplyr::bind_cols(
        tibble(outcome = key, city = ct, sample = s, n = nrow(d), n_primary = nobs(pm),
               aic_ml_m0 = AIC(m0_ml), aic_ml_m1 = AIC(m1_ml), aic_ml_m2 = AIC(m2_ml),
               delta_aic_ice = AIC(m0_ml) - AIC(m1_ml),
               delta_aic_interaction = AIC(m1_ml) - AIC(m2_ml)),
        r1_smooth_stats(m2, ti_term) |> dplyr::rename_with(~ paste0("ti_", .x)))

      # CSI Q75-vs-Q25 contrast across the ICE distribution (M2, REML)
      tm   <- r1_template(m2, d, key)
      link <- family(m2)$link
      ice_grid <- unname(quantile(d$ICE_inc, ICE_GRID_P))
      L   <- csi_contrast_rows(m2, tm, q[1], q[2], ice_grid)
      est <- as.numeric(L %*% coef(m2))
      se  <- sqrt(pmax(rowSums((L %*% vcov(m2)) * L), 0))
      ice_pct <- dplyr::percent_rank(d$ICE_inc)
      sup <- dplyr::bind_rows(lapply(ICE_GRID_P, function(p) {
        w <- d$community_severance_index[abs(ice_pct - p) <= WINDOW_HALF]
        tibble(n_window = length(w), n_csi_le_q25 = sum(w <= q[1]), n_csi_ge_q75 = sum(w >= q[2]),
               csi_min_window = min(w), csi_max_window = max(w))
      })) |> mutate(supported = n_csi_le_q25 >= MIN_TAIL_N & n_csi_ge_q75 >= MIN_TAIL_N)
      # M1 (no interaction) CSI Q75-vs-Q25 contrast, same rows: constant across ICE by construction
      L1  <- csi_contrast_rows(m1, r1_template(m1, d, key), q[1], q[2], ice_grid)
      e1  <- as.numeric(L1 %*% coef(m1))
      s1  <- sqrt(pmax(rowSums((L1 %*% vcov(m1)) * L1), 0))
      stopifnot(diff(range(e1)) < 1e-10, diff(range(s1)) < 1e-10)
      m1_rows[[length(m1_rows) + 1]] <- dplyr::bind_cols(
        tibble(outcome = key, city = ct, sample = s),
        to_scale(e1[1], s1[1], family(m1)$link) |>
          select(estimate, ci_low, ci_high) |> dplyr::rename_with(~ paste0("m1_", .x)))
      ctr_rows[[length(ctr_rows) + 1]] <- dplyr::bind_cols(
        tibble(outcome = key, city = ct, sample = s, ice_percentile = ICE_GRID_P,
               ice_value = ice_grid, csi_q25 = q[1], csi_q75 = q[2]),
        to_scale(est, se, link), sup)

      # Contrast of contrasts: CSI contrast at ICE P90 minus at P10, joint lpmatrix SE
      ice_cc <- unname(quantile(d$ICE_inc, ICE_CC_P))
      Lc  <- csi_contrast_rows(m2, tm, q[1], q[2], ice_cc)
      dcc <- Lc[2, ] - Lc[1, ]
      est_cc <- sum(dcc * coef(m2))
      se_cc  <- sqrt(max(as.numeric(t(dcc) %*% vcov(m2) %*% dcc), 0))
      ec <- as.numeric(Lc %*% coef(m2))
      g  <- ctr_rows[[length(ctr_rows)]]
      for (i in 1:2) {   # the P10 / P90 contrasts equal the curve rows at those percentiles
        r <- which(abs(g$ice_percentile - ICE_CC_P[i]) < 1e-9)
        stopifnot(length(r) == 1, abs(g$link_est[r] - ec[i]) < 1e-10)
      }
      cc_rows[[length(cc_rows) + 1]] <- dplyr::bind_cols(
        tibble(outcome = key, city = ct, sample = s, n = nrow(d), csi_q25 = q[1], csi_q75 = q[2],
               ice_p10 = ice_cc[1], ice_p90 = ice_cc[2],
               link_est_p10 = ec[1], link_est_p90 = ec[2],
               supported_p10 = g$supported[abs(g$ice_percentile - ICE_CC_P[["lo"]]) < 1e-9],
               supported_p90 = g$supported[abs(g$ice_percentile - ICE_CC_P[["hi"]]) < 1e-9]),
        to_scale(est_cc, se_cc, link) |> dplyr::rename(contrast_scale = scale))

      # CSI support by ICE quintile (descriptive)
      sup_rows[[length(sup_rows) + 1]] <- d |>
        group_by(ICE_inc_quintile) |>
        summarise(n = n(), csi_min = min(community_severance_index),
                  csi_p05 = quantile(community_severance_index, .05),
                  csi_median = median(community_severance_index),
                  csi_p95 = quantile(community_severance_index, .95),
                  csi_max = max(community_severance_index),
                  n_csi_le_q25 = sum(community_severance_index <= q[1]),
                  n_csi_ge_q75 = sum(community_severance_index >= q[2]), .groups = "drop") |>
        mutate(outcome = key, city = ct, sample = s, .before = 1)
    }
  }
}

m1ref <- dplyr::bind_rows(m1_rows); stopifnot(nrow(m1ref) == 6)
it <- dplyr::bind_rows(int_rows); ce <- dplyr::bind_rows(ctr_rows); cc <- dplyr::bind_rows(cc_rows)
stopifnot(nrow(it) == 6, nrow(cc) == 6, nrow(ce) == 6 * length(ICE_GRID_P),
          all(it$n <= it$n_primary), all(is.finite(c(it$aic_ml_m0, it$aic_ml_m1, it$aic_ml_m2))),
          all(abs(cc$link_est - (cc$link_est_p90 - cc$link_est_p10)) < 1e-10))
r1_write_csv(it, "R1_05_ice_interaction_tests.csv")
r1_write_csv(ce, "R1_05_csi_contrast_by_ice.csv")
r1_write_csv(cc, "R1_05_contrast_of_contrasts.csv")
r1_write_csv(dplyr::bind_rows(sup_rows), "R1_05_csi_support_by_ice_quintile.csv")

# CSI Q75-vs-Q25 contrast at ICE deciles P10-P90 (rows of the curve above), with the ti test
dec <- ce |>
  filter(abs(ice_percentile * 10 - round(ice_percentile * 10)) < 1e-9) |>
  left_join(it |> select(outcome, city, sample, n, ti_edf, ti_p_value), by = c("outcome", "city", "sample")) |>
  left_join(m1ref, by = c("outcome", "city", "sample")) |>
  select(outcome, city, sample, n, ti_edf, ti_p_value, ice_percentile, ice_value, csi_q25, csi_q75,
         scale, estimate, ci_low, ci_high, p_value, n_window, n_csi_le_q25, n_csi_ge_q75, supported,
         m1_estimate, m1_ci_low, m1_ci_high)
stopifnot(nrow(dec) == 6 * 9, !anyNA(dec$m1_estimate), all(dplyr::count(dec, outcome, city)$n == 9),
          isTRUE(all.equal(sort(unique(round(dec$ice_percentile, 2))), seq(0.1, 0.9, 0.1))))
r1_write_csv(dec, "R1_05_csi_contrast_by_ice_deciles.csv")

# Contrast curves: one figure per outcome x city
plot_curve <- function(cv) {
  ggplot(cv, aes(ice_percentile * 100, estimate)) +
    geom_hline(aes(yintercept = ifelse(scale == "ratio", 1, 0)), linetype = 2, colour = "grey50") +
    geom_ribbon(aes(ymin = ci_low, ymax = ci_high), alpha = 0.2) +
    geom_line() +
    geom_point(data = cv[!cv$supported, ], shape = 4, size = 1.5) +
    labs(x = "ICE (income) percentile",
         y = if (cv$scale[1] == "ratio") "Ratio, CSI Q75 vs Q25" else "Difference, CSI Q75 vs Q25",
         caption = if (any(!cv$supported)) "x: sparse CSI support at this ICE percentile") +
    theme_minimal()
}
for (key in names(OUTCOMES)) for (ct in CITIES) {
  cv <- ce |> filter(outcome == key, city == ct, sample == "full_range")
  ggsave(paste0(r1.output.folder, "R1_05_csi_contrast_by_ice_", key, "_", tolower(ct), ".png"),
         plot_curve(cv) + ggtitle(paste(OUTCOMES[[key]]$label, ct, sep = ", ")),
         width = 5, height = 4, dpi = 200)
}

# All six curves in one figure: rows city, columns outcome; ICE deciles marked;
# solid line = M1 (s(CSI) + s(ICE), same ICE-complete tracts), dashed = no difference
pan <- ce |> filter(sample == "full_range") |>
  left_join(m1ref, by = c("outcome", "city", "sample")) |>
  mutate(outcome = factor(outcome, levels = c("nh", "ndvi", "distance")),
         city = factor(city, levels = CITIES),
         null = ifelse(scale == "ratio", 1, 0)) |>
  arrange(city, outcome) |>
  mutate(panel = paste0(city, ": ", vapply(as.character(outcome), function(k) OUTCOMES[[k]]$label, "")),
         panel = factor(panel, levels = unique(panel)))
stopifnot(!anyNA(pan$m1_estimate), !anyNA(pan$outcome), nlevels(pan$panel) == 6)
pan_dec <- pan |> filter(abs(ice_percentile * 10 - round(ice_percentile * 10)) < 1e-9)
stopifnot(nrow(pan_dec) == nrow(dec))
p_pan <- ggplot(pan, aes(ice_percentile * 100, estimate)) +
  geom_hline(aes(yintercept = null), linetype = 2, colour = "grey50") +
  geom_hline(data = dplyr::distinct(pan, panel, m1_estimate), aes(yintercept = m1_estimate),
             colour = "firebrick") +
  geom_ribbon(aes(ymin = ci_low, ymax = ci_high), alpha = 0.2) +
  geom_line() +
  geom_pointrange(data = pan_dec, aes(ymin = ci_low, ymax = ci_high), size = 0.2) +
  geom_point(data = pan[!pan$supported, ], shape = 4, size = 1.5) +
  facet_wrap(~ panel, ncol = 3, scales = "free_y") +
  scale_x_continuous(breaks = seq(10, 90, 10)) +
  labs(x = "ICE (income) percentile", y = "CSI Q75 vs Q25 contrast (95% CI)") +
  theme_minimal(base_size = 9)
ggsave(paste0(r1.output.folder, "R1_05_csi_contrast_by_ice_panel.png"), p_pan, width = 10, height = 6, dpi = 300)

print(as.data.frame(dec |> select(outcome, city, ice_percentile, estimate, ci_low, ci_high, supported)), digits = 4)
print(as.data.frame(it), digits = 4)
print(as.data.frame(cc |> select(outcome, city, sample, n, contrast_scale, estimate, ci_low, ci_high,
                                 p_value, supported_p10, supported_p90)), digits = 4)
