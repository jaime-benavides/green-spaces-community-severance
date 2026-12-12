rm(list = ls())

# R1_24_csi_quartile_consistency.R
# Purpose: CSI Q25/Q75 of every saved primary model (full CSI range), differences
#          across outcomes and cities, and the six primary Q25-to-Q75 contrasts
#          re-evaluated from the saved fits at one common within-city CSI interval.
#          No model is fitted; contrasts use the lpmatrix of the saved models.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))

out_name <- c(ndvi = "NDVI", distance = "closest_greenspace", nh = "neighbor_visit_count_annual_avg")
q08c <- readr::read_csv(paste0(r1.output.folder, "numeric_results_quartile_contrasts.csv"),
                        show_col_types = FALSE) |> filter(contrast == "Q75_vs_Q25")
r130 <- readr::read_csv(paste0(r1.output.folder, "R1_30_spatial_basis_models.csv"),
                        show_col_types = FALSE) |> filter(model == "base")

# ---- 1. Quartiles from each saved model's own rows ------------------------------
fits <- list(); qrows <- list()
for (key in names(OUTCOMES)) for (ct in CITIES) for (smp in "full_range") {
  m <- r1_saved(key, ct, "full")
  d <- r1_analytic(key) |> filter(city == ct)
  x <- m$model$community_severance_index
  stopifnot(length(x) == nrow(d), isTRUE(all.equal(sort(x), sort(d$community_severance_index))))
  q <- unname(quantile(x, c(.25, .5, .75)))
  e <- q08c[q08c$outcome == out_name[[key]] & q08c$city == ct, ]
  stopifnot(nrow(e) == 1, abs(e$csi_q25 - q[1]) < 6e-6, abs(e$csi_q75 - q[3]) < 6e-6)
  s <- r130[r130$outcome == key & r130$city == ct & r130$sample == smp, ]
  stopifnot(nrow(s) == 1, abs(s$csi_q25 - q[1]) < 1e-12, abs(s$csi_q75 - q[3]) < 1e-12)
  fits[[paste(key, ct, smp)]] <- list(m = m, d = d)
  qrows[[length(qrows) + 1]] <- tibble(outcome = key, city = ct, sample = smp, n = length(x),
    csi_min = min(x), csi_q25 = q[1], csi_q50 = q[2], csi_q75 = q[3], csi_max = max(x),
    iqr = q[3] - q[1])
}
quart <- dplyr::bind_rows(qrows)
r1_write_csv(quart, "R1_24_csi_quartiles_by_model.csv")

# ---- 2. Spread across outcomes within city; NYC/LA IQR ratio ---------------------
within_city <- quart |> group_by(city, sample) |>
  summarise(q25_min = min(csi_q25), q25_max = max(csi_q25),
            q75_min = min(csi_q75), q75_max = max(csi_q75),
            iqr_min = min(iqr), iqr_max = max(iqr),
            iqr_max_over_min = max(iqr) / min(iqr), .groups = "drop")
city_ratio <- quart |> select(outcome, sample, city, iqr) |>
  tidyr::pivot_wider(names_from = city, values_from = iqr, names_prefix = "iqr_") |>
  mutate(iqr_nyc_over_la = iqr_NYC / iqr_LA)
stopifnot(nrow(within_city) == 2, nrow(city_ratio) == 3)
r1_write_csv(within_city, "R1_24_quartile_spread_within_city.csv")
r1_write_csv(city_ratio,  "R1_24_iqr_city_ratio.csv")

# ---- 3. CSI scale per city (fitted separately; CBG factor scores) ------------------
cbg <- dplyr::bind_rows(lapply(c(LA = "la", NYC = "nyc"), function(c)
  tibble(csi = readRDS(paste0(raw.data.folder, "csi/csi_scores_", c, ".rds"))$MR1)), .id = "city")
dm <- readRDS(paste0(r1.generated.folder, "data_models.rds"))
scale_tbl <- dplyr::bind_rows(
  cbg |> group_by(city) |> summarise(level = "CBG factor score (MR1)", n = sum(!is.na(csi)),
    mean = mean(csi, na.rm = TRUE), sd = sd(csi, na.rm = TRUE),
    q25 = quantile(csi, .25, na.rm = TRUE), q75 = quantile(csi, .75, na.rm = TRUE), .groups = "drop"),
  dm |> filter(!is.na(community_severance_index)) |> group_by(city) |>
    summarise(level = "tract CSI, data_models (all tracts)", n = n(),
      mean = mean(community_severance_index), sd = sd(community_severance_index),
      q25 = quantile(community_severance_index, .25), q75 = quantile(community_severance_index, .75),
      .groups = "drop")) |> mutate(iqr = q75 - q25)
stopifnot(nrow(scale_tbl) == 4, !anyNA(scale_tbl$sd))
r1_write_csv(scale_tbl, "R1_24_csi_scale_by_city.csv")

# ---- 4. Six primary contrasts at a common within-city interval ---------------------
# Common interval: [max of the three outcome Q25, min of the three outcome Q75] of the
# primary samples, i.e. inside the interquartile range of every outcome sample.
common <- quart |> filter(sample == "full_range") |> group_by(city) |>
  summarise(common_lo = max(csi_q25), common_hi = min(csi_q75),
            lo_from = outcome[which.max(csi_q25)], hi_from = outcome[which.min(csi_q75)],
            .groups = "drop") |> mutate(common_width = common_hi - common_lo)
stopifnot(all(common$common_lo < common$common_hi))
crow <- list()
for (key in names(OUTCOMES)) for (ct in CITIES) {
  f <- fits[[paste(key, ct, "full_range")]]
  cm <- common[common$city == ct, ]
  qo <- quart[quart$outcome == key & quart$city == ct & quart$sample == "full_range", ]
  x  <- f$m$model$community_severance_index
  stopifnot(cm$common_lo >= qo$csi_q25, cm$common_hi <= qo$csi_q75)
  tm <- r1_template(f$m, f$d, key)
  own <- r1_csi_contrast(f$m, tm, qo$csi_q75, qo$csi_q25)
  cmn <- r1_csi_contrast(f$m, tm, cm$common_hi, cm$common_lo)
  e <- q08c[q08c$outcome == out_name[[key]] & q08c$city == ct, ]
  tol <- if (key == "ndvi") 6e-6 else 6e-5
  stopifnot(abs(own$estimate - e$estimate) < tol, abs(own$ci_low - e$ci_low_95) < tol,
            abs(own$ci_high - e$ci_high_95) < tol)
  nul <- if (key == "ndvi") 0 else 1
  crow[[length(crow) + 1]] <- tibble(outcome = key, city = ct, n = length(x),
    own_q25 = qo$csi_q25, own_q75 = qo$csi_q75, common_lo = cm$common_lo, common_hi = cm$common_hi,
    pct_tracts_in_common = round(100 * mean(x >= cm$common_lo & x <= cm$common_hi), 1),
    scale = own$scale,
    est_own = own$estimate, lo_own = own$ci_low, hi_own = own$ci_high, p_own = own$p_value,
    est_common = cmn$estimate, lo_common = cmn$ci_low, hi_common = cmn$ci_high, p_common = cmn$p_value,
    own_ci_excludes_null = own$ci_low > nul | own$ci_high < nul,
    common_ci_excludes_null = cmn$ci_low > nul | cmn$ci_high < nul,
    same_direction = sign(own$link_est) == sign(cmn$link_est))
}
cmp <- dplyr::bind_rows(crow)
f2 <- function(e, lo, hi, nd) {
  g <- function(v) formatC(round(v, nd), format = "f", digits = nd)
  paste0(g(e), " (", g(lo), ", ", g(hi), ")")
}
cmp <- cmp |> rowwise() |> mutate(
  own_reported    = f2(est_own, lo_own, hi_own, if (outcome == "ndvi") 3 else 2),
  common_reported = f2(est_common, lo_common, hi_common, if (outcome == "ndvi") 3 else 2)) |> ungroup()
stopifnot(nrow(cmp) == 6)
r1_write_csv(common, "R1_24_common_interval.csv")
r1_write_csv(cmp,    "R1_24_common_interval_contrasts.csv")

# ---- 5. Quartile basis of the formal ICE comparison (08j) ---------------------------
j <- readr::read_csv(paste0(r1.output.folder,
       "numeric_results_ice_effect_modification_difference_contrasts.csv"), show_col_types = FALSE)
jchk <- j |> select(outcome, city, csi_q25, csi_q75) |>
  left_join(q08c |> select(outcome, city, q25_08c = csi_q25, q75_08c = csi_q75), by = c("outcome", "city")) |>
  mutate(identical_to_08c = csi_q25 == q25_08c & csi_q75 == q75_08c)
stopifnot(nrow(jchk) == 6, all(jchk$identical_to_08c))
r1_write_csv(jchk, "R1_24_ice_08j_quartile_check.csv")

print(as.data.frame(quart)); print(as.data.frame(within_city)); print(as.data.frame(city_ratio))
print(as.data.frame(scale_tbl)); print(as.data.frame(common)); print(as.data.frame(cmp), width = 250)
