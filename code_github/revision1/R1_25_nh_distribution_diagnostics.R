rm(list = ls())

# R1_25_nh_distribution_diagnostics.R
# Purpose: Read-only diagnostics of the saved neighboring-home visits (NH) negative
#          binomial models: submitted (+/-2 SD) and original full range
#          (data/generated/), and revision 1 primary (full CSI range): zero counts,
#          theta, observed mean and variance, Pearson dispersion under the negative
#          binomial and Poisson variance functions (both at the fitted NB means),
#          observed vs expected zeros, mean-variance by decile of the fitted mean,
#          deviance residual summaries and the basis-dimension check of s(CSI).
#          No model is fitted. Poisson quantities use the NB fitted means.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))

key <- "nh"; o <- OUTCOMES[[key]]
model_path <- function(kind, ct, folder) {
  p <- sub(r1.generated.folder, folder, o[[paste0("saved_", kind)]], fixed = TRUE)
  if (grepl("%s", p, fixed = TRUE)) p <- sprintf(p, tolower(ct))
  p
}
read_fit <- function(path, ct) {
  m <- readRDS(path)
  if (!inherits(m, "gam")) m <- m[[paste0("fit_city_", tolower(ct))]]
  m
}
specs <- dplyr::bind_rows(lapply(CITIES, function(ct) tibble(
  version = c("submitted", "submitted", "revision1"), city = ct,
  sample  = c("trim_2sd", "full_range", "full_range"),
  path    = c(ORIGINAL_SUBMITTED[[key]], model_path("full", ct, generated.data.folder),
              model_path("full", ct, r1.generated.folder)))))
r107 <- readr::read_csv(paste0(r1.output.folder, "R1_07_nh_zero_observed_vs_expected.csv"),
                        show_col_types = FALSE)

disp <- list(); mv <- list(); res <- list()
for (i in seq_len(nrow(specs))) {
  v <- specs$version[i]; ct <- specs$city[i]; smp <- specs$sample[i]
  m  <- read_fit(specs$path[i], ct)
  stopifnot(inherits(m, "gam"), grepl("Negative Binomial", family(m)$family), m$method == "REML")
  y  <- as.numeric(m$y); mu <- as.numeric(fitted(m)); theta <- m$family$getTheta(TRUE)
  csi <- m$model$community_severance_index
  off <- exp(as.numeric(model.offset(model.frame(m))))
  if (v == "revision1") {   # model rows = the revision 1 analytic sample
    d <- r1_analytic(key) |> filter(city == ct)
    stopifnot(nobs(m) == nrow(d), isTRUE(all.equal(sort(y), sort(d[[o$var]]))),
              isTRUE(all.equal(sort(off), sort(d[[o$offset]]))))
  }
  dfr <- m$df.residual
  p0_nb <- dnbinom(0, size = theta, mu = mu)
  if (v == "revision1") {
    e <- r107[r107$city == ct & r107$sample == smp, ]
    stopifnot(nrow(e) == 1, e$n == length(y), e$n_observed_zero == sum(y == 0),
              abs(e$theta - theta) < 1e-9, abs(e$n_expected_zero - sum(p0_nb)) < 1e-12)
  }
  disp[[length(disp) + 1]] <- tibble(version = v, city = ct, sample = smp, n = length(y),
    n_zero = sum(y == 0), pct_zero = 100 * mean(y == 0),
    n_noninteger = sum(y != round(y)),
    n_y_times_12_noninteger = sum(abs(12 * y - round(12 * y)) > 1e-6),   # y = sum of 12-month means
    y_min = min(y), y_min_times_12 = 12 * min(y), y_q25 = quantile(y, .25),
    y_median = median(y), y_q75 = quantile(y, .75), y_max = max(y),
    y_mean = mean(y), y_var = var(y), var_over_mean = var(y) / mean(y),
    rate_mean = mean(y / off), rate_var = var(y / off),
    theta = theta, df_residual = dfr,
    pearson_dispersion_nb = sum(residuals(m, type = "pearson")^2) / dfr,
    pearson_dispersion_poisson_at_nb_mu = sum((y - mu)^2 / mu) / dfr,
    deviance_over_df = deviance(m) / dfr,
    expected_zero_nb = sum(p0_nb), expected_zero_poisson_at_nb_mu = sum(exp(-mu)))
  if (v == "revision1") {
    dec <- dplyr::ntile(mu, 10)
    mv[[length(mv) + 1]] <- tibble(city = ct, sample = smp, decile = dec, mu = mu, y = y) |>
      group_by(city, sample, decile) |>
      summarise(n = n(), mean_fitted = mean(mu), mean_sq_resid = mean((y - mu)^2),
                poisson_var = mean(mu), nb_var = mean(mu + mu^2 / theta), .groups = "drop") |>
      mutate(ratio_to_nb_var = mean_sq_resid / nb_var,
             ratio_to_poisson_var = mean_sq_resid / poisson_var)
    rd <- residuals(m, type = "deviance")
    set.seed(20261119)
    kc <- mgcv::k.check(m)
    kr <- kc[rownames(kc) == "s(community_severance_index)", , drop = FALSE]
    stopifnot(nrow(kr) == 1)
    res[[length(res) + 1]] <- tibble(city = ct, sample = smp, n = length(y),
      dev_resid_min = min(rd), dev_resid_q25 = quantile(rd, .25), dev_resid_median = median(rd),
      dev_resid_q75 = quantile(rd, .75), dev_resid_max = max(rd),
      n_abs_gt_2 = sum(abs(rd) > 2), pct_abs_gt_2 = 100 * mean(abs(rd) > 2),
      n_abs_gt_3 = sum(abs(rd) > 3),
      spearman_resid_vs_log_fitted = cor(rd, log(mu), method = "spearman"),
      spearman_resid_vs_csi = cor(rd, csi, method = "spearman"),
      kcheck_kprime = kr[1, "k'"], kcheck_edf = kr[1, "edf"],
      kcheck_k_index = kr[1, "k-index"], kcheck_p_value = kr[1, "p-value"])
  }
}
disp <- dplyr::bind_rows(disp); mv <- dplyr::bind_rows(mv); res <- dplyr::bind_rows(res)
stopifnot(nrow(disp) == 6, nrow(mv) == 20, nrow(res) == 2)
r1_write_csv(disp, "R1_25_nh_zero_and_dispersion.csv")
r1_write_csv(mv,   "R1_25_nh_mean_variance_by_decile.csv")
r1_write_csv(res,  "R1_25_nh_residual_diagnostics.csv")
print(as.data.frame(disp), width = 250); print(as.data.frame(mv)); print(as.data.frame(res), width = 250)
