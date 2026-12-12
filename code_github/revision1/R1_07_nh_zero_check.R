rm(list = ls())

# R1_07_nh_zero_check.R
# Purpose: Observed zero neighboring-home visit counts vs the zeros expected under
#          the fitted negative binomial model, overall and by CSI quartile.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))

key <- "nh"
o <- OUTCOMES[[key]]
rows <- list(); q_rows <- list()

for (ct in CITIES) {
  full <- r1_analytic(key) |> filter(city == ct)
  samples <- list(full_range = full)
  for (s in names(samples)) {
    d <- samples[[s]]
    m <- r1_saved(key, ct, "full")  # saved primary NH model
    # The saved model was fitted on these rows, in this order
    stopifnot(nobs(m) == nrow(d),
              isTRUE(all.equal(as.numeric(m$model$community_severance_index),
                               as.numeric(d$community_severance_index))),
              isTRUE(all.equal(as.numeric(m$y), as.numeric(d[[o$var]]))))
    theta <- m$family$getTheta(TRUE)
    mu <- as.numeric(fitted(m))
    p0 <- stats::dnbinom(0, size = theta, mu = mu)
    obs0 <- d[[o$var]] == 0
    d$p0 <- p0; d$obs0 <- obs0
    d$csi_quartile <- dplyr::ntile(d$community_severance_index, 4)
    rows[[length(rows) + 1]] <- tibble(
      city = ct, sample = s, n = nrow(d), theta = theta,
      n_observed_zero = sum(obs0), n_expected_zero = sum(p0),
      ratio_observed_to_expected = sum(obs0) / sum(p0),
      n_noninteger_counts = sum(d[[o$var]] != round(d[[o$var]])),
      min_positive_count = min(d[[o$var]][d[[o$var]] > 0]))
    q_rows[[length(q_rows) + 1]] <- d |>
      group_by(csi_quartile) |>
      summarise(n = n(), n_observed_zero = sum(obs0), n_expected_zero = sum(p0),
                .groups = "drop") |>
      mutate(city = ct, sample = s, .before = 1)
  }
}

r1_write_csv(dplyr::bind_rows(rows),   "R1_07_nh_zero_observed_vs_expected.csv")
r1_write_csv(dplyr::bind_rows(q_rows), "R1_07_nh_zero_by_csi_quartile.csv")
print(as.data.frame(dplyr::bind_rows(rows)))
