rm(list = ls())

# R1_06_distance_zero_sensitivity.R
# Purpose: Sensitivity of the distance-to-green-space Gamma-log model to the
#          replacement value for zero distances (0.1, 1 [original], 10 m) and
#          to excluding zero-distance tracts.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))
library(ggplot2)

key <- "distance"
EPS <- c(0.1, 1, 10)
zero_rows <- list(); ctr_rows <- list(); curve_rows <- list()

for (ct in CITIES) for (smp in "full_range") {
  base <- r1_analytic(key, zero_eps = 1) |> filter(city == ct)
  zero_rows[[length(zero_rows) + 1]] <- tibble(
    city = ct, sample = smp, n_analytic = nrow(base),
    n_zero_distance = sum(base$closest_greenspace_raw == 0),
    pct_zero_distance = 100 * mean(base$closest_greenspace_raw == 0),
    min_positive_distance_m = min(base$closest_greenspace_raw[base$closest_greenspace_raw > 0]))
  q  <- unname(quantile(base$community_severance_index, c(.25, .5, .75)))
  grid <- seq(min(base$community_severance_index), max(base$community_severance_index),
              length.out = 100)

  specs <- c(lapply(EPS, function(e) list(label = paste0("zero_replaced_", e, "m"),
                                          d = r1_analytic(key, zero_eps = e) |> filter(city == ct))),
             list(list(label = "zero_distance_excluded",
                       d = base |> filter(closest_greenspace_raw > 0))))
  for (sp in specs) {
    # eps = 1 m is the manuscript model (saved); other specifications are refit with the same fitter
    m  <- if (sp$label == "zero_replaced_1m") r1_saved(key, ct, "full") else r1_fit(key, sp$d)
    tm <- r1_template(m, sp$d, key)
    ctr_rows[[length(ctr_rows) + 1]] <- dplyr::bind_cols(
      tibble(city = ct, sample = smp, specification = sp$label, n = nobs(m),
             csi_q25 = q[1], csi_q75 = q[3]),
      r1_csi_contrast(m, tm, q[3], q[1]),
      r1_smooth_stats(m) |> dplyr::rename_with(~ paste0("smooth_", .x)))
    curve_rows[[length(curve_rows) + 1]] <- dplyr::bind_cols(
      tibble(city = ct, sample = smp, specification = sp$label), r1_curve(m, tm, grid, q[2]))
  }
}

r1_write_csv(dplyr::bind_rows(zero_rows),  "R1_06_zero_distance_counts.csv")
r1_write_csv(dplyr::bind_rows(ctr_rows),   "R1_06_zero_sensitivity_contrasts.csv")
r1_write_csv(dplyr::bind_rows(curve_rows), "R1_06_zero_sensitivity_curves.csv")

p <- ggplot(dplyr::bind_rows(curve_rows),
            aes(csi, estimate, colour = specification, fill = specification)) +
  geom_line() + facet_grid(sample ~ city, scales = "free") +
  labs(x = "Community Severance Index", y = "Distance ratio vs city median CSI",
       colour = NULL, fill = NULL) +
  theme_minimal() + theme(legend.position = "bottom")
ggsave(paste0(r1.output.folder, "R1_06_zero_sensitivity_curves.png"), p,
       width = 9, height = 4.5, dpi = 200)

print(as.data.frame(dplyr::bind_rows(zero_rows)))
print(as.data.frame(dplyr::bind_rows(ctr_rows)))
