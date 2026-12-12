rm(list = ls())

# R1_09_csi_loadings.R
# Purpose: CSI input indicators and varimax factor loadings per city (figure: Factor 1 only), recomputed from the
#          19 indicator columns stored in data/raw/csi/csi_scores_{la,nyc}.rds with the
#          original pipeline settings (rank-2 RRMC; psych::fa, varimax, regression scores,
#          number of factors by minimum EBIC). Checks that the recomputed scores equal the
#          stored MR1/MR2.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))
library(pcpr); library(psych)

vars <- c("autom_netw_dens", "autom_inters_dens", "barrier_factor_osm", "barrier_factor_fhwa",
          "motorway_prox", "primary_prox", "secondary_prox", "trunk_prox", "interstate_highway_prox",
          "freeways_expressways_prox", "other_princ_arter_prox", "tertiary_prox", "residential_prox",
          "aadt_esri_point", "aadt_fhwa_segm", "traffic_co2_emis", "pedest_netw_dens",
          "street_no_autom_inters_dens", "NatWalkInd")
family <- c(rep("Road infrastructure", 13), rep("Road traffic activity", 3), rep("Pedestrian infrastructure", 3))
eta <- c(LA = 0.034, NYC = 0.028)   # RRMC eta chosen in the CSI construction projects; rank 2

load_rows <- list(); chk_rows <- list()
for (ct in c("LA", "NYC")) {
  x <- readRDS(paste0(raw.data.folder, "csi/csi_scores_", tolower(ct), ".rds"))
  D <- as.matrix(x[, vars])
  L <- pcpr::rrmc(D = D, r = 2, eta = eta[[ct]], LOD = rep(0, ncol(D)))$L
  rk <- as.numeric(Matrix::rankMatrix(L, tol = 1e-4))
  fits <- lapply(seq_len(rk), function(k) suppressWarnings(
    psych::fa(L, nfactors = k, n.obs = nrow(L), rotate = "varimax", scores = "regression")))
  best <- which.min(sapply(fits, function(m) m$EBIC)); m <- fits[[best]]
  ld <- unclass(m$loadings)
  load_rows[[ct]] <- tibble(city = ct, indicator = vars, domain = family,
                            MR1 = ld[, 1], MR2 = ld[, 2])
  chk_rows[[ct]] <- tibble(city = ct, n_cbg = nrow(L), n_factors = best, eta = eta[[ct]],
                           prop_var_MR1 = m$Vaccounted["Proportion Var", 1],
                           prop_var_MR2 = m$Vaccounted["Proportion Var", 2],
                           max_abs_diff_MR1_vs_stored = max(abs(m$scores[, 1] - x$MR1)),
                           max_abs_diff_MR2_vs_stored = max(abs(m$scores[, 2] - x$MR2)))
}
r1_write_csv(dplyr::bind_rows(load_rows), "R1_09_csi_loadings.csv")
r1_write_csv(dplyr::bind_rows(chk_rows),  "R1_09_csi_loadings_check.csv")
print(as.data.frame(dplyr::bind_rows(chk_rows)))

# Figure: Factor 1 (the CSI) loadings of the 19 indicators, one panel per city (NYC above LA)
ld <- dplyr::bind_rows(load_rows) |>
  dplyr::mutate(city = factor(city, levels = c("NYC", "LA"), labels = c("(a) New York City", "(b) Los Angeles")),
                indicator = factor(indicator, levels = vars),
                domain = factor(domain, levels = unique(family)))
p <- ggplot2::ggplot(ld, ggplot2::aes(indicator, MR1, color = domain)) +
  ggplot2::geom_hline(yintercept = 0, linewidth = 0.3) +
  ggplot2::geom_segment(ggplot2::aes(xend = indicator, yend = 0), linewidth = 0.6) +
  ggplot2::geom_point(size = 2.2) +
  ggplot2::facet_wrap(~ city, ncol = 1) +
  ggplot2::scale_color_manual(values = c("Road infrastructure" = "#1B9E3E", "Road traffic activity" = "#1F5FBF",
                                          "Pedestrian infrastructure" = "#D7263D"), name = NULL) +
  ggplot2::labs(x = NULL, y = "Factor 1 loading") +
  ggplot2::theme_minimal(base_size = 9) +
  ggplot2::theme(legend.position = "bottom", axis.text.x = ggplot2::element_text(angle = 60, hjust = 1))
ggplot2::ggsave(file.path(output.folder, "revision1", "R1_09_csi_loadings.png"), p, width = 7, height = 7, dpi = 200)
