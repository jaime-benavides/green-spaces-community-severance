rm(list = ls())

# 07b_generate_nh_ice_q1_q5_figure.R
# Purpose: Plots the saved NH ICE Q1/Q5 stratified models (07) for Fig 4.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))

# Revision 1 run: reads the saved NH ICE Q1/Q5 models (R1_rerun_07); inputs and
# outputs in the revision1 folders. No model is refitted.
generated.data.folder <- paste0(generated.data.folder, "revision1/")
output.folder         <- paste0(output.folder, "revision1/")

library(mgcv)
library(patchwork)

args <- commandArgs(trailingOnly = TRUE)
output_label <- if (length(args) >= 1) args[[1]] else "2019_full_year"

fits <- readRDS(paste0(generated.data.folder,
                       "neighbor_visit_ice_q1_q5_fit_", output_label, ".rds"))

all_plots <- plot_ice_overlay(fits$q1, fits$q5, rug = TRUE)

out_path <- paste0(
  output.folder,
  "models_result_neighbor_visit_q1_q5_ICE_inc_",
  output_label,
  ".png"
)

if (length(all_plots) > 0) {
  png(out_path, width = 1400, height = 600, type = "quartz")
  print(patchwork::wrap_plots(all_plots, ncol = 2))
  dev.off()
  message("Figure saved to: ", out_path)
} else {
  warning("No plots were generated — check the saved models.")
}
