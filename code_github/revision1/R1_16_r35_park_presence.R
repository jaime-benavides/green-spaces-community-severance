rm(list = ls())

# R1_16_r35_park_presence.R
# Purpose: R3.5 audit of the CSI vs park share / park presence analysis (R1_08),
#          read from saved outputs only (no model is fitted): (a) R1_08 outputs
#          are newer than every input they read; (b) R1_08 model N and outcome
#          counts against nobs() of the saved distance models and the saved
#          tract park share; (c) CSI quartiles actually used by each contrast;
#          (d) park presence vs NH eligibility, all tracts and park-model sample
#          (full CSI range); writes Supplementary Table S5 (presence/coverage).

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))

rd <- function(f) readr::read_csv(paste0(r1.output.folder, f), show_col_types = FALSE)
saved_nobs <- function(kind, ct) {
  path <- OUTCOMES[["distance"]][[paste0("saved_", kind)]]
  if (grepl("%s", path, fixed = TRUE)) path <- sprintf(path, tolower(ct))
  m <- readRDS(path)
  if (!inherits(m, "gam")) m <- m[[paste0("fit_city_", tolower(ct))]]
  stats::nobs(m)
}

# ---- (a) R1_08 outputs newer than their inputs -------------------------------
out_files <- c(paste0(r1.output.folder, c("R1_08_park_share_descriptives.csv",
                                          "R1_08_park_vs_csi_models.csv",
                                          "R1_08_park_presence_vs_nh_eligibility.csv")),
               paste0(r1.generated.folder, "R1_08_tract_park_share.rds"))
in_files <- c(paste0(r1.generated.folder, c("padus_ar_min400m2_study_area.rds", "data_models.rds",
              paste0("data_models_neighbor_visits_annual_average_", NH_PERIOD, ".rds"))),
              paste0(generated.data.folder, c("krieger_ice_la.rds", "krieger_ice_nyc.rds")),
              paste0(project.folder, "code_github/revision1/R1_08_park_share_diagnostic.R"))
fresh <- tibble(file = c(out_files, in_files), role = rep(c("R1_08 output", "R1_08 input"),
                c(length(out_files), length(in_files))),
                mtime = file.mtime(c(out_files, in_files)))
stopifnot(!anyNA(fresh$mtime),
          min(fresh$mtime[fresh$role == "R1_08 output"]) > max(fresh$mtime[fresh$role == "R1_08 input"]))

# ---- (b) R1_08 N and outcome counts vs saved models and saved park share ----
park <- readRDS(paste0(r1.generated.folder, "R1_08_tract_park_share.rds"))
dm   <- r1_analytic("distance") |> dplyr::left_join(park, by = "GEOID11")
stopifnot(!anyNA(dm$pc_park))
mods <- rd("R1_08_park_vs_csi_models.csv")
desc <- rd("R1_08_park_share_descriptives.csv")
nchk <- dplyr::bind_rows(lapply(CITIES, function(ct) {
  d  <- dm[dm$city == ct, ]
  m  <- mods[mods$city == ct, ]
  g  <- function(s, v) { x <- m[[v]][m$outcome == s]; stopifnot(length(x) == 1); x }
  tibble(city = ct,
         distance_saved_full_n = saved_nobs("full", ct),
         descriptives_n = desc$n[desc$city == ct],
         full_range_zero_share_n = sum(d$pc_park == 0),
         r1_08_all_tracts_n = g("park_share_all_tracts", "n"),
         model_n = nrow(d),
         positive_share_n = sum(d$pc_park > 0),
         pct_zero_share = 100 * mean(d$pc_park == 0),
         r1_08_positive_only_n = g("park_share_positive_only", "n"),
         r1_08_presence_n = g("park_presence", "n"),
         r1_08_presence_n_present = g("park_presence", "n_outcome_positive"))
}))
stopifnot(nchk$descriptives_n == nchk$distance_saved_full_n,
          nchk$full_range_zero_share_n == desc$n_zero_park_share[match(nchk$city, desc$city)],
          nchk$model_n == nchk$distance_saved_full_n,
          nchk$r1_08_all_tracts_n == nchk$model_n,
          nchk$r1_08_presence_n == nchk$model_n,
          nchk$r1_08_positive_only_n == nchk$positive_share_n,
          nchk$r1_08_presence_n_present == nchk$positive_share_n,
          nchk$full_range_zero_share_n + nchk$positive_share_n == nchk$model_n)

# ---- (c) CSI quartiles used by each contrast (R1_08 lines 73 and 85) --------
# All-tracts and presence contrasts use the full-range sample quartiles; the
# positive-only contrast uses the quartiles of the positive-share tracts.
quart <- dplyr::bind_rows(lapply(CITIES, function(ct) {
  dt <- dm[dm$city == ct, ]
  qa <- unname(quantile(dt$community_severance_index, c(0.25, 0.75)))
  qp <- unname(quantile(dt$community_severance_index[dt$pc_park > 0], c(0.25, 0.75)))
  tibble(city = ct, outcome = c("park_share_all_tracts", "park_share_positive_only", "park_presence"),
         csi_q25_used = c(qa[1], qp[1], qa[1]), csi_q75_used = c(qa[2], qp[2], qa[2]))
}))
models <- mods |> dplyr::left_join(quart, by = c("city", "outcome")) |>
  dplyr::mutate(csv_quartiles_match_used = abs(csi_q25 - csi_q25_used) < 1e-12 &
                                           abs(csi_q75 - csi_q75_used) < 1e-12) |>
  dplyr::select(city, outcome, n, n_outcome_positive, scale, estimate, ci_low, ci_high, p_value,
                smooth_edf, smooth_p, csi_q25_used, csi_q75_used, csv_quartiles_match_used)
stopifnot(nrow(models) == 6, !anyNA(models$csi_q25_used), models$csv_quartiles_match_used)

# ---- (d) Park presence vs NH eligibility -------------------------------------
nh <- readRDS(paste0(r1.generated.folder, "data_models_neighbor_visits_annual_average_", NH_PERIOD, ".rds")) |>
  sf::st_drop_geometry() |>
  dplyr::mutate(GEOID11 = stringr::str_pad(as.character(GEOID), 11, "left", "0"),
                nh_eligible = !is.na(neighbor_visit_count_annual_avg)) |>
  dplyr::select(GEOID11, city, nh_eligible, nh_analytic) |>
  dplyr::left_join(park, by = "GEOID11")
stopifnot(!anyNA(nh$park_present), identical(nh$nh_eligible, nh$nh_analytic))
tab <- function(d, sample) d |> dplyr::group_by(city, nh_eligible) |>
  dplyr::summarise(n = dplyr::n(), n_park_present = sum(park_present),
                   n_park_absent = sum(park_present == 0), .groups = "drop") |>
  dplyr::mutate(sample = sample, pct_park_present = 100 * n_park_present / n) |>
  dplyr::relocate(sample)
elig <- dplyr::bind_rows(tab(nh, "all NH-dataset tracts"),
                         tab(nh[nh$GEOID11 %in% dm$GEOID11, ], "park-model sample (full CSI range)"))
e08 <- rd("R1_08_park_presence_vs_nh_eligibility.csv")
ea  <- elig[elig$sample == "all NH-dataset tracts", ]
k   <- match(paste(e08$city, e08$nh_eligible), paste(ea$city, ea$nh_eligible))
stopifnot(!anyNA(k), e08$n == ea$n[k], e08$n_park_present == ea$n_park_present[k],
          sum(elig$n[elig$sample == "park-model sample (full CSI range)"]) == sum(nchk$model_n))

# ---- (e) Tracts excluded from the NH analysis (reviewer's 1,294, 39%) -------
tc <- rd("R1_12_nh_tract_counts.csv")
excl <- dplyr::bind_rows(lapply(c("original", "revision1"), function(v) {
  g <- function(ct, q) { x <- tc[[v]][tc$city == ct & tc$quantity == q]; stopifnot(length(x) == 1); x }
  x <- tibble(version = v, city = CITIES,
              tracts = sapply(CITIES, g, q = "dataset"), eligible = sapply(CITIES, g, q = "eligible"),
              excluded = sapply(CITIES, g, q = "excluded"),
              excluded_no_green_space_cbg = sapply(CITIES, g, q = "excluded_structural"),
              excluded_incomplete_advan = sapply(CITIES, g, q = "excluded_no_advan"))
  dplyr::bind_rows(x, x |> dplyr::summarise(version = v, city = "combined", dplyr::across(where(is.numeric), sum)))
})) |> dplyr::mutate(pct_excluded = 100 * excluded / tracts)
stopifnot(excl$tracts == excl$eligible + excl$excluded,
          excl$excluded == excl$excluded_no_green_space_cbg + excl$excluded_incomplete_advan,
          excl$excluded[excl$version == "original" & excl$city == "combined"] == 1294)  # manuscript line 166

# ---- (f) Supplementary table (LaTeX), same rows and note as Table R1 --------
fmt_n <- function(x) formatC(x, format = "d", big.mark = ",")
fmt_e <- function(x) sub("^-", "$-$", sprintf("%.2f", x))
fmt_ci <- function(r) paste0(fmt_e(r$estimate), " (", fmt_e(r$ci_low), ", ", fmt_e(r$ci_high), ")")
tab_lab <- c(park_presence = "Green-space presence, OR (95\\% CI)",
             park_share_all_tracts = "Green-space area coverage, percentage-point difference (95\\% CI)")
tab_rows <- sapply(names(tab_lab), function(o) {
  cells <- sapply(CITIES, function(ct) {
    r <- models[models$city == ct & models$outcome == o, ]
    stopifnot(nrow(r) == 1, r$n == nchk$model_n[nchk$city == ct])
    fmt_ci(r)
  })
  paste0("{\\raggedright ", tab_lab[[o]], "\\par} & ", paste(cells, collapse = " & "), " \\\\")
})
tex <- c(
  "\\begin{tableorg}[h]", "\\centering",
  "\\caption{Associations between the Community Severance Index (CSI) and qualifying green-space presence and area coverage in Los Angeles and New York City.\\label{tab:supp_presence_coverage}}",
  "\\footnotesize",
  "\\begin{tabular}{@{}p{0.45\\textwidth}rr@{}}",
  "\\toprule",
  paste0("Outcome & ", paste0(CITIES, " ($n$ = ", fmt_n(nchk$model_n[match(CITIES, nchk$city)]), ")", collapse = " & "), " \\\\"),
  "\\midrule",
  unname(tab_rows),
  "\\bottomrule", "\\end{tabular}", "\\par\\vspace{0.5em}",
  paste0("{\\footnotesize Note: Both analyses included tracts with and without qualifying green space. Presence ",
         "indicates whether a tract contains qualifying PAD-US AR green space larger than 400 m$^2$; area coverage ",
         "is the percentage of tract area covered by the union of qualifying polygons. Estimates compare CSI at the ",
         "75th versus 25th percentile within each city. Presence was modeled using binomial generalized additive ",
         "mixed models (GAMMs) with a logit link and area coverage using Gaussian GAMMs with an identity link. ",
         "Models adjusted for population density, building density, the percentages of Black and Hispanic residents, ",
         "poverty, and neighborhood random intercepts.}"),
  "\\end{tableorg}")
writeLines(tex, paste0(r1.output.folder, "supp_table_presence_coverage.tex"))

r1_write_csv(excl,   "R1_16_nh_excluded_tracts.csv")
r1_write_csv(fresh,  "R1_16_r1_08_freshness.csv")
r1_write_csv(nchk,   "R1_16_park_model_n_check.csv")
r1_write_csv(models, "R1_16_park_vs_csi_contrasts.csv")
r1_write_csv(elig,   "R1_16_park_presence_vs_nh_eligibility.csv")
print(as.data.frame(nchk)); print(as.data.frame(models)); print(as.data.frame(elig))
