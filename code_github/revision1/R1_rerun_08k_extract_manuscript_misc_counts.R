rm(list = ls())

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))

# Revision 1 run: data_models.rds (R1_rerun_05), the primary NH dataset (R1_29e)
# and the saved full-range primary models; inputs and outputs in the revision1
# folders.
base.generated.folder <- generated.data.folder
data_models_path      <- paste0(generated.data.folder, "revision1/data_models.rds")
generated.data.folder <- paste0(generated.data.folder, "revision1/")
output.folder         <- paste0(output.folder, "revision1/")

library(dplyr)
library(mgcv)
library(readr)

# 08k_extract_manuscript_misc_counts.R
# Purpose: Permanent source for small manuscript claims (Methods/Results)
#          that previously had no saved script + CSV.

results <- list()

# ---- 1. ICE income quintile boundaries (Methods, Sec. 2.5) -----------------
# Boundary = midpoint between the two tracts straddling the quintile cut,
# computed on the full (non-NH-restricted) analytic sample, matching how
# ICE_inc_quintile itself is assigned (dplyr::ntile-style equal-count bins).

dt_full <- readRDS(data_models_path)

for (ct in c("LA", "NYC")) {
  v <- sort(dt_full$ICE_inc[dt_full$city == ct & !is.na(dt_full$ICE_inc_quintile)])
  n <- length(v)
  b1 <- round(n * 0.2)
  b4 <- round(n * 0.8)
  results[[paste0("ice_boundary_q1q2_", ct)]] <- data.frame(
    metric = "ice_quintile_boundary_q1_q2", city = ct,
    value = mean(v[c(b1, b1 + 1)])
  )
  results[[paste0("ice_boundary_q4q5_", ct)]] <- data.frame(
    metric = "ice_quintile_boundary_q4_q5", city = ct,
    value = mean(v[c(b4, b4 + 1)])
  )
}

# ---- 2. Primary NH model spline edf (Results, Sec. 3.2) --------------------

nh_fits <- lapply(c(fit_city_la = "la", fit_city_nyc = "nyc"), function(ct)
  readRDS(paste0(generated.data.folder, "neighbor_visit_primary_fit_city_", ct,
                 "_2019_full_year.rds")))
for (ct in c("LA", "NYC")) {
  fit <- if (ct == "LA") nh_fits$fit_city_la else nh_fits$fit_city_nyc
  edf <- summary(fit)$s.table["s(community_severance_index)", "edf"]
  results[[paste0("edf_", ct)]] <- data.frame(
    metric = "nh_primary_csi_spline_edf", city = ct, value = edf
  )
}

# ---- 3. Gamma zero-distance reassignment (Methods, Sec. 2.5) ---------------

zero_dist <- dt_full |>
  filter(!is.na(closest_greenspace)) |>
  group_by(city) |>
  summarise(value = sum(closest_greenspace == 0), .groups = "drop") |>
  mutate(metric = "gamma_zero_distance_reassigned_n") |>
  rename(city = city) |>
  select(metric, city, value)
results[["zero_dist"]] <- as.data.frame(zero_dist)

# ---- 4. NH analytic sample size, retained % in the primary models, 300m share ---

dt_nh <- readRDS(paste0(
  generated.data.folder,
  "data_models_neighbor_visits_annual_average_2019_full_year.rds"
))

# Eligibility stage: saved nh_analytic flag (R1_rerun_06; not the model N)
dt_eligible <- dt_nh |>
  filter(nh_analytic)
for (ct in c("LA", "NYC")) {
  results[[paste0("nh_eligible_n_", ct)]] <- data.frame(
    metric = "nh_eligible_with_offset_n", city = ct,
    value = sum(dt_eligible$city == ct))
}

# Denominator = tracts in the modeling dataset
n_tracts_nh   <- nrow(dt_nh)
n_tracts_full <- nrow(dt_full)
stopifnot(n_tracts_nh == n_tracts_full)
results[["n_tracts_nh"]] <- data.frame(
  metric = "denominator_tracts_nh_dataset", city = "combined", value = n_tracts_nh)
results[["n_tracts_full"]] <- data.frame(
  metric = "denominator_tracts_data_models", city = "combined", value = n_tracts_full)

# Retained = N of the saved full-range primary models
primary_fits <- list(
  nh       = nh_fits,
  ndvi     = readRDS(paste0(generated.data.folder, "ndvi_model_objects_city_adjusted_linear.rds")),
  distance = readRDS(paste0(generated.data.folder, "greenspace_model_objects_city_adjusted_linear.rds")))
for (k in names(primary_fits)) {
  n_city <- c(LA  = nobs(primary_fits[[k]]$fit_city_la),
              NYC = nobs(primary_fits[[k]]$fit_city_nyc))
  for (ct in names(n_city)) {
    results[[paste0(k, "_retained_n_", ct)]] <- data.frame(
      metric = paste0(k, "_primary_retained_n_by_city"), city = ct, value = n_city[[ct]])
  }
  n_ret <- sum(n_city)
  results[[paste0(k, "_retained_n")]] <- data.frame(
    metric = paste0(k, "_primary_retained_n"), city = "combined", value = n_ret)
  results[[paste0(k, "_retained_pct")]] <- data.frame(
    metric = paste0(k, "_primary_retained_pct"), city = "combined",
    value = round(100 * n_ret / n_tracts_full, 1))
  results[[paste0(k, "_excluded_n")]] <- data.frame(
    metric = paste0(k, "_primary_excluded_n"), city = "combined",
    value = n_tracts_full - n_ret)
  results[[paste0(k, "_excluded_pct")]] <- data.frame(
    metric = paste0(k, "_primary_excluded_pct"), city = "combined",
    value = round(100 * (n_tracts_full - n_ret) / n_tracts_full, 1))
}

la_dist <- dt_full$closest_greenspace[
  dt_full$city == "LA" & !is.na(dt_full$closest_greenspace)
]
results[["la_300m_pct"]] <- data.frame(
  metric = "la_pct_tracts_over_300m", city = "LA",
  value = round(100 * mean(la_dist > 300), 1)
)

# ---- 5. Population totals (Discussion, Sec. 4 "Strengths") -----------------
# ACS 2015-2019 tract population (B01003_001) from acs_ses.rds (01_prep_ses.R),
# the source of pop_dens and the percentage covariates; NH sample = eligible tracts.

acs_popn <- readRDS(paste0(base.generated.folder, "acs_ses.rds")) |>
  sf::st_drop_geometry() |>
  filter(variable == "B01003_001") |>
  select(GEOID, popn = estimate)
stopifnot(!anyDuplicated(acs_popn$GEOID))
dt_pop <- left_join(dt_nh, acs_popn, by = "GEOID")
stopifnot(nrow(dt_pop) == n_tracts_full, !anyNA(dt_pop$popn),
          identical((dt_pop$popn == 0), (dt_pop$pop_dens == 0)),
          identical(dt_pop$has_greenspace_tract, dt_pop$nh_analytic))

for (ct in c("LA", "NYC")) {
  results[[paste0("total_pop_full_sample_", ct)]] <- data.frame(
    metric = "total_population_full_sample_millions", city = ct,
    value = sum(dt_pop$popn[dt_pop$city == ct]) / 1e6)
}
results[["total_pop_full_sample"]] <- data.frame(
  metric = "total_population_full_sample_millions", city = "combined",
  value = sum(dt_pop$popn) / 1e6
)
results[["total_pop_nh_sample"]] <- data.frame(
  metric = "total_population_nh_sample_millions", city = "combined",
  value = sum(dt_pop$popn[dt_pop$nh_analytic]) / 1e6
)

# ---- Assemble and save ------------------------------------------------------

out <- bind_rows(results)
print(out, row.names = FALSE)

write_csv(out, paste0(output.folder, "numeric_results_misc_counts.csv"))
message("Saved: ", output.folder, "numeric_results_misc_counts.csv")
