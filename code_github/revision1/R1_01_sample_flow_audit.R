rm(list = ls())

# R1_01_sample_flow_audit.R
# Purpose: Programmatic tract flow (initial tracts to final fitted N) by city and
#          outcome, reconciled with the N of the saved models (R3.14, R4.10).

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))

# ---- Stage counts per outcome and city --------------------------------------
flow_one <- function(key) {
  o <- OUTCOMES[[key]]
  if (key == "nh") {
    dt <- readRDS(paste0(r1.generated.folder,
                         "data_models_neighbor_visits_annual_average_", NH_PERIOD, ".rds"))
    dt$eligible_gs <- dt$has_greenspace_tract %in% TRUE
    dt$outcome_ok  <- !is.na(dt[[o$var]]) & !is.na(dt[[o$offset]]) & dt[[o$offset]] > 0
    # Independent recount must equal the saved nh_analytic flag (R1_rerun_06)
    stopifnot(identical(dt$outcome_ok, dt$nh_analytic))
  } else {
    dt <- readRDS(paste0(r1.generated.folder, "data_models.rds"))
    dt$eligible_gs <- TRUE
    dt$outcome_ok  <- !is.na(dt[[o$var]])
  }
  dt$csi_ok <- !is.na(dt$community_severance_index)
  dt$cov_ok <- stats::complete.cases(as.data.frame(dt)[, c(ADJ_COVARS, "neighborhood")])

  rows <- lapply(CITIES, function(ct) {
    d  <- dt[dt$city == ct, ]
    s0 <- rep(TRUE, nrow(d))
    s1 <- s0 & d$eligible_gs
    s2 <- s1 & d$outcome_ok
    s3 <- s2 & d$csi_ok
    s4 <- s3 & d$cov_ok
    full <- r1_analytic(key) |> filter(city == ct)
    tibble(
      outcome = key, city = ct,
      n_tracts_in_dataset         = sum(s0),
      n_green_space_eligible      = sum(s1),
      n_outcome_and_offset_valid  = sum(s2),
      n_csi_non_missing           = sum(s3),
      n_covariates_complete       = sum(s4),
      n_full_range_analytic       = nrow(full)
    )
  })
  dplyr::bind_rows(rows)
}

flow <- dplyr::bind_rows(lapply(names(OUTCOMES), flow_one))

# ---- Reconcile with saved model N -------------------------------------------
saved_n <- function(path) {
  if (!file.exists(path)) return(NA_integer_)
  nobs(readRDS(path))
}
saved_tbl <- dplyr::bind_rows(lapply(names(OUTCOMES), function(key) {
  lapply(CITIES, function(ct) {
    ct_l <- tolower(ct)
    if (key == "nh") {
      full_p <- sprintf(OUTCOMES$nh$saved_full, ct_l)
    } else {
      full_p <- OUTCOMES[[key]]$saved_full
    }
    get_n <- function(p) {
      if (!file.exists(p)) return(NA_integer_)
      obj <- readRDS(p)
      if (inherits(obj, "gam")) return(nobs(obj))
      nobs(obj[[paste0("fit_city_", ct_l)]])
    }
    tibble(outcome = key, city = ct,
           saved_model_n_full_range = get_n(full_p))
  }) |> dplyr::bind_rows()
}))

flow <- flow |>
  left_join(saved_tbl, by = c("outcome", "city")) |>
  mutate(
    full_range_matches_saved = n_full_range_analytic == saved_model_n_full_range,
    n_lost_after_eligibility = n_green_space_eligible - n_full_range_analytic
  )

r1_write_csv(flow, "R1_01_sample_flow_by_outcome_city.csv")
# Tract counts must reconcile with the saved models
stopifnot(isTRUE(all(flow$full_range_matches_saved)))

# ---- Missingness among tracts reaching the covariate stage ------------------
miss_one <- function(key) {
  o <- OUTCOMES[[key]]
  if (key == "nh") {
    dt <- readRDS(paste0(r1.generated.folder,
                         "data_models_neighbor_visits_annual_average_", NH_PERIOD, ".rds"))
    dt <- dt[dt$has_greenspace_tract %in% TRUE & !is.na(dt[[o$var]]) &
               !is.na(dt[[o$offset]]) & dt[[o$offset]] > 0, ]
  } else {
    dt <- readRDS(paste0(r1.generated.folder, "data_models.rds"))
    dt <- dt[!is.na(dt[[o$var]]), ]
  }
  vars <- c("community_severance_index", ADJ_COVARS, "neighborhood")
  dplyr::bind_rows(lapply(CITIES, function(ct) {
    d <- dt[dt$city == ct, ]
    tibble(outcome = key, city = ct, n_at_stage = nrow(d), variable = vars,
           n_missing = vapply(vars, function(v) sum(is.na(d[[v]])), numeric(1)))
  }))
}
r1_write_csv(dplyr::bind_rows(lapply(names(OUTCOMES), miss_one)),
             "R1_01_missing_by_variable.csv")

# ---- Dataset sizes: modeling dataset vs NH dataset --------------------------
dm <- readRDS(paste0(r1.generated.folder, "data_models.rds"))
nh <- readRDS(paste0(r1.generated.folder,
                     "data_models_neighbor_visits_annual_average_", NH_PERIOD, ".rds"))
pad11 <- function(x) stringr::str_pad(as.character(x), 11, side = "left", pad = "0")
r1_write_csv(
  dplyr::bind_rows(lapply(CITIES, function(ct) {
    a <- unique(pad11(dm$GEOID[dm$city == ct])); b <- unique(pad11(nh$GEOID[nh$city == ct]))
    only_nh <- nh[nh$city == ct & pad11(nh$GEOID) %in% setdiff(b, a), ]
    tibble(city = ct, n_data_models_rds = length(a), n_nh_dataset_rds = length(b),
           n_in_both = length(intersect(a, b)), n_nh_only = length(setdiff(b, a)),
           n_nh_only_csi_non_missing = sum(!is.na(only_nh$community_severance_index)),
           n_nh_only_green_space_eligible = sum(only_nh$has_greenspace_tract %in% TRUE),
           n_data_models_only = length(setdiff(a, b)))
  })),
  "R1_01_dataset_sizes.csv"
)

print(as.data.frame(flow))
