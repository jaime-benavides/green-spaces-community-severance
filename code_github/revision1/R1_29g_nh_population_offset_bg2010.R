rm(list = ls())

# R1_29g_nh_population_offset_bg2010.R
# Purpose: Population-offset sensitivity analysis for the NH model (Reviewer 4, Comment 1)
#          on the updated primary NH model: numerator with 2010-geography neighbor sets
#          (R1_29c acs2019, destination universe of R1_29d) and device offset without the
#          destination CBG's own devices (R1_29e). Only the offset changes:
#          P* = sum over the tract's green-space destination CBGs d (12 months) of
#          the ACS 2015-2019 population of the origin CBGs in the acs2019 0.5-mile neighbor
#          set N(d) (the pairs R1_29b used for the numerator; destination excluded; origins
#          repeated across destinations counted each time).
#          A: primary (neighbor devices, offset log(devices without self)).
#          B: neighbor devices, offset log(P*).
#          C: devices without self (the A offset), offset log(P*).
#          Status: exploratory; not reported in the response letter or manuscript.
# Controls: A refit equals R1_29e (acs2019, without self); the destination CBGs entering
#           P* reproduce the model outcome and offset of every tract; every acs2019
#           neighbor has an ACS 2015-2019 population.
# Requires: R1_00_helpers.R, R1_29_nh_helpers.R.
# Inputs:  data/generated/revision1/R1_29_nh_neighbor_pairs_acs.csv,
#          R1_28_nh_origin_cbg_population_acs2019.rds, R1_27_nh_self_origin_cbg_month.csv,
#          R1_29_nh_cbg_combined_acs2019.csv, R1_29_nh_destinations_acs.csv,
#          nh_cbg_has_greenspace_2019.rds, data_models.rds;
#          output/revision1/R1_29_nh_leak_destination_universe.csv,
#          R1_29_nh_offset_noself_contrasts.csv.
# Outputs: data/generated/revision1/R1_29_nh_population_offset_models.rds;
#          output/revision1/R1_29_nh_population_offset_contrasts.csv,
#          R1_29_nh_population_offset_origins.csv, R1_29_nh_population_offset_validation.csv,
#          R1_29_nh_population_offset_results.txt.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))
source(paste0(project.folder, "code_github/revision1/R1_29_nh_helpers.R"))

o   <- OUTCOMES[["nh"]]
tol <- 1e-6

# ---- Updated primary NH dataset (R1_29e: acs2019 numerator, offset without self) -----
prim_file <- r1_29_offsets(r1_29_acs2019_file(), r1_29_self_cbg())$without_self
nh <- r1_29_analytic_nh(r1_29_build_nh(prim_file)) |> mutate(city_chr = as.character(city))

# ---- P_d: ACS 2015-2019 population of the acs2019 neighbor set N(d) -----------------
pop <- readRDS(paste0(r1.generated.folder, "R1_28_nh_origin_cbg_population_acs2019.rds"))
pairs <- readr::read_csv(paste0(r1.generated.folder, "R1_29_nh_neighbor_pairs_acs.csv"),
                         col_types = readr::cols(.default = "c")) |>
  filter(geom == "acs2019") |> select(-geom) |>
  left_join(pop |> select(GEOID_CBG, pop_acs), by = c("ORIGIN" = "GEOID_CBG"))
stopifnot(!anyDuplicated(pairs[, c("AREA", "ORIGIN")]), all(pairs$AREA != pairs$ORIGIN),
          !anyNA(pairs$pop_acs))
dest <- pairs |> group_by(AREA) |>
  summarise(n_origin_cbgs = n(), n_origin_cbgs_pop0 = sum(pop_acs == 0), pop_nd = sum(pop_acs),
            .groups = "drop")

# ---- Green-space destination CBGs of the NH analytic tracts -------------------------
gs <- r1_29_bg_sf |> sf::st_drop_geometry() |> select(GEOID_CBG, has_greenspace)
cbg_gs <- prim_file |> filter(months_present == 12) |> inner_join(gs, by = "GEOID_CBG") |>
  filter(has_greenspace) |> left_join(dest, by = c("GEOID_CBG" = "AREA")) |>
  semi_join(nh, by = c("TRACT_GEOID" = "GEOID11", "city" = "city_chr"))
stopifnot(!anyNA(cbg_gs$pop_nd))   # every contributing destination has a non-empty N(d)
tract <- cbg_gs |> group_by(TRACT_GEOID, city) |>
  summarise(n_dest_cbgs = n(), pop_star = sum(pop_nd), nbr = sum(avg_neighbor_home_device_counts),
            off = sum(avg_home_device_counts_total_parsed), .groups = "drop")
nh <- nh |> left_join(tract, by = c("GEOID11" = "TRACT_GEOID", "city_chr" = "city"))
stopifnot(!anyNA(nh$pop_star), all(nh$pop_star > 0), all(abs(nh$nbr - nh[[o$var]]) < tol),
          all(abs(nh$off - nh[[o$offset]]) < tol))

# ---- Models ------------------------------------------------------------------------
ana <- list(A = c(outcome = o$var, offset = o$offset), B = c(outcome = o$var, offset = "pop_star"),
            C = c(outcome = o$offset, offset = "pop_star"))
fits <- list(); res <- list()
for (s in "full_range") for (ct in CITIES) {
  d <- nh |> filter(city_chr == ct)
  for (a in names(ana)) {
    m <- model_gam_mixed_neighbor_visits(d, outcome_var = ana[[a]][["outcome"]], family_type = "nb",
                                         offset_var = ana[[a]][["offset"]])
    stopifnot(nobs(m) == nrow(d), isTRUE(m$converged))
    fits[[paste(s, ct, a)]] <- m
    qc <- compute_quartile_contrasts(m, m$model, ana[[a]][["outcome"]], ct,
                                     offset_var = ana[[a]][["offset"]]) |> filter(contrast == "Q75_vs_Q25")
    st <- summary(m)$s.table
    res[[length(res) + 1]] <- tibble(sample = s, city = ct, analysis = a,
      outcome = ana[[a]][["outcome"]], offset = ana[[a]][["offset"]], n = nobs(m),
      csi_q25 = qc$csi_q25, csi_q75 = qc$csi_q75, rr = qc$estimate, ci_low = qc$ci_low_95,
      ci_high = qc$ci_high_95, edf_csi = st[grepl("community_severance_index", rownames(st)), "edf"],
      family = qc$family, aic = AIC(m))
  }
}
res <- bind_rows(res)

# ---- Control: A = R1_29e (acs2019 numerator, offset without self) --------------------
r29e <- readr::read_csv(paste0(r1.output.folder, "R1_29_nh_offset_noself_contrasts.csv"), show_col_types = FALSE) |>
  filter(numerator == "acs2019", offset == "without_self")
chk <- res |> filter(analysis == "A") |> inner_join(r29e, by = c("sample", "city"), suffix = c("", ".e"))
stopifnot(nrow(chk) == length(CITIES), all(chk$n == chk$n.e), all(abs(chk$rr - chk$rr.e) < 1e-9),
          all(abs(chk$ci_low - chk$ci_low.e) < 1e-9), all(abs(chk$ci_high - chk$ci_high.e) < 1e-9))
out <- res

# ---- Summaries ---------------------------------------------------------------------
q <- function(x) c(min = min(x), q25 = unname(quantile(x, .25)), median = median(x),
                   q75 = unname(quantile(x, .75)), max = max(x))
origins <- bind_rows(lapply("full_range", function(s) bind_rows(lapply(CITIES, function(ct) {
  t  <- nh |> filter(city_chr == ct)
  cg <- cbg_gs |> filter(city == ct) |> semi_join(t, by = c("TRACT_GEOID" = "GEOID11"))
  so <- pairs |> semi_join(cg, by = c("AREA" = "GEOID_CBG"))
  bind_rows(
    tibble(sample = s, city = ct, quantity = "origin CBGs per destination CBG, N(d)", !!!q(cg$n_origin_cbgs)),
    tibble(sample = s, city = ct, quantity = "population of N(d) per destination CBG", !!!q(cg$pop_nd)),
    tibble(sample = s, city = ct, quantity = "destination CBGs per tract", !!!q(t$n_dest_cbgs)),
    tibble(sample = s, city = ct, quantity = "P* per tract", !!!q(t$pop_star)),
    tibble(sample = s, city = ct, quantity = "device offset (without self) per tract", !!!q(t[[o$offset]])),
    tibble(sample = s, city = ct, quantity = "device offset / P* per tract", !!!q(t[[o$offset]] / t$pop_star))
  ) |> mutate(n_tracts = nrow(t), n_dest_cbgs = nrow(cg), n_distinct_origin_cbgs = n_distinct(so$ORIGIN),
              n_origin_cbgs_pop0 = n_distinct(so$ORIGIN[so$pop_acs == 0]),
              spearman_device_vs_pstar = cor(t[[o$offset]], t$pop_star, method = "spearman"))
}))))

valid <- tibble(check = c(
  "acs2019 destination-neighbor pairs (R1_29a, as used by R1_29b)",
  "  of which the neighbor has no ACS 2015-2019 population",
  "Green-space 12-month destination CBGs of the NH analytic tracts (full range)",
  "  of which with an empty N(d)",
  "NH analytic tracts (full range)",
  "  with destination-CBG numerator sum = model outcome",
  "  with destination-CBG offset sum = model offset (without self)",
  "  with P* > 0",
  "Primary (A) RRs equal to R1_29e acs2019 without self"),
  value = c(nrow(pairs), sum(is.na(pairs$pop_acs)), nrow(cbg_gs), sum(is.na(cbg_gs$pop_nd)), nrow(nh),
            sum(abs(nh$nbr - nh[[o$var]]) < tol), sum(abs(nh$off - nh[[o$offset]]) < tol), sum(nh$pop_star > 0),
            nrow(chk)))

r1_write_csv(out,     "R1_29_nh_population_offset_contrasts.csv")
r1_write_csv(origins, "R1_29_nh_population_offset_origins.csv")
r1_write_csv(valid,   "R1_29_nh_population_offset_validation.csv")
saveRDS(fits, paste0(r1.generated.folder, "R1_29_nh_population_offset_models.rds"))
print(as.data.frame(valid)); print(as.data.frame(out), width = 250)

# ---- Plain-text results ------------------------------------------------------------
f3  <- function(x) formatC(x, format = "f", digits = 3)
big <- function(x) format(round(x), big.mark = ",", trim = TRUE)
lab <- c(A = "A neighbor devices / home-origin devices without self (primary)",
         B = "B neighbor devices / P* (2010-geography N(d))",
         C = "C home-origin devices without self / P* (2010-geography N(d))")
line_rr <- function(r) paste0("- ", r$city, " (n = ", big(r$n), "): ", lab[[r$analysis]], ": RR ",
                              f3(r$rr), " (", f3(r$ci_low), "-", f3(r$ci_high), "), CSI edf ",
                              formatC(r$edf_csi, format = "f", digits = 2))
og <- origins |> filter(sample == "full_range")
txt <- c(
  "R1_29g - NH model with a population offset, updated primary NH model (Reviewer 4, Comment 1)",
  paste0("Generated by code_github/revision1/R1_29g_nh_population_offset_bg2010.R on ", Sys.Date(), "."),
  "EXPLORATORY: not reported in the response letter or manuscript.",
  "",
  "Updated primary: numerator with 2010-geography 0.5-mile neighbor sets (ACS 2015-2019 block groups),",
  "device offset without the destination CBG's own devices. P* = sum over the tract's green-space",
  "destination CBGs d of the ACS 2015-2019 population of the origin CBGs in the same N(d) (d excluded).",
  "",
  "VALIDATION",
  paste0("- ", valid$check, ": ", big(valid$value)),
  "",
  "ORIGINS (full CSI range)",
  unlist(lapply(CITIES, function(ct) {
    x <- og |> filter(city == ct)
    a <- x[x$quantity == "origin CBGs per destination CBG, N(d)", ]; p <- x[x$quantity == "P* per tract", ]
    paste0("- ", ct, ": ", big(a$n_dest_cbgs), " destination CBGs in ", big(a$n_tracts), " tracts; origin CBGs per ",
           "destination median ", big(a$median), " (IQR ", big(a$q25), "-", big(a$q75), "); P* median ",
           big(p$median), " (IQR ", big(p$q25), "-", big(p$q75), "), min ", big(p$min),
           "; Spearman(device offset, P*) ", formatC(a$spearman_device_vs_pstar, format = "f", digits = 2))
  })),
  "",
  "RESULTS (CSI Q75 vs Q25 RR), full CSI range",
  vapply(seq_len(nrow(out)), function(i) line_rr(out[i, ]), ""))
writeLines(txt, paste0(r1.output.folder, "R1_29_nh_population_offset_results.txt"))
message("Saved: ", r1.output.folder, "R1_29_nh_population_offset_results.txt")
