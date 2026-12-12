rm(list = ls())

# R1_29e_nh_offset_noself.R
# Purpose: Primary NH model with the destination CBG's own devices removed from the
#          offset, as the numerator removes them (upstream setdiff of the destination).
#          Monthly offset without self = parsed home-origin total - devices whose home is
#          the destination CBG (R1_27a, raw DEVICE_HOME_AREAS); annual value = mean of the
#          monthly rows, as the upstream annual average. Numerator acs2019 (R1_29c,
#          destination universe of R1_29d); tract aggregation and nh_analytic rule
#          as R1_rerun_06; full CSI range; offset with or without self; primary NH
#          model (07); CSI Q75 vs Q25 RR. Primary NH result: offset without self.
#          Saves the primary NH modeling dataset (acs2019, offset without self), read by
#          r1_analytic("nh") and the R1_rerun_07/08 scripts.
# Controls: R1_27a parsed totals equal the R1_29b totals row by row and the annual
#           offsets of the acs2019 CBG file; the with-self dataset equals the saved R1_29d
#           dataset; with-self RRs equal R1_29d; r1_analytic("nh") on the saved dataset
#           equals the without-self analytic dataset.
# Requires: R1_00_helpers.R, R1_29_nh_helpers.R.
# Inputs:  data/generated/revision1/R1_27_nh_self_origin_cbg_month.csv,
#          R1_29_nh_numerator_acs_cbg_month.csv, R1_29_nh_cbg_combined_acs2019.csv,
#          R1_29_data_models_neighbor_visits_acs2019.rds;
#          output/revision1/R1_29_nh_models_contrasts.csv.
# Outputs: data/generated/revision1/data_models_neighbor_visits_annual_average_2019_full_year.rds,
#          R1_29_nh_offset_noself_models.rds;
#          output/revision1/R1_29_nh_offset_noself_contrasts.csv,
#          R1_29_nh_offset_noself_tracts.csv, R1_29_nh_offset_noself_validation.csv,
#          R1_29_nh_offset_noself_results.txt.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))
source(paste0(project.folder, "code_github/revision1/R1_00_helpers.R"))
source(paste0(project.folder, "code_github/revision1/R1_29_nh_helpers.R"))

o   <- OUTCOMES[["nh"]]
tol <- 1e-6
pad <- r1_29_pad

# ---- Annual self-origin devices per destination CBG (R1_27a) -------------------------
mcols  <- readr::cols(AREA = "c", source_file = "c", .default = "d")
self_m <- readr::read_csv(paste0(r1.generated.folder, "R1_27_nh_self_origin_cbg_month.csv"),
                          col_types = mcols) |> mutate(AREA = pad(AREA, 12))
num_m  <- readr::read_csv(paste0(r1.generated.folder, "R1_29_nh_numerator_acs_cbg_month.csv"),
                          col_types = mcols) |> mutate(AREA = pad(AREA, 12))
k  <- c("AREA", "MONTH", "source_file")
jm <- inner_join(self_m, num_m, by = k, suffix = c("_self", "_num"))
stopifnot(!anyDuplicated(self_m[, k]), !anyDuplicated(num_m[, k]),
          nrow(jm) == nrow(self_m), nrow(jm) == nrow(num_m),
          all(abs(jm$total_parsed_self - jm$total_parsed_num) < tol),
          all(jm$self_count >= 0), all(jm$self_count <= jm$total_parsed_self + tol),
          all(jm$n_self_keys <= 1))
self_cbg <- r1_29_self_cbg()   # annual own-device mean per CBG (R1_29_nh_helpers.R)
offsets  <- function(f) r1_29_offsets(f, self_cbg)   # with_self / without_self CBG files
files <- list(acs2019 = offsets(r1_29_acs2019_file()))

dts <- lapply(files, function(x) lapply(x, r1_29_build_nh))
saved <- list(acs2019 = readRDS(paste0(r1.generated.folder, "R1_29_data_models_neighbor_visits_acs2019.rds")))
for (g in names(dts)) {
  stopifnot(isTRUE(all.equal(dts[[g]]$with_self, saved[[g]], check.attributes = FALSE)))
  w <- dts[[g]]$with_self; n <- dts[[g]]$without_self
  stopifnot(identical(w$GEOID, n$GEOID), identical(w$community_severance_index, n$community_severance_index),
            isTRUE(all.equal(w[[o$var]], n[[o$var]])))
}
nh <- lapply(dts, function(x) lapply(x, r1_29_analytic_nh))

# ---- Primary NH modeling dataset (acs2019, offset without self) ---------------------
# Saved under the NH dataset name read by r1_analytic("nh") and the R1_rerun_07/08 scripts
nh_path <- paste0(r1.generated.folder, "data_models_neighbor_visits_annual_average_", NH_PERIOD, ".rds")
saveRDS(dts$acs2019$without_self, nh_path)
nh_read <- r1_analytic("nh")
stopifnot(isTRUE(all.equal(as.data.frame(nh_read), as.data.frame(nh$acs2019$without_self),
                           check.attributes = FALSE)))

# ---- Models: offset with / without self ------------------------------------------------------------
fits <- list(); res <- list()
for (s in "full_range") for (ct in CITIES) for (g in names(nh)) for (off in names(nh[[g]])) {
  d <- nh[[g]][[off]] |> filter(as.character(city) == ct)
  m <- model_gam_mixed_neighbor_visits(d, outcome_var = o$var, family_type = "nb", offset_var = o$offset)
  stopifnot(nobs(m) == nrow(d))
  fits[[paste(s, ct, g, off)]] <- m
  qc <- compute_quartile_contrasts(m, m$model, o$var, ct, offset_var = o$offset) |>
    filter(contrast == "Q75_vs_Q25")
  st <- summary(m)$s.table
  res[[length(res) + 1]] <- tibble(sample = s, city = ct, numerator = g, offset = off, n = nobs(m),
    csi_q25 = qc$csi_q25, csi_q75 = qc$csi_q75, rr = qc$estimate, ci_low = qc$ci_low_95,
    ci_high = qc$ci_high_95, edf_csi = st[grepl("community_severance_index", rownames(st)), "edf"],
    family = qc$family, aic = AIC(m))
}
res <- bind_rows(res)

# ---- Control: with-self cells = R1_29d ---------------------------------------------
r29d <- readr::read_csv(paste0(r1.output.folder, "R1_29_nh_models_contrasts.csv"), show_col_types = FALSE)
chk_d <- res |> filter(offset == "with_self") |>
  inner_join(r29d, by = c("sample", "city", "numerator"), suffix = c("", ".d"))
stopifnot(nrow(chk_d) == length(CITIES), all(chk_d$n == chk_d$n.d), all(abs(chk_d$rr - chk_d$rr.d) < 1e-9),
          all(abs(chk_d$ci_low - chk_d$ci_low.d) < 1e-9), all(abs(chk_d$ci_high - chk_d$ci_high.d) < 1e-9))

# ---- Tract offsets: self share and with/without comparison --------------------------
q <- function(x) c(min = min(x), q25 = unname(quantile(x, .25)), median = median(x),
                   q75 = unname(quantile(x, .75)), max = max(x))
tracts <- bind_rows(lapply(names(nh), function(g) bind_rows(lapply("full_range", function(s)
  bind_rows(lapply(CITIES, function(ct) {
    w <- nh[[g]]$with_self |> filter(as.character(city) == ct)
    n <- nh[[g]]$without_self |> filter(as.character(city) == ct)
    b <- inner_join(w |> select(GEOID11, off_w = all_of(o$offset)),
                    n |> select(GEOID11, off_n = all_of(o$offset)), by = "GEOID11")
    sh <- 1 - b$off_n / b$off_w
    tibble(numerator = g, sample = s, city = ct, n_with_self = nrow(w), n_without_self = nrow(n),
           n_both = nrow(b), offset_ratio_of_sums = sum(b$off_n) / sum(b$off_w),
           !!!setNames(q(sh), paste0("self_share_", names(q(sh)))),
           spearman_offset = cor(b$off_w, b$off_n, method = "spearman"))
  }))))))

cbg_all <- bind_rows(lapply(names(files), function(g) files[[g]]$with_self |> mutate(numerator = g)))
valid <- tibble(check = c(
  "Raw CBG-month rows with equal parsed total in R1_27a and R1_29b",
  "  of which with the destination as a home origin",
  "Study-county CBGs, acs2019 universe file, with annual offset = R1_27a mean (|diff| < 1e-6)",
  "With-self dataset equal to the saved R1_29d dataset",
  "With-self RRs equal to R1_29d",
  "NH analytic tracts (full range): acs2019 with self / without self",
  "Saved primary NH dataset rows (r1_analytic(\"nh\") equal to the without-self analytic dataset)"),
  value = c(nrow(jm), sum(jm$n_self_keys == 1), sum(cbg_all$numerator == "acs2019"), length(saved),
            nrow(chk_d), NA, nrow(dts$acs2019$without_self)),
  value_text = c(rep(NA, 5), paste(nrow(nh$acs2019$with_self), nrow(nh$acs2019$without_self), sep = " / "), NA))

r1_write_csv(res,    "R1_29_nh_offset_noself_contrasts.csv")
r1_write_csv(tracts, "R1_29_nh_offset_noself_tracts.csv")
r1_write_csv(valid,  "R1_29_nh_offset_noself_validation.csv")
saveRDS(fits[grepl("without_self$", names(fits))], paste0(r1.generated.folder, "R1_29_nh_offset_noself_models.rds"))
print(as.data.frame(valid)); print(as.data.frame(res)); print(as.data.frame(tracts), width = 250)

f3  <- function(x) formatC(x, format = "f", digits = 3)
big <- function(x) format(round(x), big.mark = ",", trim = TRUE)
txt <- c(
  "R1_29e - Primary NH model with the destination CBG removed from the offset",
  paste0("Generated by code_github/revision1/R1_29e_nh_offset_noself.R on ", Sys.Date(), "."),
  "",
  "Offset without self = all home-origin devices minus devices whose home CBG is the destination",
  "(monthly, R1_27a raw DEVICE_HOME_AREAS; annual mean; summed over the tract's 12-month green-space",
  "CBGs). Numerator: acs2019 (2010-geography neighbor sets, R1_29c/d). Tract aggregation,",
  "nh_analytic rule and model (07) unchanged. Full CSI range.",
  "",
  "VALIDATION",
  paste0("- ", valid$check, ": ", ifelse(is.na(valid$value), valid$value_text, big(valid$value))),
  "",
  "TRACT OFFSET (without / with self; self share = 1 - ratio per tract)",
  paste0("- ", tracts$numerator, ", ", tracts$sample, ", ", tracts$city, " (n = ", big(tracts$n_both),
         "): ratio of sums ", f3(tracts$offset_ratio_of_sums), "; self share median ",
         f3(tracts$self_share_median), " (IQR ", f3(tracts$self_share_q25), "-", f3(tracts$self_share_q75),
         ", range ", f3(tracts$self_share_min), "-", f3(tracts$self_share_max), "); Spearman ",
         f3(tracts$spearman_offset)),
  "",
  "CSI Q75 vs Q25 RR (primary NH model)",
  paste0("- ", res$sample, ", ", res$city, ", numerator ", res$numerator, ", offset ", res$offset,
         " (n = ", big(res$n), "): RR ", f3(res$rr), " (", f3(res$ci_low), "-", f3(res$ci_high),
         "), CSI Q25-Q75 ", f3(res$csi_q25), " to ", f3(res$csi_q75), ", CSI edf ",
         formatC(res$edf_csi, format = "f", digits = 2)))
writeLines(txt, paste0(r1.output.folder, "R1_29_nh_offset_noself_results.txt"))
message("Saved: ", r1.output.folder, "R1_29_nh_offset_noself_results.txt")
