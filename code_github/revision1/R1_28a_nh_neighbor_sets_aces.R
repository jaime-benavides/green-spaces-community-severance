# R1_28a_nh_neighbor_sets_aces.R
# Purpose: Read-only, run on ACES. Rebuilds the 0.5-mile neighbor set N(d) of every
#          NYC (5 boroughs) and LA County destination CBG with the rule of
#          dewey_dta_walking/scripts/derive_neighbor_home_device_metrics.R
#          (reference CBG polygons intersecting the 0.5-mile buffer of the destination
#          polygon, EPSG 5070, destination removed). Primary destinations use the
#          primary reference; the supplementary CBGs (filter reference) use the
#          supplementary reference, as in the two upstream runs.
#          mode "pairs":      one row per destination-origin pair of N(d).
#          mode "numerators": one row per destination CBG-month, raw file and reference,
#                             with the neighbor numerator recomputed from raw
#                             DEVICE_HOME_AREAS using the rebuilt N(d) (validation).
#          mode "origin_keys": one row per distinct home-origin GEOID listed in
#                             DEVICE_HOME_AREAS of the study destinations (all months),
#                             with its summed device count and number of rows (vintage check).
#          Writes nothing on ACES; prints a CSV to stdout.
# Run (from the repo root, local machine):
#   ssh aces 'srun -p cpu -N 1 -n 1 -t 02:00:00 -c 1 --mem=32G \
#     /scratch/user/<user>/.conda/envs/BNER_env/bin/Rscript - pairs' \
#     < code_github/revision1/R1_28a_nh_neighbor_sets_aces.R \
#     > data/generated/revision1/R1_28_nh_neighbor_pairs.csv
#   ssh aces 'srun -p cpu -N 1 -n 1 -t 02:00:00 -c 1 --mem=32G \
#     /scratch/user/<user>/.conda/envs/BNER_env/bin/Rscript - numerators' \
#     < code_github/revision1/R1_28a_nh_neighbor_sets_aces.R \
#     > data/generated/revision1/R1_28_nh_numerator_rebuilt_cbg_month.csv
#   ssh aces 'srun -p cpu -N 1 -n 1 -t 02:00:00 -c 1 --mem=32G \
#     /scratch/user/<user>/.conda/envs/BNER_env/bin/Rscript - origin_keys' \
#     < code_github/revision1/R1_28a_nh_neighbor_sets_aces.R \
#     > data/generated/revision1/R1_28_nh_origin_keys.csv

suppressPackageStartupMessages({ library(arrow); library(jsonlite); library(sf) })

mode <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(mode %in% c("pairs", "numerators", "origin_keys"))

root     <- "/scratch/user/<user>/dewey_dta_walking"
raw_root <- file.path(root, "data/raw")
ref_primary <- file.path(root, "data/reference/dewey_barrier_geoid_reference.rds")
ref_supp    <- file.path(root, "data/reference/dewey_barrier_geoid_reference_supplementary.rds")
filter_supp <- file.path(root, "data/reference/dewey_supplementary_filter_reference.rds")
prefixes <- c("36005", "36047", "36061", "36081", "36085", "06037")

normalize_geoid <- function(x) gsub("[^0-9]", "", as.character(x))
parse_home_areas <- function(x) {   # verbatim logic of the upstream parser
  if (length(x) == 0 || is.na(x) || !nzchar(trimws(x))) return(setNames(numeric(0), character(0)))
  parsed <- tryCatch(jsonlite::fromJSON(x), error = function(e) NULL)
  if (is.null(parsed) || length(parsed) == 0) return(setNames(numeric(0), character(0)))
  vals <- unlist(parsed, use.names = TRUE)
  vals <- suppressWarnings(as.numeric(vals))
  names(vals) <- normalize_geoid(names(unlist(parsed, use.names = TRUE)))
  vals[!is.na(vals) & nzchar(names(vals))]
}

# Reference preparation as upstream: normalize, drop empty/duplicated GEOIDs, project.
prep_ref <- function(path) {
  r <- sf::st_as_sf(readRDS(path))
  r$GEOID_REF <- normalize_geoid(r$GEOID_REF)
  r <- r[nzchar(r$GEOID_REF), , drop = FALSE]
  r <- r[!duplicated(r$GEOID_REF), , drop = FALSE]
  if (sf::st_is_longlat(r)) r <- sf::st_transform(r, 5070)
  r
}
buffer_m <- as.numeric(units::set_units(units::set_units(0.5, "miles"), "m"))

# N(d): reference polygons intersecting the destination buffer, minus the destination.
neighbor_sets <- function(ref, dest) {
  d <- ref[match(dest, ref$GEOID_REF), , drop = FALSE]
  hits <- sf::st_intersects(sf::st_buffer(d, dist = buffer_m), ref)
  setNames(lapply(seq_along(dest), function(i) setdiff(ref$GEOID_REF[hits[[i]]], dest[[i]])), dest)
}

rp <- prep_ref(ref_primary)
rs <- prep_ref(ref_supp)
supp_ids <- normalize_geoid(readRDS(filter_supp)$GEOID_REF)
dest_p <- rp$GEOID_REF[substr(rp$GEOID_REF, 1, 5) %in% prefixes]
dest_s <- supp_ids[substr(supp_ids, 1, 5) %in% prefixes]
stopifnot(!any(dest_s %in% rp$GEOID_REF), all(dest_s %in% rs$GEOID_REF))
nb <- list(primary = neighbor_sets(rp, dest_p), supplementary = neighbor_sets(rs, dest_s))

if (mode == "pairs") {
  out <- do.call(rbind, lapply(names(nb), function(r) {
    s <- nb[[r]]
    data.frame(AREA = rep(names(s), lengths(s)), ref = r, ORIGIN = unlist(s, use.names = FALSE),
               stringsAsFactors = FALSE)
  }))
  write.csv(out, stdout(), row.names = FALSE)
  quit(save = "no")
}

# modes "numerators" and "origin_keys": same monthly raw folders (recursive) as the upstream monthly build
nb_all <- c(nb$primary, nb$supplementary)
ref_of <- c(setNames(rep("primary", length(nb$primary)), names(nb$primary)),
            setNames(rep("supplementary", length(nb$supplementary)), names(nb$supplementary)))
out <- list()
for (m in sprintf("%02d", 1:12)) {
  dir <- file.path(raw_root, paste0("Neighborhood-Patterns-Plus-2019-", m))
  files <- list.files(dir, pattern = "\\.parquet$", recursive = TRUE, full.names = TRUE)
  files <- sort(files[!startsWith(basename(files), "._")])
  stopifnot(length(files) > 0)
  for (f in files) {
    df <- arrow::read_parquet(f, as_data_frame = TRUE)
    area_col <- if ("AREA" %in% names(df)) "AREA" else "area"
    area <- normalize_geoid(df[[area_col]])
    keep <- area %in% names(nb_all)
    if (!any(keep)) next
    area <- area[keep]; dha <- df$DEVICE_HOME_AREAS[keep]
    if (mode == "origin_keys") {
      o <- unlist(lapply(dha, parse_home_areas))   # aggregated per file to bound memory
      out[[length(out) + 1]] <- rowsum(cbind(device_count = unname(o), n_rows = 1), names(o))
      next
    }
    res <- t(vapply(seq_along(area), function(i) {
      o <- parse_home_areas(dha[[i]]); k <- names(o) %in% nb_all[[area[[i]]]]
      c(total_parsed = sum(o), neighbor_count_rebuilt = sum(o[k]), n_neighbor_origins = sum(k))
    }, numeric(3)))
    out[[length(out) + 1]] <- data.frame(AREA = area, MONTH = as.integer(m), source_file = basename(f),
      ref = unname(ref_of[area]), res, stringsAsFactors = FALSE)
  }
}
out <- do.call(rbind, out)
if (mode == "origin_keys") {
  out <- rowsum(out, rownames(out))
  out <- data.frame(ORIGIN = rownames(out), out, row.names = NULL, stringsAsFactors = FALSE)
}
write.csv(out, stdout(), row.names = FALSE)
