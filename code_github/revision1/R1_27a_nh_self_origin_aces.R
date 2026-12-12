# R1_27a_nh_self_origin_aces.R
# Purpose: Read-only check, run on ACES where the raw 2019 Advan Neighborhood
#          Patterns Plus parquet files are stored. For every NYC (5 boroughs) and
#          LA County destination CBG-month, reports whether the destination's own
#          GEOID appears as a home origin in DEVICE_HOME_AREAS, its device count,
#          and the parsed total of all home-origin counts. The parser is the one in
#          dewey_dta_walking/scripts/derive_neighbor_home_device_metrics.R. Reads
#          the same monthly raw folders (recursive) as the upstream monthly build.
#          Writes nothing on ACES; prints a CSV to stdout.
# Run (from the repo root, local machine):
#   ssh aces 'srun -p cpu -N 1 -n 1 -t 02:00:00 -c 1 --mem=32G \
#     /scratch/user/<user>/.conda/envs/BNER_env/bin/Rscript -' \
#     < code_github/revision1/R1_27a_nh_self_origin_aces.R \
#     > data/generated/revision1/R1_27_nh_self_origin_cbg_month.csv

suppressPackageStartupMessages({ library(arrow); library(jsonlite) })

raw_root <- "/scratch/user/<user>/dewey_dta_walking/data/raw"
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

out <- list()
for (m in sprintf("%02d", 1:12)) {
  dir <- file.path(raw_root, paste0("Neighborhood-Patterns-Plus-2019-", m))
  files <- list.files(dir, pattern = "\\.parquet$", recursive = TRUE, full.names = TRUE)
  files <- sort(files[!startsWith(basename(files), "._")])
  stopifnot(length(files) > 0)
  for (f in files) {
    df <- arrow::read_parquet(f, as_data_frame = TRUE)
    area_col <- if ("AREA" %in% names(df)) "AREA" else "area"
    stopifnot(area_col %in% names(df), all(c("DEVICE_COUNTS", "DEVICE_HOME_AREAS") %in% names(df)))
    area <- normalize_geoid(df[[area_col]])
    keep <- substr(area, 1, 5) %in% prefixes
    if (!any(keep)) next
    area <- area[keep]; dha <- df$DEVICE_HOME_AREAS[keep]; dc <- as.numeric(df$DEVICE_COUNTS[keep])
    res <- lapply(seq_along(area), function(i) {
      o <- parse_home_areas(dha[[i]])
      s <- o[names(o) == area[[i]]]
      c(n_origins = length(o), total_parsed = sum(o), self_present = as.numeric(length(s) > 0),
        self_count = sum(s), n_self_keys = length(s))
    })
    res <- do.call(rbind, res)
    out[[length(out) + 1]] <- data.frame(AREA = area, MONTH = as.integer(m), source_file = basename(f),
      DEVICE_COUNTS = dc, res, stringsAsFactors = FALSE)
  }
}
out <- do.call(rbind, out)
write.csv(out, stdout(), row.names = FALSE)
