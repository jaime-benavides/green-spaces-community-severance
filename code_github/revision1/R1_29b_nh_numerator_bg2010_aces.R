# R1_29b_nh_numerator_bg2010_aces.R
# Purpose: Read-only, run on ACES. Recomputes the monthly NH numerator of every
#          destination CBG (AREA) in the five NYC boroughs and LA County from raw
#          DEVICE_HOME_AREAS with the neighbor sets N(d) of R1_29a (upstream geometry
#          chain; acs2019 = 2010 geography, acs2023 = upstream control), with the
#          parser and matching rule of
#          dewey_dta_walking/scripts/derive_neighbor_home_device_metrics.R.
#          One row per destination CBG-month and raw file: DEVICE_COUNTS row total,
#          parsed home-origin total, and per polygon kind the neighbor count and number
#          of neighbor origins (has_nd_* = destination has an N(d)).
#          Writes nothing in the dewey_dta_walking tree; prints a CSV to stdout.
# Run (from the repo root, local machine; the pairs file is copied once to ACES scratch):
#   ssh aces 'mkdir -p /scratch/user/<user>/r1_29_transfer'
#   scp data/generated/revision1/R1_29_nh_neighbor_pairs_acs.csv \
#     aces:/scratch/user/<user>/r1_29_transfer/
#   ssh aces 'srun -p cpu -N 1 -n 1 -t 04:00:00 -c 1 --mem=32G \
#     /scratch/user/<user>/.conda/envs/BNER_env/bin/Rscript -' \
#     < code_github/revision1/R1_29b_nh_numerator_bg2010_aces.R \
#     > data/generated/revision1/R1_29_nh_numerator_acs_cbg_month.csv

suppressPackageStartupMessages({ library(arrow); library(jsonlite) })

raw_root   <- "/scratch/user/<user>/dewey_dta_walking/data/raw"
pairs_path <- "/scratch/user/<user>/r1_29_transfer/R1_29_nh_neighbor_pairs_acs.csv"
prefixes   <- c("36005", "36047", "36061", "36081", "36085", "06037")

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

pairs <- read.csv(pairs_path, colClasses = "character")
stopifnot(identical(names(pairs), c("geom", "AREA", "ORIGIN")), all(nchar(pairs$AREA) == 12),
          setequal(unique(pairs$geom), c("acs2023", "acs2019")))
nb <- lapply(split(pairs, pairs$geom), function(p) split(p$ORIGIN, p$AREA))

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
    keep <- substr(area, 1, 5) %in% prefixes
    if (!any(keep)) next
    area <- area[keep]; dha <- df$DEVICE_HOME_AREAS[keep]; dc <- as.numeric(df$DEVICE_COUNTS[keep])
    res <- t(vapply(seq_along(area), function(i) {
      o <- parse_home_areas(dha[[i]])
      r <- unlist(lapply(c("acs2023", "acs2019"), function(g) {
        n_d <- nb[[g]][[area[[i]]]]
        k <- if (is.null(n_d)) logical(length(o)) else names(o) %in% n_d
        setNames(c(sum(o[k]), sum(k), as.numeric(!is.null(n_d))),
                 paste0(c("neighbor_count_", "n_neighbor_origins_", "has_nd_"), g))
      }))
      c(total_parsed = sum(o), r)
    }, numeric(7)))
    out[[length(out) + 1]] <- data.frame(AREA = area, MONTH = as.integer(m), source_file = basename(f),
      device_counts_row = dc, res, stringsAsFactors = FALSE)
  }
}
write.csv(do.call(rbind, out), stdout(), row.names = FALSE)
