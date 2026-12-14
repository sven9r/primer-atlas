#!/usr/bin/env Rscript
# Run from the project root with the checkout containing the full November
# reference as the only argument. No private corrections or downloads are used.
.libPaths(c(".Rlib", .libPaths()))
source("R/data_layer.R")
source("R/coi_reference.R")
source("R/aquatic_regions.R")

build_aquatic_snapshot <- function(root) {
  if (!file.exists(file.path(root, "data/releases/COI", aquatic_release, "manifest.json")))
    stop("The full, frozen November release is required")
  # Validate the original cohort, taxonomy, geography and habitat catalog before
  # writing only the public fields needed to identify and classify specimens.
  rows <- aquatic_load(root)$rows[.aquatic_taxonomy_columns]
  csv <- readr::format_csv(rows, na = "", eol = "\n")
  folder <- dirname(aquatic_snapshot_path)
  if (!dir.exists(folder)) dir.create(folder, recursive = TRUE)
  tmp <- tempfile("aquatic-", tmpdir = folder, fileext = ".csv.gz")
  on.exit(unlink(tmp))
  con <- gzfile(tmp, "wb", compression = 9)
  tryCatch(writeBin(charToRaw(csv), con), finally = close(con))
  stopifnot(identical(.aquatic_read_snapshot(tmp), rows))
  if (!file.rename(tmp, aquatic_snapshot_path)) stop("Could not install verified aquatic snapshot")
  message(nrow(rows), " public metadata rows in ", aquatic_snapshot_path)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript --vanilla scripts/build_aquatic_snapshot.R SOURCE_ROOT")
build_aquatic_snapshot(normalizePath(args[[1]], mustWork = TRUE))
