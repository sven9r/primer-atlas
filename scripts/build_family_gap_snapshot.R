#!/usr/bin/env Rscript
# Run from the app root with the directory holding the two dated reviews.
# Only this offline builder needs the source tables. Hosted sessions read the
# checked-in aggregate snapshot and never access the review cache.
build_family_gap_snapshot <- function(evidence, destination = "data/pinned/COI/family-review-20261214") {
  sha <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
  input <- function(name, expected) {
    path <- file.path(evidence, name)
    if (!file.exists(path) || !identical(sha(path), expected))
      stop("Expected the pinned review file ", name)
    read.csv(path, stringsAsFactors = FALSE, na.strings = character(), fileEncoding = "UTF-8")
  }
  archive_hash <- "15c1f980db50674bacd53ccccfaed9a9476c6509c59342351f177a2a09c63f53"
  review_hash <- "192a4c98e394331142300dae382f67ba8afb4b2de37b1706f583ff6a42f912dc"
  x <- input("family-geography-20261214/family-geography.csv", archive_hash)
  y <- input("coverage-20261214/families.csv", review_hash)
  keys <- c("group", "order", "family", "family_taxid")
  stopifnot(nrow(x) == 2230L, nrow(y) == nrow(x),
            !anyDuplicated(x$family_taxid), !anyDuplicated(y$family_taxid))
  y <- y[match(x$family_taxid, y$family_taxid), ]
  for (key in keys) stopifnot(identical(x[[key]], y[[key]]))
  stopifnot(all(x$verified == y$before), all(y$after >= y$before),
            sum(x$verified) == 11711L, sum(y$after - y$before) == 245L,
            all(x$queried >= x$matched), all(x$matched >= x$matched_with_origin),
            all(x$matched_with_origin >= x$matched_with_coordinates),
            all(x$matched_with_coordinates >= x$matched_distinct_pairs))
  # Explicit projection. The original origin labels are countries, territories
  # and ocean names. Never export private coordinates or additional source fields.
  public <- x[c(keys, "verified", "with_origin", "with_coordinates", "distinct_pairs",
                "origin_labels", "matched", "matched_with_origin", "matched_with_coordinates",
                "matched_distinct_pairs", "matched_labels")]
  public$proposed <- y$after - y$before
  dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(destination, "families.csv")
  # Freeze UTF-8 bytes and line endings independently of the host locale.
  lines <- capture.output(write.csv(public, row.names = FALSE, na = ""))
  writeBin(charToRaw(paste0(paste(enc2utf8(lines), collapse = "\n"), "\n")), path)
  metadata <- list(
    schema = 1L, review_date = "2026-12-14",
    inventory = "coi-family-v1-8bff9461e4501607", origins = "20261119-coi-family-inventory-qa",
    rows = nrow(public), sha256 = sha(path),
    inputs = list(family_geography_sha256 = archive_hash, family_assignment_review_sha256 = review_hash),
    references = list(
      taxonomy = "https://www.ncbi.nlm.nih.gov/taxonomy",
      specimen_origins = "https://www.ncbi.nlm.nih.gov/genbank/",
      archive_metadata = "https://www.ebi.ac.uk/ena/portal/api/",
      gurten_supplement_5 = "https://doi.org/10.3897/mbmg.10.183708.suppl5",
      gurten_supplement_8 = "https://doi.org/10.3897/mbmg.10.183708.suppl8"
    ),
    scope = "Fixed November COI inventory. Verified counts cover assigned records only. Proposed family assignments and metadata-matched archive candidates remain outside those counts.",
    geography = "All origins within each family. Labels identify reported countries, territories or oceans. Point counts represent distinct reported pairs of coordinates."
  )
  jsonlite::write_json(metadata, file.path(destination, "manifest.json"), auto_unbox = TRUE, pretty = TRUE)
  invisible(metadata)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) stop("Usage: Rscript scripts/build_family_gap_snapshot.R <evidence-directory>")
  snapshot <- build_family_gap_snapshot(args[[1L]])
  message("Saved ", snapshot$rows, " families with SHA-256 ", snapshot$sha256)
}
