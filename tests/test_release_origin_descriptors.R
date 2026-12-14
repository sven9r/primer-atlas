#!/usr/bin/env Rscript
# Offline metadata only. Exercise separate cache paths for the two files.
.libPaths(c(file.path(getwd(), ".Rlib"), .libPaths()))
source("R/data_layer.R")
source("R/coi_reference.R")

version <- "20261119-coi-family-inventory-qa"
preview <- file.path("data/coi_geography", version)
proof <- jsonlite::read_json(file.path(preview, "manifest.json"))
identities <- read.csv(file.path(preview, proof$geography$path), na.strings = "")[
  rev(seq_len(proof$geography$rows)), c("accession", "target_group")]
fixture <- tempfile("origin-release-")
dir.create(fixture)
on.exit(unlink(fixture, recursive = TRUE), add = TRUE)
prefix <- file.path("data/releases/COI", version, "coi_geography")
dir.create(file.path(fixture, prefix), recursive = TRUE)
descriptor <- function(name) {
  path <- file.path(prefix, name)
  source <- file.path(preview, name)
  stopifnot(file.copy(source, file.path(fixture, path)))
  list(local_path = path, url = paste0("https://fixture.invalid/", path),
       bytes = file.size(source), sha256 = atlas_sha256(source))
}
artifacts <- list(coi_geography_manifest = descriptor("manifest.json"),
                  coi_geography = descriptor("geography.csv.gz"))
artifacts$coi_geography$rows <- nrow(identities)
load_origins <- function(a, ledger = proof$ledger_sha256, root = fixture) {
  .coi_reference_read_geography(root, version, proof$records_sha256, identities, a, ledger)
}
fails <- function(expr) inherits(tryCatch(expr, error = identity), "error")

# Without descriptors the original reader still handles legacy previews.
legacy <- load_origins(list(), root = getwd())
stopifnot(is.null(load_origins(list())), identical(legacy$accession, identities$accession),
          identical(load_origins(artifacts), legacy))

# The fake cache must see exactly two requested URLs. Neither file is available
# under the requested immutable release path in the working directory.
calls <- character()
atlas_cached_artifact <- function(url, sha256) {
  calls <<- c(calls, url)
  descriptor <- artifacts[[match(url, vapply(artifacts, function(x) x$url, character(1)))]]
  stopifnot(identical(sha256, descriptor$sha256))
  cache <- file.path(fixture, sha256)
  dir.create(cache, showWarnings = FALSE)
  path <- file.path(cache, basename(descriptor$local_path))
  if (!file.exists(path)) stopifnot(file.copy(file.path(fixture, descriptor$local_path), path))
  path
}
remote <- lapply(artifacts, function(x) { x$local_path <- NULL; x })
stopifnot(identical(load_origins(remote, root = getwd()), legacy),
          identical(calls, unname(vapply(remote, function(x) x$url, character(1)))))

# A valid local preview cannot rescue partial, stale or damaged descriptors.
stopifnot(fails(load_origins(remote[1], root = getwd())),
          fails(load_origins(remote[2], root = getwd())),
          fails(load_origins(remote, ledger = NULL, root = getwd())),
          fails(load_origins(remote, ledger = strrep("a", 64), root = getwd())))
for (field in c("rows", "bytes", "sha256")) {
  broken <- remote
  broken$coi_geography[[field]] <- if (field == "sha256") strrep("b", 64) else 1L
  stopifnot(fails(load_origins(broken, root = getwd())))
}
for (entry in rev(remote)) {
  path <- file.path(fixture, entry$sha256, basename(entry$url))
  writeLines("damaged", path)
  stopifnot(fails(load_origins(remote, root = getwd())))
}
message("COI release origin descriptors, cached reads, legacy fallback and failure cases passed.")
