#!/usr/bin/env Rscript

atlas_connect_files <- function() {
  roots <- c(
    "app.R", "renv.lock", "R", "www", "data/catalog", "data/pinned", "data/coi_geography",
    "data/releases/COI/latest.json", "data/releases/ITS_FUNGAL/latest.json",
    "data/reference/coi_reference_NC_001322.1.fasta",
    "data/reference/its_fungal_reference_FN812768.2.fasta",
    "data/primers.csv", "data/citations.csv", "data/primer_target_claims.csv",
    "data/derived/pair_geometry.csv", "data/derived/marker_pair_geometry.csv",
    "data/derived/primer_bindings.csv", "data/derived/folmer_region.csv",
    "data/derived/order_pair_summary.csv",
    "data/derived/beeprime_reference_manifest.csv",
    "data/derived/claimed_primer_overall_summary.csv",
    "data/derived/claimed_primer_order_summary.csv",
    "data/derived/claimed_primer_phylogeny_group_summary.csv",
    "data/derived/beeprime_bee_family_summary.csv",
    "data/derived/beeprime_bee_subfamily_summary.csv",
    "data/derived/beeprime_bee_genus_summary.csv",
    "data/derived/beeprime_hymenoptera_family_summary.csv",
    "data/derived/beeprime_hymenoptera_lineage_summary.csv",
    "data/derived/beeprime_hymenoptera_centroid_scores.csv",
    "data/derived/beeprime_empirical_validation.csv",
    "data/derived/beeprime_empirical_genus_summary.csv",
    "data/derived/targeted_zbj_overall_summary.csv",
    "data/derived/targeted_zbj_family_summary.csv",
    "data/derived/targeted_zbj_genus_summary.csv",
    "data/derived/targeted_zbj_subfamily_summary.csv",
    "data/derived/targeted_zbj_study_group_summary.csv",
    "data/derived/targeted_zbj_sequence_scores.csv.gz",
    "data/external/targeted_zbj/targeted_complete_cox1_manifest.csv",
    "data/primerminer/aligned_reference"
  )
  # Use the checkout's file list so local build logs and caches cannot enter
  # the bundle. Hash the working files so pending edits are included.
  paths <- system2("git", c("ls-files", "--cached", "--", shQuote(roots)), stdout = TRUE)
  if (!length(paths) || !is.null(attr(paths, "status"))) stop("Could not list tracked Connect files")
  covered <- vapply(roots, function(root) any(paths == root | startsWith(paths, paste0(root, "/"))), logical(1))
  missing <- c(roots[!covered], paths[!file.exists(paths)])
  if (length(missing)) stop("Missing Connect file(s): ", paste(missing, collapse = ", "))
  paths
}

write_atlas_connect_manifest <- function() {
  .libPaths(c(file.path(getwd(), ".Rlib"), .libPaths()))
  paths <- atlas_connect_files()
  bytes <- sum(file.info(paths)$size)
  if (bytes >= 100 * 1024^2) stop("Connect bundle is too large: ", round(bytes / 1024^2, 1), " MiB")

  rsconnect::writeManifest(appDir = ".", appFiles = paths, python = NULL, quarto = FALSE)
  manifest <- jsonlite::read_json("manifest.json", simplifyVector = FALSE)

  # Keep monthly build dependencies in renv.lock. The app uses the bundled
  # PrimerMiner evaluator and tables, and does not read Excel workbooks.
  manifest$packages$readxl <- NULL
  manifest$packages$PrimerMiner <- NULL
  jsonlite::write_json(manifest, "manifest.json", pretty = TRUE, auto_unbox = TRUE, null = "null")
  message("Connect manifest contains ", length(paths), " files / ", round(bytes / 1024^2, 1), " MiB.")
}

if (sys.nframe() == 0L) write_atlas_connect_manifest()
