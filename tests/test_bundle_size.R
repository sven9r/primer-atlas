#!/usr/bin/env Rscript

source("scripts/write_connect_manifest.R")
files <- atlas_connect_files()
bytes <- sum(file.info(files)$size)
stopifnot(bytes < 100 * 1024^2)

manifest <- jsonlite::read_json("manifest.json", simplifyVector = FALSE)
manifest_files <- names(manifest$files)
missing <- setdiff(files, manifest_files)
extra <- setdiff(manifest_files, files)
if (length(missing) || length(extra)) {
  stop("Connect manifest file list differs from the checkout.",
       "\nMissing: ", paste(missing, collapse = ", "),
       "\nExtra: ", paste(extra, collapse = ", "))
}
checksums <- tools::md5sum(manifest_files)
expected <- vapply(manifest$files, function(file) file$checksum, character(1))
stale <- names(checksums)[is.na(checksums) | checksums != expected]
if (length(stale)) stop("Stale Connect checksums: ", paste(stale, collapse = ", "))

runtime_packages <- c(
  "shiny", "bslib", "readr", "dplyr", "stringr", "DT",
  "httr2", "jsonlite", "digest", "nanoparquet", "zip"
)
stopifnot(
  all(runtime_packages %in% names(manifest$packages)),
  !"readxl" %in% names(manifest$packages),
  !"PrimerMiner" %in% names(manifest$packages)
)
required_files <- c(
  "app.R", "R/coi_reference.R", "R/coi_refresh.R", "data/catalog/primer_pair_organisms.csv",
  "R/coi_heatmap_export.R", "R/custom_check_receipt.R", "R/beeprime_empirical_ui.R",
  "www/primer-direct-exports.js",
  "R/specimen_snapshot.R", "R/atlas_family_gaps.R", "R/aquatic_regions.R",
  "data/catalog/gbif_species_links_20261214.csv",
  "data/pinned/COI/aquatic-20261214/taxonomy.csv.gz",
  "data/pinned/COI/family-review-20261214/families.csv",
  "data/pinned/COI/family-review-20261214/manifest.json",
  "R/fungal_primer_atlas.R", "R/fungal_builder_ui.R",
  "R/fungal_primer_orientation.R",
  "R/primer_guided_coi.R", "data/catalog/plant_assay_primers.csv",
  "R/reference_origin_map.R", "R/reference_lineage_comparison.R",
  "R/reference_region_selection.R", "R/regional_coi_pilot_ui.R",
  "R/primer_thermal.R", "R/primer_alignment_snapshot.R",
  file.path("data/pinned/COI/regional-pilots/2026-11-20-madagascar-finland",
    c("manifest.json", "family_inventory.csv", "order_summary.csv",
      "paired_order_summary.csv", "paired_family_summary.csv")),
  "data/pinned/PLANT_STARTER/v1/manifest.json", "data/pinned/PLANT_STARTER/v1/templates.fasta",
  "data/catalog/primer_pair_diet_uses.csv", "data/catalog/primer_pair_facets.csv",
  "R/primerminer_runtime.R", "R/primerminer_runtime/evaluate_primer.R",
  "R/primerminer_runtime/Position_v1.csv", "R/primerminer_runtime/Type_v1.csv",
  "R/primerminer_runtime/LICENSE-GPL-3.txt", "R/primerminer_runtime/PROVENANCE.md"
)
stopifnot(all(required_files %in% manifest_files))
stopifnot(!any(grepl("^(evidence|tmp|logs)/|private_origins|/grid[.]csv", manifest_files)))
stopifnot(!any(grepl("its_fungal_pilot|regional_coi_audit", manifest_files)))
message(sprintf("Verified %d Connect checksums across %.1f MiB (<100 MiB).", length(files), bytes / 1024^2))
