#!/usr/bin/env Rscript
.libPaths(c(file.path(getwd(), ".Rlib"), .libPaths()))
source("R/data_layer.R")
source("R/coi_reference.R")
source("R/coi_reference_family_inventory.R")

fixture <- tempfile("coi-family-inventory-runtime-")
dir.create(fixture)
on.exit(unlink(fixture, recursive = TRUE), add = TRUE)
artifact <- function(path, rows = NULL) {
  list(local_path = path, sha256 = atlas_sha256(path), rows = rows)
}
csv_artifact <- function(rows, name) {
  path <- file.path(fixture, paste0(name, ".csv"))
  write.csv(rows, path, row.names = FALSE)
  artifact(path, nrow(rows))
}
families <- data.frame(
  display_group = c(rep("Diptera", 3), "Acari"),
  order = c(rep("Diptera", 3), "Ixodida"),
  order_taxid = c(rep("7147", 3), "6935"),
  family = c("Culicidae", "Athericidae", "Deuterophlebiidae", "Ixodidae"),
  family_taxid = c("7157", "220120", "128274", "6939"),
  disposition = "included",
  coverage_status = c("sparse", "zero_verified", "zero_verified", "sparse"),
  retained_records = c(1L, 1L, 0L, 1L),
  verified_records = c(1L, 0L, 0L, 1L)
)
groups <- data.frame(display_group = c("Diptera", "Acari"), retained_records = c(2L, 1L),
  verified_records = c(1L, 1L), included_families = c(3L, 1L), unassigned_records = c(0L, 0L))
panel_sha <- strrep("a", 64)
artifacts <- list(coi_family_inventory_groups = csv_artifact(groups, "groups"),
  coi_family_inventory_families = csv_artifact(families, "families"))
metadata_path <- file.path(fixture, "manifest.json")
jsonlite::write_json(list(inventory_id = "inventory-fixture", source_id = "ncbi-fixture",
  panel_run_manifest_sha256 = panel_sha, retained_count = 3L, verified_marker_count = 2L,
  artifacts = list("groups.csv" = list(sha256 = artifacts$coi_family_inventory_groups$sha256),
    "families.csv" = list(sha256 = artifacts$coi_family_inventory_families$sha256))),
  metadata_path, auto_unbox = TRUE)
artifacts$coi_family_inventory_manifest <- artifact(metadata_path)

reference <- list(alignment_mode = "full", n_references = 3L, n_verified_marker = 2L,
  counts = c(Diptera = 2L, Acari = 1L),
  taxonomy = data.frame(accession = "EXAMPLE.1", family = "Historical family"),
  state = list(manifest = list(artifacts = artifacts,
    coi_retained_state = list(artifacts = list(panel_run_manifest = list(sha256 = panel_sha))),
    coi_family_inventory = list(schema_version = "1.0.0", inventory_id = "inventory-fixture",
      source_id = "ncbi-fixture", panel_run_manifest_sha256 = panel_sha,
      coverage = list(manifest = "coi_family_inventory_manifest", groups = "coi_family_inventory_groups",
        families = "coi_family_inventory_families")))))

inventory <- coi_reference_family_inventory(reference)
display <- coi_reference_family_inventory_display(inventory$families)
stopifnot(
  nrow(display) == 4L,
  identical(display$Coverage, c("Sparse marker-verified representation",
    "No marker-verified assignments", "No retained assignments", "Sparse marker-verified representation")),
  identical(reference$taxonomy$family, "Historical family")
)
bad_panel <- reference
bad_panel$state$manifest$coi_retained_state$artifacts$panel_run_manifest$sha256 <- strrep("0", 64)
error <- tryCatch(coi_reference_family_inventory(bad_panel), error = identity)
stopifnot(inherits(error, "error"), grepl("active COI cohort", conditionMessage(error)))
legacy <- reference
legacy$state$manifest$coi_family_inventory <- NULL
stopifnot(is.null(coi_reference_family_inventory(legacy)))

group <- shiny::reactiveVal("Diptera")
active <- shiny::reactiveVal(TRUE)
shiny::testServer(coiReferenceFamilyInventoryServer,
  args = list(reference = function() reference, target_group = group, active = active), {
    stopifnot(nrow(selected_group()$families) == 3L,
      grepl("Diptera", output$detail$html), grepl("1 with no retained assignments", output$detail$html))
    group("Acari")
    session$flushReact()
    stopifnot(nrow(selected_group()$families) == 1L, grepl("Acari", output$detail$html))
    active(FALSE)
    session$flushReact()
    stopifnot(inherits(tryCatch(selected_group(), error = identity), "shiny.silent.error"))
  })

writeLines("corrupt", artifacts$coi_family_inventory_families$local_path)
error <- tryCatch(coi_reference_family_inventory(reference), error = identity)
stopifnot(inherits(error, "error"), grepl("checksum", conditionMessage(error)))
message("COI Reference Family Inventory runtime and display checks passed.")
