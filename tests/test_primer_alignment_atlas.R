#!/usr/bin/env Rscript

source("R/functions.R")
source("R/data_layer.R")
source("R/fungal_explorer.R")
source("R/fungal_versions.R")
source("R/fungal_alignment.R")
source("R/fungal_primer_orientation.R")
source("R/fungal_combination_builder.R")
source("R/fungal_primer_overview.R")
source("R/primer_mixer.R")
source("R/primer_detail_its.R")
source("R/primer_publication_export.R")
source("R/primer_alignment_figure.R")
source("R/primer_alignment_snapshot.R")
source("R/primer_alignment_export.R")
source("R/primer_alignment_atlas.R")

snapshot <- fungal_read_snapshot("v3-c6fa87f256e1", remote = FALSE)
catalog <- fungal_orientation_catalog(snapshot)
reference <- "PZ962702.1"
frozen <- snapshot$catalog
forward <- frozen$catalog_id[frozen$primer_name == "ITS1" & frozen$direction == "forward"]
reverse <- frozen$catalog_id[frozen$primer_name == "ITS2" & frozen$direction == "reverse"]
result <- fungal_combination_builder(snapshot, forward, reverse, accession = reference, catalog = catalog)
pair <- result$selected_pairs
lookup <- read.csv("data/catalog/primer_publication_citations.csv", stringsAsFactors = FALSE)
study <- primer_alignment_atlas_study(snapshot, result, pair$pair_id, reference, lookup)
accessions <- c("FJ430740.1", reference, "PZ528241.1")
context <- primer_alignment_context(study, accessions, 7989L, 9573L)
sites <- context$sites[context$sites$accession == reference, , drop = FALSE]
stopifnot(identical(study$pair$pair_id, pair$pair_id),
  identical(study$method, result$working_snapshot$derived_combination_context$site_rule),
  identical(study$products$status, result$pair_sequences$status),
  identical(context$aligned, substring(snapshot$alignment[accessions], 7989L, 9573L)),
  identical(sites$atlas_status, rep("exact_compatible_site", 2L)),
  identical(sites$start_col, c(7995L, 9548L)),
  all(sites$strand == c(1L, -1L)))

derived <- fungal_orientation_resolve(snapshot, forward, "reverse")
other_forward <- fungal_orientation_resolve(snapshot, reverse, "forward")
result_rc <- fungal_combination_builder(snapshot, other_forward$catalog_id, derived$catalog_id,
  accession = reference, catalog = catalog)
study_rc <- primer_alignment_atlas_study(snapshot, result_rc, result_rc$selected_pairs$pair_id, reference, lookup)
context_rc <- primer_alignment_context(study_rc, reference, 7989L, 9573L)
stopifnot(identical(study_rc$components$sequence, c(other_forward$sequence, derived$sequence)),
  identical(context_rc$sites$start_col, rev(sites$start_col)),
  all(context_rc$sites$strand == c(1L, -1L)),
  all(context_rc$citations$scope[3:4] == "original parent oligo only"))

read_snapshot_html <- function(path) {
  document <- xml2::read_html(path)
  payload <- xml2::xml_find_first(document, '//script[@id="alignment-data" and @type="application/json"]')
  style <- xml2::xml_find_first(document, "/html/head/style")
  stopifnot(!inherits(payload, "xml_missing"),
    grepl("@media print", xml2::xml_text(style), fixed = TRUE),
    length(xml2::xml_find_all(document, '/html/head/meta[@charset="utf-8"]')) == 1L,
    length(xml2::xml_find_all(document, '/html/head/meta[@http-equiv="Content-Security-Policy"]')) == 1L)
  list(document = document, evidence = jsonlite::fromJSON(xml2::xml_text(payload)))
}

write_and_read_snapshot <- function(context) {
  path <- tempfile(fileext = ".html")
  on.exit(unlink(path))
  primer_alignment_write_snapshot(context, path)
  read_snapshot_html(path)
}

# The normal atlas preserves a source-record assembly gap and its provenance
# even when the chosen display window covers only part of the product.
gap_id <- "FJ430740.1"
gap_pair <- snapshot$pairs[snapshot$pairs$pair_id == "FUNGAL_GITS7_LF340", , drop = FALSE]
source_records <- primer_detail_its_source_records(snapshot, snapshot)
source_gaps <- primer_detail_its_source_gaps(snapshot,
  data.frame(template_id = gap_id, sequence = snapshot$sequences[[gap_id]], version = snapshot$manifest$id),
  source_records)
gap_result <- fungal_combination_builder(snapshot,
  frozen$catalog_id[match(gap_pair$forward_primer, frozen$primer_name)],
  frozen$catalog_id[match(gap_pair$reverse_primer, frozen$primer_name)],
  gap_id, accessions = gap_id, source_gaps = source_gaps)
gap_study <- primer_alignment_atlas_study(snapshot, gap_result, gap_pair$pair_id, gap_id, lookup)
gap_start <- gap_study$source$index$maps[[gap_id]][2403L]
gap_context <- primer_alignment_context(gap_study, gap_id, gap_start - 2L, gap_start + 10L)
gap_html <- write_and_read_snapshot(gap_context)
gap_product <- gap_html$evidence$products
stopifnot(gap_product$amplicon_bp == 677L, is.na(gap_product$physical_length_bp),
  gap_product$length_status == "unknown_source_gap", gap_product$source_gap_intervals == "2403..2502",
  gap_product$source_gap_sha256 %in% source_gaps$source_sha256,
  grepl("2403..2502", xml2::xml_text(xml2::xml_find_first(gap_html$document, '//table[@id="product-table"]')),
    fixed = TRUE),
  grepl("N", gap_html$evidence$aligned[[gap_id]], fixed = TRUE))

derived_html <- write_and_read_snapshot(context_rc)
stopifnot(identical(derived_html$evidence$components$primer_name, c(other_forward$primer_name, derived$primer_name)),
  identical(derived_html$evidence$components$parent_catalog_id, c(reverse, forward)),
  identical(derived_html$evidence$components$parent_sequence, c(other_forward$parent_sequence, derived$parent_sequence)),
  all(derived_html$evidence$citations$scope[3:4] == "original parent oligo only"),
  all(grepl("10.1016/b978-0-12-372180-8.50042-1", derived_html$evidence$citations$url[3:4], fixed = TRUE)))

# A user label remains literal both in the snapshot and its JSON payload.
custom_name <- "My forward </script><img src=x>"
custom <- primer_mixer_custom(custom_name, sites$binding_sequence_primer_oriented[1L], "forward", "ITS_FUNGAL")
mixer_catalog <- primer_mixer_catalog(".", snapshot$catalog)
mixer_catalog <- .primer_mixer_bind(list(mixer_catalog, custom))
mixer_reverse <- mixer_catalog$primer_id[mixer_catalog$marker_id == "ITS_FUNGAL" &
  mixer_catalog$primer_name == "ITS2" & mixer_catalog$direction == "reverse"]
custom_result <- primer_mixer_build(mixer_catalog, custom$primer_id, mixer_reverse, study$templates,
  "ITS_FUNGAL")
custom_study <- primer_alignment_mixer_study(study$source, custom_result,
  custom_result$pairs$pair_id, reference, lookup)
custom_context <- primer_alignment_context(custom_study, reference, 7995L, 7995L)
custom_html <- write_and_read_snapshot(custom_context)
stopifnot(identical(custom_html$evidence$columns, 7995L),
  identical(custom_html$evidence$reference_bp, 1775L),
  custom_html$evidence$components$primer_name[1L] == custom_name,
  custom_html$evidence$components$catalog_origin[1L] == "custom_session_input",
  !length(xml2::xml_find_all(custom_html$document, "//img")),
  grepl(custom_name, xml2::xml_text(xml2::xml_find_first(custom_html$document,
    '//table[@id="oligo-table"]')), fixed = TRUE))

result$version_id <- "different"
stopifnot(inherits(tryCatch(primer_alignment_atlas_study(snapshot, result, pair$pair_id, reference),
  error = identity), "error"))

study_value <- shiny::reactiveVal(study)
shiny::testServer(primerAlignmentExportServer, args = list(study = study_value), {
  session$flushReact()
  key <- controls_key()
  renders <- 0L
  watch <- shiny::observe({
    controls_key()
    renders <<- renders + 1L
  })
  session$flushReact()
  do.call(session$setInputs, setNames(list(accessions, 7989L, 8125L),
    c(field_id("accessions", key), field_id("start", key), field_id("end", key))))
  stopifnot(renders == 1L, identical(names(requested()$aligned), accessions))

  # Reopening Evidence re-evaluates the study without changing the pair.
  refreshed <- study()
  refreshed$handoff_nonce <- 2L
  study_value(refreshed)
  session$flushReact()
  stopifnot(renders == 1L, identical(controls_key(), key),
    identical(names(requested()$aligned), accessions), identical(requested()$columns, 7989:8125),
    grepl(paste(accessions, collapse = " · "), output$link$html, fixed = TRUE))
  stopifnot(grepl("Download alignment snapshot (HTML)", output$link$html, fixed = TRUE))
  archive <- output$download_alignment
  standalone <- output$download_snapshot
  downloaded <- jsonlite::fromJSON(paste(readLines(unz(archive, "alignment.json")), collapse = "\n"))
  stopifnot(identical(downloaded$accessions, accessions), downloaded$alignment$start_column == 7989L,
    downloaded$alignment$end_column == 8125L)
  scratch <- tempfile("snapshot-from-zip-")
  dir.create(scratch)
  archived_html <- utils::unzip(archive, files = "alignment.html", exdir = scratch)
  checksum <- digest::digest(standalone, algo = "sha256", file = TRUE)
  stopifnot(identical(checksum, digest::digest(archived_html, algo = "sha256", file = TRUE)),
    paste(checksum, "alignment.html", sep = "  ") %in% readLines(unz(archive, "SHA256SUMS")))
  unlink(scratch, recursive = TRUE)
  snapshot_html <- read_snapshot_html(standalone)
  embedded <- snapshot_html$evidence
  selected <- requested()
  stopifnot(identical(unlist(embedded$aligned), selected$aligned),
    identical(embedded$columns, 7989:8125),
    identical(embedded$reference_bp, selected$reference_bp), anyNA(embedded$reference_bp),
    identical(embedded$reference_accession, reference),
    identical(embedded$snapshot_id, snapshot$manifest$id),
    identical(embedded$metadata$records$template_version, rep(snapshot$manifest$id, length(accessions))),
    identical(embedded$sites$accession, selected$sites$accession),
    identical(embedded$sites$atlas_status, selected$sites$atlas_status),
    identical(embedded$sites$start, selected$sites$start),
    identical(embedded$sites$start_col, selected$sites$start_col),
    identical(embedded$sites$end_col, selected$sites$end_col),
    identical(embedded$sites$visible_in_window, selected$sites$visible_in_window),
    any(!embedded$sites$visible_in_window), any(is.na(embedded$sites$start_col)))
  rendered_rows <- xml2::xml_find_all(snapshot_html$document, '//tr[@data-accession]')
  rendered_ids <- xml2::xml_attr(rendered_rows, "data-accession")
  rendered_fragments <- xml2::xml_text(xml2::xml_find_all(rendered_rows, './td/div[@class="sequence"]'))
  rendered_alignment <- vapply(accessions, function(id)
    paste0(rendered_fragments[rendered_ids == id], collapse = ""), character(1))
  stopifnot(identical(rendered_ids, rep(accessions, ceiling(length(selected$columns) / 60L))),
    identical(rendered_alignment, selected$aligned))
  for (id in c("oligo-table", "site-table", "product-table", "records-table")) {
    table <- xml2::xml_find_first(snapshot_html$document, paste0('//table[@id="', id, '"]'))
    stopifnot(!inherits(table, "xml_missing"),
      length(xml2::xml_find_all(table, "./caption")) == 1L,
      length(xml2::xml_find_all(table, "./thead/tr/th")) > 1L,
      length(xml2::xml_find_all(table, "./tbody/tr")) > 0L)
  }
  stopifnot(length(xml2::xml_find_all(snapshot_html$document,
    '//script[@src] | //link[@href] | //iframe | //object | //embed | //img[@src]')) == 0L)
  watch$destroy()
})

message("Verified fungal atlas alignment snapshots, provenance, missingness, exact window and ZIP checksum.")
