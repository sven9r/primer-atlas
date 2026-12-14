#!/usr/bin/env Rscript

source("R/functions.R")
source("R/data_layer.R")
source("R/fungal_explorer.R")
source("R/fungal_versions.R")
source("R/fungal_alignment.R")
source("R/primer_mixer.R")
source("R/primer_publication_export.R")
source("R/primer_alignment_figure.R")
source("R/primer_alignment_snapshot.R")
source("R/primer_alignment_export.R")

expect_error <- function(expression) {
  stopifnot(inherits(tryCatch(force(expression), error = identity), "error"))
}

snapshot <- fungal_read_snapshot("v3-c6fa87f256e1", remote = FALSE)
original <- serialize(snapshot, NULL)
alignment_source <- primer_alignment_fungal_source(snapshot)
index <- fungal_alignment_index(snapshot$alignment, snapshot$sequences)
lookup <- read.csv("data/catalog/primer_publication_citations.csv", stringsAsFactors = FALSE)
catalog <- primer_mixer_catalog(".", snapshot$catalog)
catalog <- catalog[catalog$marker_id == "ITS_FUNGAL", , drop = FALSE]
reference <- "PZ962702.1"
# Keep the selected order different from both the alignment order and the
# result-table order. The coordinate reference need not be the first row.
ordered <- c("FJ430740.1", reference, "PZ900404.1")
template_ids <- c("PZ900404.1", reference, "FJ430740.1", "FN812768.2")
templates <- data.frame(
  template_id = template_ids,
  sequence = unname(snapshot$sequences[template_ids]),
  marker_id = "ITS_FUNGAL",
  organism = snapshot$taxonomy$organism[match(template_ids, snapshot$taxonomy$accession)],
  source_url = paste0("https://www.ncbi.nlm.nih.gov/nuccore/", template_ids),
  version = snapshot$manifest$id
)
forward <- catalog$primer_id[catalog$primer_name == "ITS1" & catalog$direction == "forward"]
reverse <- catalog$primer_id[catalog$primer_name == "ITS2" & catalog$direction == "reverse"]
value <- primer_mixer_build(catalog, forward, reverse, templates, "ITS_FUNGAL", max_mismatches = 2L)
stopifnot(nrow(value$pairs) == 1L, value$pairs$pair_label == "ITS1 + ITS2")
pair_id <- value$pairs$pair_id
study <- primer_alignment_mixer_study(alignment_source, value, pair_id, reference, citation_lookup = lookup)

first <- primer_alignment_context(study, ordered, 7992L, 8021L)
last <- primer_alignment_context(study, ordered, 9542L, 9573L)
whole <- primer_alignment_context(study, ordered, 7995L, 9567L)
expected_first <- setNames(c(
  "GTTTNNNNNNNNNNNNNNNNNNNNNNNNNN",
  "GTTT--------------------------",
  "GTCT--------------------------"
), ordered)
expected_last <- setNames(c(
  "GTTCTCGCATCGATGAAGAACGTAGCAAAGTG",
  "GCTCTCGCATCGATGAAGAACGCAGCGAAATG",
  "GTTCTGGCATCGATGAAGAACGCAGCGAAATG"
), ordered)
stopifnot(
  identical(first$aligned, expected_first), identical(last$aligned, expected_last),
  identical(first$columns, 7992:8021), identical(last$columns, 9542:9573),
  identical(first$reference_bp[1:4], 1772:1775), all(is.na(first$reference_bp[-(1:4)])),
  identical(last$reference_bp[7:26], 2090:2109),
  identical(whole$aligned, setNames(substring(index$alignment[ordered], 7995L, 9567L), ordered)),
  length(whole$columns) == 1573L, sum(!is.na(whole$reference_bp)) == 335L,
  identical(whole$snapshot_id, snapshot$manifest$id), identical(whole$reference_accession, reference)
)
reference_visibility <- function(context) context$sites$visible_in_window[context$sites$accession == reference]
stopifnot(identical(reference_visibility(first), c(TRUE, FALSE)),
  identical(reference_visibility(last), c(FALSE, TRUE)),
  identical(reference_visibility(whole), c(TRUE, TRUE)))
sites <- whole$sites
reference_sites <- sites[sites$accession == reference, , drop = FALSE]
forward_site <- reference_sites[reference_sites$direction == "forward", , drop = FALSE]
reverse_site <- reference_sites[reference_sites$direction == "reverse", , drop = FALSE]
stopifnot(
  forward_site$start_col == 7995L, forward_site$end_col == 8098L, forward_site$strand == 1L,
  reverse_site$start_col == 9548L, reverse_site$end_col == 9567L, reverse_site$strand == -1L,
  all(is.na(sites$start_col[sites$accession == "FJ430740.1"])),
  all(is.na(sites$end_col[sites$accession == "FJ430740.1"]))
)
substituted <- sites[sites$accession == "PZ900404.1" & sites$direction == "forward", , drop = FALSE]
stopifnot(substituted$start_col == index$maps[["PZ900404.1"]][2028L],
  substituted$end_col == index$maps[["PZ900404.1"]][2046L])
exact_value <- primer_mixer_build(catalog, forward, reverse, templates, "ITS_FUNGAL", max_mismatches = 0L)
exact_study <- primer_alignment_mixer_study(alignment_source, exact_value, pair_id, reference)
exact <- primer_alignment_context(exact_study, ordered, 7995L, 9567L)
exact_forward <- exact$sites[exact$sites$accession == "PZ900404.1" & exact$sites$direction == "forward", , drop = FALSE]
stopifnot(is.na(exact_forward$start_col), is.na(exact_forward$end_col),
  identical(whole$aligned, exact$aligned))

# Window coordinates and row identities are exact. Do not rely on the
# underlying alignment helper silently dropping rows or moving the window.
expect_error(primer_alignment_context(study, ordered, 0L, 20L))
expect_error(primer_alignment_context(study, ordered, 7992.5, 8021L))
expect_error(primer_alignment_context(study, ordered, 8021L, 7992L))
expect_error(primer_alignment_context(study, ordered, index$n_columns, index$n_columns + 1L))
expect_error(primer_alignment_context(study, c(ordered, "MISSING.1"), 7992L, 8021L))
expect_error(primer_alignment_context(study, c(ordered, ordered[1L]), 7992L, 8021L))
expect_error(primer_alignment_context(study, setdiff(ordered, reference), 7992L, 8021L))
expect_error(primer_alignment_context(
  primer_alignment_mixer_study(alignment_source, value, "unrelated-pair", reference), ordered, 7992L, 8021L
))
changed_value <- value
changed_reference <- changed_value$templates$template_id == reference
changed_value$templates$sequence[changed_reference] <-
  sub("^.", "N", changed_value$templates$sequence[changed_reference])
changed_value$templates$source_sequence[changed_reference] <- changed_value$templates$sequence[changed_reference]
expect_error(primer_alignment_context(
  primer_alignment_mixer_study(alignment_source, changed_value, pair_id, reference), ordered, 7992L, 8021L
))

verify_package <- function(context) {
  scratch <- tempfile("alignment-export-")
  dir.create(scratch)
  on.exit(unlink(scratch, recursive = TRUE))
  archive <- file.path(scratch, "alignment.zip")
  primer_alignment_write_package(context, archive)
  files <- utils::unzip(archive, list = TRUE)$Name
  stopifnot(setequal(files, c("alignment.svg", "alignment.pdf", "alignment.html", "alignment.fasta", "alignment-columns.csv",
    "primer-sites.csv", "primer-components.csv", "template-products.csv", "citations.csv",
    "caption.txt", "alignment.json", "SHA256SUMS")))
  utils::unzip(archive, exdir = scratch)
  checksums <- readLines(file.path(scratch, "SHA256SUMS"))
  hashed <- sub("^[a-f0-9]{64}[[:space:]]+", "", checksums)
  stopifnot(length(hashed) == length(files) - 1L, setequal(hashed, setdiff(files, "SHA256SUMS")),
    identical(unname(vapply(file.path(scratch, hashed), digest::digest, character(1), algo = "sha256", file = TRUE)),
      substr(checksums, 1L, 64L)))
  fasta <- readLines(file.path(scratch, "alignment.fasta"))
  headers <- which(startsWith(fasta, ">"))
  records <- vapply(seq_along(headers), function(i) {
    next_header <- c(headers, length(fasta) + 1L)[i + 1L]
    paste0(fasta[seq.int(headers[i] + 1L, next_header - 1L)], collapse = "")
  }, character(1))
  names(records) <- sub("^>([^[:space:]]+).*", "\\1", fasta[headers])
  stopifnot(identical(records, context$aligned))
  columns <- read.csv(file.path(scratch, "alignment-columns.csv"))
  stopifnot(identical(columns$alignment_column, context$columns),
    identical(columns$reference_bp, context$reference_bp))
  products <- read.csv(file.path(scratch, "template-products.csv"))
  stopifnot(identical(products$template_id, names(context$aligned)),
    products$amplicon_bp[products$template_id == reference] == 335L)
  written_sites <- read.csv(file.path(scratch, "primer-sites.csv"))
  stopifnot(identical(written_sites$accession, context$sites$accession),
    identical(written_sites$start_col, context$sites$start_col),
    identical(written_sites$end_col, context$sites$end_col),
    identical(written_sites$strand, as.integer(context$sites$strand)),
    identical(written_sites$visible_in_window, context$sites$visible_in_window))
  caption <- paste(readLines(file.path(scratch, "caption.txt")), collapse = " ")
  stopifnot(grepl(snapshot$manifest$id, caption, fixed = TRUE),
    grepl("White", caption, fixed = TRUE),
    grepl("https://doi.org/10.1016/b978-0-12-372180-8.50042-1", caption, fixed = TRUE),
    grepl("PZ962702.1", caption, fixed = TRUE))
  document <- xml2::read_xml(file.path(scratch, "alignment.svg"))
  stopifnot(xml2::xml_name(document) == "svg",
    length(xml2::xml_find_all(document, ".//*[local-name() = 'text']")) > length(context$aligned),
    !length(xml2::xml_find_all(document, ".//*[local-name() = 'image' or local-name() = 'script']")),
    rawToChar(readBin(file.path(scratch, "alignment.pdf"), "raw", n = 5L)) == "%PDF-")
  rows <- xml2::xml_find_all(document, ".//*[local-name() = 'g' and @class = 'alignment-row']")
  for (first_column in unique(xml2::xml_attr(rows, "data-first-column"))) {
    in_strip <- rows[xml2::xml_attr(rows, "data-first-column") == first_column]
    stopifnot(identical(xml2::xml_attr(in_strip, "data-accession"), names(context$aligned)))
  }
  for (accession in names(context$aligned)) {
    selected <- rows[xml2::xml_attr(rows, "data-accession") == accession]
    cells <- xml2::xml_find_all(selected, ".//*[local-name() = 'text' and @data-alignment-column]")
    indexes <- as.integer(xml2::xml_attr(cells, "data-alignment-column"))
    stopifnot(identical(sort(indexes), context$columns),
      identical(paste0(xml2::xml_text(cells)[order(indexes)], collapse = ""), context$aligned[[accession]]))
    spans <- xml2::xml_find_all(selected, ".//*[local-name() = 'g' and @class = 'primer-span']")
    expected <- context$sites[context$sites$accession == accession & context$sites$visible_in_window, , drop = FALSE]
    stopifnot(setequal(paste(xml2::xml_attr(spans, "data-direction"), xml2::xml_attr(spans, "data-strand"),
      xml2::xml_attr(spans, "data-start-column"), xml2::xml_attr(spans, "data-end-column"), recycle0 = TRUE),
      paste(expected$direction, expected$strand, expected$start_col, expected$end_col, recycle0 = TRUE)))
  }
  if (length(context$columns) > 100L)
    stopifnot(length(xml2::xml_find_all(document, ".//*[local-name() = 'g' and starts-with(@id, 'page-')]")) > 1L)
  metadata <- jsonlite::read_json(file.path(scratch, "alignment.json"))
  stopifnot(identical(metadata$reference_accession, reference),
    identical(unlist(metadata$accessions), names(context$aligned)),
    identical(metadata$alignment$snapshot_id, snapshot$manifest$id),
    identical(metadata$alignment$artifact_sha256, snapshot$manifest$artifacts$alignment$sha256),
    identical(metadata$alignment$raw_sequences_artifact_sha256, snapshot$manifest$artifacts$sequences$sha256),
    metadata$alignment$start_column == min(context$columns),
    metadata$alignment$end_column == max(context$columns),
    metadata$pair$pair_id == pair_id, metadata$pair_evidence_settings$max_mismatches == 2L)
}
verify_package(first)
verify_package(last)
verify_package(whole)

# The opposite-role oligo is a different pair. Its source citation stays
# attached to the original and its projected site uses the effective role.
derived <- primer_mixer_reverse(catalog[catalog$primer_id == reverse, , drop = FALSE])
its4 <- catalog$primer_id[catalog$primer_name == "ITS4" & catalog$direction == "reverse"]
derived_value <- primer_mixer_build(.primer_mixer_bind(list(catalog, derived)), derived$primer_id,
  its4, templates, "ITS_FUNGAL")
derived_study <- primer_alignment_mixer_study(alignment_source, derived_value,
  derived_value$pairs$pair_id, reference, citation_lookup = lookup)
derived_slice <- primer_alignment_context(derived_study, reference, 9542L, 9573L)
derived_forward <- derived_slice$sites[derived_slice$sites$direction == "forward", , drop = FALSE]
stopifnot(derived_value$pairs$pair_id != pair_id,
  derived_slice$components$parent_primer_id[1L] == reverse,
  derived_slice$components$parent_direction[1L] == "reverse",
  derived_slice$components$sequence[1L] == reverse_complement(value$pairs$reverse_sequence),
  derived_forward$start_col == 9548L, derived_forward$end_col == 9567L, derived_forward$strand == 1L,
  any(derived_slice$citations$scope == "original parent oligo only"),
  identical(serialize(snapshot, NULL), original))

# The same verified contract handles a different marker and a reference
# embedded reverse-complemented in the stored alignment.
toy_raw <- c(A = "AACCTGGAGCCATACGATGTCTCGGACTACC", B = "AACCTGGAGCCCTACGATGTCTCGGACTACC")
gap <- function(x) paste0("-", substr(x, 1L, 7L), "--", substring(x, 8L), "-")
toy_aligned <- c(B = gap(toy_raw[["B"]]), `_R_A` = gap(reverse_complement(toy_raw[["A"]])))
toy_index <- fungal_alignment_index(toy_aligned, toy_raw)
toy_sha256 <- digest::digest(paste(toy_aligned, collapse = "\n"), algo = "sha256", serialize = FALSE)
toy_source <- primer_alignment_source(toy_index, "marker-release-1", toy_sha256,
  "Marker test alignment", "https://example.org/alignment")
expect_error(primer_alignment_source(fungal_alignment_index(toy_aligned), "marker-release-1",
  toy_sha256, "Marker test alignment", "https://example.org/alignment"))
expect_error(primer_alignment_source(toy_index, "marker-release-1", "unverified-checksum",
  "Marker test alignment", "https://example.org/alignment"))
toy_templates <- data.frame(template_id = names(toy_raw), sequence = unname(toy_raw), marker_id = "12S_MT",
  version = "marker-release-1", organism = c("Template A", "Template B"),
  source_url = "https://example.org/alignment")
toy_catalog <- data.frame(primer_id = c("F", "R"), primer_name = c("ToyF", "ToyR"),
  direction = c("forward", "reverse"), marker_id = "12S_MT",
  sequence = c(substr(toy_raw[["A"]], 1L, 8L), reverse_complement(substr(toy_raw[["A"]], 23L, 30L))))
toy <- primer_mixer_build(toy_catalog, "F", "R", toy_templates, "12S_MT")
toy_study <- primer_alignment_mixer_study(toy_source, toy, toy$pairs$pair_id, "A")
toy_slice <- primer_alignment_context(toy_study, c("A", "B"), 1L, toy_index$n_columns)
stopifnot(identical(toy_slice$reference_bp[!is.na(toy_slice$reference_bp)], 31:1),
  toy_slice$sites$strand[toy_slice$sites$accession == "A" & toy_slice$sites$direction == "forward"] == -1L,
  toy_slice$sites$strand[toy_slice$sites$accession == "A" & toy_slice$sites$direction == "reverse"] == 1L)

message("Verified publication alignment windows, site projections, ordered FASTA, source metadata, vector PDF/SVG, and file checksums.")
