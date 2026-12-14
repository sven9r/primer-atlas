# A publication alignment uses the existing verified raw-bp-to-column maps.
# A provider must load its alignment and raw records from the stated frozen
# artifacts, then build the index against those raw records.
primer_alignment_source <- function(index, snapshot_id, alignment_sha256, source, source_url,
                                    sequence_sha256 = NULL) {
  sha256 <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && grepl("^[a-f0-9]{64}$", x)
  if (!inherits(index, "fungal_alignment_index") || index$n_columns < 1L ||
      !any(index$metadata$status == "verified") || !nzchar(.pub_text(snapshot_id)) ||
      !nzchar(.pub_text(source)) || !nzchar(.pub_text(source_url)) ||
      !sha256(alignment_sha256) || (!is.null(sequence_sha256) && !sha256(sequence_sha256))) {
    stop("The frozen alignment could not be verified. Choose a reference release with a verified alignment.", call. = FALSE)
  }
  structure(list(index = index, snapshot_id = snapshot_id, alignment_sha256 = alignment_sha256,
    sequence_sha256 = sequence_sha256, source = source, source_url = source_url),
    class = "primer_alignment_source")
}

primer_alignment_fungal_source <- function(snapshot) {
  if (is.null(snapshot$alignment) || !length(snapshot$alignment)) return(NULL)
  manifest <- snapshot$manifest
  primer_alignment_source(fungal_alignment_index(snapshot$alignment, snapshot$sequences),
    manifest$id, manifest$artifacts$alignment$sha256,
    .pub_text(manifest$source_manifest$source, "NCBI GenBank and NCBI Taxonomy"),
    "https://www.ncbi.nlm.nih.gov/genbank/", manifest$artifacts$sequences$sha256)
}

# Use the same accepted site rows as guided Evidence, including substitutions
# under its active settings. Rejected best-candidate coordinates stay out.
primer_alignment_mixer_study <- function(source, value, pair_id, reference_accession,
                                         citation_lookup = NULL) {
  if (!inherits(source, "primer_alignment_source")) stop("Choose a verified alignment source.", call. = FALSE)
  pair <- value$pairs[value$pairs$pair_id %in% pair_id, , drop = FALSE]
  if (nrow(pair) != 1L) stop("Choose one primer pair in Compare.", call. = FALSE)
  index <- source$index
  ids <- intersect(index$metadata$accession[index$metadata$status == "verified"], value$templates$template_id)
  raw <- value$templates[match(ids, value$templates$template_id), , drop = FALSE]
  if (!"source_sequence" %in% names(raw)) raw$source_sequence <- raw$sequence
  matches <- vapply(seq_along(ids), function(i) {
    sequence <- raw$source_sequence[i]
    if (is.na(sequence) || !nzchar(sequence) || !identical(as.character(raw$marker_id[i]), value$marker_id))
      return(FALSE)
    display <- gsub("-", "", index$alignment[[ids[i]]], fixed = TRUE)
    strand <- index$metadata$strand[match(ids[i], index$metadata$accession)]
    expected <- if (strand == -1L) reverse_complement(sequence) else toupper(sequence)
    identical(display, expected)
  }, logical(1))
  ids <- ids[matches]
  if (length(reference_accession) != 1L || !reference_accession %in% ids)
    stop("The coordinate template does not match a verified alignment record. Choose a matching frozen coordinate template in Map and templates.", call. = FALSE)

  rows <- raw[matches, , drop = FALSE]
  accessions <- stats::setNames(ids, ids)
  components <- value$components[match(c(pair$forward_id, pair$reverse_id), value$components$primer_id), , drop = FALSE]
  role <- c("forward", "reverse")
  if (anyNA(components$primer_id) || !identical(as.character(components$direction), role) ||
      !identical(as.character(components$sequence), c(pair$forward_sequence, pair$reverse_sequence)))
    stop("The pair does not match its selected oligos.", call. = FALSE)

  sites <- value$sites[value$sites$template_id %in% ids & value$sites$primer_id %in% components$primer_id, , drop = FALSE]
  sites$accession <- sites$template_id
  sites <- sites[order(match(sites$accession, ids), match(sites$direction, role)), , drop = FALSE]
  if (nrow(sites) != 2L * length(ids) || anyDuplicated(sites[c("accession", "direction")]) ||
      anyNA(match(sites$direction, role)) ||
      !identical(as.character(sites$primer_id), components$primer_id[match(sites$direction, role)]))
    stop("The site evidence does not match the chosen pair and templates.", call. = FALSE)
  sites$start_col <- sites$end_col <- sites$strand <- NA_integer_
  sites$primer_name <- components$primer_name[match(sites$primer_id, components$primer_id)]
  sites$projection_status <- "site_unresolved"
  for (i in which(sites$status %in% c("exact_site", "mismatch_site"))) {
    id <- sites$accession[i]
    template <- rows$sequence[match(id, rows$template_id)]
    map <- index$maps[[id]]
    endpoints <- c(sites$start[i], sites$end[i])
    oligo <- components$sequence[match(sites$primer_id[i], components$primer_id)]
    if (anyNA(endpoints) || any(!.pub_integer(endpoints)) || endpoints[1L] < 1L ||
        endpoints[2L] > length(map) || diff(endpoints) + 1L != nchar(oligo)) {
      stop("An accepted primer site has invalid template coordinates.", call. = FALSE)
    }
    binding <- substr(template, endpoints[1L], endpoints[2L])
    if (sites$direction[i] == "reverse") binding <- .primer_mixer_complement(binding)
    if (!identical(binding, sites$binding_sequence_primer_oriented[i]))
      stop("An accepted primer site differs from the coordinate template sequence.", call. = FALSE)
    columns <- map[endpoints]
    sites$start_col[i] <- min(columns)
    sites$end_col[i] <- max(columns)
    sites$strand[i] <- if (sites$direction[i] == "forward") sign(diff(columns)) else -sign(diff(columns))
    sites$projection_status[i] <- "projected"
  }

  list(source = source, pair = pair, reference_accession = reference_accession,
    accessions = accessions, templates = rows, components = components, sites = sites,
    products = value$products[value$products$pair_id == pair$pair_id & value$products$template_id %in% ids, , drop = FALSE],
    method = value$method, settings = value$settings, citation_lookup = citation_lookup)
}

primer_alignment_context <- function(study, accessions, start, end) {
  source <- study$source
  index <- source$index
  reference <- study$reference_accession
  if (!is.character(accessions) || !length(accessions) || anyNA(accessions) ||
      anyDuplicated(accessions) || !reference %in% accessions || any(!accessions %in% study$accessions))
    stop("Choose unique verified accessions and include the coordinate reference.", call. = FALSE)
  bounds <- c(start, end)
  if (length(start) != 1L || length(end) != 1L || !is.numeric(bounds) ||
      anyNA(bounds) || any(!.pub_integer(bounds)) || start < 1L || end < start || end > index$n_columns)
    stop(paste0("Choose a valid inclusive column window from 1 through ", index$n_columns, "."), call. = FALSE)
  if ((end - start + 1L) * length(accessions) > 30000L)
    stop("Choose a shorter window or fewer accessions (maximum 30,000 displayed bases and gaps).", call. = FALSE)

  window <- fungal_alignment_window(index, accessions = accessions, start = start, max_columns = end - start + 1L)
  aligned <- stats::setNames(window$rows$sequence, accessions)
  reference_bp <- match(window$columns, index$maps[[reference]])
  records <- window$rows[, c("accession", "alignment_name", "orientation", "strand", "status"), drop = FALSE]
  records$order <- seq_along(accessions)
  templates <- study$templates[match(accessions, study$templates$template_id), , drop = FALSE]
  records$template_version <- templates$version
  records$source_url <- templates$source_url
  records$raw_sequence_sha256 <- vapply(templates$source_sequence, digest::digest, character(1),
    algo = "sha256", serialize = FALSE)
  sites <- study$sites[study$sites$accession %in% accessions, , drop = FALSE]
  sites <- sites[order(match(sites$accession, accessions), match(sites$direction, c("forward", "reverse"))), , drop = FALSE]
  sites$visible_in_window <- sites$projection_status == "projected" & sites$start_col <= end & sites$end_col >= start
  products <- study$products[match(accessions, study$products$template_id), , drop = FALSE]
  components <- study$components
  citations <- data.frame(role = c("alignment source", "coordinate reference"),
    scope = c("frozen alignment", "ungapped accession bases"),
    citation = c(paste(source$source, source$snapshot_id), reference),
    url = c(source$source_url, .pub_field(templates[match(reference, accessions), , drop = FALSE], "source_url")),
    stringsAsFactors = FALSE)
  lookup <- .pub_frame(study$citation_lookup)
  for (i in seq_len(nrow(components))) {
    oligo <- components[i, , drop = FALSE]
    parent_only <- .pub_field(oligo, "catalog_origin") == "derived_reverse_complement"
    key <- .pub_field(oligo, "primary_reference_key", .pub_field(oligo, "source_key"))
    url <- .pub_field(oligo, "source_url")
    bibliography <- lookup[(nzchar(key) & lookup$primary_reference_key %in% key) |
      (nzchar(url) & tolower(lookup$url) %in% tolower(url)), , drop = FALSE]
    if (nrow(bibliography) > 1L) bibliography <- NULL
    citations <- rbind(citations, data.frame(role = paste(oligo$direction, oligo$primer_name),
      scope = if (parent_only) "original parent oligo only" else "component provenance",
      citation = .pub_field(bibliography, "full_citation", .pub_field(oligo, "citation", "Source unavailable")),
      url = .pub_field(bibliography, "url", url), stringsAsFactors = FALSE))
  }

  append_url <- nzchar(citations$url) & !endsWith(citations$citation, citations$url)
  caption <- c(paste0(study$pair$pair_label, ". Frozen alignment ", source$snapshot_id,
      ", columns ", start, "-", end, " (one-based, inclusive). Ordered accessions: ",
      paste(accessions, collapse = ", "), ". Coordinate reference: ", reference, "."),
    "Alignment columns count gaps. Reference bp are the ungapped positions of the coordinate reference, in that accession's original strand orientation. Rows retain their orientation in the frozen alignment.",
    "Primer spans connect the projected endpoints of accepted sites and can cross alignment gaps. Arrows follow each oligo's 5' to 3' direction in the displayed alignment. A missing arrow can indicate an unresolved site or a site outside the window. Differences are relative to the coordinate reference.",
    "This selected sequence panel illustrates in silico site evidence. Assay coverage and PCR performance require separate evidence.",
    study$method, "", "Sources",
    paste0(citations$role, " [", citations$scope, "] ", citations$citation,
      ifelse(append_url, paste0(" ", citations$url), "")))
  metadata <- list(schema_version = "1.0", marker_id = study$pair$marker_id, pair = as.list(study$pair),
    reference_accession = reference, accessions = as.list(unname(accessions)), records = records,
    alignment = list(snapshot_id = source$snapshot_id, source = source$source, source_url = source$source_url,
      artifact_sha256 = source$alignment_sha256, raw_sequences_artifact_sha256 = source$sequence_sha256,
      total_columns = index$n_columns, start_column = as.integer(start), end_column = as.integer(end),
      window_coordinate_system = "one-based inclusive gapped alignment columns",
      reference_coordinate_system = "one-based ungapped accession bp; null at a reference gap"),
    pair_evidence_method = study$method, pair_evidence_settings = study$settings)
  list(aligned = aligned, columns = window$columns, reference_bp = reference_bp,
    reference_accession = reference, snapshot_id = source$snapshot_id, pair_label = study$pair$pair_label,
    sites = sites, components = components, products = products, citations = citations,
    caption = caption, metadata = metadata)
}

primer_alignment_write_package <- function(context, file) {
  folder <- tempfile("primer-atlas-alignment-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  write_text <- function(value, name) writeLines(enc2utf8(value), file.path(folder, name), useBytes = TRUE)
  write_csv <- function(value, name) utils::write.csv(value, file.path(folder, name),
    row.names = FALSE, na = "", fileEncoding = "UTF-8")
  primer_alignment_write_figure(context, file.path(folder, "alignment.svg"), file.path(folder, "alignment.pdf"))
  write_text(as.vector(rbind(paste0(">", names(context$aligned)), unname(context$aligned))), "alignment.fasta")
  primer_alignment_write_snapshot(context, file.path(folder, "alignment.html"))
  write_csv(data.frame(alignment_column = context$columns, reference_bp = context$reference_bp), "alignment-columns.csv")
  write_csv(context$sites, "primer-sites.csv")
  write_csv(context$components, "primer-components.csv")
  write_csv(context$products, "template-products.csv")
  write_csv(context$citations, "citations.csv")
  write_text(context$caption, "caption.txt")
  jsonlite::write_json(context$metadata, file.path(folder, "alignment.json"), pretty = TRUE, auto_unbox = TRUE,
    na = "null", null = "null")
  artifacts <- list.files(folder, full.names = TRUE)
  write_text(paste(vapply(artifacts, digest::digest, character(1), algo = "sha256", file = TRUE),
    basename(artifacts), sep = "  "), "SHA256SUMS")
  zip::zipr(file, list.files(folder, full.names = TRUE), root = folder, include_directories = FALSE)
}

# Bind export-only controls to the exact study which populated them. A pair,
# version, reference or matcher change creates fresh controls before a link.
primerAlignmentExportServer <- function(id, study) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    study_key <- shiny::reactive({
      value <- study()
      if (is.null(value)) return(NULL)
      if (is.null(value$source)) return(list(reason = value$reason))
      substr(digest::digest(list(value$source$snapshot_id, value$source$alignment_sha256,
        value$pair, value$reference_accession, value$accessions, value$components, value$sites,
        value$settings), algo = "sha256"), 1L, 24L)
    })
    controls_key <- shiny::reactiveVal(NULL)
    # Repeated Evidence handoffs can invalidate the study while leaving the
    # exported pair and reference identical. Retain the actual browser inputs.
    shiny::observe(controls_key(study_key()))
    field_id <- function(name, key) paste(name, key, sep = "-")

    output$controls <- shiny::renderUI({
      key <- controls_key()
      if (is.null(key)) return(NULL)
      value <- shiny::isolate(study())
      heading <- shiny::h4("Publication alignment")
      if (is.null(value$source)) return(shiny::tagList(heading,
        shiny::p(class = "atlas-context-line", value$reason)))
      index <- value$source$index
      reference <- value$reference_accession
      sites <- value$sites[value$sites$accession == reference & value$sites$projection_status == "projected", , drop = FALSE]
      first <- if (nrow(sites)) max(1L, min(sites$start_col) - 12L) else min(index$maps[[reference]])
      last <- min(index$n_columns, if (nrow(sites)) max(sites$end_col) + 12L else first + 119L)
      selected <- c(reference, head(setdiff(unname(value$accessions), reference), 2L))
      shiny::tagList(heading,
        shiny::p(class = "atlas-context-line", value$pair$pair_label, " · Frozen alignment ",
          value$source$snapshot_id, " · Coordinate reference ", reference),
        shiny::p(class = "atlas-context-line",
          "Choose accessions in figure order and keep the coordinate reference in the selection. Column numbers include gaps."),
        shiny::selectizeInput(ns(field_id("accessions", key)), "Alignment accessions",
          choices = value$accessions, selected = selected, multiple = TRUE,
          options = list(plugins = list("remove_button"))),
        shiny::div(class = "explore-selector-grid",
          shiny::numericInput(ns(field_id("start", key)), "First alignment column", first, min = 1L, max = index$n_columns),
          shiny::numericInput(ns(field_id("end", key)), "Last alignment column", last, min = 1L, max = index$n_columns)),
        shiny::uiOutput(ns("link"), role = "status"))
    })
    requested <- shiny::reactive({
      value <- study()
      key <- controls_key()
      shiny::req(!is.null(value$source), identical(key, study_key()))
      start <- input[[field_id("start", key)]]
      end <- input[[field_id("end", key)]]
      shiny::req(!is.null(start), !is.null(end))
      tryCatch(primer_alignment_context(value, input[[field_id("accessions", key)]], start, end),
        error = function(e) list(reason = conditionMessage(e)))
    })
    output$link <- shiny::renderUI({
      value <- requested()
      if (!is.null(value$reason)) return(shiny::p(class = "atlas-context-line", value$reason))
      shiny::tagList(
        shiny::p(class = "atlas-context-line", paste(names(value$aligned), collapse = " · "),
          " | Alignment columns ", min(value$columns), "–", max(value$columns),
          " | ", sum(value$sites$visible_in_window), " visible primer sites"),
        shiny::div(class = "d-flex flex-wrap gap-2",
          shiny::downloadButton(ns("download_snapshot"), "Download alignment snapshot (HTML)",
            class = "btn-primary btn-sm"),
          shiny::downloadButton(ns("download_alignment"), "Download alignment package", class = "btn-secondary btn-sm")))
    })
    output$download_alignment <- shiny::downloadHandler(
      filename = function() paste0("primer-atlas-", requested()$metadata$pair$pair_id, "-alignment.zip"),
      contentType = "application/zip",
      content = function(file) {
        value <- requested()
        shiny::req(is.null(value$reason))
        primer_alignment_write_package(value, file)
      })
    output$download_snapshot <- shiny::downloadHandler(
      filename = function() paste0("primer-atlas-", requested()$metadata$pair$pair_id, "-alignment.html"),
      contentType = "text/html; charset=utf-8",
      content = function(file) {
        value <- requested()
        shiny::req(is.null(value$reason))
        primer_alignment_write_snapshot(value, file)
      })
    invisible(requested)
  })
}
