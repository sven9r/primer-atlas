# Detailed fungal maps use the selected snapshot's raw accession coordinates.
# The archived GenBank record can also identify partial spacers and source gaps.
primer_detail_its_source_records <- function(snapshot, archive_snapshot = snapshot) {
  archives <- archive_snapshot$manifest$annotation_source_archives
  records <- names(archives)[vapply(archives, function(archive) {
    grepl("(^|/)records_[^/]+[.]xml$", archive$original_name)
  }, logical(1))]
  result <- list()
  for (name in intersect(records, names(archive_snapshot))) {
    # A historical snapshot may use archived bytes if its own manifest pins
    # that exact raw response. Accession identity and raw bases must also agree.
    archive <- archives[[name]]
    if (!identical(archive$encoding, "original_bytes") ||
        !identical(archive_snapshot$manifest$artifacts[[name]]$sha256, archive$original_sha256)) next
    if (!identical(snapshot$manifest$id, archive_snapshot$manifest$id) &&
        !identical(snapshot$manifest$source_manifest$raw_responses[[basename(archive$original_name)]],
          archive$original_sha256)) next
    document <- XML::xmlParse(paste(archive_snapshot[[name]], collapse = "\n"), asText = TRUE,
      getDTD = FALSE, xinclude = FALSE, options = XML::NONET)
    for (entry in XML::getNodeSet(document, "/GBSet/GBSeq")) {
      accession <- XML::xmlValue(entry[["GBSeq_accession-version"]])
      sequence <- toupper(XML::xmlValue(entry[["GBSeq_sequence"]]))
      if (!accession %in% names(snapshot$sequences) ||
          !identical(sequence, toupper(unname(snapshot$sequences[[accession]])))) next
      result[[accession]] <- list(
        features = XML::getNodeSet(entry, "GBSeq_feature-table/GBFeature"),
        archive = archive$original_name, sha256 = archive$original_sha256)
    }
  }
  result
}

primer_detail_its_frozen_records <- function(snapshot, root = getwd()) {
  if (is.null(snapshot)) return(list())
  archive <- snapshot
  # V2 pins the GenBank responses. V3 is the local archive for their bytes.
  if (is.null(snapshot$manifest$annotation_source_archives) &&
      length(snapshot$manifest$source_manifest$raw_responses))
    archive <- tryCatch(fungal_read_snapshot("v3-c6fa87f256e1", root, remote = FALSE),
      error = function(e) snapshot)
  primer_detail_its_source_records(snapshot, archive)
}

.primer_detail_its_features <- function(source, size) {
  rows <- lapply(source$features, function(feature) {
    location <- XML::xmlValue(feature[["GBFeature_location"]])
    if (!grepl("^[<>]?[0-9]+[.][.][<>]?[0-9]+$", location)) return(NULL)
    bounds <- as.integer(strsplit(gsub("[<>]", "", location), "..", fixed = TRUE)[[1L]])
    if (anyNA(bounds) || bounds[1L] < 1L || bounds[1L] > bounds[2L] || bounds[2L] > size) return(NULL)
    qualifiers <- XML::getNodeSet(feature, "GBFeature_quals/GBQualifier")
    values <- vapply(qualifiers, function(q) XML::xmlValue(q[["GBQualifier_value"]]), character(1))
    names(values) <- vapply(qualifiers, function(q) XML::xmlValue(q[["GBQualifier_name"]]), character(1))
    list(location = location, start = bounds[1L], end = bounds[2L],
      key = XML::xmlValue(feature[["GBFeature_key"]]), qualifiers = values)
  })
  Filter(Negate(is.null), rows)
}

primer_detail_its_source_gaps <- function(snapshot, templates, records = primer_detail_its_source_records(snapshot)) {
  empty <- data.frame(template_id = character(), start = integer(), end = integer(),
    source_location = character(), source_url = character(), source_archive = character(), source_sha256 = character())
  if (!length(records) || !nrow(templates) || !"version" %in% names(templates)) return(empty)
  rows <- lapply(which(templates$version %in% snapshot$manifest$id), function(i) {
    template <- templates[i, , drop = FALSE]
    extracted <- "accession_version" %in% names(template) && !is.na(template$accession_version) &&
      nzchar(template$accession_version)
    accession <- if (extracted) template$accession_version else template$template_id
    record <- records[[accession]]
    if (is.null(record)) return(NULL)
    parent <- toupper(unname(snapshot$sequences[[accession]]))
    from <- if (extracted) template$source_start else 1L
    to <- if (extracted) template$source_end else nchar(parent)
    if (!identical(toupper(template$sequence), substr(parent, from, to))) return(NULL)
    gaps <- Filter(function(feature) feature$key %in% c("gap", "assembly_gap") &&
      identical(unname(feature$qualifiers["estimated_length"]), "unknown") &&
      feature$end >= from && feature$start <= to, .primer_detail_its_features(record, nchar(parent)))
    if (!length(gaps)) return(NULL)
    do.call(rbind, lapply(gaps, function(gap) data.frame(template_id = template$template_id,
      start = max(gap$start, from) - from + 1L, end = min(gap$end, to) - from + 1L,
      source_location = gap$location, source_url = paste0("https://www.ncbi.nlm.nih.gov/nuccore/", accession),
      source_archive = record$archive, source_sha256 = record$sha256)))
  })
  do.call(rbind, c(list(empty), rows))
}

fungal_raw_region_window <- function(focus, size) {
  if (!length(focus)) return(list(domain = numeric(), clipped = FALSE))
  requested <- unname(focus) + c(-1000L, 2000L)
  domain <- c(max(1L, requested[1L]), min(size, requested[2L]))
  list(domain = domain, clipped = any(domain != requested))
}

primer_detail_its_reference <- function(snapshot, accession, region = "ITS",
    records = primer_detail_its_source_records(snapshot)) {
  if (length(accession) != 1L || is.na(accession) || !accession %in% names(snapshot$sequences))
    stop("Choose an accession retained in the frozen fungal snapshot.")
  sequence <- toupper(unname(snapshot$sequences[[accession]]))
  if (length(sequence) != 1L || is.na(sequence) || !grepl("^[ACGTURYSWKMBDHVNI]+$", sequence))
    stop("Detailed fungal maps require an ungapped raw accession sequence.")
  size <- nchar(sequence)
  annotations <- .fungal_overview_landmarks(snapshot, accession, size)
  landmarks <- rbind(annotations$landmarks, annotations$domains)
  if (!"parent_landmark" %in% names(landmarks)) landmarks$parent_landmark <- rep(NA_character_, nrow(landmarks))
  if (!"source_location" %in% names(landmarks)) landmarks$source_location <- rep(NA_character_, nrow(landmarks))
  if (!"source_url" %in% names(landmarks)) landmarks$source_url <- rep(NA_character_, nrow(landmarks))
  source_url <- paste0("https://www.ncbi.nlm.nih.gov/nuccore/", accession)
  record <- records[[accession]]
  gaps <- primer_detail_its_source_gaps(snapshot, data.frame(template_id = accession,
    sequence = sequence, version = snapshot$manifest$id), records)
  features <- .primer_detail_its_features(record, size)
  for (i in seq_along(features)) {
    feature <- features[[i]]
    location <- feature$location
    partial <- grepl("[<>]", location)
    product <- unname(feature$qualifiers["product"])
    if (is.na(product)) next
    label <- switch(product, "internal transcribed spacer 1" = "ITS1", "internal transcribed spacer 2" = "ITS2",
      "18S ribosomal RNA" = "18S", "small subunit ribosomal RNA" = "18S",
      "28S ribosomal RNA" = "28S", "large subunit ribosomal RNA" = "28S", NULL)
    if (is.null(label)) next
    spacer <- feature$key == "misc_RNA" && label %in% c("ITS1", "ITS2") && partial
    gene <- feature$key == "rRNA" && label %in% c("18S", "28S")
    if (!(spacer || gene)) next
    if (any(landmarks$label == label & landmarks$start == feature$start & landmarks$end == feature$end)) next
    row <- landmarks[NA_integer_, , drop = FALSE]
    row$accession <- accession
    row$landmark_id <- paste0(label, "_SOURCE_FEATURE_", i)
    row$label <- label
    row$start <- feature$start
    row$end <- feature$end
    row$source_location <- location
    row$source_url <- source_url
    row$source_note <- paste("NCBI", if (partial) "partial" else "complete", label, "feature", location,
      "· Frozen source:", record$archive)
    row$landmark_type <- if (spacer) "spacer" else "gene"
    row$boundary_status <- if (partial) "partial" else "complete"
    row$evidence_status <- if (partial) "partial_source_annotation" else "source_annotation"
    row$marker_id <- "ITS_FUNGAL"
    row$raw_bp <- row$end - row$start + 1L
    landmarks <- rbind(landmarks, row)
  }
  landmarks <- landmarks[order(landmarks$start, landmarks$end), , drop = FALSE]
  landmarks$display_order <- seq_len(nrow(landmarks))
  domains <- landmarks[landmarks$landmark_type %in% c("domain", "divergent_domain"), , drop = FALSE]
  domain_pairs <- split(domains[domains$label %in% c("D1", "D2"), , drop = FALSE],
    domains$parent_landmark[domains$label %in% c("D1", "D2")])
  domain_pairs <- Filter(function(pair) nrow(pair) == 2L && setequal(pair$label, c("D1", "D2")), domain_pairs)
  coarse <- c("ITS1 / 5.8S / ITS2" = "ITS", "18S / SSU" = "SSU", "28S / LSU" = "LSU")
  available <- vapply(coarse, function(id) nrow(.fungal_overview_region(id, landmarks)$rows) > 0L, logical(1))
  choices <- c(coarse[available], "Whole reference" = "RDNA_ALL")
  if (nrow(landmarks)) {
    suffix <- ifelse(landmarks$boundary_status == "complete", "",
      paste0(" · ", gsub("_", " ", landmarks$boundary_status, fixed = TRUE)))
    choices <- c(choices, setNames(paste0("landmark:", landmarks$landmark_id),
      paste0(landmarks$label, " · ", landmarks$start, "–", landmarks$end, " bp", suffix)))
  }
  if (length(domain_pairs)) choices <- c(choices, setNames(paste0("domains:", names(domain_pairs)),
    vapply(domain_pairs, function(pair) paste0("D1 / D2 · ", min(pair$start), "–", max(pair$end), " bp · projected"), character(1))))

  if (length(region) != 1L || is.na(region) || !nzchar(region)) stop("Choose one fungal map region.")
  whole <- region %in% c("ALL", "RDNA_ALL")
  focus_rows <- if (whole) landmarks[FALSE, , drop = FALSE] else if (startsWith(region, "domains:")) {
    pair <- domain_pairs[[substring(region, 9L)]]
    if (is.null(pair)) landmarks[FALSE, , drop = FALSE] else pair
  } else .fungal_overview_region(region, landmarks)$rows
  focus <- if (whole) c(start = 1L, end = size) else if (nrow(focus_rows))
    c(start = min(focus_rows$start), end = max(focus_rows$end)) else numeric()
  window <- if (whole) list(domain = unname(focus), clipped = FALSE) else fungal_raw_region_window(focus, size)
  gap_landmarks <- landmarks[rep(NA_integer_, nrow(gaps)), , drop = FALSE]
  if (nrow(gaps)) {
    gap_landmarks$accession <- accession
    gap_landmarks$landmark_id <- paste0("source_gap_", gaps$start)
    gap_landmarks$label <- "Assembly gap"
    gap_landmarks$start <- gaps$start
    gap_landmarks$end <- gaps$end
    gap_landmarks$source_url <- gaps$source_url
    gap_landmarks$source_location <- gaps$source_location
    gap_landmarks$source_note <- paste("NCBI gap feature", gaps$source_location,
      "has unknown physical length. Frozen source:", gaps$source_archive)
    gap_landmarks$landmark_type <- "assembly_gap"
    gap_landmarks$boundary_status <- "encoded_placeholder"
    gap_landmarks$evidence_status <- "annotated_source_gap"
    gap_landmarks$marker_id <- "ITS_FUNGAL"
    gap_landmarks$raw_bp <- gaps$end - gaps$start + 1L
  }
  list(accession = accession, version_id = snapshot$manifest$id, reference_length = size, source_url = source_url,
    sequence = sequence, source_archive = record$archive, landmarks = landmarks, domains = domains,
    gaps = gaps, gap_landmarks = gap_landmarks,
    region_choices = choices, region = region,
    focus = focus, focus_intervals = focus_rows, domain = window$domain, clipped = window$clipped)
}

primer_detail_its_products <- function(rows, reference) {
  rows$region_coverage <- rep("", nrow(rows))
  if (!nrow(rows)) { rows$length_status <- character(); return(rows) }
  if ("template_id" %in% names(rows) && any(!rows$template_id %in% reference$accession))
    stop("Fungal products must belong to the selected raw accession.")
  span <- fungal_source_gap_span(rows$pair_start, rows$pair_end, reference$gaps)
  uncertain <- !is.na(span$source_gap_intervals)
  rows$length_status <- ifelse(uncertain, "unknown_source_gap", "encoded_span")
  if (any(uncertain)) {
    rows$length_basis[uncertain] <- "Encoded reference span. Physical length is unknown across an annotated source gap."
    rows$placement_status[uncertain] <- paste0(rows$placement_status[uncertain], ". Physical length unknown across a source gap")
    rows$platform_tier[uncertain] <- NA_character_
  }
  rows$region_coverage <- primer_detail_its_region_coverage(rows$pair_start, rows$pair_end, reference$focus_intervals)
  rows
}

primer_detail_its_region_coverage <- function(start, end, focus) {
  if (!nrow(focus)) return(rep("", length(start)))
  vapply(seq_along(start), function(i) {
    if (!is.finite(start[i]) || !is.finite(end[i])) return("")
    if (all(start[i] <= focus$start & end[i] >= focus$end)) return("Covers the selected reference intervals")
    if (any(start[i] <= focus$end & end[i] >= focus$start)) return("Overlaps part of the selected reference intervals")
    "Outside the selected reference intervals"
  }, character(1))
}

# Keep a requested region visible across accession changes, including when its
# source boundaries are unavailable on the next reference.
primer_detail_its_region_choices <- function(reference, selected = NULL) {
  coarse <- c("ITS1 / 5.8S / ITS2" = "ITS", "18S / SSU" = "SSU", "28S / LSU" = "LSU")
  missing <- !coarse %in% reference$region_choices
  names(coarse)[missing] <- paste0(names(coarse)[missing], " · unavailable")
  choices <- c(coarse, reference$region_choices[!reference$region_choices %in% coarse])
  if (length(selected) == 1L && !is.na(selected) && !selected %in% choices &&
      grepl("^(landmark|domains):", selected))
    choices <- c(choices, "Previously selected region · unavailable" = selected)
  choices
}

primer_detail_its_source_ui <- function(reference) {
  if (length(reference$domain) != 2L) return(NULL)
  tags <- htmltools::tags
  window <- reference$domain
  starts <- seq.int(window[1L], window[2L], by = 72L)
  ends <- pmin(starts + 71L, window[2L])
  rows <- paste(format(starts, width = nchar(window[2L]), justify = "right"),
    substring(reference$sequence, starts, ends))
  tags$details(class = "primer-reference-bases",
    tags$summary("Reference bases and source"),
    tags$p(tags$a(href = reference$source_url, target = "_blank", rel = "noopener", reference$accession),
      " · ", reference$version_id, " · ", paste(window, collapse = "–"), " encoded reference bp",
      if (reference$clipped) " · Flanks clipped at the reference edge."),
    tags$p(if (is.null(reference$source_archive)) "Archived GenBank feature record unavailable in this context." else
      paste("GenBank feature record", reference$source_archive),
      if (!nrow(reference$domains)) " · LSU domain intervals unavailable for this accession and snapshot."),
    tags$pre(paste(rows, collapse = "\n")))
}
