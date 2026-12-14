# The snapshot renders the checked context directly. Draft FASTA edits are
# independent of the displayed site calls, raw coordinates and provenance.
.primer_snapshot_table <- function(id, caption, headers, rows) {
  tags <- htmltools::tags
  tags$table(id = id, class = "evidence-table", tags$caption(caption),
    tags$thead(tags$tr(lapply(headers, function(label) tags$th(scope = "col", label)))),
    tags$tbody(lapply(rows, function(cells) {
      tags$tr(tags$th(scope = "row", cells[[1L]]), lapply(cells[-1L], tags$td))
    })))
}

.primer_snapshot_link <- function(url, label = url) {
  if (!grepl("^https?://[^[:space:][:cntrl:]]+$", url, ignore.case = TRUE)) return(label)
  htmltools::tags$a(href = url, label)
}

.primer_snapshot_evidence <- function(context) {
  tags <- htmltools::tags
  tag_list <- htmltools::tagList
  field <- .pub_field
  pair <- context$metadata$pair
  records <- context$metadata$records
  components <- context$components[order(match(context$components$direction, c("forward", "reverse"))), , drop = FALSE]
  label <- function(value) {
    if (!nzchar(value)) return("Unavailable")
    value <- gsub("_", " ", value, fixed = TRUE)
    paste0(toupper(substr(value, 1L, 1L)), substring(value, 2L))
  }
  range <- function(start, end) {
    if (anyNA(c(start, end))) return("—")
    paste(start, end, sep = "–")
  }
  record_name <- function(id) {
    if (identical(id, context$reference_accession)) tag_list(id, tags$small("Coordinate reference")) else id
  }
  source_ref <- function(i) tags$a(class = "citation-ref", href = paste0("#reference-", i),
    paste0("[", i, "]"))

  oligos <- lapply(seq_len(nrow(components)), function(i) {
    row <- components[i, , drop = FALSE]
    name <- field(row, "primer_name")
    role <- field(row, "direction")
    origin <- field(row, "catalog_origin")
    source_status <- field(row, "primary_reference_status")
    source_sequence <- field(row, "source_sequence")
    if (!nzchar(source_sequence) || identical(source_sequence, row$sequence)) source_sequence <- NULL
    parent <- if (identical(origin, "derived_reverse_complement")) {
      tag_list(tags$small(paste("Parent oligo", field(row, "parent_primer_name")),
        paste0(" (", field(row, "parent_direction"), ") "), tags$code(field(row, "parent_sequence"))),
        tags$small("Original citation covers the parent oligo only."),
        if (nzchar(field(row, "sequence_derivation_note"))) tags$small(row$sequence_derivation_note))
    }
    primary <- match(paste(role, name), context$citations$role)
    list(name, label(role), tag_list(tags$code(row$sequence),
      if (!is.null(source_sequence)) tags$small("Source oligo ", tags$code(source_sequence))),
      tag_list(label(origin), if (nzchar(source_status) && source_status != origin) tags$small(label(source_status)),
        parent, if (is.na(primary)) NULL else source_ref(primary)))
  })

  record_rows <- lapply(seq_len(nrow(records)), function(i) {
    row <- records[i, , drop = FALSE]
    product <- context$products[i, , drop = FALSE]
    organism <- field(product, "organism")
    accession <- .primer_snapshot_link(field(row, "source_url"), row$accession)
    list(row$order,
      tag_list(accession, if (identical(row$accession, context$reference_accession)) tags$small("Coordinate reference"),
        if (nzchar(organism)) tags$small(tags$i(organism))),
      row$template_version, if (row$strand == -1L) "Reverse complement of raw accession" else "Raw accession orientation",
      row$alignment_name)
  })

  site_rows <- lapply(seq_len(nrow(context$sites)), function(i) {
    row <- context$sites[i, , drop = FALSE]
    projected <- identical(row$projection_status, "projected")
    status <- field(row, "atlas_status", field(row, "status"))
    placement <- if (projected) {
      tag_list(if (isTRUE(row$visible_in_window)) "In window" else "Outside window",
        tags$small(if (row$strand == 1L) "5′→3′ toward higher columns" else "5′→3′ toward lower columns"))
    } else "Unresolved"
    origin <- field(row, "site_evidence_origin")
    metrics <- c(
      if (nzchar(field(row, "n_matches"))) paste("Exact matches", row$n_matches),
      if (nzchar(field(row, "mismatches")) && projected) paste("Substitutions", row$mismatches),
      if (nzchar(field(row, "terminal_5_mismatches")) && projected) paste("At terminal five", row$terminal_5_mismatches))
    list(record_name(row$accession), tag_list(row$primer_name, tags$small(label(row$direction))),
      if (projected) range(row$start, row$end) else "—",
      if (projected) range(row$start_col, row$end_col) else "—", placement,
      tag_list(label(status), if (length(metrics)) tags$small(paste(metrics, collapse = " · ")),
        if (nzchar(field(row, "binding_sequence_primer_oriented")) && projected)
          tags$small("Binding sequence 5′→3′ ", tags$code(row$binding_sequence_primer_oriented)),
        if (nzchar(origin)) tags$small(label(origin))))
  })

  products <- lapply(seq_len(nrow(context$products)), function(i) {
    row <- context$products[i, , drop = FALSE]
    status <- field(row, "status")
    length_status <- field(row, "length_status")
    encoded <- field(row, "amplicon_bp", "—")
    physical <- if (identical(length_status, "unknown_source_gap")) "Unknown" else field(row, "physical_length_bp", "—")
    interval <- field(row, "source_gap_intervals")
    length_value <- if (identical(length_status, "unknown_source_gap")) {
      tag_list("Annotated source gap", tags$small("Unknown physical length"),
        if (nzchar(interval)) tags$small("Raw gap interval ", interval),
        if (nzchar(field(row, "source_gap_url")))
          tags$small(.primer_snapshot_link(row$source_gap_url, "Source gap record")),
        if (nzchar(field(row, "source_gap_archive"))) tags$small(.primer_snapshot_link(row$source_gap_archive)))
    } else if (identical(length_status, "encoded_span")) "Encoded span"
      else label(length_status)
    list(record_name(records$accession[i]),
      if (identical(status, "scorable")) "Scorable product" else label(status),
      encoded, physical, length_value)
  })

  tag_list(
    .primer_snapshot_table("oligo-table", "Selected oligos", c("Oligo", "Effective role", "Sequence 5′→3′", "Provenance"), oligos),
    .primer_snapshot_table("records-table", "Selected accessions in alignment order",
      c("Order", "Accession", "Frozen version", "Displayed orientation", "Frozen alignment label"), record_rows),
    .primer_snapshot_table("site-table", "Binding-site evidence",
      c("Accession", "Oligo", "Raw template bp", "Alignment columns", "Placement and orientation", "Site evidence"), site_rows),
    .primer_snapshot_table("product-table", "Product evidence",
      c("Accession", "Pair evidence", "Encoded bp", "Physical bp", "Length evidence"), products))
}

# Place sparse labels on the ruler without altering the embedded per-column map.
.primer_snapshot_ruler <- function(coordinates) {
  tags <- htmltools::tags
  ticks <- .primer_alignment_ticks(coordinates, labels_width = 6L)
  if (!length(ticks)) return(tags$span(class = "ruler-empty", "No reference bp in this block"))
  tags$div(class = "ruler",
    lapply(ticks, function(i) tags$span(style = sprintf("left:%dch", i - 1L), coordinates[i])))
}

.primer_snapshot_alignment <- function(context) {
  tags <- htmltools::tags
  sequences <- strsplit(context$aligned, "", fixed = TRUE)
  reference <- sequences[[context$reference_accession]]
  visible <- context$sites[context$sites$visible_in_window, , drop = FALSE]
  by_accession <- split(visible, visible$accession)
  panels <- split(seq_along(context$columns), (seq_along(context$columns) - 1L) %/% 60L)
  lapply(panels, function(positions) {
    columns <- context$columns[positions]
    rows <- lapply(names(sequences), function(id) {
      bases <- sequences[[id]][positions]
      state <- ifelse(bases == "-", "gap", ifelse(!bases %in% c("A", "C", "G", "T"),
        "ambiguity", ifelse(bases != reference[positions], "difference", "match")))
      selected <- by_accession[[id]]
      for (i in seq_len(NROW(selected))) {
        site <- selected[i, , drop = FALSE]
        mask <- columns >= site$start_col & columns <= site$end_col
        state[mask] <- paste(state[mask], paste0("site-", site$direction))
      }
      runs <- rle(state)
      end <- cumsum(runs$lengths)
      starts <- end - runs$lengths + 1L
      spans <- lapply(seq_along(starts), function(i) tags$span(class = runs$values[i],
        paste0(bases[seq.int(starts[i], end[i])], collapse = ""), .noWS = "outside"))
      is_reference <- identical(id, context$reference_accession)
      tags$tr(class = if (is_reference) "reference-row" else NULL, `data-accession` = id,
        tags$th(scope = "row", id, if (is_reference) tags$small("Reference")),
        tags$td(tags$div(class = "sequence", spans, .noWS = "inside")))
    })
    tags$div(class = "alignment-block",
      tags$table(class = "alignment-strip",
        tags$caption(sprintf("Alignment columns %d–%d", columns[1L], tail(columns, 1L))),
        tags$thead(
          tags$tr(tags$th(scope = "row", "Column"), tags$td(.primer_snapshot_ruler(columns))),
          tags$tr(tags$th(scope = "row", "Reference bp"), tags$td(.primer_snapshot_ruler(context$reference_bp[positions])))),
        tags$tbody(rows)))
  })
}

# Script data holds exact source coordinates and evidence for reuse. Escaping
# '<' protects the raw-text script container even with user-provided names.
.primer_snapshot_json <- function(context) {
  payload <- context[c("aligned", "columns", "reference_bp", "reference_accession", "snapshot_id",
    "metadata", "sites", "components", "products", "citations")]
  payload$aligned <- as.list(payload$aligned)
  payload$columns <- I(payload$columns)
  payload$reference_bp <- I(payload$reference_bp)
  json <- jsonlite::toJSON(payload, auto_unbox = TRUE, na = "null", null = "null", digits = NA)
  gsub("<", "\\u003c", json, fixed = TRUE)
}

primer_alignment_snapshot_html <- function(context) {
  tags <- htmltools::tags
  pair <- context$metadata$pair
  alignment <- context$metadata$alignment
  evidence <- .pub_field(pair, "evidence_status")
  pair_source <- .pub_field(pair, "source_citation")
  pair_source_url <- .pub_field(pair, "source_url")
  references <- lapply(seq_len(nrow(context$citations)), function(i) {
    citation <- context$citations[i, , drop = FALSE]
    tags$li(id = paste0("reference-", i), tags$strong(citation$role),
      tags$span(class = "citation-scope", paste0(" (", citation$scope, ")")),
      tags$div(citation$citation),
      if (nzchar(citation$url) && !endsWith(citation$citation, citation$url))
        .primer_snapshot_link(citation$url))
  })
  coordinates <- sprintf("%d–%d", min(context$columns), max(context$columns))
  fasta <- paste(as.vector(rbind(paste0(">", names(context$aligned)), unname(context$aligned))), collapse = "\n")
  head <- htmltools::tagList(
    tags$meta(charset = "utf-8"),
    tags$meta(name = "viewport", content = "width=device-width, initial-scale=1"),
    tags$meta(`http-equiv` = "Content-Security-Policy",
      content = "default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; base-uri 'none'; form-action 'none'"),
    tags$title(paste(context$pair_label, "· Primer Atlas alignment")),
    tags$style(htmltools::HTML(.primer_snapshot_css)))
  body <- tags$body(tags$main(
      tags$header(class = "masthead",
        tags$div(class = "titlebar", tags$p("Primer Atlas / Alignment snapshot"),
          tags$button(id = "print-snapshot", class = "screen-only", type = "button", hidden = TRUE, "Print snapshot")),
        tags$h1(context$pair_label),
        tags$p(class = "subtitle", paste(.pub_field(pair, "marker_id"), .pub_field(pair, "pair_id"), sep = " · "),
          if (nzchar(evidence)) paste(" · ", .pub_evidence_label(evidence))),
        tags$dl(class = "context",
          tags$div(tags$dt("Coordinate reference"), tags$dd(context$reference_accession)),
          tags$div(tags$dt("Frozen alignment"), tags$dd(context$snapshot_id)),
          tags$div(tags$dt("Selected alignment columns"), tags$dd(coordinates, " (inclusive)")))),
      tags$section(`aria-labelledby` = "evidence-title",
        tags$h2(id = "evidence-title", "Assay and template evidence"),
        .primer_snapshot_evidence(context),
        tags$p(class = "note", "Raw template bp are one-based coordinates in each accession’s own orientation. An em dash indicates unavailable coordinates or length. Encoded bp include the primer sites and any represented bases. An annotated source gap leaves the physical product length unknown.")),
      tags$section(id = "alignment-view", `aria-labelledby` = "alignment-title",
        tags$h2(id = "alignment-title", "Checked alignment"),
        tags$p(class = "note", "Alignment columns count gaps. Reference bp count ungapped bases in the original accession orientation, so a reference gap has no bp coordinate."),
        tags$p(class = "legend",
          tags$span(class = "key gap", "– Alignment gap"),
          tags$span(class = "key ambiguity", "N Ambiguous or non-ACGT symbol"),
          tags$span(class = "key difference", "Different base symbol"),
          tags$span(class = "key site-forward", "Forward site span"),
          tags$span(class = "key site-reverse", "Reverse site span")),
        tags$details(class = "screen-only", id = "alignment-draft",
          tags$summary("Edit an alignment draft"),
          tags$p("Save your edits as a separate draft FASTA. The evidence tables document the checked Atlas selection."),
          tags$label(`for` = "alignment-editor", "Aligned FASTA draft"),
          tags$textarea(id = "alignment-editor", rows = 7L, spellcheck = "false", wrap = "off", fasta),
          tags$div(class = "toolbar",
            tags$button(type = "button", id = "save-draft", hidden = TRUE, "Download draft FASTA"),
            tags$button(type = "button", id = "reset-draft", hidden = TRUE, "Restore checked FASTA"))),
        .primer_snapshot_alignment(context)),
      tags$section(`aria-labelledby` = "methods-title",
        tags$h2(id = "methods-title", "Methods and references"),
        tags$p(context$metadata$pair_evidence_method),
        tags$p("The selected sequence panel illustrates in silico binding evidence. Assay coverage and PCR performance require separate evidence."),
        tags$ol(class = "references", references),
        if (identical(evidence, "documented_pair") && nzchar(pair_source)) tags$p(
          tags$strong("Assay citation "), pair_source,
          if (nzchar(pair_source_url) && !endsWith(pair_source, pair_source_url)) .primer_snapshot_link(pair_source_url)),
        tags$p(class = "checksum", "Frozen alignment SHA-256 ", tags$code(alignment$artifact_sha256)),
        if (!is.null(alignment$raw_sequences_artifact_sha256)) tags$p(class = "checksum",
          "Frozen raw sequences SHA-256 ", tags$code(alignment$raw_sequences_artifact_sha256))),
      tags$script(type = "application/json", id = "alignment-data",
        htmltools::HTML(.primer_snapshot_json(context))),
      tags$script(htmltools::HTML(.primer_snapshot_script))))
  # htmltools extracts head tags from a page fragment for a separate host.
  paste0("<!doctype html>\n<html lang=\"en\">\n<head>\n", as.character(head),
    "\n</head>\n", as.character(body), "\n</html>")
}

primer_alignment_write_snapshot <- function(context, file) {
  writeLines(enc2utf8(primer_alignment_snapshot_html(context)), file, useBytes = TRUE)
  invisible(file)
}

.primer_snapshot_css <- r"(
  :root { color-scheme: light; --ink: #18252d; --muted: #475962; --line: #cfdbdc;
    --accent: #11675d; --paper: #fff; --mono: ui-monospace, SFMono-Regular, Consolas, monospace; }
  * { box-sizing: border-box; }
  [hidden] { display: none !important; }
  body { background: #edf2f1; color: var(--ink); margin: 0; font: 15px/1.5 system-ui, sans-serif; }
  main { max-width: 72rem; margin: 1.8rem auto; padding: clamp(1rem, 4vw, 3.3rem); background: var(--paper);
    border: 1px solid var(--line); box-shadow: 0 3px 22px #18252d10; }
  .masthead { border-top: 4px solid var(--accent); padding-top: .8rem; }
  .titlebar { display: flex; align-items: center; justify-content: space-between; flex-wrap: wrap; gap: .8rem; }
  .titlebar p { margin: 0; color: var(--accent); font-size: .88rem; font-weight: 680; }
  h1, h2, caption { font-family: Georgia, serif; text-wrap: balance; }
  h1 { margin: .65rem 0 .24rem; font-size: clamp(1.8rem, 5vw, 2.8rem); line-height: 1.12; overflow-wrap: anywhere; }
  h2 { margin: 1.5rem 0 .6rem; font-size: 1.48rem; line-height: 1.25; }
  p { margin: .55em 0; }
  .subtitle, .note, small, .citation-scope, .checksum { color: var(--muted); }
  .context { display: grid; grid-template-columns: repeat(auto-fit, minmax(13rem, 1fr)); gap: .6rem 1.5rem;
    margin: 1rem 0 1.5rem; padding: .85rem 0; border-block: 1px solid var(--line); }
  dt { font-size: .78em; font-weight: 650; color: var(--muted); }
  dd { margin: .18rem 0 0; font-weight: 650; overflow-wrap: anywhere; }
  table { width: 100%; border-collapse: collapse; text-align: left; font-size: .87em; }
  .evidence-table { margin: .85rem 0 1rem; }
  caption { padding-bottom: .3rem; font-size: 1.22em; font-weight: 650; text-align: left; }
  .evidence-table th, .evidence-table td { padding: .45em .54em; vertical-align: top; border-bottom: 1px solid var(--line);
    overflow-wrap: anywhere; }
  .evidence-table thead { color: #194b46; background: #edf5f2; border-block: 1px solid var(--line); }
  .evidence-table tbody th { font-weight: 650; }
  .evidence-table tbody tr:nth-child(even), .alignment-strip .reference-row { background: #f4f7f6; }
  .evidence-table:not(#oligo-table) { table-layout: fixed; }
  #site-table th:nth-child(6), #product-table th:nth-child(5) { width: 25%; }
  #records-table th:first-child { width: 9%; }
  small { display: block; font-size: .92em; font-weight: 400; margin-top: .15em; }
  a { color: var(--accent); overflow-wrap: anywhere; }
  code, textarea { font-family: var(--mono); overflow-wrap: anywhere; }
  .citation-ref { display: inline-block; margin-top: .14em; }
  .alignment-block { overflow-x: auto; margin: 1rem 0; }
  .alignment-strip { width: auto; }
  .alignment-strip caption { font: 650 1em system-ui, sans-serif; padding: .35em .45em; background: #edf5f2; }
  .alignment-strip th, .alignment-strip td { border-bottom: 1px solid var(--line); padding: .24em .45em;
    text-align: left; vertical-align: top; }
  .alignment-strip th { min-width: 9rem; max-width: 14rem; overflow-wrap: anywhere; }
  .alignment-strip small { font-size: .82em; }
  .alignment-strip td { padding-right: 3.7ch; }
  .ruler, .sequence, .ruler-empty { font: 1.02em/1.5 var(--mono); white-space: pre; }
  .ruler { position: relative; height: 1.55em; color: var(--muted); }
  .ruler span { position: absolute; inset-block-start: 0; }
  .ruler span::after { content: ""; display: block; width: 1px; height: .35em; background: currentColor; }
  .ruler-empty { color: var(--muted); }
  .legend { display: flex; flex-wrap: wrap; gap: .35rem .75rem; font-size: .87em; }
  .key { padding: 0 .25em; }
  .gap { color: #51616a; background: #ecf0f2; }
  .ambiguity { color: #57397a; background: #f2eaf7; }
  .difference { color: #793b19; font-weight: 680; background: #fce5d5; }
  .site-forward { border-bottom: 2px solid #167060; }
  .site-reverse { border-bottom: 2px dashed #694688; }
  .references { padding-inline-start: 1.6em; }
  .references li { margin-block: .45em; overflow-wrap: anywhere; }
  .checksum { font-size: .82em; word-break: break-word; }
  button { border: 1px solid #9ab2b1; border-radius: .25rem; background: #f6faf9; color: #164e46;
    font: 650 .88rem/1.25 system-ui, sans-serif; padding: .5rem .7rem; cursor: pointer; }
  button:hover { background: #e4f0ed; }
  details { margin-top: .7rem; border: 1px solid var(--line); border-radius: .25rem; padding: .55rem .7rem; }
  summary { color: var(--accent); cursor: pointer; font-weight: 650; }
  label { display: block; margin: .45rem 0 .25rem; font-weight: 650; }
  textarea { display: block; width: 100%; padding: .5rem; color: var(--ink); border: 1px solid #9ab2b1; font-size: .86rem; }
  .toolbar { display: flex; flex-wrap: wrap; gap: .5rem; margin-top: .6rem; }
  @media (max-width: 40rem) {
    main { margin: 0; border: 0; }
    .evidence-table { font-size: .78em; }
    .evidence-table th, .evidence-table td { padding-inline: .25em; }
  }
  @page { size: landscape; margin: 11mm 12mm; }
  @media print {
    html, body { background: #fff; }
    body { font-size: 9.5pt; }
    main { margin: 0; max-width: none; padding: 0; box-shadow: none; border: 0; }
    .screen-only { display: none !important; }
    h1 { font-size: 22pt; } h2 { font-size: 14pt; }
    h2, caption { break-after: avoid; }
    .masthead { padding-top: .35rem; }
    .context { margin: .38rem 0 .65rem; padding-block: .4rem; }
    .evidence-table { margin-block: .55rem; }
    thead { display: table-header-group; break-after: avoid; }
    tr, .references li { break-inside: avoid; }
    a { color: inherit; text-decoration: none; }
    .alignment-block { overflow: visible; margin-block: .6rem; }
    .alignment-strip { font-size: 8pt; }
    .alignment-strip th { min-width: 30mm; }
    .alignment-strip td { padding-right: 3.7ch; }
    .site-forward, .site-reverse, .ruler span::after { print-color-adjust: exact; }
  }
)"

.primer_snapshot_script <- r"(
  const editor = document.getElementById("alignment-editor");
  const checked = editor.value;
  const showAction = (id, action) => {
    const button = document.getElementById(id);
    button.addEventListener("click", action);
    button.hidden = false;
  };
  showAction("print-snapshot", () => window.print());
  showAction("reset-draft", () => {
    editor.value = checked;
    editor.focus();
  });
  showAction("save-draft", () => {
    const contents = editor.value.endsWith("\n") ? editor.value : editor.value + "\n";
    const url = URL.createObjectURL(new Blob([contents], { type: "text/plain;charset=utf-8" }));
    const download = document.createElement("a");
    download.href = url;
    download.download = "alignment-draft.fasta";
    document.body.append(download);
    download.click();
    download.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  });
)"
