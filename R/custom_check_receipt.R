# The diagnostics can fall back to the last entry. A download must never do so.
custom_receipt_selection <- function(collection, selected, displayed, latest, release, markers) {
  if (!is.character(selected) || length(selected) != 1L || is.na(selected) ||
      !identical(selected, displayed) || !selected %in% names(collection) ||
      is.null(latest) || !is.null(latest$error) ||
      !isTRUE(latest$geometry$pair_id %in% names(collection))) return(NULL)

  entry <- collection[[selected]]
  if (!is.null(entry$error) || !identical(entry$geometry$pair_id, selected) ||
      !identical(entry$geometry$marker_id, entry$marker_id) ||
      !isTRUE(entry$marker_id %in% c("COI", "ITS_FUNGAL"))) return(NULL)
  reference <- markers$reference_version[markers$marker_id == entry$marker_id]
  if (length(reference) != 1L || is.na(reference) || !nzchar(reference) ||
      !identical(reference, entry$geometry$reference_accession)) return(NULL)
  if (identical(entry$marker_id, "COI") &&
      (length(release) != 1L || is.na(release) || !nzchar(release) ||
       !identical(entry$coi_reference_version, release))) return(NULL)
  entry
}

# Report the saved COI flags only when they reconcile with the displayed totals.
custom_record_summary <- function(entry) {
  if (!identical(entry$marker_id, "COI")) return(NULL)
  x <- entry$pair_template_scores
  groups <- entry$order_scores
  if (!is.data.frame(x) || !nrow(x) || !is.data.frame(groups) ||
      !all(c("pair_scorable", "perfect_match_pair") %in% names(x)) ||
      !all(c("n_templates", "n_pair_scorable") %in% names(groups)) ||
      !is.logical(x$pair_scorable) || anyNA(x$pair_scorable) ||
      !is.logical(x$perfect_match_pair) ||
      !isTRUE(nrow(x) == sum(groups$n_templates)) ||
      !isTRUE(sum(x$pair_scorable) == sum(groups$n_pair_scorable))) return(NULL)
  matched <- x$perfect_match_pair[x$pair_scorable]
  if (!length(matched) || anyNA(matched)) return(NULL)
  sprintf("Among evaluable rows, %s had no mismatches and %s had at least one mismatch.",
          format(sum(matched), big.mark = ","), format(sum(!matched), big.mark = ","))
}

custom_receipt_text <- function(entry, exported = Sys.time()) {
  # Quote each field on one line, including embedded quotes and line breaks.
  label <- function(x) {
    if (length(x) != 1L || is.na(x) || !nzchar(trimws(x))) return("Not reported")
    encodeString(gsub("[\u2028\u2029\u202a-\u202e\u2066-\u2069]", " ", enc2utf8(x)), quote = '"')
  }
  coi <- identical(entry$marker_id, "COI")
  lines <- c(
    "Primer Atlas | Custom check",
    paste("Exported (UTC)    ", format(exported, "%Y-%m-%d %H:%M", tz = "UTC")),
    paste("Entry             ", label(entry$pair_name)),
    paste("Session entry ID  ", label(entry$geometry$pair_id)),
    paste("Marker            ", if (coi) "Animal COI" else "Fungal ITS (ITS_FUNGAL)"),
    paste("Reference         ", label(entry$geometry$reference_accession)),
    paste("Reference release ", if (coi) label(entry$coi_reference_version) else
      "Pilot coordinate reference only. No panel release recorded."),
    "Status             Accepted and added to the session map",
    if (coi) paste("Expected group    ", label(entry$target_order)),
    if (any(c(entry$equally_best_pair_count, entry$forward_equally_best_count,
              entry$reverse_equally_best_count) > 1, na.rm = TRUE))
      "Placement warning  Multiple placements tied for best.",
    ""
  )
  rows <- entry$pair_order_support
  summary <- custom_record_summary(entry)
  if (!is.null(summary)) {
    counts_total <- sum(entry$order_scores$n_templates)
    counts_readable <- sum(entry$order_scores$n_pair_scorable)
    lines <- c(lines, "Installed COI order alignments, all groups",
      sprintf("Total template rows   %d", counts_total),
      sprintf("Evaluable rows        %d", counts_readable),
      sprintf("Missing data          %d", counts_total - counts_readable),
      summary, "", "The placement diagnostics below have their own group and availability criteria.")
  }
  counts <- c("n_templates", "n_pair_available", "n_pair_supported")
  valid <- function(x) is.numeric(x) && all(is.finite(x) & x >= 0 & x == floor(x))
  if (!coi) {
    lines <- c(lines, "Only the coordinate reference was checked. Group counts are unavailable.")
  } else if (is.data.frame(rows) && all(c("order", counts) %in% names(rows)) &&
             all(vapply(rows[counts], valid, logical(1))) &&
             all(rows$n_pair_supported <= rows$n_pair_available &
                 rows$n_pair_available <= rows$n_templates) && any(rows$n_pair_available > 0)) {
    # Match the group scope of custom_location_detail, including its omissions.
    rows <- rows[rows$n_pair_available > 0, , drop = FALSE]
    available <- sum(rows$n_pair_available)
    inspected <- sum(rows$n_templates)
    lines <- c(lines,
      "COI placement diagnostics",
      "Only groups displayed with at least one evaluable record are included.",
      sprintf("Records inspected     %d", inspected),
      sprintf("Evaluable             %d (both sites available)", available),
      sprintf("Unavailable           %d (one or both sites missing)", inspected - available),
      sprintf("Pair supported        %d of %d evaluable records", sum(rows$n_pair_supported), available),
      "",
      sprintf("%s | %d evaluable, %d unavailable, %d supported",
              vapply(rows$order, label, character(1)), rows$n_pair_available,
              rows$n_templates - rows$n_pair_available, rows$n_pair_supported),
      "Counts describe alignment records. A species may occur more than once."
    )
  } else {
    lines <- c(lines, "COI group counts unavailable. Missing evidence does not mean zero support.")
  }
  c(lines, "", "Evidence limits",
    if (!isTRUE(entry$expanded_overall$reference_suitable))
      paste("Expanded evidence unavailable or limited.", label(entry$expanded_overall$reference_limitation_reason)),
    "Reference compatibility alone cannot establish specificity or amplification success.")
}

custom_receipt_server <- function(input, output, collection, selected, latest, reference, markers) {
  current <- shiny::reactive({
    custom_receipt_selection(collection(), selected(), input$custom_diagnostic_select,
                             latest(), reference()$version, markers)
  })
  # Bind the URL to the session entry so a previous link cannot switch records.
  button_id <- function(id, quick = FALSE) paste0(if (quick) "quick_receipt_" else "custom_receipt_", id)
  register <- function(id, quick = FALSE) {
    force(id)
    output[[button_id(id, quick)]] <- shiny::downloadHandler(
      filename = paste0("primer-atlas-", id, ".txt"),
      contentType = "text/plain; charset=UTF-8",
      content = function(file) {
        entry <- current()
        shiny::req(!is.null(entry), identical(entry$geometry$pair_id, id))
        writeLines(enc2utf8(custom_receipt_text(entry)), file, useBytes = TRUE)
      }
    )
  }
  shiny::observeEvent(selected(), {
    register(selected())
    register(selected(), TRUE)
  })
  output$custom_quick_receipt <- shiny::renderUI({
    entry <- current()
    if (is.null(entry)) return(NULL)
    shiny::downloadButton(button_id(entry$geometry$pair_id, TRUE), "Download selected check (.txt)")
  })
  output$custom_receipt_button <- shiny::renderUI({
    entry <- current()
    if (is.null(entry)) return(NULL)
    shiny::downloadButton(button_id(entry$geometry$pair_id), "Download selected check (.txt)")
  })
}
