# The published map, comparison table and evidence view use the same assay IDs.
primerGuidedCoiUI <- function(id, stage) {
  ns <- shiny::NS(id)
  stage <- match.arg(stage, c("compare", "evidence"))
  if (stage == "evidence") return(shiny::uiOutput(ns(stage)))
  shiny::div(id = ns("compare_workspace"),
    shiny::uiOutput(ns("manage")),
    primer_comparison_layout(shiny::uiOutput(ns("compare")),
      shiny::uiOutput(ns("measurements"))),
    shiny::tags$script(shiny::HTML(paste0(
      "(function(id, input) {
        var workspace = document.getElementById(id);
        if (!workspace) return;
        workspace.addEventListener('click', function(event) {
          var add = event.target.closest('[data-compare-add]');
          var remove = event.target.closest('[data-compare-remove]');
          if ((add || remove) && window.Shiny) {
            var pick = workspace.querySelector('[data-compare-candidate]');
            var pair = remove ? remove.dataset.compareRemove : pick && pick.value;
            if (pair) Shiny.setInputValue(input, {pair:pair,
              action:remove ? 'remove' : 'add'}, {priority:'event'});
            return;
          }
          var choice = event.target.closest('[data-coi-guided-pair]');
          if (choice && window.Shiny) {
            Shiny.setInputValue(input, {pair:choice.dataset.coiGuidedPair,
              action:choice.dataset.coiGuidedAction}, {priority:'event'});
          }
        });
      })(", jsonlite::toJSON(ns("compare_workspace"), auto_unbox = TRUE), ",",
      jsonlite::toJSON(ns("pair"), auto_unbox = TRUE), ");"))))
}

primerGuidedCoiServer <- function(id, rows, components, citations, focus,
    select_pair, open_evidence, fit, marker, folmer_region = NULL,
    active = NULL, evidence_rows = rows,
    remove_pair = NULL, open_full_fit = NULL, alignment_study = NULL,
    has_coi_alignment = function(pair_id) FALSE, available = NULL, add_pair = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    is_active <- function() is.null(active) || isTRUE(active())
    coordinate_marker <- function() if (is.function(marker)) marker() else marker
    format_bp <- function(value) {
      if (is.na(value)) "—" else format(value, big.mark = ",", trim = TRUE)
    }
    reference_span <- function(start, end) {
      if (anyNA(c(start, end))) "—" else paste0(format_bp(start), "–", format_bp(end))
    }
    table_ui <- function(headers, body, class = "table table-sm") {
      shiny::div(class = "explore-table-wrap", shiny::tags$table(class = class,
        shiny::tags$thead(shiny::tags$tr(lapply(headers, function(label)
          shiny::tags$th(scope = "col", label)))),
        shiny::tags$tbody(body)))
    }
    citation_link <- function(ref) {
      if (!is.na(ref$url) && nzchar(ref$url))
        shiny::tags$a(href = ref$url, target = "_blank", rel = "noopener", ref$short_citation)
      else ref$short_citation
    }
    assay_row <- shiny::reactive({
      shiny::req(is_active())
      assay <- evidence_rows()
      assay[assay$pair_id %in% focus(), , drop = FALSE]
    })
    oligo_rows <- shiny::reactive({
      assay <- assay_row()
      oligos <- components()
      oligos <- oligos[oligos$pair_id %in% assay$pair_id, , drop = FALSE]
      oligos[order(match(oligos$direction, c("forward", "reverse"))), , drop = FALSE]
    })
    sources <- shiny::reactive({
      oligos <- oligo_rows()
      citations[citations$key %in% oligos$source_key, , drop = FALSE]
    })
    fit_result <- shiny::reactive({
      pair <- assay_row()
      shiny::req(nrow(pair) == 1L)
      oligos <- oligo_rows()
      for (direction in c("forward", "reverse")) {
        sequence <- unique(oligos$sequence[oligos$direction %in% direction])
        pair[[paste0(direction, "_sequence")]] <- if (length(sequence) == 1L) sequence else NA_character_
      }
      fit(pair)
    })

    # Offer only rows on this map. Filter changes can hide a chosen pair
    # without removing it from the comparison or its downloads.
    output$manage <- shiny::renderUI({
      shiny::req(is_active(), !is.null(available), !is.null(add_pair))
      picked <- rows()
      candidates <- available()
      candidates <- candidates[!candidates$pair_id %in% picked$pair_id, , drop = FALSE]
      candidates <- candidates[order(candidates$pair_label), , drop = FALSE]
      shiny::div(class = "guided-pair-editor",
        if (nrow(candidates)) shiny::div(class = "guided-add-row",
          shiny::tags$select(class = "form-select", `data-compare-candidate` = "",
            `aria-label` = "Available pairs from the map",
            lapply(seq_len(nrow(candidates)), function(i)
              shiny::tags$option(value = candidates$pair_id[i], candidates$pair_label[i]))),
          shiny::tags$button(type = "button", class = "btn btn-primary",
            `data-compare-add` = "", "Add pair"))
        else shiny::p(class = "atlas-context-line",
          "No other pairs are visible. Change the filters in Overview to see more."),
        if (nrow(picked) && !is.null(remove_pair))
          shiny::div(class = "guided-picked", role = "group", `aria-label` = "Pairs in this comparison",
            lapply(seq_len(nrow(picked)), function(i) {
              label <- picked$pair_label[i]
              shiny::tags$button(type = "button", `data-compare-remove` = picked$pair_id[i],
                `aria-label` = paste("Remove", label, "from comparison"),
                label, shiny::span(`aria-hidden` = "true", "×"))
            })))
    })
    shiny::observeEvent(input$pair, {
      event <- input$pair
      shiny::req(is_active(), is.list(event), is.character(event$pair), length(event$pair) == 1L)
      if (identical(event$action, "add")) {
        shiny::req(!is.null(available), !is.null(add_pair),
          event$pair %in% available()$pair_id, !event$pair %in% rows()$pair_id)
        add_pair(event$pair)
        return()
      }
      shiny::req(event$pair %in% rows()$pair_id)
      if (identical(event$action, "inspect")) {
        select_pair(event$pair)
        open_evidence()
      } else if (identical(event$action, "remove") && !is.null(remove_pair)) {
        remove_pair(event$pair)
      }
    })
    shiny::observeEvent(input$map_pair, {
      pair <- input$map_pair$pair
      shiny::req(is_active(), is.character(pair), length(pair) == 1L, pair %in% rows()$pair_id)
      select_pair(pair)
    })
    # Publication alignment hook for a provider tied to the focused assay.
    if (!is.null(alignment_study)) primerAlignmentExportServer("alignment", shiny::reactive({
      pair <- assay_row()
      if (nrow(pair) != 1L) return(NULL)
      alignment_study(pair, oligo_rows(), sources())
    }))
    if (!is.null(open_full_fit)) shiny::observeEvent(input$full_fit, {
      assay <- assay_row()
      shiny::req(nrow(assay) == 1L)
      open_full_fit(assay$pair_id)
    })
    output$compare <- shiny::renderUI({
      shiny::req(is_active())
      compare <- rows()
      reference <- coordinate_marker()
      if (!nrow(compare)) return(shiny::tagList(
        shiny::p(class = "atlas-context-line",
          "Add a pair here or select a bar in Overview. Choose two or more pairs to compare their positions and lengths."),
        shiny::tags$button(type = "button", class = "btn btn-outline-primary btn-sm",
          `data-investigation-stage` = "overview", "Choose pairs in Overview")))
      selected <- focus()
      selected_row <- compare[compare$pair_id %in% selected, , drop = FALSE]
      width <- if (is.null(input$width)) 800 else input$width
      shiny::tagList(
        shiny::p(class = "atlas-context-line",
          nrow(compare), if (nrow(compare) == 1L) " pair" else " pairs",
          " from Overview on ", reference$coordinate_reference,
          ". Select a bar, then open Evidence for its binding sites and sources."),
        if (nrow(selected_row) == 1L) shiny::div(class = "atlas-card-actions",
          shiny::tags$button(type = "button", class = "btn btn-primary btn-sm",
            `data-coi-guided-pair` = selected_row$pair_id, `data-coi-guided-action` = "inspect",
            paste("Evidence for", selected_row$pair_label))),
        primer_overview_map(compare, components(), reference, citations = citations,
          domain = if (reference$marker_id != "COI") c(1L, reference$reference_length),
          folmer_region = folmer_region, active_pair_id = selected,
          pair_click_input = ns("map_pair"), export_scope = "Current comparison",
          viewport_width = width, comparison = TRUE))
    })
    output$measurements <- shiny::renderUI({
      shiny::req(is_active())
      compare <- rows()
      if (!nrow(compare)) return(shiny::p("Select a pair in Overview to see its measurements and sources."))
      selected <- focus()
      oligos <- components()
      shiny::tags$table(class = "table table-sm primer-side-table",
        shiny::tags$thead(shiny::tags$tr(
          shiny::tags$th(scope = "col", "Pair and sources"),
          shiny::tags$th(scope = "col", "Reference and lengths"))),
        shiny::tags$tbody(lapply(seq_len(nrow(compare)), function(index) {
          pair <- compare[index, , drop = FALSE]
          active_row <- pair$pair_id %in% selected
          pair_oligos <- oligos[oligos$pair_id %in% pair$pair_id, , drop = FALSE]
          refs <- citations[citations$key %in% pair_oligos$source_key, , drop = FALSE]
          shiny::tags$tr(class = if (active_row) "is-selected" else NULL,
            shiny::tags$th(scope = "row",
              shiny::tags$button(type = "button", class = "explore-pair-choice",
                `data-coi-guided-pair` = pair$pair_id,
                `data-coi-guided-action` = "inspect",
                `aria-label` = paste("Open evidence for", pair$pair_label),
                `aria-current` = if (active_row) "true" else NULL,
                pair$pair_label),
              shiny::div(class = "primer-side-meta", paste(pair$forward_primer, "+", pair$reverse_primer)),
              if (isTRUE(pair$outside_overview)) shiny::div(class = "primer-side-meta",
                "Outside current overview filters"),
              shiny::div(class = "primer-side-meta",
                if (nrow(refs)) lapply(seq_len(nrow(refs)), function(i)
                  shiny::div(citation_link(refs[i, , drop = FALSE])))
                else "Source unavailable"),
              if (!is.null(remove_pair)) shiny::tags$button(type = "button",
                class = "btn btn-outline-secondary btn-sm",
                `data-coi-guided-pair` = pair$pair_id, `data-coi-guided-action` = "remove",
                `aria-label` = paste("Remove", pair$pair_label, "from Compare"), "Remove")),
            shiny::tags$td(
              shiny::div(pair$reference_accession),
              shiny::div(reference_span(pair$pair_start, pair$pair_end), "bp"),
              shiny::div(format_bp(pair$aligned_amplicon_bp), "bp with primers"),
              shiny::div(format_bp(pair$targeted_region_bp), "bp between sites")))
        })))
    })

    output$evidence <- shiny::renderUI({
      pair <- assay_row()
      if (nrow(pair) != 1L) return(shiny::p(class = "atlas-context-line",
        paste("Select a", if (coordinate_marker()$marker_id == "COI") "COI pair" else "pair",
          "on the overview or in Compare to inspect its evidence.")))
      oligos <- oligo_rows()
      refs <- sources()
      evaluated <- fit_result()
      shiny::tagList(
        shiny::h3(pair$pair_label),
        shiny::p(class = "atlas-context-line", "Coordinate reference ", pair$reference_accession,
          " · ", reference_span(pair$pair_start, pair$pair_end), " bp",
          " · ", format_bp(pair$aligned_amplicon_bp), " bp including primers",
          " · ", format_bp(pair$targeted_region_bp), " bp between primer sites"),
        if ("forward_mismatches" %in% names(pair) && is.finite(pair$forward_mismatches))
          shiny::p(class = "atlas-context-line", pair$placement_status),
        if (nrow(oligos)) table_ui(c("Primer", "Sequence (5′→3′)", "Reference binding site (bp)"),
          lapply(seq_len(nrow(oligos)), function(index) {
            oligo <- oligos[index, , drop = FALSE]
            direction <- oligo$direction
            shiny::tags$tr(
              shiny::tags$th(scope = "row", oligo$primer_name, " · ", direction),
              shiny::tags$td(shiny::tags$code(oligo$sequence)),
              shiny::tags$td(reference_span(pair[[paste0(direction, "_start")]],
                pair[[paste0(direction, "_end")]]),
                if ("evidence_note" %in% names(oligo) && isTRUE(nzchar(oligo$evidence_note, keepNA = TRUE)))
                  shiny::div(class = "primer-side-meta", oligo$evidence_note,
                    if ("verification_url" %in% names(oligo) &&
                        isTRUE(nzchar(oligo$verification_url, keepNA = TRUE)))
                      shiny::tags$a(href = oligo$verification_url, target = "_blank",
                        rel = "noopener", "Verify published sequence"))))
          })),
        if (!is.null(alignment_study)) shiny::uiOutput(ns("alignment-controls")) else shiny::tagList(
          shiny::h4("Reference alignment"),
          shiny::p(class = "atlas-context-line",
            if (coordinate_marker()$marker_id != "COI")
              "This assay view uses a single coordinate sequence."
            else if (identical(pair$pair_id, "BEEPRIME"))
              "BeePrime uses a separate study reference. The general COI alignment download does not apply."
            else if (has_coi_alignment(pair$pair_id))
              paste0("In Reference library → Animal COI, select ", pair$pair_label,
                " and check the filters. Open Sources and downloads → Exact aligned FASTA for the matching records.")
            else "This reference has no downloadable alignment for the selected assay.")),
        shiny::h4("Taxonomic fit"),
        if (!is.null(open_full_fit) && coordinate_marker()$marker_id == "COI")
          shiny::div(class = "atlas-card-actions mb-3",
            shiny::actionButton(ns("full_fit"), "Open COI mismatch overview",
              class = "btn-outline-primary btn-sm")),
        if (nzchar(evaluated$scope)) shiny::p(class = "atlas-context-line",
          shiny::strong(evaluated$scope),
          if (nzchar(evaluated$version)) paste0(" · ", evaluated$version),
          if (is.finite(evaluated$n_references)) paste0(" · ",
            format_bp(evaluated$n_references), " retained records")),
        if (isTRUE(evaluated$available)) shiny::tagList(
          shiny::p(class = "atlas-context-line", evaluated$method),
          table_ui(names(evaluated$summary), lapply(seq_len(nrow(evaluated$summary)), function(index) {
            row <- evaluated$summary[index, , drop = FALSE]
            shiny::tags$tr(lapply(row, function(value) shiny::tags$td(
              if (is.numeric(value)) format_bp(value) else value)))
          }))) else shiny::p(class = "atlas-context-line", evaluated$reason),
        shiny::h4("Primer sources"),
        if (nrow(refs)) shiny::tags$ul(lapply(seq_len(nrow(refs)), function(index) {
          ref <- refs[index, , drop = FALSE]
          shiny::tags$li(citation_link(ref), " · ", ref$title)
        })) else shiny::p(class = "atlas-context-line", "No published primer source is attached to this pair."),
        shiny::div(class = "atlas-card-actions",
          shiny::downloadButton(ns("download"), "Download cited evidence", class = "btn-primary btn-sm")))
    })
    output$download <- shiny::downloadHandler(
      filename = function() paste0("primer-atlas-", assay_row()$pair_id, "-evidence.zip"),
      contentType = "application/zip",
      content = function(file) {
        pair <- assay_row()
        shiny::req(nrow(pair) == 1L)
        evaluated <- fit_result()
        folder <- tempfile("primer-atlas-coi-")
        dir.create(folder)
        on.exit(unlink(folder, recursive = TRUE), add = TRUE)
        write_csv <- function(data, name) utils::write.csv(data, file.path(folder, name),
          row.names = FALSE, na = "")
        write_csv(pair, "assay.csv")
        write_csv(oligo_rows(), "primers.csv")
        write_csv(sources(), "citations.csv")
        if (isTRUE(evaluated$available)) write_csv(evaluated$summary, "taxonomic-fit.csv")
        writeLines(c(
          paste("Coordinate reference", pair$reference_accession),
          "Assay coordinates are one-based inclusive reference bases.",
          "Product length includes both primers. Between-sites length excludes both binding sites.",
          paste("Evaluation cohort", evaluated$scope),
          paste("Evaluation release", evaluated$version),
          evaluated$method, evaluated$reason
        ), file.path(folder, "METHODS.txt"))
        zip::zipr(file, list.files(folder, full.names = TRUE), root = folder, include_directories = FALSE)
      })
    invisible(list(assay = assay_row, fit = fit_result))
  })
}
