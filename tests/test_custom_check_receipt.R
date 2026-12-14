#!/usr/bin/env Rscript
library(shiny)
source("R/custom_check_receipt.R")
invisible(parse("app.R"))

markers <- data.frame(marker_id = "COI", reference_version = "mock-reference.1")
release <- "mock-release-1"
mock_entry <- function(id, name) list(
  pair_name = name, marker_id = "COI", coi_reference_version = release,
  geometry = data.frame(pair_id = id, marker_id = "COI", reference_accession = "mock-reference.1"),
  primers = list(sequence = "PRIVATE_PAYLOAD"),
  expanded_scores_path = "PRIVATE_PATH",
  expanded_overall = list(reference_suitable = FALSE, reference_limitation_reason = "Panel incomplete"),
  pair_order_support = data.frame(order = c("Group A", "Group B", "Hidden"),
    n_templates = c(9, 3, 100), n_pair_available = c(6, 2, 0), n_pair_supported = c(4, 1, 0))
)
one <- mock_entry("CUSTOM_1", 'Müller & <test> "α"\nStatus forged')
one$order_scores <- data.frame(n_templates=4L, n_pair_scorable=3L)
one$pair_template_scores <- data.frame(pair_scorable=c(TRUE,FALSE,TRUE,TRUE),
                                      perfect_match_pair=c(TRUE,FALSE,FALSE,TRUE))
stopifnot(grepl("2 had no mismatches and 1 had at least", custom_record_summary(one)))
broken <- one
broken$order_scores$n_pair_scorable <- 2L
stopifnot(is.null(custom_record_summary(broken)))
two <- mock_entry("CUSTOM_2", "Second entry")
two$pair_order_support <- NULL
checks <- list(CUSTOM_1 = one, CUSTOM_2 = two)
has <- function(lines, value) any(grepl(value, lines, fixed = TRUE))
lines <- custom_receipt_text(one, as.POSIXct("2026-12-14 08:15:00", tz = "UTC"))
stopifnot(has(lines, "2026-12-14 08:15"), has(lines, 'Müller & <test> \\"α\\"\\nStatus forged'),
          !any(startsWith(lines, "Status forged")), has(lines, "Panel incomplete"),
          has(lines, "6 evaluable, 3 unavailable, 4 supported"), !has(lines, "Hidden"),
          has(lines, "5 of 8 evaluable"), has(lines, "Unavailable           4"))
incomplete <- one
incomplete$pair_order_support$n_templates[1] <- NA
stopifnot(has(custom_receipt_text(incomplete), "counts unavailable"),
          is.null(custom_receipt_selection(checks, "CUSTOM_1", "CUSTOM_1", two, NULL, markers)),
          is.null(custom_receipt_selection(checks, "CUSTOM_1", "CUSTOM_1", two, release,
                                            transform(markers, reference_version = "different"))))

server <- function(input, output, session) {
  queue <- reactiveVal(list())
  choice <- reactiveVal(NULL)
  last <- reactiveVal(NULL)
  panel <- reactiveVal(list(version = release))
  custom_receipt_server(input, output, queue, choice, last, panel, markers)
}
testServer(server, {
  session$setInputs(custom_diagnostic_select = "CUSTOM_1")
  stopifnot(is.null(output$custom_receipt_button))
  queue(checks)
  last(two)
  choice("CUSTOM_1")
  session$flushReact()
  file_lines <- readLines(output$custom_receipt_CUSTOM_1, encoding = "UTF-8")
  stopifnot(has(readLines(output$quick_receipt_CUSTOM_1), "2 had no mismatches"),
            has(file_lines, "Total template rows   4"),
            has(file_lines, "Evaluable rows        3"),
            has(file_lines, "Missing data          1"))
  stopifnot(has(output$custom_receipt_button$html, "custom_receipt_CUSTOM_1"),
            has(file_lines, "mock-reference.1"), has(file_lines, release),
            has(file_lines, "Animal COI"), has(file_lines, "Müller"),
            !has(file_lines, "Second entry"), !has(file_lines, "PRIVATE_"))
  blocked <- function(id) {
    tryCatch({ session$getOutput(paste0("custom_receipt_", id)); FALSE },
             shiny.silent.error = function(e) TRUE)
  }
  session$setInputs(custom_diagnostic_select = "CUSTOM_2")
  stopifnot(is.null(output$custom_receipt_button), blocked("CUSTOM_1"),
            is.null(output$custom_quick_receipt))
  choice("CUSTOM_2")
  session$flushReact()
  second <- readLines(output$custom_receipt_CUSTOM_2)
  stopifnot(blocked("CUSTOM_1"), has(second, "Second entry"), has(second, "counts unavailable"),
            !has(second, "Müller"), !has(second, "Group A"))
  last(list(error = "invalid input"))
  session$flushReact()
  stopifnot(is.null(output$custom_receipt_button), blocked("CUSTOM_2"))
  last(two)
  panel(list(version = "another release"))
  session$flushReact()
  stopifnot(is.null(output$custom_receipt_button), blocked("CUSTOM_2"))
  panel(list(version = release))
  queue(list())
  last(NULL)
  choice(NULL)
  session$flushReact()
  stopifnot(is.null(output$custom_receipt_button), blocked("CUSTOM_2"))
})
testServer(server, {
  session$setInputs(custom_diagnostic_select = "CUSTOM_1")
  stopifnot(is.null(output$custom_receipt_button))
})
cat("Custom receipt provenance, escaping, missing evidence and stale downloads passed.\n")
