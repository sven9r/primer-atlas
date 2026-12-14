# Fixed family-level counts. No current-release dependency or live lookup.
family_gap_root <- "data/pinned/COI/family-review-20261214"
family_gap_load <- function(root = getwd()) {
  folder <- file.path(root, family_gap_root)
  m <- jsonlite::read_json(file.path(folder, "manifest.json"))
  if (!identical(m$schema, 1L) || !identical(m$review_date, "2026-12-14") ||
      !identical(m$origins, "20261119-coi-family-inventory-qa") ||
      !identical(m$inventory, "coi-family-v1-8bff9461e4501607") ||
      !identical(m$rows, 2230L)) stop("Wrong family review cohort")
  path <- file.path(folder, "families.csv")
  if (!identical(m$sha256, "4bb8933b06a10c35f8568fcbb5f4e5234ba799d779034a1f8cb2952a58a7cabb") ||
      !identical(digest::digest(file = path, algo = "sha256", serialize = FALSE), m$sha256))
    stop("Unexpected family review digest")
  x <- read.csv(path, stringsAsFactors = FALSE, na.strings = character(), fileEncoding = "UTF-8")
  stopifnot(nrow(x) == m$rows, !anyDuplicated(x$family_taxid), sum(x$verified) == 11711L)
  x
}

family_gap_filter <- function(x, gap, group, label) {
  keep <- switch(gap,
    missing = x$verified == 0,
    lead = x$verified == 0 & (x$matched + x$proposed > 0),
    nolead = x$verified == 0 & (x$matched + x$proposed == 0),
    sparse = x$verified %in% 1:2,
    origin = x$verified > 0 & x$with_origin == 0,
    point = x$verified > 0 & x$with_coordinates == 0,
    repair = x$proposed > 0,
    all = rep(TRUE, nrow(x)), stop("Unknown gap filter"))
  if (group != "*") keep <- keep & x$group == group
  if (label != "*") {
    keep <- keep & vapply(strsplit(x$matched_labels, " | ", fixed = TRUE),
      function(v) label %in% v, logical(1))
  }
  x <- x[keep, ]
  x[order(-x$proposed, -x$matched_distinct_pairs, -x$matched, x$family), ]
}

family_gap_ui <- function(id, x) {
  ns <- shiny::NS(id)
  labels <- sort(unique(unlist(strsplit(x$matched_labels, " | ", fixed = TRUE))))
  shiny::div(class = "atlas-review",
    shiny::h3("Which families are missing?"),
    shiny::p("Fixed November 2026 COI inventory · 2,230 families. This review from 14 December 2026 stays the same when the active reference changes."),
    shiny::fluidRow(
      shiny::column(4, shiny::selectInput(ns("gap"), "Coverage", c(
        "Missing with leads" = "lead", "All missing" = "missing", "Missing without leads" = "nolead",
        "One or two records" = "sparse", "No reported origin" = "origin",
        "No coordinates" = "point", "Proposed repairs" = "repair", "All families" = "all"))),
      shiny::column(4, shiny::selectInput(ns("group"), "Group", c("All groups" = "*", sort(unique(x$group))))),
      shiny::column(4, shiny::selectInput(ns("label"), "Candidate origin", c("All labels" = "*", labels)))),
    shiny::div(class = "atlas-review-summary", shiny::textOutput(ns("summary"))),
    shiny::p("Origin filters select families. Counts for each family include all origins. A family can have both a repair and archive candidates."),
    shiny::downloadButton(ns("csv"), "Download families"),
    DT::DTOutput(ns("families"), fill = FALSE),
    shiny::h4("How to read the evidence"),
    shiny::p("Verified counts use assigned, marker-verified records in the November inventory. Repairs are proposed family assignments for records already in that cohort."),
    shiny::p("Candidates come from the separate Gurten collection. Accession versions and taxonomy agree with ENA and the archived family inventory. The Atlas has not verified these candidates for inclusion. Points count distinct reported coordinate pairs among candidates. Repeated coordinates and shared studies can limit comparisons."),
    shiny::p("Reported countries, territories and oceans describe specimen origins. Blank labels indicate missing origin information. Sources include NCBI Taxonomy, GenBank, ENA and Gurten et al. ",
      shiny::tags$a(href = "https://doi.org/10.3897/mbmg.10.183708.suppl5", target = "_blank", rel = "noopener", "Supplement 5"),
      " and ", shiny::tags$a(href = "https://doi.org/10.3897/mbmg.10.183708.suppl8", target = "_blank", rel = "noopener", "Supplement 8"), "."))
}

family_gap_server <- function(id, x, family_query = function() "") {
  shiny::moduleServer(id, function(input, output, session) {
    rows <- shiny::reactive({
      shiny::req(input$gap, input$group, input$label)
      selected <- family_gap_filter(x, input$gap, input$group, input$label)
      query <- tolower(trimws(family_query()))
      if (length(query) && nzchar(query)) {
        selected <- selected[grepl(query, tolower(selected$family), fixed = TRUE), ]
      }
      selected
    })
    output$summary <- shiny::renderText({
      d <- rows()
      sprintf("%s families selected · %s with repairs · %s with archive candidates · %s with candidate coordinates",
        format(nrow(d), big.mark = ","), sum(d$proposed > 0), sum(d$matched > 0), sum(d$matched_distinct_pairs > 0))
    })
    output$families <- DT::renderDT({
      d <- rows()
      DT::datatable(data.frame(Family = d$family, Group = d$group, Verified = d$verified,
          "Proposed repairs" = d$proposed, "Archive candidates" = d$matched, Points = d$matched_distinct_pairs,
          "Candidate origins" = d$matched_labels, "Verified origins" = d$origin_labels,
          check.names = FALSE), rownames = FALSE, selection = "none", escape = TRUE,
        options = list(order = list(), scrollX = TRUE, pageLength = 10, searching = FALSE,
                       language = list(emptyTable = "No families match these filters.")))
    })
    output$csv <- shiny::downloadHandler("primer-atlas-family-gaps-2026-12-14.csv",
      function(file) write.csv(rows(), file, row.names = FALSE, na = ""))
  })
}
