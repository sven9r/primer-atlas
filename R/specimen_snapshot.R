# A fixed, public metadata inventory. The active scoring panel can change
# during a session without changing these counts or their source.
specimen_snapshot_ui <- function(id, rows) {
  ns <- shiny::NS(id)
  labels <- function(x) {
    counts <- table(x)
    setNames(names(counts), paste0(names(counts), " · ", format(as.integer(counts), big.mark = ",", trim = TRUE)))
  }
  shiny::div(class = "atlas-review",
    shiny::h3("COI specimen origins"),
    shiny::p("19 November 2026 · ", format(nrow(rows), big.mark = ","), " retained GenBank records. ",
      "This fixed inventory is independent of the current analysis reference. Only submitted coordinates appear on the map."),
    shiny::fluidRow(
      shiny::column(4, shiny::selectizeInput(ns("country"), "Country or territory",
        choices = c("All countries and unknowns" = "*", labels(rows$country_or_territory)),
        selected = "Madagascar")),
      shiny::column(4, shiny::selectizeInput(ns("group"), "Group",
        choices = c("All groups" = "*", sort(unique(rows$target_group))))),
      shiny::column(4, shiny::selectizeInput(ns("species"), "Reported organism", choices = c("All organisms" = "*")))),
    shiny::div(class = "atlas-review-summary", shiny::textOutput(ns("coverage"))),
    shiny::uiOutput(ns("map")),
    shiny::uiOutput(ns("context")),
    shiny::tags$details(shiny::tags$summary("Sources and limits"),
      shiny::p("Country counts cover the full inventory. Multiple records may share a specimen or collection site. ",
        "Country and locality labels come from archived ",
        shiny::tags$a("GenBank records", href = "https://www.ncbi.nlm.nih.gov/nuccore/"), "."),
      shiny::p("Selected names with a reviewed match link to the ",
        shiny::tags$a("GBIF Backbone Taxonomy", href = "https://doi.org/10.15468/39omei"),
        " (GBIF Secretariat, CC BY 4.0). External observations cannot establish an individual specimen’s origin.")))
}

specimen_snapshot_server <- function(id, rows) {
  keys <- read.csv("data/catalog/gbif_species_links_20261214.csv", colClasses = "character")
  stopifnot(nrow(keys) == 170L, !anyDuplicated(keys$organism), all(grepl("^[0-9]+$", keys$gbif_key)))
  shiny::moduleServer(id, function(input, output, session) {
    subset_rows <- shiny::reactive({
      shiny::req(input$country, input$group)
      rows[(input$country == "*" | rows$country_or_territory %in% input$country) &
           (input$group == "*" | rows$target_group %in% input$group), , drop = FALSE]
    })
    shiny::observe({
      organisms <- sort(unique(subset_rows()$organism))
      choices <- c("All organisms" = "*", organisms[!is.na(organisms) & nzchar(organisms)])
      selected <- shiny::isolate(input$species)
      shiny::updateSelectizeInput(session, "species", choices = choices,
        selected = if (isTRUE(selected %in% choices)) selected else "*", server = TRUE)
    })
    shown <- shiny::reactive({
      x <- subset_rows()
      if (is.null(input$species) || input$species == "*") x else x[x$organism %in% input$species, , drop = FALSE]
    })
    output$coverage <- shiny::renderText({
      x <- shown()
      if (!nrow(x)) return("No records match these filters. Try another group or country.")
      paste(paste(format(c(nrow(x), reference_origin_counts(x)), big.mark = ",", trim = TRUE),
                  c("records", "with coordinates", "locality only", "country only", "unknown")), collapse = " · ")
    })
    output$map <- shiny::renderUI({
      x <- shown()
      if (!nrow(x)) return(NULL)
      points <- data.frame(latitude = x$latitude, longitude = x$longitude,
                           group = "Origin", label = x$normalized_location)
      reference_origin_world_map(points, basemap_url = atlas_asset_url("world-origin-basemap.svg"))
    })
    output$context <- shiny::renderUI({
      x <- shown()
      if (!nrow(x) || is.null(input$species) || input$species == "*") return(NULL)
      key <- keys$gbif_key[keys$organism %in% input$species & keys$target_group %in% x$target_group]
      if (length(key) != 1L) return(NULL)
      shiny::p(shiny::tags$a(paste("View", input$species, "on GBIF"),
        href = paste0("https://www.gbif.org/species/", key), target = "_blank", rel = "noopener noreferrer"),
        " · Worldwide occurrence context opens separately.")
    })
  })
}
