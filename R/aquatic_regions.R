# Metadata-only snapshot. No fallback to active panels or external downloads.
aquatic_release <- "20261119-coi-family-inventory-qa"
aquatic_snapshot_path <- "data/pinned/COI/aquatic-20261214/taxonomy.csv.gz"
.aquatic_taxonomy_columns <- c("accession", "target_group", "family", "taxid", "species",
                               "organism", "taxonomy_status")
.aquatic_records_sha256 <- "15c4f7876b97ecf2e637531d42879707bc17fbf5c9d90159d3663169bb499ecc"

aquatic_classify <- function(x, evidence) {
  key <- c("target_group", "family", "taxid", "species")
  fields <- c("habitat", "stage", "qualification", "source", "url")
  if (!all(c(key, fields) %in% names(evidence)) || !nrow(evidence) ||
      anyNA(evidence) || any(vapply(evidence, function(v) any(!nzchar(trimws(v))), logical(1))) ||
      anyDuplicated(evidence$taxid) || anyDuplicated(evidence$species) ||
      !all(evidence$habitat %in% c("Freshwater", "Marine", "Mixed")) ||
      !all(startsWith(evidence$url, "https://"))) stop("Invalid aquatic evidence catalog")
  i <- match(x$taxid, evidence$taxid)
  valid <- x$taxonomy_status %in% "resolved" & x$organism == x$species
  for (k in key) valid <- valid & x[[k]] == evidence[[k]][i]
  i[!valid | is.na(valid)] <- NA_integer_
  x[fields] <- evidence[i, fields, drop = FALSE]
  x$habitat[is.na(i)] <- "Unknown"
  x
}

# The public extract contains seven GenBank metadata fields. Check the original
# CSV bytes so gzip implementation and timestamp differences are immaterial.
.aquatic_read_snapshot <- function(path) {
  con <- gzfile(path, "rb")
  on.exit(close(con))
  bytes <- readBin(con, "raw", n = 1175217L + 1L)
  if (!identical(digest::digest(bytes, algo = "sha256", serialize = FALSE),
                 "7434fd6e9ea71362109624afa264a22a877aaaf2193a1f37a772a6782af2b3d7"))
    stop("Unexpected aquatic metadata snapshot digest")
  x <- as.data.frame(readr::read_csv(I(rawToChar(bytes)), na = "", trim_ws = FALSE,
    col_types = readr::cols(.default = readr::col_character())))
  if (!identical(names(x), .aquatic_taxonomy_columns)) stop("Unexpected aquatic metadata fields")
  x
}

.aquatic_full_taxonomy <- function(folder, path) {
  m <- jsonlite::read_json(file.path(folder, "manifest.json"))
  a <- m$coi_retained_state$artifacts
  if (!identical(m$release_version, aquatic_release) ||
      !identical(a$panel_taxonomy$sha256, "85a01b155632f7c454e82973c5ad70a3b41fb0cf7aa0c6bd8ebdd60ee2f1a4f1") ||
      !identical(a$records$sha256, .aquatic_records_sha256))
    stop("Unexpected aquatic cohort")
  if (!identical(atlas_sha256(path), a$panel_taxonomy$sha256)) stop("Unexpected taxonomy digest")
  as.data.frame(readr::read_csv(path, col_select = tidyselect::all_of(.aquatic_taxonomy_columns),
    col_types = readr::cols(.default = readr::col_character()), na = "", trim_ws = FALSE))
}

aquatic_load <- function(root = getwd()) {
  folder <- file.path(root, "data/releases/COI", aquatic_release)
  path <- file.path(folder, "coi_state/data/derived/coi_reference_panel/taxonomy.csv")
  # Never mask an incomplete or damaged full release with the compact extract.
  x <- if (file.exists(file.path(folder, "manifest.json")) || file.exists(path)) {
    .aquatic_full_taxonomy(folder, path)
  } else {
    .aquatic_read_snapshot(file.path(root, aquatic_snapshot_path))
  }
  if (nrow(x) != 12860L || anyNA(x$accession) || anyDuplicated(x$accession)) stop("Invalid cohort")
  g <- .coi_reference_read_geography(root, aquatic_release, .aquatic_records_sha256, x)
  if (is.null(g) || !identical(atlas_sha256(file.path(root, "data/coi_geography",
      aquatic_release, "geography.csv.gz")), "8ae0e1a792acf01dbe96dbf2ab0f20409de02fbdf926b3fe76811acddc7674c2"))
    stop("Missing or unexpected geography")
  x <- cbind(x, g[c("country_or_territory", "locality", "normalized_location", "geographic_resolution",
                    "latitude", "longitude", "source_status")])
  e <- read.csv(file.path(root, "data/catalog/aquatic_species_20261214.csv"), colClasses = "character")
  list(rows = aquatic_classify(x, e), evidence = e)
}

aquatic_compare <- function(x, a, b, scope = "Aquatic", minimum = 5) {
  stopifnot(length(minimum) == 1, is.finite(minimum), minimum >= 1, minimum <= 12860,
    minimum == floor(minimum), length(scope) == 1,
    scope %in% c("All", "Aquatic", "Mixed", "Freshwater", "Marine", "Unknown"))
  regions <- reference_region_subsets(x, a, b)
  if (length(regions$overlap)) stop("Regions overlap. Choose disjoint origins.")
  z <- regions$rows
  if (scope != "All") {
    keep <- if (scope == "Aquatic") z$habitat != "Unknown" else z$habitat == scope
    z <- z[keep, , drop = FALSE]
  }
  resolved <- !is.na(z$family) & nzchar(trimws(z$family))
  counts <- function(mask) table(factor(z$region_subset[mask], levels = c("A", "B")))
  f <- sort(unique(z$family[resolved]))
  tally <- function(side) as.integer(table(factor(z$family[z$region_subset == side], levels = f)))
  families <- data.frame(Family = f, A = tally("A"), B = tally("B"))
  families$Overlap <- with(families, ifelse(A == 0, "B only", ifelse(B == 0, "A only", "Shared")))
  families$Gap_A <- pmax(minimum - families$A, 0)
  families$Gap_B <- pmax(minimum - families$B, 0)
  families <- families[order(families$Overlap != "Shared", families$Family), ]
  list(rows = z, families = families, total = regions$selected_counts,
       selected = counts(rep(TRUE, nrow(z))), unresolved = counts(!resolved))
}

aquatic_regions_ui <- function(id) {
  ns <- shiny::NS(id)
  side <- function(s) shiny::column(4,
    shiny::selectInput(ns(s), paste("Region", s), choices = NULL),
    shiny::selectInput(ns(paste0(s, "_place")), "Reported locality", choices = c("Any" = "*")))
  shiny::div(class = "atlas-review",
    shiny::h3("Aquatic arthropods and regional gaps"),
    shiny::p("Retained GenBank accessions · ", aquatic_release,
      ". The fixed BOLD pilot is separate. Only reported origins enter these comparisons."),
    shiny::textOutput(ns("coverage")),
    shiny::fluidRow(side("A"), side("B"), shiny::column(4,
      shiny::selectInput(ns("scope"), "Habitat evidence",
        c("Aquatic including mixed" = "Aquatic", "Freshwater", "Marine", "Mixed",
          "Unknown", "All retained" = "All")),
      shiny::numericInput(ns("minimum"), "Target records per family per side", 5, 1, 12860, 1))),
    shiny::p("Hawaiʻi requires a US label and explicit state or island locality. Try China and Mongolia for a shared freshwater family."),
    shiny::div(class = "atlas-review-summary", shiny::textOutput(ns("summary"))),
    shiny::p("Gaps count additional accessions to reach your target. Shared family names can hide different species. Records may reflect repeated sampling or a single study. Zeros indicate gaps in this selection. They do not establish absence, range limits or ecological effects."),
    DT::DTOutput(ns("families"), fill = FALSE),
    shiny::h4("Reported origins"),
    DT::DTOutput(ns("records"), fill = FALSE),
    shiny::h4("Habitat evidence across the cohort"),
    shiny::p("Exact species, family, group and taxon ID matches only. Stage and habitat describe species evidence. Individual collection stage and water type remain unknown. Mixed includes changes across stages or salinities. Unknown includes unreviewed and unresolved taxa."),
    shiny::uiOutput(ns("sources")))
}

aquatic_regions_server <- function(id, cohort = aquatic_load()) {
  shiny::moduleServer(id, function(input, output, session) {
    data <- shiny::reactive({
      value <- tryCatch(cohort, error = function(err) NULL)
      shiny::validate(shiny::need(!is.null(value), "Verified November taxonomy and origins are required for this view."))
      value
    })
    output$coverage <- shiny::renderText({
      x <- data()$rows
      sprintf("%d of %d accessions have aquatic evidence. %d have no country or territory label across the full cohort.",
        sum(x$habitat != "Unknown"), nrow(x), sum(is.na(x$country_or_territory)))
    })
    shiny::observe({
      choices <- c("Hawaiʻi (US localities)" = "@HI",
                   sort(reference_region_values(data()$rows$country_or_territory)))
      shiny::updateSelectInput(session, "A", choices = choices, selected = "@HI")
      shiny::updateSelectInput(session, "B", choices = choices, selected = "Madagascar")
    })
    selector <- function(s) {
      place <- paste0(s, "_place")
      region <- shiny::reactive({
        v <- shiny::req(input[[s]])
        if (v == "@HI") list(preset = "hawaii") else list(countries = v)
      })
      locations <- shiny::reactive(do.call(reference_region_localities,
        c(list(rows = data()$rows), region())))
      shiny::observeEvent(locations(), {
        shiny::updateSelectInput(session, place, choices = c("Any" = "*", locations()), selected = "*")
      })
      shiny::reactive({
        r <- region()
        v <- shiny::req(input[[place]])
        if (v != "*") {
          shiny::req(v %in% locations())
          r$localities <- v
        }
        r
      })
    }
    left <- selector("A")
    right <- selector("B")
    result <- shiny::reactive({
      n <- input$minimum
      shiny::validate(shiny::need(length(n) == 1 && is.finite(n) && n >= 1 &&
        n <= 12860 && n == floor(n), "Enter a whole target from 1 to 12,860."))
      x <- data()$rows
      a <- left()
      b <- right()
      scope <- shiny::req(input$scope)
      tryCatch(aquatic_compare(x, a, b, scope, n),
        error = function(e) shiny::validate(shiny::need(FALSE, conditionMessage(e))))
    })
    output$summary <- shiny::renderText({
      r <- result()
      paste(sprintf("%s · %d of %d records selected (%d without family).",
        c("A", "B"), r$selected, r$total, r$unresolved), collapse = "  ") |>
        paste(sum(r$families$Overlap == "Shared"), "shared families.")
    })
    show_rows <- function(x) DT::datatable(x, rownames = FALSE, selection = "none",
      options = list(scrollX = TRUE, pageLength = 6, lengthChange = FALSE,
        order = list(), language = list(emptyTable = "No matching records in this selection.")))
    output$families <- DT::renderDT(show_rows(result()$families))
    output$records <- DT::renderDT(show_rows(result()$rows[c("region_subset", "family", "species",
      "habitat", "country_or_territory", "locality", "accession", "geographic_resolution")]))
    output$sources <- shiny::renderUI({
      e <- data()$evidence
      x <- data()$rows
      shiny::tags$ul(lapply(seq_len(nrow(e)), function(i) {
        count <- sum(x$habitat != "Unknown" & x$taxid %in% e$taxid[i])
        shiny::tags$li(shiny::em(e$species[i]), sprintf(" (%d) · %s · %s. %s ",
          count, e$habitat[i], e$stage[i], e$qualification[i]),
          shiny::tags$a(href = e$url[i], target = "_blank", rel = "noopener", e$source[i]))
      }))
    })
    result
  })
}
