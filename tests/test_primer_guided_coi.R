source("R/primer_explore_broad_fit.R")
source("R/primer_overview.R")
source("R/primer_guided_coi.R")

geometry <- read.csv("data/derived/marker_pair_geometry.csv")
catalog <- read.csv("data/primers.csv")
citations <- read.csv("data/citations.csv")
markers <- read.csv("data/catalog/markers.csv")
ids <- c("BF2_BR2", "FOLMER")
assays <- geometry[match(ids, geometry$pair_id), ]
assays$outside_overview <- c(FALSE, TRUE)
panel <- list(mode = "full_release", version = "test-frozen-coi", n_references = 2L,
  counts = c(Diptera = 2L), overview = data.frame(order = "Diptera", pair_id = ids[1L]),
  pair_templates = data.frame(order = "Diptera", pair_id = ids[1L],
    pair_scorable = c(TRUE, FALSE), perfect_match_pair = c(TRUE, FALSE)))
chosen <- shiny::reactiveVal(NULL)
shortlist <- shiny::reactiveVal(ids)
route <- shiny::reactiveVal("compare")
drilldown <- shiny::reactiveVal(NULL)
rows <- function() assays[assays$pair_id %in% shortlist(), , drop = FALSE]

shiny::testServer(primerGuidedCoiServer, args = list(
  rows = rows, evidence_rows = function() assays, components = function() catalog,
  citations = citations, focus = chosen, select_pair = chosen,
  marker = markers[markers$marker_id == "COI", , drop = FALSE],
  folmer_region = read.csv("data/derived/folmer_region.csv"),
  open_evidence = function() route("evidence"),
  remove_pair = function(id) shortlist(setdiff(shortlist(), id)),
  available = function() assays,
  add_pair = function(id) shortlist(c(shortlist(), id)),
  open_full_fit = drilldown,
  has_coi_alignment = function(pair_id) identical(pair_id, "BF2_BR2"),
  fit = function(pair) primer_explore_broad_fit(pair, "COI", "ARTHROPODS",
    coi_panel = panel, coi_primers = catalog, coi_pairs = geometry)
), {
  stopifnot(grepl('data-coi-guided-pair="BF2_BR2"', output$measurements$html, fixed = TRUE),
    grepl('data-coi-guided-pair="FOLMER"', output$measurements$html, fixed = TRUE),
    grepl("Outside current overview filters", output$measurements$html, fixed = TRUE),
    grepl('href="https://doi.org/', output$measurements$html, fixed = TRUE),
    grepl("Select a COI pair", output$evidence$html, fixed = TRUE))
  chart <- xml2::read_html(output$compare$html)
  svg <- xml2::xml_find_first(chart, "//svg")
  lanes <- xml2::xml_find_all(svg, ".//g[@class='primer-overview-row']")
  stopifnot(length(lanes) == 2L,
    identical(xml2::xml_attr(lanes, "data-product-bp"), c("461", "709")),
    all(vapply(c("BF2 + BR2", "Folmer barcode", "461 bp", "709 bp"), function(label)
      grepl(label, xml2::xml_text(svg), fixed = TRUE), logical(1))))

  session$setInputs(map_pair = list(pair = "BF2_BR2", nonce = 1))
  stopifnot(identical(chosen(), "BF2_BR2"), identical(route(), "compare"),
    grepl("Evidence for BF2 + BR2", output$compare$html, fixed = TRUE))

  session$setInputs(pair = list(pair = "BF2_BR2", action = "inspect"))
  stopifnot(identical(chosen(), "BF2_BR2"), identical(route(), "evidence"),
    isTRUE(fit_result()$available), fit_result()$summary[["Both sites scorable"]] == 1L,
    fit_result()$summary[["Retained records"]] == 2L)
  for (label in c("NC_001322.1", "461", "421", "test-frozen-coi", "Diptera", "Elbrecht"))
    stopifnot(grepl(label, output$evidence$html, fixed = TRUE))

  session$setInputs(full_fit = 1L)
  stopifnot(grepl("select BF2 + BR2", output$evidence$html, fixed = TRUE),
            grepl("Exact aligned FASTA", output$evidence$html, fixed = TRUE))
  stopifnot(identical(drilldown(), "BF2_BR2"))
  downloaded <- output$download
  stopifnot(setequal(utils::unzip(downloaded, list = TRUE)$Name,
    c("assay.csv", "primers.csv", "citations.csv", "taxonomic-fit.csv", "METHODS.txt")))

  session$setInputs(pair = list(pair = "FOLMER", action = "inspect"))
  stopifnot(grepl("no downloadable alignment", output$evidence$html, fixed = TRUE),
            !grepl("Exact aligned FASTA", output$evidence$html, fixed = TRUE))
  stopifnot(!fit_result()$available, grepl("no unique exact oligo match", output$evidence$html, fixed = TRUE))
  session$setInputs(pair = list(pair = "FOLMER", action = "remove"))
  stopifnot(identical(shortlist(), "BF2_BR2"), !grepl("FOLMER", output$compare$html, fixed = TRUE),
    !grepl("FOLMER", output$measurements$html, fixed = TRUE))
  stopifnot(grepl('value="FOLMER"', output$manage$html, fixed = TRUE))
  session$setInputs(pair = list(pair = "FOLMER", action = "add"))
  stopifnot(identical(shortlist(), ids), !grepl("data-compare-candidate", output$manage$html),
    grepl("FOLMER", output$compare$html, fixed = TRUE))
  # A duplicate click or a delayed event from a different map is harmless.
  session$setInputs(pair = list(pair = "FOLMER", action = "add", nonce = 2))
  session$setInputs(pair = list(pair = "OUT_OF_SCOPE", action = "add", nonce = 3))
  stopifnot(identical(shortlist(), ids))
})
message("Guided COI selection, comparison, evidence, and download checks passed.")
