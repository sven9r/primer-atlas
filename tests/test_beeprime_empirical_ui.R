#!/usr/bin/env Rscript
app <- source("app.R")$value
rows <- beeprime_empirical
targets <- rows[rows$target == "yes", ]
g <- beeprime_empirical_genus
stopifnot(
  nrow(rows) == 72L, !anyDuplicated(rows$source_table_row),
  all(rows$target %in% c("yes", "no")), all(rows$detected %in% c("yes", "no")),
  identical(rows$target == "yes", rows$target_bool),
  identical(rows$detected == "yes", rows$detected_bool),
  identical(rows$source_table_row[startsWith(rows$taxon, "Ephedrus plagiator")], c(53, 75)),
  nrow(g) == 24L, !anyDuplicated(g$genus), setequal(g$genus, targets$genus),
  all(vapply(g$genus, function(genus) sum(beeprime_bee_genus$genus == genus), integer(1)) == 1L)
)
for (i in seq_len(nrow(g))) {
  outcomes <- targets$detected[targets$genus == g$genus[i]]
  stopifnot(length(outcomes) == g$n_empirical_tested[i],
            sum(outcomes == "yes") == g$n_empirical_detected[i])
}

shiny::testServer(app$serverFuncSource(), {
  session$setInputs(map_marker = "COI", map_organism = "ARTHROPODS", map_sort = "binding_site",
                    pair_select = "BEEPRIME", amplicon_range = c(110, 710),
                    beeprime_reference_mode = "publication",
                    detail_order = "Hymenoptera", detail_pair = "BEEPRIME",
                    beeprime_taxon_scope = "bee_genus", beeprime_taxon_sort = "taxon")
  html <- output$beeprime_empirical_summary$html
  doc <- xml2::read_html(html, encoding = "UTF-8")
  groups <- xml2::xml_find_all(doc, "//details")
  stopifnot(
    grepl("33 of 38 bee extracts (86.8%)", html, fixed = TRUE),
    grepl("one fewer target detection", html, fixed = TRUE),
    identical(xml2::xml_attr(xml2::xml_find_all(doc, "//a"), "href"),
              paste0("https://doi.org/10.3897/mbmg.10.183708", c("", ".suppl1"))),
    identical(xml2::xml_text(xml2::xml_find_all(doc, "//summary")),
              c("Target bees · 32/37 detected · 5 not detected · 0 unknown",
                "Non-targets · 10/35 detected · 25 not detected · 0 unknown"))
  )
  for (i in 1:2) {
    x <- rows[rows$target == c("yes", "no")[i], ]
    cells <- xml2::xml_text(xml2::xml_find_all(groups[[i]], ".//tbody/tr/td"))
    stopifnot(identical(trimws(cells), as.vector(rbind(
      x$source_table_row, x$order, x$taxon, ifelse(x$detected == "yes", "Detected", "Not detected")
    ))))
  }
  for (scope in c("bee_genus", "bee_family", "bee_subfamily", "hymenoptera_lineage")) {
    session$setInputs(beeprime_taxon_scope = scope)
    x <- beeprime_taxon_data()
    labels <- beeprime_target_labels(x, scope)
    stopifnot(nrow(x) > 0L)
    if (scope == "hymenoptera_lineage") {
      stopifnot(all(labels == "Not grouped here"))
    } else if (scope == "bee_subfamily") {
      unresolved <- beeprime_bee_genus$genus[beeprime_bee_genus$subfamily == "subfamily unresolved"]
      omitted <- targets[targets$genus %in% unresolved, ]
      stopifnot(sum(x$n_empirical_tested) == 35, sum(x$n_empirical_detected) == 30,
                nrow(omitted) == 2, all(omitted$detected == "yes"),
                setequal(omitted$genus, c("Panurgus", "Systropha")),
                grepl("30 detections in 35 rows", html, fixed = TRUE))
    } else {
      stopifnot(sum(x$n_empirical_tested) == 37, sum(x$n_empirical_detected) == 32)
      if (scope == "bee_genus") stopifnot("0/2" %in% labels, "No linked target rows" %in% labels)
    }
  }
  session$setInputs(beeprime_reference_mode = "expanded")
  stopifnot(identical(html, output$beeprime_empirical_summary$html))
})

mock <- rows
mock$detected[mock$source_table_row == 47] <- NA_character_
mock_html <- as.character(beeprime_empirical_ui(mock))
stopifnot(grepl("32/37 detected · 4 not detected · 1 unknown", mock_html, fixed = TRUE),
          !grepl("five target non-detections", mock_html, fixed = TRUE))
message("BeePrime study rows, source links, missing outcomes and taxon labels passed.")
