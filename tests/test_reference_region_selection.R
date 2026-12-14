#!/usr/bin/env Rscript

source("R/reference_region_selection.R")

fixture <- data.frame(
  accession = paste0("Fixture", 1:12, ".1"),
  country_or_territory = c("China", "China", "Spain", "France", "USA", "USA", "USA",
    "USA", "Australia", "USA", NA, NA),
  locality = c("Guangdong", NA, "Guadalajara", "Arles", "Hawaiʻi, Hilo", "Lānaʻi", "Big Island",
    "California, Hawaii Gardens", "Big Island", NA, "Field Station", NA),
  normalized_location = c("China · Guangdong", "China", "Spain · Guadalajara", "France · Arles",
    "USA · Hawaiʻi, Hilo", "USA · Lānaʻi", "USA · Big Island", "USA · California, Hawaii Gardens",
    "Australia · Big Island", "USA", "Field Station", NA),
  latitude = c(rep(NA_real_, 9L), 19.71, NA_real_, 19.71),
  longitude = c(rep(NA_real_, 9L), -155.09, NA_real_, -155.09)
)

indices <- function(...) which(reference_region_select(fixture, ...))
stopifnot(
  identical(indices(countries = c("France", "Spain")), 3:4),
  identical(indices(countries = "China", localities = "China · Guangdong"), 1L),
  identical(indices(countries = "France", localities = "China · Guangdong"), integer()),
  identical(indices(localities = c("China · Guangdong", "Field Station")), c(1L, 11L)),
  identical(indices(localities = "China"), integer()),
  identical(indices(countries = c("", NA_character_)), integer()),
  identical(indices(), integer()),
  identical(indices(preset = "hawaii"), 5:6),
  identical(reference_region_localities(fixture, countries = "China"), "China · Guangdong"),
  setequal(reference_region_localities(fixture, preset = "hawaii"), fixture$normalized_location[5:6])
)

comparison <- reference_region_subsets(fixture, list(countries = c("China", "Spain")),
  list(countries = c("Spain", "France")))
stopifnot(
  identical(comparison$overlap, "Fixture3.1"),
  identical(comparison$selected_counts, c(A = 3L, B = 2L)),
  identical(comparison$rows$accession, fixture$accession[c(1L, 2L, 4L)]),
  identical(comparison$rows$region_subset, c("A", "A", "B"))
)

nested <- reference_region_subsets(fixture, list(countries = "USA"), list(preset = "hawaii"))
stopifnot(
  identical(nested$overlap, fixture$accession[5:6]),
  identical(nested$selected_counts, c(A = 5L, B = 2L)),
  identical(nested$rows$region_subset, rep("A", 3L))
)
empty <- reference_region_subsets(data.frame(), list(countries = "China"), list(preset = "hawaii"))
stopifnot(
  identical(empty$selected_counts, c(A = 0L, B = 0L)),
  identical(empty$overlap, character()),
  identical(empty$rows$region_subset, character()),
  inherits(tryCatch(reference_region_subsets(fixture[c(1, 1), ], list(), list()), error = identity), "error")
)

pinned <- read.csv("data/coi_geography/20261119-coi-family-inventory-qa/geography.csv.gz", na.strings = "")
hawaii <- pinned[reference_region_select(pinned, preset = "hawaii"), ]
stopifnot(nrow(hawaii) == 65L, all(hawaii$country_or_territory == "USA"),
  sum(hawaii$target_group == "Lepidoptera") == 55L, "PZ715114.1" %in% hawaii$accession,
  !"PZ351276.1" %in% hawaii$accession)

message("Reported region filters, Hawaiʻi locality evidence and overlap checks passed.")
