# Region filters use reported labels on the selected reference cohort.
reference_region_values <- function(values) {
  values <- as.character(values)
  unique(values[!is.na(values) & nzchar(values)])
}

reference_region_locality_labels <- function(rows) {
  if (!nrow(rows)) return(character())
  labels <- as.character(rows$normalized_location)
  localities <- as.character(rows$locality)
  labels[is.na(localities) | !nzchar(trimws(localities))] <- NA_character_
  labels
}

reference_region_hawaii <- function(rows) {
  # A leading state or island name in a US locality is positive origin evidence.
  # A generic US label, a place name such as Big Island, or coordinates alone are insufficient.
  country <- as.character(rows$country_or_territory)
  locality <- trimws(tolower(as.character(rows$locality)))
  locality <- chartr("āēīōū", "aeiou", locality)
  locality <- gsub("[ʻ‘’'`]", "", locality)
  places <- paste0(
    "hawaii( island| county)?|hawaiian (islands|archipelago)|state of hawaii|",
    "island of hawaii|maui|kahoolawe|lanai|molokai|oahu|kauai|niihau"
  )
  country %in% c("USA", "United States", "United States of America") &
    grepl(paste0("^(", places, ")[[:space:]]*([,;:/()]|$)"), locality)
}

reference_region_select <- function(rows, countries = character(), localities = character(), preset = NULL) {
  if (!nrow(rows)) return(logical())
  countries <- reference_region_values(countries)
  localities <- reference_region_values(localities)
  preset <- reference_region_values(preset)
  if (length(preset) && !identical(preset, "hawaii")) stop("Unknown reference region preset")
  if (!length(countries) && !length(localities) && !length(preset)) return(rep(FALSE, nrow(rows)))

  country_match <- if (length(countries)) rows$country_or_territory %in% countries else TRUE
  locality_match <- if (length(localities)) reference_region_locality_labels(rows) %in% localities else TRUE
  preset_match <- if (length(preset)) reference_region_hawaii(rows) else TRUE
  country_match & locality_match & preset_match
}

reference_region_localities <- function(rows, countries = character(), preset = NULL) {
  if (length(reference_region_values(c(countries, preset)))) {
    keep <- reference_region_select(rows, countries = countries, preset = preset)
    rows <- rows[keep, , drop = FALSE]
  }
  sort(reference_region_values(reference_region_locality_labels(rows)))
}

reference_region_subsets <- function(rows, a, b) {
  ids <- rows[["accession"]]
  if (length(ids) != nrow(rows) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    stop("Region comparison requires one row per identified accession")
  }
  matched_a <- do.call(reference_region_select, c(list(rows = rows), a))
  matched_b <- do.call(reference_region_select, c(list(rows = rows), b))
  keep <- xor(matched_a, matched_b)
  selected <- rows[keep, , drop = FALSE]
  selected$region_subset <- rep("B", nrow(selected))
  selected$region_subset[matched_a[keep]] <- "A"
  list(rows = selected, overlap = as.character(ids[matched_a & matched_b]),
    selected_counts = c(A = sum(matched_a), B = sum(matched_b)))
}
