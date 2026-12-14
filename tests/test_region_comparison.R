#!/usr/bin/env Rscript

source("R/functions.R")
source("R/data_layer.R")
source("R/coi_reference.R")
source("R/reference_origin_map.R")

sequences <- data.frame(
  country_or_territory = c("A", "A", "B", "B", NA),
  forward_binding_sequence_primer_oriented = c("ACGT", NA, "ATGT", "ATGT", "AAAA"),
  stringsAsFactors = FALSE
)
a <- reference_binding_profile(sequences, "A", "forward", "ACGT")
b <- reference_binding_profile(sequences, "B", "forward", "ACGT")
empty <- reference_binding_profile(sequences, "C", "forward", "ACGT")
stopifnot(nrow(a) == 4L, nrow(b) == 4L,
  a$consensus[2] == "C", b$consensus[2] == "T",
  a$incompatible_fraction[2] == 0, b$incompatible_fraction[2] == 1,
  all(a$n_total == 2L), all(a$n_available == 1L), all(b$n_available == 2L),
  nrow(empty) == 4L, all(empty$n_total == 0L), all(empty$n_available == 0L), all(is.na(empty$consensus)))

release_id <- "20261119-coi-family-inventory-qa"
folder <- file.path("data/coi_geography", release_id)
manifest <- jsonlite::read_json(file.path(folder, "manifest.json"), simplifyVector = TRUE)
path <- file.path(folder, manifest$geography$path)
origins <- read.csv(path, na.strings = "", stringsAsFactors = FALSE)
stopifnot(identical(atlas_sha256(path), manifest$geography$sha256), nrow(origins) == 12860L)
identities <- origins[, c("target_group", "accession")]
verified <- .coi_reference_read_geography(getwd(), release_id, manifest$records_sha256, identities)
stopifnot(identical(unname(reference_origin_counts(verified)), c(3280L, 2430L, 2697L, 4453L)))
wrong_group <- identities
wrong_group$target_group[1] <- "Isopoda"
stopifnot(inherits(tryCatch(.coi_reference_read_geography(getwd(), release_id,
  manifest$records_sha256, wrong_group), error = identity), "error"),
  inherits(tryCatch(.coi_reference_read_geography(getwd(), release_id,
    strrep("0", 64), identities), error = identity), "error"),
  is.null(.coi_reference_read_geography(getwd(), "absent-release", manifest$records_sha256, identities)))

ids <- c("QB095113.1", "DQ094900.1", "OM828291.1", "JN009861.1")
selected <- verified[match(ids, verified$accession), ]
stopifnot(identical(selected$geographic_resolution, c("coordinates", "locality", "country", "unresolved")),
  identical(selected$lat_lon_raw[1], "42.931439 N 78.330684 E"),
  identical(selected$locality[1], "Kolsai Lake 6"),
  all(is.na(selected$latitude[-1L])))
missing <- coi_reference_geography(list(records = identities[1:4, ]))
stopifnot(all(missing$geographic_resolution == "unresolved"), identical(missing$accession, identities$accession[1:4]))
points <- data.frame(latitude = selected$latitude, longitude = selected$longitude, group = "Origin", label = selected$locality)
map <- as.character(reference_origin_world_map(points))
stopifnot(grepl("<circle", map, fixed = TRUE), grepl("Kolsai Lake 6", map, fixed = TRUE),
  grepl("1 reference at 1 reported position", map, fixed = TRUE),
  grepl("No usable reported coordinates", as.character(reference_origin_world_map(points[-1L, ])), fixed = TRUE))

if (identical(Sys.getenv("ATLAS_PREVIEW_COI_RELEASE"), release_id)) {
  app <- source("app.R")$value
  shiny::testServer(app$serverFuncSource(), {
    session$setInputs(map_marker = "COI", map_organism = "ALL", amplicon_range = c(110, 710),
      pair_select = "MCO", sodium = 50, ta_offset = 4, lineage_marker = "COI", lineage_pair = "ANML", lineage_target = "Amphipoda",
      lineage_country = "Kazakhstan", lineage_locality = "Kolsai Lake 6", region_marker = "COI",
      region_pair = "ANML", region_order = "Diptera", region_a = "USA", region_b = "Canada")
    stopifnot(identical(coi_reference_current()$records$accession, coi_reference_geography(coi_reference_current())$accession))
    csv <- read.csv(output$download_lineage_sequence_csv, na.strings = "", stringsAsFactors = FALSE)
    fasta <- parse_fasta(output$download_lineage_alignment_fasta)
    stopifnot(identical(csv$accession, "QB095113.1"), identical(csv$accession, lineage_scope()$taxonomy$accession),
      identical(csv$origin_source_sha256, selected$source_sha256[1]),
      identical(fasta, coi_reference_selected_alignments(coi_reference_current(), csv$accession)))
    stopifnot(nrow(region_scope()) == 1058L, sum(!is.na(region_scope()$country_or_territory)) == 966L,
      nrow(region_joined()) == 31L, sum(region_joined()$geographic_resolution == "coordinates") == 20L,
      all(region_position_table()$a_n_total == 28L), all(region_position_table()$b_n_total == 3L))
    exported <- read.csv(output$download_region_sequences, na.strings = "", stringsAsFactors = FALSE)
    stopifnot(identical(exported$accession, region_joined()$accession), all(exported$order == "Diptera"),
      identical(exported$lat_lon_raw, region_joined()$lat_lon_raw))
    session$setInputs(region_order = "Neuroptera")
    stopifnot(nrow(region_scope()) == 161L, sum(!is.na(region_scope()$country_or_territory)) == 73L,
      grepl("No usable reported coordinates", output$region_origin_map$html, fixed = TRUE),
      nrow(region_joined()) == 15L, all(region_position_table()$b_n_total == 0L))
    session$setInputs(region_order = "All", region_pair = "BF2_BR2", region_a = "China", region_hawaii_b = TRUE, region_rank = "genus")
    stopifnot(nrow(region_scope()) == 12860L, length(unique(region_scope()$order)) == 22L,
      identical(unname(region_membership()$selected_counts), c(818L, 65L)))
    session$setInputs(region_order = "Diptera")
    fruit_flies <- region_lineage_table() |> filter(genus == "Bactrocera")
    stopifnot(nrow(fruit_flies) == 1L, fruit_flies$coverage == "shared",
      fruit_flies$a_n_pair_scorable == 30L, fruit_flies$b_n_pair_scorable == 3L,
      fruit_flies$a_n_named_species == 11L, fruit_flies$b_n_named_species == 1L, fruit_flies$n_shared_named_species == 0L)
    session$setInputs(region_lineage = fruit_flies$lineage_key)
    stopifnot(all(region_selected_rows()$genus == "Bactrocera"),
      nrow(region_selected_rows()) == 33L, all(region_position_table()$a_n_total == 30L),
      all(region_position_table()$b_n_total == 3L))
    aln <- region_alignment_table()
    stopifnot(nrow(aln) == 1536L, all(aln$a_n_references == 30L), all(aln$b_n_references == 3L),
      any(aln$base_frequency_total_variation > 0, na.rm = TRUE))
    aln_csv <- read.csv(output$download_region_alignment_profile)
    assert <- aln_csv$alignment_column == aln$alignment_column & aln_csv$a_n_canonical == aln$a_n_canonical
    stopifnot(all(assert), all(aln_csv$lineage == fruit_flies$lineage))
    flies_csv <- read.csv(output$download_region_sequences, na.strings = "")
    stopifnot(identical(flies_csv$accession, region_selected_rows()$accession))
    session$setInputs(region_a = "USA")
    stopifnot(length(region_membership()$overlap) == 4L, nrow(region_joined()) == 0L,
      nrow(region_position_table()) == 0L, nrow(region_alignment_table()) == 0L)
    session$setInputs(region_pair = "BEEPRIME", region_beeprime_cohort = "retained", region_order = "All", region_a = "China")
    stopifnot(!region_study(), nrow(region_scope()) == 12860L, length(unique(region_scope()$order)) == 22L)
  })
}

message("Region origin integrity, exact coordinate mapping and sequence-profile denominator checks passed.")
