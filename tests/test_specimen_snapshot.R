library(shiny)
source("R/data_layer.R")
source("R/coi_reference.R")
source("R/reference_origin_map.R")
source("R/app_assets.R")
source("R/aquatic_regions.R")
source("R/specimen_snapshot.R")
atlas_register_assets("www")
rows <- aquatic_load()$rows
links <- read.csv("data/catalog/gbif_species_links_20261214.csv", colClasses = "character")
stopifnot(nrow(links) == 170L, !anyDuplicated(links$organism),
          all(paste(links$organism, links$target_group) %in% paste(rows$organism, rows$target_group)),
          all(grepl("^[0-9]+$", links$gbif_key)))
testServer(specimen_snapshot_server, args = list(rows = rows), {
  session$setInputs(country = "Madagascar", group = "*", species = "*")
  stopifnot(nrow(shown()) == 49L, grepl("32 with coordinates", output$coverage),
            grepl("32 references at 10 reported positions", output$map$html, fixed = TRUE),
            is.null(output$context))
  session$setInputs(group = "Megaloptera")
  stopifnot(nrow(shown()) == 0L, is.null(output$map), grepl("No records", output$coverage))
  session$setInputs(group = "Araneae")
  stopifnot(nrow(shown()) == 3L)
  session$setInputs(country = "*")
  stopifnot(sum(is.finite(shown()$latitude)) == 67L)
  session$setInputs(species = "Aglaoctenus lagotis")
  stopifnot(nrow(shown()) > 0L, grepl("https://www.gbif.org/species/2146896", output$context$html, fixed = TRUE))
  session$setInputs(group = "*", species = "*")
  stopifnot(nrow(shown()) == 12860L, grepl("3,280 with coordinates", output$coverage))
})
message("Specimen snapshot, geography denominators and external species links passed.")
