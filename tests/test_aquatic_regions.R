.libPaths(c(".Rlib", .libPaths()))
source("R/data_layer.R")
source("R/coi_reference.R")
source("R/reference_region_selection.R")
source("R/aquatic_regions.R")
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
e <- read.csv("data/catalog/aquatic_species_20261214.csv", colClasses = "character")
x <- e[rep(1, 8), 1:4]
x$organism <- x$species
x$taxonomy_status <- "resolved"
x$species[2] <- "Gammarus sp."
x$organism[3] <- "Gammarus cf. lacustris"
x$taxonomy_status[4] <- "unresolved"
x$family[5] <- NA
x$taxid[6] <- "0"
x$target_group[7] <- "Diptera"
x$species[8] <- x$organism[8] <- "Gammarus pulex"
stopifnot(identical(aquatic_classify(x, e)$habitat, c("Freshwater", rep("Unknown", 7))),
  fails(aquatic_classify(x, rbind(e, e[1, ]))))
x <- aquatic_classify(x, e)
x$accession <- paste0("a", 1:8)
x$country_or_territory <- c("USA", "USA", "USA", NA, "Madagascar", "USA", "USA", "USA")
x$locality <- c("Oʻahu", "Big Island", NA, "Maui", NA, "Hawaii Road", "Kauaʻi", "Maui")
x$normalized_location <- paste(x$country_or_territory, x$locality)
hi <- list(preset = "hawaii")
mg <- list(countries = "Madagascar")
r <- aquatic_compare(x, hi, mg, "All")
stopifnot(all(r$total == c(3, 1)), all(r$unresolved == c(0, 1)),
  fails(aquatic_compare(x, hi, list(countries = "USA"), "Marine")),
  fails(aquatic_compare(rbind(x, x[1, ]), hi, mg)),
  fails(aquatic_compare(x, hi, mg, minimum = 0.1)),
  !nrow(aquatic_compare(x, hi, mg, "Marine")$families),
  nrow(aquatic_compare(x, list(countries = "USA", localities = "USA Maui"), mg, "All")$rows) == 2)
stopifnot(grepl("water-scope", as.character(aquatic_regions_ui("water"))))
# The public bundle has the metadata extract and geography, without the full
# November release directory. Exercise that path even on a developer machine.
test_public_aquatic <- function() {
  root <- tempfile("aquatic-test-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  geo <- file.path("data/coi_geography", aquatic_release)
  for (item in c(aquatic_snapshot_path, "data/catalog/aquatic_species_20261214.csv",
                 file.path(geo, c("manifest.json", "geography.csv.gz")))) {
    dest <- file.path(root, item)
    if (!dir.exists(dirname(dest))) dir.create(dirname(dest), recursive = TRUE)
    stopifnot(file.copy(item, dest))
  }
  d <- aquatic_load(root)
  stopifnot(identical(d, aquatic_load()), identical(d$evidence, e))
  x <- d$rows
  stopifnot(nrow(x) == 12860L, !anyDuplicated(x$accession),
    all(x$source_status == "verified_archived_genbank"),
    sum(is.finite(x$latitude) & is.finite(x$longitude)) == 3280L,
    sum(x$country_or_territory == "Madagascar" & is.finite(x$latitude), na.rm = TRUE) == 32L,
    identical(names(.aquatic_read_snapshot(file.path(root, aquatic_snapshot_path))),
      c("accession", "target_group", "family", "taxid", "species", "organism", "taxonomy_status")))
  print(table(x$habitat))
  stopifnot(all(table(x$habitat) == c(130, 86, 487, 12157)),
    sum(is.na(x$country_or_territory)) == 4520,
    all(x$habitat[x$species %in% "Aedes albopictus"] == "Mixed"))
  r <- aquatic_compare(x, hi, mg, "All")
  stopifnot(all(r$total == c(65,49)), nrow(r$families) == 20,
    !any(r$families$Overlap == "Shared"), sum(r$unresolved) == 1,
    all(aquatic_compare(x, hi, mg)$selected == c(0,1)))
  shiny::testServer(aquatic_regions_server, args = list(cohort = d), {
    session$setInputs(A = "@HI", B = "Madagascar", A_place = "*", B_place = "*",
      scope = "Aquatic", minimum = 5)
    print(output$summary)
    stopifnot(grepl("703", output$coverage), grepl("Gammarus", output$sources$html),
      nzchar(output$records), nzchar(output$families))
    session$setInputs(A = "China", B = "Mongolia", scope = "Freshwater", minimum = 30)
    print(result()$families)
    stopifnot(result()$families$Gap_A == 0, result()$families$Gap_B == 5,
      result()$families$Overlap == "Shared")
    session$setInputs(scope = "All", A_place = reference_region_localities(x, "China")[1])
    stopifnot(result()$selected["A"] > 0, result()$selected["A"] < 818)
    stopifnot(all(result()$rows$normalized_location[result()$rows$region_subset == "A"] == input$A_place))
    session$setInputs(A_place = "*", B = "China")
    stopifnot(fails(result()))
  })

  # A broken full release must surface even when the public extract is valid.
  release <- file.path(root, "data/releases/COI", aquatic_release)
  dir.create(release, recursive = TRUE)
  writeLines("{}", file.path(release, "manifest.json"))
  stopifnot(fails(aquatic_load(root)))
  unlink(release, recursive = TRUE)
  manifest <- file.path(root, geo, "manifest.json")
  wrong <- jsonlite::read_json(manifest)
  wrong$records_sha256 <- strrep("a", 64)
  jsonlite::write_json(wrong, manifest, auto_unbox = TRUE)
  stopifnot(fails(aquatic_load(root)))
  stopifnot(file.copy(file.path(geo, "manifest.json"), manifest, overwrite = TRUE))
  con <- gzfile(file.path(root, aquatic_snapshot_path), "wb")
  tryCatch(writeBin(charToRaw("unverified"), con), finally = close(con))
  stopifnot(fails(aquatic_load(root)))
}
test_public_aquatic()
cat("Aquatic checks passed\n")
