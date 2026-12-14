#!/usr/bin/env Rscript

env <- new.env()
source("app.R", local = env)
catalog <- env$thermal_catalog
scope <- function(region = "ALL", group = "ALL") temperature_scope_ids(catalog, region, group)

# Verify stable membership keys, even when the exact same sequence is used
# in a different assay or the same oligo participates in a second pairing.
all_ids <- scope()
bird_12s <- scope("12S_MT", "BIRDS")
fungal_its2 <- scope("ITS2", "FUNGI")
plant_its2 <- scope("ITS2", "PLANTS")
folmer <- scope("COI_FOLMER")
stopifnot(
  identical(all_ids, catalog$oligos[c("pair_id", "oligo_id")]),
  !anyDuplicated(all_ids),
  all(table(all_ids$pair_id) == 2L),
  setequal(unique(bird_12s$pair_id), c("BIRD_MIBIRD_U", "BIRD_BIRT", "BIRD_LIBIRD",
    "BIRD_AVES01", "BIRD_AVES02", "BIRD_12SA_12SH")),
  setequal(bird_12s$oligo_id[bird_12s$pair_id == "BIRD_BIRT"], c("BIRDS_12S_BIRT_F", "BIRDS_12S_BIRT_R")),
  setequal(scope(group = "BIRDS")$pair_id, c(bird_12s$pair_id, "BIRD_F1_R1", "BIRD_F1_R2", "BIRD_F1_R3")),
  sum(all_ids$oligo_id == "BIRDS_COI_BirdF1") == 3L,
  setequal(scope("12S_MT", "FISH")$pair_id, c("FISH_MIFISH_U", "FISH_MIFISH_E", "FISH_TELEO", "FISH_RIAZ_V5")),
  setequal(scope("12S_MT")$pair_id, c(bird_12s$pair_id, scope("12S_MT", "FISH")$pair_id)),
  all(c("PR2_18S_092", "PR2_18S_149") %in% scope(group = "FUNGI")$pair_id),
  setequal(scope("ITS_FULL")$pair_id, c("ITS1_ITS4", "ITS1F_ITS4", "ITS1F_ITS4B")),
  setequal(fungal_its2$pair_id, c("ITS3_ITS4", "FITS7_ITS4", "GITS7_ITS4", "ITS86F_ITS4")),
  length(unique(plant_its2$pair_id)) == 9L,
  setequal(plant_its2$oligo_id[plant_its2$pair_id == "PLANT_UNIPLANTF_ITS4UN"],
    c("PLANTS_ITS_UniPlantF", "PLANTS_ITS_ITS_4unR1")),
  !length(intersect(fungal_its2$oligo_id, plant_its2$oligo_id)),
  setequal(scope("ITS2")$pair_id, c(fungal_its2$pair_id, plant_its2$pair_id)),
  "FOLMER" %in% folmer$pair_id,
  !any(c("VERT", "BIRD_F1_R1") %in% folmer$pair_id),
  nrow(scope("12S_MT", "PLANTS")) == 0L,
  nrow(scope("ITS2", "BIRDS")) == 0L
)

shiny::testServer(env$server, {
  sent <- list()
  session$sendInputMessage <- function(inputId, message) sent[[inputId]] <<- message
  session$setInputs(main_nav = "thermal", sodium = 50, ta_offset = 4,
    map_organism = "ARTHROPODS", map_marker = "COI", map_sort = "binding_site",
    amplicon_range = c(100, 1800), pair_select = c("MCO", "ANML"),
    show_custom = TRUE, lineage_marker = "ITS_FUNGAL",
    "thermal_scope-region" = "ALL", "thermal_scope-group" = "ALL")
  baseline <- thermal_visible_oligos()
  baseline_birt <- baseline[baseline$pair_id == "BIRD_BIRT", ]

  session$setInputs("thermal_scope-region" = "12S_MT", "thermal_scope-group" = "BIRDS")
  scoped <- thermal_visible_oligos()
  stopifnot(
    identical(thermal_scope$ids(), bird_12s),
    setequal(scoped$pair_id, bird_12s$pair_id),
    all(nzchar(scoped$source_url)),
    isTRUE(all.equal(scoped[scoped$pair_id == "BIRD_BIRT", ], baseline_birt, check.attributes = FALSE)),
    grepl("Mitochondrial 12S · Birds", output$thermal_scope_status$html, fixed = TRUE)
  )
  session$setInputs(thermal_primer_query = "BirT-F")
  stopifnot(identical(unique(thermal_visible_oligos()$pair_id), "BIRD_BIRT"),
    nrow(thermal_visible_oligos()) == 2L,
    grepl("60 °C", output$thermal_result$html, fixed = TRUE))

  session$setInputs("thermal_scope-group" = "PLANTS")
  stopifnot(
    !nrow(thermal_scope$ids()),
    grepl("No assays match these filters.", output$thermal_scope_status$html, fixed = TRUE),
    !nrow(thermal_visible_oligos())
  )

  session$setInputs("thermal_scope-reset" = 1L)
  stopifnot(sent[["thermal_scope-region"]]$value == "ALL",
    sent[["thermal_scope-group"]]$value == "ALL")
  session$setInputs("thermal_scope-region" = "ALL", "thermal_scope-group" = "ALL",
    thermal_primer_query = "")
  stopifnot(identical(thermal_visible_oligos(), baseline))
})

message("Temperature region, organism, ID membership, reset, and scope invariance checks passed.")
