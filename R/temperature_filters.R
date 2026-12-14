# Keep only the source-backed fields used to assign Temperature filters.
.temperature_documented_scope <- function(rows) {
  rows <- rows[!is.na(rows$documented_pair_ids) & nzchar(rows$documented_pair_ids), ]
  memberships <- strsplit(rows$documented_pair_ids, "|", fixed = TRUE)
  expanded <- rows[rep(seq_len(nrow(rows)), lengths(memberships)), ]
  expanded$pair_id <- unlist(memberships, use.names = FALSE)
  dplyr::transmute(expanded, pair_id, marker_id, direction, group_id = target_group, gene_locus)
}

temperature_filter_catalog <- function(thermal_oligos, documented_components, pair_meta,
                                       pair_organisms, marker_landmarks, marker_groups, organism_groups) {
  oligos <- dplyr::transmute(thermal_oligos, pair_id, oligo_id = primer_id, marker_id, direction)
  identities <- oligos[c("pair_id", "oligo_id")]
  stopifnot(!anyNA(identities), all(nzchar(oligos$oligo_id)), !anyDuplicated(identities),
            setequal(oligos$direction, c("forward", "reverse")),
            all(table(oligos$pair_id, oligos$direction) == 1L))
  assays <- dplyr::distinct(oligos, pair_id, marker_id)
  stopifnot(!anyNA(assays), !anyDuplicated(assays$pair_id))
  extra <- .temperature_documented_scope(documented_components)

  # Marker-level relationships validate explicit assay assignments. They
  # cannot supply a target group for assays without an explicit assignment.
  groups <- dplyr::bind_rows(
    dplyr::select(pair_organisms, pair_id, group_id),
    dplyr::distinct(extra, pair_id, group_id)
  ) |>
    dplyr::inner_join(assays, by = "pair_id") |>
    dplyr::semi_join(marker_groups, by = c("marker_id", "group_id"))

  folmer <- dplyr::filter(marker_landmarks, marker_id == "COI", landmark_id == "FOLMER")
  stopifnot(nrow(folmer) == 1L)
  folmer_ids <- pair_meta |>
    dplyr::filter(marker_id == "COI", placement_status == "sequence_aligned",
      targeted_region_start >= folmer$start, targeted_region_end <= folmer$end) |>
    dplyr::pull(pair_id)

  # The curated fungal target regions come from the Atlas ITS pilot
  # (scripts/score_fungal_its_pilot.R). Plant source loci flank ITS2 (5.8S to LSU).
  plant <- dplyr::filter(extra, marker_id == "ITS_PLANT")
  plant_its2_ids <- intersect(plant$pair_id[plant$direction == "forward" & plant$gene_locus %in% "5.8S"],
    plant$pair_id[plant$direction == "reverse" & plant$gene_locus %in% "LSU"])
  subregions <- list(
    COI_FOLMER = folmer_ids,
    ITS_FULL = c("ITS1_ITS4", "ITS1F_ITS4", "ITS1F_ITS4B"),
    ITS2 = c("ITS3_ITS4", "FITS7_ITS4", "GITS7_ITS4", "ITS86F_ITS4", plant_its2_ids)
  )
  regions <- dplyr::bind_rows(
    dplyr::transmute(assays, pair_id, region_id = marker_id),
    dplyr::bind_rows(lapply(names(subregions), function(id) {
      data.frame(pair_id = subregions[[id]], region_id = rep(id, length(subregions[[id]])))
    }))
  ) |> dplyr::semi_join(assays, by = "pair_id")

  region_choices <- c(
    "COI (COX1)" = "COI", "COI within the Folmer interval" = "COI_FOLMER",
    "Mitochondrial 12S" = "12S_MT", "Mitochondrial 16S" = "16S_MT",
    "Nuclear 18S" = "18S", "Nuclear 28S" = "28S",
    "Fungal ITS assays" = "ITS_FUNGAL", "Plant ITS assays" = "ITS_PLANT",
    "Full fungal ITS (ITS1–5.8S–ITS2)" = "ITS_FULL", "ITS2-targeted assays" = "ITS2"
  )
  group_options <- organism_groups[organism_groups$group_id %in% groups$group_id, ]
  list(oligos = oligos, regions = regions, groups = groups,
    region_choices = c("All gene regions" = "ALL", region_choices[region_choices %in% regions$region_id]),
    group_choices = c("All organism groups" = "ALL", stats::setNames(group_options$group_id, group_options$label)))
}

# Return complete assay memberships by ID for the Temperature workspace.
# The same chemical oligo can occur in multiple assays.
temperature_scope_ids <- function(catalog, region = "ALL", group = "ALL") {
  ids <- catalog$oligos[c("pair_id", "oligo_id")]
  if (!identical(region, "ALL")) {
    ids <- ids[ids$pair_id %in% catalog$regions$pair_id[catalog$regions$region_id == region], ]
  }
  if (!identical(group, "ALL")) {
    ids <- ids[ids$pair_id %in% catalog$groups$pair_id[catalog$groups$group_id == group], ]
  }
  ids
}

temperatureScopeUI <- function(id, catalog) {
  ns <- shiny::NS(id)
  shiny::tagList(
    shiny::selectInput(ns("region"), "Gene or amplicon region", catalog$region_choices),
    shiny::selectInput(ns("group"), "Organism group", catalog$group_choices),
    shiny::actionButton(ns("reset"), "Reset filters", class = "btn-outline-secondary btn-sm mb-3"),
    shiny::tags$details(class = "mb-3 tiny", shiny::tags$summary("Filter definitions"),
      shiny::tags$p("Organism groups follow documented assay scope. Choose All organism groups to include assays with no group assignment. Recovery and specificity vary by assay."),
      shiny::tags$p("The Folmer filter includes between-primer intervals wholly inside the Folmer region on the D. yakuba map. ITS2 targets include fungal and plant assays."),
      shiny::tags$p("Explore reported specimen origin in the geography workspace. Primer temperature estimates use the oligo sequence and settings."))
  )
}

temperatureScopeServer <- function(id, catalog) {
  shiny::moduleServer(id, function(input, output, session) {
    region <- shiny::reactive(if (is.null(input$region)) "ALL" else input$region)
    group <- shiny::reactive(if (is.null(input$group)) "ALL" else input$group)
    ids <- shiny::reactive(temperature_scope_ids(catalog, region(), group()))
    shiny::observeEvent(input$reset, {
      shiny::updateSelectInput(session, "region", selected = "ALL")
      shiny::updateSelectInput(session, "group", selected = "ALL")
    })
    list(ids = ids, region = region, group = group)
  })
}
