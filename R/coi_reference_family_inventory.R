# Inventory coverage uses the dated taxonomy assignments. Primer fit retains
# the accession labels used by the scoring cohort.
coi_reference_family_inventory <- function(reference, root = getwd()) {
  manifest <- reference$state$manifest
  descriptor <- manifest$coi_family_inventory
  if (!identical(reference$alignment_mode, "full") || is.null(descriptor)) return(NULL)

  retained <- manifest$coi_retained_state$artifacts$panel_run_manifest
  if (!identical(descriptor$schema_version, "1.0.0") ||
      !is.character(descriptor$panel_run_manifest_sha256) ||
      !identical(descriptor$panel_run_manifest_sha256, retained$sha256)) {
    stop("The family inventory is not bound to the active COI cohort.")
  }
  coverage_artifact <- function(name) {
    key <- descriptor$coverage[[name]]
    if (!identical(key, paste0("coi_family_inventory_", name))) {
      stop("The active COI release lacks a valid inventory artifact descriptor.")
    }
    manifest$artifacts[[key]]
  }
  metadata <- coi_reference_artifact(coverage_artifact("manifest"), root)
  if (!identical(metadata$inventory_id, descriptor$inventory_id) ||
      !identical(metadata$source_id, descriptor$source_id) ||
      !identical(metadata$panel_run_manifest_sha256, descriptor$panel_run_manifest_sha256) ||
      !isTRUE(metadata$retained_count == reference$n_references) ||
      !isTRUE(metadata$verified_marker_count == reference$n_verified_marker)) {
    stop("The family inventory metadata disagrees with the active COI cohort.")
  }
  inventory_table <- function(name) {
    artifact <- coverage_artifact(name)
    if (!identical(metadata$artifacts[[paste0(name, ".csv")]]$sha256, artifact$sha256)) {
      stop("The family inventory table disagrees with its coverage manifest.")
    }
    as.data.frame(coi_reference_artifact(artifact, root))
  }
  groups <- inventory_table("groups")
  families <- inventory_table("families")
  count_groups <- names(reference$counts)
  group_index <- match(count_groups, groups$display_group)
  if (anyDuplicated(groups$display_group) || !setequal(groups$display_group, count_groups) ||
      !isTRUE(all(groups$retained_records[group_index] == unname(reference$counts))) ||
      !isTRUE(sum(groups$verified_records) == reference$n_verified_marker)) {
    stop("The family inventory group counts disagree with the active COI cohort.")
  }
  families <- families[families$disposition %in% "included", , drop = FALSE]
  family_key <- families[c("display_group", "order_taxid", "family_taxid")]
  if (anyNA(family_key) || anyDuplicated(family_key) ||
      any(!families$display_group %in% count_groups) ||
      !isTRUE(all(families$verified_records >= 0 & families$verified_records <= families$retained_records))) {
    stop("The family inventory includes invalid family identities or counts.")
  }
  family_counts <- table(factor(families$display_group, levels = count_groups))
  if (!isTRUE(all(groups$included_families[group_index] == as.integer(family_counts)))) {
    stop("The family inventory omits families declared in its scope.")
  }
  list(metadata = metadata, groups = groups, families = families)
}

coi_reference_family_inventory_display <- function(families) {
  coverage_label <- c(zero_verified = "No marker-verified assignments",
    sparse = "Sparse marker-verified representation", represented = "Represented")
  status <- unname(coverage_label[families$coverage_status])
  status[families$retained_records == 0] <- "No retained assignments"
  data.frame(Family = families$family, `Taxonomic order` = families$order,
    Retained = families$retained_records, `Marker-verified` = families$verified_records,
    Coverage = status, check.names = FALSE)
}

coiReferenceFamilyInventoryUI <- function(id) {
  shiny::uiOutput(shiny::NS(id)("detail"))
}

coiReferenceFamilyInventoryServer <- function(id, reference, target_group, active, root = getwd()) {
  shiny::moduleServer(id, function(input, output, session) {
    inventory <- shiny::reactive({
      tryCatch(coi_reference_family_inventory(reference(), root), error = identity)
    })
    selected_group <- shiny::reactive({
      shiny::req(isTRUE(active()), target_group())
      value <- inventory()
      if (is.null(value) || inherits(value, "error")) return(value)
      index <- value$groups$display_group %in% target_group()
      if (sum(index) != 1L) return(NULL)
      value$groups <- value$groups[index, , drop = FALSE]
      value$families <- value$families[value$families$display_group %in% target_group(), , drop = FALSE]
      value
    })
    output$detail <- shiny::renderUI({
      value <- selected_group()
      if (is.null(value)) return(NULL)
      if (inherits(value, "error")) {
        return(shiny::tags$p(class = "tiny", "The reference family inventory could not be verified."))
      }
      zero_retained <- sum(value$families$retained_records == 0)
      shiny::tags$details(class = "atlas-detail",
        shiny::tags$summary(paste("Reference family inventory ·", value$groups$display_group)),
        shiny::tags$p(class = "tiny",
          paste(value$groups$included_families, "families in scope ·",
            zero_retained, "with no retained assignments ·",
            value$groups$unassigned_records, "retained accessions without a family assignment")),
        shiny::tags$p(class = "tiny",
          "Inventory ", shiny::tags$code(value$metadata$inventory_id), " uses dated NCBI Taxonomy ",
          shiny::tags$code(value$metadata$source_id), ". Mismatch scores use the frozen scoring taxonomy."),
        DT::DTOutput(session$ns("families"), fill = FALSE))
    })
    output$families <- DT::renderDT({
      value <- selected_group()
      shiny::req(!is.null(value), !inherits(value, "error"))
      DT::datatable(coi_reference_family_inventory_display(value$families), rownames = FALSE,
        selection = "none", options = list(pageLength = 10L, scrollX = TRUE))
    })
  })
}
