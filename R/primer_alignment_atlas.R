# Adapt the published fungal atlas's exact-site evidence to the shared export.
# The atlas already validated the selected oligos and their bindings. A second
# search could project different sites from the ones shown in this workflow.
primer_alignment_atlas_study <- function(snapshot, result, pair_id, reference_accession,
                                         citation_lookup = NULL) {
  if (!identical(result$version_id, snapshot$manifest$id)) {
    stop("The selected combination belongs to another fungal snapshot.", call. = FALSE)
  }
  pair <- result$selected_pairs[result$selected_pairs$pair_id %in% pair_id, , drop = FALSE]
  if (nrow(pair) != 1L) stop("Choose one primer pair in Compare.", call. = FALSE)
  source <- primer_alignment_fungal_source(snapshot)
  if (is.null(source)) {
    stop("This snapshot has no verified alignment. Choose another frozen fungal reference version.", call. = FALSE)
  }

  pair$forward_id <- pair$forward_catalog_id
  pair$reverse_id <- pair$reverse_catalog_id
  pair$marker_id <- "ITS_FUNGAL"
  component_ids <- c(pair$forward_id, pair$reverse_id)
  components <- result$components[result$components$catalog_id %in% component_ids, , drop = FALSE]
  components$primer_id <- components$catalog_id
  components$catalog_origin <- components$component_origin
  components$source_url <- ifelse(!is.na(components$primary_reference_url) & nzchar(components$primary_reference_url),
    components$primary_reference_url, components$source_url)
  components$citation <- components$reference

  products <- result$pair_sequences[result$pair_sequences$pair_id == pair$pair_id, , drop = FALSE]
  ids <- as.character(products$accession)
  if (!length(ids) || anyNA(ids) || anyDuplicated(ids) || any(!ids %in% names(snapshot$sequences))) {
    stop("The selected pair does not have a verified reference cohort.", call. = FALSE)
  }
  products$template_id <- ids
  templates <- data.frame(template_id = ids, sequence = unname(snapshot$sequences[ids]),
    marker_id = "ITS_FUNGAL", source_url = paste0("https://www.ncbi.nlm.nih.gov/nuccore/", ids),
    version = snapshot$manifest$id, stringsAsFactors = FALSE)

  sites <- result$sites[result$sites$catalog_id %in% component_ids &
    result$sites$accession %in% ids, , drop = FALSE]
  sites$primer_id <- sites$catalog_id
  sites$template_id <- sites$accession
  sites$atlas_status <- sites$status
  sites$binding_sequence_primer_oriented <- rep(NA_character_, nrow(sites))
  exact <- which(sites$status == "exact_compatible_site")
  sites$status[exact] <- "exact_site"
  for (row in exact) {
    sequence <- snapshot$sequences[[sites$accession[row]]]
    binding <- substr(sequence, sites$start[row], sites$end[row])
    sites$binding_sequence_primer_oriented[row] <- if (sites$direction[row] == "reverse") {
      reverse_complement(binding)
    } else binding
  }

  value <- list(pairs = pair, marker_id = "ITS_FUNGAL", templates = templates,
    components = components, sites = sites, products = products,
    method = result$working_snapshot$derived_combination_context$site_rule,
    settings = result$filters)
  primer_alignment_mixer_study(source, value, pair$pair_id, reference_accession, citation_lookup)
}
