# Read-only evidence for one inspected pair. Broad panels use their own
# sequence populations and methods, independently of the session map filters.
primer_explore_broad_fit <- function(pair, marker, target_group, coi_panel = NULL,
    coi_primers = NULL, coi_pairs = NULL, unite_data = NULL, fungal_catalog = NULL,
    components = NULL) {
  use_coi <- identical(marker, "COI") && isTRUE(target_group %in% c("ALL", "METAZOA", "ARTHROPODS"))
  use_unite <- identical(marker, "ITS_FUNGAL") && identical(target_group, "FUNGI")
  evidence <- list(available = FALSE, scope = "", version = "", method = "", reason = "",
    matched_id = NULL, n_references = NA_integer_, summary = data.frame(), source_url = NULL)
  unavailable <- function(reason) {
    evidence$reason <- reason
    evidence
  }
  if (!use_coi && !use_unite) return(unavailable("No broad reference panel is available for this target and marker."))
  evidence$scope <- if (use_coi) "Retained arthropod COI panel" else "Retained UNITE ITS panel"
  if (use_coi) {
    evidence$method <- "PrimerMiner scores the two binding sites in the frozen COI alignments. Both sites match means zero mismatches at both sites."
    if (!isTRUE(coi_panel$mode %in% c("full_release", "full_local"))) {
      return(unavailable("A verified full arthropod COI panel is unavailable."))
    }
    evidence$version <- coi_panel$version
    evidence$n_references <- coi_panel$n_references
  } else {
    evidence$method <- "An exact product requires two unique IUPAC-compatible sites in the frozen UNITE search and an inward span of at least 100 bp."
    if (is.null(unite_data)) return(unavailable("A verified UNITE ITS panel is unavailable."))
    evidence$version <- unite_data$manifest$id
    evidence$n_references <- unite_data$manifest$n_selected
    if (!is.null(unite_data$manifest$source_doi)) {
      evidence$source_url <- paste0("https://doi.org/", unite_data$manifest$source_doi)
    }
  }

  required <- c("pair_id", "pair_label", "forward_primer", "reverse_primer", "forward_sequence", "reverse_sequence")
  if (!is.data.frame(pair) || nrow(pair) != 1L || !all(required %in% names(pair))) {
    return(unavailable("Choose one combination to check broader reference evidence."))
  }
  chemical_sequence <- function(sequence) toupper(gsub("[[:space:]]", "", as.character(sequence)))
  for (role in c("forward", "reverse")) {
    field <- paste0(role, "_sequence")
    sequence <- pair[[field]]
    if (!is.null(components)) {
      component <- components$primer_id == pair[[paste0(role, "_id")]] & components$direction == role
      sequence <- components$source_sequence[which(component)]
    }
    if (length(sequence) != 1L || is.na(sequence) || !nzchar(chemical_sequence(sequence))) {
      return(unavailable("The exact source sequence of a selected oligo is unavailable."))
    }
    pair[[field]] <- chemical_sequence(sequence)
  }

  if (use_coi) {
    if (!is.data.frame(coi_primers) || !all(c("pair_id", "sequence", "direction") %in% names(coi_primers)) ||
        !is.data.frame(coi_pairs) || !all(c("pair_id", "marker_id") %in% names(coi_pairs))) {
      return(unavailable("The curated COI scoring catalog is unavailable."))
    }
    scored_ids <- unique(coi_panel$overview$pair_id[coi_panel$overview$order %in% names(coi_panel$counts)])
    eligible_ids <- setdiff(intersect(coi_pairs$pair_id[coi_pairs$marker_id %in% "COI"], scored_ids), "BEEPRIME")
    catalog <- coi_primers[coi_primers$pair_id %in% eligible_ids, , drop = FALSE]
    sequence <- chemical_sequence(catalog$sequence)
    f_ids <- catalog$pair_id[catalog$direction %in% "forward" & sequence %in% pair$forward_sequence]
    r_ids <- catalog$pair_id[catalog$direction %in% "reverse" & sequence %in% pair$reverse_sequence]
    id <- intersect(f_ids, r_ids)
    if (length(id) != 1L) {
      return(unavailable("This combination has no unique exact oligo match in the full COI scoring catalog."))
    }
    scores <- coi_panel$pair_templates
    group <- names(coi_panel$counts)
    fields <- c("order", "pair_id", "pair_scorable", "perfect_match_pair")
    if (!is.data.frame(scores) || !all(fields %in% names(scores))) {
      return(unavailable("The selected COI release lacks verified per-template binding-site scores."))
    }
    rows <- scores[scores$pair_id %in% id & scores$order %in% group, , drop = FALSE]
    counts <- function(values) as.integer(table(factor(values, levels = group)))
    n_total <- counts(rows$order)
    if (!length(group) || !identical(n_total, as.integer(coi_panel$counts))) {
      return(unavailable("The pair's binding-site scores do not cover the retained COI panel."))
    }
    scorable <- rows$pair_scorable %in% TRUE
    evidence$summary <- data.frame(`Arthropod group` = group, `Retained records` = n_total,
      `Both sites match` = counts(rows$order[scorable & rows$perfect_match_pair %in% TRUE]),
      `Both sites scorable` = counts(rows$order[scorable]), check.names = FALSE)
    evidence$matched_id <- id
  } else {
    assembled <- unite_reference_with_candidates(unite_data, pair, catalog = fungal_catalog)
    if (nrow(assembled$available_pairs) != 1L) {
      reason <- assembled$unavailable_pairs$reason
      if (length(reason) == 1L && !is.na(reason) && nzchar(reason)) return(unavailable(reason))
      return(unavailable("The selected oligos are outside the frozen UNITE component search."))
    }
    fit <- unite_reference_pair_fit(assembled$data, pair$pair_id, rank = "class")
    groups <- fit$summary
    evidence$summary <- data.frame(Class = groups$taxon, `Parent lineage` = groups$parent_path,
      `Retained records` = groups$n_selected, `Exact products` = groups$n_exact_products,
      `One exact site` = groups$n_single_sites, `No exact sites` = groups$n_no_exact_sites,
      `Unresolved sites` = groups$n_unresolved, `Search unavailable` = groups$n_unavailable,
      `Product withheld` = groups$n_withheld, check.names = FALSE)
    evidence$matched_id <- pair$pair_id
  }
  evidence$available <- TRUE
  evidence
}
