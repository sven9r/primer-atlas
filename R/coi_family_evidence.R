# Summaries and drill-downs are projections of a single accession partition.
coi_family_evidence <- function(scores, pair_id, reference_mode, reference_version,
    score_source, source_sha256 = NA_character_, group_col = "order",
    taxonomic_order_col = "taxonomic_order", expected_counts = NULL,
    taxonomy_sha256 = NA_character_) {
  rows <- as.data.frame(scores)
  required <- c("pair_id", group_col, "accession", "forward_scorable",
    "reverse_scorable", "pair_scorable", "pair_penalty")
  if (!nrow(rows) || !all(required %in% names(rows))) {
    stop("The accession partition lacks the required COI family evidence.")
  }
  if (any(!rows$pair_id %in% pair_id)) stop("The accession partition has the wrong primer pair.")
  available_sites <- rows[c("forward_scorable", "reverse_scorable", "pair_scorable")]
  if (any(!unlist(available_sites, use.names = FALSE) %in% c(TRUE, FALSE)) ||
      any((rows$pair_scorable %in% TRUE) !=
      (rows$forward_scorable %in% TRUE & rows$reverse_scorable %in% TRUE))) {
    stop("The accession partition has missing or inconsistent site availability.")
  }
  rows$target_group <- as.character(rows[[group_col]])
  if (anyNA(rows$target_group) || any(!nzchar(rows$target_group)) ||
      anyNA(rows$accession) || any(!nzchar(rows$accession)) ||
      anyDuplicated(rows[c("target_group", "accession")])) {
    stop("The accession partition lacks unique target-group and accession identities.")
  }
  if (!is.null(expected_counts)) {
    groups <- names(expected_counts)
    observed <- table(factor(rows$target_group, levels = groups))
    if (any(!rows$target_group %in% groups) ||
        !identical(as.integer(observed), as.integer(expected_counts))) {
      stop("Accession rows do not reconcile with the selected cohort denominators.")
    }
  }

  rank_label <- function(values, unresolved) {
    values <- trimws(as.character(values))
    missing <- is.na(values) | tolower(values) %in% c("", tolower(unresolved))
    values[missing] <- unresolved
    values
  }
  # Never substitute the name of a composite target group for an actual order.
  if (!taxonomic_order_col %in% names(rows)) rows[[taxonomic_order_col]] <- NA_character_
  if (!"family" %in% names(rows)) rows$family <- NA_character_
  rows$taxonomic_order <- rank_label(rows[[taxonomic_order_col]], "Order unresolved")
  rows$family_label <- rank_label(rows$family, "Family unresolved")
  rows$family_resolved <- rows$family_label != "Family unresolved"
  rows$reference_mode <- reference_mode
  rows$reference_version <- reference_version
  rows$score_source <- score_source
  rows$source_sha256 <- if (length(source_sha256)) source_sha256 else NA_character_
  rows$taxonomy_sha256 <- if (length(taxonomy_sha256)) taxonomy_sha256 else NA_character_

  for (site in c("forward", "reverse", "pair")) {
    penalty <- paste0(site, "_penalty")
    source <- paste0(site, "_primerminer_penalty")
    if (!penalty %in% names(rows) && source %in% names(rows)) rows[[penalty]] <- rows[[source]]
    if (!penalty %in% names(rows)) rows[[penalty]] <- NA_real_
    score <- suppressWarnings(as.numeric(rows[[penalty]]))
    rows[[paste0(site, "_scored")]] <- rows[[paste0(site, "_scorable")]] %in% TRUE & is.finite(score)
  }

  field <- c("pair_id", "target_group", "taxonomic_order", "family_label", "family_resolved",
    "reference_mode", "reference_version", "score_source", "source_sha256", "taxonomy_sha256")
  median_scored <- function(penalty, scored) {
    if (any(scored)) stats::median(as.numeric(penalty[scored])) else NA_real_
  }
  family_groups <- interaction(rows$target_group, rows$taxonomic_order, rows$family_label,
    drop = TRUE, lex.order = TRUE)
  summary <- do.call(rbind, lapply(split(rows, family_groups), function(x) {
    n_pair_scorable <- sum(x$pair_scorable %in% TRUE)
    n_pair_scored <- sum(x$pair_scored)
    data.frame(x[1L, field, drop = FALSE],
      n_retained = nrow(x),
      source_records_represented = if ("cluster_size" %in% names(x)) sum(x$cluster_size, na.rm = TRUE) else nrow(x),
      n_forward_scorable = sum(x$forward_scorable %in% TRUE),
      n_reverse_scorable = sum(x$reverse_scorable %in% TRUE),
      n_pair_scorable = n_pair_scorable,
      n_forward_scored = sum(x$forward_scored),
      n_reverse_scored = sum(x$reverse_scored),
      n_pair_scored = n_pair_scored,
      pair_scorable_fraction = n_pair_scorable / nrow(x),
      forward_median_penalty = median_scored(x$forward_penalty, x$forward_scored),
      reverse_median_penalty = median_scored(x$reverse_penalty, x$reverse_scored),
      pair_median_penalty = median_scored(x$pair_penalty, x$pair_scored),
      pair_p90_penalty = if (n_pair_scored) unname(stats::quantile(as.numeric(x$pair_penalty[x$pair_scored]), .9)) else NA_real_,
      evidence_status = if (n_pair_scored) "scored" else if (n_pair_scorable) "pair_scores_unavailable" else "zero_both_sites",
      stringsAsFactors = FALSE)
  }))
  names(summary)[names(summary) == "family_label"] <- "family"
  rownames(summary) <- NULL
  list(available = TRUE, reason = NULL, rows = rows, summary = summary)
}

coi_family_unavailable <- function(reason) {
  list(available = FALSE, reason = reason, rows = data.frame(), summary = data.frame())
}

coi_family_accessions <- function(evidence, summary_row) {
  rows <- evidence$rows
  if (!nrow(rows) || !isTRUE(nrow(summary_row) == 1L)) return(rows[FALSE, , drop = FALSE])
  fields <- c("pair_id", "target_group", "taxonomic_order", "reference_mode",
    "reference_version", "score_source", "source_sha256", "taxonomy_sha256")
  keep <- rows$family_label %in% summary_row$family
  for (field in fields) keep <- keep & rows[[field]] %in% summary_row[[field]]
  rows[keep, , drop = FALSE]
}

coi_frozen_family_evidence <- function(reference, pair_id) {
  if (identical(pair_id, "BEEPRIME")) {
    return(coi_family_unavailable("BeePrime uses its separately named study reference."))
  }
  if (!identical(reference$alignment_mode, "full")) {
    return(coi_family_unavailable(paste("Frozen family evidence for", pair_id, "requires verified full alignments. Active reference:", reference$version)))
  }
  key <- paste0("full_order_", tolower(pair_id))
  artifact <- reference$state$manifest$artifacts[[key]]
  if (is.null(artifact)) {
    return(coi_family_unavailable(paste("The verified per-accession score partition is missing for", pair_id, "in", reference$version)))
  }
  tryCatch(coi_family_evidence(coi_reference_pair_sequences(reference, pair_id), pair_id,
    reference$mode, reference$version, key, artifact$sha256,
    expected_counts = reference$counts, taxonomy_sha256 = reference$taxonomy_sha256),
    error = function(e) coi_family_unavailable(paste("The accession evidence could not be verified.", conditionMessage(e))))
}

coi_session_family_evidence <- function(reference, pair_id, pair) {
  if (is.null(pair)) return(coi_family_unavailable("This pair is unavailable in the current session."))
  if (!identical(reference$alignment_mode, "full") ||
      !identical(pair$coi_reference_version, reference$version)) {
    return(coi_family_unavailable("Session family evidence requires scores from the current verified frozen full alignment."))
  }
  tryCatch({
    scores <- pair$pair_template_scores
    scores_sha256 <- digest::digest(scores, algo = "sha256")
    scores$accession <- coi_accession(scores$template)
    for (direction in c("forward", "reverse")) {
      oligo <- pair$primers$sequence[pair$primers$direction %in% direction]
      if (length(oligo) == 1L) scores[[paste0(direction, "_oligo_5to3")]] <- oligo
    }
    membership <- paste(reference$records$target_group, reference$records$accession)
    if (!setequal(paste(scores$order, scores$accession), membership)) {
      stop("The session scores do not cover the frozen accessions.")
    }
    scores <- coi_reference_pair_taxonomy(reference, scores)
    coi_family_evidence(scores, pair_id, "session_full", reference$version,
      "Session PrimerMiner score object", scores_sha256, expected_counts = reference$counts,
      taxonomy_sha256 = reference$taxonomy_sha256)
  }, error = function(e) coi_family_unavailable(paste("The session evidence could not be verified.", conditionMessage(e))))
}

coi_family_display <- function(summary) {
  data.frame(
    Family = summary$family,
    `Taxonomic order` = summary$taxonomic_order,
    Retained = summary$n_retained,
    `Forward scorable` = summary$n_forward_scorable,
    `Reverse scorable` = summary$n_reverse_scorable,
    `Both sites scorable` = summary$n_pair_scorable,
    `Forward penalties (n)` = summary$n_forward_scored,
    `Reverse penalties (n)` = summary$n_reverse_scored,
    `Pair penalties (n)` = summary$n_pair_scored,
    `Forward median` = round(summary$forward_median_penalty, 2),
    `Reverse median` = round(summary$reverse_median_penalty, 2),
    `Pair median` = round(summary$pair_median_penalty, 2),
    `Pair p90` = round(summary$pair_p90_penalty, 2),
    `Pair evidence` = unname(c(scored = "Scored", zero_both_sites = "Zero both-site records",
      pair_scores_unavailable = "Scores unavailable")[summary$evidence_status]),
    check.names = FALSE
  )
}
