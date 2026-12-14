# Rank levels used by the retained and historical COI score cohorts. Genus
# and species keys use family context even if only one cohort has subfamilies.
.reference_lineage_ranks <- list(
  order = "order",
  family = c("order", "family"),
  subfamily = c("order", "family", "subfamily"),
  genus = c("order", "family", "genus"),
  species = c("order", "family", "genus", "species")
)

.reference_lineage_names <- function(rows, rank) {
  if (!rank %in% names(rows)) return(rep(NA_character_, nrow(rows)))
  values <- trimws(as.character(rows[[rank]]))
  unresolved <- grepl(
    "(^|[[:space:]])(unresolved|unclassified|unidentified|unknown|uncultured)([[:space:]]|$)",
    values, ignore.case = TRUE
  ) | values %in% c("", "NA", "N/A")
  if (rank == "species") {
    qualifiers <- "(^|[[:space:](])(sp|spp|cf|aff|nr|indet)([[:space:]).]|$)"
    unresolved <- unresolved | grepl(qualifiers, values, ignore.case = TRUE) |
      !grepl("[[:space:]]", values)
  }
  values[unresolved] <- NA_character_
  values
}

.reference_lineage_taxa <- function(rows, rank) {
  if (length(rank) != 1L || !rank %in% names(.reference_lineage_ranks)) {
    stop("Unsupported reference lineage rank")
  }
  ranks <- .reference_lineage_ranks[[rank]]
  values <- lapply(ranks, function(level) .reference_lineage_names(rows, level))
  as.data.frame(stats::setNames(values, ranks), stringsAsFactors = FALSE)
}

.reference_lineage_taxon_keys <- function(taxa) {
  if (!nrow(taxa)) return(character())
  # Length prefixes make keys stable and unambiguous, even with punctuation
  # in a reported taxon name. A zero-length value represents an unknown rank.
  pieces <- lapply(taxa, function(values) {
    ifelse(is.na(values), "0:", paste0(nchar(values, type = "bytes"), ":", values))
  })
  do.call(paste0, unname(pieces))
}

reference_lineage_keys <- function(rows, rank) {
  .reference_lineage_taxon_keys(.reference_lineage_taxa(rows, rank))
}

reference_lineage_comparison <- function(rows, rank, region_col = "region_subset", include_scores = TRUE) {
  taxa <- .reference_lineage_taxa(rows, rank)
  keys <- .reference_lineage_taxon_keys(taxa)
  first <- !duplicated(keys)
  out <- taxa[first, , drop = FALSE]
  known <- stats::complete.cases(out)
  out$lineage_key <- keys[first]
  labels <- lapply(names(taxa), function(level) {
    values <- out[[level]]
    values[is.na(values)] <- paste("Unresolved", level)
    values
  })
  out$lineage <- do.call(paste, c(labels, sep = " / "))

  required <- c("accession", region_col, if (include_scores) c("pair_scorable", "pair_penalty"))
  if (nrow(rows) && !all(required %in% names(rows))) {
    stop("Reference lineage comparison is missing accession, region or pair-score columns")
  }
  region <- rows[[region_col]]
  if (nrow(rows) && (any(!region %in% c("A", "B")) || anyNA(rows$accession) ||
      any(rows$accession == "") || anyDuplicated(rows[, c(region_col, "accession"), drop = FALSE]))) {
    stop("Reference lineage comparison requires unique accession identities within each region")
  }
  groups <- split(seq_along(keys), factor(keys, levels = out$lineage_key))
  species <- .reference_lineage_names(rows, "species")
  if (include_scores) {
    scorable <- rows$pair_scorable %in% TRUE
    penalty <- as.numeric(rows$pair_penalty)
  }

  summarize <- function(indices) {
    counts <- c(n_references = length(indices),
                n_named_species = length(unique(species[indices][!is.na(species[indices])])))
    if (!include_scores) return(counts)
    scores <- penalty[indices[scorable[indices] & is.finite(penalty[indices])]]
    iqr <- if (length(scores) >= 2L) stats::quantile(scores, c(.25, .75), names = FALSE) else c(NA_real_, NA_real_)
    c(
      counts,
      n_pair_scorable = sum(scorable[indices]),
      pair_scorable_fraction = if (length(indices)) mean(scorable[indices]) else NA_real_,
      n_penalty = length(scores),
      pair_median_penalty = if (length(scores)) stats::median(scores) else NA_real_,
      pair_penalty_q25 = iqr[1],
      pair_penalty_q75 = iqr[2]
    )
  }
  for (side in c("A", "B")) {
    stats <- vapply(groups, function(i) summarize(i[region[i] == side]), summarize(integer()))
    columns <- as.data.frame(t(stats), stringsAsFactors = FALSE)
    names(columns) <- paste0(tolower(side), "_", names(columns))
    out[names(columns)] <- columns
  }
  out$n_shared_named_species <- vapply(groups, function(indices) {
    named <- indices[!is.na(species[indices])]
    length(intersect(species[named[region[named] == "A"]], species[named[region[named] == "B"]]))
  }, integer(1))
  shared <- out$a_n_references > 0L & out$b_n_references > 0L
  out$coverage <- rep("unresolved", nrow(out))
  out$coverage[known & shared] <- "shared"
  out$coverage[known & !shared & out$a_n_references > 0L] <- "only A"
  out$coverage[known & !shared & out$b_n_references > 0L] <- "only B"
  if (include_scores) {
    out$median_penalty_difference_b_minus_a <- out$b_pair_median_penalty - out$a_pair_median_penalty
    out$scorable_fraction_difference_b_minus_a <- out$b_pair_scorable_fraction - out$a_pair_scorable_fraction
    out$median_penalty_difference_b_minus_a[!(shared & known)] <- NA_real_
    out$scorable_fraction_difference_b_minus_a[!(shared & known)] <- NA_real_
  }
  out <- out[order(match(out$coverage, c("shared", "only A", "only B", "unresolved")),
                   -(out$a_n_references + out$b_n_references), out$lineage), , drop = FALSE]
  rownames(out) <- NULL
  out
}


reference_lineage_alignment_profile <- function(sequences, subsets) {
  if (length(sequences) != length(subsets) || any(!subsets %in% c("A", "B"))) {
    stop("Aligned sequences and A/B subset labels must be parallel")
  }
  widths <- unique(nchar(sequences[!is.na(sequences)]))
  if (length(widths) > 1L) stop("Aligned sequences must have one shared width")
  width <- if (length(widths)) widths else 0L
  positions <- seq_len(width)
  bases <- c("A", "C", "G", "T")
  sequences <- toupper(sequences)
  counts <- lapply(c(A = "A", B = "B"), function(subset) {
    aligned <- sequences[subsets == subset]
    vapply(positions, function(position) {
      tabulate(match(substring(aligned, position, position), bases), nbins = length(bases))
    }, integer(length(bases)))
  })

  out <- data.frame(alignment_column = positions)
  for (subset in names(counts)) {
    side <- counts[[subset]]
    columns <- list(
      n_references = rep(sum(subsets == subset), width),
      n_canonical = colSums(side),
      consensus = vapply(positions, function(i) {
        maximum <- max(side[, i])
        if (maximum == 0L) return(NA_character_)
        paste(bases[side[, i] == maximum], collapse = "/")
      }, character(1)),
      n_A = side[1L, ], n_C = side[2L, ], n_G = side[3L, ], n_T = side[4L, ]
    )
    names(columns) <- paste0(tolower(subset), "_", names(columns))
    out[names(columns)] <- columns
  }

  comparable <- out$a_n_canonical > 0L & out$b_n_canonical > 0L
  out$base_frequency_total_variation <- rep(NA_real_, width)
  if (any(comparable)) {
    a <- sweep(counts$A[, comparable, drop = FALSE], 2L, out$a_n_canonical[comparable], "/")
    b <- sweep(counts$B[, comparable, drop = FALSE], 2L, out$b_n_canonical[comparable], "/")
    out$base_frequency_total_variation[comparable] <- colSums(abs(a - b)) / 2
  }
  out
}
