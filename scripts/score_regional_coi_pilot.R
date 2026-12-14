#!/usr/bin/env Rscript

source("R/functions.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript scripts/score_regional_coi_pilot.R OUTPUT_DIRECTORY")
directory <- normalizePath(args[[1]], mustWork = TRUE)
alignment_file <- file.path(directory, "Lepidoptera_COX1_reference_aligned.fasta")
specimens <- read.csv(file.path(directory, "selected_specimens.csv"), colClasses = "character")
required <- c("template", "order", "family", "region", "locality_key")
stopifnot(nrow(specimens) > 0L, all(required %in% names(specimens)),
  !anyNA(specimens[required]), all(vapply(specimens[required], function(x) all(nzchar(x)), logical(1))),
  !anyDuplicated(specimens$template), all(specimens$order == "Lepidoptera"),
  setequal(specimens$region, c("Madagascar", "Finland")))

# Require an unchanged marker anchor and an exact, unique match to the specimen register.
anchor <- unname(parse_fasta("data/reference/coi_reference_NC_001322.1.fasta"))
aligned <- parse_fasta(alignment_file)
ids <- sub("[[:space:]].*$", "", names(aligned))
is_anchor <- ids == "NC_001322.1_COX1_reference"
stopifnot(sum(is_anchor) == 1L, identical(unname(aligned[is_anchor]), anchor),
  all(nchar(aligned) == nchar(anchor)), !anyDuplicated(ids),
  setequal(ids[!is_anchor], specimens$template))
aligned <- unname(aligned[match(specimens$template, ids)])

pairs <- c("BF1_BR1", "FWH2", "FWH2_EPTDR2N")
bindings <- read.csv("data/derived/primer_bindings.csv")
bindings <- bindings[bindings$pair_id %in% pairs, ]
stopifnot(nrow(bindings) == length(pairs) * 2L,
  !anyDuplicated(bindings[c("pair_id", "direction")]),
  all(bindings$reference_accession == "NC_001322.1"),
  all(bindings$alignment_end - bindings$alignment_start + 1L == nchar(bindings$sequence)))

canonical_count <- function(x) nchar(gsub("[^ACGT]", "", x))
score_direction <- function(binding) {
  start <- binding$alignment_start
  end <- binding$alignment_end
  bases <- substring(aligned, start, end)
  complete <- grepl("^[ACGT]+$", bases)
  interior <- canonical_count(substr(aligned, 1L, start - 1L)) >= 40L &
    canonical_count(substring(aligned, end + 1L)) >= 40L
  evaluated <- suppressMessages(atlas_evaluate_primer(
    alignment_imp = alignment_file, primer_sequ = binding$sequence, start = start, stop = end,
    forward = binding$direction == "forward", gap_NA = TRUE, N_NA = TRUE,
    mm_position = "Position_v1", mm_type = "Type_v1", adjacent = 2, sequ_names = TRUE
  ))
  index <- match(specimens$template, evaluated$Template)
  stopifnot(!anyNA(index))
  penalty <- evaluated$sum[index]
  trusted <- complete & interior
  stopifnot(all(is.finite(penalty[trusted])))
  terminal <- rowSums(evaluated[index, c("V1", "V2", "V3"), drop = FALSE] > 0) > 0
  data.frame(
    scorable = trusted, penalty = ifelse(trusted, penalty, NA_real_),
    terminal_3_mismatch = ifelse(trusted, terminal, NA),
    unavailable_reason = ifelse(!complete, "noncanonical_or_missing_site",
      ifelse(!interior, "fewer_than_40_observed_flanking_bases", "")),
    stringsAsFactors = FALSE
  )
}

scores <- do.call(rbind, lapply(pairs, function(pair) {
  rows <- bindings[bindings$pair_id == pair, ]
  forward <- score_direction(rows[rows$direction == "forward", ])
  reverse <- score_direction(rows[rows$direction == "reverse", ])
  both <- forward$scorable & reverse$scorable
  names(forward) <- paste0("forward_", names(forward))
  names(reverse) <- paste0("reverse_", names(reverse))
  data.frame(specimens, pair_id = pair, pair_label = rows$pair_label[1L],
    forward, reverse, pair_scorable = both,
    pair_penalty = forward$forward_penalty + reverse$reverse_penalty,
    terminal_3_mismatch = ifelse(both,
      forward$forward_terminal_3_mismatch | reverse$reverse_terminal_3_mismatch, NA),
    stringsAsFactors = FALSE)
}))

# All summaries report raw counts alongside equal-locality and equal-family means.
# Sites with no scores contribute to the scoreability denominator but have no penalty.
safe_mean <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
safe_quantile <- function(x, probability) {
  if (any(is.finite(x))) unname(quantile(x, probability, na.rm = TRUE)) else NA_real_
}
group_apply <- function(rows, columns, summarize) {
  groups <- split(rows, interaction(rows[columns], drop = TRUE, lex.order = TRUE))
  do.call(rbind, lapply(groups, function(x) cbind(x[1L, columns, drop = FALSE], summarize(x))))
}
family_locality_metrics <- function(x) {
  data.frame(scorable_fraction = mean(x$pair_scorable),
    mean_penalty = safe_mean(x$pair_penalty),
    terminal_3_fraction = safe_mean(x$terminal_3_mismatch))
}
family_metrics <- function(x) {
  localities <- group_apply(x, "locality_key", family_locality_metrics)
  data.frame(
    n_specimens = nrow(x), n_localities = nrow(localities),
    n_pair_scorable = sum(x$pair_scorable), n_localities_scorable = sum(is.finite(localities$mean_penalty)),
    pair_scorable_fraction = mean(x$pair_scorable),
    median_pair_penalty = safe_quantile(x$pair_penalty, 0.5),
    p90_pair_penalty = safe_quantile(x$pair_penalty, 0.9),
    terminal_3_fraction_scorable = safe_mean(x$terminal_3_mismatch),
    equal_locality_scorable_fraction = mean(localities$scorable_fraction),
    equal_locality_mean_penalty = safe_mean(localities$mean_penalty),
    equal_locality_terminal_3_fraction = safe_mean(localities$terminal_3_fraction))
}
order_metrics <- function(x) {
  families <- group_apply(x, "family", family_metrics)
  cbind(family_metrics(x)[c("n_specimens", "n_localities", "n_pair_scorable",
    "n_localities_scorable", "pair_scorable_fraction", "median_pair_penalty",
    "p90_pair_penalty", "terminal_3_fraction_scorable")],
    n_families = nrow(families),
    n_families_scorable = sum(families$n_pair_scorable > 0L),
    equal_family_locality_scorable_fraction = mean(families$equal_locality_scorable_fraction),
    equal_family_locality_mean_penalty = safe_mean(families$equal_locality_mean_penalty),
    equal_family_locality_terminal_3_fraction = safe_mean(families$equal_locality_terminal_3_fraction))
}

groups <- c("region", "order", "pair_id", "pair_label")
family_summary <- group_apply(scores, c(groups, "family"), family_metrics)
order_summary <- group_apply(scores, groups, order_metrics)

# Head-to-head evidence uses the same fully scorable specimens for every pair,
# with the same represented family names on both sides.
common_templates <- names(which(table(scores$template[scores$pair_scorable]) == length(pairs)))
common <- scores[scores$template %in% common_templates, ]
common_families <- intersect(common$family[common$region == "Madagascar"],
  common$family[common$region == "Finland"])
common <- common[common$family %in% common_families, ]
paired <- if (nrow(common)) {
  group_apply(common, groups, order_metrics)
} else {
  order_summary[0, , drop = FALSE]
}

paired_family <- if (nrow(common)) {
  group_apply(common, c(groups, "family"), family_metrics)
} else {
  family_summary[0, , drop = FALSE]
}
outputs <- list(specimen_scores = scores, family_summary = family_summary,
  order_summary = order_summary, paired_order_summary = paired, paired_family_summary = paired_family)
for (name in names(outputs)) {
  write.csv(outputs[[name]], file.path(directory, paste0(name, ".csv")), row.names = FALSE, na = "")
}
cat(sprintf("Scored %d specimen records across %d assays. Common evidence spans %d shared families.\n",
  nrow(specimens), length(pairs), length(common_families)))
