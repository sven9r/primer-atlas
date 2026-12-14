#!/usr/bin/env Rscript

source("R/functions.R")

forward_sequence <- "CWAATCAYARRGATATTGG"
reverse_sequence <- "CHACATAATAHGTRTCATG"
reference <- clean_sequence(
  parse_fasta("data/reference/coi_reference_NC_001322.1.fasta")[[1]]
)
located <- locate_primer_pair(
  reference_sequence = reference,
  forward_sequence = forward_sequence,
  reverse_sequence = reverse_sequence
)

stopifnot(
  located$best$start_forward == 23L,
  located$best$end_forward == 41L,
  located$best$start_reverse == 1096L,
  located$best$end_reverse == 1114L
)

primer_rows <- data.frame(
  pair_id = rep("CUSTOM_BOUNDS", 2L),
  pair_label = rep("Custom bounds regression", 2L),
  direction = c("forward", "reverse"),
  sequence = c(forward_sequence, reverse_sequence),
  stringsAsFactors = FALSE
)
geometry <- data.frame(
  forward_start = located$best$start_forward,
  forward_end = located$best$end_forward,
  reverse_start = located$best$start_reverse,
  reverse_end = located$best$end_reverse
)
# Supplement 5 uses 801 alignment columns and a +40 coordinate offset.
# Reproduce the same scoring boundary without the external 67,352-row panel.
alignment_offset <- 40L
alignment_width <- 801L
aligned <- paste0(strrep("-", alignment_offset), substr(reference, 1L, alignment_width - alignment_offset))
taxonomy <- data.frame(
  accession = c("fixture_1", "fixture_2"),
  cluster_size = c(1L, 2L)
)
alignment_path <- tempfile(fileext = ".fasta")
writeLines(c(">fixture_1", aligned, ">fixture_2", tolower(aligned)), alignment_path)
result <- tryCatch(
  score_primer_pair_expanded_reference(
    alignment_path = alignment_path,
    taxonomy = taxonomy,
    primer_rows = primer_rows,
    geometry = geometry,
    alignment_offset = alignment_offset
  ),
  finally = unlink(alignment_path)
)

stopifnot(
  setequal(result$scores$accession, taxonomy$accession),
  result$overall$source_records_represented == sum(taxonomy$cluster_size),
  all(result$scores$forward_scorable),
  all(!result$scores$reverse_scorable),
  all(is.na(result$scores$pair_penalty)),
  !isTRUE(result$overall$reference_suitable),
  all(!result$scores$pair_scorable),
  grepl(
    "Reverse primer requests alignment columns 1136–1154, outside the expanded reference span 1–801.",
    result$overall$reference_limitation_reason,
    fixed = TRUE
  ),
  grepl(
    "does not span both primer sites",
    result$overall$reference_limitation_reason,
    fixed = TRUE
  )
)

message("Expanded-reference out-of-bounds custom-pair regression passed.")
