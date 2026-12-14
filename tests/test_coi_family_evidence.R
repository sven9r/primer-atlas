#!/usr/bin/env Rscript
.libPaths(c(file.path(getwd(), ".Rlib"), .libPaths()))
source("R/functions.R")
source("R/data_layer.R")
source("R/coi_retention.R")
source("R/coi_scoring.R")
source("R/coi_reference.R")
source("R/coi_family_evidence.R")

scores <- data.frame(
  pair_id = "MCO", pair_label = "Leray 313", order = "Acari",
  accession = paste0("fixture", 1:7, ".1"),
  taxonomic_order = c("Ixodida", "Ixodida", "Ixodida", "Mesostigmata", "", "Mesostigmata", "Ixodida"),
  family = c("Exampleidae", "Exampleidae", "Exampleidae", "Exampleidae", NA, "NoSitesidae", "Incompleteidae"),
  forward_scorable = c(TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE),
  reverse_scorable = c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE),
  pair_scorable = c(TRUE, TRUE, FALSE, TRUE, TRUE, FALSE, TRUE),
  forward_penalty = c(10, 30, NA, 100, 20, 70, 40),
  reverse_penalty = c(0, 8, 5, 0, 0, NA, 0),
  pair_penalty = c(10, 38, NA, 100, 20, NA, NA),
  stringsAsFactors = FALSE
)
scores$cluster_size <- 1L
scores$perfect_match_pair <- FALSE
scores$terminal_3_mismatch_pair <- scores$forward_penalty > 0 & scores$pair_scorable

source_sha <- strrep("a", 64L)
make_evidence <- function(rows = scores) {
  coi_family_evidence(
    rows, "MCO", "full_release", "fixture-v1", "fixture-scores.csv",
    source_sha256 = source_sha, expected_counts = c(Acari = nrow(scores))
  )
}
missing_status <- scores
missing_status$pair_scorable[1L] <- NA
invalid <- tryCatch(make_evidence(missing_status), error = identity)
stopifnot(inherits(invalid, "error"), grepl("missing or inconsistent", conditionMessage(invalid)))

fixture <- make_evidence()
summary <- fixture$summary
stopifnot(sum(scores$pair_scorable) / nrow(scores) < 0.8,
  nrow(summary) == 5L, sum(summary$n_retained) == 7L,
  all(summary$pair_id == "MCO"), all(summary$target_group == "Acari"),
  all(summary$reference_mode == "full_release"), all(summary$reference_version == "fixture-v1"),
  all(summary$score_source == "fixture-scores.csv"), all(summary$source_sha256 == source_sha))

ixodida <- subset(summary, taxonomic_order == "Ixodida" & family == "Exampleidae")
stopifnot(nrow(ixodida) == 1L, ixodida$family_resolved, ixodida$evidence_status == "scored",
  ixodida$n_retained == 3L, ixodida$n_forward_scorable == 2L,
  ixodida$n_reverse_scorable == 3L, ixodida$n_pair_scorable == 2L,
  ixodida$n_forward_scored == 2L, ixodida$n_reverse_scored == 3L,
  ixodida$n_pair_scored == 2L, ixodida$pair_median_penalty == 24,
  isTRUE(all.equal(ixodida$pair_p90_penalty, 35.2)))
ixodida_accessions <- coi_family_accessions(fixture, ixodida)
stopifnot(setequal(ixodida_accessions$accession, scores$accession[1:3]),
  all(ixodida_accessions$taxonomic_order == "Ixodida"),
  all(ixodida_accessions$reference_version == ixodida$reference_version),
  all(ixodida_accessions$score_source == ixodida$score_source),
  all(ixodida_accessions$source_sha256 == ixodida$source_sha256))
different_source <- ixodida
different_source$source_sha256 <- strrep("b", 64L)
stopifnot(nrow(coi_family_accessions(fixture, different_source)) == 0L)

other_order <- subset(summary, taxonomic_order == "Mesostigmata" & family == "Exampleidae")
stopifnot(identical(coi_family_accessions(fixture, other_order)$accession, scores$accession[4]),
  other_order$pair_median_penalty == 100)

zero <- subset(summary, family == "NoSitesidae")
missing_scores <- subset(summary, family == "Incompleteidae")
unresolved <- subset(summary, family == "Family unresolved")
unresolved_accessions <- coi_family_accessions(fixture, unresolved)
stopifnot(nrow(zero) == 1L, zero$family_resolved, zero$evidence_status == "zero_both_sites",
  zero$n_retained == 1L, zero$n_pair_scorable == 0L, zero$n_pair_scored == 0L,
  is.na(zero$pair_median_penalty),
  nrow(missing_scores) == 1L, missing_scores$evidence_status == "pair_scores_unavailable",
  missing_scores$n_pair_scorable == 1L, missing_scores$n_pair_scored == 0L,
  is.na(missing_scores$pair_median_penalty),
  nrow(unresolved) == 1L, !unresolved$family_resolved, unresolved$evidence_status == "scored",
  unresolved$taxonomic_order == "Order unresolved", unresolved$pair_median_penalty == 20,
  identical(unresolved_accessions$accession, scores$accession[5]), is.na(unresolved_accessions$family),
  unresolved_accessions$family_label == "Family unresolved")

records <- data.frame(target_group = scores$order, accession = scores$accession)
reference <- list(
  mode = "full_release", alignment_mode = "full", version = "fixture-v1",
  state = list(manifest = list(artifacts = list())),
  overview = data.frame(order = "Acari", pair_id = "MCO", n_templates = nrow(scores)),
  counts = c(Acari = nrow(scores)), records = records, taxonomy = data.frame(),
  cache = new.env(parent = emptyenv())
)
unavailable <- coi_frozen_family_evidence(reference, "MCO")
stopifnot(identical(unavailable$available, FALSE), nrow(unavailable$summary) == 0L,
  is.character(unavailable$reason), length(unavailable$reason) == 1L, nzchar(unavailable$reason))

# Exercise verified reading even in a checkout without the audited full panel.
partition_path <- tempfile(fileext = ".csv")
frozen_scores <- scores
frozen_scores$template <- frozen_scores$accession
frozen_scores$forward_terminal_3_mismatches <- 0L
frozen_scores$reverse_terminal_3_mismatches <- 0L
frozen_scores$family <- "Staleidae"
frozen_scores$taxonomic_order <- "Stale order"
write.csv(frozen_scores, partition_path, row.names = FALSE, na = "")
reference$state$manifest$artifacts$full_order_mco <- list(
  local_path = partition_path, sha256 = atlas_sha256(partition_path), rows = nrow(scores))
reference$taxonomy <- .coi_reference_taxonomy(
  cbind(records, order = scores$taxonomic_order, family = scores$family),
  "Acari", records)
verified <- coi_frozen_family_evidence(reference, "MCO")
stopifnot(verified$available, identical(verified$summary$family, summary$family),
  identical(verified$summary$taxonomic_order, summary$taxonomic_order),
  identical(verified$summary$pair_median_penalty, summary$pair_median_penalty),
  all(verified$summary$score_source == "full_order_mco"))
corrupt_reference <- reference
corrupt_reference$state$manifest$artifacts$full_order_mco$sha256 <- strrep("0", 64L)
corrupt <- coi_frozen_family_evidence(corrupt_reference, "MCO")
stopifnot(!corrupt$available, grepl("checksum", corrupt$reason, fixed = TRUE))
unlink(partition_path)

# Session scores can be joined only to the same full cohort and exact membership.
session_scores <- frozen_scores
session_scores$pair_id <- "CUSTOM_FIXTURE"
session_pair <- list(coi_reference_version = reference$version, pair_template_scores = session_scores,
  primers = data.frame(direction = c("forward", "reverse"), sequence = c("ACTG", "TCGA")))
session_evidence <- coi_session_family_evidence(reference, "CUSTOM_FIXTURE", session_pair)
stopifnot(session_evidence$available,
  all(session_evidence$summary$reference_mode == "session_full"),
  all(session_evidence$summary$reference_version == reference$version),
  all(session_evidence$summary$source_sha256 == digest::digest(session_scores, algo = "sha256")),
  all(session_evidence$rows$forward_oligo_5to3 == "ACTG"),
  all(session_evidence$rows$reverse_oligo_5to3 == "TCGA"),
  identical(session_evidence$summary$pair_median_penalty, summary$pair_median_penalty))
session_pair$coi_reference_version <- "different-version"
stopifnot(!coi_session_family_evidence(reference, "CUSTOM_FIXTURE", session_pair)$available)
session_pair$coi_reference_version <- reference$version
session_pair$pair_template_scores <- session_scores[-1L, ]
stopifnot(!coi_session_family_evidence(reference, "CUSTOM_FIXTURE", session_pair)$available)
session_pair$pair_template_scores <- session_scores
preview_reference <- reference
preview_reference$alignment_mode <- "legacy_centroid_preview"
stopifnot(!coi_session_family_evidence(preview_reference, "CUSTOM_FIXTURE", session_pair)$available,
  !coi_frozen_family_evidence(preview_reference, "MCO")$available,
  !coi_frozen_family_evidence(reference, "BEEPRIME")$available)

# The targeted complete-COX1 ZBJ cohorts have different group denominators and
# use source_group for navigation while retaining the constituent order.
targeted_path <- "data/derived/targeted_zbj_sequence_scores.csv.gz"
targeted_scores <- read.csv(targeted_path, stringsAsFactors = FALSE)
targeted_overall <- read.csv("data/derived/targeted_zbj_overall_summary.csv", stringsAsFactors = FALSE)
targeted_sha <- atlas_sha256(targeted_path)
for (pair in c("ZBJ_ART", "ZBJ_ART_DEG")) {
  targeted_scope <- targeted_overall[targeted_overall$pair_id == pair, ]
  expected_counts <- setNames(targeted_scope$n_sequences, targeted_scope$source_group)
  targeted <- coi_family_evidence(
    targeted_scores[targeted_scores$pair_id == pair, ], pair, "targeted_zbj", "2026-07-29",
    targeted_path, source_sha256 = targeted_sha, group_col = "source_group",
    taxonomic_order_col = "order", expected_counts = expected_counts
  )
  retained <- tapply(targeted$summary$n_retained, targeted$summary$target_group, sum)
  scorable <- tapply(targeted$summary$n_pair_scorable, targeted$summary$target_group, sum)
  ixodidae <- subset(targeted$summary, target_group == "Acari" & family == "Ixodidae")
  ixodidae_accessions <- coi_family_accessions(targeted, ixodidae)
  stopifnot(identical(as.integer(retained[names(expected_counts)]), as.integer(expected_counts)),
    identical(as.integer(scorable[targeted_scope$source_group]), as.integer(targeted_scope$n_pair_scorable)),
    nrow(ixodidae) == 1L, ixodidae$taxonomic_order == "Ixodida",
    nrow(ixodidae_accessions) == 157L, ixodidae$n_pair_scorable == 156L,
    all(ixodidae_accessions$pair_id == pair), all(ixodidae_accessions$source_sha256 == targeted_sha))
}

# The complete local cohort is provisioned for release verification and may be
# absent in clean CI workers. The synthetic tests above require no release data.
local_manifest <- "data/provenance/order_scoring_manifest.csv"
if (file.exists(local_manifest)) {
  manifest_path <- atlas_manifest_path("COI")
  state <- list(manifest = jsonlite::read_json(manifest_path, simplifyVector = FALSE),
    source = manifest_path, stale = FALSE)
  local_reference <- coi_reference_load(state)
  stopifnot(local_reference$mode == "full_local")
  mco <- coi_frozen_family_evidence(local_reference, "MCO")
  expected <- local_reference$overview[local_reference$overview$pair_id == "MCO", ]
  observed <- mco$summary
  stopifnot(mco$available,
    sum(observed$n_retained) == sum(expected$n_templates),
    sum(observed$n_pair_scorable) == sum(expected$n_pair_scorable),
    all(observed$reference_mode == "full_local"), all(observed$reference_version == local_reference$version),
    all(observed$source_sha256 == local_reference$state$manifest$artifacts$full_order_mco$sha256))

  if (identical(local_reference$version, "local-2026-10-11 14:12:44 UTC")) {
    stopifnot(sum(expected$n_templates) == 12860L, sum(expected$n_pair_scorable) == 9948L,
      sum(expected$n_pair_scorable) / sum(expected$n_templates) < 0.8)
    culicidae <- subset(observed, target_group == "Diptera" & family == "Culicidae")
    chironomidae <- subset(observed, target_group == "Diptera" & family == "Chironomidae")
    exact <- coi_family_accessions(mco, culicidae)
    n_pair_scored <- sum(exact$pair_scorable %in% TRUE & is.finite(exact$pair_penalty))
    stopifnot(nrow(culicidae) == 1L, culicidae$taxonomic_order == "Diptera",
      culicidae$n_retained == nrow(exact), culicidae$n_retained == 344L,
      culicidae$n_forward_scorable == 342L, culicidae$n_reverse_scorable == 344L,
      culicidae$n_pair_scorable == 342L, culicidae$n_pair_scored == n_pair_scored,
      culicidae$n_pair_scored == 342L,
      isTRUE(all.equal(culicidae$pair_median_penalty, 39.44)),
      isTRUE(all.equal(culicidae$pair_median_penalty, median(exact$pair_penalty, na.rm = TRUE))),
      nrow(chironomidae) == 1L, chironomidae$n_retained == 6L, chironomidae$n_forward_scorable == 6L,
      chironomidae$n_reverse_scorable == 0L, chironomidae$n_pair_scorable == 0L,
      chironomidae$evidence_status == "zero_both_sites",
      sum(observed$n_retained[!observed$family_resolved]) == 63L)

    expected_accessions <- subset(local_reference$taxonomy,
      target_group == "Diptera" & family == "Culicidae")$accession
    stopifnot(setequal(exact$accession, expected_accessions), !anyDuplicated(exact$accession),
      all(exact$reference_version == culicidae$reference_version),
      all(exact$source_sha256 == culicidae$source_sha256))
  }
}
message("COI family evidence, retained/site/score denominators and accession reconciliation passed.")
