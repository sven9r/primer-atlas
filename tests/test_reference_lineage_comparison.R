#!/usr/bin/env Rscript

source("R/reference_lineage_comparison.R")

scores <- data.frame(
  accession = paste0("EX", seq_len(13), ".1"),
  region_subset = c("A", "A", "A", "B", "B", "A", "B", "A", "B", "A", "B", "A", "B"),
  order = c(rep("Diptera", 7), rep("Coleoptera", 2), rep("Acari", 2), rep("Collembola", 2)),
  family = c(rep("Drosophilidae", 6), "Chironomidae", "Drosophilidae", "Drosophilidae",
             "Ascidae", "Ascidae", NA, NA),
  subfamily = c(rep("Drosophilinae", 3), NA, "Drosophilinae", "Drosophilinae", NA, rep(NA, 6)),
  genus = c(rep("Drosophila", 5), "Scaptomyza", "Chironomus", "Drosophila", "Othergenus",
            "Asca", "Asca", "Sminthurus", "Sminthurus"),
  species = c("Drosophila melanogaster", "Drosophila melanogaster", "Drosophila sp.",
              "Drosophila simulans", "Drosophila melanogaster", "Scaptomyza flava",
              "Chironomus sp. A", "Drosophila aff. example", "Othergenus cf. example",
              "Asca sp. BIOUG24959-D10", "Asca sp.", "Sminthurus viridis", "Sminthurus viridis"),
  pair_scorable = c(TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, FALSE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE),
  pair_penalty = c(10, 30, 800, 70, NA, 46, NA, 5, NA, 11, 12, 2, 8)
)

family <- reference_lineage_comparison(scores, "family")
group <- family[which(family$order == "Diptera" & family$family == "Drosophilidae"), ]
stopifnot(nrow(group) == 1L, group$coverage == "shared",
  group$a_n_references == 4L, group$b_n_references == 2L,
  group$a_n_named_species == 2L, group$b_n_named_species == 2L, group$n_shared_named_species == 1L,
  group$a_n_pair_scorable == 3L, group$b_n_pair_scorable == 2L,
  group$a_n_penalty == 3L, group$b_n_penalty == 1L,
  group$a_pair_scorable_fraction == .75, group$b_pair_scorable_fraction == 1,
  group$a_pair_median_penalty == 30, group$b_pair_median_penalty == 70,
  group$a_pair_penalty_q25 == 20, group$a_pair_penalty_q75 == 38,
  is.na(group$b_pair_penalty_q25), group$median_penalty_difference_b_minus_a == 40,
  group$scorable_fraction_difference_b_minus_a == .25,
  sum(family$a_n_references) == sum(scores$region_subset == "A"),
  sum(family$b_n_references) == sum(scores$region_subset == "B"))

# The dated origin inventory carries no assay scores. Its tables and exports
# report counts only, without turning missing evidence into a zero.
metadata <- scores[, setdiff(names(scores), c("pair_scorable", "pair_penalty"))]
inventory <- reference_lineage_comparison(metadata, "family", include_scores = FALSE)
stopifnot(isTRUE(all.equal(inventory, family[, names(inventory)])),
          !any(grepl("penalty|scorable", names(inventory))),
          inherits(try(reference_lineage_comparison(metadata, "family"), silent = TRUE), "try-error"))

# A name shared by different parent groups cannot create an apparent overlap.
genus <- reference_lineage_comparison(scores, "genus")
stopifnot(nrow(genus[which(genus$genus == "Drosophila"), ]) == 2L,
  genus$coverage[which(genus$genus == "Drosophila" & genus$order == "Coleoptera")] == "only A",
  genus$coverage[which(genus$genus == "Drosophila" & genus$order == "Diptera")] == "shared",
  genus$coverage[which(genus$genus == "Sminthurus")] == "unresolved",
  is.na(genus$median_penalty_difference_b_minus_a[which(genus$genus == "Sminthurus")]))
keys <- reference_lineage_keys(scores, "genus")
stopifnot(identical(keys, rev(reference_lineage_keys(scores[rev(seq_len(nrow(scores))), ], "genus"))),
  keys[1L] == keys[4L], keys[1L] != keys[8L], all(keys %in% genus$lineage_key))

species <- reference_lineage_comparison(scores, "species")
stopifnot(species$coverage[which(species$species == "Drosophila melanogaster")] == "shared",
  species$coverage[which(species$species == "Drosophila simulans")] == "only B",
  species$coverage[which(species$genus == "Asca")] == "unresolved",
  species$a_n_references[which(species$genus == "Asca")] == 1L,
  species$b_n_references[which(species$genus == "Asca")] == 1L,
  species$n_shared_named_species[which(species$genus == "Asca")] == 0L,
  is.na(species$median_penalty_difference_b_minus_a[which(species$genus == "Asca")]),
  all(is.na(species$species[which(species$order == "Coleoptera")])))

# Release cohorts without subfamily assignments retain unknown records in view.
without <- scores[, setdiff(names(scores), "subfamily")]
subfamily <- reference_lineage_comparison(without, "subfamily")
stopifnot(all(subfamily$coverage == "unresolved"), all(is.na(subfamily$subfamily)),
  sum(subfamily$a_n_references + subfamily$b_n_references) == nrow(scores),
  identical(genus, reference_lineage_comparison(without, "genus")),
  identical(family, reference_lineage_comparison(scores[rev(seq_len(nrow(scores))), ], "family")))

only_a <- reference_lineage_comparison(scores[scores$region_subset == "A", ], "order")
stopifnot(all(only_a$coverage == "only A"), all(only_a$b_n_references == 0L),
  all(is.na(only_a$b_pair_scorable_fraction)))
empty <- reference_lineage_comparison(data.frame(), "family")
stopifnot(identical(names(empty), names(family)), nrow(empty) == 0L, is.character(empty$coverage),
  inherits(try(reference_lineage_comparison(rbind(scores, scores[1L, ]), "order"), silent = TRUE), "try-error"),
  inherits(try(reference_lineage_comparison(scores, "tribe"), silent = TRUE), "try-error"))

alignment <- reference_lineage_alignment_profile(c("aac-N", "CACNT", "ACC-G", "CCC-R"), c("A", "A", "B", "B"))
stopifnot(identical(alignment$alignment_column, 1:5),
  all(alignment$a_n_references == 2L), all(alignment$b_n_references == 2L),
  identical(alignment$a_n_canonical, c(2, 2, 2, 0, 1)),
  identical(alignment$b_n_canonical, c(2, 2, 2, 0, 1)),
  identical(alignment$a_consensus, c("A/C", "A", "C", NA, "T")),
  identical(alignment$b_consensus, c("A/C", "C", "C", NA, "G")),
  alignment$a_n_A[2] == 2L, alignment$b_n_C[2] == 2L,
  identical(alignment$base_frequency_total_variation, c(0, 1, 0, NA, 1)))
missing_alignment <- reference_lineage_alignment_profile(c("NN-", "AAC"), c("A", "B"))
stopifnot(all(missing_alignment$a_n_canonical == 0L), all(is.na(missing_alignment$base_frequency_total_variation)),
  identical(names(reference_lineage_alignment_profile(character(), character())), names(alignment)),
  all(reference_lineage_alignment_profile("AAC", "A")$b_n_references == 0L),
  inherits(try(reference_lineage_alignment_profile(c("AA", "A"), c("A", "B")), silent = TRUE), "try-error"))

message("Regional lineage keys, denominators, score summaries, unresolved ranks and alignment profiles passed.")

# This fixed comparison ships only aggregate tables. Keep its coverage and
# common-specimen denominators separate from the live reference selections.
local({
  source("R/data_layer.R", local = TRUE)
  source("R/regional_coi_pilot_ui.R", local = TRUE)
  folder <- "data/pinned/COI/regional-pilots/2026-11-20-madagascar-finland"
  manifest <- jsonlite::read_json(file.path(folder, "manifest.json"), simplifyVector = TRUE)
  files <- c("family_inventory.csv", "order_summary.csv", "paired_order_summary.csv", "paired_family_summary.csv")
  stopifnot(identical(manifest$pilot_id, basename(folder)), setequal(names(manifest$artifacts), files))
  for (name in files) {
    if (!identical(atlas_sha256(file.path(folder, name)), manifest$artifacts[[name]]))
      stop("Regional pilot digest mismatch for ", name)
  }
  inventory <- read.csv(file.path(folder, "family_inventory.csv"))
  coverage <- read.csv(file.path(folder, "order_summary.csv"))
  paired <- read.csv(file.path(folder, "paired_order_summary.csv"))
  families <- read.csv(file.path(folder, "paired_family_summary.csv"))

  totals <- c(Finland = 82L, Madagascar = 96L)
  shared <- c(Finland = 81L, Madagascar = 59L)
  key <- function(rows) paste(rows$region, rows$pair_id)
  stopifnot(sum(inventory$selected) == manifest$selected, manifest$selected == sum(totals),
    setequal(inventory$family[inventory$selected > 0L], manifest$families),
    length(manifest$families) == 4L, length(unique(coverage$pair_id)) == 3L,
    nrow(coverage) == 6L, !anyDuplicated(key(coverage)), !anyDuplicated(key(paired)),
    setequal(key(coverage), key(paired)), setequal(key(families), key(coverage)))
  paired <- paired[match(key(coverage), key(paired)), ]
  stopifnot(identical(coverage$pair_label, paired$pair_label),
    all(coverage$n_specimens == totals[coverage$region]),
    all(coverage$n_pair_scorable <= coverage$n_specimens),
    all(abs(coverage$pair_scorable_fraction - coverage$n_pair_scorable / coverage$n_specimens) < 1e-12),
    all(paired$n_specimens == shared[paired$region]),
    all(paired$n_specimens == paired$n_pair_scorable),
    all(paired$n_specimens <= coverage$n_pair_scorable))
  for (i in seq_len(nrow(paired))) {
    selected <- inventory[inventory$region == paired$region[i] & inventory$selected > 0L, ]
    rows <- families[key(families) == key(paired)[i], ]
    stopifnot(sum(selected$selected) == coverage$n_specimens[i],
      !anyDuplicated(rows$family), setequal(rows$family, manifest$families),
      all(rows$n_specimens <= selected$selected[match(rows$family, selected$family)]),
      all(rows$n_specimens == rows$n_pair_scorable), sum(rows$n_specimens) == paired$n_specimens[i])
  }

  # Compare rendered rows by identity, independent of their display order.
  tables <- xml2::xml_find_all(xml2::read_html(as.character(regional_coi_pilot_ui())), "//table")
  check_counts <- function(table, ...) {
    rows <- xml2::xml_find_all(table, "./tbody/tr")
    actual <- vapply(rows, function(row) {
      cells <- xml2::xml_text(xml2::xml_find_all(row, "./td"), trim = TRUE)
      paste(cells[1:5], collapse = "|")
    }, character(1))
    stopifnot(identical(sort(actual), sort(paste(..., sep = "|"))))
  }
  check_counts(tables[[1]], coverage$region, coverage$pair_label,
    paste(coverage$n_pair_scorable, coverage$n_specimens, sep = " / "), paired$n_specimens, paired$n_localities)
  check_counts(tables[[2]], families$region, families$family, families$pair_label,
    families$n_specimens, families$n_localities)
  message("Regional pilot checksums, denominators and displayed counts passed.")
})
