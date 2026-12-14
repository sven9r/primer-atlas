#!/usr/bin/env Rscript

source("R/functions.R")
source("R/primer_thermal.R")
source("R/primer_mixer.R")
read_table <- function(path) readr::read_csv(path, show_col_types = FALSE)
protocols <- read_table("data/catalog/primer_annealing_conditions.csv")
links <- read_table("data/catalog/pair_oligos.csv")
oligos <- read_table("data/catalog/oligos.csv")
legacy <- dplyr::left_join(read_table("data/primers.csv"),
  dplyr::left_join(links, oligos[, c("oligo_id", "sequence")], by = "oligo_id"),
  by = c("pair_id", "direction", "sequence"))
legacy$primer_id <- legacy$oligo_id
rows_for <- function(rows, id) primer_thermal_filter_rows(rows, pair_ids = id)
positions <- function(rows) {
  x <- pair_thermal_summary(rows)
  x[match(c("forward", "reverse"), x$direction), ]
}
near <- function(actual, expected) {
  stopifnot(isTRUE(all.equal(unname(actual), expected, tolerance = 1e-8)))
}
render <- function(rows, salt = 50, offset = 4) {
  as.character(primer_thermal_result(rows, protocols, salt, offset))
}

# Exact pair in Table 1 and one-step mock-community PCR at 50 °C in Methods.
# https://doi.org/10.3389/fenvs.2017.00011
bf <- primer_thermal_rows(rows_for(legacy, "BF2_BR2"))
x <- positions(bf)
near(x$tm_min, c(48.35290207, 44.25290207))
near(x$tm_max, c(60.65290207, 56.55290207))
near(x$degeneracy, c(216, 192))
near(c(x$ta_low[1L], x$ta_high[1L]), c(39.25290207, 41.25290207))
stopifnot(identical(x$limiting, c(FALSE, TRUE)), all(x$limiting_may_vary))
twice_salt <- pair_thermal_summary(x, sodium_mM = 100)
near(twice_salt$tm_min - x$tm_min, rep(4.997097928, 2L))
near(twice_salt$tm_max - x$tm_max, rep(4.997097928, 2L))
different_offset <- pair_thermal_summary(x, offset = 6)
near(different_offset$ta_low, x$ta_low - 2)
near(different_offset$ta_high, x$ta_high - 2)
near(different_offset$tm_min, x$tm_min)
stopifnot(identical(bf$primer_id, c("COI_BF2", "COI_BR2")))
stopifnot(identical(primer_thermal_filter_rows(bf, primer_ids = "COI_BR2"), bf),
  nrow(primer_thermal_filter_rows(bf, pair_ids = character(), primer_ids = "COI_BR2")) == 0L)
bf_html <- render(bf)
stopifnot(grepl("39.3–41.3 °C", bf_html, fixed = TRUE), grepl("50 °C", bf_html, fixed = TRUE),
  grepl("Calculated gradient starting window", bf_html, fixed = TRUE),
  grepl("Published annealing conditions", bf_html, fixed = TRUE),
  grepl("https://doi.org/10.3389/fenvs.2017.00011", bf_html, fixed = TRUE))
changed_bf <- bf
changed_bf$sequence[changed_bf$direction == "reverse"] <- "GCHCCHGAYATRGCHTTYCC"
stopifnot(nrow(primer_thermal_protocols(changed_bf, protocols)) == 0L,
  grepl("No verified published condition", render(changed_bf), fixed = TRUE))

# The original tissue PCR and occasional gel-product re-amplification have
# distinct conditions on p. 297. The legacy 45 °C does not represent either.
folmer <- primer_thermal_rows(rows_for(legacy, "FOLMER"))
x <- positions(folmer)
near(x$tm_min, c(49.02290207, 51.01828669))
near(x$tm_max, x$tm_min)
stopifnot(identical(x$limiting, c(TRUE, FALSE)),
  identical(primer_thermal_protocols(folmer, protocols)$ta_label, c("40 °C", "50 °C")),
  !grepl("45 °C", render(folmer), fixed = TRUE))

# BeePrimeR's five W positions multiply its variants but leave GC fixed.
# Gurten et al. 2026 used 50 °C in the selected assay (pp. 477–478).
bee <- primer_thermal_rows(rows_for(legacy, "BEEPRIME"))
x <- positions(bee)
near(x$tm_min, c(45.36956874, 51.64203251))
near(x$tm_max, c(49.46956874, 51.64203251))
stopifnot(x$degeneracy[2L] == 32, !any(x$limiting_may_vary),
  identical(primer_thermal_protocols(bee, protocols)$ta_label, "50 °C"))

# The BR5 assay has fixed deoxyinosine. Its sourced temperature remains
# available when the empirical DNA model cannot estimate either oligo's Tm.
br5 <- primer_thermal_rows(rows_for(legacy, "BR5_ARR5"))
x <- positions(br5)
stopifnot(all(is.na(x$tm_min)), all(is.na(x$ta_low)), all(!x$limiting),
  grepl("46 °C", render(br5), fixed = TRUE), grepl("Inosine is outside", render(br5), fixed = TRUE),
  !grepl("NA–NA", render(br5), fixed = TRUE))
stopifnot(all(is.na(tm_range("ACGTACGT-ACGT"))), all(is.na(tm_range("ACGTUCGTACGT"))),
  all(is.na(tm_range(NA_character_))), all(is.na(tm_range(""))),
  all(is.na(tm_range("ACGTACGTACGT", 0))), all(is.na(tm_range("ACGTACGTACGT", NA_real_))))
partial <- bf[bf$direction == "reverse", , drop = FALSE]
stopifnot(is.finite(pair_thermal_summary(partial)$tm_min),
  is.na(pair_thermal_summary(partial)$ta_low),
  is.na(pair_thermal_summary(rbind(bf, partial))$ta_low[1L]),
  nrow(pair_thermal_summary(primer_thermal_rows(NULL))) == 0L)
tied <- bf
tied$sequence <- rep(bf$sequence[1L], 2L)
stopifnot(all(pair_thermal_summary(tied)$limiting),
  grepl("Shared lowest Tm bound", render(tied), fixed = TRUE))

catalog <- dplyr::bind_rows(lapply(c("animal", "fish", "plant"), function(group) {
  read_table(paste0("data/catalog/", group, "_assay_primers.csv"))
}))
documented <- primer_thermal_documented_rows(catalog)
pr2 <- primer_thermal_pr2_rows(read_table("data/catalog/pr2_18s_primer_sets.csv"),
  read_table("data/catalog/pr2_18s_primers.csv"))
bir <- rows_for(documented, "BIRD_BIRT")
stopifnot(nrow(pr2) == 246L, all(pr2$marker_id == "18S"),
  identical(primer_thermal_protocols(bir, protocols)$ta_label, "60 °C"),
  setequal(bir$primer_id, c("BIRDS_12S_BIRT_F", "BIRDS_12S_BIRT_R")),
  all(!is.na(documented$sequence) & nzchar(documented$sequence)))

inventory <- dplyr::bind_rows(primer_thermal_rows(legacy),
  primer_thermal_rows(dplyr::filter(
    dplyr::inner_join(links, oligos, by = "oligo_id"), marker_id == "ITS_FUNGAL")),
  documented, pr2)
stopifnot(!anyDuplicated(protocols), all(grepl("^https://", protocols$source_url)),
  all(vapply(unique(protocols$pair_id), function(id) {
    nrow(primer_thermal_protocols(rows_for(inventory, id), protocols)) ==
      sum(protocols$pair_id == id)
  }, logical(1))))

mixer_catalog <- primer_mixer_catalog()
mixed <- primer_thermal_mixer_rows(mixer_catalog, bir$primer_id[bir$direction == "forward"],
  bir$primer_id[bir$direction == "reverse"], "12S_MT")
stopifnot(nrow(mixed) == 2L, all(grepl("^mix_", mixed$pair_id)),
  setequal(mixed$primer_id, bir$primer_id),
  identical(primer_thermal_protocols(mixed, protocols)$ta_label, "60 °C"))
single <- primer_thermal_mixer_rows(mixer_catalog, bir$primer_id[bir$direction == "forward"],
  character(), "12S_MT")
stopifnot(identical(single$pair_id, single$primer_id), nrow(single) == 1L,
  grepl("Select a forward and reverse oligo", render(single), fixed = TRUE))
message("Primer temperatures passed ecological fixtures, units, ambiguity, exact pair evidence and session identities.")
