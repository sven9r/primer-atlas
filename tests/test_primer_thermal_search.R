source("R/primer_search_lookup.R")
source("R/primer_thermal_search.R")

pr2 <- read.csv("data/catalog/pr2_18s_primers.csv", stringsAsFactors = FALSE)
component <- pr2[pr2$primer_id == 14L, ]
stopifnot(nrow(component) == 1L, grepl("EUK528F", component$synonyms, fixed = TRUE))

rows <- data.frame(
  pair_id = rep(c("MCO", "PR2_A", "custom", "PR2_B", "lookalike"), each = 2),
  pair_label = rep(c("Leray 313", "Study A", "Session pair", "Study B", "EUK528F context"), each = 2),
  marker_id = rep(c("COI", "18S", "18S", "18S", "COI"), each = 2),
  primer_id = c("mco-f", "mco-r", "pr2_18s_14", "study-a-r",
    "pr2_18s_14", "custom-r", "pr2_18s_14", "study-b-r", "other-f", "other-r"),
  primer_name = c("mlCOIintF", "jgHCO2198", "528F", "R1", "528F", "R2", "528F", "R3", "Q1", "Q2"),
  direction = rep(c("forward", "reverse"), 5),
  sequence = c("GGWACWGGWTGAACWGTWTAYCCYCC", "TCCTGGAGAACCAATTAC", component$sequence, "CGTTACCTTGTT",
    "CCACCTGGTTGATCCTGCCAGT", "TTGGAACCTAGG", component$sequence, "TTGGAACCTAGG", "GATACGTAACTG",
    "CATTATAAATGG"),
  stringsAsFactors = FALSE
)

search <- function(query, scoped = rows) primer_thermal_search_rows(scoped, query, pr2)
expected <- function(ids) rows[unlist(lapply(ids, function(id) which(rows$pair_id == id))), , drop = FALSE]
stopifnot(
  identical(search(" "), rows),
  identical(search(NULL), rows),
  identical(search("mlCOIintF"), expected("MCO")),
  identical(search("  ggwacwggw tgaacwgtwtayccycc "), expected("MCO")),
  identical(search("EUK528F"), expected(c("PR2_A", "PR2_B", "lookalike"))),
  identical(search("Nex_18S_0587_F"), expected(c("PR2_A", "PR2_B"))),
  identical(search("EUK528F", expected("PR2_B")), expected("PR2_B")),
  nrow(search("Nex_18S_0587_F", expected("custom"))) == 0L,
  nrow(search("mlCOIintF", expected("PR2_A"))) == 0L,
  identical(names(search("unknown primer")), names(rows))
)

# The same displayed component name in a reversed context remains searchable
# by its name and actual sequence but receives no source alias.
reversed <- expected("PR2_A")
reversed$direction[1L] <- "reverse"
stopifnot(
  nrow(search("EUK528F", reversed)) == 0L,
  identical(search("528F", reversed), reversed),
  nrow(primer_thermal_search_rows(expected("PR2_A"), "EUK528F")) == 0L
)
message("Temperature primer search preserves exact assay scopes, pairs, ordering, and verified aliases.")
