source("R/primer_search_lookup.R")

catalog <- data.frame(
  assay_id = c("MCO", "BIRD_BIRT", "BIRD_BIRT", "", "", "PR2_A", "PR2_B", "PR2_C", "custom:a"),
  assay_label = c("Leray 313", "BirT", "BirT", "", "", "Study A", "Study B", "Study C", "Session A"),
  component_id = c("COI_MLCOIINTF", "BIRT_F", "BIRT_R", "fungal-its2", "plant-its2",
    "pr2_228", "pr2_45", "pr2_528F", "custom:f"),
  primer_name = c("mlCOIintF", "BirT-F", "BirT-R", "ITS2", "ITS2", "1119r", "1119r", "528F", "user.f+"),
  sequence = c("GGWACWGGWTGAACWGTWTAYCCYCC", "YGGTAAATCYTGTGCCAGC", "AAGTCCTTAGAGTTTYAAGCGTT",
    "GCTGCGTTCTTCATCGATGC", "GCTGCGTTCTTCATCGATGC", "TCCCCTAACTTTCGTTCTTG", "GGTGCCCTTCCGTCA",
    "AAGTCTGGTGCCAGCAGCC", "IUGCTACG"),
  marker_id = c("COI", "12S_MT", "12S_MT", "ITS_FUNGAL", "ITS_PLANT", rep("18S", 3L), "COI"),
  direction = c("forward", "forward", rep("reverse", 5L), "forward", "forward"),
  organism_groups = c("ARTHROPODS|METAZOA", "BIRDS", "BIRDS", "FUNGI", "PLANTS",
    rep("PROTISTS", 3L), "ARTHROPODS"),
  region = c("COI", "12S", "12S", "ITS|ITS2", "ITS|ITS2", "18S", "18S", "V4", ""),
  aliases = c("", "", "", "", "", "R119", NA, "Nex_18S_0587_F| Euk528F", ""),
  citation = c("Leray 2013", "Thalinger 2026", "Thalinger 2026", "UNITE", "White 1990",
    "Kawachi", "Parfrey", "PR2", "Session input"),
  stringsAsFactors = FALSE
)
lookup <- function(...) primer_search_lookup(catalog, ...)

leray <- lookup("  MLCOIintf ")
stopifnot(
  identical(leray$assay_id, "MCO"),
  identical(leray$component_id, "COI_MLCOIINTF"),
  identical(leray$match_type, "exact_name"),
  identical(lookup("coIint")$result_id, leray$result_id),
  identical(lookup("leray 313")$match_type, "exact_assay"),
  identical(lookup("  ggwaCWGGW\tTGAACWGTWtayccycc\n")$result_id, leray$result_id),
  nrow(lookup("GGWACWGGWTGAACWGTW")) == 0L
)

bird <- lookup("birt", organism_group = "BIRDS", region = "12S", assay_ids = "BIRD_BIRT")
stopifnot(
  identical(bird$component_id, c("BIRT_F", "BIRT_R")),
  all(bird$match_type == "partial_name"),
  identical(lookup("birT-r")$direction, "reverse"),
  nrow(lookup("birt", organism_group = "FUNGI")) == 0L,
  nrow(lookup("birt", organism_group = "BIRDS", region = "ITS")) == 0L,
  nrow(lookup("birt", assay_ids = "MCO")) == 0L,
  nrow(lookup("birt", assay_ids = character())) == 0L
)

its <- lookup("ITS2")
identical_sequence <- lookup("GCTGCGTTCTTCATCGATGC")
stopifnot(
  setequal(its$marker_id, c("ITS_FUNGAL", "ITS_PLANT")),
  all(its$direction == "reverse"),
  !anyDuplicated(its$result_id),
  identical(its$result_id, identical_sequence$result_id),
  setequal(its$citation, c("UNITE", "White 1990")),
  identical(lookup("its2", organism_group = "FUNGI", region = "ITS2")$component_id, "fungal-its2"),
  identical(lookup("its2", organism_group = "PLANTS", region = "its")$component_id, "plant-its2"),
  nrow(lookup("GCATCGATGAAGAACGCAGC")) == 0L
)

stopifnot(
  identical(lookup("EUK528F")$match_type, "exact_alias"),
  identical(lookup("Nex_18s")$component_id, "pr2_528F"),
  identical(lookup("Nex_18s")$match_type, "partial_alias"),
  setequal(lookup("1119R")$component_id, c("pr2_228", "pr2_45")),
  identical(lookup("R119")$component_id, "pr2_228"),
  identical(lookup(".f+")$component_id, "custom:f"),
  identical(lookup("IU GCTACG")$match_type, "exact_sequence"),
  nrow(lookup("NTGCTACG")) == 0L,
  nrow(lookup(".*")) == 0L,
  nrow(lookup("No recorded primer")) == 0L,
  nrow(lookup(NA_character_)) == 0L,
  identical(names(lookup("   ")), c(names(catalog), "result_id", "match_type")),
  is.character(lookup("")$result_id),
  nrow(primer_search_lookup(catalog[0L, ], "birt")) == 0L
)

stable <- primer_search_result_id(c("assay:1", "assay"), c("primer", "1:primer"))
stopifnot(
  !anyDuplicated(stable),
  identical(primer_search_lookup(catalog[rev(seq_len(nrow(catalog))), ], "ITS2")$result_id, its$result_id),
  identical(primer_search_lookup(rbind(catalog, catalog), "BirT-F")$result_id, bird$result_id[1L])
)
message("Primer search resolves exact identities, aliases, sequence and combined scopes.")
