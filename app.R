local_r_library <- file.path(getwd(), ".Rlib")
if (dir.exists(local_r_library)) {
  .libPaths(c(local_r_library, .libPaths()))
}

library(shiny)
library(bslib)
library(readr)
library(dplyr)
library(stringr)
library(DT)

source("R/app_assets.R")
atlas_register_assets("www")
source("R/functions.R")
source("R/data_layer.R")
source("R/coi_retention.R")
source("R/coi_scoring.R")
source("R/coi_reference.R")
source("R/reference_origin_map.R")
source("R/reference_region_selection.R")
source("R/aquatic_regions.R")
source("R/specimen_snapshot.R")
source("R/atlas_family_gaps.R")
source("R/reference_lineage_comparison.R")
source("R/regional_coi_pilot_ui.R")
source("R/coi_family_evidence.R")
source("R/coi_heatmap_export.R")
source("R/coi_reference_family_inventory.R")
source("R/coi_refresh.R")
source("R/reference_panels.R")
source("R/beeprime_empirical_ui.R")
source("R/fungal_explorer.R")
source("R/fungal_versions.R")
source("R/fungal_alignment.R")
source("R/fungal_alignment_ui.R")
source("R/fungal_ui.R")
source("R/fungal_fit.R")
source("R/fungal_fit_ui.R")
source("R/unite_reference.R")
source("R/unite_reference_ui.R")
source("R/primer_overview.R")
source("R/fungal_primer_overview.R")
source("R/fungal_primer_atlas.R")
source("R/fungal_primer_orientation.R")
source("R/fungal_combination_builder.R")
source("R/unite_candidate_pairs.R")
source("R/primer_publication_export.R")
source("R/temperature_filters.R")
source("R/primer_alignment_figure.R")
source("R/primer_alignment_snapshot.R")
source("R/primer_alignment_export.R")
source("R/primer_alignment_atlas.R")
source("R/fungal_builder_ui.R")
source("R/marker_targets.R")
source("R/primer_mixer.R")
source("R/primer_thermal.R")
source("R/primer_search_lookup.R")
source("R/primer_thermal_search.R")
source("R/primer_mixer_exports.R")
source("R/primer_site_overview.R")
source("R/primer_detail_ui.R")
source("R/primer_detail_its.R")
source("R/primer_detail_server.R")
source("R/primer_explore_ui.R")
source("R/primer_explore_server.R")
source("R/primer_explore_broad_fit.R")
source("R/primer_guided_coi.R")
source("R/animal_fit.R")
source("R/animal_fit_ui.R")
primer_publication_citations <- read.csv("data/catalog/primer_publication_citations.csv",stringsAsFactors=FALSE)

coi_preview_release <- Sys.getenv("ATLAS_PREVIEW_COI_RELEASE", "")
coi_release_reader <- function() {
  if (!nzchar(coi_preview_release)) return(atlas_read_manifest("COI"))
  state <- atlas_read_manifest("COI", release_id = coi_preview_release, remote_base = "")
  state$pinned_preview <- TRUE
  state
}
if (nzchar(coi_preview_release)) {
  coi_release_state <- coi_release_reader()
  coi_reference_panel <- .coi_reference_full_release(coi_release_state, getwd(), 100L, 10000L)
  if (!identical(coi_reference_panel$version, coi_preview_release))
    stop("The pinned COI preview must contain a complete matching frozen reference.")
} else {
  coi_release_state <- tryCatch(coi_release_reader(), error = function(e) NULL)
  coi_reference_panel <- coi_reference_load(coi_release_state)
}
coi_release_state <- coi_reference_panel$state
# These two dated, metadata-only reviews retain independent identity checks.
# Never join them to a published score panel based only on the marker name.
gap_review <- tryCatch(family_gap_load(), error = function(e) {
  warning("Family review unavailable: ", conditionMessage(e))
  NULL
})
origin_review <- tryCatch(aquatic_load(), error = function(e) {
  warning("Dated specimen review unavailable: ", conditionMessage(e))
  NULL
})
release_table <- function(name, fallback, col_types = NULL, legacy_rank = FALSE) {
  artifact <- if (!is.null(coi_release_state)) coi_release_state$manifest$artifacts[[name]] else NULL
  if (!is.null(artifact)) {
    value <- tryCatch(as_tibble(atlas_read_artifact(artifact)), error = function(e) NULL)
    if (!is.null(value)) return(value)
  }
  # These optional historical claim summaries have their own study scope.
  # A newer retained COI release can omit them without losing that evidence.
  if (legacy_rank && !file.exists(fallback)) {
    bundled <- atlas_read_manifest("COI", remote_base = "")
    artifact <- bundled$manifest$artifacts[[name]]
    if (!is.null(artifact)) return(as_tibble(atlas_read_artifact(artifact)))
  }
  read_csv(fallback, col_types = col_types, show_col_types = FALSE)
}

primers <- read_csv("data/primers.csv", show_col_types = FALSE)
citations <- read_csv("data/citations.csv", show_col_types = FALSE)
catalog_sources <- read_csv("data/catalog/sources.csv", show_col_types = FALSE)
citations <- bind_rows(
  citations,
  catalog_sources |> filter(!key %in% citations$key)
)
marker_registry <- read_csv("data/catalog/markers.csv", show_col_types = FALSE)
organism_groups <- read_csv("data/catalog/organism_groups.csv", show_col_types = FALSE)
marker_organism_groups <- read_csv("data/catalog/marker_organism_groups.csv", show_col_types = FALSE)
marker_landmarks <- read_csv("data/catalog/marker_landmarks.csv", show_col_types = FALSE)
catalog_pairs <- read_csv("data/catalog/primer_pairs.csv", show_col_types = FALSE)
catalog_oligos <- read_csv("data/catalog/oligos.csv", show_col_types = FALSE)
catalog_links <- read_csv("data/catalog/pair_oligos.csv", show_col_types = FALSE)
primer_facets <- read_csv("data/catalog/primer_pair_facets.csv", show_col_types = FALSE)
pair_organisms <- read_csv("data/catalog/primer_pair_organisms.csv", show_col_types = FALSE)
diet_uses <- read_csv("data/catalog/primer_pair_diet_uses.csv", show_col_types = FALSE)
catalog_claims <- read_csv("data/catalog/claims.csv", show_col_types = FALSE)
unite_catalog <- read_csv("data/catalog/unite_primers.csv", show_col_types = FALSE)
pr2_18s_primers <- read_csv(
  "data/catalog/pr2_18s_primers.csv", show_col_types = FALSE
)
pr2_18s_sets <- read_csv(
  "data/catalog/pr2_18s_primer_sets.csv", show_col_types = FALSE
)
unite_catalog <- unite_catalog |>
  mutate(
    catalog_id = paste(primer_name, direction, sequence, sep = "|"),
    catalog_label = paste0(
      primer_name, " · ", toupper(substr(direction, 1, 1)),
      " · ", gene_locus, " · ", target,
      ifelse(nzchar(reference), paste0(" · ", reference), " · reference not reported")
    )
  )
its_forward_choices <- setNames(
  unite_catalog$catalog_id[unite_catalog$direction == "forward"],
  unite_catalog$catalog_label[unite_catalog$direction == "forward"]
)
its_reverse_choices <- setNames(
  unite_catalog$catalog_id[unite_catalog$direction == "reverse"],
  unite_catalog$catalog_label[unite_catalog$direction == "reverse"]
)
unite_catalog_table <- function(rows = unite_catalog) {
  rows |>
    transmute(
      Primer = primer_name,
      Direction = direction,
      `Sequence (5′→3′)` = sequence,
      Locus = gene_locus,
      Target = target,
      `Reported position` = reported_position,
      `Known use / limitation` = remarks,
      `Original reference` = ifelse(
        nzchar(reference), reference, "Not reported by compilation"
      ),
      `Reference status` = coalesce(primary_reference_status, "not_reported"),
      `Open reference` = paste0(
        "<a href=\"", primary_reference_url,
        "\" target=\"_blank\" rel=\"noopener\">",
        ifelse(
          primary_reference_status == "publication_cited",
          "Find original publication ↗", "UNITE provenance ↗"
        ),
        "</a>"
      )
    )
}

organism_group_choices <- c(
  "All organism groups" = "ALL",
  setNames(
    organism_groups$group_id,
    paste(organism_groups$icon, organism_groups$label)
  )
)
released_marker_rows <- marker_registry |>
  filter(status %in% c("active", "pilot"))
marker_rows_for_organism <- function(group_id, released_only = FALSE) {
  rows <- marker_registry
  if (!is.null(group_id) && length(group_id) && group_id != "ALL") {
    ids <- marker_organism_groups$marker_id[
      marker_organism_groups$group_id == group_id
    ]
    rows <- rows |> filter(marker_id %in% ids)
  }
  if (released_only) rows <- rows |> filter(status %in% c("active", "pilot"))
  rows
}
marker_guidance_ui <- function(group_id) {
  if (is.null(group_id) || !length(group_id) || group_id == "ALL") {
    return(div(
      class = "marker-guidance",
      strong("Marker and target are separate choices. "),
      "Choose an organism group to see primary and complementary loci."
    ))
  }
  group <- organism_groups |> filter(group_id == !!group_id) |> slice(1)
  links <- marker_organism_groups |>
    filter(group_id == !!group_id) |>
    left_join(marker_registry, by = "marker_id") |>
    arrange(factor(relationship, levels = c("primary", "secondary")), display_name)
  if (!nrow(links)) return(NULL)
  div(
    class = "marker-guidance",
    strong(paste(group$icon, group$label)),
    div(class = "tiny mb-1", group$description),
    lapply(seq_len(nrow(links)), function(i) {
      div(
        class = "marker-guidance-row",
        span(
          links$display_name[i],
          if (links$relationship[i] == "secondary") " · complementary" else ""
        ),
        span(
          class = paste("status-chip", links$status[i]),
          links$status[i]
        )
      )
    })
  )
}
its_primer_rows <- catalog_links |>
  inner_join(catalog_oligos, by = "oligo_id") |>
  inner_join(catalog_pairs |> select(pair_id, pair_label, reported_amplicon_bp,
                                     original_use_case, target_summary, reported_ta_c), by = "pair_id") |>
  filter(marker_id == "ITS_FUNGAL") |>
  transmute(
    pair_id, pair_label, primer_name, direction, sequence,
    reported_amplicon_bp, use_case = original_use_case, target = target_summary,
    reported_ta_c, source_key, source_note
  )
primers <- bind_rows(primers, its_primer_rows)
pr2_map_sets <- pr2_18s_sets |>
  filter(
    !is.na(forward_start), !is.na(forward_end),
    !is.na(reverse_start), !is.na(reverse_end),
    nzchar(forward_sequence), nzchar(reverse_sequence),
    reverse_start > forward_end
  ) |>
  mutate(
    pair_id = sprintf("PR2_18S_%03d", primer_set_id),
    pair_label = paste(forward_primer, reverse_primer, sep = " + "),
    source_key = paste0("pr2_18s_set_", primer_set_id),
    target_summary = coalesce(specificity, "Broad eukaryotes"),
    use_case_summary = paste(
      "18S", coalesce(gene_region, "region not reported"),
      coalesce(used_for, "documented assay"), sep = " · "
    )
  )
pr2_primer_rows <- bind_rows(
  pr2_map_sets |>
    transmute(
      pair_id, pair_label, primer_name = forward_primer,
      direction = "forward", sequence = forward_sequence,
      reported_amplicon_bp = amplicon_size,
      use_case = use_case_summary, target = target_summary,
      reported_ta_c = NA_real_, source_key,
      source_note = paste0(
        "PR2-primer 2.1.1 documented set; original citation: ", reference
      )
    ),
  pr2_map_sets |>
    transmute(
      pair_id, pair_label, primer_name = reverse_primer,
      direction = "reverse", sequence = reverse_sequence,
      reported_amplicon_bp = amplicon_size,
      use_case = use_case_summary, target = target_summary,
      reported_ta_c = NA_real_, source_key,
      source_note = paste0(
        "PR2-primer 2.1.1 documented set; original citation: ", reference
      )
    )
)
primers <- bind_rows(primers, pr2_primer_rows)
pr2_citations <- pr2_map_sets |>
  distinct(source_key, primer_set_id, pair_label, reference, doi) |>
  mutate(
    category = "primer",
    short_citation = ifelse(nzchar(reference), reference, pair_label),
    title = paste0("18S primer set: ", pair_label),
    year = suppressWarnings(as.numeric(str_extract(reference, "[12][0-9]{3}"))),
    url = ifelse(
      !is.na(doi) & nzchar(doi),
      paste0("https://doi.org/", doi),
      "https://app.pr2-primers.org/pr2-primers/"
    ),
    note = paste0(
      "Original reference retained from PR2-primer 2.1.1; set ",
      primer_set_id, "."
    )
  ) |>
  select(key = source_key, category, short_citation, title, year, doi, url, note)
citations <- bind_rows(citations, pr2_citations)
if (!"unite_primers" %in% citations$key) {
  citations <- bind_rows(citations, tibble(
    key = "unite_primers", category = "primer catalog",
    short_citation = "UNITE primer resource",
    title = "UNITE fungal ITS primer resource", year = 2026,
    doi = NA_character_, url = "https://unite.ut.ee/primers.php",
    note = "Versioned attributed snapshot imported offline; not scraped during user sessions."
  ))
}
primer_bindings <- read_csv("data/derived/primer_bindings.csv", show_col_types = FALSE)
pair_meta <- read_csv("data/derived/marker_pair_geometry.csv", show_col_types = FALSE) |>
  arrange(marker_id, folmer_overlap_rank)
pr2_pair_geometry <- pr2_map_sets |>
  transmute(
    pair_id,
    pair_label,
    use_case = use_case_summary,
    target = target_summary,
    forward_primer,
    reverse_primer,
    forward_start = as.integer(forward_start),
    forward_end = as.integer(forward_end),
    reverse_start = as.integer(reverse_start),
    reverse_end = as.integer(reverse_end),
    pair_start = as.integer(forward_start),
    pair_end = as.integer(reverse_end),
    aligned_amplicon_bp = as.integer(coalesce(
      amplicon_size, reverse_end - forward_start + 1
    )),
    targeted_region_start = as.integer(forward_end + 1),
    targeted_region_end = as.integer(reverse_start - 1),
    targeted_region_bp = as.integer(pmax(0, reverse_start - forward_end - 1)),
    folmer_overlap_bp = 0L,
    folmer_coverage_fraction = NA_real_,
    reference_accession = "PR2-primer 2.1.1 / FU970071",
    sources = source_key,
    folmer_overlap_rank = NA_integer_,
    marker_id = "18S",
    placement_status = "source_mapped_PR2",
    forward_identity = NA_real_,
    reverse_identity = NA_real_
  )
pair_meta <- bind_rows(pair_meta, pr2_pair_geometry) |>
  arrange(marker_id, folmer_overlap_rank, pair_start)
thermal_protocols <- read_csv("data/catalog/primer_annealing_conditions.csv",
  col_types = cols(.default = col_character()), show_col_types = FALSE)
thermal_source_links <- function(rows) {
  cited <- match(rows$source_key, citations$key)
  rows$source_label <- citations$short_citation[cited]
  rows$source_url <- citations$url[cited]
  rows
}
thermal_assay_components <- bind_rows(lapply(c("animal", "fish", "plant"), function(group)
  read_csv(paste0("data/catalog/", group, "_assay_primers.csv"), show_col_types = FALSE)))
thermal_catalog_oligos <- bind_rows(
  primers |>
    filter(!startsWith(pair_id, "PR2_18S_")) |>
    left_join(catalog_pairs |> select(pair_id, marker_id), by = "pair_id") |>
    left_join(catalog_links |>
      inner_join(catalog_oligos |> select(oligo_id, sequence), by = "oligo_id") |>
      rename(primer_id = oligo_id), by = c("pair_id", "direction", "sequence")) |>
    thermal_source_links() |>
    primer_thermal_rows(),
  primer_thermal_pr2_rows(pr2_18s_sets, pr2_18s_primers),
  primer_thermal_documented_rows(thermal_assay_components)
)
thermal_catalog <- temperature_filter_catalog(thermal_catalog_oligos, thermal_assay_components,
  pair_meta, pair_organisms, marker_landmarks, marker_organism_groups, organism_groups)
public_citations <- citations |> filter(key != "primer_sheet")
catalog_download_rows <- function() {
  collapse_values <- function(values) paste(unique(values[!is.na(values) & nzchar(values)]), collapse = " | ")
  bind_rows(lapply(seq_len(nrow(pair_meta)), function(i) {
    pair <- pair_meta[i, ]
    oligos <- primers |> filter(pair_id == pair$pair_id)
    forward <- oligos |> filter(direction == "forward") |> slice(1)
    reverse <- oligos |> filter(direction == "reverse") |> slice(1)
    source_keys <- unique(oligos$source_key)
    source_rows <- citations |> filter(key %in% source_keys)
    facets <- primer_facets |> filter(pair_id == pair$pair_id)
    group_rows <- pair_organisms |> filter(pair_id == pair$pair_id)
    diet <- diet_uses |> filter(pair_id == pair$pair_id)
    group_source_keys <- unique(unlist(strsplit(group_rows$source_keys, "|", fixed = TRUE)))
    diet_source_keys <- unique(unlist(strsplit(diet$source_key, "|", fixed = TRUE)))
    claim <- catalog_claims |> filter(pair_id == pair$pair_id) |> slice(1)
    catalog <- catalog_pairs |> filter(pair_id == pair$pair_id) |> slice(1)
    get_one <- function(rows, column) if (nrow(rows)) as.character(rows[[column]][1]) else NA_character_
    tibble(
      pair_id = pair$pair_id, pair_label = pair$pair_label,
      marker = pair$marker_id,
      catalog_status = if (pair$marker_id == "18S") "documented_PR2_set" else get_one(catalog, "catalog_status"),
      original_use_case = pair$use_case, intended_target = pair$target,
      organism_groups = collapse_values(group_rows$group_id),
      community_scope = collapse_values(group_rows$community_scope),
      community_evidence_status = collapse_values(group_rows$evidence_status),
      community_note = collapse_values(group_rows$note),
      community_source_keys = collapse_values(group_source_keys),
      community_source_urls = collapse_values(citations$url[match(group_source_keys, citations$key)]),
      applications = collapse_values(facets$facet_value[facets$facet_type == "application"]),
      environments = collapse_values(facets$facet_value[facets$facet_type == "environment"]),
      design_intents = collapse_values(facets$facet_value[facets$facet_type == "design_intent"]),
      forward_primer = get_one(forward, "primer_name"),
      forward_sequence_5to3 = get_one(forward, "sequence"),
      reverse_primer = get_one(reverse, "primer_name"),
      reverse_sequence_5to3 = get_one(reverse, "sequence"),
      reported_amplicon_bp = if (nrow(catalog)) catalog$reported_amplicon_bp[1] else suppressWarnings(as.numeric(get_one(forward, "reported_amplicon_bp"))),
      reported_annealing_c = if (nrow(catalog)) catalog$reported_ta_c[1] else NA_real_,
      map_start = pair$pair_start, map_end = pair$pair_end,
      forward_map_start = pair$forward_start, forward_map_end = pair$forward_end,
      reverse_map_start = pair$reverse_start, reverse_map_end = pair$reverse_end,
      mapped_amplicon_bp = pair$aligned_amplicon_bp,
      informative_bp = pair$targeted_region_bp,
      coordinate_reference = pair$reference_accession,
      placement_status = pair$placement_status,
      dietary_predator = collapse_values(diet$predator),
      dietary_sample = collapse_values(diet$sample_material),
      dietary_target_role = collapse_values(diet$amplified_role),
      dietary_study_use = collapse_values(diet$study_use),
      dietary_evidence_status = collapse_values(diet$evidence_status),
      dietary_source_key = collapse_values(diet$source_key),
      dietary_source_urls = collapse_values(citations$url[match(diet_source_keys, citations$key)]),
      dietary_note = collapse_values(diet$note),
      dietary_study_records = if (nrow(diet)) as.character(jsonlite::toJSON(diet, dataframe = "rows", auto_unbox = TRUE)) else "[]",
      source_keys = collapse_values(source_keys),
      source_citations = collapse_values(source_rows$short_citation),
      source_titles = collapse_values(source_rows$title),
      source_dois = collapse_values(source_rows$doi),
      source_urls = collapse_values(source_rows$url),
      claim_note = get_one(claim, "claim_note")
    )
  }))
}
its_documented_pair_ids <- pair_meta$pair_id[pair_meta$marker_id == "ITS_FUNGAL"]
its_documented_pair_index <- primers |>
  filter(pair_id %in% its_documented_pair_ids) |>
  group_by(pair_id) |>
  summarise(
    forward_primer = first(primer_name[direction == "forward"], default = NA_character_),
    reverse_primer = first(primer_name[direction == "reverse"], default = NA_character_),
    .groups = "drop"
  )
its_documented_members <- primers |>
  filter(pair_id %in% its_documented_pair_ids) |>
  distinct(primer_name, direction, sequence) |>
  left_join(
    unite_catalog |>
      select(primer_name, direction, sequence, gene_locus, target, remarks, reference),
    by = c("primer_name", "direction", "sequence")
  ) |>
  arrange(direction, gene_locus, primer_name)
folmer_region <- read_csv("data/derived/folmer_region.csv", show_col_types = FALSE)
coi_reference <- clean_sequence(
  parse_fasta("data/reference/coi_reference_NC_001322.1.fasta")[[1]]
)
its_reference <- clean_sequence(
  parse_fasta("data/reference/its_fungal_reference_FN812768.2.fasta")[[1]]
)

full_alignment_dir <- "data/primerminer/full_aligned_reference"
alignment_dir <- if (coi_reference_panel$alignment_mode == "full") full_alignment_dir else "data/primerminer/aligned_reference"
alignment_files <- unname(coi_reference_panel$paths)
alignment_orders <- names(coi_reference_panel$alignments)
order_alignment_templates <- coi_reference_panel$alignments
order_scores <- as_tibble(coi_reference_panel$overview)
coi_fit_default_pairs <- c("MCO", "LERAY_XT", "ANML", "BF2_BR2", "FWH2")
coi_fit_pair_choices <- with(pair_meta[pair_meta$marker_id == "COI", ], setNames(pair_id, pair_label))
coi_fit_pair_choices <- coi_fit_pair_choices[order(match(coi_fit_pair_choices, coi_fit_default_pairs))]
pair_template_scores <- if (!is.null(coi_reference_panel$pair_templates)) as_tibble(coi_reference_panel$pair_templates) else release_table(
  "pair_templates", "data/derived/pair_template_scores.csv",
  col_types = cols(template = col_character())
)
read_order_position_scores <- function(pair_id, reference = coi_reference_panel) {
  value <- tryCatch(coi_reference_pair_positions(reference, pair_id), error = identity)
  if (inherits(value, "error")) {
    empty <- as_tibble(.coi_reference_empty_positions())
    attr(empty, "position_issue") <- paste("The selected release's position trace could not be verified:", conditionMessage(value))
    return(empty)
  }
  as_tibble(value)
}

beeprime_reference_manifest <- read_csv(
  "data/derived/beeprime_reference_manifest.csv",
  show_col_types = FALSE
)
expanded_reference_alignment_path <- file.path(
  "data", "external", "gurten2026", "ClusteredReferences.fasta"
)
# These historical study artifacts have their own frozen membership.
expanded_reference_taxonomy <- as_tibble(atlas_read_artifact(list(
  local_path = "data/pinned/COI/2026-08-14/taxonomy.parquet",
  sha256 = "13684acc9e4a24637501611aefc09fe6a52107c5b2595bfcaf5749b248b60ad1"
)))
manifest_value <- function(field) {
  beeprime_reference_manifest$value[
    match(field, beeprime_reference_manifest$field)
  ]
}
column_start <- function(value) as.integer(sub("-.*$", "", value))
column_end <- function(value) as.integer(sub("^.*-", "", value))
beeprime_forward_binding <- primer_bindings |>
  filter(pair_id == "BEEPRIME", direction == "forward")
beeprime_reverse_binding <- primer_bindings |>
  filter(pair_id == "BEEPRIME", direction == "reverse")
expanded_reference_offsets <- c(
  column_start(manifest_value("beeprime_forward_alignment_columns")) -
    beeprime_forward_binding$alignment_start,
  column_end(manifest_value("beeprime_forward_alignment_columns")) -
    beeprime_forward_binding$alignment_end,
  column_start(manifest_value("beeprime_reverse_alignment_columns")) -
    beeprime_reverse_binding$alignment_start,
  column_end(manifest_value("beeprime_reverse_alignment_columns")) -
    beeprime_reverse_binding$alignment_end
)
stopifnot(length(unique(expanded_reference_offsets)) == 1L)
expanded_reference_alignment_offset <- unique(expanded_reference_offsets)
beeprime_bee_family <- read_csv(
  "data/derived/beeprime_bee_family_summary.csv",
  show_col_types = FALSE
)
beeprime_bee_subfamily <- read_csv(
  "data/derived/beeprime_bee_subfamily_summary.csv",
  show_col_types = FALSE
)
beeprime_bee_genus <- read_csv(
  "data/derived/beeprime_bee_genus_summary.csv",
  show_col_types = FALSE
)
beeprime_hymenoptera_family <- read_csv(
  "data/derived/beeprime_hymenoptera_family_summary.csv",
  show_col_types = FALSE
)
beeprime_hymenoptera_lineage <- read_csv(
  "data/derived/beeprime_hymenoptera_lineage_summary.csv",
  show_col_types = FALSE
)
beeprime_hymenoptera_scores <- read_csv(
  "data/derived/beeprime_hymenoptera_centroid_scores.csv",
  col_types = cols(accession = col_character()),
  show_col_types = FALSE
)
beeprime_empirical <- read_csv(
  "data/derived/beeprime_empirical_validation.csv",
  show_col_types = FALSE
)
beeprime_empirical_genus <- read_csv(
  "data/derived/beeprime_empirical_genus_summary.csv",
  show_col_types = FALSE
)
primer_target_claims <- read_csv(
  "data/primer_target_claims.csv",
  show_col_types = FALSE
)
claimed_primer_overall <- read_csv(
  "data/derived/claimed_primer_overall_summary.csv",
  show_col_types = FALSE
)
claimed_primer_orders <- read_csv(
  "data/derived/claimed_primer_order_summary.csv",
  show_col_types = FALSE
)
claimed_primer_families <- release_table("families", "data/derived/claimed_primer_family_summary.csv", legacy_rank = TRUE)
claimed_primer_genera <- release_table("genera", "data/derived/claimed_primer_genus_summary.csv", legacy_rank = TRUE)
claimed_primer_subfamilies <- release_table("subfamilies", "data/derived/claimed_primer_subfamily_summary.csv", legacy_rank = TRUE)
claimed_primer_phylogeny_groups <- read_csv(
  "data/derived/claimed_primer_phylogeny_group_summary.csv",
  show_col_types = FALSE
)
region_geography_catalog <- as_tibble(atlas_read_artifact(list(
  local_path = "data/pinned/COI/2026-08-14/geography.parquet",
  sha256 = "404da0640bc1e95f863391c9cd1b2bb8a87405080b6e26c1e50f3089cbcc8bb2"
))) |>
  mutate(
    accession = as.character(accession),
    country_or_territory = na_if(as.character(country_or_territory), ""),
    locality = na_if(as.character(locality), "")
  )

pair_sequence_evidence_spec <- function(pair_id) {
  if (identical(pair_id, "BEEPRIME")) {
    return(list(
      path = "data/derived/claimed_beeprime_centroid_scores.csv.gz",
      artifact = "exact_beeprime", evidence_class = "study_specific_gurten_centroids"
    ))
  }
  list(
    path = file.path("data", "derived", paste0("full_order_", tolower(pair_id), "_sequence_scores.csv.gz")),
    artifact = paste0("full_order_", tolower(pair_id)),
    evidence_class = "full_order_reference_alignment"
  )
}

read_pair_sequence_evidence <- function(pair_id, reference = coi_reference_panel) {
  spec <- pair_sequence_evidence_spec(pair_id)
  if (identical(pair_id, "BEEPRIME") && file.exists(spec$path)) return(read_csv(spec$path, show_col_types = FALSE))
  value <- tryCatch(as_tibble(coi_reference_pair_sequences(reference, pair_id)), error = identity)
  if (inherits(value, "error")) {
    empty <- tibble()
    attr(empty, "pair_issue") <- paste("The selected release's sequence partition could not be verified:", conditionMessage(value))
    return(empty)
  }
  value
}
coi_read_order_position_scores <- read_order_position_scores
coi_read_pair_sequence_evidence <- read_pair_sequence_evidence
targeted_zbj_manifest <- read_csv(
  "data/external/targeted_zbj/targeted_complete_cox1_manifest.csv",
  show_col_types = FALSE
)
targeted_zbj_overall <- read_csv(
  "data/derived/targeted_zbj_overall_summary.csv",
  show_col_types = FALSE
)
targeted_zbj_genera <- read_csv(
  "data/derived/targeted_zbj_genus_summary.csv",
  show_col_types = FALSE
)
targeted_zbj_subfamilies <- read_csv(
  "data/derived/targeted_zbj_subfamily_summary.csv",
  show_col_types = FALSE
)
targeted_zbj_study_groups <- read_csv(
  "data/derived/targeted_zbj_study_group_summary.csv",
  show_col_types = FALSE
)
targeted_zbj_sequence_scores <- read_csv(
  "data/derived/targeted_zbj_sequence_scores.csv.gz",
  show_col_types = FALSE
)

citation_link <- function(row, label = NULL) {
  if (!nrow(row) || is.na(row$url[1]) || !nzchar(row$url[1])) {
    return(span(class = "tiny", "Source link pending"))
  }
  tags$a(
    href = row$url[1],
    target = "_blank",
    if (is.null(label)) row$short_citation[1] else label
  )
}

atlas_theme <- bs_theme(
  version = 5,
  bg = "#f8fafc",
  fg = "#172033",
  primary = "#4338ca",
  secondary = "#e0e7ff",
  base_font = font_google("Manrope"),
  heading_font = font_google("Manrope")
)

app_css <- "
:root { --ink:#172033; --green:#4338ca; --mint:#eef2ff; --paper:#f8fafc;
  --coral:#de6b4f; --gold:#d7a62b; --line:#dbe3ee; }
body { letter-spacing:-.01em; line-height:1.5; }
:root { --accent:#4338ca; --surface:#ffffff; --muted:#475569;
  --illumina:#2563eb; --pacbio:#7c3aed; --nanopore:#0f766e; --unresolved:#64748b; }
*, *::before, *::after { box-sizing:border-box; }
.container-fluid { min-width:0; max-width:1760px; }
.tab-content, .tab-pane, .bslib-grid, .bslib-sidebar-layout, .bslib-card,
.bslib-card > .card-body, .html-widget-output { min-width:0; max-width:100%; }
.tab-pane > .container-fluid { padding:16px clamp(16px,2vw,32px) 32px; }
a { text-underline-offset:3px; }
a:focus-visible, button:focus-visible, input:focus-visible, select:focus-visible,
textarea:focus-visible, summary:focus-visible, [role=button]:focus-visible {
  outline:3px solid #4338ca; outline-offset:3px;
}
.btn { font-weight:700; border-radius:9px; }
.btn-outline-secondary {
  --bs-btn-color:#475569; --bs-btn-border-color:#94a3b8;
  --bs-btn-hover-color:#172033; --bs-btn-hover-bg:#e2e8f0; --bs-btn-hover-border-color:#64748b;
  --bs-btn-active-color:#172033; --bs-btn-active-bg:#e2e8f0; --bs-btn-active-border-color:#64748b;
  color:#475569; border-color:#94a3b8; background:#ffffff;
}
.btn-outline-secondary:hover, .btn-outline-secondary:focus-visible {
  color:#172033; border-color:#64748b; background:#e2e8f0;
}
a.shiny-download-link.btn {
  --bs-btn-color:#4338ca; --bs-btn-bg:#eef2ff; --bs-btn-border-color:#4338ca;
  --bs-btn-hover-color:#ffffff; --bs-btn-hover-bg:#4338ca; --bs-btn-hover-border-color:#4338ca;
  --bs-btn-active-color:#ffffff; --bs-btn-active-bg:#3730a3; --bs-btn-active-border-color:#3730a3;
  --bs-btn-disabled-color:#64748b; --bs-btn-disabled-bg:#f1f5f9; --bs-btn-disabled-border-color:#cbd5e1;
  --bs-btn-disabled-opacity:.65;
}
a.shiny-download-link.btn:not(.disabled):not([aria-disabled='true']) {
  color:#4338ca; border-color:#4338ca; background:#eef2ff; opacity:1;
}
a.shiny-download-link.btn:not(.disabled):not([aria-disabled='true']):hover,
a.shiny-download-link.btn:not(.disabled):not([aria-disabled='true']):focus-visible {
  color:#ffffff; border-color:#4338ca; background:#4338ca;
}
a.shiny-download-link.btn:not(.disabled):not([aria-disabled='true']):active {
  color:#ffffff; border-color:#3730a3; background:#3730a3;
}
a.shiny-download-link.btn.disabled, a.shiny-download-link.btn[aria-disabled='true'] {
  color:#64748b; border-color:#cbd5e1; background:#f1f5f9; opacity:.65;
}
.form-control, .form-select, .selectize-input { border-radius:8px; border-color:var(--line); }
.btn-outline-success { color:var(--accent); border-color:var(--accent); }
.btn-outline-success:hover { background:var(--accent); border-color:var(--accent); color:#fff; }
.shiny-input-container { min-width:0; max-width:100%; }
.bslib-card .bslib-card { box-shadow:none; border-radius:10px; }

.navbar { border-bottom:1px solid var(--line); background:#ffffff!important; padding:8px 12px; }
.navbar > .container-fluid { flex-wrap:wrap; gap:6px; min-width:0; }
.navbar-nav { flex-wrap:nowrap; overflow-x:auto; max-width:100%; gap:3px; }
.navbar-nav .nav-link { border-radius:8px; font-size:.86rem; font-weight:700; padding:9px 12px; }
.navbar-nav .nav-link.active { background:var(--mint); color:var(--accent)!important; }
.navbar-brand { font-weight:850; font-size:1.08rem; letter-spacing:-.03em; white-space:nowrap; }
.start-grid { display:grid; grid-template-columns:repeat(auto-fit,minmax(min(100%,240px),1fr)); gap:16px; margin:20px 0 28px; }
.start-card { background:var(--surface); border:1px solid var(--line); border-radius:14px; padding:22px; display:flex; flex-direction:column; align-items:flex-start; gap:4px; }
.start-card .btn { margin-top:auto; }
.start-card h3 { font-size:1.18rem; margin:0 0 8px; }
.start-card p { color:var(--muted); font-size:.94rem; line-height:1.6; margin-bottom:18px; }
.readiness-list { display:grid; grid-template-columns:repeat(auto-fit,minmax(220px,1fr)); gap:12px; margin-top:12px; }
.readiness-list > div { border-left:4px solid var(--green); background:#ffffff; padding:10px 13px; }
.readiness-list strong { display:block; }
.readiness-list span { display:block; color:#475569; font-size:.88rem; }
.map-scroll-hint { display:none; }
.sidebar-toggle-label { display:none; }
/* Match bslib's native mobile overlay and its JS window-size signal. The
   default 576px breakpoint leaves too little main space in embedded panes. */
@media (max-width:991.98px) {
  .bslib-sidebar-layout { --bslib-sidebar-js-window-size:mobile; }
  .bslib-sidebar-layout .bslib-sidebar-resize-handle { display:none!important; }
  .bslib-sidebar-layout[data-collapsible-mobile='true'] {
    grid-template-rows:calc(var(--_icon-button-size) + var(--_padding)) 1fr;
    grid-template-columns:100% 0;
    background-color:var(--_main-bg);
  }
  .bslib-sidebar-layout[data-collapsible-mobile='true'].sidebar-collapsed { grid-template-columns:0 100%; }
  .bslib-sidebar-layout[data-collapsible-mobile='true'] > .main {
    grid-column:1 / 3; grid-row:2 / 3;
    padding-top:1px; padding-left:var(--_padding); padding-right:var(--_padding);
    opacity:var(--_main-mobile-expanded-opacity);
    transition:opacity var(--_transition-easing-x) var(--_transition-duration);
  }
  .bslib-sidebar-layout[data-collapsible-mobile='true'].sidebar-collapsed > .main { opacity:1; }
  .bslib-sidebar-layout[data-collapsible-mobile='true'] > .sidebar {
    grid-row:1 / 3; margin:0; margin-right:auto; padding-top:var(--_padding-icon);
    border:0!important; opacity:var(--_sidebar-mobile-opacity,1);
    max-width:var(--_sidebar-mobile-max-width,100%); box-shadow:var(--_sidebar-mobile-box-shadow);
  }
  .bslib-sidebar-layout[data-collapsible-mobile='true'] > .sidebar > .sidebar-content {
    padding-top:0; height:100%; overflow-y:auto;
  }
  .bslib-sidebar-layout[data-collapsible-mobile='true'] > .collapse-toggle {
    grid-row:1 / 2; top:unset; position:relative; align-self:center;
    left:var(--_icon-size); right:unset; justify-self:left;
    width:auto; min-width:108px; padding:6px 10px; gap:8px;
    border:1px solid var(--line); background:#ffffff; font-weight:700;
  }
  .bslib-sidebar-layout[data-collapsible-mobile='true'] .sidebar-toggle-label { display:inline; }
  .bslib-sidebar-layout[data-collapsible-mobile='true']:not(.sidebar-collapsed) > .sidebar,
  .bslib-sidebar-layout[data-collapsible-mobile='true']:not(.sidebar-collapsed) > .collapse-toggle,
  .bslib-sidebar-layout[data-collapsible-mobile='true'].transitioning > .sidebar,
  .bslib-sidebar-layout[data-collapsible-mobile='true'].transitioning > .collapse-toggle { z-index:1045; }
}
@media (max-width: 850px) {
  .primer-map-page #pair_select { max-height:300px; overflow-y:auto; }
  .primer-map-page .metric-row { grid-template-columns:repeat(2,minmax(0,1fr))!important; }
  .primer-map-page .map-scroll-hint { display:block; }
}
.institution-banner { display:flex; align-items:center; justify-content:space-between;
  gap:24px; padding:10px clamp(16px,2vw,32px); background:#ffffff; border-bottom:1px solid var(--line); }
.coi-refresh-bar { display:flex; flex-wrap:wrap; align-items:center; justify-content:space-between;
  gap:8px 20px; padding:8px clamp(16px,2vw,32px); background:#f8fafc; border-bottom:1px solid var(--line);
  font-size:.8rem; color:#334155; }
.coi-refresh-bar > .shiny-html-output { min-width:0; flex:1 1 300px; overflow-wrap:anywhere; }
.coi-refresh-bar .tiny { color:#526176; font-size:.72rem; }
.coi-refresh-bar .text-warning-emphasis { color:#854d0e!important; }
.coi-refresh-bar .btn { flex:0 0 auto; }
.banner-home { display:flex; align-items:center; gap:12px; min-width:0; }
.banner-home img { width:78px; height:48px; object-fit:contain; flex:0 0 auto; }
.banner-home strong { display:block; font-size:.96rem; font-weight:800; line-height:1.3; }
.banner-home span { display:block; margin-top:3px; color:#526176; font-size:.72rem; }
.banner-support { display:flex; align-items:center; justify-content:flex-end;
  gap:16px; min-width:0; }
.banner-support-label { color:#526176; font-size:.68rem; text-transform:uppercase;
  letter-spacing:.1em; white-space:nowrap; }
.banner-logo { object-fit:contain; display:block; }
.banner-logo.fulbright { width:96px; height:38px; }
.banner-logo.walter { width:112px; height:42px; }
.banner-logo.berkeley { width:44px; height:44px; }
.hero { padding:26px 0 20px; max-width:1100px; }
.eyebrow { color:var(--green); text-transform:uppercase; letter-spacing:.13em;
  font-weight:800; font-size:.72rem; }
.hero h1 { font-size:clamp(2rem,3.2vw,3rem); line-height:1.12; font-weight:850;
  letter-spacing:-.04em; margin:8px 0 12px; overflow-wrap:break-word; }
.hero p { max-width:820px; font-size:1rem; line-height:1.65; color:var(--muted); margin-bottom:.25rem; }
.workspace-heading { padding:8px 0 18px; }
.workspace-heading h1 { margin:0 0 5px; font-size:clamp(1.45rem,2.3vw,1.9rem); letter-spacing:-.03em; font-weight:850; }
.workspace-heading p { max-width:920px; margin:0; font-size:.92rem; color:var(--muted); }
.bslib-card { border:1px solid var(--line); box-shadow:none; border-radius:14px; overflow:hidden; }
.card-header { background:#ffffff; border-bottom:1px solid var(--line); font-weight:800; padding:14px 18px; }
.bslib-card > .card-body { padding:18px; }
.sidebar { background:#f1f5f9!important; border-right:1px solid var(--line)!important;
  position:relative; z-index:3; }
.bslib-sidebar-layout > .main { min-width:0; overflow:hidden; }
.metric-row { display:grid; grid-template-columns:repeat(auto-fit,minmax(145px,1fr)); gap:12px; margin-bottom:16px; }
.metric { background:#ffffff; border:1px solid var(--line); border-radius:10px; padding:12px 15px; }
.metric b { display:block; font-weight:800; font-size:1.7rem; line-height:1.2; font-variant-numeric:tabular-nums; }
.metric span { font-size:.75rem; text-transform:uppercase; letter-spacing:.08em; color:#526176; }
.primer-map-wrap { overflow-x:auto; width:100%; min-width:0; max-width:100%; padding:8px 2px 16px;
  position:relative; z-index:1; overscroll-behavior-x:contain; scrollbar-gutter:stable; }
.primer-map { min-width:0; width:100%; display:block; }
.primer-map-wrap > .primer-map { width:100%; max-width:100%; }
.primer-tooltip-target { cursor:pointer; }
.primer-tooltip-target:focus-visible {
  outline:3px solid rgba(67,56,202,.65); outline-offset:4px;
}
.primer-hover-tooltip {
  display:none; position:fixed; z-index:10000;
  width:min(440px,calc(100vw - 28px)); max-height:min(420px,calc(100vh - 28px));
  overflow:auto; padding:15px 17px 12px;
  border:2px solid #64748b; border-radius:14px;
  background:#ffffff; color:#172033;
  box-shadow:0 14px 38px rgba(23,32,51,.15);
  font-size:.9rem; line-height:1.48; font-weight:600;
  white-space:pre-line; pointer-events:none;
}
.primer-hover-tooltip.visible { display:block; }
.primer-hover-tooltip.pinned {
  border-color:var(--green); box-shadow:0 16px 42px rgba(67,56,202,.18);
}
.primer-hover-tooltip::after {
  content:'Hover preview · click primer name or amplicon to pin';
  display:block; margin-top:10px; padding-top:8px;
  border-top:1px solid var(--line); color:#526176;
  font-size:.7rem; font-weight:700; white-space:normal;
}
.primer-hover-tooltip.pinned::after {
  content:'Pinned · click the same item again or press Escape to close';
  color:var(--green);
}
.primer-hover-tooltip.inspector-preview::after { content:'Click the row to inspect evidence'; }
.primer-hover-tooltip.compare-preview::after { content:'Select to add to Compare'; }
.primer-hover-tooltip.compare-preview.picked::after { content:'Select to remove from Compare'; }
.primer-hover-tooltip.compact-preview {
  width:fit-content; max-width:min(275px,calc(100vw - 28px)); padding:8px 11px;
  font-size:.82rem; line-height:1.35; border-width:1px; border-radius:8px;
}
.primer-hover-tooltip.compact-preview::after { margin-top:5px; padding-top:5px; }
.map-legend { display:flex; flex-wrap:wrap; gap:14px; align-items:center;
  padding:2px 2px 10px; font-size:.75rem; color:#475569; }
.legend-line { display:inline-block; width:28px; height:5px; border-radius:999px;
  margin-right:6px; vertical-align:middle; }
.legend-forward { background:#2563eb; }
.legend-informative { background:#9aa6b2; }
.legend-reverse { background:#dc2626; }
.legend-number {
  display:inline-flex; width:24px; height:24px; border-radius:50%;
  align-items:center; justify-content:center; margin-right:6px;
  background:#172033; color:#ffffff; font-size:.7rem; font-weight:800;
  vertical-align:middle;
}
.pair-card { display:grid; grid-template-columns:1.2fr 1fr auto; gap:14px; align-items:center;
  border-top:1px solid var(--line); padding:12px 4px; }
.pair-card:first-child { border-top:0; }
.pill { display:inline-block; border-radius:999px; padding:4px 9px; background:var(--mint);
  color:var(--green); font-size:.72rem; font-weight:800; margin:2px 3px 2px 0; }
.pill.coral { background:#f7dfd8; color:#9b3d29; }
.mono { font-family:ui-monospace,SFMono-Regular,Menlo,monospace; font-size:.78rem; }
.heatmap-scroll-shell { width:100%; min-width:0; position:relative; }
.heatmap-scroll-top, .heatmap-scroll-body {
  width:100%; max-width:100%; overflow-x:auto; overflow-y:hidden;
  scrollbar-gutter:stable;
}
.heatmap-scroll-top {
  height:18px; position:sticky; top:0; z-index:4;
  background:var(--paper); border-bottom:1px solid var(--line);
}
.heatmap-scroll-top-inner { height:1px; }
.heatmap-scroll-body { overscroll-behavior-x:contain; }
.heatmap { display:grid; gap:4px; align-items:stretch; min-width:100%; overflow:visible; }
.heat-cell { min-width:82px; border:0; border-radius:8px; padding:10px 6px; text-align:center;
  color:#172033; font-weight:800; cursor:pointer; font-family:inherit; }
.heat-cell:hover { box-shadow:inset 0 0 0 2px rgba(67,56,202,.65); }
.heat-cell:focus-visible { outline:3px solid rgba(67,56,202,.65); outline-offset:1px; }
.heat-cell-static { cursor:default; }
.heat-head { font-size:.74rem; font-weight:700; text-align:center;
  min-height:38px; display:flex; justify-content:center; align-items:end; padding:5px 3px;
  overflow-wrap:anywhere; }
.order-label { font-weight:800; padding:10px 8px; white-space:nowrap;
  position:sticky; left:0; z-index:1; background:#fff; }
#coi-mismatch-overview, #coi-order-inspector, #coi-family-inspector { scroll-margin-top:12px; }
#claimed_taxon_table tbody tr:focus-visible { outline:3px solid var(--accent); outline-offset:-3px; }
.risk-na { background:repeating-linear-gradient(135deg,#e2e8f0,#e2e8f0 7px,#cbd5e1 7px,#cbd5e1 14px); }
.heatmap-reading-guide { display:grid; grid-template-columns:minmax(0,1.2fr) minmax(300px,.8fr);
  gap:16px; margin:0 0 18px; padding:16px; border:1px solid var(--line);
  border-radius:14px; background:#ffffff; }
.heatmap-reading-guide h5 { margin:0 0 8px; }
.heatmap-reading-guide p { margin:0 0 7px; font-size:.82rem; color:#475569; }
.heatmap-legend-grid { display:grid; grid-template-columns:repeat(4,minmax(115px,1fr));
  gap:9px; margin-top:10px; }
.heatmap-legend-item { display:flex; align-items:center; gap:8px; min-width:0;
  font-size:.75rem; color:#475569; }
.heatmap-swatch { width:34px; height:25px; flex:0 0 34px; border-radius:6px;
  border:1px solid rgba(23,36,29,.12); }
.heatmap-swatch.low { background:#b9ddc9; }
.heatmap-swatch.mid { background:#efd787; }
.heatmap-swatch.high { background:#efaa90; }
.heatmap-swatch.missing {
  background:repeating-linear-gradient(135deg,#e2e8f0,#e2e8f0 7px,#cbd5e1 7px,#cbd5e1 14px);
}
.investigation-tip { border-left:4px solid var(--green); padding-left:13px; }
.investigation-tip ol { margin:7px 0 0; padding-left:20px; color:#475569; font-size:.8rem; }
.investigation-tip li { margin-bottom:5px; }
.order-heatmap-card { overflow:visible; }
.order-heatmap-card > .card-header { border-radius:17px 17px 0 0; }
.order-heatmap-card > .card-body { overflow:visible!important; gap:12px; }
.coi-fit-controls { display:flex; flex-wrap:wrap; align-items:end; gap:8px 16px; }
.coi-fit-controls .shiny-input-container { flex:1 1 260px; min-width:0; margin:0; }
.coi-fit-controls .btn { margin-bottom:0; }
.coi-fit-disclosure { font-size:.82rem; color:var(--muted); overflow-wrap:anywhere; }
.coi-fit-disclosure > summary { cursor:pointer; color:var(--ink); font-weight:700; }
.coi-fit-disclosure[open] > summary { margin-bottom:8px; }
.order-detail-layout, .order-detail-layout > * { min-width:0; }
.order-detail-layout {
  align-items:start; overflow:visible!important; position:relative;
}
.order-detail-card, .deep-detail-card { min-width:0; }
.order-detail-card { align-self:start; height:auto!important; }
.order-inspector-card {
  overflow:visible!important; position:relative; z-index:30;
}
.order-inspector-card > .card-body {
  overflow:visible!important;
}
.order-inspector-card .selectize-control {
  position:relative; z-index:40;
}
.order-inspector-card .selectize-control.dropdown-active {
  z-index:60;
}
.order-inspector-card .selectize-dropdown {
  z-index:70; min-width:100%!important;
  box-shadow:0 10px 28px rgba(23,32,51,.12);
}
.order-inspector-card .selectize-dropdown-content {
  max-height:360px!important; overflow-y:auto!important;
  overscroll-behavior:contain;
}
.order-inspector-controls {
  display:grid; grid-template-columns:repeat(3,minmax(180px,1fr));
  gap:12px; align-items:end;
}
.order-inspector-actions {
  display:flex; flex-wrap:wrap; gap:12px; align-items:center; margin-top:2px;
}
.order-inspector-actions .tiny { margin:0; }
.order-detail-card > .card-body, .deep-detail-card > .card-body {
  overflow:visible!important; min-width:0;
}
.comparison-trace-shell {
  min-height:260px; position:relative;
}
.comparison-trace-shell > .shiny-bound-output {
  min-height:260px;
}
body.detail-switching .comparison-trace-shell::before {
  content:'Loading selected comparison…';
  position:absolute; z-index:5; top:12px; left:12px;
  border-radius:999px; padding:7px 11px;
  background:#ffffff; border:1px solid var(--line);
  color:var(--green); font-size:.75rem; font-weight:800;
  box-shadow:0 3px 10px rgba(23,36,29,.08);
}
body.detail-switching .comparison-trace-shell > .shiny-bound-output {
  opacity:.38; transition:opacity .15s ease;
}
body.detail-switching .deep-detail-card {
  opacity:.55; pointer-events:none; cursor:progress;
  transition:opacity .15s ease;
}
.detail-table-scroll { width:100%; max-width:100%; overflow:auto; }
.deep-detail-card .datatables.html-widget-output {
  flex:0 0 auto!important; height:auto!important; min-height:0!important;
}
.deep-detail-card .dataTables_wrapper { width:100%; max-width:100%; overflow:hidden; }
.deep-detail-card .dataTables_scroll { width:100%; max-width:100%; }
.deep-detail-card .dataTables_scrollBody { overflow:auto!important; }
.sequence-strip { display:flex; flex-wrap:wrap; gap:3px; margin:10px 0 18px; }
.base { width:28px; height:42px; border-radius:6px; background:#e2e8f0; text-align:center;
  font-family:ui-monospace,monospace; font-weight:800; padding-top:4px; position:relative; }
.base.mismatch { background:#f1b09b; color:#7c2516; }
.base.unavailable { background:#e2e8f0; color:#475569; }
.base small { display:block; font-size:.55rem; color:#526176; margin-top:2px; }
.table-atlas { width:100%; border-collapse:separate; border-spacing:0; font-size:.84rem; }
.table-atlas th { position:sticky; top:0; background:#f1f5f9; text-align:left; padding:9px; }
.table-atlas td { padding:9px; border-top:1px solid var(--line); vertical-align:top; }
.cite-card { border-top:1px solid var(--line); padding:15px 2px; }
.cite-card:first-child { border-top:0; }
.callout { border-left:3px solid var(--gold); background:#fffbeb; padding:12px 15px;
  border-radius:0 8px 8px 0; }
.taxon-info { border-left-color:#2563eb; background:#eef5ff; }
.taxon-alert { border-left-color:#dc2626; background:#fff0ed; }
.deep-dive-controls { display:grid; grid-template-columns:minmax(220px,1fr) minmax(180px,.7fr);
  gap:12px; align-items:end; margin:4px 0 12px; }
.evidence-badge { display:inline-block; border-radius:999px; padding:2px 7px;
  background:#e2e8f0; color:#475569; font-size:.68rem; font-weight:800; white-space:nowrap; }
.evidence-badge.small-n { background:#fbefd0; color:#8a5a00; }
.evidence-badge.empirical { background:#eef2ff; color:#4338ca; }
.scroll-table { overflow:auto; max-height:620px; border:1px solid var(--line);
  border-radius:12px; }
.dataTables_wrapper { font-size:.8rem; }
.dataTables_wrapper .dataTables_filter input,
.dataTables_wrapper .dataTables_length select,
.dataTables_wrapper thead input {
  border:1px solid var(--line); border-radius:7px; background:#ffffff;
  color:var(--ink); padding:5px 7px;
}
.dataTables_wrapper thead input { width:100%!important; min-width:76px; }
.dataTables_wrapper table.dataTable tbody tr.selected > * {
  box-shadow:inset 0 0 0 9999px rgba(67,56,202,.10)!important;
  color:var(--ink)!important;
}
.sequence-source-table table.dataTable tbody tr { cursor:pointer; }
.sequence-source-table .dataTables_empty { cursor:default; }
.sequence-source-table .recalculating,
.sequence-source-table .shiny-recalculating {
  opacity:.55; pointer-events:none;
}
.sequence-evidence-panel { margin-top:18px; padding-top:16px;
  border-top:1px solid var(--line); }
.sequence-evidence-actions { display:flex; flex-wrap:wrap; gap:8px;
  margin:8px 0 12px; }
.map-clear-btn { color:var(--green)!important; border-color:var(--green)!important;
  background:transparent!important; }
.map-clear-btn:hover { color:#ffffff!important; background:var(--green)!important; }
.custom-panel { border-top:1px solid var(--line); border-bottom:1px solid var(--line);
  padding:10px 0; margin:10px 0; }
.custom-panel summary { cursor:pointer; color:var(--green); font-weight:800; margin-bottom:8px; }
.custom-panel textarea { font-family:ui-monospace,SFMono-Regular,Menlo,monospace; font-size:.78rem; }
.combination-browser { margin:4px 0 18px; border:1px solid var(--line);
  border-radius:10px; background:#ffffff; overflow:visible; }
.combination-browser > summary { cursor:pointer; padding:13px 16px;
  color:var(--green); font-weight:850; }
.combination-browser[open] > summary { border-bottom:1px solid var(--line); }
.combination-browser-body { padding:14px 16px 16px; }
.pair-list-show { border:1px solid var(--green); border-radius:999px;
  padding:4px 9px; color:var(--green); background:#ffffff; font-weight:800;
  white-space:nowrap; cursor:pointer; }
.pair-list-show:hover { color:#ffffff; background:var(--green); }
.tiny { font-size:.82rem; line-height:1.55; color:#526176; }
.organism-picker .shiny-options-group { display:flex; flex-wrap:wrap; gap:7px; }
.organism-picker .radio-inline { margin:0!important; padding:7px 10px 7px 30px;
  border:1px solid var(--line); border-radius:999px; background:#ffffff;
  font-size:.75rem; font-weight:750; }
.organism-picker .radio-inline:has(input:checked) { border-color:var(--green);
  background:var(--mint); color:var(--green); box-shadow:inset 0 0 0 1px var(--green); }
.marker-guidance { margin:8px 0 12px; padding:10px 12px; border-radius:12px;
  background:#ffffff; border:1px solid var(--line); font-size:.75rem; }
.marker-guidance-row { display:flex; justify-content:space-between; gap:8px;
  padding:4px 0; border-top:1px solid #e2e8f0; }
.marker-guidance-row:first-child { border-top:0; }
.status-chip { border-radius:999px; padding:2px 7px; font-size:.75rem;
  font-weight:800; white-space:nowrap; background:#e2e8f0; color:#475569; }
.status-chip.active { background:#eef2ff; color:#4338ca; }
.status-chip.pilot { background:#fbefd0; color:#8a5a00; }
.region-position-diff { font-family:ui-monospace,SFMono-Regular,Menlo,monospace; }
.reference-origin-panel { margin:0 0 18px; padding:16px; border:1px solid var(--line);
  border-radius:14px; background:#fff; }
.reference-policy-grid { display:grid; grid-template-columns:repeat(auto-fit,minmax(230px,1fr)); gap:12px; margin:14px 0; }
.reference-policy-card { padding:13px 15px; border:1px solid var(--line); border-radius:14px; background:#ffffff; }
.reference-policy-card b { display:block; margin-bottom:4px; }
.fungal-workspace { min-width:0; display:flex; flex-direction:column; gap:18px; color:var(--ink); container-type:inline-size; }
.fungal-workspace > * { min-width:0; max-width:100%; }
.fungal-workspace > .shiny-input-container { width:100%!important; }
.fungal-controls { display:block; padding:18px; border:1px solid var(--line);
  border-radius:12px; background:#f8fafc; }
.fungal-controls > * + * { margin-top:16px; }
.fungal-controls .bslib-grid { grid-template-columns:repeat(3,minmax(0,1fr))!important; gap:14px; }
.fungal-controls .bslib-grid-item { min-width:0; grid-column:auto!important; }
.fungal-controls .shiny-input-container { width:100%!important; margin-bottom:0; }
.fungal-controls label { font-size:.85rem; font-weight:750; color:var(--ink); }
.fungal-controls > .d-flex { align-items:center; }
.fungal-controls > .d-flex > .shiny-input-container { width:auto!important; flex:0 1 auto; }
.fungal-controls .radio-inline { margin:4px 14px 4px 0; }
.fungal-controls details { border:1px solid var(--line); border-radius:8px; padding:10px 12px; background:#ffffff; }
.fungal-controls summary { cursor:pointer; color:var(--accent); font-size:.84rem; font-weight:750; }
.fungal-controls details[open] summary { margin-bottom:16px; }
.fungal-platform-legend { display:flex; flex-wrap:wrap; gap:8px; }
.fungal-version-bar { display:grid; grid-template-columns:minmax(280px,320px) minmax(0,1fr) auto; align-items:center;
  gap:12px 18px; border-bottom:1px solid var(--line); padding:0 0 14px; }
.fungal-version-bar .shiny-input-container { width:100%!important; min-width:0; margin:0; }
.fungal-version-bar > .shiny-html-output { min-width:0; width:auto; max-width:100%; overflow-wrap:anywhere; }
.fungal-version-bar > .btn { white-space:nowrap; justify-self:end; }
.fungal-version-bar .historical, .fungal-version-bar .version-historical {
  border:1px solid #c4b5fd; background:#f5f3ff; color:#5b21b6; border-radius:8px; padding:7px 10px; }
.fungal-pair-grid { display:grid; grid-template-columns:repeat(auto-fit,minmax(min(100%,280px),1fr)); gap:12px; }
.fungal-pair-card { min-width:0; border:1px solid var(--line); border-radius:12px; background:#ffffff;
  padding:16px; display:flex; flex-direction:column; gap:8px; box-shadow:0 1px 2px rgba(23,32,51,.03); }
.fungal-pair-card h4, .fungal-pair-card h5 { font-size:1rem; line-height:1.4; margin:0; font-weight:800; }
.fungal-pair-card p { color:var(--muted); margin:0; font-size:.88rem; }
.fungal-pair-card .mono { overflow-wrap:anywhere; }
.fungal-pair-card:hover { border-color:#a5b4fc; }
.fungal-pair-card.is-selected, .fungal-pair-card.selected { border:2px solid var(--accent); padding:15px; background:#f8faff; }
.fungal-pair-card .btn { margin-top:auto; align-self:flex-start; }
.fungal-pair-choice { display:inline-block; border:0; border-radius:6px; padding:4px 6px;
  color:var(--accent); background:transparent; font:inherit; font-weight:750; text-align:left;
  text-decoration:underline; text-underline-offset:3px; cursor:pointer; }
.fungal-pair-choice:hover { color:#312e81; background:#eef2ff; }
.fungal-pair-choice:focus-visible { outline:3px solid var(--accent); outline-offset:2px; background:#eef2ff; }
.fungal-matrix .fungal-pair-choice { white-space:nowrap; }
.fungal-platform-badge { display:inline-flex; align-items:center; gap:5px; font-size:.78rem;
  font-weight:800; border-radius:6px; padding:4px 8px; line-height:1.4; border:1px solid transparent; }
.fungal-platform-badge.illumina, .fungal-platform-badge[data-platform=illumina], .platform-illumina {
  color:#1d4ed8; background:#eff6ff; border-color:#bfdbfe; }
.fungal-platform-badge.pacbio, .fungal-platform-badge[data-platform=pacbio], .platform-pacbio {
  color:#6d28d9; background:#f5f3ff; border-color:#ddd6fe; }
.fungal-platform-badge.nanopore, .fungal-platform-badge[data-platform=nanopore], .platform-nanopore {
  color:#0f766e; background:#f0fdfa; border-color:#99f6e4; }
.fungal-platform-badge.unresolved, .fungal-platform-badge[data-platform=unresolved], .platform-unresolved {
  color:#475569; background:#f1f5f9; border-color:#cbd5e1; }
.fungal-matrix { min-width:0; max-width:100%; overflow-x:auto; border:1px solid var(--line); border-radius:10px; }
.fungal-matrix table { width:100%; border-collapse:collapse; font-size:.85rem; }
.fungal-matrix th, .fungal-matrix td { padding:10px 12px; border-bottom:1px solid var(--line); text-align:left; }
.fungal-matrix th { background:#f8fafc; font-weight:800; position:sticky; top:0; }
.fungal-matrix button { border-radius:7px; }
.fungal-evidence { min-width:0; padding:18px; background:#f8fafc; border:1px solid var(--line);
  border-radius:12px; font-size:.88rem; line-height:1.6; }
.fungal-evidence h4 { font-size:1.05rem; font-weight:800; margin:0 0 10px; }
.fungal-evidence pre, .fungal-evidence .mono { overflow:auto; overflow-wrap:anywhere; }
.fungal-map { min-width:0; max-width:100%; overflow-x:auto; background:#ffffff; border:1px solid var(--line);
  border-radius:12px; padding:12px; overscroll-behavior-x:contain; }
.fungal-map svg { display:block; width:100%; height:auto; min-width:0; max-width:none; }
.fungal-map svg + svg { margin-top:8px; border-top:1px solid var(--line); padding-top:8px; }
.fungal-workspace .dataTables_wrapper { min-width:0; max-width:100%; overflow-x:auto; }
.fungal-workspace .callout { font-size:.85rem; }
.fungal-alignment-workspace { min-width:0; padding:18px; background:#fff; border:1px solid var(--line); border-radius:12px; }
.fungal-alignment-workspace h3 { font-size:1.2rem; margin:0 0 8px; font-weight:800; }
.fungal-alignment-controls .shiny-input-container { width:100%!important; }
.fungal-alignment-controls .radio-inline { margin:4px 16px 4px 0; }
.fungal-alignment-detail { margin-top:18px; border-top:1px solid var(--line); padding-top:14px; }
.fungal-region-guide { margin:12px 0 16px; padding:14px; background:#f8fafc; border:1px solid var(--line); border-radius:10px; }
.fungal-region-guide h4 { margin:0 0 8px; font-size:1rem; }
.fungal-region-choices { display:flex; flex-wrap:wrap; gap:8px; margin:10px 0; }
.fungal-region-choice { border:1px solid #64748b; border-radius:7px; background:#e2e8f0; color:#334155; padding:6px 10px; font-size:13px; font-weight:700; }
.fungal-region-choice.spacer { border-color:#a16207; background:#fef3c7; color:#854d0e; }
.fungal-region-choice:disabled { color:#64748b; background:#fff; border:1px dashed #94a3b8; font-weight:500; cursor:default; }
.fungal-region-choice:hover:not(:disabled),.fungal-region-choice:focus-visible { outline:2px solid #475569; outline-offset:2px; }
.fungal-alignment-region-row th,.fungal-alignment-region-cell { font:600 11px 'Manrope',sans-serif; color:#475569; border-bottom:1px solid #cbd5e1; white-space:nowrap; }
.fungal-alignment-window-regions { display:flex; flex-wrap:wrap; gap:6px; margin:10px 0; }
.fungal-alignment-window-regions > p { flex-basis:100%; margin:0; }
.fungal-alignment-window-region { display:inline-block; padding:5px 8px; border-radius:6px; color:#334155; background:#e2e8f0; font-size:13px; }
.fungal-alignment-window-region.spacer { color:#854d0e; background:#fef3c7; }
.fungal-alignment-pan-hint { display:none; }
@container(max-width:1020px) { .fungal-alignment-pan-hint { display:block; } }
.fungal-bp-accounting { border:1px solid #cbd5e1; border-radius:9px; padding:12px 14px; margin:14px 0; background:#f8fafc; }
.fungal-bp-accounting h4 { font-size:1rem; margin:0 0 8px; }
.fungal-bp-accounting p { margin:0 0 7px; }
.fungal-bp-accounting p:last-child { margin-bottom:0; }
.fungal-template-bp-window-regions { display:flex; flex-wrap:wrap; gap:6px; margin:10px 0; }
.fungal-template-bp-window-regions > p { flex-basis:100%; margin:0; }
.fungal-template-bp-window-region { padding:5px 8px; border-radius:6px; color:#334155; background:#e2e8f0; font-size:13px; }
.fungal-template-bp-window-region[data-landmark-id^=ITS] { color:#854d0e; background:#fef3c7; }
.fungal-template-bp-accounting { margin:14px 0; }
.fungal-template-bp-accounting ul { list-style:none; padding:0; margin:0; max-height:320px; overflow:auto; border:1px solid var(--line); border-radius:8px; }
.fungal-template-bp-accounting-row { padding:8px 10px; border-bottom:1px solid var(--line); font-size:13px; }
.fungal-template-bp-accounting-row:last-child { border-bottom:0; }
.fungal-alignment-detail > summary { font-weight:750; color:var(--accent); cursor:pointer; }
.fungal-alignment-base-controls { display:grid; grid-template-columns:minmax(150px,1fr) minmax(170px,1fr); align-items:center; gap:12px; margin:14px 0; }
.fungal-alignment-base-controls > .d-flex { grid-column:1 / -1; }
.fungal-alignment-base-controls .shiny-input-container { width:100%!important; margin:0; }
.fungal-alignment-scroll { max-width:100%; max-height:780px; overflow:auto; overscroll-behavior:contain; }
.fungal-alignment-scroll svg { display:block; width:100%; height:auto; min-width:980px; }
.fungal-alignment-base-scroll { max-width:100%; max-height:520px; overflow:auto; overscroll-behavior:contain; }
.fungal-alignment-bases thead th { position:sticky; top:0; background:#f8fafc; z-index:3; }
.fungal-alignment-bases table { width:max-content; border-collapse:collapse; font-family:ui-monospace,SFMono-Regular,Menlo,monospace; font-size:12px; }
.fungal-alignment-bases td,.fungal-alignment-bases th { padding:3px 0; text-align:center; min-width:15px; }
.fungal-alignment-bases .fungal-alignment-label { position:sticky; left:0; background:#fff; z-index:2; text-align:left; min-width:210px; max-width:250px; padding-right:12px; font-family:'Manrope',sans-serif; }
.fungal-alignment-bases .gap { color:#64748b; }
.fungal-alignment-bases .forward,.fungal-alignment-bases .reverse { font-weight:800; }
@container(max-width:760px) {
  .fungal-version-bar { grid-template-columns:minmax(260px,1fr) auto; }
  .fungal-version-bar > .shiny-html-output { grid-column:1 / -1; grid-row:2; }
  .fungal-version-bar > .btn { grid-column:2; grid-row:1; }
}
@container(max-width:620px) {
  .fungal-controls .bslib-grid { grid-template-columns:1fr!important; }
  .fungal-controls > .d-flex { align-items:flex-start; }
  .fungal-map svg { min-width:680px; }
  .fungal-alignment-base-controls { grid-template-columns:1fr; }
  .fungal-alignment-workspace { padding:12px; }
  .fungal-alignment-bases .fungal-alignment-label { min-width:150px; max-width:170px; }
}
@container(max-width:480px) {
  .fungal-version-bar { grid-template-columns:minmax(0,1fr); }
  .fungal-version-bar > .shiny-html-output { grid-column:1; grid-row:2; }
  .fungal-version-bar > .btn { grid-column:1; grid-row:3; justify-self:start; }
}
@media(max-width:1100px) {
  .navbar > .container-fluid { align-items:flex-start; }
  .institution-banner { gap:14px; }
  .banner-support-label { display:none; }
}
@media(max-width:700px) {
  .tab-pane > .container-fluid { padding:12px 12px 24px; }
  .hero { padding:20px 0 14px; }
  .hero h1 { font-size:2rem; }
  .workspace-heading { padding:6px 0 14px; }
  .bslib-card > .card-body { padding:14px; }
  .fungal-controls { padding:14px; }
  .fungal-pair-grid { grid-template-columns:1fr; }
  .fungal-version-bar { align-items:flex-start; }
  .banner-home span { font-size:.72rem; }
}

@media(max-width:900px){
  .institution-banner { align-items:flex-start; padding:8px 14px; gap:10px; }
  .banner-support { gap:8px; flex-wrap:wrap; }
  .banner-support-label { width:100%; text-align:right; }
  .banner-logo.fulbright { width:88px; }
  .banner-logo.walter { width:102px; }
  .banner-logo.berkeley { width:52px; height:52px; }
  .heatmap-reading-guide { grid-template-columns:1fr; }
  .heatmap-legend-grid { grid-template-columns:repeat(2,minmax(115px,1fr)); }
  .order-inspector-controls { grid-template-columns:1fr; }
}
@media(max-width:700px){
  .institution-banner { display:block; }
  .banner-support { justify-content:flex-start; margin-top:8px; }
  .banner-support-label { text-align:left; }
  .hero h1 { white-space:normal; }
  .metric-row{grid-template-columns:1fr}.pair-card{grid-template-columns:1fr}
}
"

app_js <- "
(function() {
  function labelSidebarToggles() {
    document.querySelectorAll('.bslib-sidebar-layout > .collapse-toggle').forEach(function(toggle) {
      toggle.setAttribute('title', 'Toggle filters');
      toggle.setAttribute('aria-label', 'Toggle filters');
      if (!toggle.querySelector('.sidebar-toggle-label')) {
        var label = document.createElement('span');
        label.className = 'sidebar-toggle-label';
        label.textContent = 'Filters';
        toggle.appendChild(label);
      }
    });
  }
  if (document.readyState === 'loading') {
    document.addEventListener('DOMContentLoaded', labelSidebarToggles, {once:true});
  } else labelSidebarToggles();
  document.addEventListener('shiny:connected', labelSidebarToggles);
  // Shiny can activate a nested tab without a real menu click. Bootstrap
  // then leaves the dropdown open without setting aria-expanded on the toggle.
  $(document).on('shown.bs.tab', '#main_nav a', function() {
    var parent = this.closest('.dropdown');
    if (parent) window.requestAnimationFrame(function() {
      var trigger = parent.querySelector('.dropdown-toggle');
      var choices = parent.querySelector('.dropdown-menu.show');
      if (!trigger || !choices) return;
      var dropdown = window.bootstrap && bootstrap.Dropdown && bootstrap.Dropdown.getInstance(trigger);
      if (dropdown) dropdown.hide();
      choices.classList.remove('show');
      trigger.classList.remove('show');
      trigger.setAttribute('aria-expanded', 'false');
    });
    // Return the screen to the selected view after using the phone menu.
    var toggle = document.querySelector('.navbar-header .navbar-toggle');
    var menu = this.closest('.navbar-collapse');
    if (!toggle || !menu || !toggle.getClientRects().length) return;
    function closeMenu() {
      if (toggle.getAttribute('aria-expanded') === 'true') toggle.click();
    }
    // Bootstrap ignores collapse requests while the menu is still opening.
    if (menu.classList.contains('collapsing') && toggle.getAttribute('aria-expanded') === 'true')
      $(menu).one('shown.bs.collapse', closeMenu);
    else closeMenu();
  });
  window.matchMedia('(max-width:991.98px)').addEventListener('change', function(event) {
    if (!event.matches) return;
    document.querySelectorAll('.bslib-sidebar-layout[data-collapsible-mobile=true] > .collapse-toggle[aria-expanded=true]')
      .forEach(function(toggle) { toggle.click(); });
  });
  // Measure the visible panel, including changes caused by sidebars and tabs.
  // SVGs are drawn at this width so labels retain their actual screen size.
  var primerWidths = {};
  var watchedPrimerPanels = new WeakSet();
  var primerResizeTimer = null;
  var primerPanelIds = {primer_map:'primer_map_width', fungal_primer_atlas:'fungal_atlas_width',
    'guided_coi-compare':'guided_coi-width', 'explore-map':'explore-comparison_width',
    'explore-overview':'explore-overview_width'};
  function primerPanelBox(panel) {
    // bslib uses display:contents for renderUI and conditional wrappers.
    // Observe their real containing box, rather than a zero-width wrapper.
    while (panel.parentElement && window.getComputedStyle(panel).display === 'contents') panel = panel.parentElement;
    return panel;
  }
  function reportPrimerWidths() {
    if (!window.Shiny || typeof Shiny.setInputValue !== 'function') return;
    Object.keys(primerPanelIds).forEach(function(id) {
      var panel = document.getElementById(id);
      if (!panel) return;
      var box = primerPanelBox(panel);
      var style = window.getComputedStyle(box);
      var width = Math.floor(box.getBoundingClientRect().width -
        (parseFloat(style.paddingLeft) || 0) - (parseFloat(style.paddingRight) || 0) -
        (parseFloat(style.borderLeftWidth) || 0) - (parseFloat(style.borderRightWidth) || 0)) - 4;
      if (width < 200) return;
      width = Math.max(id.startsWith('explore-') ? 320 : 240, width);
      if (Math.abs(width - (primerWidths[id] || 0)) < 4) return;
      primerWidths[id] = width;
      Shiny.setInputValue(primerPanelIds[id], width, {priority:'event'});
    });
  }
  function queuePrimerWidths() {
    window.clearTimeout(primerResizeTimer);
    primerResizeTimer = window.setTimeout(reportPrimerWidths, 80);
  }
  var primerPanelObserver = typeof ResizeObserver !== 'undefined' ? new ResizeObserver(queuePrimerWidths) : null;
  var watchedPrimerCard = null;
  var primerMutationObserver = typeof MutationObserver !== 'undefined' ? new MutationObserver(watchPrimerPanels) : null;
  function watchPrimerPanels() {
    var card = document.getElementById('primer-map-card');
    if (card && primerMutationObserver && watchedPrimerCard !== card) {
      primerMutationObserver.disconnect();
      primerMutationObserver.observe(card,{subtree:true,childList:true,attributes:true,attributeFilter:['style','class']});
      watchedPrimerCard = card;
    }
    Object.keys(primerPanelIds).forEach(function(id) {
      var panel = document.getElementById(id);
      var box = panel && primerPanelBox(panel);
      if (box && primerPanelObserver && !watchedPrimerPanels.has(box)) {
        watchedPrimerPanels.add(box);
        primerPanelObserver.observe(box);
      }
    });
    queuePrimerWidths();
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', watchPrimerPanels, {once:true});
  else watchPrimerPanels();
  document.addEventListener('shiny:connected', watchPrimerPanels);
  window.addEventListener('resize', queuePrimerWidths);
  $(document).on('shiny:connected shown.bs.tab', watchPrimerPanels);
  function showCoiComparisonPicks() {
    var stack = document.getElementById('primer-workspaces');
    var status = document.querySelector('#guided_coi_selection [data-compare-picks]');
    var ids = new Set(status && stack.dataset.workflow === 'published' ? JSON.parse(status.dataset.comparePicks) : []);
    document.querySelectorAll('#primer_map [data-pair-input=guided_coi_pair_click]').forEach(function(row) {
      var selected = ids.has(row.dataset.pairId);
      row.classList.toggle('is-in-comparison', selected);
      row.setAttribute('aria-pressed', String(selected));
    });
    var count = document.querySelector('#primer-investigation-nav .guided-compare-count');
    if (count) count.textContent = ids.size ? ' (' + ids.size + ')' : '';
  }
  // Shiny replaces SVG nodes when the map is redrawn. Preserve the focused
  // assay or catalog primer, including when its displayed orientation changes.
  $(document).on('shiny:value', function(event) {
    if (event.name === 'guided_coi_selection' || event.name === 'primer_map')
      window.requestAnimationFrame(showCoiComparisonPicks);
    if (!['primer_map', 'fungal_primer_atlas', 'guided_coi-compare', 'explore-overview'].includes(event.name)) return;
    var focus = document.activeElement;
    if (!event.target.contains(focus)) return;
    var pair = focus.dataset.pairId;
    var primer = focus.dataset.catalogId || focus.dataset.parentPrimerId || focus.dataset.primerId;
    if (!pair && !primer) return;
    var matching = Array.from(event.target.querySelectorAll('[tabindex]')).filter(function(choice) {
      if (pair) return choice.dataset.pairId === pair;
      return (choice.dataset.catalogId || choice.dataset.parentPrimerId || choice.dataset.primerId) === primer;
    });
    var index = matching.indexOf(focus);
    window.requestAnimationFrame(function() {
      if (focus.isConnected || document.activeElement !== document.body) return;
      var updated = Array.from(event.target.querySelectorAll('[tabindex]')).filter(function(choice) {
        if (pair) return choice.dataset.pairId === pair;
        return (choice.dataset.catalogId || choice.dataset.parentPrimerId || choice.dataset.primerId) === primer;
      });
      var next = updated[index] || updated[0];
      if (next && next.getBoundingClientRect().width) next.focus({preventScroll:true});
    });
  });
  function showInvestigationStage(stage, bringIntoView) {
    var stack = document.getElementById('primer-workspaces');
    var nav = document.getElementById('primer-investigation-nav');
    if (!stack || !nav || !['overview', 'compare', 'evidence'].includes(stage)) return;
    stack.dataset.stage = stage;
    nav.querySelectorAll('[data-investigation-stage]').forEach(function(button) {
      if (button.dataset.investigationStage === stage) button.setAttribute('aria-current', 'step');
      else button.removeAttribute('aria-current');
    });
    if (stage === 'evidence' && ['fungal', 'pr2'].includes(stack.dataset.workflow))
      document.getElementById('primer-evidence-inspector').open = true;
    hidePrimerTooltip();
    $(stack).trigger('shown');
    watchPrimerPanels();
    if (bringIntoView) {
      window.scrollTo(0, 0);
      nav.querySelector('[aria-current=step]').focus({preventScroll:true});
    }
  }

  function selectPrimerWorkflow(workflow) {
    var stack = document.getElementById('primer-workspaces');
    var toggle = document.getElementById('primer-workflow-toggle');
    var published = document.getElementById('legacy-primer-workspace');
    stack.dataset.workflow = workflow;
    // PR2 compares mapped sets on the catalog ruler. The mixer has its
    // own comparison step and independent forward/reverse choices.
    document.querySelector('[data-investigation-stage=compare]').hidden = workflow === 'pr2';
    toggle.hidden = stack.dataset.route === 'mixer';
    toggle.textContent = workflow === 'mixer' ? 'Back to map' :
      stack.dataset.route === 'fungal' ? 'Advanced mixer' : 'Mix primers';
    if (stack.dataset.route !== 'mixer') published.open = true;
    showCoiComparisonPicks();
  }

  function showMarkerOverview(marker, group, reset) {
    var stack = document.getElementById('primer-workspaces');
    var published = document.getElementById('legacy-primer-workspace');
    if (!marker || !stack || (!reset && stack.dataset.marker === marker && stack.dataset.group === group)) return;
    stack.dataset.marker = marker;
    stack.dataset.group = group;
    var publishedRoute = marker === 'COI' || (group === 'BIRDS' && marker === '12S_MT');
    var route = publishedRoute ? 'published' : marker === 'ITS_FUNGAL' ? 'fungal' :
      marker === '18S' && group === 'ALL' ? 'pr2' : 'mixer';
    stack.dataset.route = route;
    published.open = route !== 'mixer';
    selectPrimerWorkflow(route);
    showInvestigationStage('overview', false);
  }

  document.addEventListener('click', function(event) {
    var question = event.target.closest('#atlas-questions button');
    if (event.target.closest('#question_custom, #filters-custom')) {
      document.getElementById('atlas-questions').open = false;
      var entry = document.getElementById('custom-entry');
      entry.open = true;
      entry.querySelector('summary').focus({preventScroll:true});
      entry.scrollIntoView({block:'start'});
      return;
    }
    if (question) {
      var guide = document.getElementById('atlas-questions');
      guide.open = false;
      guide.querySelector('summary').focus();
      if (question.id !== 'question_pr2' && question.id !== 'question_fungi') {
        $(document).one('shown.bs.tab', '#main_nav a', function() {
          var pane = document.querySelector(this.getAttribute('href'));
          var target = pane && pane.querySelector('#thermal_primer_query, h1, h2');
          if (!target) return;
          if (!target.matches('input')) target.tabIndex = -1;
          target.focus({preventScroll:true});
        });
      }
    }
    var action = event.target.closest('[data-investigation-stage]');
    if (action) showInvestigationStage(action.dataset.investigationStage, true);
    if (event.target.closest('#primer-workflow-toggle')) {
      var stack = document.getElementById('primer-workspaces');
      selectPrimerWorkflow(stack.dataset.workflow === 'mixer' ? stack.dataset.route : 'mixer');
      showInvestigationStage('overview', true);
    }
    var toggle = event.target.closest('.primer-measurements-toggle');
    if (!toggle) return;
    var panel = document.getElementById(toggle.getAttribute('aria-controls'));
    if (!panel) return;
    var open = toggle.getAttribute('aria-expanded') !== 'true';
    var inlineMeasurements = panel.id === 'primer_map';
    if (inlineMeasurements) {
      if (!window.Shiny || typeof Shiny.setInputValue !== 'function') return;
      Shiny.setInputValue('coi_overview_details', open, {priority:'event'});
    } else {
      panel.hidden = !open;
      $(panel).trigger(open ? 'shown' : 'hidden');
    }
    toggle.setAttribute('aria-expanded', String(open));
    var label = (open ? 'Hide' : 'Show') + ' measurements and sources';
    if (inlineMeasurements) toggle.setAttribute('aria-label', label);
    else toggle.textContent = label;
    watchPrimerPanels();
  });
  // COI bulk actions operate on the same checkboxes as individual clicks.
  // A delayed server response must never undo a newer manual change.
  $(document).on('shiny:inputchanged', function(event) {
    if ((event.name !== 'select_all' && event.name !== 'clear_all') || !event.value) return;
    if (document.getElementById('map_marker')?.value !== 'COI') return;
    var group = document.getElementById('pair_select');
    if (!group) return;
    event.preventDefault();
    var checked = event.name === 'select_all';
    var changed = false;
    group.querySelectorAll('input[type=checkbox]').forEach(function(box) {
      if (box.checked !== checked) {
        box.checked = checked;
        changed = true;
      }
    });
    if (changed) $(group).trigger('change');
  });
  $(function() {
    // Update labels in place so row numbering cannot change the selection,
    // keyboard focus or scroll position of a user who is still picking rows.
    Shiny.addCustomMessageHandler('primer-map-labels', function(message) {
      var element = document.getElementById(message.id);
      if (!element || !message.labels) return;
      var control = element.selectize;
      if (control) {
        Object.keys(message.labels).forEach(function(value) {
          var option = control.options[value];
          if (option && option.label !== message.labels[value])
            control.updateOption(value, Object.assign({}, option, {label:message.labels[value]}));
        });
        return;
      }
      element.querySelectorAll('input[type=checkbox]').forEach(function(box) {
        var label = box.nextElementSibling;
        var text = message.labels[box.value];
        if (label && typeof text === 'string' && label.textContent !== text) label.textContent = text;
      });
    });
    Shiny.addCustomMessageHandler('primer-map-shortcut', function(target) {
      showMarkerOverview(target.marker, target.group, true);
    });
    Shiny.addCustomMessageHandler('primer-investigation-stage', function(stage) {
      showInvestigationStage(stage, true);
    });
    var inspector = document.getElementById('primer-evidence-inspector');
    if (inspector) {
      Shiny.addCustomMessageHandler('primer-overview-inspect', function(message) {
        showInvestigationStage('evidence', true);
        inspector.open = true;
        inspector.querySelector('summary').focus();
      });
      inspector.addEventListener('toggle', function() {
        if (inspector.open) Shiny.setInputValue('primer_overview_inspector_open', {nonce:Date.now()}, {priority:'event'});
      });
    }
    var marker = document.getElementById('map_marker');
    var group = document.getElementById('map_organism');
    if (marker && group) showMarkerOverview(marker.value, group.value);
    var published = document.getElementById('legacy-primer-workspace');
    if (!published) return;
    function reportPublishedVisibility() {
      if (window.Shiny && typeof Shiny.setInputValue === 'function') {
        Shiny.setInputValue('primer_published_open', published.open);
      }
    }
    published.addEventListener('toggle', reportPublishedVisibility);
    $(document).on('shiny:connected', reportPublishedVisibility);
  });
  $(document).on('shiny:inputchanged', function(event) {
    var marker = document.getElementById('map_marker');
    var group = document.getElementById('map_organism');
    if (!marker || !group) return;
    if (event.name === 'map_marker') showMarkerOverview(event.value, group.value);
    if (event.name === 'map_organism') showMarkerOverview(marker.value, event.value);
  });
  var primerTooltip = null;
  var pinnedPrimerTooltipTarget = null;

  function ensurePrimerTooltip() {
    if (primerTooltip && primerTooltip.isConnected) return primerTooltip;
    primerTooltip = document.createElement('div');
    primerTooltip.className = 'primer-hover-tooltip';
    primerTooltip.setAttribute('role', 'tooltip');
    primerTooltip.setAttribute('aria-hidden', 'true');
    document.body.appendChild(primerTooltip);
    return primerTooltip;
  }

  function placePrimerTooltip(target) {
    if (!target.isConnected) return;
    var tooltip = ensurePrimerTooltip();
    var targetRect = target.getBoundingClientRect();
    var tooltipRect = tooltip.getBoundingClientRect();
    var gap = 14;
    var left = targetRect.right + gap;
    if (left + tooltipRect.width > window.innerWidth - 12) {
      left = targetRect.left - tooltipRect.width - gap;
    }
    left = Math.max(12, Math.min(left, window.innerWidth - tooltipRect.width - 12));
    var top = targetRect.top + (targetRect.height - tooltipRect.height) / 2;
    top = Math.max(12, Math.min(top, window.innerHeight - tooltipRect.height - 12));
    tooltip.style.left = left + 'px';
    tooltip.style.top = top + 'px';
  }

  function showPrimerTooltip(target, pinned) {
    var message = target && target.getAttribute('data-tooltip');
    if (!message) return;
    var tooltip = ensurePrimerTooltip();
    var row = target.closest('.primer-overview-row[data-pair-input=guided_coi_pair_click]');
    // The row number retains the full hover detail. Keep the drawing visible
    // when moving across the bars and labels.
    var compact = !!row && target !== row.querySelector('circle') && target !== row.querySelector('text');
    tooltip.classList.toggle('compare-preview', !!row);
    tooltip.classList.toggle('picked', !!row && row.getAttribute('aria-pressed') === 'true');
    tooltip.classList.toggle('compact-preview', compact);
    tooltip.textContent = compact ? message.split(String.fromCharCode(10))[0] : message;
    tooltip.classList.add('visible');
    tooltip.classList.toggle('pinned', !!pinned);
    tooltip.classList.toggle('inspector-preview', !!target.closest('.primer-overview-row[data-pair-input]'));
    tooltip.setAttribute('aria-hidden', 'false');
    window.requestAnimationFrame(function() {
      placePrimerTooltip(target);
    });
  }

  function hidePrimerTooltip() {
    if (!primerTooltip) return;
    primerTooltip.classList.remove('visible', 'pinned');
    primerTooltip.setAttribute('aria-hidden', 'true');
    pinnedPrimerTooltipTarget = null;
  }

  document.addEventListener('mouseover', function(event) {
    var target = event.target.closest(
      '.primer-tooltip-target[data-tooltip]'
    );
    if (!target || pinnedPrimerTooltipTarget) return;
    showPrimerTooltip(target, false);
  });

  document.addEventListener('mousemove', function(event) {
    var target = event.target.closest(
      '.primer-tooltip-target[data-tooltip]'
    );
    if (!target || pinnedPrimerTooltipTarget) return;
    placePrimerTooltip(target);
  });

  document.addEventListener('mouseout', function(event) {
    var target = event.target.closest(
      '.primer-tooltip-target[data-tooltip]'
    );
    if (!target || pinnedPrimerTooltipTarget) return;
    if (event.relatedTarget && target.contains(event.relatedTarget)) return;
    hidePrimerTooltip();
  });

  document.addEventListener('focusin', function(event) {
    var target = event.target.closest(
      '.primer-tooltip-target[data-tooltip]'
    );
    if (target && !pinnedPrimerTooltipTarget) {
      showPrimerTooltip(target, false);
    }
  });

  document.addEventListener('focusout', function(event) {
    if (!pinnedPrimerTooltipTarget &&
        event.target.closest('.primer-tooltip-target[data-tooltip]')) {
      hidePrimerTooltip();
    }
  });

  document.addEventListener('click', function(event) {
    var target = event.target.closest(
      '.primer-tooltip-target[data-tooltip]'
    );
    if (target && target.closest('.primer-overview-row[data-pair-input]')) {
      hidePrimerTooltip();
      return;
    }
    if (target) {
      if (pinnedPrimerTooltipTarget === target) {
        hidePrimerTooltip();
      } else {
        pinnedPrimerTooltipTarget = target;
        showPrimerTooltip(target, true);
      }
    } else if (pinnedPrimerTooltipTarget) {
      hidePrimerTooltip();
    }
  });

  document.addEventListener('keydown', function(event) {
    var target = event.target.closest(
      '.primer-tooltip-target[data-tooltip]'
    );
    if (event.target.closest('.primer-overview-row[data-pair-input]') &&
        (event.key === 'Enter' || event.key === ' ')) {
      hidePrimerTooltip();
      return;
    }
    if (event.key === 'Escape') {
      hidePrimerTooltip();
    } else if (target && (event.key === 'Enter' || event.key === ' ')) {
      event.preventDefault();
      if (pinnedPrimerTooltipTarget === target) {
        hidePrimerTooltip();
      } else {
        pinnedPrimerTooltipTarget = target;
        showPrimerTooltip(target, true);
      }
    }
  });

  function holdDeepDetailUntilIdle() {
    document.body.classList.add('detail-switching');
    var sawBusy = false;
    var fallback = null;

    function release() {
      document.removeEventListener('shiny:busy', onBusy);
      document.removeEventListener('shiny:idle', onIdle);
      if (fallback) window.clearTimeout(fallback);
      window.setTimeout(function() {
        document.body.classList.remove('detail-switching');
      }, 80);
    }
    function onBusy() {
      sawBusy = true;
    }
    function onIdle() {
      if (sawBusy) release();
    }

    document.addEventListener('shiny:busy', onBusy);
    document.addEventListener('shiny:idle', onIdle);
    fallback = window.setTimeout(release, 2500);
  }

  function wireHeatmapScrollers() {
    document.querySelectorAll('.heatmap-scroll-shell').forEach(function(shell) {
      var top = shell.querySelector('.heatmap-scroll-top');
      var spacer = shell.querySelector('.heatmap-scroll-top-inner');
      var body = shell.querySelector('.heatmap-scroll-body');
      var grid = shell.querySelector('.heatmap');
      if (!top || !spacer || !body || !grid) return;

      function sizeSpacer() {
        spacer.style.width = grid.scrollWidth + 'px';
        top.hidden = grid.scrollWidth <= body.clientWidth;
        top.scrollLeft = body.scrollLeft;
      }
      sizeSpacer();

      if (shell.dataset.scrollWired === 'true') return;
      shell.dataset.scrollWired = 'true';
      var syncing = false;
      top.addEventListener('scroll', function() {
        if (syncing) return;
        syncing = true;
        body.scrollLeft = top.scrollLeft;
        syncing = false;
      });
      body.addEventListener('scroll', function() {
        if (syncing) return;
        syncing = true;
        top.scrollLeft = body.scrollLeft;
        syncing = false;
      });
      if (window.ResizeObserver) {
        var observer = new ResizeObserver(sizeSpacer);
        observer.observe(grid);
        observer.observe(body);
      }
    });
  }

  function focusCoiFitTarget(id) {
    var target = document.getElementById(id);
    if (!target || !target.getClientRects().length) return;
    var focus = target;
    if (target.matches('details')) {
      target.open = true;
      focus = target.querySelector('summary');
    }
    focus.focus({preventScroll:true});
    target.scrollIntoView({block:'start'});
  }

  $(function() {
    Shiny.addCustomMessageHandler('atlas-coi-fit-focus', function(message) {
      window.requestAnimationFrame(function() { focusCoiFitTarget(message.id); });
    });
  });

  document.addEventListener('click', function(event) {
    var fitLink = event.target.closest('#main_nav a[data-value=fit]');
    if (fitLink) {
      var toggle = fitLink.closest('.navbar').querySelector('[data-bs-toggle=collapse][aria-expanded=true]');
      if (toggle && toggle.getClientRects().length) toggle.click();
    }
    if (event.target.closest('#order_add_pair')) {
      // A touch on an existing chip selects the chip. Provide a stable
      // target that opens the choices even if the chips fill the field.
      var control = document.getElementById('order_pair_select').selectize;
      if (control) {
        control.focus();
        control.open();
      }
      return;
    }
    if (event.target.closest('#coi-open-families')) {
      focusCoiFitTarget('coi-family-inspector');
      return;
    }
    var cell = event.target.closest('.heat-cell[data-order][data-pair]');
    if (!cell || !window.Shiny) return;
    holdDeepDetailUntilIdle();
    Shiny.setInputValue('heatmap_cell_click', {
      order: cell.dataset.order,
      pair: cell.dataset.pair,
      reference: cell.closest('.heatmap-scroll-shell').dataset.reference
    }, {priority:'event'});
  });

  document.addEventListener('keydown', function(event) {
    if (!event.target.matches('#claimed_taxon_table tbody tr[tabindex]') ||
        (event.key !== 'Enter' && event.key !== ' ') || event.repeat) return;
    event.preventDefault();
    // DT selects the row on mousedown and the evidence panel scrolls on click.
    event.target.dispatchEvent(new MouseEvent('mousedown', {bubbles:true}));
    event.target.click();
  });

  document.addEventListener('change', function(event) {
    if (event.target && event.target.matches(
      '#detail_order, #detail_pair, #detail_example'
    )) {
      holdDeepDetailUntilIdle();
    }
  });

  document.addEventListener('click', function(event) {
    var row = event.target.closest(
      '.sequence-source-table table.dataTable tbody tr'
    );
    if (!row || row.querySelector('.dataTables_empty')) return;
    var card = row.closest('.deep-detail-card');
    window.setTimeout(function() {
      var panel = card && card.querySelector('.sequence-evidence-panel');
      if (panel) panel.scrollIntoView({behavior:'smooth', block:'start'});
    }, 650);
  });

  document.addEventListener('click', function(event) {
    var button = event.target.closest('.pair-list-show[data-pair]');
    if (!button || !window.Shiny) return;
    event.preventDefault();
    Shiny.setInputValue('pair_list_show', {
      pair: button.dataset.pair,
      nonce: Date.now()
    }, {priority: 'event'});
  });

  document.addEventListener('shiny:connected', wireHeatmapScrollers);
  document.addEventListener('shown.bs.tab', function(event) {
    if (event.target && event.target.closest('#main_nav')) window.scrollTo({top:0, behavior:'auto'});
  });
  document.addEventListener('shiny:value', function() {
    window.requestAnimationFrame(wireHeatmapScrollers);
  });
  new MutationObserver(function() {
    window.requestAnimationFrame(wireHeatmapScrollers);
  }).observe(document.documentElement, {childList:true, subtree:true});

  if (window.Shiny) {
    Shiny.addCustomMessageHandler('click_action_button', function(message) {
      var button = document.getElementById(message.id);
      if (button) window.setTimeout(function() { button.click(); }, 100);
    });
  } else {
    document.addEventListener('shiny:connected', function() {
      Shiny.addCustomMessageHandler('click_action_button', function(message) {
        var button = document.getElementById(message.id);
        if (button) window.setTimeout(function() { button.click(); }, 100);
      });
    }, {once:true});
  }
})();
"

institution_banner <- div(
  class = "institution-banner",
  div(
    class = "banner-home",
    tags$img(
      src = atlas_asset_url("evolab-berkeley.png"),
      alt = "EvoLab UC Berkeley"
    ),
    div(
      strong("EvoLab · UC Berkeley"),
      span("Open-source multi-marker primer decision support")
    )
  ),
  div(
    class = "banner-support",
    span(class = "banner-support-label", "Research home & support"),
    tags$img(
      class = "banner-logo fulbright",
      src = atlas_asset_url("fulbright.png"),
      alt = "Fulbright"
    ),
    tags$img(
      class = "banner-logo walter",
      src = atlas_asset_url("walter-benjamin-dfg.png"),
      alt = "DFG Walter Benjamin Programme"
    ),
    tags$img(
      class = "banner-logo berkeley",
      src = atlas_asset_url("uc-berkeley.png"),
      alt = "University of California, Berkeley"
    )
  )
)

hero <- div(
  class = "hero",
  div(class = "eyebrow", "Multi-marker primer decision support"),
  h1("Find primers for your question."),
  p(
    "Choose an organism group and a marker. Explore the regions, mix primers, ",
    "and inspect the sequences behind each result."
  )
)

workspace_heading <- function(title, description) {
  div(class = "workspace-heading", h1(title), p(description))
}

# Geographical comparisons require origins from the same reference. A
# published overview alone cannot support filtering its scores by country.
region_has_scored_origins <- function(reference) {
  identical(reference$alignment_mode, "full") && is.data.frame(reference$geography) &&
    any(!is.na(reference$geography$country_or_territory))
}
region_sources <- function(reference) {
  inventory <- if (!is.null(origin_review)) c("Specimen origins · Nov 2026" = "INVENTORY")
  pairs <- c("BeePrime · study" = "BEEPRIME")
  if (region_has_scored_origins(reference)) {
    ids <- pair_meta$pair_id[pair_meta$marker_id == "COI"]
    artifacts <- names(reference$state$manifest$artifacts)
    available <- ids[paste0("full_order_", tolower(ids)) %in% artifacts]
    if (length(available)) {
      pairs <- setNames(available, pair_meta$pair_label[match(available, pair_meta$pair_id)])
      if (!"BEEPRIME" %in% available) pairs <- c(pairs, "BeePrime · study" = "BEEPRIME")
      if ("ANML" %in% available) return(c(pairs[pairs == "ANML"], inventory, pairs[pairs != "ANML"]))
      return(c(pairs, inventory))
    }
  }
  c(inventory, pairs)
}
region_ranks <- function(inventory) {
  c("Target group" = "order", "Family" = "family",
    if (!inventory) c("Subfamily" = "subfamily", "Genus" = "genus", "Species" = "species"))
}
initial_region_sources <- region_sources(coi_reference_panel)

ui <- page_navbar(
  id = "main_nav",
  selected = "find",
  title = "Primer Atlas",
  navbar_options = navbar_options(collapsible = TRUE),
  theme = atlas_theme,
  header = tagList(
    tags$style(HTML(app_css)),
    tags$script(HTML(app_js)),
    tags$link(rel = "stylesheet", href = paste0(atlas_asset_url("atlas-workspace.css"),
      "?v=", tools::md5sum("www/atlas-workspace.css")))
  ),
  nav_panel(
    "Primer map", value = "find",
    div(
      class = "container-fluid primer-map-page",
      h1(class="visually-hidden","Primer map"),
      tags$details(id="atlas-questions",
        tags$summary("What would you like to investigate?"),
        div(class="question-grid",
          actionButton("question_fit", tagList(strong("Which groups have mismatches?"), span("COI heatmap by order and assay"))),
          tags$button(id="question_custom", type="button", `aria-controls`="custom-entry",
            strong("Can I check my own primer pair?"), span("Review COI or fungal ITS evidence")),
          if (!is.null(gap_review)) actionButton("question_gaps", tagList(strong("Which families are missing?"), span("Check records, origins and candidates"))),
          actionButton("question_regions", tagList(strong("Which lineages occur in each region?"), span("Compare reported COI specimen origins"))),
          if (!is.null(origin_review)) actionButton("question_origins", tagList(strong("Where were specimens collected?"), span("November COI specimen map and source coverage"))),
          if (!is.null(origin_review)) actionButton("question_aquatic", tagList(strong("Which aquatic families overlap?"), span("Compare habitats and regional gaps"))),
          actionButton("question_pilot", tagList(strong("What did the pilot find?"), span("Madagascar and Finland · fixed studies"))),
          actionButton("question_search", tagList(strong("Where is this primer used?"), span("Find a primer by name or sequence"))),
          actionButton("question_pr2", tagList(strong("Which 18S primers are listed?"), span("Switch map to the PR2 catalog"))),
          actionButton("question_fungi", tagList(strong("How can I export fungal results?"), span("Switch map to Fungi, then choose Evidence"))))),
      tags$details(id="custom-entry", class="custom-panel",
        tags$summary("Add a custom primer pair"),
        div(class="custom-review-grid",
          div(
            selectInput(
              "custom_marker", "Marker for this pair",
              choices = setNames(
                marker_registry$marker_id[marker_registry$marker_id %in% c("COI", "ITS_FUNGAL")],
                marker_registry$display_name[marker_registry$marker_id %in% c("COI", "ITS_FUNGAL")]
              ), selected = "COI"
            ),
            textInput("custom_pair_name", "Pair name", value = "My primer pair"),
            textAreaInput(
              "custom_forward", "Forward primer (5′→3′)",
              value = "", rows = 2,
              placeholder = "IUPAC sequence, e.g. GCHCCHGAYATRGCHTTYCC"
            ),
            textAreaInput(
              "custom_reverse", "Reverse primer (5′→3′)",
              value = "", rows = 2,
              placeholder = "IUPAC sequence, e.g. TCDGGRTGNCCRAARAAYCA"
            ),
            conditionalPanel(
              condition = "input.custom_marker == 'COI'",
              selectInput(
                "custom_target_order",
                "Expected target group (optional)",
                choices = c("Not specified" = "__NONE__", alignment_orders),
                selected = "__NONE__"
              )
            ),
            textInput(
              "custom_expected_amplicon", "Expected amplicon + primers (optional)",
              value = "", placeholder = "e.g. 461"
            ),
            actionButton(
              "locate_custom", "Add pair to map",
              class = "btn-primary btn-sm w-100"
            ),
            checkboxInput("show_custom", "Show added custom pairs", value = TRUE)),
          div(
            uiOutput("custom_location_status", role="status"),
            uiOutput("custom_quick_receipt", class = "mb-2"),
            uiOutput("custom_pair_queue"),
            actionButton("clear_custom", "Clear custom pairs", class="btn-outline-secondary btn-sm")
          )
        )
      ),
      div(class="primer-map-toolbar",
        div(class="explore-target-toolbar",
          selectInput("map_organism","Organism group",
            choices=c("All groups"="ALL",setNames(organism_groups$group_id,organism_groups$label)),
            selected="ARTHROPODS"),
          selectInput("map_marker","Marker",choices=atlas_target_marker_choices(
            atlas_target_marker_options("ARTHROPODS",marker_registry,marker_organism_groups)),selected="COI")),
        tags$nav(id="primer-investigation-nav",class="primer-investigation-nav",`aria-label`="Investigation stages",
          div(class="primer-investigation-steps",
            tags$button(type="button",`data-investigation-stage`="overview",`aria-current`="step",
              `aria-controls`="primer-workspaces","Overview"),
            tags$button(type="button",`data-investigation-stage`="compare",`aria-controls`="primer-workspaces","Compare",
              span(class="guided-compare-count")),
            tags$button(type="button",`data-investigation-stage`="evidence",`aria-controls`="primer-workspaces","Evidence")),
          tags$button(id="primer-workflow-toggle",type="button",class="btn btn-outline-secondary btn-sm",
            "Mix primers"))),
      div(class="visually-hidden",uiOutput("guided_coi_selection",role="status")),
      div(id="primer-workspaces",`data-route`="published",`data-workflow`="published",`data-stage`="overview",
      tags$details(id="legacy-primer-workspace",class="atlas-detail explore-published-evidence",open=NA,
      tags$summary("Published assays and detailed alignments"),
      div(class = "atlas-page-tools",
          actionButton("go_coi_map", "Animal COI", class = "btn btn-outline-primary btn-sm"),
          actionButton("go_fungal_map", "Fungal rDNA", class = "btn btn-outline-primary btn-sm"),
          actionButton("go_18s", "Eukaryotic 18S", class = "btn btn-outline-primary btn-sm"),
          span(class = "tiny", "More filters are available beside the map.")),
      layout_sidebar(
        sidebar = sidebar(
          id = "primer_map_filters",
          width = 270,
          open = list(desktop = "open", mobile = "closed"),
          h4(class = "primer-filter-title", "Filters"),
          conditionalPanel(condition = "input.map_organism == 'BIRDS' && input.map_marker == '12S_MT'",
            sliderInput("bird_amplicon_range", "Amplicon + primers (bp)",
              min = 0, max = 976, value = c(0, 976), step = 1, ticks = FALSE),
            selectInput("bird_map_sort", "Order rows by",
              c("Binding site (5′→3′)" = "binding_site", "Assay name (A–Z)" = "alphabetical",
                "Amplicon length (shortest first)" = "amplicon_length"))),
          conditionalPanel(
            condition = "input.map_marker != 'ITS_FUNGAL' && !(input.map_organism == 'BIRDS' && input.map_marker == '12S_MT')",
            sliderInput(
              "amplicon_range", "Amplicon + primers (bp)",
              min = 100, max = 750, value = c(100, 750), step = 10, ticks = FALSE
            ),
            selectInput(
              "map_sort", "Order rows by",
              choices = c(
                "Binding site along marker (5′→3′)" = "binding_site",
                "Primer-pair name (A–Z)" = "alphabetical",
                "Folmer overlap (most bp first)" = "folmer_overlap",
                "Amplicon length (shortest first)" = "amplicon_length"
              ),
              selected = "folmer_overlap"
            ),
            div(class = "map-assay-actions",
              actionButton(
                "select_all", "Show all assays",
                class = "btn-primary btn-sm w-100"
              ),
              actionButton(
                "clear_all", "Hide all assays",
                class = "map-clear-btn btn-sm w-100"
              )
            ),
            uiOutput("pair_selector_ui"),
            tags$details(class = "custom-panel primer-filter-facets",
              tags$summary("Application, environment and design"),
              selectInput(
                "application_filter", "Applications",
                choices = c(
                  "DNA barcoding" = "barcoding",
                  "Bulk community" = "bulk_community",
                  "Environmental DNA" = "edna",
                  "Dietary metabarcoding" = "diet"
                ),
                multiple = TRUE
              ),
              div(class = "tiny mb-2", "Dietary use is linked to a study, predator, sample material, and amplified target. See the map details or download the catalog."),
              selectInput(
                "environment_filter", "Environments",
                choices = c("freshwater", "marine", "terrestrial", "host_associated"),
                multiple = TRUE
              ),
              selectInput(
                "intent_filter", "Design intents",
                choices = c("broad", "target_enriched", "exclusion_blocking"),
                multiple = TRUE
              )
            ),
            tags$button(id="filters-custom", type="button", class="btn btn-outline-secondary btn-sm w-100",
              `aria-controls`="custom-entry", "Add a custom primer pair"),
            uiOutput("marker_coordinate_note"),
            uiOutput("map_marker_guidance")
          )
        ),
        card(
          id = "primer-map-card", full_screen=TRUE,
          div(class="published-map-heading",
            h2(uiOutput("map_card_title",inline=TRUE)),
            tags$button(type="button",class="primer-measurements-toggle",
              `aria-expanded`="false",`aria-controls`="primer_map",
              `aria-label`="Show measurements and sources","Measurements & sources")),
          uiOutput("primer_overview_controls"),
          conditionalPanel(condition="input.map_marker == 'ITS_FUNGAL'",
            div(class="fungal-overview-pane",fungalPrimerAtlasNavigatorUI())),
          conditionalPanel(condition="input.map_marker != 'COI' && !(input.map_organism == 'BIRDS' && input.map_marker == '12S_MT')",
            tags$details(class="explore-options overview-map-filters",
              tags$summary("Product filters"),
              div(class="explore-options-body",
                conditionalPanel(condition="input.map_marker == 'ITS_FUNGAL'",
                  div(class="fungal-builder-filterbar",
                    numericInput("fungal_builder_min_bp","Minimum product bp",100,min=100,step=25),
                    numericInput("fungal_builder_max_bp","Maximum product bp",3500,min=100,step=25))),
                div(class="atlas-segmented",
                  radioButtons("primer_overview_platform", "Sequencing platform",
                    c("All platforms"="ALL", "Illumina"="ILLUMINA", "PacBio"="PACBIO", "Nanopore"="NANOPORE"),
                    "ALL", inline=TRUE)),
                conditionalPanel(condition="input.map_marker == 'ITS_FUNGAL'",
                  selectInput("fungal_builder_evidence","Publication evidence",
                    c("All combinations"="ALL","Documented pairs only"="DOCUMENTED","Both primers have cited papers"="PUBLISHED"),"ALL"))))),
          div(class="published-map-layout",
            conditionalPanel(condition="input.map_marker == 'COI' || (input.map_organism == 'BIRDS' && input.map_marker == '12S_MT')",
              div(class="coi-map-instructions",
                p(class="atlas-context-line","Select a row to add it to Compare. Select it again to remove it."),
                div(class="map-legend",
                  span(span(class="legend-line legend-forward"),"Forward"),
                  span(span(class="legend-line legend-informative"),"Between primers"),
                  span(span(class="legend-line legend-reverse"),"Reverse")))),
            uiOutput("primer_overview_context"),
            tags$script(src=atlas_asset_url("primer-direct-exports.js")),
            uiOutput("primer_map"),
            uiOutput("primer_overview_paging")),
          conditionalPanel(condition="input.map_marker == 'ITS_FUNGAL'",fungalCombinationBuilderUI()),
          conditionalPanel(condition="input.map_marker != 'ITS_FUNGAL' && !(input.map_organism == 'BIRDS' && input.map_marker == '12S_MT')",
            uiOutput("combination_browser_ui"))))),
      div(id="explore-candidate-workspace",
        conditionalPanel(condition="input.map_marker == 'ITS_FUNGAL'",
          div(class="fungal-mixer-detail",primerDetailUI("explore"))),
        primerExploreUI("explore",fit_ui=animalFitUI("animal_fit",compact=TRUE),guided=TRUE)),
      tags$section(class="atlas-workspace atlas-panel",`data-coi-stage`="compare",
        h2("Compare published assays"),primerGuidedCoiUI("guided_coi","compare")),
      tags$section(class="atlas-workspace atlas-panel",`data-coi-stage`="evidence",
        h2("Published assay evidence"),primerGuidedCoiUI("guided_coi","evidence")),
      div(id="map-evidence-workspace",
        conditionalPanel(condition="!(input.map_organism == 'BIRDS' && input.map_marker == '12S_MT')",
          tags$details(id="primer-evidence-inspector",class="atlas-detail",
            tags$summary("Inspect evidence and alignments"),
            uiOutput("primer_overview_inspector_controls"),
            conditionalPanel(condition="input.map_marker == 'ITS_FUNGAL'",
              fungalPublicationUI(),
              uiOutput("fungal_builder_oligo_evidence"),
              uiOutput("fungal_atlas_alignment-controls"),
              actionButton("fungal_builder_open_fit","Open taxonomic fit",class="btn-primary btn-sm"),
              uiOutput("primer_overview_evidence_status"),
              conditionalPanel(condition="output.primer_overview_broad_available",uniteReferenceUI("unite_explorer",initial_mode="primers")),
              conditionalPanel(condition="output.primer_overview_historical_pair",
                tags$details(class="atlas-detail",tags$summary("Mapped-template details and historical versions"),fungalExplorerUI("fungal")))),
            conditionalPanel(condition="input.map_marker != 'ITS_FUNGAL'",
              conditionalPanel(condition="input.map_marker == 'COI'",
                uiOutput("overview_metrics"),
                actionButton("overview_open_fit","Check taxonomic fit",class="btn-primary")),
              conditionalPanel(condition="input.map_marker != 'COI'",uiOutput("other_overview_metrics")),
              uiOutput("its_map_catalog_ui"),
              uiOutput("custom_diagnostic_selector"), uiOutput("custom_receipt_button"),
              uiOutput("custom_location_detail"))))))

    )
  ),
  nav_panel(
    "Reference library", value = "taxa",
    div(
      class = "container-fluid",
      workspace_heading("Inspect taxa and sequences", "Follow a result to its reference records, taxonomy, and source evidence."),
      div(class = "atlas-page-tools",
          actionButton("go_coi_library", "Animal COI", class = "btn-outline-primary btn-sm"),
          actionButton("go_fungal_library", "Fungal rDNA", class = "btn-outline-primary btn-sm")),
      tags$details(class = "atlas-detail", tags$summary("What the reference library supports"), div(
        class = "callout",
        strong("Reference evidence, not regional amplification probability. "),
        "Geography frequently proxies taxonomy and sampling bias. Every geographic view reports located/all eligible sequences, missing locations, and taxonomic composition."
      )),
      br(),
      layout_sidebar(
        sidebar = sidebar(
          width = 330,
          open = list(desktop = "open", mobile = "closed"),
          h4("Filter evidence"),
          div(
            class = "organism-picker",
            radioButtons(
              "lineage_organism", "Organism group",
              choices = organism_group_choices,
              selected = "ALL", inline = TRUE
            )
          ),
          uiOutput("lineage_marker_guidance"),
          selectInput(
            "lineage_marker", "Marker",
            choices = setNames(
              marker_registry$marker_id[marker_registry$status %in% c("active", "pilot")],
              marker_registry$display_name[marker_registry$status %in% c("active", "pilot")]
            ), selected = "COI"
          ),
          conditionalPanel(condition = "input.lineage_marker == 'ITS_FUNGAL'",
              p(class = "atlas-context-line", "The fungal library shows the full frozen panel selected in Taxonomic fit.")),
          conditionalPanel(condition = "input.lineage_marker != 'ITS_FUNGAL'",
          selectizeInput("lineage_pair", "Primer pair", choices = NULL),
          conditionalPanel(
            condition = "input.lineage_marker == 'COI' && input.lineage_pair == 'BEEPRIME'",
            radioButtons("lineage_reference_mode", "Reference alignment",
                         choices = beeprime_reference_choices, selected = "publication")
          ),
          uiOutput("lineage_reference_status"),
          selectizeInput("lineage_target", "Target group", choices = "All", selected = "All"),
          selectizeInput("lineage_country", "Reference country / territory", choices = "All", selected = "All"),
          selectizeInput("lineage_locality", "Reference locality", choices = "All", selected = "All"),
          uiOutput("lineage_denominator"),
          tags$a(
            id = "propose_primer_link", class = "btn btn-primary btn-sm w-100",
            href = "https://github.com/sven9r/primer-atlas/issues/new?template=propose-primer.yml",
            target = "_blank", "Propose this primer"
          ))
        ),
        conditionalPanel(condition = "input.lineage_marker == 'ITS_FUNGAL'",
          div(class = "atlas-segmented atlas-fungal-collection",
              radioButtons("fungal_library_source", "Reference collection",
                  c("Broad ITS · UNITE" = "UNITE", "Long rDNA · NCBI" = "NCBI"), "UNITE", inline = TRUE)),
          conditionalPanel(condition = "input.fungal_library_source == 'UNITE'", uniteReferenceUI("unite_library", initial_mode = "coverage")),
          conditionalPanel(condition = "input.fungal_library_source == 'NCBI'", div(class = "atlas-panel", uiOutput("fungal_library_context"),
              div(class = "atlas-card-actions",
                  actionButton("go_fungal_fit_library", "Check this panel's taxonomic fit →", class = "btn-outline-primary btn-sm"),
                  downloadButton("download_fungal_library", "Reference metadata (CSV)", class = "btn-outline-secondary btn-sm")),
              DTOutput("fungal_library_records")))),
        conditionalPanel(condition = "input.lineage_marker != 'ITS_FUNGAL'", navset_card_tab(
          id = "lineage_tabs",
          nav_panel("Overview", uiOutput("lineage_overview")),
          nav_panel("Families", DTOutput("lineage_families")),
          nav_panel("Subfamilies", uiOutput("lineage_subfamilies_ui")),
          nav_panel("Genera", uiOutput("lineage_genera_ui")),
          nav_panel("Sequences", uiOutput("lineage_sequence_note"), DTOutput("lineage_sequences")),
          nav_panel("Sources and downloads", uiOutput("lineage_sources"))
        ))
      )
    )
  ),
  nav_panel(
    "Taxonomic fit", value = "fit",
    div(
      class = "container-fluid",
      workspace_heading("Taxonomic fit", "Compare primer fit across published COI and fungal reference collections."),
      div(class = "atlas-segmented atlas-fit-marker",
          radioButtons("fit_marker", "Marker", c("Animal COI" = "COI", "Fungal rDNA" = "ITS_FUNGAL"), "COI", inline = TRUE)),
      conditionalPanel(condition = "input.fit_marker == 'ITS_FUNGAL'",
          div(class = "atlas-segmented atlas-fungal-collection",
              radioButtons("fungal_fit_source", "Reference collection",
                  c("Broad ITS · UNITE" = "UNITE", "Long rDNA · NCBI" = "NCBI"), "UNITE", inline = TRUE)),
          conditionalPanel(condition = "input.fungal_fit_source == 'UNITE'", uniteReferenceUI("unite_fit", initial_mode = "primers")),
          conditionalPanel(condition = "input.fungal_fit_source == 'NCBI'", fungalFitUI("fungal_fit"))),
      conditionalPanel(condition = "input.fit_marker == 'COI'",
      card(
        fill = FALSE,
        class = "order-heatmap-card",
        card_header(h2(id = "coi-mismatch-overview", class = "h5 mb-0", tabindex = "-1", "COI mismatch overview")),
        p(class = "atlas-context-line mb-0",
          "Select an order and primer pair to inspect its mismatch and family evidence."),
        uiOutput("coi_fit_reference_status"),
        tags$details(class = "coi-fit-disclosure",
          tags$summary("How to read the heatmap"),
          div(
          class = "heatmap-reading-guide",
          div(
            h5("How to read each cell"),
            p(
              strong("Large number — raw median PrimerMiner pair penalty. "),
              "It is calculated only among templates for which both binding sites ",
              "are scorable. Zero means no scored mismatch in the median template; ",
              "larger values indicate a poorer sequence fit in this model."
            ),
            p(
              strong("Percentage — binding-site availability. "),
              "This is the fraction of reference templates containing scorable ",
              "sequence at both primer windows. It is not taxon coverage and does ",
              "not report amplification success."
            ),
            p(
              strong("Colour — relative within the primers currently shown. "),
              "The scale is log-transformed and capped at the displayed 95th ",
              "percentile, so colours can change when the primer selection changes."
            ),
            div(
              class = "heatmap-legend-grid",
              div(
                class = "heatmap-legend-item",
                span(class = "heatmap-swatch low"),
                span("Lower displayed penalty")
              ),
              div(
                class = "heatmap-legend-item",
                span(class = "heatmap-swatch mid"),
                span("Intermediate")
              ),
              div(
                class = "heatmap-legend-item",
                span(class = "heatmap-swatch high"),
                span("Higher displayed penalty")
              ),
              div(
                class = "heatmap-legend-item",
                span(class = "heatmap-swatch missing"),
                span("No scorable pair")
              )
            )
          ),
          div(
            class = "investigation-tip",
            h5("How to investigate a warning"),
            tags$ol(
              tags$li("Hover for p90, denominator, and terminal-3′ mismatch information."),
              tags$li("Select a cell to open its order and primer pair."),
              tags$li(
                "Switch the template example between median, p90, worst, and most incomplete ",
                "to inspect individual mismatch components."
              ),
              tags$li(
                "Open family evidence from the comparison. Where accession-level evidence is available, ",
                "select a family row to see the scored records and binding sequences."
              )
            )
          )
        )),
        div(class = "coi-fit-controls",
          selectizeInput(
            "order_pair_select",
            "Primer pairs shown",
            choices = coi_fit_pair_choices,
            selected = intersect(coi_fit_default_pairs, coi_fit_pair_choices),
            multiple = TRUE,
            width = "100%",
            options = list(
              plugins = list("remove_button"),
              placeholder = "Select one or more primer pairs"
            )
          ),
          div(class = "d-flex flex-wrap gap-2",
            tags$button(id = "order_add_pair", type = "button", class = "btn btn-sm btn-primary",
              `aria-controls` = "order_pair_select", "Add pair"),
            actionButton("order_select_all", "Select all", class = "btn-sm btn-success"),
            actionButton("order_clear", "Clear", class = "btn-sm btn-outline-success map-clear-btn"))
        ),
        uiOutput("order_matrix")
      ),
      br(),
      tags$details(id = "coi-order-inspector", class = "atlas-detail atlas-coi-inspector",
        tags$summary("Order and primer comparison"),
        layout_columns(
        col_widths = c(12, 12),
        fill = FALSE,
        fillable = FALSE,
        class = "order-detail-layout",
        card(
          fill = FALSE,
          class = "order-detail-card order-inspector-card",
          div(
            class = "order-inspector-controls",
            selectInput(
              "detail_order", "Order / study group",
              choices = if (nrow(order_scores)) {
                sort(unique(c(order_scores$order, "Acari", "Collembola")))
              } else {
                "No data"
              }
            ),
            selectInput(
              "detail_pair", "Primer pair",
              choices = coi_fit_pair_choices,
              selected = "MCO"
            ),
            selectInput(
              "detail_example", "Template example",
              choices = c(
                "Median scorable template" = "median",
                "90th-percentile scorable template" = "p90",
                "Highest-penalty scorable template" = "worst",
                "Most incomplete template" = "missing"
              ),
              selected = "p90"
            )
          ),
          div(
            class = "order-inspector-actions",
            tags$button(id = "coi-open-families", type = "button", class = "btn btn-primary btn-sm",
              `aria-controls` = "coi-family-inspector", "Inspect families and accessions"),
            downloadButton(
              "download_detail",
              "Download raw detail",
              class = "btn-sm"
            ),
            actionButton(
              "open_lineage", "Inspect taxa and sequences",
              class = "btn-sm btn-outline-success"
            ),
            tags$a(href = "#coi-mismatch-overview", class = "small", "Back to mismatch overview")
          )
        ),
        card(
          fill = FALSE,
          class = "order-detail-card",
          card_header("PrimerMiner component trace"),
          div(
            class = "comparison-trace-shell",
            uiOutput("mismatch_detail")
          )
        )
      )),
      br(),
      tags$details(id = "coi-family-inspector", class = "atlas-detail",
        tags$summary("Family and accession evidence"),
        uiOutput("coi_family_context"),
        conditionalPanel(
        condition = "input.detail_order == 'Hymenoptera' && input.detail_pair == 'BEEPRIME'",
        card(
          fill = FALSE,
          class = "deep-detail-card",
          card_header("BeePrime study validation"),
          radioButtons("beeprime_reference_mode", "Reference alignment",
                       choices = beeprime_reference_choices, selected = "publication"),
          uiOutput("beeprime_reference_status"),
          uiOutput("beeprime_deep_metrics"),
          uiOutput("beeprime_interpretation"),
          uiOutput("beeprime_empirical_summary"),

          div(
            class = "deep-dive-controls",
            selectInput(
              "beeprime_taxon_scope",
              "Taxonomic view",
              choices = c(
                "Bee genera" = "bee_genus",
                "Bee subfamilies" = "bee_subfamily",
                "Bee families" = "bee_family",
                "All Hymenoptera families" = "hymenoptera_family",
                "Broad Hymenoptera lineages" = "hymenoptera_lineage"
              ),
              selected = "bee_genus"
            ),
            selectInput(
              "beeprime_taxon_sort",
              "Sort rows",
              choices = c(
                "Highest median penalty first" = "penalty",
                "Largest reference sample first" = "sample",
                "Taxon A–Z" = "taxon"
              ),
              selected = "penalty"
            )
          ),
          downloadButton(
            "download_beeprime_taxa",
            "Download selected taxon table",
            class = "btn-sm"
          ),
          br(), br(),
          p(
            class = "tiny mb-2",
            "Search globally, filter individual columns, or sort by any header. ",
            "Click one row to open its exact organisms, accessions, and primer-binding ",
            "sequences below."
          ),
          div(
            class = "sequence-source-table",
            DTOutput("beeprime_taxon_table", fill = FALSE)
          ),
          div(
            class = "sequence-evidence-panel beeprime-sequence-panel",
            h5("Exact sequence evidence behind the selected BeePrime row"),
            uiOutput("beeprime_sequence_intro"),
            uiOutput("beeprime_sequence_downloads"),
            DTOutput("beeprime_sequence_table", fill = FALSE)
          ),
          br(),
          div(
            class = "callout",
            strong("Interpretation boundary"),
            p(
              "Lower PrimerMiner penalties indicate a closer sequence fit. They are ",
              "not PCR probabilities and have no universal failure threshold."
            ),
            p(
              class = "mb-0",
              "Subfamily and tribe labels come from NCBI taxonomy for the mapped bee ",
              "centroids; missing ranks remain unresolved. “Broad lineages” are ",
              "taxonomic groupings, not ecological guild assignments."
            )
          )
        )
      ),
      br(),
      conditionalPanel(
        condition = "input.detail_pair && input.detail_pair != 'BEEPRIME'",
        card(
          fill = FALSE,
          class = "deep-detail-card",
          card_header("Expanded taxonomic drill-down · exact sequence evidence"),
          uiOutput("claimed_primer_metrics"),
          uiOutput("claimed_primer_interpretation"),
          uiOutput("claimed_phylogeny_group_table"),
          uiOutput("claimed_reference_intro"),
          uiOutput("claimed_family_cohort"),
          div(
            class = "deep-dive-controls",
            selectInput(
              "claimed_taxon_rank",
              "Resolution within selected order",
              choices = c(
                "Families" = "family",
                "Genera" = "genus",
                "Subfamilies where available" = "subfamily"
              ),
              selected = "family"
            ),
            selectInput(
              "claimed_taxon_sort",
              "Sort rows",
              choices = c(
                "Highest median penalty first" = "penalty",
                "Lowest site coverage first" = "coverage",
                "Largest reference sample first" = "sample",
                "Taxon A–Z" = "taxon"
              ),
              selected = "penalty"
            )
          ),
          downloadButton(
            "download_claimed_taxa",
            "Download selected taxon table",
            class = "btn-sm"
          ),
          br(), br(),
          uiOutput("claimed_taxon_notice"),
          div(
            class = "sequence-source-table",
            DTOutput("claimed_taxon_table", fill = FALSE)
          ),
          coiReferenceFamilyInventoryUI("coi_family_inventory"),
          div(
            class = "sequence-evidence-panel claimed-sequence-panel",
            h5("Exact sequence evidence behind the selected row"),
            uiOutput("claimed_sequence_intro"),
            uiOutput("claimed_sequence_downloads"),
            DTOutput("claimed_sequence_table", fill = FALSE)
          ),
          br(),
          layout_columns(
            col_widths = c(7, 5),
            uiOutput("claimed_primer_sources"),
            div(
              class = "callout",
              strong("Interpretation boundary"),
              p(
                "Sparse site availability and mismatch penalty are independent ",
                "problems. Both denominators remain visible at every rank."
              ),
              p(
                class = "mb-0",
                "A published target claim is treated as a hypothesis. Hybrid primer ",
                "combinations do not inherit validation from their individual components."
              )
            )
          )
        )
      ))
      )
    )
  ),
  nav_menu("More",
  nav_panel(
    "About the Atlas", value = "start",
    div(
      class = "container-fluid atlas-home",
      hero,
      div(
        class = "start-grid atlas-marker-grid",
        div(class = "start-card atlas-marker-card",
            span(class = "atlas-status-chip", "Animal group"), h3("Arthropods"),
            p("Start with COI, or investigate secondary 18S and 28S markers. Combine catalog and custom primers."),
            div(class = "atlas-card-actions",
                actionButton("go_coi_explore", "Explore primers →", class = "btn-primary"),
                actionButton("go_fit", "Check taxonomic fit", class = "btn-outline-secondary"))),
        div(class = "start-card atlas-marker-card",
            span(class = "atlas-status-chip", "Fungal marker"), h3("Fungal rDNA"),
                p("Explore fungal primer combinations across 18S, ITS and 28S, then inspect their reference evidence."),
            div(class = "atlas-card-actions",
                actionButton("go_fungal_explore", "Explore primers →", class = "btn-primary"),
                actionButton("go_fungal_fit", "Check taxonomic fit", class = "btn-outline-secondary"))),
        div(class = "start-card atlas-marker-card",
            span(class = "atlas-status-chip", "Animal group"), h3("Fish"),
            p("Compare 12S, COI, 18S and 28S assays on explicit fish templates, with source scope and substitutions visible."),
            div(class = "atlas-card-actions",
                actionButton("go_fish_explore", "Explore fish primers →", class = "btn-primary"))),
        div(class = "start-card atlas-marker-card atlas-18s-entry",
            span(class = "atlas-status-chip", "Eukaryotic marker"), h3("18S"),
            p("Browse documented SSU combinations and their regions in the PR2 primer catalog."),
            div(class = "atlas-card-actions",
                actionButton("go_18s_start", "18S primers →", class = "btn-primary")))
      ),
      div(class = "atlas-home-links",
          actionButton("go_find", "Open primer map", class = "btn-outline-secondary btn-sm"),
          actionButton("go_taxa", "Open reference library", class = "btn-outline-secondary btn-sm"),
          actionButton("go_sources", "Sources and methods", class = "btn-outline-secondary btn-sm")),
      tags$details(class = "atlas-detail atlas-home-status",
        tags$summary("Reference status and available evidence"),
        div(class = "readiness-list",
            div(strong("Animal COI · active"), uiOutput("coi_start_reference_status")),
            div(strong("Fungal rDNA · versioned panel"), span("Primer products, gene/domain tracks and taxonomic reference support use the selected immutable snapshot. This small panel does not establish broad fungal amplification performance.")),
            div(strong("Eukaryotic 18S · pilot"), span("321 catalog primers and 123 documented sets. Ninety-three sets have drawable geometry; this is not broad taxonomic performance evidence.")),
            div(strong("Fish 12S / COI / 18S / 28S · sequence examples"), span("Source-backed assay components and accession-versioned starter templates support mix and match. Broad taxonomic coverage and monthly fish marker releases remain separate work."))
        ),
        p(class = "tiny mt-3 mb-0", "Reference fit and sampling describe available sequences. They do not predict PCR success or establish a species' geographic range. The Hawaiʻi–Madagascar audit is separate research documented in the repository and is not loaded into this app."),
        p(class = "tiny mt-3 mb-0", "Local preview · 14 December 2026 · Primer Atlas")
      )
    )
  ),
  nav_panel(
    "Compare regions · COI", value = "regions",
    div(
      class = "container-fluid",
      workspace_heading("Compare reference regions", "Choose two subsets by country or locality. Compare their reported lineages and map specimen origins."),
      layout_sidebar(
        sidebar = sidebar(
          width = 355,
          open = list(desktop = "open", mobile = "closed"),
          conditionalPanel(condition = "input.region_tabs === 'Primer pilot'",
            h4("Fixed study comparison"),
            p("This pilot uses two frozen BOLD collections. Changing the regional filters on other tabs leaves these results unchanged."),
            p("Return to Lineages to compare your own subsets.")),
          conditionalPanel(condition = "input.region_tabs === 'Family gaps'",
            h4("Family review"),
            textInput("review_family", "Find a family", placeholder = "Type a family name"),
            p("This dated review covers all 22 groups. Assay and region choices on other tabs stay unchanged.")),
          conditionalPanel(condition = "input.region_tabs === 'Specimen map'",
            h4("November inventory"),
            p("Use the group, country and species filters beside the map. This inventory is independent of the current analysis reference.")),
          conditionalPanel(condition = "input.region_tabs === 'Aquatic'",
            h4("Habitat review"),
            p("Choose two regions and a habitat in the comparison. The other tabs keep their own filters.")),
          conditionalPanel(condition = "!['Primer pilot', 'Aquatic', 'Family gaps', 'Specimen map'].includes(input.region_tabs)",
          selectizeInput("region_pair", "Comparison source", choices = initial_region_sources,
                         selected = unname(initial_region_sources[1L])),
          conditionalPanel(
            condition = "input.region_pair == 'BEEPRIME'",
            uiOutput("region_reference_choice"),
            conditionalPanel(condition = "input.region_beeprime_cohort !== 'retained' && (output.region_expanded || input.region_reference_mode === 'expanded')",
              radioButtons("region_reference_mode", "Study data",
                choices = c("Published study" = "publication", "Expanded study" = "expanded"), selected = "publication")),
            uiOutput("region_reference_status")
          ),
          selectizeInput("region_order", "Target group", choices = "All", selected = "All"),
          tags$fieldset(class = "mt-3",
            tags$legend(class = "h5", "Subset A"),
            conditionalPanel(condition = "output.region_has_hawaii || input.region_hawaii_a",
              checkboxInput("region_hawaii_a", "Use the reported Hawaiʻi subset", FALSE)),
            conditionalPanel(condition = "!input.region_hawaii_a",
              selectizeInput("region_a", "Countries or territories in A", choices = NULL, multiple = TRUE,
                options = list(placeholder = "Choose countries or territories", plugins = list("remove_button"))),
              tags$details(class = "atlas-detail",
                tags$summary("Localities in A"),
                selectizeInput("region_locality_a", "Reported localities in A", choices = NULL, multiple = TRUE,
                  options = list(plugins = list("remove_button")))))),
          tags$fieldset(class = "mt-3",
            tags$legend(class = "h5", "Subset B"),
            conditionalPanel(condition = "output.region_has_hawaii || input.region_hawaii_b",
              checkboxInput("region_hawaii_b", "Use the reported Hawaiʻi subset", FALSE)),
            conditionalPanel(condition = "!input.region_hawaii_b",
              selectizeInput("region_b", "Countries or territories in B", choices = NULL, multiple = TRUE,
                options = list(placeholder = "Choose countries or territories", plugins = list("remove_button"))),
              tags$details(class = "atlas-detail",
                tags$summary("Localities in B"),
                selectizeInput("region_locality_b", "Reported localities in B", choices = NULL, multiple = TRUE,
                  options = list(plugins = list("remove_button")))))),
          uiOutput("region_denominator_note"))
        ),
        navset_card_tab(
          id = "region_tabs",
          header = card_body(fill = FALSE, fillable = FALSE, padding = 0,
            conditionalPanel(
              condition = "!['Primer pilot', 'Aquatic', 'Family gaps', 'Specimen map', 'Method & limits'].includes(input.region_tabs)",
              div(class = "pt-3 px-3", div(id = "region_source_note", class = "shiny-html-output", role = "status",
                span("Loading regional sources and country filters…"))))),
          nav_panel(
            "Lineages",
            div(class = "reference-origin-panel",
              layout_columns(col_widths = c(4, 8),
                selectInput("region_rank", "Compare at rank",
                  choices = region_ranks(initial_region_sources[[1L]] == "INVENTORY"), selected = "family"),
                selectizeInput("region_lineage", "Inspect one lineage", choices = c("All lineages" = "all"),
                  selected = "all", width = "100%")),
              uiOutput("region_interpretation"),
              DTOutput("region_lineage_comparison"),
              uiOutput("region_lineage_download")
            )
          ),
          nav_panel(
            "Overview",
            uiOutput("region_lineage_scope"),
            uiOutput("region_metrics"),
            div(class = "reference-origin-panel",
              h4("Reported specimen origins"),
              uiOutput("region_origin_map"),
              tags$details(class = "atlas-detail", tags$summary("Country and locality counts"),
                DTOutput("region_origin_locations"))
            )
          ),
          nav_panel(
            "Binding-site differences",
            uiOutput("region_binding_scope"),
            div(class = "tiny mb-2", "One row per primer position. Each subset shows consensus, support and the fraction of available bases incompatible with the primer."),
            DTOutput("region_position_differences")
          ),
          nav_panel(
            "COI alignment",
            uiOutput("region_alignment_scope"),
            uiOutput("region_alignment_note"),
            DTOutput("region_alignment_differences")
          ),
          nav_panel(
            "Records", value = "Sequences",
            uiOutput("region_sequence_scope"),
            uiOutput("region_sequence_download"),
            DTOutput("region_sequences")
          ),
          nav_panel("Primer pilot", uiOutput("regional_pilot")),
          if (!is.null(gap_review)) nav_panel("Family gaps", family_gap_ui("gaps", gap_review)),
          if (!is.null(origin_review)) nav_panel("Specimen map", specimen_snapshot_ui("specimens", origin_review$rows)),
          if (!is.null(origin_review)) nav_panel("Aquatic", aquatic_regions_ui("water")),
          nav_panel(
            "Method & limits",
            h4("Geography and rank"),
            p("Choose several countries within a subset, refine by reported locality, or choose the Hawaiʻi preset. A record can enter one subset. Records with overlapping membership require a narrower selection."),
            p("Rank summaries use reported taxonomy and group a genus or species with its available parent labels. A shared genus can contain different species in each subset. The evidence follows the available records and reflects differences in taxonomy, collection effort and sequence coverage."),
            h4("Primer fit"),
            p("The November inventory includes specimen metadata only. Scored comparisons require a source with matched origins. The COI alignment tab requires matching frozen alignments."),
            p("For scored comparisons, each lineage reports retained reference counts, the number scorable at both binding sites, and PrimerMiner penalties for scorable references. Differences are descriptive. PCR success requires empirical evidence."),
            p("Inspect one lineage to view its reported origins, binding-site profiles and exact accession evidence. Provisional species labels are grouped under unresolved species.")
          )
        )
      )
    )
  ),
  nav_panel(
    "Find a primer · Temperatures", value = "thermal",
    div(
      class = "container-fluid thermal-page",
      workspace_heading("Check primer temperatures", "Compare oligo Tm estimates with published PCR conditions."),
      layout_sidebar(
        sidebar = sidebar(
          width = 290,
          open = list(desktop = "always", mobile = "always-above"),
          selectInput("thermal_scope", "Assays to show",
            choices = c("Curated assays" = "catalog", "Current session" = "session")),
          temperatureScopeUI("thermal_scope", thermal_catalog),
          textInput("thermal_primer_query", "Find a primer", placeholder = "Name, alias, or exact 5′–3′ sequence"),
          uiOutput("thermal_pair_picker"),
          numericInput("sodium", "Monovalent sodium (mM)", value = 50, min = 1, max = 500),
          sliderInput("ta_offset", "Gradient offset below lowest Tm (°C)", min = 2, max = 8, value = 4, step = 0.5)
        ),
        card(
          class = "thermal-workspace",
          uiOutput("thermal_scope_status"),
          uiOutput("thermal_result"),
          primer_thermal_method()
        )
      )
    )
  ),
  nav_panel(
    "Sources & methods", value = "sources",
    div(
      class = "container-fluid",
      workspace_heading("Sources and methods", "Review the provenance, assumptions, and downloadable records behind the atlas."),
      tags$details(class = "atlas-detail", tags$summary("Reference updates and application status"),
          coiReferenceRefreshUI("coi_refresh"), uiOutput("data_status")),
      tags$details(class = "atlas-detail", tags$summary("Research home and support"), institution_banner),
      tags$details(class = "atlas-detail atlas-panel", tags$summary("Publications, citations and downloads"), layout_columns(
        col_widths = c(7, 5),
        card(
          card_header("Published evidence and reference data"),
          downloadButton("download_bib", "Download BibTeX", class = "btn-primary btn-sm"),
          downloadButton("download_catalog", "Download primer atlas metadata (CSV)", class = "btn-outline-success btn-sm"),
          p(class = "tiny mt-2", "The CSV contains one row per mapped primer pair, with oligo sequences, target and application tags, study uses, map coordinates, limitations, and source links. It grows with the curated atlas."),
          uiOutput("citation_list")
        ),
        card(
          card_header("What each source supports"),
          h4("Reference alignments"),
          uiOutput("coi_method_reference_status"),
          p("Production releases retain and score full NC_001322.1-coordinate alignments for the 20 listed arthropod orders plus the Acari and Collembola composite target groups."),
          div(
            class = "reference-policy-grid",
            div(class = "reference-policy-card", tags$b("Initial reference target"), "At least 10,000 marker-verified COI records in total and at least 100 per arthropod target group. Preserved historical records with unresolved or failed current marker QC are reported separately. Any unmet group minimum is explicit."),
            div(class = "reference-policy-card", tags$b("Monthly growth"), "Append unseen accessions only. The next target is ceiling(previous retained count × 1.01); existing accessions are never replaced by a fresh random sample."),
            div(class = "reference-policy-card", tags$b("Scoring denominator"), "General primers use every retained sequence in the full order alignment. A clustered preview may never be reported as the production denominator."),
            div(class = "reference-policy-card", tags$b("BeePrime exception"), "The Gurten et al. 99.5% centroids remain a named, study-specific evidence layer for BeePrime and are not reused as universal evidence for unrelated primers.")
          ),
          p(
            "The BeePrime taxonomic drill-down instead uses Gurten et al. (2026) ",
            "Supplement 5: 67,352 author-clustered 99.5% COI centroids derived from ",
            "316,254 NCBI sequences. Author supplements supply genus/family mappings; ",
            "saved accession-level NCBI taxonomy adds subfamily and tribe where available."
          ),
          h4("Mismatch risk"),
          p("PrimerMiner combines mismatch position, mismatch type, adjacency, and ambiguity. Missing or gapped binding sites are reported as unavailable coverage rather than assigned a failure score. Its default matrices remain a hypothesis requiring empirical calibration."),
          h4("PCR evidence"),
          p("Stadhouders et al. demonstrate strong position- and type-dependent effects in controlled 5′-nuclease assays. Those results motivate the direction of risk, not a universal probability."),
          h4("Temperature"),
          p("The current estimator is deliberately transparent and fast. A production release should add a full nearest-neighbor engine with Mg²⁺, primer concentration, and chemistry-specific corrections."),
          div(class = "callout", "Open-source principle: every number should reveal its data source, assumptions, and uncertainty.")
        )
      )),
      br(),
      tags$details(class = "atlas-detail atlas-panel", tags$summary("Fungal primer catalog and original references"), card(
        card_header("UNITE fungal rDNA primer catalog · original citations retained"),
        div(
          class = "callout tiny mb-3",
          strong(format(nrow(unite_catalog), big.mark = ","), " sequence-valid primer records are available in the pilot catalog. "),
          "UNITE is recorded as the compilation provenance. The Reference column names the original paper or explicitly says unpublished/not reported. Documented pairs and candidate combinations of individual primers are labelled separately; candidate combinations need independent validation."
        ),
        DTOutput("unite_primer_catalog")
      ))
    )
  ))
)

server <- function(input, output, session) {
  if (!is.null(gap_review)) family_gap_server("gaps", gap_review, reactive(input$review_family))
  if (!is.null(origin_review)) {
    aquatic_regions_server("water", cohort = origin_review)
    specimen_snapshot_server("specimens", origin_review$rows)
  }
  fungal_fit_context <- reactiveVal(NULL)
  fungal_unite_fit_context <- reactiveVal(NULL)
  fungal_explorer_context <- reactiveVal(NULL)
  fungal_overview_evidence <- reactiveVal(NULL)
  overview_clicked_pair <- reactiveVal(NULL)
  # A missing or corrupt optional pilot must not prevent other views loading.
  output$regional_pilot <- renderUI({
    tryCatch(regional_coi_pilot_ui(), error = function(e) {
      warning(conditionMessage(e))
      div(role = "alert", "The regional pilot files could not be verified. The other regional tabs are available.")
    })
  })
  overview_page <- reactiveVal(1L)
  fungal_builder_state <- reactiveValues(version=NULL,forward=character(),reverse=character())
  fungal_builder_ack <- reactiveValues(forward=NULL,reverse=NULL)
  fungal_workspace <- fungalExplorerServer("fungal", selection = fungal_explorer_context,
    active=reactive(identical(session$clientData[["output_fungal-alignment_overview_hidden"]],FALSE)))
  # Both views use the same expensive opening choice. Only the immutable
  # public snapshot determines it. User selections remain session-local.
  fungal_opening_reference <- reactive({
    fungal_primer_overview_default_accession(fungal_workspace$snapshot())
  }) |> bindCache(fungal_workspace$snapshot()$manifest$id,
                  fungal_workspace$snapshot()$manifest$input_sha256, cache = "app")
  explore_target <- reactive(input$map_organism %||% "ARTHROPODS")
  explore_marker <- reactive({
    available <- explorer_marker_rows(explore_target())$marker_id
    if (!length(available)) available <- explorer_marker_rows("ALL")$marker_id
    # The browser reports a new organism before it acknowledges the marker
    # update. Wait for a compatible pair of inputs before changing context.
    req(input$map_marker, input$map_marker %in% available, cancelOutput = TRUE)
    input$map_marker
  })
  bird_12s_active <- reactive(identical(input$map_organism,"BIRDS") && identical(input$map_marker,"12S_MT"))
  bird_12s_data <- reactive({
    templates <- primer_mixer_templates(marker_id="12S_MT",target_group="BIRDS")
    template <- templates[templates$template_id=="BIRDS_NC_001323.1_12S_MT",,drop=FALSE]
    catalog <- read_csv("data/catalog/animal_assay_primers.csv",show_col_types=FALSE) |>
      filter(marker_id=="12S_MT",target_group=="BIRDS")
    catalog$catalog_origin <- "animal_assay_catalog"
    data <- primer_mixer_published_overview(catalog,template)
    data$marker$display_name <- "Bird mitochondrial 12S"
    data$landmarks <- data.frame(landmark_id="bird_12s",label="12S rRNA",start=1L,
      end=data$reference_length,landmark_type="gene",source_note=template$source_url)
    data
  })
  explore_workspace <- primerExploreServer("explore",marker=explore_marker,
    target_group=explore_target,fungal_snapshot=fungal_workspace$snapshot,
    fungal_opening_reference=fungal_opening_reference,
    taxonomic_report=function() animal_fit_workspace$data(),
    fungal_components=fungal_catalog(),
    guided=TRUE,
    detailed_map=TRUE,
    alignment_citations=primer_publication_citations,
    on_version=function(version) {
      if(version %in% fungal_read_index(remote=FALSE)$id) updateSelectInput(session,"fungal-version",selected=version)
    },
    broad_fit=function(pair,components) {
      marker <- explore_marker()
      if(identical(marker,"ITS_FUNGAL")) {
        primer_explore_broad_fit(pair,marker,explore_target(),components=components,
          unite_data=unite_reference_read(),fungal_catalog=fungal_orientation_catalog(fungal_workspace$snapshot()))
      } else {
        primer_explore_broad_fit(pair,marker,explore_target(),components=components,
          coi_panel=coi_reference_current(),coi_primers=primers,coi_pairs=pair_meta)
      }
    })
  animal_fit_workspace <- animalFitServer("animal_fit",marker=explore_marker,
    target_group=explore_target,result=explore_workspace$result,
    focused_pair=explore_workspace$selected_pair)
  fungal_fit_workspace <- fungalFitServer("fungal_fit", selection = fungal_fit_context)
  unite_explorer_workspace <- uniteReferenceServer("unite_explorer", initial_mode = "primers",
      dataset=function(version_id=NULL) fungal_builder_broad_data(version_id %||% input[["unite_explorer-version"]]),
      pair_provider=reactive(fungal_overview_evidence()$pair))
  unite_fit_workspace <- uniteReferenceServer("unite_fit", initial_mode = "primers",
      dataset=function(version_id=NULL) {
        data <- unite_reference_read(version_id=version_id)
        context <- fungal_unite_fit_context()
        if (is.null(data) || is.null(context)) return(data)
        unite_reference_with_candidates(data,context$request$row,catalog=context$catalog)$data
      },
      pair_provider=reactive(req(fungal_unite_fit_context())$request$pair))
  unite_library_workspace <- uniteReferenceServer("unite_library", initial_mode = "coverage")
  coi_refresh <- coiReferenceRefreshServer("coi_refresh", initial = coi_reference_panel,
    reader = coi_release_reader)
  coi_reference_current <- coi_refresh$reference
  current_order_scores <- reactive(as_tibble(coi_reference_current()$overview))
  current_pair_template_scores <- reactive({
    reference <- coi_reference_current()
    if (!is.null(reference$pair_templates)) as_tibble(reference$pair_templates) else pair_template_scores
  })
  set_fungal_overview_evidence <- function(pair,nonce) {
    data <- fungal_builder_result()$working_snapshot
    row <- data$pairs[data$pairs$pair_id==pair,,drop=FALSE]
    if(nrow(row)!=1L) return(invisible(NULL))
    request <- list(pair=pair,version=data$manifest$id,
        forward_sequence=row$forward_sequence,reverse_sequence=row$reverse_sequence,row=row,nonce=nonce)
    fungal_overview_evidence(request)
    invisible(request)
  }
  fungal_builder_broad_data <- function(version_id=NULL) {
    broad <- unite_reference_read(version_id=version_id)
    if(is.null(broad)) return(NULL)
    request <- fungal_overview_evidence()
    # The base collection is already complete. Only assemble candidate evidence
    # when a combination has actually been selected or handed off for inspection.
    if(is.null(request) && (!length(fungal_builder_forward()) || !length(fungal_builder_reverse()))) return(broad)
    candidates <- fungal_builder_result()$selected_pairs
    if(is.list(request) && is.data.frame(request$row) && !request$pair %in% candidates$pair_id)
      candidates <- bind_rows(candidates,request$row)
    unite_reference_with_candidates(broad,candidates,catalog=fungal_orientation_catalog(fungal_workspace$snapshot()))$data
  }
  fungal_overview_broad_selection <- reactive({
    request <- fungal_overview_evidence()
    if(is.null(request)) return(list(available=FALSE,pair=NULL,request=NULL,
      reason="Choose a forward and a reverse primer to inspect a requested combination."))
    broad <- fungal_builder_broad_data(input[["unite_explorer-version"]])
    rows <- if(!is.null(broad)) broad$pairs[broad$pairs$pair_id==request$pair,,drop=FALSE] else data.frame()
    valid <- nrow(rows)==1L && identical(toupper(rows$forward_sequence),toupper(request$forward_sequence)) &&
        identical(toupper(rows$reverse_sequence),toupper(request$reverse_sequence))
    list(available=valid,pair=if(valid) request$pair else NULL,request=request,
        reason=if(!valid) "These exact forward and reverse oligos are not both covered by the broad UNITE snapshot's completed site searches. The requested combination is retained; broad evidence is unavailable.")
  })
  output$primer_overview_broad_available <- reactive(isTRUE(fungal_overview_broad_selection()$available))
  outputOptions(output,"primer_overview_broad_available",suspendWhenHidden=FALSE)
  output$primer_overview_historical_pair <- reactive({
    pair <- overview_selected_pair()
    length(pair)==1L && pair %in% fungal_workspace$snapshot()$pairs$pair_id
  })
  outputOptions(output,"primer_overview_historical_pair",suspendWhenHidden=FALSE)
  output$primer_overview_evidence_status <- renderUI({
    selection <- fungal_overview_broad_selection()
    if(!isTRUE(selection$available)) return(div(class="callout",selection$reason))
    p(class="atlas-context-line","Mapped geometry: ",selection$request$version,
        " · broad primer evidence: separate UNITE ITS snapshot. The two reference counts describe different collections.")
  })
  fungal_overview_reference <- reactive({
    data <- fungal_workspace$snapshot()
    selected <- input$primer_overview_reference
    if(length(selected)==1L && selected %in% names(data$sequences)) return(selected)
    pinned <- data$manifest$reference_accession
    if(length(pinned)==1L && pinned %in% names(data$sequences)) return(pinned)
    fungal_opening_reference()
  })
  fungal_builder_defaults <- reactive({
    snapshot <- fungal_workspace$snapshot()
    defaults <- fungal_combination_defaults(snapshot,accession=fungal_overview_reference(),region="ITS",n_forward=5L,n_reverse=5L)
    # A consistent published-component teaching set makes the initial 5 × 5
    # comparison reproducible; missing products remain part of the exercise.
    choose <- function(names,direction,fallback) {
      rows <- snapshot$catalog[snapshot$catalog$direction==direction,,drop=FALSE]
      ids <- lapply(names,function(name) rows$catalog_id[rows$primer_name==name])
      if(all(lengths(ids)==1L)) unlist(ids,use.names=FALSE) else fallback
    }
    defaults$forward_ids <- choose(c("ITS1","ITS1F","ITS5","ITS3","fITS7"),"forward",defaults$forward_ids)
    defaults$reverse_ids <- choose(c("ITS2","ITS4","ITS4B","LR21","LR3"),"reverse",defaults$reverse_ids)
    defaults
  })
  fungal_builder_forward <- reactive({
    if(is.null(fungal_builder_state$version)) return(character())
    intersect(fungal_builder_state$forward,fungal_builder_catalog()$catalog_id[fungal_builder_catalog()$direction=="forward"])
  })
  fungal_builder_reverse <- reactive({
    if(is.null(fungal_builder_state$version)) return(character())
    intersect(fungal_builder_state$reverse,fungal_builder_catalog()$catalog_id[fungal_builder_catalog()$direction=="reverse"])
  })
  fungal_builder_variants <- reactive(fungal_orientation_catalog(fungal_workspace$snapshot()))
  fungal_builder_catalog <- reactive(fungal_combination_catalog(fungal_workspace$snapshot(),catalog=fungal_builder_variants()))
  fungal_builder_parent_ids <- function(ids) {
    variants <- fungal_builder_variants()
    parent <- variants$parent_catalog_id[match(ids,variants$catalog_id)]
    ifelse(is.na(parent),ids,parent)
  }
  observeEvent(fungal_workspace$snapshot()$manifest$id,{
    fungal_builder_ack$forward <- fungal_builder_ack$reverse <- NULL
    fungal_builder_state$version <- fungal_workspace$snapshot()$manifest$id
    fungal_builder_state$forward <- character()
    fungal_builder_state$reverse <- character()
  },priority=100)
  observeEvent(input$fungal_builder_forward,{
    selected <- input$fungal_builder_forward %||% character()
    expected <- isolate(fungal_builder_ack$forward)
    if(!is.null(expected)) {
      if(!setequal(selected,expected)) return()
      fungal_builder_ack$forward <- NULL
    }
    fungal_builder_state$forward <- selected
    conflicting <- fungal_builder_parent_ids(isolate(fungal_builder_state$reverse)) %in% fungal_builder_parent_ids(selected)
    if(any(conflicting)) {
      retained <- isolate(fungal_builder_state$reverse)[!conflicting]
      fungal_builder_state$reverse <- retained
      fungal_builder_ack$reverse <- retained
      updateSelectizeInput(session,"fungal_builder_reverse",selected=retained)
    }
  },ignoreInit=TRUE,ignoreNULL=FALSE)
  observeEvent(input$fungal_builder_reverse,{
    selected <- input$fungal_builder_reverse %||% character()
    expected <- isolate(fungal_builder_ack$reverse)
    if(!is.null(expected)) {
      if(!setequal(selected,expected)) return()
      fungal_builder_ack$reverse <- NULL
    }
    fungal_builder_state$reverse <- selected
    conflicting <- fungal_builder_parent_ids(isolate(fungal_builder_state$forward)) %in% fungal_builder_parent_ids(selected)
    if(any(conflicting)) {
      retained <- isolate(fungal_builder_state$forward)[!conflicting]
      fungal_builder_state$forward <- retained
      fungal_builder_ack$forward <- retained
      updateSelectizeInput(session,"fungal_builder_forward",selected=retained)
    }
  },ignoreInit=TRUE,ignoreNULL=FALSE)
  fungal_atlas_data <- reactive({
    region <- input$primer_overview_region %||% "ALL"
    fungal_primer_atlas_data(fungal_workspace$snapshot(),fungal_overview_reference(),region=region)
  })
  output$fungal_primer_atlas <- renderUI({
    req(identical(input$map_marker,"ITS_FUNGAL"))
    fungal_primer_atlas(fungal_atlas_data(),selected_forward=fungal_builder_forward(),
      selected_reverse=fungal_builder_reverse(),variant_catalog=fungal_builder_variants(),
      viewport_width=input$fungal_atlas_width)
  })
  output$fungal_atlas_actions <- renderUI({
    req(identical(input$map_marker,"ITS_FUNGAL"))
    atlas <- fungal_atlas_data()
    if(!nrow(atlas$rows) || !nrow(atlas$panels)) return(NULL)
    div(class="fungal-atlas-selection",
      downloadButton("fungal_atlas_svg","Download SVG",class="btn-outline-primary btn-sm"),
      downloadButton("fungal_atlas_csv","Table CSV",class="btn-outline-secondary btn-sm"),
      span("All displayed primers · selections highlighted"))
  })
  fungal_atlas_files <- reactive({
    req(identical(input$map_marker,"ITS_FUNGAL"), nrow(fungal_atlas_data()$rows)>0L)
    fungal_primer_atlas(fungal_atlas_data(),selected_forward=fungal_builder_forward(),
      selected_reverse=fungal_builder_reverse(),variant_catalog=fungal_builder_variants(),
      viewport_width=1100,export=TRUE)
  })
  fungal_atlas_filename <- function(ext) {
    atlas <- fungal_atlas_data()
    paste0("fungal-primers-",atlas$accession,"-",gsub("[^A-Za-z0-9._-]","-",atlas$region),".",ext)
  }
  output$fungal_atlas_svg <- downloadHandler(
    filename=function() fungal_atlas_filename("svg"),contentType="image/svg+xml",
    content=function(file) writeLines(enc2utf8(fungal_atlas_files()$svg),file,useBytes=TRUE))
  output$fungal_atlas_csv <- downloadHandler(
    filename=function() fungal_atlas_filename("csv"),contentType="text/csv",
    content=function(file) write.csv(fungal_atlas_files()$table,file,row.names=FALSE,na="",fileEncoding="UTF-8"))
  output$fungal_atlas_selection <- renderUI({
    forward <- length(fungal_builder_forward()); reverse <- length(fungal_builder_reverse())
    div(class="fungal-atlas-selection",
      strong(paste(forward,"forward ·",reverse,"reverse ·",forward*reverse,"combinations")),
      if(forward || reverse) actionButton("fungal_builder_clear","Clear primers",class="btn-outline-secondary btn-sm"),
      if(forward && reverse) tags$button(type="button",`data-investigation-stage`="compare",
        class="btn btn-primary btn-sm","Compare amplicons"))
  })
  observeEvent(input$fungal_atlas_primer_click,{
    req(identical(input$map_marker,"ITS_FUNGAL"))
    click <- input$fungal_atlas_primer_click
    if(!is.list(click) || length(click$catalog_id)!=1L || length(click$direction)!=1L ||
        !click$direction %in% c("forward","reverse")) return()
    catalog <- fungal_workspace$snapshot()$catalog
    component <- catalog[catalog$catalog_id==click$catalog_id & catalog$direction==click$direction,,drop=FALSE]
    if(nrow(component)!=1L || !identical(click$version,fungal_workspace$snapshot()$manifest$id) ||
        !identical(click$accession,fungal_overview_reference())) return()
    forwards <- isolate(fungal_builder_forward()); reverses <- isolate(fungal_builder_reverse())
    before <- list(forward=forwards,reverse=reverses)
    variant <- fungal_orientation_resolve(fungal_workspace$snapshot(),click$catalog_id,
      if(click$direction=="forward") "reverse" else "forward")
    parent_selected <- click$catalog_id %in% c(forwards,reverses)
    variant_selected <- variant$catalog_id %in% c(forwards,reverses)
    next_id <- if(variant_selected) NULL else if(parent_selected) variant$catalog_id else click$catalog_id
    next_role <- if(parent_selected) variant$direction else click$direction
    removed <- c(click$catalog_id,variant$catalog_id)
    forwards <- setdiff(forwards,removed);reverses <- setdiff(reverses,removed)
    if(length(next_id)) {
      current <- if(next_role=="forward") forwards else reverses
      if(length(current)>=5L) {
        showNotification("Choose up to five primers in each direction. Remove one before changing this primer's direction.",type="message",duration=4)
        return()
      }
      if(next_role=="forward") forwards <- c(forwards,next_id) else reverses <- c(reverses,next_id)
    }
    # Atlas clicks precede any queued selector echo. Accept the new selection's
    # acknowledgment before later direct dropdown edits can become authoritative.
    fungal_builder_state$forward <- forwards;fungal_builder_state$reverse <- reverses
    after <- list(forward=forwards,reverse=reverses)
    for(role in c("forward","reverse")) if(!setequal(before[[role]],after[[role]])) {
      fungal_builder_ack[[role]] <- after[[role]]
      updateSelectizeInput(session,paste0("fungal_builder_",role),selected=after[[role]])
    }
  },ignoreInit=TRUE)
  output$fungal_builder_controls <- renderUI({
    catalog <- fungal_builder_catalog()
    choices <- function(direction) {
      rows <- catalog[catalog$direction==direction,,drop=FALSE]
      setNames(rows$catalog_id,paste0(rows$primer_name," · ",rows$gene_locus))
    }
    div(class="fungal-builder-fields",
      selectizeInput("fungal_builder_forward","Forward primers →",choices("forward"),
        selected=isolate(fungal_builder_forward()),multiple=TRUE,
        options=list(maxItems=5,plugins=list("remove_button"),placeholder="Search a forward primer or locus")),
      selectizeInput("fungal_builder_reverse","← Reverse primers",choices("reverse"),
        selected=isolate(fungal_builder_reverse()),multiple=TRUE,
        options=list(maxItems=5,plugins=list("remove_button"),placeholder="Search a reverse primer or locus")))
  })
  observeEvent(input$fungal_builder_examples,{
    defaults <- fungal_builder_defaults()
    fungal_builder_ack$forward <- fungal_builder_ack$reverse <- NULL
    fungal_builder_state$forward <- defaults$forward_ids
    fungal_builder_state$reverse <- defaults$reverse_ids
    updateSelectizeInput(session,"fungal_builder_forward",selected=defaults$forward_ids)
    updateSelectizeInput(session,"fungal_builder_reverse",selected=defaults$reverse_ids)
    updateNumericInput(session,"fungal_builder_min_bp",value=100)
    updateNumericInput(session,"fungal_builder_max_bp",value=3500)
    updateSelectInput(session,"fungal_builder_evidence",selected="ALL")
    updateRadioButtons(session,"primer_overview_platform",selected="ALL")
  })
  observeEvent(input$fungal_builder_clear,{
    fungal_builder_ack$forward <- fungal_builder_ack$reverse <- NULL
    fungal_builder_state$forward <- fungal_builder_state$reverse <- character()
    overview_clicked_pair(NULL)
    fungal_overview_evidence(NULL)
    updateSelectizeInput(session,"fungal_builder_forward",selected=character())
    updateSelectizeInput(session,"fungal_builder_reverse",selected=character())
  })
  fungal_builder_length_range <- reactive({
    limits <- c(input$fungal_builder_min_bp %||% 100,input$fungal_builder_max_bp %||% 3500)
    validate(need(length(limits)==2L && all(is.finite(limits)) && limits[1L]>=100L && limits[2L]>=limits[1L],
      "Use a minimum of 100 bp or more, and a maximum at least as large as the minimum."))
    limits
  })
  fungal_builder_source_gaps <- reactive({
    snapshot <- fungal_workspace$snapshot()
    templates <- data.frame(template_id = names(snapshot$sequences),
      sequence = unname(unlist(snapshot$sequences, use.names = FALSE)), version = snapshot$manifest$id)
    primer_detail_its_source_gaps(snapshot, templates, primer_detail_its_frozen_records(snapshot))
  })
  fungal_show_uncertain <- reactive(
    identical(input$primer_overview_platform %||% "ALL", "ALL") &&
      all(fungal_builder_length_range() == c(100, 3500)))
  fungal_builder_result <- reactive(fungal_combination_builder(fungal_workspace$snapshot(),
      forward_ids=fungal_builder_forward(),reverse_ids=fungal_builder_reverse(),accession=fungal_overview_reference(),
      catalog=fungal_builder_variants(),platform=input$primer_overview_platform %||% "ALL",
      length_range=fungal_builder_length_range(),max_per_direction=5L,
      source_gaps=if (length(fungal_builder_forward()) && length(fungal_builder_reverse())) fungal_builder_source_gaps(),
      show_uncertain_products=fungal_show_uncertain()))
  fungal_builder_selected_ids <- reactive({
    if(!length(fungal_builder_forward()) || !length(fungal_builder_reverse())) return(character())
    fungal_builder_result()$selected_pairs$pair_id
  })
  observeEvent(list(fungal_builder_selected_ids(),fungal_workspace$snapshot()$manifest$id),{
    ids <- fungal_builder_selected_ids()
    previous <- fungal_overview_evidence()
    if(!length(ids)) {
      overview_clicked_pair(NULL)
      fungal_overview_evidence(NULL)
    } else if(is.null(previous) || !previous$pair %in% ids || !identical(previous$version,fungal_workspace$snapshot()$manifest$id)) {
      overview_clicked_pair(NULL)
      set_fungal_overview_evidence(ids[1L],paste(ids,collapse="|"))
    }
  })
  fungal_overview_data <- reactive({
    result <- fungal_builder_result()
    rows <- result$selected_pairs
    region <- input$primer_overview_region
    if(is.null(region) || !region %in% c("ALL","SSU","ITS","LSU") && !startsWith(region,"landmark:")) region <- "ITS"
    fungal_primer_overview_data(result$working_snapshot, rows, fungal_overview_reference(), region=region,
        max_rows=max(25L,nrow(rows)))
  })
  observeEvent(input$primer_overview_version, {
    if(identical(input$map_marker,"ITS_FUNGAL") && input$primer_overview_version %in% fungal_read_index()$id)
      updateSelectInput(session,"fungal-version",selected=input$primer_overview_version)
  },ignoreInit=TRUE)
  observeEvent(list(fungal_explorer_context(),fungal_workspace$snapshot()$manifest$id), {
    request <- fungal_explorer_context()
    if(is.list(request) && identical(request$version,fungal_workspace$snapshot()$manifest$id) &&
        request$pair %in% fungal_workspace$snapshot()$pairs$pair_id) {
      pair <- fungal_workspace$snapshot()$pairs[fungal_workspace$snapshot()$pairs$pair_id==request$pair,,drop=FALSE]
      catalog <- fungal_workspace$snapshot()$catalog
      f <- catalog$catalog_id[catalog$primer_name==pair$forward_primer & catalog$sequence==pair$forward_sequence & catalog$direction=="forward"]
      r <- catalog$catalog_id[catalog$primer_name==pair$reverse_primer & catalog$sequence==pair$reverse_sequence & catalog$direction=="reverse"]
      current_forward <- isolate(fungal_builder_forward())
      current_reverse <- isolate(fungal_builder_reverse())
      fungal_builder_ack$forward <- fungal_builder_ack$reverse <- NULL
      if(length(f)==1L && !f %in% current_forward) fungal_builder_state$forward <- c(f,head(current_forward,4L))
      if(length(r)==1L && !r %in% current_reverse) fungal_builder_state$reverse <- c(r,head(current_reverse,4L))
      updateSelectizeInput(session,"fungal_builder_forward",selected=fungal_builder_state$forward)
      updateSelectizeInput(session,"fungal_builder_reverse",selected=fungal_builder_state$reverse)
    }
  },ignoreInit=TRUE)
  output$fungal_overview_reference_label <- renderText({
    fungal_overview_reference()
  })
  output$primer_overview_controls <- renderUI({
    req(input$map_marker)
    if(identical(input$map_marker,"COI") || bird_12s_active()) return(NULL)
    if(identical(input$map_marker,"ITS_FUNGAL")) {
      data <- fungal_workspace$snapshot()
      accession <- isolate(fungal_overview_reference())
      taxonomy <- data$taxonomy
      labels <- paste0(taxonomy$accession," · ",taxonomy$organism)
      versions <- fungal_read_index()
      own <- data$landmarks
      if(!"accession" %in% names(own)) own$accession <- rep(data$manifest$reference_accession %||% "",nrow(own))
      own <- own[!is.na(own$accession) & own$accession==accession,,drop=FALSE]
      landmark_labels <- own$label
      if("boundary_status" %in% names(own)) landmark_labels <- paste0(landmark_labels,
          ifelse(!is.na(own$boundary_status) & nzchar(own$boundary_status),paste0(" · ",own$boundary_status),""))
      regions <- c("All rDNA"="ALL", "18S / SSU"="SSU", "ITS1 / 5.8S / ITS2"="ITS", "28S / LSU"="LSU",
          setNames(paste0("landmark:",own$landmark_id),landmark_labels))
      current <- isolate(input$primer_overview_region)
      if(is.null(current) || !current %in% regions) current <- "ALL"
      return(div(class="fungal-map-toolbar",
        selectInput("primer_overview_region","Region",regions,selected=current),
        tags$details(class="explore-options",
          tags$summary("Reference and version ·",uiOutput("fungal_overview_reference_label",inline=TRUE)),
          div(class="explore-options-body fungal-map-reference",
            selectizeInput("primer_overview_reference","Coordinate reference",setNames(taxonomy$accession,labels),selected=accession),
            selectInput("primer_overview_version","Reference version",setNames(versions$id,versions$label),selected=data$manifest$id)))))
    }
    marker <- marker_registry[marker_registry$marker_id==input$map_marker,,drop=FALSE]
    own <- marker_landmarks[marker_landmarks$marker_id==input$map_marker,,drop=FALSE]
    choices <- c("Full marker"="ALL",setNames(paste0("landmark:",own$landmark_id),own$label))
    current <- isolate(input$primer_overview_region)
    if(is.null(current) || !current %in% choices) current <- "ALL"
    layout_columns(col_widths=c(4,5,3),
        selectInput("primer_overview_region","Region",choices,selected=current),
        selectInput("primer_overview_reference","Coordinate reference",marker$coordinate_reference,selected=marker$coordinate_reference),
        selectInput("primer_overview_version","Reference version",marker$reference_version,selected=marker$reference_version))
  })
  observeEvent(input$map_marker, {
    overview_clicked_pair(NULL)
    updateSelectInput(session,"primer_overview_region",selected="ALL")
  },ignoreInit=TRUE)
  observeEvent(input$primer_overview_reference, {
    if(!identical(input$map_marker,"ITS_FUNGAL")) return()
    data <- fungal_workspace$snapshot()
    accession <- input$primer_overview_reference
    if(!accession %in% names(data$sequences)) return()
    own <- data$landmarks
    if(!"accession" %in% names(own)) own$accession <- rep(data$manifest$reference_accession %||% "",nrow(own))
    own <- own[!is.na(own$accession) & own$accession==accession,,drop=FALSE]
    labels <- own$label
    if("boundary_status" %in% names(own)) labels <- paste0(labels,
        ifelse(!is.na(own$boundary_status) & nzchar(own$boundary_status),paste0(" · ",own$boundary_status),""))
    choices <- c("All rDNA"="ALL","18S / SSU"="SSU","ITS1 / 5.8S / ITS2"="ITS","28S / LSU"="LSU",
        setNames(paste0("landmark:",own$landmark_id),labels))
    selected <- isolate(input$primer_overview_region)
    if(is.null(selected) || !selected %in% choices) selected <- "ALL"
    updateSelectInput(session,"primer_overview_region",choices=choices,selected=selected)
  },ignoreInit=TRUE)
  overview_rows <- reactive({
    if(identical(input$map_marker,"COI")) return(sorted_filtered_pairs())
    if(bird_12s_active()) {
      rows <- bird_12s_data()$rows
      limits <- input$bird_amplicon_range %||% c(0L,bird_12s_data()$reference_length)
      rows <- rows[rows$aligned_amplicon_bp>=limits[1L] & rows$aligned_amplicon_bp<=limits[2L],,drop=FALSE]
      return(sort_primer_map_rows(rows,input$bird_map_sort %||% "binding_site"))
    }
    platform <- input$primer_overview_platform %||% "ALL"
    ceiling <- switch(platform,ILLUMINA=500,PACBIO=2000,NANOPORE=3500,Inf)
    if(identical(input$map_marker,"ITS_FUNGAL")) {
      rows <- fungal_overview_data()$pair_meta
      limits <- fungal_builder_length_range()
      bp <- rows[["physical_length_bp"]]
      eligible <- is.finite(bp) & bp >= limits[1L] & bp <= min(limits[2L], ceiling)
      uncertain <- rows[["length_status"]] %in% "unknown_source_gap"
      rows <- rows[eligible | (fungal_show_uncertain() & uncertain), , drop = FALSE]
      evidence <- input$fungal_builder_evidence %||% "ALL"
      if(evidence=="DOCUMENTED") rows <- rows[rows$evidence_status=="documented_pair",,drop=FALSE]
      if(evidence=="PUBLISHED") rows <- rows[rows$evidence_status %in% c("documented_pair","candidate_published_components"),,drop=FALSE]
      return(sort_primer_map_rows(rows,input$map_sort %||% "binding_site"))
    }
    rows <- sorted_filtered_pairs()
    rows[is.finite(rows$aligned_amplicon_bp) & rows$aligned_amplicon_bp <= ceiling, , drop = FALSE]
  })
  overview_visible_rows <- reactive({
    rows <- overview_rows()
    if(identical(input$map_marker,"COI")) return(rows)
    pages <- max(1L,ceiling(nrow(rows)/10L))
    page <- max(1L,min(overview_page(),pages))
    rows[seq_len(nrow(rows))>(page-1L)*10L & seq_len(nrow(rows))<=page*10L,,drop=FALSE]
  })
  guided_coi_active <- reactive(identical(explore_marker(),"COI") || bird_12s_active())
  guided_coi_state <- reactiveVal(list())
  guided_coi_scope <- reactive({
    req(guided_coi_active())
    paste(explore_target(),explore_marker(),sep="::")
  })
  guided_coi_picks <- reactive(guided_coi_state()[[guided_coi_scope()]] %||% list(ids=character(), focus=NULL))
  guided_coi_rows <- reactive({
    ids <- guided_coi_picks()$ids
    rows <- if(bird_12s_active()) bird_12s_data()$rows else
      bind_rows(pair_meta[pair_meta$marker_id=="COI",,drop=FALSE],
        bind_rows(lapply(custom_pair_collection(),`[[`,"geometry")))
    rows <- rows[match(intersect(ids,rows$pair_id),rows$pair_id),,drop=FALSE]
    rows$outside_overview <- !rows$pair_id %in% overview_rows()$pair_id
    rows
  })
  guided_coi_focus <- reactive({
    ids <- guided_coi_rows()$pair_id
    focus <- guided_coi_picks()$focus
    if(length(focus)==1L && focus %in% ids) focus else tail(ids,1L)
  })
  update_guided_coi_picks <- function(ids,focus) {
    state <- guided_coi_state()
    state[[guided_coi_scope()]] <- list(ids=ids,focus=focus)
    guided_coi_state(state)
  }
  select_guided_coi_pair <- function(pair) {
    if(length(pair)==1L && pair %in% guided_coi_rows()$pair_id)
      update_guided_coi_picks(guided_coi_picks()$ids,pair)
  }
  remove_guided_coi_pair <- function(pair) {
    picks <- guided_coi_picks()
    update_guided_coi_picks(setdiff(picks$ids,pair),picks$focus)
  }
  add_guided_coi_pair <- function(pair) {
    # Adding from Compare is idempotent. Only a deliberate map toggle
    # or a Remove button should ever drop an existing selection.
    if (length(pair) != 1L || !pair %in% overview_rows()$pair_id) return()
    picks <- guided_coi_picks()
    update_guided_coi_picks(union(picks$ids, pair), pair)
  }
  observeEvent(input$guided_coi_pair_click, {
    req(guided_coi_active())
    pair <- input$guided_coi_pair_click$pair
    if(length(pair)==1L && pair %in% overview_rows()$pair_id) {
      picks <- guided_coi_picks()
      if(pair %in% picks$ids) remove_guided_coi_pair(pair)
      else add_guided_coi_pair(pair)
    }
  })
  output$guided_coi_selection <- renderUI({
    if(!guided_coi_active()) return(NULL)
    rows <- guided_coi_rows()
    span(`data-compare-picks`=jsonlite::toJSON(rows$pair_id),
      nrow(rows), if(nrow(rows)==1L) "assay selected" else "assays selected")
  })
  outputOptions(output,"guided_coi_selection",suspendWhenHidden=FALSE)
  open_coi_mismatch <- function(pair) {
    choices <- unname(order_pair_choices())
    req(length(pair) == 1L, pair %in% choices)
    visible_pairs <- intersect(input$order_pair_select, choices)
    updateSelectizeInput(session, "order_pair_select", selected = union(pair, visible_pairs))
    updateRadioButtons(session, "fit_marker", selected = "COI")
    updateNavbarPage(session, "main_nav", selected = "fit")
    session$sendCustomMessage("atlas-coi-fit-focus", list(id = "coi-mismatch-overview"))
  }
  primerGuidedCoiServer("guided_coi",rows=guided_coi_rows,
    available=overview_rows, add_pair=add_guided_coi_pair,
    components=function() if(bird_12s_active()) bird_12s_data()$primers else order_lens_primers(),
    citations=citations,focus=guided_coi_focus,select_pair=select_guided_coi_pair,
    marker=function() if(bird_12s_active()) bird_12s_data()$marker else
      marker_registry[marker_registry$marker_id=="COI",,drop=FALSE],folmer_region=folmer_region,
    remove_pair=remove_guided_coi_pair,active=guided_coi_active,
    has_coi_alignment=function(pair_id) {
      ref <- coi_reference_current()
      identical(ref$alignment_mode, "full") &&
        pair_id %in% catalog_pairs$pair_id &&
        !is.null(ref$state$manifest$artifacts[[paste0("full_order_", tolower(pair_id))]])
    },
    open_evidence=function() session$sendCustomMessage("primer-investigation-stage","evidence"),
    fit=function(pair) primer_explore_broad_fit(pair,explore_marker(),explore_target(),
      coi_panel=coi_reference_current(),coi_primers=primers,coi_pairs=pair_meta),
    open_full_fit=function(pair) {
      req(identical(explore_marker(), "COI"))
      open_coi_mismatch(pair)
    })
  observeEvent(overview_rows()$pair_id,overview_page(1L),ignoreInit=TRUE)
  observeEvent(input$overview_previous,overview_page(max(1L,overview_page()-1L)))
  observeEvent(input$overview_next,overview_page(min(max(1L,ceiling(nrow(overview_rows())/10L)),overview_page()+1L)))
  published_overview_active <- reactive({
    identical(input$map_marker,"COI") || bird_12s_active() || !identical(input$primer_published_open,FALSE)
  })
  output$primer_overview_paging <- renderUI({
    req(published_overview_active(),input$map_marker!="COI")
    count <- nrow(overview_rows())
    if(count<=10L) return(NULL)
    pages <- ceiling(count/10L)
    page <- min(overview_page(),pages)
    div(class="atlas-pagination",
        actionButton("overview_previous","Previous",class="btn-outline-secondary btn-sm",disabled=if(page==1L) "disabled" else NULL),
        span(paste0("Page ",page," of ",pages," · ",count," mapped combinations")),
        actionButton("overview_next","Next",class="btn-outline-secondary btn-sm",disabled=if(page==pages) "disabled" else NULL))
  })
  outputOptions(output,"primer_overview_paging",suspendWhenHidden=FALSE)
  overview_selected_pair <- reactive({
    ids <- overview_inspector_rows()$pair_id
    current <- overview_clicked_pair() %||% input$overview_evidence_pair
    if(length(current)==1L && current %in% ids) current else if(length(ids)) ids[1L] else NULL
  })
  overview_inspector_rows <- reactive({
    if(identical(input$map_marker,"ITS_FUNGAL")) fungal_builder_result()$selected_pairs else overview_rows()
  })
  output$primer_overview_context <- renderUI({
    req(published_overview_active())
    if(identical(input$map_marker,"COI")) return(NULL)
    rows <- overview_rows()
    if(bird_12s_active()) {
      data <- bird_12s_data()
      return(p(class="atlas-context-line",strong(nrow(rows), "published assays"),
        " · Gallus gallus (",tags$a(href="https://www.ncbi.nlm.nih.gov/nuccore/NC_001323.1",
          target="_blank",rel="noopener",data$marker$coordinate_reference),")",
        " · ruler starts at base 1 of 12S.",
        if(nrow(data$unmapped)) paste0(" ",nrow(data$unmapped)," published assays lack a unique product on this reference.")))
    }
    if(identical(input$map_marker,"ITS_FUNGAL")) {
      data <- fungal_overview_data()
      result <- fungal_builder_result()
      filtered_count <- max(0L,nrow(result$selected_pairs)-nrow(rows)-nrow(result$unmapped_pairs))
      return(p(class="atlas-context-line",strong(length(fungal_builder_forward())," forward × ",length(fungal_builder_reverse()),
          " reverse = ",nrow(result$selected_pairs)," requested combinations"),
          " · ",nrow(rows)," mapped · ",filtered_count," outside current filters · ",nrow(result$unmapped_pairs)," without a verified product on this reference.",
          br(),data$accession," · raw bp including primers. Select a lane or open All requested combinations."))
    }
    p(class="atlas-context-line",strong(nrow(rows)," mapped combinations"),
        " · reference bases; product lengths include both primers.")
  })
  outputOptions(output,"primer_overview_context",suspendWhenHidden=FALSE)
  output$primer_overview_inspector_controls <- renderUI({
    rows <- overview_inspector_rows()
    if(!nrow(rows)) return(p("Choose at least one forward and one reverse primer to inspect their combinations."))
    selectizeInput("overview_evidence_pair","Primer combination",setNames(rows$pair_id,rows$pair_label),selected=isolate(overview_selected_pair()))
  })
  observeEvent(input$primer_overview_pair_click, {
    pair <- input$primer_overview_pair_click$pair
    if(length(pair)==1L && pair %in% overview_inspector_rows()$pair_id) {
      overview_clicked_pair(pair)
      updateSelectizeInput(session,"overview_evidence_pair",selected=pair)
      session$sendCustomMessage("primer-overview-inspect",list(pair=pair))
      if(identical(input$map_marker,"ITS_FUNGAL")) {
        set_fungal_overview_evidence(pair,input$primer_overview_pair_click$nonce)
        if(pair %in% fungal_workspace$snapshot()$pairs$pair_id)
          fungal_explorer_context(list(pair=pair,version=fungal_workspace$snapshot()$manifest$id,
              nonce=input$primer_overview_pair_click$nonce))
      }
    }
  })
  observeEvent(input$overview_evidence_pair, {
    pair <- input$overview_evidence_pair
    if(length(pair)==1L && pair %in% overview_inspector_rows()$pair_id) {
      overview_clicked_pair(pair)
      if(identical(input$map_marker,"ITS_FUNGAL"))
        set_fungal_overview_evidence(pair,pair)
    }
  },ignoreInit=TRUE)
  observeEvent(input$primer_overview_inspector_open, {
    pair <- overview_selected_pair()
    if(identical(input$map_marker,"ITS_FUNGAL") && length(pair)==1L)
      set_fungal_overview_evidence(pair,input$primer_overview_inspector_open$nonce)
  })
  primerAlignmentExportServer("fungal_atlas_alignment", reactive({
    if (!identical(input$map_marker, "ITS_FUNGAL")) return(NULL)
    selected <- fungal_overview_evidence()
    snapshot <- fungal_workspace$snapshot()
    if (is.null(selected) || !identical(selected$version, snapshot$manifest$id)) return(NULL)
    tryCatch(primer_alignment_atlas_study(snapshot, fungal_builder_result(), selected$pair,
      fungal_overview_reference(), primer_publication_citations),
      error = function(e) list(reason = conditionMessage(e)))
  }))
  fungal_requested_table <- reactive({
    result <- fungal_builder_result()
    rows <- result$selected_pairs
    if(!nrow(rows)) return(rows)
    observed <- result$pair_sequences[result$pair_sequences$accession==fungal_overview_reference(),,drop=FALSE]
    current <- match(rows$pair_id,observed$pair_id)
    bp <- observed$amplicon_bp[current]
    status <- observed$status[current]
    uncertain <- observed$length_status[current] %in% "unknown_source_gap"
    included <- rows$pair_id %in% overview_rows()$pair_id
    rows$display_length <- ifelse(uncertain,paste(format(bp,trim=TRUE),"encoded"),
      ifelse(is.finite(bp),format(bp,trim=TRUE),"Unresolved"))
    rows$display_status <- ifelse(uncertain,"Physical length and platform fit unresolved",
      ifelse(included,"In the map",ifelse(status %in% "scorable","Outside current filters",
        ifelse(is.na(status),"Evidence unavailable",gsub("_"," ",status,fixed=TRUE)))))
    rows$publication_evidence <- vapply(rows$evidence_status,fungal_evidence_label,character(1))
    rows$accession <- fungal_overview_reference()
    rows$version_id <- fungal_workspace$snapshot()$manifest$id
    rows[,c("pair_id","pair_label","forward_primer","reverse_primer","display_length",
      "display_status","publication_evidence","accession","version_id"),drop=FALSE]
  })
  output$fungal_requested_csv <- downloadHandler(
    filename=function() paste0("fungal-combinations-",fungal_overview_reference(),".csv"),contentType="text/csv",
    content=function(file) {
      req(identical(input$map_marker,"ITS_FUNGAL"),nrow(fungal_requested_table())>0L)
      write.csv(fungal_requested_table(),file,row.names=FALSE,na="",fileEncoding="UTF-8")
    })
  output$fungal_builder_combination_table <- renderUI({
    rows <- fungal_requested_table()
    if(!nrow(rows)) return(p(class="fungal-builder-summary","Choose a forward and a reverse primer. Their combinations will appear here."))
    div(class="fungal-builder-table-wrap",
      downloadButton("fungal_requested_csv","All combinations CSV",class="btn-outline-secondary btn-sm"),
      tags$table(class="fungal-builder-table",
      tags$thead(tags$tr(tags$th("Combination"),tags$th("Product bp"),tags$th("Map status"),tags$th("Publication evidence"))),
      tags$tbody(lapply(seq_len(nrow(rows)),function(i) tags$tr(
        tags$td(tags$button(type="button",class="pair-inspect",`data-pair-input`="primer_overview_pair_click",`data-pair-id`=rows$pair_id[i],rows$pair_label[i])),
        tags$td(rows$display_length[i]),
        tags$td(rows$display_status[i]),
        tags$td(rows$publication_evidence[i]))))))
  })
  output$fungal_builder_oligo_evidence <- renderUI({
    pair <- overview_selected_pair()
    rows <- fungal_overview_data()$primers
    # The focused map may exclude this pair. Resolve its source identities from
    # the complete selected combination's working catalog instead.
    snapshot <- fungal_builder_result()$working_snapshot
    definition <- snapshot$pairs[snapshot$pairs$pair_id==pair,,drop=FALSE]
    if(nrow(definition)!=1L) return(NULL)
    div(class="fungal-oligo-evidence",lapply(c("forward","reverse"),function(direction) {
      row <- .fungal_overview_component(snapshot,definition,direction)
      if(is.null(row)) return(div("Component source evidence unavailable."))
      derived <- identical(.fungal_overview_text(row,"orientation_origin"),"derived_reverse_complement")
      source_row <- row
      if(derived) {
        parent <- snapshot$frozen_component_catalog[snapshot$frozen_component_catalog$catalog_id==.fungal_overview_text(row,"parent_catalog_id"),,drop=FALSE]
        if(nrow(parent)==1L) source_row <- parent
      }
      reference <- .fungal_overview_text(source_row,"reference","Original citation unavailable")
      url <- .fungal_overview_text(row,"primary_reference_url",.fungal_overview_text(row,"source_url"))
      bibliography <- primer_publication_citations[primer_publication_citations$primary_reference_key==
        .fungal_overview_text(row,"primary_reference_key"),,drop=FALSE]
      if(nrow(bibliography)==1L) url <- bibliography$url
      div(strong(if(direction=="forward") "Forward · " else "Reverse · ",row$primer_name),
        p(tags$code(row$sequence)," · 5′→3′"),
        if(derived)
          p("Derived reverse complement of ",.fungal_overview_text(row,"parent_primer_name"),
            " (",.fungal_overview_text(row,"parent_direction"),
            "). The cited paper describes the original primer. This reversed variant is a computational candidate."),
        if(derived) p("Original oligo: ",tags$code(.fungal_overview_text(row,"parent_sequence"))," · 5′→3′"),
        if(nzchar(.fungal_overview_text(row,"parent_noncanonical_symbols"))) p(.fungal_overview_text(row,"sequence_derivation_note")),
        p(if(derived) "Parent catalog target note: " else "Catalog target note: ",.fungal_overview_text(source_row,"target","Not reported")),
        if(nzchar(.fungal_overview_text(source_row,"remarks"))) p(.fungal_overview_text(source_row,"remarks")),
        if(nzchar(url)) tags$a(href=url,target="_blank",rel="noopener",if(derived) "Parent source: " else "",reference) else p(reference))
    }))
  })
  observeEvent(input$fungal_builder_open_fit,{
    pair <- overview_selected_pair()
    if(length(pair)!=1L) return()
    request <- set_fungal_overview_evidence(pair,input$fungal_builder_open_fit)
    if(is.null(request)) return()
    fungal_unite_fit_context(list(request=request,catalog=fungal_builder_variants()))
    updateRadioButtons(session,"fit_marker",selected="ITS_FUNGAL")
    updateRadioButtons(session,"fungal_fit_source",selected="UNITE")
    updateNavbarPage(session,"main_nav",selected="fit")
  })
  output$fungal_publication_taxon_control <- renderUI({
    data <- fungal_builder_broad_data(input[["unite_explorer-version"]])
    if(is.null(data)) return(p("Broad taxonomic reference evidence is unavailable."))
    rank <- input$fungal_publication_rank %||% "class"
    groups <- unite_reference_groups(data,rank=rank)
    choices <- c("All retained UNITE references"="ALL",setNames(groups$group_id,paste0(groups$taxon," · ",groups$n_selected," references")))
    selected <- isolate(input$fungal_publication_taxon)
    if(is.null(selected) || !selected %in% choices) selected <- "ALL"
    selectizeInput("fungal_publication_taxon","Evidence scope for the table",choices,selected=selected)
  })
  output$fungal_publication_png_control <- renderUI({
    if(requireNamespace("rsvg",quietly=TRUE)) downloadButton("fungal_download_png","Primer figure (PNG)",class="btn-outline-secondary btn-sm")
  })
  fungal_publication_build <- function() {
    result <- fungal_builder_result()
    req(nrow(result$selected_pairs)>0L)
    broad <- fungal_builder_broad_data(input[["unite_explorer-version"]])
    rank <- input$fungal_publication_rank %||% "class"
    group <- input$fungal_publication_taxon %||% "ALL"
    broad_evidence <- NULL
    if(!is.null(broad)) {
      summaries <- lapply(result$selected_pairs$pair_id,function(id) {
        if(!id %in% broad$pairs$pair_id) return(NULL)
        fit <- unite_reference_pair_fit(broad,id,rank=rank)
        rows <- fit$summary
        if(group!="ALL") rows <- rows[rows$group_id==group,,drop=FALSE]
        if(!nrow(rows)) return(NULL)
        if(group=="ALL") {
          counts <- c("n_selected","n_exact_products","n_single_sites","n_no_exact_sites","n_unresolved","n_unavailable","n_withheld")
          rows <- as.data.frame(lapply(rows[counts],sum),stringsAsFactors=FALSE)
          rows$group_id <- "ALL"; rows$taxon <- "All retained UNITE references"
        }
        rows$pair_id <- id; rows$version_id <- broad$manifest$id; rows$rank <- rank
        rows
      })
      summary <- bind_rows(summaries)
      broad_evidence <- list(summary=summary,details=NULL,
        metadata=list(version_id=broad$manifest$id,rank=rank,group_id=group,
          source_doi=broad$manifest$source_doi,n_selected=if(nrow(summary)) summary$n_selected[1L] else NA_integer_))
    }
    context <- fungal_publication_context(result$working_snapshot,pair_ids=result$selected_pairs$pair_id,
      accession=fungal_overview_reference(),broad_evidence=broad_evidence,
      filters=list(minbp=fungal_builder_length_range()[1L],maxbp=fungal_builder_length_range()[2L],
        platform=input$primer_overview_platform %||% "ALL",evidence=input$fungal_builder_evidence %||% "ALL",
        figure_pair_ids=overview_rows()$pair_id,region=input$primer_overview_region %||% "ITS"),
      region=input$primer_overview_region %||% "ITS",domain=fungal_overview_data()$domain,
      title=input$fungal_publication_title %||% "Fungal primer combinations",citation_lookup=primer_publication_citations)
    primer_publication_export(context)
  }
  fungal_publication_filename <- function(extension) paste0(fungal_workspace$snapshot()$manifest$id,"-primer-combinations.",extension)
  output$fungal_download_figure <- downloadHandler(filename=function() fungal_publication_filename("svg"),
    content=function(file) primer_publication_write(fungal_publication_build(),file,"svg"),contentType="image/svg+xml")
  output$fungal_download_png <- downloadHandler(filename=function() fungal_publication_filename("png"),
    content=function(file) primer_publication_write(fungal_publication_build(),file,"png"),contentType="image/png")
  output$fungal_download_table <- downloadHandler(filename=function() fungal_publication_filename("csv"),
    content=function(file) primer_publication_write(fungal_publication_build(),file,"csv"),contentType="text/csv")
  output$fungal_download_print_table <- downloadHandler(filename=function() fungal_publication_filename("html"),
    content=function(file) primer_publication_write(fungal_publication_build(),file,"html"),contentType="text/html")
  output$fungal_download_package <- downloadHandler(filename=function() fungal_publication_filename("zip"),
    content=function(file) {
      exported <- fungal_publication_build()
      staging <- tempfile("primer-publication-"); dir.create(staging)
      on.exit(unlink(staging,recursive=TRUE),add=TRUE)
      for(format in c("svg","csv","html","caption","methods","citations")) {
        extension <- if(format %in% c("caption","methods","citations")) "txt" else format
        filename <- if(format %in% c("caption","methods","citations")) paste0(format,".txt") else paste0("primer-combinations.",extension)
        primer_publication_write(exported,file.path(staging,filename),format)
      }
      if(requireNamespace("rsvg",quietly=TRUE)) primer_publication_write(exported,file.path(staging,"primer-combinations.png"),"png")
      write.csv(fungal_builder_result()$selected_pairs,file.path(staging,"requested-pairs.csv"),row.names=FALSE,na="")
      write.csv(fungal_builder_result()$pair_sequences,file.path(staging,"long-rDNA-template-evidence.csv"),row.names=FALSE,na="")
      if(unite_explorer_workspace$available() && unite_explorer_workspace$mode()=="alignment") {
        alignment <- unite_explorer_workspace$alignment()
        if(length(alignment$alignment)) {
          writeLines(unlist(lapply(seq_along(alignment$alignment),function(i) c(paste0(">",names(alignment$alignment)[i]),alignment$alignment[i])),use.names=FALSE),
            file.path(staging,"displayed-regional-alignment.fasta"))
          figure <- primer_publication_alignment_export(unite_explorer_workspace$window(),
            region=input[["unite_explorer-region"]] %||% "ITS1",group=unite_explorer_workspace$alignment_group(),
            version=unite_explorer_workspace$data()$manifest$id,source_doi=unite_explorer_workspace$data()$manifest$source_doi,
            pair=overview_selected_pair())
          writeLines(figure$svg,file.path(staging,"regional-alignment.svg"))
          writeLines(figure$caption,file.path(staging,"regional-alignment-caption.txt"))
        }
      }
      zip::zipr(file,files=list.files(staging,full.names=TRUE),root=staging,include_directories=FALSE)
    },contentType="application/zip")
  observeEvent(input$overview_open_fit, {
    req(identical(input$map_marker, "COI"))
    open_coi_mismatch(overview_selected_pair())
  })
  read_order_position_scores <- function(pair_id) coi_read_order_position_scores(pair_id, coi_reference_current())
  read_pair_sequence_evidence <- function(pair_id) coi_read_pair_sequence_evidence(pair_id, coi_reference_current())
  output$coi_start_reference_status <- renderUI(span(coi_reference_status(coi_reference_current())))
  output$coi_fit_reference_status <- renderUI({
    reference <- coi_reference_current()
    cohort <- switch(reference$mode,
      full_release = "Full retained COI cohort",
      full_local = "Full retained COI cohort",
      published_scores_legacy_preview = "Published COI score overview",
      "Legacy COI consensus cohort")
    tags$details(class = "coi-fit-disclosure",
      tags$summary(cohort, " · ", reference$version),
      p(class = "atlas-context-line mb-0", coi_reference_status(reference)))
  })
  output$coi_method_reference_status <- renderUI(p(coi_reference_status(coi_reference_current())))
  observeEvent(coi_reference_current(), {
    reference <- coi_reference_current()
    target <- isolate(input$custom_target_order)
    choices <- c("Not specified" = "__NONE__", names(reference$alignments))
    updateSelectInput(session, "custom_target_order", choices = choices,
      selected = if (!is.null(target) && target %in% choices) target else "__NONE__")
    order <- isolate(input$detail_order)
    choices <- sort(unique(c(reference$overview$order, "Acari", "Collembola")))
    updateSelectInput(session, "detail_order", choices = choices,
      selected = if (!is.null(order) && order %in% choices) order else choices[1L])
  }, ignoreInit = FALSE)
  navigate_from <- function(button, destination) {
    observeEvent(input[[button]], {
      updateNavbarPage(session, "main_nav", selected = destination)
    })
  }
  navigate_from("go_find", "find")
  navigate_from("question_search", "thermal")
  open_region_tab <- function(tab) {
    updateNavbarPage(session, "main_nav", selected = "regions")
    bslib::nav_select("region_tabs", selected = tab, session = session)
  }
  observeEvent(input$question_regions, open_region_tab("Lineages"))
  if (!is.null(gap_review)) observeEvent(input$question_gaps, open_region_tab("Family gaps"))
  if (!is.null(origin_review)) {
    observeEvent(input$question_origins, open_region_tab("Specimen map"))
    observeEvent(input$question_aquatic, open_region_tab("Aquatic"))
  }
  observeEvent(input$question_pilot, open_region_tab("Primer pilot"))
  open_coi_heatmap <- function() {
    updateRadioButtons(session, "fit_marker", selected = "COI")
    updateNavbarPage(session, "main_nav", selected = "fit")
  }
  observeEvent(input$go_fit, open_coi_heatmap())
  observeEvent(input$question_fit, open_coi_heatmap())
  observeEvent(input$go_fungal_fit, {
    updateRadioButtons(session, "fit_marker", selected = "ITS_FUNGAL")
    updateRadioButtons(session, "fungal_fit_source", selected = "UNITE")
    updateNavbarPage(session, "main_nav", selected = "fit")
  })
  observeEvent(input$go_fungal_fit_library, {
    updateRadioButtons(session, "fit_marker", selected = "ITS_FUNGAL")
    updateRadioButtons(session, "fungal_fit_source", selected = "NCBI")
    updateNavbarPage(session, "main_nav", selected = "fit")
  })
  observeEvent(input$go_fungal_library, {
    updateRadioButtons(session, "lineage_organism", selected = "FUNGI")
    updateSelectInput(session, "lineage_marker", selected = "ITS_FUNGAL")
  })
  observeEvent(input$go_coi_library, {
    updateRadioButtons(session, "lineage_organism", selected = "ALL")
    updateSelectInput(session, "lineage_marker", selected = "COI")
  })
  output$fungal_library_context <- renderUI({
    data <- fungal_fit_workspace$snapshot()
    tagList(h3("Fungal reference records"), p(class = "atlas-context-line",
        paste(length(data$sequences), "retained templates ·", data$manifest$label)))
  })
  output$fungal_library_records <- renderDT({
    data <- fungal_fit_workspace$snapshot()$taxonomy
    columns <- intersect(c("accession", "organism", "phylum", "class", "order", "family", "length_bp"), names(data))
    data <- data[, columns, drop = FALSE]
    labels <- c(accession = "Accession", organism = "Organism", phylum = "Phylum", class = "Class",
        order = "Order", family = "Family", length_bp = "Encoded reference length (bp)")
    names(data) <- unname(labels[names(data)])
    datatable(data, rownames = FALSE, escape = TRUE, options = list(pageLength = 10, scrollX = TRUE), class = "compact stripe nowrap")
  })
  output$download_fungal_library <- downloadHandler(filename = function() paste0(fungal_fit_workspace$snapshot()$manifest$id, "-reference-metadata.csv"),
      content = function(file) {
        data <- fungal_fit_workspace$snapshot()
        rows <- data$taxonomy
        rows$snapshot_id <- data$manifest$id
        write.csv(rows, file, row.names = FALSE, na = "")
      })
  observeEvent(input[["fungal-open_fit"]], {
    pair <- fungal_workspace$active_pair()
    if (nrow(pair) != 1L || is.na(pair$pair_id) || !nzchar(pair$pair_id)) {
      showNotification("Choose a primer combination before checking its taxonomic fit.", type = "message", id = "fungal-fit-selection")
      return(invisible(NULL))
    }
    fungal_fit_context(list(version = fungal_workspace$snapshot()$manifest$id,
      pair = pair$pair_id, nonce = input[["fungal-open_fit"]]))
    updateRadioButtons(session, "fit_marker", selected = "ITS_FUNGAL")
    updateRadioButtons(session, "fungal_fit_source", selected = "NCBI")
    updateNavbarPage(session, "main_nav", selected = "fit")
  })
  observeEvent(input[["fungal_fit-open_explorer"]], {
    fungal_explorer_context(list(version = fungal_fit_workspace$snapshot()$manifest$id,
      pair = fungal_fit_workspace$selected_pair(), nonce = input[["fungal_fit-open_explorer"]]))
    open_explorer_marker("ITS_FUNGAL", "FUNGI")
  })
  navigate_from("go_regions", "regions")
  navigate_from("go_taxa", "taxa")
  navigate_from("go_sources", "sources")
  map_navigation_marker <- reactiveVal(NULL)
  previous_map_group <- reactiveVal(NULL)
  explorer_marker_rows <- function(group) atlas_target_marker_options(
    group,marker_registry,marker_organism_groups,include_planned=TRUE)
  marker_choice_labels <- function(rows) {
    setNames(
      rows$marker_id,
      paste0(
        rows$display_name,
        ifelse(rows$status == "pilot", " · pilot", "")
      )
    )
  }
  default_map_pairs <- function(marker_id) {
    switch(
      marker_id,
      COI = c(
        "MCO", "LERAY_XT", "ZBJ_ART", "FWH2", "BF2_BR2",
        "ANML", "BEEPRIME", "NOSPID", "NOSPI2_LAURELIN"
      ),
      `18S` = c(
        "PR2_18S_008", "PR2_18S_017",
        "PR2_18S_027", "PR2_18S_040"
      ),
      pair_meta$pair_id[pair_meta$marker_id == marker_id]
    )
  }
  arthropod_off_target_ids <- catalog_claims |>
    filter(
      expanded_reference_role == "off_target_only",
      grepl("Arthropod", contrast_taxa, ignore.case = TRUE)
    ) |>
    pull(pair_id) |>
    unique()
  label_pair_usage <- function(rows) {
    off_target <- rows$pair_id %in% arthropod_off_target_ids
    rows$pair_label[off_target] <- paste0(
      rows$pair_label[off_target], " · ", rows$target[off_target],
      " target; arthropod off-target check only"
    )
    rows
  }
  pair_choices_for_marker <- function(marker_id, group_id = input$map_organism,
                                      apply_filters = TRUE) {
    rows <- pair_meta |>
      filter(marker_id == !!marker_id) |>
      arrange(pair_start, pair_label) |>
      label_pair_usage()
    group_filter_active <- !is.null(group_id) && (
      (identical(marker_id, "COI") && group_id %in% c("ARTHROPODS", "FISH", "METAZOA")) ||
        (identical(marker_id, "18S") && group_id == "FUNGI")
    )
    if (group_filter_active) {
      group_rows <- pair_organisms |> filter(group_id == !!group_id)
      rows <- rows |> filter(pair_id %in% group_rows$pair_id)
      scope_index <- match(rows$pair_id, group_rows$pair_id)
      scope <- group_rows$community_scope[scope_index]
      scope <- paste0(
        scope,
        ifelse(group_rows$evidence_status[scope_index] == "published use", "",
               paste0("; ", group_rows$evidence_status[scope_index]))
      )
      rows$pair_label <- paste0(rows$pair_label, " · ", scope)
    }
    if (apply_filters) {
      eligible <- filter_pair_facets(
        rows$pair_id, primer_facets,
        list(
          application = input$application_filter,
          environment = input$environment_filter,
          design_intent = input$intent_filter
        )
      )
      rows <- rows |> filter(pair_id %in% eligible)
    }
    setNames(rows$pair_id, rows$pair_label)
  }
  update_pair_selector <- function(marker_id, choices, selected) {
    if (identical(marker_id, "ITS_FUNGAL")) {
      return(invisible(NULL))
    } else if (identical(marker_id, "18S")) {
      updateSelectizeInput(
        session, "pair_select_18s", choices = choices,
        selected = selected, server = FALSE
      )
    } else {
      updateCheckboxGroupInput(
        session, "pair_select", choices = choices, selected = selected
      )
    }
  }
  open_18s_pilot <- function() {
    # Keep the requested marker through the asynchronous organism-input update.
    # A previous arthropod scope otherwise supplies only COI marker choices.
    map_navigation_marker(if (identical(input$map_organism, "ALL")) NULL else "18S")
    updateSelectInput(session, "map_organism", selected = "ALL")
    updateSelectInput(session, "map_marker", choices = atlas_target_marker_choices(explorer_marker_rows("ALL")), selected = "18S")
    updateSelectInput(session, "application_filter", selected = character())
    updateSelectInput(session, "environment_filter", selected = character())
    updateSelectInput(session, "intent_filter", selected = character())
    updateSelectInput(session, "map_sort", selected = "binding_site")
    choices <- pair_choices_for_marker("18S", "ALL", apply_filters = FALSE)
    update_pair_selector("18S", choices, intersect(default_map_pairs("18S"), unname(choices)))
    bp <- range(pair_meta$aligned_amplicon_bp[pair_meta$marker_id == "18S"], na.rm = TRUE)
    limits <- c(max(20, floor(bp[1] / 10) * 10), ceiling(bp[2] / 10) * 10)
    updateSliderInput(session, "amplicon_range", min = limits[1], max = limits[2], value = limits)
    session$sendCustomMessage("primer-map-shortcut", list(marker = "18S", group = "ALL"))
    updateNavbarPage(session, "main_nav", selected = "find")
  }
  navigate_to_18s_from <- function(button) {
    observeEvent(input[[button]], open_18s_pilot())
  }
  navigate_to_18s_from("go_18s")
  navigate_to_18s_from("go_18s_start")
  navigate_to_18s_from("question_pr2")
  observeEvent(input$question_fungi, open_explorer_marker("ITS_FUNGAL", "FUNGI"))
  open_explorer_marker <- function(marker, group = "ALL") {
    map_navigation_marker(if (identical(input$map_organism, group)) NULL else marker)
    updateSelectInput(session, "map_organism", selected = group)
    rows <- explorer_marker_rows(group)
    updateSelectInput(session, "map_marker", choices = atlas_target_marker_choices(rows), selected = marker)
    for (id in c("application_filter", "environment_filter", "intent_filter")) {
      updateSelectInput(session, id, selected = character())
    }
    if (identical(marker, "COI")) {
      choices <- pair_choices_for_marker(marker, group, apply_filters = FALSE)
      update_pair_selector(marker, choices, intersect(default_map_pairs(marker), unname(choices)))
    }
    session$sendCustomMessage("primer-map-shortcut", list(marker = marker, group = group))
    updateNavbarPage(session, "main_nav", selected = "find")
  }
  observeEvent(input$go_coi_explore, open_explorer_marker("COI","ARTHROPODS"))
  observeEvent(input$go_fish_explore, open_explorer_marker("12S_MT","FISH"))
  observeEvent(input$go_coi_map, open_explorer_marker("COI"))
  observeEvent(input$go_fungal_explore, {
    open_explorer_marker("ITS_FUNGAL", "FUNGI")
  })
  observeEvent(input$go_fungal_map, open_explorer_marker("ITS_FUNGAL", "FUNGI"))
  output$pair_selector_ui <- renderUI({
    tagList(
      conditionalPanel(
        condition = "input.map_marker == 'COI'",
        checkboxGroupInput(
          "pair_select", "Assays shown on the map",
          choices = pair_choices_for_marker("COI", "ALL", apply_filters = FALSE),
          selected = default_map_pairs("COI")
        )
      ),
      conditionalPanel(
        condition = "input.map_marker == '18S'",
        selectizeInput(
        "pair_select_18s", "Documented 18S combinations on map",
        choices = pair_choices_for_marker("18S", "ALL", apply_filters = FALSE),
        selected = default_map_pairs("18S"), multiple = TRUE,
        options = list(
          placeholder = "Search primer names or add a combination",
          maxItems = 25,
          plugins = list("remove_button")
        )
        )
      ),
      conditionalPanel(
        condition = "input.map_marker == 'ITS_FUNGAL'",
        div(class = "callout tiny",
            strong("ITS pairs are controlled by the primer checkboxes above the map. "),
            "Use Select all or Clear here as shortcuts.")
      )
    )
  })
  # These inputs drive the visible map even while its filter sidebar is closed.
  outputOptions(output, "pair_selector_ui", suspendWhenHidden = FALSE)
  selected_map_pairs <- reactive({
    if (identical(input$map_marker, "ITS_FUNGAL")) {
      its_filtered_pair_ids()
    } else if (identical(input$map_marker, "18S")) {
      input$pair_select_18s
    } else {
      input$pair_select
    }
  })
  output$data_status <- renderUI({
    if (isTRUE(coi_reference_current()$state$stale)) {
      div(class = "callout tiny m-2", strong("Stale-data notice: "), "R2 was unavailable, so the repository-pinned successful release is active.")
    }
  })
  output$map_marker_guidance <- renderUI(marker_guidance_ui(input$map_organism))
  output$lineage_marker_guidance <- renderUI(marker_guidance_ui(input$lineage_organism))
  observeEvent(input$map_organism, {
    rows <- explorer_marker_rows(input$map_organism)
    if (!nrow(rows)) rows <- explorer_marker_rows("ALL")
    requested <- isolate(map_navigation_marker())
    selected <- atlas_target_marker_selection(rows,current=isolate(input$map_marker),requested=requested,
      group_changed=!identical(isolate(previous_map_group()),input$map_organism))
    previous_map_group(input$map_organism)
    updateSelectInput(
      session, "map_marker",
      choices = atlas_target_marker_choices(rows), selected = selected
    )
    if (identical(selected, requested)) map_navigation_marker(NULL)
    if (selected %in% c("COI", "18S")) {
      opening_18s <- identical(requested, "18S") && identical(input$map_organism, "ALL")
      choices <- pair_choices_for_marker(selected, input$map_organism, apply_filters = !opening_18s)
      pair_selection <- if (opening_18s) {
        intersect(default_map_pairs("18S"), unname(choices))
      } else unname(choices)
      update_pair_selector(selected, choices, pair_selection)
    }
  }, ignoreInit = FALSE)
  observeEvent(input$lineage_organism, {
    rows <- marker_rows_for_organism(input$lineage_organism, released_only = TRUE)
    if (!nrow(rows)) rows <- released_marker_rows
    selected <- if (!is.null(input$lineage_marker) && input$lineage_marker %in% rows$marker_id) {
      input$lineage_marker
    } else {
      rows$marker_id[1]
    }
    updateSelectInput(
      session, "lineage_marker",
      choices = marker_choice_labels(rows), selected = selected
    )
  }, ignoreInit = FALSE)
  observeEvent(input$select_all, {
    if (identical(input$map_marker, "ITS_FUNGAL")) {
      updateCheckboxGroupInput(session, "its_combo_forward", selected = its_all_forward)
      updateCheckboxGroupInput(session, "its_combo_reverse", selected = its_all_reverse)
      return()
    }
    # Bulk actions change the value only. Rebuilding the options here would
    # reset the sorted labels and scroll position, even on a no-op click.
    choices <- sorted_pair_choices()$pair_id
    update_pair_selector(input$map_marker, NULL, choices)
  })
  observeEvent(input$clear_all, {
    if (identical(input$map_marker, "ITS_FUNGAL")) {
      updateCheckboxGroupInput(session, "its_combo_forward", selected = character())
      updateCheckboxGroupInput(session, "its_combo_reverse", selected = character())
      return()
    }
    update_pair_selector(input$map_marker, NULL, character())
  })
  observeEvent(input$reset_map_facets, {
    updateSelectInput(session, "application_filter", selected = character())
    updateSelectInput(session, "environment_filter", selected = character())
    updateSelectInput(session, "intent_filter", selected = character())
  })

  custom_location <- reactiveVal(NULL)
  # Compare form state with the last attempt without modifying saved diagnostics.
  custom_form <- reactive(list(
    marker = input$custom_marker, name = input$custom_pair_name,
    forward = input$custom_forward, reverse = input$custom_reverse,
    expected = input$custom_expected_amplicon,
    order = if (identical(input$custom_marker, "COI")) input$custom_target_order
  ))
  checked_form <- reactiveVal(NULL)
  checked_id <- reactiveVal(NULL)
  custom_orientation_pending <- reactiveVal(NULL)
  custom_pair_collection <- reactiveVal(list())
  custom_pair_counter <- reactiveVal(0L)
  selected_custom_id <- reactiveVal(NULL)
  its_catalog_pending <- reactiveVal(NULL)
  archived_coi_custom_pairs <- reactiveVal(list())
  custom_cohort_version <- reactiveVal(isolate(coi_reference_current()$version))
  coi_custom_refresh_observer <- observeEvent(coi_reference_current()$version, {
    version <- coi_reference_current()$version
    if (identical(isolate(custom_cohort_version()), version)) return()
    collection <- isolate(custom_pair_collection())
    old_coi <- vapply(collection, function(pair) identical(pair$marker_id, "COI"), logical(1))
    if (any(old_coi)) {
      archived_coi_custom_pairs(c(isolate(archived_coi_custom_pairs()), collection[old_coi]))
      custom_pair_collection(collection[!old_coi])
      if (isTRUE(isolate(selected_custom_id()) %in% names(collection)[old_coi])) selected_custom_id(NULL)
      location <- isolate(custom_location())
      if (!is.null(location) && identical(location$marker_id, "COI")) custom_location(NULL)
      showNotification("COI references were updated. Add your custom COI pair again to score it against the new cohort; your primer inputs are preserved.", duration = 12)
    }
    custom_cohort_version(version)
  }, ignoreInit = FALSE, priority = 1000)
  observeEvent(input$map_marker, {
    marker_id <- input$map_marker
    marker_pairs <- pair_meta |> filter(marker_id == !!marker_id)
    choices <- pair_choices_for_marker(marker_id)
    selected <- if (marker_id %in% c("COI", "18S") &&
                    !is.null(input$map_organism) && input$map_organism != "ALL") {
      unname(choices)
    } else {
      intersect(default_map_pairs(marker_id), unname(choices))
    }
    if (!identical(marker_id, "ITS_FUNGAL")) {
      update_pair_selector(marker_id, choices, selected)
    }
    if (nrow(marker_pairs)) {
      range <- range(marker_pairs$aligned_amplicon_bp, na.rm = TRUE)
      updateSliderInput(
        session, "amplicon_range",
        min = max(20, floor(range[1] / 10) * 10),
        max = ceiling(range[2] / 10) * 10,
        value = c(max(20, floor(range[1] / 10) * 10), ceiling(range[2] / 10) * 10)
      )
    }
    if (marker_id %in% c("COI", "ITS_FUNGAL")) {
      updateSelectInput(session, "custom_marker", selected = marker_id)
    }
    if (identical(marker_id, "18S")) {
      updateSelectInput(session, "application_filter", selected = character())
      updateSelectInput(session, "environment_filter", selected = character())
      updateSelectInput(session, "intent_filter", selected = character())
    }
    if (marker_id != "COI") updateSelectInput(session, "map_sort", selected = "binding_site")
  }, ignoreInit = FALSE)

  output$map_card_title <- renderUI({
    if(identical(input$map_marker,"COI")) "COI primer overview"
    else if(bird_12s_active()) "Birds · 12S primer overview"
    else if(identical(input$map_marker,"ITS_FUNGAL")) "Fungal rDNA"
    else "Primer combinations and binding sites"
  })

  its_member_choices <- function(direction) {
    rows <- its_documented_members |>
      filter(direction == !!direction) |>
      mutate(label = paste0(
        primer_name, " · ", coalesce(gene_locus, "region not reported"),
        " · ", coalesce(target, "target not reported")
      ))
    setNames(rows$primer_name, rows$label)
  }
  its_all_forward <- unname(its_member_choices("forward"))
  its_all_reverse <- unname(its_member_choices("reverse"))
  its_filtered_pair_ids <- reactive({
    selected_forward <- input$its_combo_forward
    selected_reverse <- input$its_combo_reverse
    if (is.null(selected_forward)) selected_forward <- its_all_forward
    if (is.null(selected_reverse)) selected_reverse <- its_all_reverse
    its_documented_pair_index |>
      filter(
        forward_primer %in% selected_forward,
        reverse_primer %in% selected_reverse
      ) |>
      pull(pair_id)
  })

  combination_list_data <- reactive({
    marker_id <- input$map_marker
    if (identical(marker_id, "18S")) {
      mapped_ids <- pr2_map_sets$primer_set_id
      return(pr2_18s_sets |>
        mutate(
          pair_id = sprintf("PR2_18S_%03d", primer_set_id),
          Pair = paste(forward_primer, reverse_primer, sep = " + "),
          Region = coalesce(gene_region, "not reported"),
          Purpose = coalesce(used_for, "not reported"),
          Target = coalesce(specificity, "broad / not specified"),
          `Amplicon (bp)` = ifelse(
            is.na(amplicon_size), "not reported", as.character(amplicon_size)
          ),
          `Original reference` = coalesce(reference, "not reported"),
          Source = ifelse(
            !is.na(doi) & nzchar(doi),
            paste0(
              "<a href=\"https://doi.org/", doi,
              "\" target=\"_blank\" rel=\"noopener\">DOI ↗</a>"
            ),
            "<a href=\"https://app.pr2-primers.org/pr2-primers/\" target=\"_blank\" rel=\"noopener\">PR2 record ↗</a>"
          ),
          `Map status` = ifelse(
            primer_set_id %in% mapped_ids,
            "mapped to FU970071", "listed; coordinates unavailable"
          ),
          Show = ifelse(
            primer_set_id %in% mapped_ids,
            paste0(
              "<button type=\"button\" class=\"pair-list-show\" data-pair=\"",
              pair_id, "\">Show on map</button>"
            ),
            "—"
          )
        ) |>
        select(
          Show, Pair, Region, Purpose, Target, `Amplicon (bp)`,
          `Original reference`, Source, `Map status`
        ))
    }

    pairs <- pair_meta |>
      filter(marker_id == !!marker_id)
    if (identical(marker_id, "ITS_FUNGAL")) {
      pairs <- pairs |> filter(pair_id %in% its_filtered_pair_ids())
    }
    pair_oligos <- primers |>
      filter(pair_id %in% pairs$pair_id) |>
      group_by(pair_id) |>
      summarise(
        `Forward primer` = first(primer_name[direction == "forward"], default = NA_character_),
        `Forward sequence` = first(sequence[direction == "forward"], default = NA_character_),
        `Reverse primer` = first(primer_name[direction == "reverse"], default = NA_character_),
        `Reverse sequence` = first(sequence[direction == "reverse"], default = NA_character_),
        forward_source = first(source_key[direction == "forward"], default = NA_character_),
        reverse_source = first(source_key[direction == "reverse"], default = NA_character_),
        .groups = "drop"
      )
    pairs |>
      left_join(pair_oligos, by = "pair_id") |>
      rowwise() |>
      mutate(
        Show = if (identical(marker_id, "ITS_FUNGAL")) {
          "On map"
        } else {
          paste0(
            "<button type=\"button\" class=\"pair-list-show\" data-pair=\"",
            pair_id, "\">Show on map</button>"
          )
        },
        Pair = pair_label,
        Target = target,
        `Amplicon + primers` = paste0(aligned_amplicon_bp, " bp"),
        Citations = paste(
          unique(na.omit(c(
            citations$short_citation[match(forward_source, citations$key)],
            citations$short_citation[match(reverse_source, citations$key)]
          ))),
          collapse = " + "
        )
      ) |>
      ungroup() |>
      select(
        Show, Pair, `Forward primer`, `Forward sequence`,
        `Reverse primer`, `Reverse sequence`, Target,
        `Amplicon + primers`, Citations
      )
  })

  output$combination_browser_ui <- renderUI({
    req(published_overview_active(),input$map_marker)
    marker_id <- input$map_marker
    count <- if (identical(marker_id, "18S")) {
      nrow(pr2_18s_sets)
    } else {
      sum(pair_meta$marker_id == marker_id)
    }
    tags$details(
      class = "combination-browser",
      open = if (marker_id %in% c("ITS_FUNGAL", "18S")) "open" else NULL,
      tags$summary(
        if (identical(marker_id, "18S")) {
          paste0("Documented 18S combinations (", count, ")")
        } else {
          paste0("Documented primer combinations (", count, ")")
        }
      ),
      div(
        class = "combination-browser-body",
        div(
          class = "callout tiny mb-3",
          if (identical(marker_id, "18S")) {
            tagList(
              strong("This is the combination list. "),
              "It contains all documented 18S sets in PR2-primer 2.1.1. Use Show on map for sets with source-mapped coordinates; unmapped sets remain visible instead of being silently discarded."
            )
          } else if (identical(marker_id, "ITS_FUNGAL")) {
            tagList(
              strong("Choose the primers first. "),
              "The default tab shows the nine oligos used by documented combinations. Deselecting one immediately removes every affected combination from the list and map. The separate All 121 primers tab contains the complete searchable source catalog."
            )
          } else {
            "Search the source-supported combinations, inspect both oligos, and add any row to the map."
          }
        ),
        if (identical(marker_id, "ITS_FUNGAL")) {
          navset_card_tab(
            id = "its_primer_tabs",
            nav_panel(
              "Build combinations",
              h5("1 · Deselect primers to reduce documented combinations"),
              div(
                class = "callout tiny mb-2",
                "All nine pair-forming primers start selected. Uncheck any primer to remove every documented pair that uses it. This filters source-supported combinations only; it does not invent unsupported forward–reverse pairings."
              ),
              layout_columns(
                col_widths = c(6, 6),
                checkboxGroupInput(
                  "its_combo_forward", "Forward primers",
                  choices = its_member_choices("forward"),
                  selected = its_all_forward
                ),
                checkboxGroupInput(
                  "its_combo_reverse", "Reverse primers",
                  choices = its_member_choices("reverse"),
                  selected = its_all_reverse
                )
              ),
              actionButton(
                "its_restore_combo_primers", "Restore all pair-forming primers",
                class = "btn-outline-secondary btn-sm"
              ),
              uiOutput("its_combo_filter_status"),
              h5(class = "mt-3", "2 · Remaining documented combinations"),
              DTOutput("marker_combination_list")
            ),
            nav_panel(
              "All 121 primers",
              h5("Browse individual fungal-marker primers"),
              div(
                class = "callout tiny mb-2",
                strong("The source is broader than ITS alone. "),
                "It includes SSU/18S-, ITS/5.8S-, and LSU/28S-associated primers plus a few other loci. Filter by gene region or search the target, use/limitation, and original-reference columns."
              ),
              selectInput(
                "unite_region_filter", "Gene region",
                choices = c(
                  "All 121 imported primers" = "ALL",
                  "SSU / 18S" = "SSU",
                  "ITS / 5.8S" = "ITS",
                  "LSU / 28S" = "LSU",
                  "Other loci in the source table" = "OTHER"
                ),
                selected = "ALL"
              ),
              DTOutput("its_map_catalog")
            )
          )
        } else {
          DTOutput("marker_combination_list")
        }
      )
    )
  })
  outputOptions(output,"combination_browser_ui",suspendWhenHidden=FALSE)

  output$its_combo_filter_status <- renderUI({
    req(identical(input$map_marker, "ITS_FUNGAL"))
    remaining <- length(its_filtered_pair_ids())
    div(
      class = "tiny mt-2",
      strong(remaining, " of ", length(its_documented_pair_ids), " documented combinations remain. "),
      "The ITS map is synchronized with this primer selection."
    )
  })

  observeEvent(input$its_restore_combo_primers, {
    updateCheckboxGroupInput(
      session, "its_combo_forward",
      choices = its_member_choices("forward"), selected = its_all_forward
    )
    updateCheckboxGroupInput(
      session, "its_combo_reverse",
      choices = its_member_choices("reverse"), selected = its_all_reverse
    )
  })

  output$marker_combination_list <- renderDT({
    datatable(
      combination_list_data(), escape = FALSE, filter = "top",
      rownames = FALSE, class = "compact stripe",
      options = list(pageLength = 10, lengthMenu = c(10, 25, 50, 100), scrollX = TRUE)
    )
  }, server = FALSE)

  observeEvent(input$pair_list_show, {
    pair_id <- input$pair_list_show$pair
    valid <- pair_meta |>
      filter(marker_id == input$map_marker, pair_id == !!pair_id)
    if (!nrow(valid)) return()
    selected <- unique(c(isolate(selected_map_pairs()), pair_id))
    if (identical(input$map_marker, "18S") && length(selected) > 25L) {
      selected <- tail(selected, 25L)
    }
    update_pair_selector(
      input$map_marker,
      pair_choices_for_marker(input$map_marker),
      selected
    )
    showNotification(paste(valid$pair_label[1], "added to the map."), type = "message")
  }, ignoreInit = TRUE)

  output$marker_coordinate_note <- renderUI({
    marker <- marker_registry |> filter(marker_id == input$map_marker) |> slice(1)
    if (identical(input$map_marker, "18S")) {
      return(div(
        class = "tiny",
        "18S coordinates are the PR2-primer 2.1.1 mappings to ",
        strong("Saccharomyces cerevisiae FU970071"),
        ". Sets without usable forward–reverse geometry remain in the combination table but are not drawn."
      ))
    }
    div(
      class = "tiny",
      "Coordinates are sequence-aligned on ", strong(marker$coordinate_reference),
      ". Low-confidence reference-specific placements are labelled and should not be treated as universal binding sites."
    )
  })

  observeEvent(input$its_add_catalog_pair, {
    req(input$its_catalog_forward, input$its_catalog_reverse)
    forward <- unite_catalog |>
      filter(catalog_id == input$its_catalog_forward) |>
      slice(1)
    reverse <- unite_catalog |>
      filter(catalog_id == input$its_catalog_reverse) |>
      slice(1)
    validate(need(nrow(forward) == 1L, "Select a valid forward ITS oligo."))
    validate(need(nrow(reverse) == 1L, "Select a valid reverse ITS oligo."))

    curated_sequences <- primers |>
      filter(pair_id %in% pair_meta$pair_id[pair_meta$marker_id == "ITS_FUNGAL"]) |>
      group_by(pair_id) |>
      summarise(
        forward_sequence = first(sequence[direction == "forward"], default = NA_character_),
        reverse_sequence = first(sequence[direction == "reverse"], default = NA_character_),
        .groups = "drop"
      )
    exact_pair <- curated_sequences |>
      filter(
        forward_sequence == forward$sequence,
        reverse_sequence == reverse$sequence
      ) |>
      slice(1)

    if (nrow(exact_pair)) {
      updateCheckboxGroupInput(
        session, "its_combo_forward",
        selected = unique(c(isolate(input$its_combo_forward), forward$primer_name))
      )
      updateCheckboxGroupInput(
        session, "its_combo_reverse",
        selected = unique(c(isolate(input$its_combo_reverse), reverse$primer_name))
      )
      its_catalog_pending(NULL)
      showNotification(
        "This exact combination is already a source-supported pair. It is now selected on the map.",
        type = "message"
      )
      return()
    }

    its_catalog_pending(list(forward = forward, reverse = reverse))
    updateSelectInput(session, "custom_marker", selected = "ITS_FUNGAL")
    updateTextInput(
      session, "custom_pair_name",
      value = paste(forward$primer_name, reverse$primer_name, sep = " + ")
    )
    updateTextAreaInput(session, "custom_forward", value = forward$sequence)
    updateTextAreaInput(session, "custom_reverse", value = reverse$sequence)
    updateTextInput(session, "custom_expected_amplicon", value = "")
    session$onFlushed(function() {
      session$sendCustomMessage("click_action_button", list(id = "locate_custom"))
    }, once = TRUE)
  }, ignoreInit = TRUE)

  observeEvent(input$apply_custom_orientation, {
    hint <- custom_location()$orientation_hint
    req(!is.null(hint),
      identical(normalize_primer_input(input$custom_forward),hint$original[["forward"]]),
      identical(normalize_primer_input(input$custom_reverse),hint$original[["reverse"]]),
      identical(input$custom_marker,hint$marker_id))
    custom_orientation_pending(hint)
    updateTextAreaInput(session,paste0("custom_",hint$role),value=hint$converted[[hint$role]])
    session$onFlushed(function() {
      session$sendCustomMessage("click_action_button",list(id="locate_custom"))
    },once=TRUE)
  },ignoreInit=TRUE)

  observeEvent(input$locate_custom, {
    checked_form(custom_form())
    checked_id(NULL)
    pair_name <- trimws(input$custom_pair_name)
    if (!nzchar(pair_name)) pair_name <- "My primer pair"
    forward_sequence <- normalize_primer_input(input$custom_forward)
    reverse_sequence <- normalize_primer_input(input$custom_reverse)
    if (!valid_primer_input(forward_sequence)) {
      custom_location(list(error = "Forward primer must contain 15–80 IUPAC DNA bases."))
      return()
    }
    if (!valid_primer_input(reverse_sequence)) {
      custom_location(list(error = "Reverse primer must contain 15–80 IUPAC DNA bases."))
      return()
    }

    expected_text <- trimws(input$custom_expected_amplicon)
    expected_amplicon <- suppressWarnings(as.numeric(expected_text))
    selected_marker <- if (is.null(input$custom_marker)) "COI" else input$custom_marker
    marker_row <- marker_registry |> filter(marker_id == selected_marker) |> slice(1)
    marker_length <- marker_row$reference_length
    if (nzchar(expected_text) && (!is.finite(expected_amplicon) ||
      expected_amplicon < 20 || expected_amplicon > marker_length)) {
      custom_location(list(
        error = paste0("Expected amplicon must be blank or a number from 20 to ", marker_length, " bp for ", marker_row$display_name, ".")
      ))
      return()
    }
    if (!nzchar(expected_text)) expected_amplicon <- NA_real_
    target_order <- if (selected_marker == "COI" &&
      !is.null(input$custom_target_order)) {
      trimws(input$custom_target_order)
    } else {
      NA_character_
    }
    if (is.na(target_order) || !nzchar(target_order) ||
      identical(target_order, "__NONE__")) {
      target_order <- NA_character_
    }

    pending_catalog <- its_catalog_pending()
    from_its_catalog <- selected_marker == "ITS_FUNGAL" &&
      !is.null(pending_catalog) &&
      identical(forward_sequence, pending_catalog$forward$sequence[[1]]) &&
      identical(reverse_sequence, pending_catalog$reverse$sequence[[1]])

    selected_reference <- if (selected_marker == "COI") coi_reference else its_reference
    selected_templates <- if (selected_marker == "COI") coi_reference_current()$alignments else NULL
    located <- tryCatch(
      locate_primer_pair(
        reference_sequence = selected_reference,
        forward_sequence = forward_sequence,
        reverse_sequence = reverse_sequence,
        expected_amplicon_bp = expected_amplicon,
        alignment_templates = selected_templates
      ),
      error = function(e) e
    )
    if (inherits(located, "error")) {
      hint <- primer_pair_orientation_hint(selected_reference,forward_sequence,reverse_sequence,
        expected_amplicon_bp=expected_amplicon,alignment_templates=selected_templates)
      if(!is.null(hint)) hint$marker_id <- selected_marker
      custom_location(list(error=conditionMessage(located),orientation_hint=hint))
      return()
    }

    custom_pair_counter(custom_pair_counter() + 1L)
    custom_id <- paste0("CUSTOM_", custom_pair_counter())
    best <- located$best
    targeted_start <- best$end_forward + 1L
    targeted_end <- best$start_reverse - 1L
    folmer_overlap <- if (selected_marker == "COI") max(
      0L, min(targeted_end, folmer_region$end) - max(targeted_start, folmer_region$start) + 1L
    ) else 0L
    geometry <- tibble(
      pair_id = custom_id,
      pair_label = pair_name,
      use_case = "custom input",
      target = if (is.na(target_order)) {
        "User-supplied pair"
      } else {
        paste0("Expected target: ", target_order)
      },
      forward_primer = "Custom forward",
      reverse_primer = "Custom reverse",
      forward_start = best$start_forward,
      forward_end = best$end_forward,
      reverse_start = best$start_reverse,
      reverse_end = best$end_reverse,
      pair_start = best$start_forward,
      pair_end = best$end_reverse,
      aligned_amplicon_bp = best$aligned_amplicon_bp,
      targeted_region_start = targeted_start,
      targeted_region_end = targeted_end,
      targeted_region_bp = best$targeted_region_bp,
      folmer_overlap_bp = folmer_overlap,
      folmer_coverage_fraction = if (selected_marker == "COI") folmer_overlap / folmer_region$length_bp else NA_real_,
      reference_accession = marker_row$reference_version,
      sources = "custom user input",
      folmer_overlap_rank = NA_integer_,
      marker_id = selected_marker,
      placement_status = "sequence_aligned"
    )
    custom_primers <- tibble(
      pair_id = custom_id,
      pair_label = pair_name,
      primer_name = c(paste0(pair_name, " F"), paste0(pair_name, " R")),
      direction = c("forward", "reverse"),
      sequence = c(forward_sequence, reverse_sequence),
      reported_amplicon_bp = NA_real_,
      use_case = "custom input",
      target = if (is.na(target_order)) {
        "User-supplied pair"
      } else {
        paste0("Expected target: ", target_order)
      },
      reported_ta_c = NA_real_,
      source_key = "custom",
      source_note = "Entered interactively; not saved to the primer library"
    )
    orientation <- custom_orientation_pending()
    if(!is.null(orientation) && identical(orientation$marker_id,selected_marker) &&
        identical(forward_sequence,orientation$converted[["forward"]]) &&
        identical(reverse_sequence,orientation$converted[["reverse"]])) {
      i <- custom_primers$direction==orientation$role
      custom_primers$source_note[i] <- paste0(
        "User applied the reverse complement of the original entered ",orientation$role,
        " sequence ",orientation$original[[orientation$role]]," to obtain the mapped 5′→3′ oligo ",
        orientation$converted[[orientation$role]],".")
    }
    if (from_its_catalog) {
      forward_catalog <- pending_catalog$forward
      reverse_catalog <- pending_catalog$reverse
      catalog_target <- paste(
        unique(c(forward_catalog$target, reverse_catalog$target)),
        collapse = " + "
      )
      catalog_keys <- unique(c(
        forward_catalog$primary_reference_key,
        reverse_catalog$primary_reference_key
      ))
      geometry <- geometry |>
        mutate(
          use_case = "catalog-built session combination",
          target = catalog_target,
          forward_primer = forward_catalog$primer_name,
          reverse_primer = reverse_catalog$primer_name,
          sources = paste(catalog_keys, collapse = "|")
        )
      custom_primers <- custom_primers |>
        mutate(
          primer_name = c(
            forward_catalog$primer_name,
            reverse_catalog$primer_name
          ),
          use_case = "catalog-built session combination",
          target = catalog_target,
          source_key = c(
            forward_catalog$primary_reference_key,
            reverse_catalog$primary_reference_key
          ),
          source_note = c(
            paste0(
              "Selected from the versioned UNITE compilation; original citation: ",
              ifelse(nzchar(forward_catalog$reference), forward_catalog$reference, "not reported")
            ),
            paste0(
              "Selected from the versioned UNITE compilation; original citation: ",
              ifelse(nzchar(reverse_catalog$reference), reverse_catalog$reference, "not reported")
            )
          )
        )
    }
    order_preference <- if (selected_marker == "COI") summarize_order_preference(
      located$pair_order_support,
      expected_order = target_order
    ) else list(headline = "Fungal ITS pilot placement", detail = "This session pair was screened only against FN812768.2.", expected = "Expanded fungal lineage evidence is not yet available.")
    order_detail <- if (selected_marker == "COI") tryCatch(
      withProgress(
        expr = score_primer_pair_primerminer(
          alignment_files = unname(coi_reference_current()$paths),
          primer_rows = custom_primers,
          geometry = geometry
        ),
        message = paste0("Scoring ", pair_name, " across installed orders"),
        detail = "Calculating PrimerMiner penalties and position-level traces.",
        value = 0.6
      ),
      error = function(e) e
    ) else list(order_scores = tibble(), pair_template_scores = tibble(), primer_position_scores = tibble())
    if (inherits(order_detail, "error")) {
      custom_location(list(
        error = paste0(
          "A credible COI location was found, but the order-level PrimerMiner ",
          "analysis failed: ", conditionMessage(order_detail)
        )
      ))
      return()
    }

    expanded_detail <- if (selected_marker == "COI" && file.exists(expanded_reference_alignment_path)) tryCatch(
      withProgress(
        expr = score_primer_pair_expanded_reference(
          alignment_path = expanded_reference_alignment_path,
          taxonomy = expanded_reference_taxonomy,
          primer_rows = custom_primers,
          geometry = geometry,
          alignment_offset = expanded_reference_alignment_offset
        ),
        message = paste0(
          "Building family, genus, and exact-sequence evidence for ",
          pair_name
        ),
        detail = "Scoring both primers on 67,352 clustered COI centroids.",
        value = 0.85
      ),
      error = function(e) e
    ) else list(overall = list(
      reference_suitable = FALSE,
      reference_limitation_reason = if (selected_marker == "COI") {
        "Expanded exact-sequence scoring is not bundled on this worker; curated evidence remains available as lazy release artifacts."
      } else {
        "Expanded fungal ITS lineage evidence is not available in the pilot release."
      }
    ), scores = tibble())
    if (inherits(expanded_detail, "error")) {
      custom_location(list(
        error = paste0(
          "The pair passed the COI-location and order checks, but the expanded ",
          "sequence drill-down failed: ", conditionMessage(expanded_detail)
        )
      ))
      return()
    }
    expanded_scores_path <- if (selected_marker == "COI" && nrow(expanded_detail$scores)) tempfile(
      pattern = paste0(tolower(custom_id), "_expanded_scores_"),
      fileext = ".rds"
    ) else ""
    if (selected_marker == "COI" && nrow(expanded_detail$scores)) saveRDS(expanded_detail$scores, expanded_scores_path, compress = FALSE)

    result <- c(
      located,
      list(
        error = NULL,
        pair_name = pair_name,
        marker_id = selected_marker,
        coi_reference_version = if (selected_marker == "COI") coi_reference_current()$version else NULL,
        expected_amplicon = expected_amplicon,
        target_order = target_order,
        order_preference = order_preference,
        geometry = geometry,
        primers = custom_primers,
        order_scores = order_detail$order_scores,
        pair_template_scores = order_detail$pair_template_scores,
        primer_position_scores = order_detail$primer_position_scores,
        expanded_scores_path = expanded_scores_path,
        expanded_overall = expanded_detail$overall
      )
    )
    custom_location(result)
    collection <- custom_pair_collection()
    collection[[custom_id]] <- result
    custom_pair_collection(collection)
    selected_custom_id(custom_id)
    checked_id(custom_id)
    custom_orientation_pending(NULL)
    if (from_its_catalog) its_catalog_pending(NULL)
  }, ignoreInit = TRUE)

  observeEvent(input$clear_custom, {
    collection <- custom_pair_collection()
    paths <- vapply(
      collection,
      function(x) {
        if (is.null(x$expanded_scores_path)) "" else x$expanded_scores_path
      },
      character(1)
    )
    paths <- paths[nzchar(paths) & file.exists(paths)]
    if (length(paths)) unlink(paths)
    custom_pair_collection(list())
    checked_form(NULL)
    checked_id(NULL)
    custom_location(NULL)
    selected_custom_id(NULL)
  })

  session$onSessionEnded(function() {
    collection <- c(isolate(custom_pair_collection()), isolate(archived_coi_custom_pairs()))
    paths <- vapply(
      collection,
      function(x) {
        if (is.null(x$expanded_scores_path)) "" else x$expanded_scores_path
      },
      character(1)
    )
    paths <- paths[nzchar(paths) & file.exists(paths)]
    if (length(paths)) unlink(paths)
  })

  filtered_pairs <- reactive({
    req(input$amplicon_range)
    x <- pair_meta |>
      filter(
        marker_id == input$map_marker,
        aligned_amplicon_bp >= input$amplicon_range[1],
        aligned_amplicon_bp <= input$amplicon_range[2]
      )
    facet_match <- function(rows, type, selected) {
      if (is.null(selected) || !length(selected)) return(rows)
      allowed <- primer_facets |>
        filter(facet_type == type, facet_value %in% selected) |>
        pull(pair_id) |>
        unique()
      rows |> filter(pair_id %in% allowed)
    }
    x <- facet_match(x, "application", input$application_filter)
    x <- facet_match(x, "environment", input$environment_filter)
    x <- facet_match(x, "design_intent", input$intent_filter)
    group_filter_active <- !is.null(input$map_organism) && (
      (identical(input$map_marker, "COI") &&
         input$map_organism %in% c("ARTHROPODS", "FISH", "METAZOA")) ||
        (identical(input$map_marker, "18S") && input$map_organism == "FUNGI")
    )
    if (group_filter_active) {
      eligible <- pair_organisms$pair_id[pair_organisms$group_id == input$map_organism]
      x <- x |> filter(pair_id %in% eligible)
    }
    selected <- selected_map_pairs()
    if (is.null(selected) || !length(selected)) {
      x <- x[0, ]
    } else {
      x <- x |> filter(pair_id %in% selected)
    }
    custom <- custom_pair_collection()
    if (length(custom) && isTRUE(input$show_custom)) {
      custom_rows <- bind_rows(lapply(custom, `[[`, "geometry")) |>
        filter(marker_id == input$map_marker)
      x <- bind_rows(x, custom_rows)
    }
    x
  })

  sorted_filtered_pairs <- reactive({
    x <- filtered_pairs()
    if (!nrow(x)) return(x)
    sort_mode <- if (is.null(input$map_sort) || !nzchar(input$map_sort)) {
      "folmer_overlap"
    } else {
      input$map_sort
    }
    sort_primer_map_rows(x, sort_mode)
  })

  sorted_pair_choices <- reactive({
    sort_mode <- if (is.null(input$map_sort) || !nzchar(input$map_sort)) {
      "folmer_overlap"
    } else {
      input$map_sort
    }
    rows <- sort_primer_map_rows(
      pair_meta |> filter(marker_id == input$map_marker), sort_mode
    ) |> label_pair_usage()
    group_filter_active <- !is.null(input$map_organism) && (
      (identical(input$map_marker, "COI") &&
         input$map_organism %in% c("ARTHROPODS", "FISH", "METAZOA")) ||
        (identical(input$map_marker, "18S") && input$map_organism == "FUNGI")
    )
    if (group_filter_active) {
      group_rows <- pair_organisms |> filter(group_id == input$map_organism)
      rows <- rows |> filter(pair_id %in% group_rows$pair_id)
      scope_index <- match(rows$pair_id, group_rows$pair_id)
      rows$pair_label <- paste0(
        rows$pair_label, " · ",
        group_rows$community_scope[scope_index],
        ifelse(group_rows$evidence_status[scope_index] == "published use", "",
               paste0("; ", group_rows$evidence_status[scope_index]))
      )
    }
    eligible <- filter_pair_facets(
      rows$pair_id, primer_facets,
      list(
        application = input$application_filter,
        environment = input$environment_filter,
        design_intent = input$intent_filter
      )
    )
    rows <- rows |> filter(pair_id %in% eligible)
    rows
  })

  pair_choice_label_signature <- reactiveVal(NULL)
  pair_choice_group <- reactiveVal(NULL)
  pair_choice_available <- reactiveVal(character())
  observe({
    if (identical(input$map_marker, "ITS_FUNGAL")) return()
    choices <- number_primer_choice_labels(
      sorted_pair_choices(),
      sorted_filtered_pairs()
    )
    marker_id <- input$map_marker
    group_key <- paste(marker_id, input$map_organism, sep = "|")
    signature <- list(scope = group_key, choices = choices)
    if (identical(signature, pair_choice_label_signature())) return()
    pair_choice_label_signature(signature)
    input_id <- if (identical(marker_id, "18S")) "pair_select_18s" else "pair_select"
    group_changed <- !identical(group_key, pair_choice_group())
    previous_available <- isolate(pair_choice_available())
    if (!group_changed && identical(unname(choices), previous_available)) {
      # Selection changes renumber rows. Echoing the observed selection via
      # update*Input here can replay an older click forever over a slow socket.
      session$sendCustomMessage("primer-map-labels", list(
        id = input_id, labels = as.list(setNames(names(choices), unname(choices)))
      ))
      return()
    }
    current <- isolate(selected_map_pairs())
    if (is.null(current)) current <- character()
    selected <- if (group_changed && marker_id %in% c("COI", "18S") &&
                    !is.null(input$map_organism) && input$map_organism != "ALL") {
      unname(choices)
    } else if (group_changed) {
      intersect(default_map_pairs(marker_id), unname(choices))
    } else {
      union(intersect(current, unname(choices)), setdiff(unname(choices), previous_available))
    }
    pair_choice_group(group_key)
    pair_choice_available(unname(choices))
    if (!setequal(current, selected)) freezeReactiveValue(input, input_id)
    update_pair_selector(marker_id, choices, selected)
  })

  displayed_primers <- reactive({
    custom <- custom_pair_collection()
    if (length(custom) && isTRUE(input$show_custom)) {
      bind_rows(primers, bind_rows(lapply(custom, `[[`, "primers")))
    } else {
      primers
    }
  })

  custom_attempt_status <- reactive({
    custom <- custom_location()
    if (is.null(checked_form())) return(p("No result yet. Enter both primers and choose Add pair to map."))
    if (is.null(custom)) return(strong("COI references changed. The previous result is out of date."))
    if (!identical(checked_form(), custom_form())) {
      return(strong("Inputs changed. No result for the current form. Choose Add pair to map to check it."))
    }
    if (!is.null(custom$error)) {
      hint <- custom$orientation_hint
      if(!is.null(hint)) return(div(class="callout tiny mt-2",
        strong("No result added. Check the ",hint$role," primer orientation."),
        p("The entered ",hint$role," sequence matches the opposite reference strand. ",
          "Its reverse complement gives an inward-facing pair on this reference."),
        div("Entered 5′→3′ ",tags$code(hint$original[[hint$role]])),
        div("Reverse complement 5′→3′ ",tags$code(hint$converted[[hint$role]])),
        p(hint$best$aligned_amplicon_bp," bp including primers · ",
          hint$best$targeted_region_bp," bp between sites"),
        if(identical(normalize_primer_input(input$custom_forward),hint$original[["forward"]]) &&
            identical(normalize_primer_input(input$custom_reverse),hint$original[["reverse"]]) &&
            identical(input$custom_marker,hint$marker_id))
          actionButton("apply_custom_orientation",paste("Use reverse complement of",hint$role,"primer"),
            class="btn-primary btn-sm")
        else p("The inputs have changed. Click Add pair to map to check the current sequences."),
        tags$details(tags$summary("Binding diagnostics"),custom$error)))
      return(div(
        class = "callout tiny mt-2",
        strong("No result added. "),
        custom$error
      ))
    }
    if (!identical(checked_id(), selected_custom_id())) {
      return(strong("An earlier check is selected. The evidence below belongs to that saved pair."))
    }
    strong("Added to the map queue.")
  })

  custom_review <- reactive({
    custom <- selected_custom_result()
    if (is.null(custom)) return(NULL)
    best <- custom$best
    overall <- custom$expanded_overall
    counts <- function(total, evaluable, units) {
      if (length(total) != 1L || length(evaluable) != 1L || !is.finite(total) ||
          !is.finite(evaluable) || total <= 0) return("Evaluable and missing counts unavailable.")
      sprintf("%s of %s %s evaluable at both sites. %s missing usable data at one or both sites.",
        format(evaluable, big.mark=","), format(total, big.mark=","), units,
        format(total - evaluable, big.mark=","))
    }
    orders <- custom$order_scores
    div(class="custom-review",
      strong(paste("Selected saved check ·", custom$pair_name, "·", selected_custom_id())),
      tags$dl(
        tags$dt("Reference placement"),
        tags$dd(paste0(custom$marker_id, " · ", custom$geometry$reference_accession, " · ", best$start_forward, "–", best$end_forward,
          " / ", best$start_reverse, "–", best$end_reverse, " · ",
          best$aligned_amplicon_bp, " bp including primers, ", best$targeted_region_bp, " bp between sites."),
          if (isTRUE(custom$alignment_rescue_used))
            " Placement relies on order alignments because the single coordinate reference was insufficient."),
        if (identical(custom$marker_id, "COI")) tagList(
          tags$dt("Installed order alignments"),
          tags$dd(counts(sum(orders$n_templates), sum(orders$n_pair_scorable), "template rows"),
            div(class = "custom-record-counts", custom_record_summary(custom)))
        ),
        tags$dt("Expanded reference data"),
        tags$dd(counts(overall$n_centroids, overall$n_pair_scorable, "COI centroids"),
          if (!isTRUE(overall$reference_suitable))
          div(overall$reference_limitation_reason)),
        tags$dt("Observed PCR outcomes"),
        tags$dd("None recorded in this check. Placement and missing data do not establish PCR success or failure.")
      ),
      if (identical(custom$marker_id, "COI")) tags$details(
        tags$summary("Order compatibility"),
        p(custom$order_preference$headline), p(custom$order_preference$expected))
    )
  })
  output$custom_location_status <- renderUI({
    tagList(custom_attempt_status(), custom_review())
  })
  outputOptions(output, "custom_location_status", suspendWhenHidden = FALSE)

  output$custom_pair_queue <- renderUI({
    collection <- custom_pair_collection()
    if (!length(collection)) return(NULL)
    shown <- sorted_filtered_pairs()
    displayed_numbers <- setNames(seq_len(nrow(shown)), shown$pair_id)
    div(
      class = "tiny mb-2",
      tagList(lapply(names(collection), function(pair_id) {
        number <- unname(displayed_numbers[pair_id])
        label <- if (length(number) && !is.na(number)) {
          paste0(number, " · ", collection[[pair_id]]$pair_name)
        } else {
          collection[[pair_id]]$pair_name
        }
        span(class = "pill", label)
      }))
    )
  })
  outputOptions(output, "custom_pair_queue", suspendWhenHidden = FALSE)

  observeEvent(input$custom_diagnostic_select, {
    if (
      !is.null(input$custom_diagnostic_select) &&
        input$custom_diagnostic_select %in% names(custom_pair_collection())
    ) {
      selected_custom_id(input$custom_diagnostic_select)
    }
  }, ignoreInit = TRUE)

  source("R/custom_check_receipt.R", local = TRUE)
  custom_receipt_server(input, output, custom_pair_collection, selected_custom_id,
                        custom_location, coi_reference_current, marker_registry)

  output$custom_diagnostic_selector <- renderUI({
    collection <- custom_pair_collection()
    if (!length(collection)) return(NULL)
    current <- selected_custom_id()
    if (is.null(current) || !current %in% names(collection)) {
      current <- tail(names(collection), 1)
    }
    selectInput(
      "custom_diagnostic_select",
      "Custom-pair statistics",
      choices = setNames(
        names(collection),
        vapply(collection, `[[`, character(1), "pair_name")
      ),
      selected = current,
      width = "420px"
    )
  })
  # The check summary can be viewed while the Evidence panel is closed.
  outputOptions(output, "custom_diagnostic_selector", suspendWhenHidden = FALSE)

  selected_custom_result <- reactive({
    collection <- custom_pair_collection()
    if (!length(collection)) return(NULL)
    selected <- selected_custom_id()
    if (is.null(selected) || !selected %in% names(collection)) {
      selected <- tail(names(collection), 1)
    }
    collection[[selected]]
  })

  order_pair_choices <- reactive({
    curated <- coi_fit_pair_choices
    collection <- custom_pair_collection()
    collection <- collection[vapply(collection, function(x) identical(x$marker_id, "COI"), logical(1))]
    if (!length(collection)) return(curated)
    custom <- setNames(
      names(collection),
      paste0(
        vapply(collection, `[[`, character(1), "pair_name"),
        " · custom"
      )
    )
    c(custom, curated)
  })

  order_lens_scores <- reactive({
    collection <- custom_pair_collection()
    if (!length(collection)) return(current_order_scores())
    bind_rows(
      current_order_scores(),
      bind_rows(lapply(collection, `[[`, "order_scores"))
    )
  })

  order_lens_template_scores <- reactive({
    collection <- custom_pair_collection()
    if (!length(collection)) return(current_pair_template_scores())
    bind_rows(
      current_pair_template_scores(),
      bind_rows(lapply(collection, `[[`, "pair_template_scores"))
    )
  })

  order_lens_position_scores <- reactive({
    req(input$detail_pair)
    positions <- read_order_position_scores(input$detail_pair)
    collection <- custom_pair_collection()
    if (!length(collection)) return(positions)
    bind_rows(
      positions,
      bind_rows(lapply(collection, `[[`, "primer_position_scores")) |>
        filter(pair_id == input$detail_pair)
    ) |>
      mutate(unavailable_reason = coalesce(unavailable_reason, ""))
  })

  order_lens_primers <- reactive({
    collection <- custom_pair_collection()
    if (!length(collection)) return(primers)
    bind_rows(
      primers,
      bind_rows(lapply(collection, `[[`, "primers"))
    )
  })

  observeEvent(custom_pair_collection(), {
    choices <- order_pair_choices()
    values <- unname(choices)
    collection <- custom_pair_collection()
    current_matrix <- isolate(input$order_pair_select) %||% coi_fit_default_pairs
    selected_matrix <- union(intersect(names(collection), values), intersect(current_matrix, values))
    updateSelectizeInput(
      session,
      "order_pair_select",
      choices = choices,
      selected = selected_matrix,
      server = TRUE
    )

    current_detail <- isolate(input$detail_pair)
    selected_detail <- if (length(collection)) {
      tail(names(collection), 1)
    } else if (!is.null(current_detail) && current_detail %in% values) {
      current_detail
    } else {
      "MCO"
    }
    updateSelectInput(
      session,
      "detail_pair",
      choices = choices,
      selected = selected_detail
    )
  }, ignoreInit = FALSE)

  observeEvent(input$order_select_all, {
    choices <- order_pair_choices()
    updateSelectizeInput(
      session,
      "order_pair_select",
      choices = choices,
      selected = unname(choices),
      server = TRUE
    )
  })

  observeEvent(input$order_clear, {
    updateSelectizeInput(
      session,
      "order_pair_select",
      choices = order_pair_choices(),
      selected = character(),
      server = TRUE
    )
  })

  observeEvent(input$heatmap_cell_click, {
    click <- input$heatmap_cell_click
    req(is.list(click), length(click$order) == 1L, length(click$pair) == 1L,
      identical(click$reference, coi_reference_current()$version),
      click$pair %in% unname(order_pair_choices()))
    scores <- order_lens_scores()
    req(any(scores$order %in% click$order & scores$pair_id %in% click$pair))
    claimed_taxon_selection(NULL)
    freezeReactiveValue(input, "detail_order")
    freezeReactiveValue(input, "detail_pair")
    updateSelectInput(session, "detail_order", selected = click$order)
    updateSelectInput(session, "detail_pair", selected = click$pair)
    if (!identical(click$pair, "BEEPRIME")) {
      updateSelectInput(session, "claimed_taxon_rank", selected = "family")
    }
    session$sendCustomMessage("atlas-coi-fit-focus", list(id = "coi-order-inspector"))
  })

  overview_metrics <- reactive({
    x <- if(identical(input$map_marker,"COI")) overview_rows() else filtered_pairs()
    source_count <- displayed_primers() |>
      filter(pair_id %in% x$pair_id) |>
      pull(source_key) |>
      unique()
    source_count <- sum(!is.na(source_count) & nzchar(source_count))
    metrics <- list(
      class = "metric-row",
      div(class = "metric", tags$b(nrow(x)), span("primer pairs shown")),
      div(
        class = "metric",
        tags$b(if (nrow(x)) paste0(min(x$aligned_amplicon_bp), "–", max(x$aligned_amplicon_bp)) else "—"),
        span("amplicon + primers (bp)")
      ),
      div(
        class = "metric",
        tags$b(if (nrow(x)) paste0(min(x$targeted_region_bp), "–", max(x$targeted_region_bp)) else "—"),
        span("amplicon − primers (bp)")
      ),
      div(class = "metric", tags$b(source_count), span("linked source records"))
      ,div(
        class = "metric",
        tags$b(sum(x$placement_status != "sequence_aligned", na.rm = TRUE)),
        span(if (identical(input$map_marker, "18S")) {
          "PR2 source-mapped rows shown"
        } else {
          "reference-specific placement warnings"
        })
      )
    )
    if (identical(input$map_marker, "ITS_FUNGAL")) {
      metrics <- append(
        metrics,
        list(div(
          class = "metric",
          tags$b(nrow(unite_catalog)),
          span("individual ITS oligos available")
        ))
      )
    }
    if (identical(input$map_marker, "18S")) {
      metrics <- append(
        metrics,
        list(div(
          class = "metric",
          tags$b(nrow(pr2_18s_sets)),
          span("documented 18S combinations")
        ))
      )
    }
    do.call(div, metrics)
  })
  output$overview_metrics <- renderUI({
    req(identical(input$map_marker,"COI"))
    overview_metrics()
  })
  outputOptions(output,"overview_metrics",suspendWhenHidden=FALSE)
  output$other_overview_metrics <- renderUI({
    req(!identical(input$map_marker,"COI"))
    overview_metrics()
  })

  output$primer_map <- renderUI({
    req(published_overview_active())
    coi <- identical(input$map_marker,"COI")
    rows <- overview_visible_rows()
    pages <- if(coi) 1L else max(1L,ceiling(nrow(overview_rows())/10L))
    scope <- if(pages==1L) "Current map" else
      sprintf("Current page only · %d of %d",max(1L,min(overview_page(),pages)),pages)
    if(bird_12s_active()) {
      data <- bird_12s_data()
      return(primer_overview_map(rows,data$primers,data$marker,landmarks=data$landmarks,
        focus=data$focus,domain=data$domain,citations=citations,active_pair_id=character(),
        export_scope=scope,viewport_width=input$primer_map_width %||% 650L,
        show_measurements=FALSE,inline_measurements=isTRUE(input$coi_overview_details),
        pair_click_input="guided_coi_pair_click",toggle_selection=TRUE))
    }
    if(!nrow(rows) && identical(input$map_marker,"ITS_FUNGAL") && !nrow(fungal_builder_result()$selected_pairs))
      return(div(class="callout","Choose at least one forward and one reverse primer. The map will compare all their combinations."))
    if(!nrow(rows) && coi) return(div(class="callout","No primer pairs match the current filters. ",
        if(!length(input$pair_select) && nrow(sorted_pair_choices()))
          tags$p("All assays are hidden. Open Filters and choose Show all assays to restore them."),
        if(length(input$application_filter) || length(input$environment_filter) || length(input$intent_filter))
          actionButton("reset_map_facets","Clear these filters",class="btn-outline-secondary btn-sm")))
    if(!nrow(rows)) return(div(class="callout",
        "No verified primer products match this reference, region and platform. Adjust the selection or inspect the missing-site evidence."))
    sodium <- input$sodium %||% 50
    offset <- input$ta_offset %||% 4
    # Keep the published SVG mounted when comparison membership changes.
    active <- if(coi) character() else overview_selected_pair()
    if(identical(input$map_marker,"ITS_FUNGAL")) {
      data <- fungal_overview_data()
      if(length(data$domain)!=2L || any(!is.finite(data$domain)))
        return(div(class="callout","This region has no verified coordinates on the selected template. Choose another region or inspect its annotation evidence."))
      components <- data$primers[data$primers$pair_id %in% rows$pair_id,,drop=FALSE]
      thermal <- pair_thermal_summary(components,sodium,offset)
      annotations <- bind_rows(data$landmarks,data$domains)
      return(primer_overview_map(rows,components,data$marker,landmarks=annotations,
          focus=data$focus,domain=data$domain,thermal_rows=thermal,sodium_mM=sodium,ta_offset_c=offset,
          citations=data$citations,active_pair_id=active,pair_click_input="primer_overview_pair_click",
          export_scope=scope,viewport_width=input$primer_map_width))
    }
    marker <- marker_registry |> filter(marker_id==input$map_marker) |> slice(1)
    landmarks <- marker_landmarks |> filter(marker_id==input$map_marker) |> arrange(display_order)
    focus <- if(coi) list(start=folmer_region$start,end=folmer_region$end)
      else list(start=min(landmarks$start),end=max(landmarks$end))
    domain <- NULL
    region <- input$primer_overview_region %||% "ALL"
    if(!coi && startsWith(region,"landmark:")) {
      selected <- landmarks[landmarks$landmark_id==sub("^landmark:","",region),,drop=FALSE]
      if(nrow(selected)==1L) {
        focus <- list(start=selected$start,end=selected$end)
        domain <- c(max(1L,selected$start-1000L),min(marker$reference_length,selected$end+2000L))
      }
    }
    components <- displayed_primers() |> filter(pair_id %in% rows$pair_id)
    thermal <- pair_thermal_summary(components,sodium,offset)
    primer_overview_map(rows,components,marker,landmarks=landmarks,focus=focus,domain=domain,
        thermal_rows=thermal,sodium_mM=sodium,ta_offset_c=offset,citations=citations,
        primer_facets=primer_facets,diet_uses=diet_uses,arthropod_off_target_ids=arthropod_off_target_ids,
        folmer_region=folmer_region,active_pair_id=active,
        pair_click_input=if(coi) "guided_coi_pair_click" else "primer_overview_pair_click",toggle_selection=coi,
        export_scope=scope,viewport_width=input$primer_map_width %||% 650L,
        show_measurements=!coi,inline_measurements=coi && isTRUE(input$coi_overview_details))
  })
  # The conditional wrapper may initially report this zero-height output as
  # hidden. Use the workspace's explicit disclosure state to schedule it.
  outputOptions(output,"primer_map",suspendWhenHidden=FALSE)

  output$its_map_catalog_ui <- renderUI({
    req(input$map_marker)
    if (!input$map_marker %in% c("ITS_FUNGAL", "18S")) return(NULL)
    if (identical(input$map_marker, "18S")) {
      return(card(
        class = "mt-3",
        card_header("Individual 18S primers"),
        div(
          class = "callout tiny mb-3",
          strong(nrow(pr2_18s_primers), " individual 18S primers are available. "),
          sum(!is.na(pr2_18s_primers$start_yeast)),
          " have positions mapped to the 1,799 bp Saccharomyces cerevisiae FU970071 reference. The combination list above is the correct place to choose documented pairs."
        ),
        DTOutput("its_map_catalog")
      ))
    }
    NULL
  })

  output$its_map_catalog <- renderDT({
    req(input$map_marker)
    if (identical(input$map_marker, "18S")) {
      x <- pr2_18s_primers |>
        transmute(
          Primer = primer_name,
          Direction = direction,
          `Sequence (5′→3′)` = sequence,
          `Start on FU970071` = start_yeast,
          `End on FU970071` = end_yeast,
          Specificity = coalesce(specificity, "broad / not specified"),
          `Original reference` = coalesce(reference, "not reported"),
          `Open reference` = ifelse(
            !is.na(doi) & nzchar(doi),
            paste0(
              "<a href=\"https://doi.org/", doi,
              "\" target=\"_blank\" rel=\"noopener\">DOI ↗</a>"
            ),
            "<a href=\"https://app.pr2-primers.org/pr2-primers/\" target=\"_blank\" rel=\"noopener\">PR2 record ↗</a>"
          ),
          Remarks = remarks
        )
    } else {
      region <- if (is.null(input$unite_region_filter)) "ALL" else input$unite_region_filter
      source_rows <- unite_catalog |>
        mutate(region_group = case_when(
          gene_locus %in% c("SSU", "SSU/ITS") ~ "SSU",
          gene_locus == "ITS" ~ "ITS",
          gene_locus %in% c("LSU", "ITS/LSU") ~ "LSU",
          TRUE ~ "OTHER"
        ))
      if (!identical(region, "ALL")) {
        source_rows <- source_rows |> filter(region_group == region)
      }
      x <- unite_catalog_table(source_rows)
    }
    datatable(
      x,
      escape = FALSE,
      filter = "top",
      rownames = FALSE,
      class = "compact stripe",
      options = list(
        pageLength = 20,
        lengthMenu = c(10, 20, 50, 100),
        scrollX = TRUE
      )
    )
  }, server = FALSE)

  output$custom_location_detail <- renderUI({
    custom <- selected_custom_result()
    if (is.null(custom)) return(NULL)
    best <- custom$best
    geometry <- custom$geometry
    f_tm <- tm_range(custom$primers$sequence[custom$primers$direction == "forward"])
    r_tm <- tm_range(custom$primers$sequence[custom$primers$direction == "reverse"])
    pair_candidates <- custom$pair_candidates |>
      transmute(
        Rank = pair_candidate_rank,
        `Forward site` = paste0(start_forward, "–", end_forward),
        `Reverse site` = paste0(start_reverse, "–", end_reverse),
        `Amplicon bp` = aligned_amplicon_bp,
        `F + R mismatches` = paste0(
          mismatch_count_forward, " + ", mismatch_count_reverse
        ),
        `F + R identity` = paste0(
          round(compatible_identity_forward * 100, 1), "% + ",
          round(compatible_identity_reverse * 100, 1), "%"
        ),
        `Terminal-3 F + R` = paste0(
          terminal_3_mismatches_forward, " + ", terminal_3_mismatches_reverse
        ),
        `Terminal-5 mismatches` = total_terminal_5_mismatches,
        `Length difference` = ifelse(
          is.na(expected_length_difference), "—", expected_length_difference
        )
      )
    alternative_rows <- bind_rows(
      custom$forward_candidates |>
        mutate(Direction = "forward", Rank = row_number()),
      custom$reverse_candidates |>
        mutate(Direction = "reverse", Rank = row_number())
    ) |>
      transmute(
        Direction,
        Rank,
        Site = paste0(start, "–", end),
        Mismatches = mismatch_count,
        `Compatible identity` = paste0(round(compatible_identity * 100, 1), "%"),
        `Terminal-3` = terminal_3_mismatches,
        `Terminal-5` = terminal_5_mismatches,
        `Longest compatible run` = longest_compatible_run,
        `Chance-match expectation` = format(
          random_match_evalue, digits = 2, scientific = TRUE
        ),
        `Relative localization component` = localization_penalty
      )

    html_table <- function(x) {
      tags$table(
        class = "table-atlas",
        tags$thead(tags$tr(lapply(names(x), tags$th))),
        tags$tbody(lapply(seq_len(nrow(x)), function(i) {
          tags$tr(lapply(x[i, , drop = FALSE], tags$td))
        }))
      )
    }
    ambiguity <- custom$equally_best_pair_count > 1L ||
      custom$forward_equally_best_count > 1L ||
      custom$reverse_equally_best_count > 1L
    expected_note <- if (custom$expected_amplicon_supplied) {
      paste0(
        "Expected length ", custom$expected_amplicon, " bp; selected candidate differs by ",
        best$expected_length_difference, " bp."
      )
    } else {
      paste(
        "No expected length supplied; candidates were ranked by total mismatch,",
        "terminal-five mismatch, relative localization component, then amplicon length."
      )
    }
    order_support_rows <- custom$pair_order_support |>
      filter(n_pair_available > 0) |>
      transmute(
        Order = order,
        `Templates inspected` = n_templates,
        `Both sites available` = n_pair_available,
        `Pair-supported templates` = n_pair_supported,
        `Support among available` = paste0(
          round(pair_support_fraction * 100, 1), "%"
        )
      )
    preference_callout <- div(
      class = paste(
        "callout tiny mt-2",
        if (grepl("^Warning:", custom$order_preference$expected)) {
          "taxon-alert"
        } else {
          "taxon-info"
        }
      ),
      strong("Order-level compatibility warning: "),
      custom$order_preference$headline,
      br(),
      custom$order_preference$detail,
      if (nzchar(custom$order_preference$expected)) {
        tagList(br(), strong(custom$order_preference$expected))
      },
      br(),
      em(
        "This summarizes sequence compatibility in the installed order ",
        "alignments; it does not demonstrate PCR specificity or amplification probability."
      )
    )
    evidence_callout <- if (custom$alignment_rescue_used) {
      div(
        class = "callout tiny mt-2",
        strong("Taxon-aware COI gate passed: "),
        "at least one primer did not pass on the Drosophila coordinate ",
        "reference alone, but the same coordinate pair is supported by at ",
        "least two templates and at least 10% of available templates in an ",
        "installed order alignment. This validates a plausible COI location; ",
        "it does not by itself demonstrate taxonomic specificity."
      )
    } else {
      div(
        class = "callout tiny mt-2",
        strong("Coordinate-reference COI gate passed: "),
        "each selected site has at least 80% compatible identity, no more than ",
        "one mismatch in the terminal three primer bases, an uninterrupted ",
        "compatible run of at least 7 bp, and a chance-match expectation no greater than 0.05 ",
        "across NC_001322.1."
      )
    }

    card(
      class = "mt-3",
      card_header(paste0("Custom placement diagnostics · ", custom$pair_name)),
      custom_review(),
      div(
        class = "metric-row",
        div(
          class = "metric",
          tags$b(geometry$aligned_amplicon_bp),
          span("amplicon + primers (bp)")
        ),
        div(
          class = "metric",
          tags$b(geometry$targeted_region_bp),
          span("amplicon − primers (informative bp)")
        ),
        div(
          class = "metric",
          tags$b(geometry$folmer_overlap_bp),
          span("informative bp inside Folmer")
        ),
        div(
          class = "metric",
          tags$b(paste0(best$mismatch_count_forward, " + ", best$mismatch_count_reverse)),
          span("reference mismatches F + R")
        )
      ),
      div(
        class = if (ambiguity) "callout" else "tiny",
        strong(if (ambiguity) "Ambiguity warning: " else "Placement rule: "),
        expected_note,
        if (ambiguity) {
          paste0(
            " Equally best sites: forward ", custom$forward_equally_best_count,
            ", reverse ", custom$reverse_equally_best_count,
            ", paired combinations ", custom$equally_best_pair_count, "."
          )
        }
      ),
      preference_callout,
      evidence_callout,
      h5(class = "mt-3", "Selected oligos and thermal estimates"),
      tags$table(
        class = "table-atlas",
        tags$thead(tags$tr(lapply(
          c(
            "Primer", "Sequence 5′→3′", "Selected site", "Reference mismatches",
            "Compatible identity", "Terminal-3", "Longest run",
            "Chance-match expectation", "Placement evidence", "Tm at 50 mM Na⁺"
          ),
          tags$th
        ))),
        tags$tbody(
          tags$tr(
            tags$td("Forward"),
            tags$td(class = "mono", custom$primers$sequence[1]),
            tags$td(paste0(best$start_forward, "–", best$end_forward)),
            tags$td(best$mismatch_count_forward),
            tags$td(paste0(round(best$compatible_identity_forward * 100, 1), "%")),
            tags$td(best$terminal_3_mismatches_forward),
            tags$td(paste0(best$longest_compatible_run_forward, " bp")),
            tags$td(format(
              best$random_match_evalue_forward, digits = 2, scientific = TRUE
            )),
            tags$td(best$evidence_basis_forward),
            tags$td(thermal_range_label(f_tm[1], f_tm[2]))
          ),
          tags$tr(
            tags$td("Reverse"),
            tags$td(class = "mono", custom$primers$sequence[2]),
            tags$td(paste0(best$start_reverse, "–", best$end_reverse)),
            tags$td(best$mismatch_count_reverse),
            tags$td(paste0(round(best$compatible_identity_reverse * 100, 1), "%")),
            tags$td(best$terminal_3_mismatches_reverse),
            tags$td(paste0(best$longest_compatible_run_reverse, " bp")),
            tags$td(format(
              best$random_match_evalue_reverse, digits = 2, scientific = TRUE
            )),
            tags$td(best$evidence_basis_reverse),
            tags$td(thermal_range_label(r_tm[1], r_tm[2]))
          )
        )
      ),
      if (nrow(order_support_rows)) {
        tagList(
          h5(class = "mt-3", "Pair support in installed COI order alignments"),
          p(
            class = "tiny",
            "A template is counted only when both binding windows are present ",
            "and both primers pass the sequence-compatibility checks. These ",
            "broad order alignments are localization evidence, not a specificity assay."
          ),
          div(style = "overflow:auto;", html_table(order_support_rows))
        )
      },
      h5(class = "mt-3", "Leading paired placements"),
      div(style = "overflow:auto;", html_table(pair_candidates)),
      tags$details(
        class = "mt-3",
        tags$summary(strong("Show leading sites for each individual primer")),
        div(style = "overflow:auto;", html_table(alternative_rows))
      ),
      p(
        class = "tiny mt-3",
        "This locates the pair on NC_001322.1 and keeps it only for this session. ",
        "Its complete PrimerMiner order matrix and position-level traces are ",
        "available in the Order lens. ",
        "High mismatch, alignment-rescued, or ambiguous placements should be ",
        "checked before interpretation."
      )
    )
  })

  order_matrix_view <- reactive({
    coi_heatmap_view(order_lens_scores(), input$order_pair_select, order_pair_choices(),
                     coi_reference_current()$version)
  })
  matrix_filename <- function(ext) {
    view <- req(order_matrix_view())
    paste0("primer-atlas-COI-", view$version, "-comparison.", ext)
  }
  output$download_order_matrix_svg <- downloadHandler(
    filename = function() matrix_filename("svg"), contentType = "image/svg+xml",
    content = function(file) writeLines(enc2utf8(coi_heatmap_svg(req(order_matrix_view()))), file, useBytes = TRUE))
  output$download_order_matrix_csv <- downloadHandler(
    filename = function() matrix_filename("csv"), contentType = "text/csv",
    content = function(file) coi_heatmap_csv(req(order_matrix_view()), file))

  output$order_matrix <- renderUI({
    if (!nrow(order_lens_scores())) {
      return(div(class = "callout", "Reference alignments are not installed. Run the alignment and scoring scripts."))
    }
    view <- order_matrix_view()
    if (is.null(view)) {
      return(div(
        class = "callout",
        "Select at least one primer pair to display the order comparison."
      ))
    }
    pairs <- view$pairs
    orders <- view$orders
    grid <- c("max-content", rep("minmax(86px,1fr)", length(pairs)))
    cells <- list(div())
    for (label in view$labels) {
      cells <- append(cells, list(div(class = "heat-head", label)))
    }
    idx <- 0L
    for (ord in orders) {
      cells <- append(cells, list(div(class = "order-label", ord)))
      for (pair in pairs) {
        idx <- idx + 1L
        row <- view$cells[idx, , drop = FALSE]
        if (row$state == "absent") {
          cells <- append(cells, list(div(
            class = "heat-cell heat-cell-static risk-na",
            "—"
          )))
        } else if (row$state == "unscorable") {
          cells <- append(cells, list(
            tags$button(
              type = "button",
              class = "heat-cell risk-na",
              `data-order` = ord,
              `data-pair` = pair,
              `aria-controls` = "coi-order-inspector",
              `aria-label` = paste0(
                ord, " · ", row$pair_label,
                ": no pair-scorable templates. Open detailed comparison."
              ),
              title = paste0(
                "No pair-scorable templates; ", row$n_templates,
                " reference templates inspected. Click for details."
              ),
              div("NA"), tags$small("0% available")
            )
          ))
        } else {
          cells <- append(cells, list(
            tags$button(
              type = "button",
              class = "heat-cell",
              `data-order` = ord,
              `data-pair` = pair,
              `aria-controls` = "coi-order-inspector",
              `aria-label` = paste0(
                ord, " · ", row$pair_label,
                ": raw median penalty ", coi_heatmap_number(row$pair_median_penalty),
                ", both sites available in ",
                round(row$pair_scorable_fraction * 100),
                "% of templates. Open detailed comparison."
              ),
              style = paste0("background:", row$color, ";"),
              title = paste0(
                "Raw pair median ", coi_heatmap_number(row$pair_median_penalty),
                "; p90 ", coi_heatmap_number(row$pair_p90_penalty),
                "; both binding sites scorable in ", row$n_pair_scorable,
                "/", row$n_templates, " templates",
                "; terminal-3 mismatch fraction ",
                round(row$terminal_3_mismatch_fraction * 100),
                "%. Click for details."
              ),
              div(coi_heatmap_number(row$pair_median_penalty)),
              tags$small(paste0(
                round(row$pair_scorable_fraction * 100),
                "% available"
              ))
            )
          ))
        }
      }
    }
    div(
      class = "heatmap-scroll-shell",
      `data-reference` = view$version,
      div(class = "d-flex flex-wrap gap-2 align-items-center mb-1",
        downloadButton("download_order_matrix_svg", "Heatmap SVG", class = "btn-sm"),
        downloadButton("download_order_matrix_csv", "Table CSV", class = "btn-sm"),
        span(class = "tiny", paste(length(orders), "groups ·", length(pairs),
          if (length(pairs) == 1) "pair" else "pairs"))),
      div(
        class = "heatmap-scroll-top",
        tabindex = "0",
        role = "region",
        `aria-label` = "Horizontal scrollbar for the order-primer heatmap",
        div(class = "heatmap-scroll-top-inner")
      ),
      div(
        class = "heatmap-scroll-body",
        div(
          class = "heatmap",
          style = paste0(
            "grid-template-columns:",
            paste(grid, collapse = " "),
            ";"
          ),
          cells
        )
      )
    )
  })

  output$mismatch_detail <- renderUI({
    req(
      input$detail_order,
      input$detail_pair,
      input$detail_example,
      cancelOutput = TRUE
    )
    candidates <- order_lens_template_scores() |>
      filter(order == input$detail_order, pair_id == input$detail_pair)
    pair <- order_lens_primers() |> filter(pair_id == input$detail_pair)
    summary_row <- order_lens_scores() |>
      filter(order == input$detail_order, pair_id == input$detail_pair)
    if (!nrow(candidates) || nrow(pair) < 2 || !nrow(summary_row)) {
      return(div(class = "callout", "No alignment detail is available for this comparison."))
    }

    if (input$detail_example == "missing") {
      example <- candidates |>
        mutate(
          missing_total = coalesce(forward_missing_binding_positions, 0) +
            coalesce(reverse_missing_binding_positions, 0)
        ) |>
        slice_max(missing_total, n = 1, with_ties = FALSE)
    } else {
      scorable <- candidates |> filter(pair_scorable, is.finite(pair_penalty))
      if (!nrow(scorable)) {
        example <- candidates |>
          mutate(
            missing_total = coalesce(forward_missing_binding_positions, 0) +
              coalesce(reverse_missing_binding_positions, 0)
          ) |>
          slice_min(missing_total, n = 1, with_ties = FALSE)
      }
      if (nrow(scorable)) {
        target <- switch(
          input$detail_example,
          median = median(scorable$pair_penalty),
          p90 = unname(quantile(scorable$pair_penalty, .9)),
          worst = max(scorable$pair_penalty)
        )
        example <- scorable |>
          mutate(distance_to_target = abs(pair_penalty - target)) |>
          slice_min(distance_to_target, n = 1, with_ties = FALSE)
      }
    }

    selected_positions <- order_lens_position_scores() |>
      filter(
        order == input$detail_order,
        pair_id == input$detail_pair,
        template == example$template
      )

    strip <- function(primer_row, direction) {
      detail <- selected_positions |>
        filter(primer_name == primer_row$primer_name, direction == !!direction) |>
        arrange(primer_position_5_to_3)
      if (!nrow(detail)) {
        issue <- attr(order_lens_position_scores(), "position_issue")
        return(div(class = "callout", if (is.null(issue)) "No position records for this reference template." else issue))
      }
      div(
        h5(primer_row$primer_name, span(class = "pill", direction)),
        div(
          class = "sequence-strip",
          lapply(seq_len(nrow(detail)), function(i) {
            row <- detail[i, ]
            div(
              class = paste(
                "base",
                if (nzchar(row$unavailable_reason)) "unavailable" else if (row$mismatch) "mismatch"
              ),
              title = paste0(
                "Primer ", row$primer_base, " / template ", row$template_base,
                "; reference position ", row$alignment_position,
                "; distance from 3′ ", row$distance_from_3prime,
                "; component penalty ", ifelse(is.na(row$position_penalty), "NA", row$position_penalty)
              ),
              row$primer_base,
              tags$small(paste0(
                row$template_base, " · ",
                ifelse(is.na(row$position_penalty), "NA", round(row$position_penalty, 1))
              ))
            )
          })
        )
      )
    }

    component_rows <- selected_positions |>
      filter(mismatch | nzchar(unavailable_reason)) |>
      arrange(direction, distance_from_3prime)
    component_table <- if (!nrow(component_rows)) {
      div(class = "callout", "This template has no mismatches or unavailable bases in either binding site.")
    } else {
      tags$table(
        class = "table-atlas",
        tags$thead(tags$tr(lapply(
          c("Primer", "Dir.", "Ref. pos.", "3′ distance", "Primer/template", "Component", "Availability"),
          tags$th
        ))),
        tags$tbody(lapply(seq_len(nrow(component_rows)), function(i) {
          row <- component_rows[i, ]
          tags$tr(
            tags$td(row$primer_name),
            tags$td(row$direction),
            tags$td(row$alignment_position),
            tags$td(row$distance_from_3prime),
            tags$td(class = "mono", paste0(row$primer_base, "/", row$template_base)),
            tags$td(ifelse(is.na(row$position_penalty), "NA", round(row$position_penalty, 2))),
            tags$td(ifelse(nzchar(row$unavailable_reason), row$unavailable_reason, "scorable mismatch"))
          )
        }))
      )
    }

    div(
      if (grepl("^CUSTOM_", input$detail_pair)) {
        div(
          class = "callout taxon-info mb-3",
          strong("Session custom pair: "),
          "these PrimerMiner penalties and position-level components were ",
          "calculated on demand for ", input$detail_order, " using ",
          format(summary_row$n_templates, big.mark = ","),
          if (identical(coi_reference_current()$alignment_mode, "full")) {
            " retained sequence references"
          } else {
            " legacy centroid preview templates"
          },
          ". Reference version: ", coi_reference_current()$version, ".",
          {
            custom_record <- custom_pair_collection()[[input$detail_pair]]
            expanded_count <- custom_record$expanded_overall$n_centroids
            if (length(expanded_count) == 1L && is.finite(expanded_count) &&
                length(custom_record$expanded_scores_path) == 1L &&
                file.exists(custom_record$expanded_scores_path)) {
              paste0(" A separate Gurten study-centroid evaluation below contains ",
                     format(expanded_count, big.mark = ","),
                     " scored representatives; it has its own denominator.")
            }
          }
        )
      } else if (identical(coi_reference_current()$alignment_mode, "full")) {
        div(
          class = "callout tiny mb-3",
          strong("Full retained COI reference: "),
          "these metrics describe retained sequences in the selected group's ",
          "alignment. Position traces are checked against this reference. Version: ",
          coi_reference_current()$version, ".",
          if (identical(input$detail_pair, "BEEPRIME")) {
            " BeePrime's publication evidence below keeps its separate study denominator."
          }
        )
      } else if (identical(input$detail_order, "Hymenoptera") &&
          identical(input$detail_pair, "BEEPRIME")) {
        div(
          class = "callout taxon-alert mb-3",
          strong("Legacy-panel warning: "),
          "these metrics come from 50 randomly retrieved Hymenoptera records ",
          "clustered into anonymous 97% consensuses. The shown 90th-percentile ",
          "score is one example—not a bee-wide estimate. Use the expanded ",
          "taxonomic panel below."
        )
      } else {
        div(
          class = "callout taxon-alert mb-3",
          strong("Legacy-panel warning: "),
          "the component trace uses the original order build. These consensus ",
          "templates do not provide accession-backed family scores."
        )
      },
      div(
        class = "metric-row",
        div(class = "metric", tags$b(summary_row$n_templates), span(
          if (identical(coi_reference_current()$alignment_mode, "full")) {
            "retained sequence references"
          } else if (identical(input$detail_order, "Hymenoptera") &&
              identical(input$detail_pair, "BEEPRIME")) {
            "legacy consensus templates"
          } else {
            "consensus templates"
          }
        )),
        div(class = "metric", tags$b(paste0(round(summary_row$pair_scorable_fraction * 100), "%")), span("both sites available")),
        div(class = "metric", tags$b(ifelse(is.na(summary_row$forward_median_penalty), "NA", round(summary_row$forward_median_penalty, 1))), span("forward median")),
        div(class = "metric", tags$b(ifelse(is.na(summary_row$reverse_median_penalty), "NA", round(summary_row$reverse_median_penalty, 1))), span("reverse median")),
        div(class = "metric", tags$b(ifelse(is.na(example$pair_penalty), "NA", round(example$pair_penalty, 1))), span("shown pair penalty"))
      ),
      p(
        class = "tiny",
        "Template: ", code(example$template),
        " · small labels show template base and final position component after adjacency adjustment."
      ),
      strip(pair |> filter(direction == "forward") |> slice(1), "forward"),
      strip(pair |> filter(direction == "reverse") |> slice(1), "reverse"),
      div(class = "detail-table-scroll", component_table),
      div(
        class = "callout mt-3",
        "Raw PrimerMiner components are relative penalties. Coral marks a scored mismatch; ",
        "gray marks a gap/N that is excluded from the score and counted in coverage."
      )
    )
  })
  outputOptions(output, "mismatch_detail", suspendWhenHidden = FALSE)

  beeprime_reference_mode <- reactiveVal("publication")
  reference_input_ids <- c("beeprime_reference_mode", "lineage_reference_mode", "region_reference_mode")
  lapply(reference_input_ids, function(id) {
    observeEvent(input[[id]], {
      mode <- input[[id]]
      if (mode %in% unname(beeprime_reference_choices) &&
          !identical(mode, beeprime_reference_mode())) beeprime_reference_mode(mode)
    }, ignoreInit = TRUE)
  })
  observe({
    mode <- beeprime_reference_mode()
    for (id in reference_input_ids) {
      if (!identical(isolate(input[[id]]), mode)) updateRadioButtons(session, id, selected = mode)
    }
  })
  beeprime_reference <- reactive({
    if (identical(beeprime_reference_mode(), "publication")) return(list(
      available = TRUE, mode = "publication", version = "gurten2026_suppl5",
      label = "Original publication alignment", reason = NULL,
      scores = beeprime_hymenoptera_scores,
      tables = list(bee_family = beeprime_bee_family, bee_subfamily = beeprime_bee_subfamily,
                    bee_genus = beeprime_bee_genus, hymenoptera_family = beeprime_hymenoptera_family,
                    hymenoptera_lineage = beeprime_hymenoptera_lineage),
      geography = region_geography_catalog, alignment_artifact = NULL, added_sequences = 0L
    ))
    descriptor <- if (!is.null(coi_reference_current()$state)) coi_reference_current()$state$manifest$reference_panels$beeprime_expanded else NULL
    beeprime_expanded_reference(descriptor, beeprime_hymenoptera_scores)
  })
  beeprime_reference_status_ui <- reactive({
    panel <- beeprime_reference()
    if (!panel$available) return(div(class = "callout taxon-alert", strong(panel$label, ". "), panel$reason))
    bees <- panel$scores |> filter(is_bee %in% TRUE)
    div(class = "callout tiny", strong(panel$label, ". "),
        "Version: ", panel$version, " · ", format(nrow(bees), big.mark = ","), " bee sequences",
        if (panel$mode == "publication") " · original study reference" else paste0(" · ", panel$added_sequences, " added sequences"),
        if (panel$mode == "publication") paste0(". The Hymenoptera subset contains ",
          format(nrow(panel$scores), big.mark = ","), " of the 67,352 publication centroids"),
        ". Publication PCR results retain their original study denominator.")
  })
  output$beeprime_reference_status <- renderUI(beeprime_reference_status_ui())
  output$lineage_reference_status <- renderUI({
    if (!identical(input$lineage_marker, "COI")) return(NULL)
    if (identical(input$lineage_pair, "BEEPRIME")) return(beeprime_reference_status_ui())
    div(class = "callout tiny", strong("Selected COI reference. "), coi_reference_status(coi_reference_current()))
  })
  region_retained_beeprime_available <- reactive({
    reference <- coi_reference_current()
    region_has_scored_origins(reference) && !is.null(reference$state$manifest$artifacts$full_order_beeprime)
  })
  region_study <- reactive({
    identical(input$region_pair, "BEEPRIME") &&
      (!region_retained_beeprime_available() || identical(input$region_beeprime_cohort, "study"))
  })
  output$region_reference_choice <- renderUI({
    if (!region_retained_beeprime_available()) return(NULL)
    radioButtons("region_beeprime_cohort", "Reference cohort",
      c("Retained COI alignment" = "retained", "BeePrime study" = "study"),
      selected = if (identical(isolate(input$region_beeprime_cohort), "study")) "study" else "retained")
  })
  output$region_reference_status <- renderUI({
    if (!region_study()) return(div(class = "callout tiny", coi_reference_status(coi_reference_current())))
    panel <- beeprime_reference()
    if (!panel$available) return(beeprime_reference_status_ui())
    div(class = "callout tiny", strong("BeePrime study · "), panel$version,
      " · ", format(nrow(region_pair_scores()), trim = TRUE, big.mark = ","), " accessions with exact score rows.")
  })

  beeprime_taxon_data <- reactive({
    panel <- beeprime_reference()
    if (!panel$available) return(tibble())
    panel_table <- function(name) as_tibble(beeprime_reference_table(panel, name))
    genus_to_taxon <- beeprime_bee_genus |>
      distinct(family, subfamily, genus)
    empirical_mapped <- beeprime_empirical_genus |>
      left_join(genus_to_taxon, by = "genus")

    empirical_by_family <- empirical_mapped |>
      filter(!is.na(family)) |>
      group_by(family) |>
      summarise(
        n_empirical_tested = sum(n_empirical_tested),
        n_empirical_detected = sum(n_empirical_detected),
        .groups = "drop"
      )
    empirical_by_subfamily <- empirical_mapped |>
      filter(!is.na(family), !is.na(subfamily)) |>
      group_by(family, subfamily) |>
      summarise(
        n_empirical_tested = sum(n_empirical_tested),
        n_empirical_detected = sum(n_empirical_detected),
        .groups = "drop"
      )

    selected <- switch(
      input$beeprime_taxon_scope,
      bee_family = panel_table("bee_family") |>
        left_join(empirical_by_family, by = "family") |>
        mutate(taxon = family, context = "Bee family"),
      bee_subfamily = panel_table("bee_subfamily") |>
        left_join(empirical_by_subfamily, by = c("family", "subfamily")) |>
        mutate(taxon = paste(family, subfamily, sep = " · "), context = "Bee subfamily"),
      bee_genus = panel_table("bee_genus") |>
        left_join(
          beeprime_empirical_genus |>
            select(genus, n_empirical_tested, n_empirical_detected),
          by = "genus"
        ) |>
        mutate(taxon = genus, context = paste(family, subfamily, sep = " · ")),
      hymenoptera_family = panel_table("hymenoptera_family") |>
        mutate(
          taxon = family,
          context = lineage_group,
          n_empirical_tested = NA_real_,
          n_empirical_detected = NA_real_
        ),
      hymenoptera_lineage = panel_table("hymenoptera_lineage") |>
        mutate(
          taxon = lineage_group,
          context = "Broad taxonomic lineage",
          n_empirical_tested = NA_real_,
          n_empirical_detected = NA_real_
        )
    )

    if (input$beeprime_taxon_scope %in% c("bee_family", "hymenoptera_family")) {
      bee_only <- identical(input$beeprime_taxon_scope, "bee_family")
      scores <- panel$scores |> mutate(pair_id = "BEEPRIME")
      if (bee_only) scores <- scores |> filter(is_bee %in% TRUE)
      counts <- coi_family_evidence(scores, "BEEPRIME", panel$mode, panel$version,
        if (panel$mode == "publication") "Gurten et al. Supplement 5" else "Expanded BeePrime alignment",
        group_col = if (bee_only) "order" else "lineage_group", taxonomic_order_col = "order")$summary |>
        as_tibble() |>
        transmute(family = ifelse(family_resolved, family, "family unresolved"),
          lineage_group = target_group, taxonomic_order, score_source,
          n_forward_scorable, n_reverse_scorable, n_forward_scored, n_reverse_scored, n_pair_scored)
      selected <- selected |> left_join(
        if (bee_only) select(counts, -lineage_group) else counts,
        by = if (bee_only) "family" else c("family", "lineage_group"))
      for (field in c("n_forward_scorable", "n_reverse_scorable", "n_forward_scored", "n_reverse_scored", "n_pair_scored")) {
        selected[[field]] <- coalesce(selected[[field]], 0L)
      }
    }

    selected <- selected |>
      mutate(
        n_empirical_tested = coalesce(n_empirical_tested, 0),
        n_empirical_detected = coalesce(n_empirical_detected, 0)
      )

    switch(
      input$beeprime_taxon_sort,
      sample = selected |> arrange(desc(n_centroids), taxon),
      taxon = selected |> arrange(taxon),
      selected |> arrange(desc(pair_median_penalty), taxon)
    )
  })

  output$beeprime_deep_metrics <- renderUI({
    panel <- beeprime_reference()
    if (!panel$available) return(NULL)
    bee <- as_tibble(panel$tables$hymenoptera_lineage) |> filter(lineage_group == "Bee")
    div(
      class = "metric-row",
      div(class = "metric", tags$b(if (panel$mode == "publication") "67,352" else format(nrow(panel$scores), big.mark = ",")),
          span(if (panel$mode == "publication") "publication COI centroids" else "expanded bee sequences")),
      div(class = "metric", tags$b(format(bee$n_centroids, big.mark = ",")), span(if (panel$mode == "publication") "bee centroids" else "bee sequences")),
      div(
        class = "metric",
        tags$b(paste0(round(bee$pair_scorable_fraction * 100, 1), "%")),
        span("bee pairs scorable")
      ),
      div(
        class = "metric",
        tags$b(round(bee$pair_median_penalty, 1)),
        span("bee median penalty")
      )
    )
  })

  output$beeprime_interpretation <- renderUI({
    panel <- beeprime_reference()
    if (!panel$available) return(NULL)
    if (panel$mode == "expanded") return(div(class = "callout mb-3",
      "Scores use the selected expanded bee reference. This bee-only panel does not establish fit outside bees."))
    lineage <- beeprime_hymenoptera_lineage |>
      select(lineage_group, pair_median_penalty) |>
      arrange(pair_median_penalty)
    lineage_text <- paste0(
      lineage$lineage_group,
      " ", round(lineage$pair_median_penalty, 1),
      collapse = "; "
    )
    div(
      class = "callout mb-3",
      strong("Publication reference: BeePrime has its lowest lineage median among bees. "),
      "Bees have the lowest lineage-level median penalty (", lineage_text, "). ",
      "This is an in-silico selectivity pattern, not a categorical amplification guarantee."
    )
  })

  output$beeprime_taxon_table <- DT::renderDT({
    x <- beeprime_taxon_data()
    validate(need(nrow(x) > 0L, "No rows are available for this taxonomic view."))
    evidence_text <- vapply(seq_len(nrow(x)), function(i) {
      row <- x[i, ]
      if (row$n_centroids == 0) {
        paste0(
          "0 mapped centroids · ",
          if ("species_listed_in_supplement" %in% names(row)) {
            paste0(row$species_listed_in_supplement, " species listed")
          } else {
            "catalog only"
          }
        )
      } else {
        paste0(
          format(row$n_centroids, big.mark = ","), " centroids · ",
          format(row$source_records_represented, big.mark = ","), " records",
          if (row$n_centroids < 5) " · small n" else ""
        )
      }
    }, character(1))
    both_sites <- ifelse(
      x$n_centroids == 0,
      "not mapped",
      paste0(
        x$n_pair_scorable, "/", x$n_centroids, " (",
        round(x$pair_scorable_fraction * 100, 1), "%)"
      )
    )
    wet_lab <- beeprime_target_labels(x, input$beeprime_taxon_scope)
    display <- data.frame(
      Taxon = x$taxon,
      Context = x$context,
      Evidence = evidence_text,
      `Both sites` = both_sites,
      `Forward median` = round(x$forward_median_penalty, 1),
      `Reverse median` = round(x$reverse_median_penalty, 1),
      `Pair median` = round(x$pair_median_penalty, 1),
      `Pair p90` = round(x$pair_p90_penalty, 1),
      `Terminal-3′ mismatch` =
        round(x$terminal_3_mismatch_fraction_among_scorable * 100, 1),
      `Target rows detected (Suppl. 1)` = wet_lab,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    if ("n_pair_scored" %in% names(x)) {
      display$Order <- x$taxonomic_order
      display$`Forward scorable` <- x$n_forward_scorable
      display$`Reverse scorable` <- x$n_reverse_scorable
      display$`Forward penalties (n)` <- x$n_forward_scored
      display$`Reverse penalties (n)` <- x$n_reverse_scored
      display$`Pair penalties (n)` <- x$n_pair_scored
    }
    table <- DT::datatable(
      display,
      rownames = FALSE,
      filter = "top",
      selection = list(mode = "single", target = "row"),
      class = "compact stripe hover order-column",
      options = list(
        pageLength = 20,
        lengthMenu = c(10, 20, 50, 100),
        scrollX = TRUE,
        scrollY = "520px",
        scrollCollapse = TRUE,
        autoWidth = TRUE,
        order = list(),
        search = list(regex = FALSE, caseInsensitive = TRUE),
        language = list(
          search = "Search all columns:",
          select = list(rows = "%d row selected")
        ),
        columnDefs = list(list(
          targets = 4:8,
          render = JS(
            "function(data, type, row, meta) {",
            "  if (data === null || data === '' || data === 'NA') {",
            "    return type === 'display' ? '—' : null;",
            "  }",
            "  return data;",
            "}"
          )
        ))
      )
    )
    DT::formatRound(
      table,
      columns = c(
        "Forward median", "Reverse median", "Pair median", "Pair p90",
        "Terminal-3′ mismatch"
      ),
      digits = 1
    )
  }, server = TRUE)

  beeprime_selected_taxon <- reactive({
    selected <- input$beeprime_taxon_table_rows_selected
    x <- beeprime_taxon_data()
    if (length(selected) != 1L || selected < 1L || selected > nrow(x)) {
      return(NULL)
    }
    x[selected, , drop = FALSE]
  })

  beeprime_selected_sequence_data <- reactive({
    selected <- beeprime_selected_taxon()
    if (is.null(selected)) return(tibble())
    x <- as_tibble(beeprime_reference()$scores)
    x <- switch(
      input$beeprime_taxon_scope,
      bee_family = x |>
        filter(is_bee %in% TRUE, family == selected$family),
      bee_subfamily = x |>
        filter(
          is_bee %in% TRUE,
          family == selected$family,
          subfamily == selected$subfamily
        ),
      bee_genus = x |>
        filter(
          is_bee %in% TRUE,
          family == selected$family,
          genus == selected$genus
        ),
      hymenoptera_family = x |>
        filter(family == selected$family, lineage_group == selected$lineage_group),
      hymenoptera_lineage = x |>
        filter(lineage_group == selected$lineage_group),
      tibble()
    )
    x |>
      arrange(desc(cluster_size), scientific_name_ncbi, organism_label, accession)
  })

  beeprime_sequence_display <- reactive({
    x <- beeprime_selected_sequence_data()
    if (!nrow(x)) return(data.frame())
    organism <- coalesce(
      x$scientific_name_ncbi,
      x$organism_label,
      x$accession
    )
    accession_link <- paste0(
      "<a href=\"https://www.ncbi.nlm.nih.gov/nuccore/",
      vapply(x$accession, URLencode, character(1), reserved = TRUE),
      "\" target=\"_blank\" rel=\"noopener\">",
      x$accession,
      "</a>"
    )
    data.frame(
      Accession = accession_link,
      Organism = organism,
      Lineage = x$lineage_group,
      Family = x$family,
      Subfamily = x$subfamily,
      Genus = x$genus,
      `Records represented` = x$cluster_size,
      `Both sites` = ifelse(x$pair_scorable %in% TRUE, "yes", "no"),
      `Pair penalty` = round(x$pair_penalty, 2),
      `F mismatches` = x$forward_mismatch_count,
      `R mismatches` = x$reverse_mismatch_count,
      `Terminal-3′ mismatches` =
        coalesce(x$forward_terminal_3_mismatches, 0) +
        coalesce(x$reverse_terminal_3_mismatches, 0),
      `Forward binding sequence (primer-oriented 5′→3′)` =
        x$forward_binding_sequence_primer_oriented,
      `Reverse binding sequence (primer-oriented 5′→3′)` =
        x$reverse_binding_sequence_primer_oriented,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  })

  output$beeprime_sequence_intro <- renderUI({
    selected <- beeprime_selected_taxon()
    if (is.null(selected)) {
      return(div(
        class = "callout",
        "Select a family, subfamily, genus, or broad-lineage row above to inspect ",
        "the exact scored reference sequences."
      ))
    }
    x <- beeprime_selected_sequence_data()
    if (!nrow(x)) {
      return(div(
        class = "callout taxon-alert",
        strong(paste0(selected$taxon, ". ")),
        "No scored centroid sequence is mapped to this row. This can happen for ",
        "a publication-listed genus that is absent from the clustered reference."
      ))
    }
    div(
      class = "callout taxon-info",
      strong(paste0(selected$taxon, ". ")),
      paste0(
        format(nrow(x), big.mark = ","), if (beeprime_reference_mode() == "publication") " exact clustered centroid" else " exact reference sequence",
        if (nrow(x) == 1L) "" else "s",
        " were scored, representing ",
        format(sum(x$cluster_size, na.rm = TRUE), big.mark = ","),
        " source records. Click an accession to open its NCBI record; the binding ",
        "columns show the exact primer-oriented sites used for the penalty."
      )
    )
  })

  output$beeprime_sequence_downloads <- renderUI({
    if (is.null(beeprime_selected_taxon()) ||
        !nrow(beeprime_selected_sequence_data())) {
      return(NULL)
    }
    div(
      class = "sequence-evidence-actions",
      downloadButton(
        "download_beeprime_sequence_evidence",
        "Download evidence CSV",
        class = "btn-sm"
      ),
      if (beeprime_reference_mode() == "expanded" ||
          file.exists(beeprime_reference_alignment_path(beeprime_reference()))) {
        downloadButton("download_beeprime_sequences_fasta", "Download exact FASTA", class = "btn-sm")
      } else span(class = "tiny", "Gurten Supplement 5 FASTA is unavailable on this installation.")
    )
  })

  output$beeprime_sequence_table <- DT::renderDT({
    x <- beeprime_sequence_display()
    if (!nrow(x)) {
      return(DT::datatable(
        data.frame(`Exact sequence evidence` = character()),
        rownames = FALSE,
        selection = "none",
        options = list(
          dom = "t",
          language = list(
            emptyTable = "Select a BeePrime taxon row to load exact sequences."
          )
        )
      ))
    }
    table <- DT::datatable(
      x,
      rownames = FALSE,
      filter = "top",
      escape = FALSE,
      selection = "none",
      class = "compact stripe hover order-column",
      options = list(
        pageLength = 15,
        lengthMenu = c(10, 15, 25, 50, 100),
        scrollX = TRUE,
        scrollY = "380px",
        scrollCollapse = TRUE,
        autoWidth = TRUE,
        order = list(list(6, "desc"), list(1, "asc")),
        search = list(regex = FALSE, caseInsensitive = TRUE),
        language = list(search = "Search exact evidence:")
      )
    )
    DT::formatStyle(
      table,
      columns = c(
        "Forward binding sequence (primer-oriented 5′→3′)",
        "Reverse binding sequence (primer-oriented 5′→3′)"
      ),
      fontFamily = "ui-monospace, SFMono-Regular, Menlo, monospace",
      whiteSpace = "nowrap"
    )
  })

  output$beeprime_empirical_summary <- renderUI({
    beeprime_empirical_ui(beeprime_empirical)
  })

  output$download_beeprime_taxa <- downloadHandler(
    filename = function() {
      paste0("BeePrime_", beeprime_reference()$version, "_", input$beeprime_taxon_scope, "_PrimerMiner_summary.csv")
    },
    content = function(file) {
      rows <- beeprime_taxon_data()
      req(nrow(rows) > 0L)
      write.csv(rows, file, row.names = FALSE, na = "")
    }
  )

  beeprime_selected_sequence_filename <- reactive({
    selected <- beeprime_selected_taxon()
    req(selected)
    taxon_slug <- gsub(
      "(^_+|_+$)",
      "",
      gsub("[^A-Za-z0-9]+", "_", selected$taxon)
    )
    paste("BEEPRIME", beeprime_reference()$version, input$beeprime_taxon_scope, taxon_slug, sep = "_")
  })

  output$download_beeprime_sequence_evidence <- downloadHandler(
    filename = function() {
      paste0(beeprime_selected_sequence_filename(), "_sequence_evidence.csv")
    },
    content = function(file) {
      x <- beeprime_selected_sequence_data()
      req(nrow(x) > 0L)
      x$reference_mode <- beeprime_reference_mode()
      x$reference_version <- beeprime_reference()$version
      write.csv(x, file, row.names = FALSE, na = "")
    }
  )

  output$download_beeprime_sequences_fasta <- downloadHandler(
    filename = function() {
      paste0(beeprime_selected_sequence_filename(), "_exact_sequences.fasta")
    },
    content = function(file) {
      selected_rows <- beeprime_selected_sequence_data()
      req(nrow(selected_rows) > 0L)
      source_path <- beeprime_reference_alignment_path(beeprime_reference())
      validate(need(file.exists(source_path), "The source FASTA is unavailable."))
      sequences <- parse_fasta(source_path)
      fasta_accessions <- sub(
        "^_R_",
        "",
        sub(" .*", "", names(sequences))
      )
      keep <- fasta_accessions %in% selected_rows$accession
      validate(need(
        setequal(fasta_accessions[keep], selected_rows$accession),
        "The source FASTA does not contain every selected accession."
      ))
      sequences <- sequences[keep]
      lines <- unlist(lapply(seq_along(sequences), function(i) {
        sequence <- sequences[[i]]
        starts <- seq(1L, nchar(sequence), by = 80L)
        c(
          paste0(">", names(sequences)[i]),
          substring(
            sequence,
            starts,
            pmin(starts + 79L, nchar(sequence))
          )
        )
      }), use.names = FALSE)
      writeLines(lines, file, useBytes = TRUE)
    }
  )

  custom_detail_active <- reactive({
    req(input$detail_pair)
    grepl("^CUSTOM_", input$detail_pair)
  })

  custom_detail_record <- reactive({
    req(custom_detail_active())
    collection <- custom_pair_collection()
    record <- collection[[input$detail_pair]]
    validate(need(
      !is.null(record),
      "This custom primer pair is no longer available in the current session."
    ))
    record
  })

  full_general_detail <- reactive({
    req(input$detail_pair)
    identical(coi_reference_current()$alignment_mode, "full") &&
      !grepl("^CUSTOM_", input$detail_pair) && input$detail_pair != "BEEPRIME"
  })

  full_general_raw_scores <- reactive({
    req(full_general_detail())
    rows <- read_pair_sequence_evidence(input$detail_pair)
    issue <- attr(rows, "pair_issue")
    validate(need(nrow(rows) > 0L, if (is.null(issue)) "The selected full COI sequence partition is unavailable." else issue))
    rows
  }) |> bindCache(input$detail_pair, coi_reference_current()$version, cache = "session")

  claimed_pair_overall <- reactive({
    req(input$detail_pair)
    if (isTRUE(custom_detail_active())) {
      return(custom_detail_record()$expanded_overall)
    }
    if (identical(input$detail_pair, "BEEPRIME") && beeprime_reference_mode() == "expanded") {
      panel <- beeprime_reference()
      if (!panel$available) return(claimed_primer_overall[0, ])
      summary <- summarize_expanded_primer_scores(panel$scores, c("pair_id", "pair_label"))
      summary$reference_suitable <- summary$n_pair_scorable >= 50L && summary$pair_scorable_fraction >= 0.80
      summary$reference_limitation_reason <- "Too few expanded reference sequences contain both primer sites."
      return(summary)
    }
    if (isTRUE(full_general_detail())) {
      summary <- summarize_expanded_primer_scores(full_general_raw_scores(), c("pair_id", "pair_label"))
      summary$reference_suitable <- summary$n_pair_scorable >= 50L && summary$pair_scorable_fraction >= 0.80
      summary$reference_limitation_reason <- "Too few retained reference sequences contain both primer sites for these summary criteria."
      return(summary)
    }
    if (!input$detail_pair %in% c("BEEPRIME", "ZBJ_ART", "ZBJ_ART_DEG")) {
      return(claimed_primer_overall[0, , drop = FALSE])
    }
    claimed_primer_overall |>
      filter(pair_id == input$detail_pair) |>
      slice(1)
  })

  targeted_zbj_active <- reactive({
    !isTRUE(full_general_detail()) && input$detail_pair %in% c("ZBJ_ART", "ZBJ_ART_DEG") &&
      input$detail_order %in% targeted_zbj_overall$source_group
  })
  coiReferenceFamilyInventoryServer("coi_family_inventory",
    reference = coi_reference_current, target_group = reactive(input$detail_order),
    active = reactive(identical(input$claimed_taxon_rank, "family") &&
      length(input$detail_pair) == 1L && input$detail_pair != "BEEPRIME" &&
      !isTRUE(targeted_zbj_active())))

  targeted_zbj_scope <- reactive({
    req(targeted_zbj_active())
    targeted_zbj_overall |>
      filter(
        pair_id == input$detail_pair,
        source_group == input$detail_order
      ) |>
      slice(1)
  })

  claimed_reference_usable <- reactive({
    if (isTRUE(targeted_zbj_active())) {
      scope <- targeted_zbj_scope()
      return(
        nrow(scope) == 1L &&
          scope$n_pair_scorable >= 50L &&
          scope$pair_scorable_fraction >= 0.80
      )
    }
    isTRUE(claimed_pair_overall()$reference_suitable)
  })

  claimed_selected_scope <- reactive({
    req(input$detail_pair, input$detail_order)
    if (isTRUE(custom_detail_active())) {
      x <- claimed_raw_scores() |>
        filter(order %in% claimed_selected_orders())
      if (!nrow(x)) return(data.frame())
      return(
        summarize_expanded_primer_scores(
          x,
          c("pair_id", "pair_label")
        )
      )
    }
    if (isTRUE(full_general_detail())) {
      rows <- full_general_raw_scores() |> filter(order == input$detail_order)
      return(summarize_expanded_primer_scores(rows, c("pair_id", "pair_label")))
    }
    if (isTRUE(targeted_zbj_active())) {
      return(
        targeted_zbj_scope() |>
          mutate(
            n_centroids = n_sequences,
            source_records_represented = n_sequences
          )
      )
    }
    if (input$detail_pair != "BEEPRIME") return(data.frame())
    if (beeprime_reference_mode() == "expanded") {
      panel <- beeprime_reference()
      if (!panel$available) return(data.frame())
      rows <- panel$scores[panel$scores$order == input$detail_order, , drop = FALSE]
      return(summarize_expanded_primer_scores(rows, c("pair_id", "pair_label")))
    }
    if (input$detail_order %in% c("Acari", "Collembola")) {
      return(
        claimed_primer_phylogeny_groups |>
          filter(
            pair_id == input$detail_pair,
            display_group == input$detail_order
          ) |>
          slice(1)
      )
    }
    claimed_primer_orders |>
      filter(
        pair_id == input$detail_pair,
        order == input$detail_order
      ) |>
      slice(1)
  })

  claimed_family_evidence <- reactive({
    req(input$detail_pair)
    pair <- input$detail_pair
    reference <- coi_reference_current()
    if (isTRUE(custom_detail_active())) {
      return(coi_session_family_evidence(reference, pair, custom_pair_collection()[[pair]]))
    }
    if (isTRUE(targeted_zbj_active())) {
      scope <- input$detail_order
      manifest <- targeted_zbj_manifest |> filter(source_group == scope)
      scores <- targeted_zbj_sequence_scores |> filter(pair_id == pair, source_group == scope)
      source <- "data/derived/targeted_zbj_sequence_scores.csv.gz"
      return(tryCatch(coi_family_evidence(scores, pair, "targeted_zbj_complete_cox1",
        manifest$retrieved_at_utc[[1L]], source, atlas_sha256(source),
        group_col = "source_group", taxonomic_order_col = "order",
        expected_counts = setNames(manifest$complete_cox1_features_extracted, scope)),
        error = function(e) coi_family_unavailable(paste("Targeted ZBJ evidence could not be verified.", conditionMessage(e)))))
    }
    coi_frozen_family_evidence(reference, pair)
  })

  claimed_taxon_data <- reactive({
    req(input$detail_pair, input$detail_order, input$claimed_taxon_rank)
    if (identical(input$claimed_taxon_rank, "family") && input$detail_pair != "BEEPRIME") {
      evidence <- claimed_family_evidence()
      if (!evidence$available) return(tibble())
      selected <- as_tibble(evidence$summary) |>
        filter(target_group == input$detail_order) |>
        mutate(taxon = family, context = taxonomic_order, n_centroids = n_retained)
      return(switch(input$claimed_taxon_sort,
        coverage = selected |> arrange(pair_scorable_fraction, desc(n_retained), taxon),
        sample = selected |> arrange(desc(n_retained), taxon),
        taxon = selected |> arrange(taxon, context),
        selected |> arrange(desc(pair_median_penalty), taxon)))
    }
    if (isTRUE(custom_detail_active())) {
      x <- claimed_raw_scores() |>
        filter(order %in% claimed_selected_orders())
      if (!nrow(x)) return(data.frame())
      selected <- switch(
        input$claimed_taxon_rank,
        genus = summarize_expanded_primer_scores(
          x |>
            filter(!is.na(family), nzchar(family)),
          c("pair_id", "pair_label", "order", "family", "genus")
        ) |>
          mutate(taxon = genus, context = paste(order, family, sep = " · ")),
        subfamily = summarize_expanded_primer_scores(
          x |>
            filter(
              !is.na(family), nzchar(family),
              !is.na(subfamily), nzchar(subfamily)
            ),
          c(
            "pair_id", "pair_label", "order", "family", "subfamily"
          )
        ) |>
          mutate(
            taxon = subfamily,
            context = paste(order, family, sep = " · ")
          )
      )
      return(switch(
        input$claimed_taxon_sort,
        coverage = selected |>
          arrange(pair_scorable_fraction, desc(n_centroids), taxon),
        sample = selected |> arrange(desc(n_centroids), taxon),
        taxon = selected |> arrange(taxon),
        selected |> arrange(desc(pair_median_penalty), taxon)
      ))
    }
    if (isTRUE(full_general_detail())) {
      selected <- as_tibble(coi_reference_taxon_summary(full_general_raw_scores(), input$detail_order, input$claimed_taxon_rank))
      if (!nrow(selected)) return(selected)
      return(switch(
        input$claimed_taxon_sort,
        coverage = selected |> arrange(pair_scorable_fraction, desc(n_centroids), taxon),
        sample = selected |> arrange(desc(n_centroids), taxon),
        taxon = selected |> arrange(taxon),
        selected |> arrange(desc(pair_median_penalty), taxon)
      ))
    }
    if (isTRUE(targeted_zbj_active())) {
      selected <- switch(
        input$claimed_taxon_rank,
        genus = targeted_zbj_genera |>
          filter(
            pair_id == input$detail_pair,
            source_group == input$detail_order
          ) |>
          mutate(taxon = genus, context = paste(source_group, family, sep = " · ")),
        subfamily = targeted_zbj_subfamilies |>
          filter(
            pair_id == input$detail_pair,
            source_group == input$detail_order
          ) |>
          mutate(
            taxon = subfamily,
            context = paste(source_group, family, sep = " · ")
          )
      )
      selected <- selected |>
        mutate(
          n_centroids = n_sequences,
          source_records_represented = n_sequences
        )
      return(switch(
        input$claimed_taxon_sort,
        coverage = selected |>
          arrange(pair_scorable_fraction, desc(n_centroids), taxon),
        sample = selected |> arrange(desc(n_centroids), taxon),
        taxon = selected |> arrange(taxon),
        selected |> arrange(desc(pair_median_penalty), taxon)
      ))
    }
    if (input$detail_pair != "BEEPRIME") return(data.frame())
    if (beeprime_reference_mode() == "expanded") {
      panel <- beeprime_reference()
      if (!panel$available || !identical(input$detail_order, "Hymenoptera")) return(data.frame())
      rank <- input$claimed_taxon_rank
      rows <- as_tibble(panel$scores)
      groups <- c("pair_id", "pair_label", "order", "family")
      if (rank %in% c("genus", "subfamily")) groups <- c(groups, rank)
      return(as_tibble(summarize_expanded_primer_scores(rows, groups)) |>
        mutate(taxon = .data[[rank]], context = order, reference_mode = panel$mode, reference_version = panel$version))
    }
    selected_orders <- switch(
      input$detail_order,
      Acari = c(
        "Ixodida", "Mesostigmata", "Sarcoptiformes", "Trombidiformes",
        "Opilioacarida", "Holothyrida"
      ),
      Collembola = c(
        "Entomobryomorpha", "Poduromorpha", "Symphypleona", "Neelipleona"
      ),
      input$detail_order
    )

    selected <- switch(
      input$claimed_taxon_rank,
      family = claimed_primer_families |>
        filter(pair_id == input$detail_pair, order %in% selected_orders) |>
        mutate(taxon = family, context = order),
      genus = claimed_primer_genera |>
        filter(pair_id == input$detail_pair, order %in% selected_orders) |>
        mutate(taxon = genus, context = paste(order, family, sep = " · ")),
      subfamily = claimed_primer_subfamilies |>
        filter(pair_id == input$detail_pair, order %in% selected_orders) |>
        mutate(
          taxon = subfamily,
          context = paste(order, family, sep = " · ")
        )
    )

    switch(
      input$claimed_taxon_sort,
      coverage = selected |>
        arrange(pair_scorable_fraction, desc(n_centroids), taxon),
      sample = selected |> arrange(desc(n_centroids), taxon),
      taxon = selected |> arrange(taxon),
      selected |> arrange(desc(pair_median_penalty), taxon)
    )
  })

  claimed_selected_orders <- reactive({
    req(input$detail_order)
    if (isTRUE(full_general_detail())) return(input$detail_order)
    switch(
      input$detail_order,
      Acari = c(
        "Ixodida", "Mesostigmata", "Sarcoptiformes", "Trombidiformes",
        "Opilioacarida", "Holothyrida"
      ),
      Collembola = c(
        "Entomobryomorpha", "Poduromorpha", "Symphypleona", "Neelipleona"
      ),
      input$detail_order
    )
  })

  claimed_taxon_display <- reactive({
    if (identical(input$detail_pair, "BEEPRIME")) return(data.frame())
    x <- claimed_taxon_data()
    if (!nrow(x)) return(data.frame())
    if (identical(input$claimed_taxon_rank, "family")) {
      return(coi_family_display(x))
    }
    usable <- claimed_reference_usable()
    targeted_active <- isTRUE(targeted_zbj_active())
    evidence <- if (isTRUE(full_general_detail())) {
      paste0(format(x$n_centroids, big.mark = ","), " retained sequences")
    } else if (targeted_active) {
      paste0(
        format(x$n_sequences, big.mark = ","), " complete COX1 · ",
        format(x$n_species, big.mark = ","), " species"
      )
    } else {
      paste0(
        format(x$n_centroids, big.mark = ","), " centroids · ",
        format(x$source_records_represented, big.mark = ","), " records"
      )
    }
    unavailable <- rep("—", nrow(x))
    data.frame(
      Taxon = x$taxon,
      Context = x$context,
      Evidence = evidence,
      `Both sites` = paste0(
        x$n_pair_scorable, "/", x$n_centroids, " (",
        round(x$pair_scorable_fraction * 100, 1), "%)"
      ),
      `Forward median` = if (usable) {
        round(x$forward_median_penalty, 1)
      } else {
        unavailable
      },
      `Reverse median` = if (usable) {
        round(x$reverse_median_penalty, 1)
      } else {
        unavailable
      },
      `Pair median` = if (usable) {
        round(x$pair_median_penalty, 1)
      } else {
        unavailable
      },
      `Pair p90` = if (usable) {
        round(x$pair_p90_penalty, 1)
      } else {
        unavailable
      },
      `Terminal-3′ mismatch` = if (usable) {
        round(x$terminal_3_mismatch_fraction_among_scorable * 100, 1)
      } else {
        unavailable
      },
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  })

  claimed_taxon_selection <- reactiveVal(NULL)
  family_provenance_fields <- c("reference_mode", "reference_version", "score_source",
    "source_sha256", "taxonomy_sha256")
  claimed_taxon_selection_observer <- observeEvent(input$claimed_taxon_table_rows_selected, {
    row <- input$claimed_taxon_table_rows_selected
    x <- claimed_taxon_data()
    if (length(row) != 1L || row < 1L || row > nrow(x)) {
      claimed_taxon_selection(NULL)
    } else {
      claimed_taxon_selection(list(pair = input$detail_pair, order = input$detail_order,
        rank = input$claimed_taxon_rank, taxon = x$taxon[row], context = x$context[row],
        provenance = x[row, intersect(family_provenance_fields, names(x)), drop = FALSE]))
    }
  }, ignoreInit = TRUE)
  claimed_selected_taxon <- reactive({
    selected <- claimed_taxon_selection()
    if (is.null(selected) || !identical(selected$pair, input$detail_pair) ||
        !identical(selected$order, input$detail_order) || !identical(selected$rank, input$claimed_taxon_rank)) return(NULL)
    x <- claimed_taxon_data()
    row <- which(x$taxon == selected$taxon & x$context == selected$context)
    if (length(row) != 1L) return(NULL)
    current <- x[row, intersect(family_provenance_fields, names(x)), drop = FALSE]
    previous <- selected$provenance
    if (!identical(current, previous)) {
      # The refresh coordinator has already verified retained accession
      # identities. Re-resolve the family against the new score partition.
      full_modes <- c("full_release", "full_local")
      refreshed <- isTRUE(current$reference_mode %in% full_modes) &&
        isTRUE(previous$reference_mode %in% full_modes) &&
        !identical(current$reference_version, previous$reference_version) &&
        identical(current$score_source, previous$score_source)
      if (!refreshed) return(NULL)
    }
    x[row, , drop = FALSE]
  })

  claimed_raw_scores <- reactive({
    req(input$detail_pair)
    if (isTRUE(custom_detail_active())) {
      path <- custom_detail_record()$expanded_scores_path
      validate(need(
        !is.null(path) && file.exists(path),
        "Expanded custom-primer sequence evidence is no longer available."
      ))
      return(readRDS(path))
    }
    if (isTRUE(full_general_detail())) return(full_general_raw_scores())
    if (input$detail_pair %in% c("ZBJ_ART", "ZBJ_ART_DEG")) {
      return(
        targeted_zbj_sequence_scores |>
          filter(pair_id == input$detail_pair)
      )
    }
    if (identical(input$detail_pair, "BEEPRIME") && beeprime_reference_mode() == "expanded") {
      return(as_tibble(beeprime_reference()$scores))
    }
    x <- read_pair_sequence_evidence(input$detail_pair)
    validate(need(nrow(x) > 0L, paste("Full order-alignment sequence evidence is not yet published for", input$detail_pair)))
    x
  }) |>
    bindCache(input$detail_pair, beeprime_reference_mode(), coi_reference_current()$version, cache = "session")

  claimed_selected_sequence_data <- reactive({
    selected <- claimed_selected_taxon()
    if (is.null(selected)) return(tibble())
    if (identical(input$claimed_taxon_rank, "family")) {
      x <- as_tibble(coi_family_accessions(claimed_family_evidence(), selected))
      return(x |> arrange(accession))
    }
    x <- claimed_raw_scores()
    if (isTRUE(targeted_zbj_active())) {
      x <- x |>
        filter(source_group == input$detail_order)
    } else {
      x <- x |>
        filter(order %in% claimed_selected_orders())
    }
    x <- as_tibble(coi_reference_taxon_filter(x, input$claimed_taxon_rank, selected$taxon))
    if (input$claimed_taxon_rank != "family") x <- as_tibble(coi_reference_taxon_filter(x, "family", selected$family))
    if ("cluster_size" %in% names(x)) {
      x |> arrange(desc(cluster_size), organism_label, accession)
    } else {
      x |> arrange(species, scientific_name, accession)
    }
  })

  claimed_sequence_display <- reactive({
    x <- claimed_selected_sequence_data()
    if (!nrow(x)) return(data.frame())
    pick <- function(column, default = NA) {
      if (column %in% names(x)) x[[column]] else rep(default, nrow(x))
    }
    targeted_active <- isTRUE(targeted_zbj_active())
    organism <- if (targeted_active) {
      coalesce(
        as.character(pick("species", NA_character_)),
        as.character(pick("scientific_name", NA_character_)),
        as.character(pick("ncbi_title", NA_character_)),
        as.character(pick("accession", NA_character_))
      )
    } else {
      coalesce(
        as.character(pick("scientific_name_ncbi", NA_character_)),
        as.character(pick("organism_label", NA_character_)),
        as.character(pick("accession", NA_character_))
      )
    }
    accession <- as.character(pick("accession", ""))
    accession_link <- paste0(
      "<a href=\"https://www.ncbi.nlm.nih.gov/nuccore/",
      vapply(accession, URLencode, character(1), reserved = TRUE),
      "\" target=\"_blank\" rel=\"noopener\">",
      accession,
      "</a>"
    )
    family_view <- identical(input$claimed_taxon_rank, "family")
    pair_penalty <- if (family_view) {
      ifelse(x$pair_scored, round(as.numeric(x$pair_penalty), 2), NA_real_)
    } else if (claimed_reference_usable()) {
      round(as.numeric(pick("pair_penalty", NA_real_)), 2)
    } else {
      rep("—", nrow(x))
    }
    display <- data.frame(
      Accession = accession_link,
      Organism = organism,
      Family = as.character(pick(if (family_view) "family_label" else "family", NA_character_)),
      Genus = as.character(pick("genus", NA_character_)),
      `Records represented` = if (targeted_active) {
        rep(1L, nrow(x))
      } else {
        as.integer(pick("cluster_size", 1L))
      },
      `Both sites` = ifelse(
        pick("pair_scorable", FALSE) %in% TRUE,
        "yes",
        "no"
      ),
      `Pair penalty` = pair_penalty,
      `F mismatches` = as.integer(pick("forward_mismatch_count", NA_integer_)),
      `R mismatches` = as.integer(pick("reverse_mismatch_count", NA_integer_)),
      `Terminal-3′ mismatches` =
        as.integer(pick("forward_terminal_3_mismatches", 0L)) +
        as.integer(pick("reverse_terminal_3_mismatches", 0L)),
      `Forward binding sequence (primer-oriented 5′→3′)` =
        as.character(pick(
          "forward_binding_sequence_primer_oriented",
          NA_character_
        )),
      `Reverse binding sequence (primer-oriented 5′→3′)` =
        as.character(pick(
          "reverse_binding_sequence_primer_oriented",
          NA_character_
        )),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    if (family_view) {
      f <- x$forward_scorable %in% TRUE
      r <- x$reverse_scorable %in% TRUE
      display$`Both sites` <- c("Neither", "Forward only", "Reverse only", "Both")[1L + f + 2L * r]
      names(display)[names(display) == "Both sites"] <- "Scorable sites"
    }
    display
  })

  output$claimed_primer_metrics <- renderUI({
    if (identical(input$claimed_taxon_rank, "family")) return(NULL)
    overall <- claimed_pair_overall()
    scope <- claimed_selected_scope()
    if (!nrow(overall)) {
      return(div(class = "callout", "No expanded-reference summary is available."))
    }
    scope_n <- if (nrow(scope)) scope$n_centroids else 0
    scope_available <- if (nrow(scope)) {
      paste0(
        scope$n_pair_scorable, "/", scope$n_centroids, " (",
        round(scope$pair_scorable_fraction * 100, 1), "%)"
      )
    } else {
      "not represented"
    }
    usable <- claimed_reference_usable()
    penalty_text <- if (usable) {
      if (nrow(scope) && is.finite(scope$pair_median_penalty)) {
        round(scope$pair_median_penalty, 1)
      } else {
        "NA"
      }
    } else {
      "—"
    }
    reference_value <- if (isTRUE(targeted_zbj_active())) {
      format(scope$n_sequences, big.mark = ",")
    } else {
      format(overall$n_centroids, big.mark = ",")
    }
    reference_label <- if (isTRUE(full_general_detail())) {
      "retained COI references"
    } else if (identical(input$detail_pair, "BEEPRIME") && beeprime_reference_mode() == "expanded") {
      "expanded bee sequences"
    } else if (isTRUE(targeted_zbj_active())) {
      "complete COX1 sequences"
    } else {
      "author COI centroids"
    }
    div(
      class = "metric-row",
      div(
        class = "metric",
        tags$b(reference_value),
        span(reference_label)
      ),
      div(
        class = "metric",
        tags$b(format(scope_n, big.mark = ",")),
        span(paste(input$detail_order, if (isTRUE(full_general_detail())) "retained references" else "centroids"))
      ),
      div(
        class = "metric",
        tags$b(scope_available),
        span("selected-group sites present")
      ),
      div(
        class = "metric",
        tags$b(penalty_text),
        span("selected-group median penalty")
      ),
      div(
        class = "metric",
        tags$b(if (usable) "usable" else "blocked"),
        span("reference suitability")
      )
    )
  })

  output$claimed_primer_interpretation <- renderUI({
    if (identical(input$claimed_taxon_rank, "family") && !isTRUE(targeted_zbj_active())) return(NULL)
    overall <- claimed_pair_overall()
    claim <- primer_target_claims |>
      filter(pair_id == input$detail_pair) |>
      slice(1)
    scope <- claimed_selected_scope()
    if (!nrow(overall)) return(NULL)
    if (identical(input$detail_pair, "BEEPRIME") && beeprime_reference_mode() == "expanded") {
      return(div(class = "callout tiny", beeprime_reference()$label, " · ", beeprime_reference()$version,
                 ". The selected bee reference does not estimate fit outside bees."))
    }

    if (isTRUE(full_general_detail())) {
      return(div(
        class = "callout tiny mb-3",
        strong("Selected full COI cohort. "),
        input$detail_order, " contains ", format(scope$n_centroids, big.mark = ","),
        " retained references; ", format(scope$n_pair_scorable, big.mark = ","),
        " contain both scorable sites (", round(scope$pair_scorable_fraction * 100, 1), "%). ",
        "Version: ", coi_reference_current()$version,
        ". Family and sequence rows use these same accessions. Missing sites are coverage gaps; penalties describe sequence fit, not PCR probability."
      ))
    }

    if (isTRUE(targeted_zbj_active())) {
      targeted <- targeted_zbj_scope()
      comparison_pair <- if (input$detail_pair == "ZBJ_ART") {
        "ZBJ_ART_DEG"
      } else {
        "ZBJ_ART"
      }
      comparison <- targeted_zbj_overall |>
        filter(
          pair_id == comparison_pair,
          source_group == input$detail_order
        ) |>
        slice(1)
      manifest <- targeted_zbj_manifest |>
        filter(source_group == input$detail_order) |>
        slice(1)
      comparison_label <- if (comparison_pair == "ZBJ_ART_DEG") {
        "degenerate variant"
      } else {
        "original ZBJ"
      }
      return(div(
        class = "callout mb-3",
        strong("Site-complete ZBJ reference. "),
        input$detail_order, " is represented by ", targeted$n_sequences,
        " complete COX1 sequences from ", targeted$n_species,
        " species; ", targeted$n_pair_scorable, " (",
        round(targeted$pair_scorable_fraction * 100, 1),
        "%) contain both scorable sites. The median mismatch penalty is ",
        round(targeted$pair_median_penalty, 1), " versus ",
        round(comparison$pair_median_penalty, 1), " for the ",
        comparison_label, ". ",
        if (
          input$detail_pair == "ZBJ_ART_DEG"
        ) {
          paste0(
            "The lower in-silico mismatch score must not be called better PCR: ",
            "Elbrecht et al. (2019) observed reduced amplification efficiency ",
            "for this more-degenerate variant. "
          )
        },
        "The complete mitochondrial records were sampled reproducibly from ",
        manifest$ncbi_records_found, " available NCBI records. Family and genus ",
        "rows reveal which lineages drive the group result; raw sequence counts ",
        "are not a balanced abundance sample."
      ))
    }

    if (!isTRUE(overall$reference_suitable)) {
      return(div(
        class = "callout taxon-alert mb-3",
        strong("Reference-site failure — not primer failure. "),
        overall$reference_limitation_reason,
        " The sparse penalty subset is withheld from biological interpretation. ",
        "The exact available and unavailable sequences remain inspectable below, ",
        "but a site-complete, taxonomically balanced COI reference is required ",
        "before treating these penalties as lineage performance."
      ))
    }

    claim_text <- if (isTRUE(custom_detail_active())) {
      "Session custom primer pair"
    } else if (nrow(claim)) {
      claim$claim_label
    } else {
      "Expanded reference result"
    }
    selected_text <- if (nrow(scope) && is.finite(scope$pair_median_penalty)) {
      paste0(
        input$detail_order, " has median penalty ",
        round(scope$pair_median_penalty, 1), " across ",
        scope$n_pair_scorable, " scorable centroids; ",
        round(scope$terminal_3_mismatch_fraction_among_scorable * 100, 1),
        "% have at least one terminal-3′ mismatch."
      )
    } else {
      paste0(input$detail_order, " is not represented in this reference.")
    }

    if (
      input$detail_pair %in% c("NOSPID", "NOSPI2_LAURELIN") &&
        identical(input$detail_order, "Araneae") &&
        nrow(scope)
    ) {
      selected_text <- paste0(
        selected_text,
        " This strong host-order mismatch pattern is consistent with spider ",
        "suppression, but the family/genus table is needed to find escape lineages."
      )
    }

    div(
      class = "callout mb-3",
      strong(claim_text, ". "),
      selected_text,
      if (nrow(claim) && claim$pair_validation_status == "hybrid_unvalidated_pair") {
        paste0(
          " This exact hybrid pair is unvalidated and does not inherit full-pair ",
          "support from the two component-primer papers."
        )
      },
      " PrimerMiner penalties are relative mismatch-risk scores, not PCR probabilities."
    )
  })

  output$claimed_phylogeny_group_table <- renderUI({
    if (identical(input$claimed_taxon_rank, "family") && !isTRUE(targeted_zbj_active())) return(NULL)
    if (isTRUE(full_general_detail())) return(NULL)
    if (identical(input$detail_pair, "BEEPRIME") && beeprime_reference_mode() == "expanded") return(NULL)
    req(input$detail_pair, input$detail_order)
    group_type <- switch(
      input$detail_order,
      Lepidoptera = "Lepidoptera study lens",
      Acari = "Composite clade",
      Collembola = "Composite clade",
      NULL
    )
    if (is.null(group_type)) return(NULL)
    if (isTRUE(targeted_zbj_active())) {
      x <- targeted_zbj_study_groups |>
        filter(
          pair_id == input$detail_pair,
          source_group == input$detail_order
        ) |>
        mutate(
          display_group = study_group,
          n_centroids = n_sequences,
          group_caveat = case_when(
            study_group == "Microlepidoptera (operational grade)" ~
              "Operational and non-monophyletic; use this as a study lens.",
            study_group == "Macroheterocera (macro-moth core)" ~
              "Phylogenetic macro-moth core rather than a body-size cutoff.",
            study_group == "Butterflies (Papilionoidea)" ~
              "Shown separately instead of forcing butterflies into a moth size bin.",
            study_group == "Boundary / convention-sensitive moths" ~
              "Placement in a micro/macro bin varies by convention.",
            study_group == "Acari" ~
              "Composite arachnid clade; not a single modern order.",
            study_group == "Collembola" ~
              "Composite hexapod clade; not a single modern order.",
            TRUE ~ ""
          )
        )
    } else {
      x <- claimed_primer_phylogeny_groups |>
        filter(
          pair_id == input$detail_pair,
          display_group_type == group_type
        )
      if (input$detail_order %in% c("Acari", "Collembola")) {
        x <- x |> filter(display_group == input$detail_order)
      }
    }
    if (!nrow(x)) return(NULL)
    usable <- claimed_reference_usable()
    rows <- lapply(seq_len(nrow(x)), function(i) {
      row <- x[i, ]
      tags$tr(
        tags$td(strong(row$display_group)),
        tags$td(paste0(
          format(row$n_centroids, big.mark = ","),
          if (isTRUE(targeted_zbj_active())) " complete COX1 records" else " centroids"
        )),
        tags$td(paste0(
          row$n_pair_scorable, "/", row$n_centroids, " (",
          round(row$pair_scorable_fraction * 100, 1), "%)"
        )),
        tags$td(if (
          usable && is.finite(row$pair_median_penalty)
        ) round(row$pair_median_penalty, 1) else "—"),
        tags$td(row$group_caveat)
      )
    })
    tagList(
      h5(if (identical(input$detail_order, "Lepidoptera")) {
        "Micro-/macrolepidoptera study lens"
      } else {
        paste(input$detail_order, "composite reference")
      }),
      div(
        class = "scroll-table mb-3",
        tags$table(
          class = "table-atlas",
          tags$thead(tags$tr(lapply(
            c("Group", "Evidence", "Both sites", "Pair median", "Definition note"),
            tags$th
          ))),
          tags$tbody(rows)
        )
      )
    )
  })

  output$coi_family_context <- renderUI({
    req(input$detail_order, input$detail_pair)
    choices <- order_pair_choices()
    pair <- names(choices)[match(input$detail_pair, choices)]
    reference <- coi_reference_current()$version
    selected <- paste(pair, input$detail_order, sep = " · ")
    note <- if (identical(input$detail_pair, "BEEPRIME")) {
      if (identical(input$detail_order, "Hymenoptera")) {
        "The BeePrime study below uses its own reference alignment and denominator."
      } else {
        "BeePrime family evidence is available in its separate Hymenoptera study cohort."
      }
    } else if (isTRUE(targeted_zbj_active())) {
      "The targeted ZBJ sample below has its own accession set and denominator."
    }
    tagList(
      p(class = "atlas-context-line", strong(selected), " · Heatmap reference ", reference),
      if (!is.null(note)) p(class = "callout tiny",
        "Accession-backed family scores from the heatmap cohort are unavailable for this comparison. ", note)
    )
  })

  output$claimed_taxon_notice <- renderUI({
    if (identical(input$claimed_taxon_rank, "family")) {
      evidence <- claimed_family_evidence()
      if (!evidence$available) return(div(class = "callout taxon-alert", evidence$reason))
      if (!nrow(claimed_taxon_data())) return(div(class = "callout",
        "This target group has no retained accessions in the selected cohort."))
      return(p(class = "tiny mb-2",
        "Site counts use all retained accessions. Penalties use the accessions with finite scores at the indicated site or pair. Small samples and incomplete sites limit interpretation. Select a row to inspect its accessions."))
    }
    if (!nrow(claimed_taxon_data())) {
      return(div(
        class = "callout",
        "No rows are available at this rank. Try families or a represented group."
      ))
    }
    if (!claimed_reference_usable()) {
      return(div(
        class = "callout taxon-alert mb-2",
        strong("Why the penalty columns contain “—”. "),
        "The selected reference does not contain both primer-binding regions for ",
        "enough sequences. The app therefore shows binding-site availability but ",
        "does not turn a sparse, biased subset into a biological penalty estimate. ",
        "This is unavailable evidence, not zero penalty and not PCR failure."
      ))
    }
    p(
      class = "tiny mb-2",
      "Search globally, filter individual columns, or sort by any header. Select ",
      "one row to open the exact scored sequences and organisms below."
    )
  })

  output$claimed_reference_intro <- renderUI({
    if (identical(input$claimed_taxon_rank, "family")) return(NULL)
    if (isTRUE(full_general_detail())) return(div(
      class = "callout taxon-info",
      strong("Full retained COI reference. "), coi_reference_status(coi_reference_current()),
      " Family and genus rows resolve this selected cohort to exact accessions and aligned binding sequences. Unresolved taxonomy and incomplete binding sites retain their own denominators."
    ))
    div(
      class = "callout taxon-info",
      strong("Named reference evidence. "),
      "This panel reports the selected study, targeted COX1, or session reference. Its taxonomy and exact-sequence rows retain that reference's denominator; incomplete binding regions remain visible."
    )
  })

  output$claimed_family_cohort <- renderUI({
    req(identical(input$claimed_taxon_rank, "family"), input$detail_pair != "BEEPRIME")
    evidence <- claimed_family_evidence()
    rows <- claimed_taxon_data()
    if (!nrow(rows)) return(NULL)
    source <- switch(rows$reference_mode[[1L]],
      full_local = "Verified local frozen COI build",
      full_release = "Published frozen COI release",
      session_full = "Session pair on the verified frozen COI alignment",
      targeted_zbj_complete_cox1 = "Targeted ZBJ complete COX1 sample")
    div(class = "callout tiny",
      strong(source), " · ", rows$reference_version[[1L]], " · ", code(rows$score_source[[1L]]),
      if (any(!is.na(c(rows$source_sha256[[1L]], rows$taxonomy_sha256[[1L]])))) tags$details(
        tags$summary("Source checksums"),
        if (!is.na(rows$source_sha256[[1L]])) div("Scores ", code(rows$source_sha256[[1L]])),
        if (!is.na(rows$taxonomy_sha256[[1L]])) div("Taxonomy ", code(rows$taxonomy_sha256[[1L]]))),
      p(class = "mb-0",
        input$detail_order, " · ", sum(rows$n_retained), " retained · ",
        sum(rows$n_pair_scorable), " both sites scorable · ", sum(rows$n_pair_scored),
        " pair penalties · ", sum(rows$n_retained[!rows$family_resolved]), " family unresolved",
        if (rows$reference_mode[[1L]] %in% c("full_local", "full_release", "session_full")) {
          paste0(". Whole cohort: ", sum(evidence$summary$n_pair_scorable), "/",
            sum(evidence$summary$n_retained), " with both sites scorable.")
        } else {
          ". This sample comprises complete mitochondrial COX1 records from the selected ZBJ source group."
        }))
  })

  output$claimed_taxon_table <- DT::renderDT({
    x <- claimed_taxon_display()
    if (!nrow(x)) {
      return(DT::datatable(
        data.frame(`Taxonomic summary` = character()),
        rownames = FALSE,
        selection = "none",
        options = list(
          dom = "t",
          language = list(
            emptyTable = "No taxon rows for this pair and group."
          )
        )
      ))
    }
    selected <- claimed_selected_taxon()
    raw <- claimed_taxon_data()
    selected_row <- if (is.null(selected)) integer() else which(raw$taxon == selected$taxon & raw$context == selected$context)
    DT::datatable(
      x,
      rownames = FALSE,
      filter = "top",
      selection = list(mode = "single", target = "row", selected = selected_row),
      class = "compact stripe hover order-column",
      options = list(
        pageLength = 20,
        lengthMenu = c(10, 20, 50, 100),
        scrollX = TRUE,
        scrollY = "520px",
        scrollCollapse = TRUE,
        autoWidth = TRUE,
        order = list(),
        search = list(regex = FALSE, caseInsensitive = TRUE),
        rowCallback = DT::JS("function(row) { row.tabIndex = 0; }"),
        language = list(
          search = "Search all columns:",
          select = list(rows = "%d row selected")
        )
      )
    )
  }, server = TRUE)

  output$claimed_sequence_intro <- renderUI({
    selected <- claimed_selected_taxon()
    if (is.null(selected)) {
      if (!nrow(claimed_taxon_data())) return(NULL)
      return(div(
        class = "callout",
        "Select a family, genus, or subfamily row above to inspect the exact ",
        "reference sequences used in its score."
      ))
    }
    x <- claimed_selected_sequence_data()
    if (!nrow(x)) {
      return(div(
        class = "callout taxon-alert",
        "No sequence-level rows could be recovered for this selection."
      ))
    }
    if (identical(input$claimed_taxon_rank, "family")) return(div(
      class = "callout taxon-info", strong(selected$taxon), " · ", selected$taxonomic_order,
      " · ", selected$n_retained, " retained accessions · ", selected$n_pair_scorable,
      " both sites scorable · ", selected$n_pair_scored, " pair penalties · ",
      selected$reference_version, ". Accession links open the versioned NCBI records."
    ))
    if (isTRUE(full_general_detail())) return(div(
      class = "callout taxon-info", strong(paste0(selected$taxon, ". ")),
      format(nrow(x), big.mark = ","), " exact retained references from ", input$detail_order,
      " were scored in ", coi_reference_current()$version,
      ". Accessions open their source NCBI records; the FASTA download contains the exact frozen aligned sequences used for scoring."
    ))
    if (isTRUE(targeted_zbj_active())) {
      return(div(
        class = "callout taxon-info",
        strong(paste0(selected$taxon, ". ")),
        paste0(
          nrow(x), " versioned complete-COX1 record",
          if (nrow(x) == 1L) "" else "s",
          " were scored. Each accession opens the exact NCBI record; the FASTA ",
          "download contains the complete COX1 coding sequences used for alignment."
        )
      ))
    }
    represented <- sum(x$cluster_size, na.rm = TRUE)
    div(
      class = "callout taxon-info",
      strong(paste0(selected$taxon, ". ")),
      paste0(
        nrow(x), " exact 99.5%-clustered centroid sequence",
        if (nrow(x) == 1L) "" else "s",
        " were scored, representing ", format(represented, big.mark = ","),
        " source records. Gurten et al. Supplement 5 exposes each scored centroid ",
        "accession and cluster size, but not the identifiers of every cluster member. ",
        "Therefore the table and FASTA identify the exact scored representatives; ",
        "the complete membership of all represented records cannot be reconstructed ",
        "from that supplement."
      )
    )
  })

  output$claimed_sequence_downloads <- renderUI({
    selected <- claimed_selected_taxon()
    if (is.null(selected)) return(NULL)
    family_view <- identical(input$claimed_taxon_rank, "family")
    alignment_available <- if (!family_view) TRUE else
      selected$reference_mode %in% c("full_local", "full_release", "session_full") ||
        (isTRUE(targeted_zbj_active()) && file.exists(targeted_zbj_fasta_path()))
    div(
      class = "sequence-evidence-actions",
      downloadButton(
        "download_claimed_sequence_evidence",
        "Download evidence CSV",
        class = "btn-sm"
      ),
      if (alignment_available) downloadButton(
        "download_claimed_sequences_fasta",
        if (isTRUE(full_general_detail()) || (family_view && isTRUE(custom_detail_active()))) {
          "Download exact aligned FASTA"
        } else "Download exact FASTA",
        class = "btn-sm"
      ) else span(class = "tiny", "Source FASTA unavailable on this installation.")
    )
  })

  output$claimed_sequence_table <- DT::renderDT({
    x <- claimed_sequence_display()
    if (!nrow(x)) {
      return(DT::datatable(
        data.frame(`Exact sequence evidence` = character()),
        rownames = FALSE,
        selection = "none",
        options = list(
          dom = "t",
          language = list(
            emptyTable = "Select a summary row to load exact sequence evidence."
          )
        )
      ))
    }
    table <- DT::datatable(
      x,
      rownames = FALSE,
      filter = "top",
      escape = -1L,
      selection = "none",
      class = "compact stripe hover order-column",
      options = list(
        pageLength = 15,
        lengthMenu = c(10, 15, 25, 50, 100),
        scrollX = TRUE,
        scrollY = "380px",
        scrollCollapse = TRUE,
        autoWidth = TRUE,
        order = list(list(4, "desc"), list(1, "asc")),
        search = list(regex = FALSE, caseInsensitive = TRUE),
        language = list(search = "Search exact evidence:")
      )
    )
    DT::formatStyle(
      table,
      columns = c(
        "Forward binding sequence (primer-oriented 5′→3′)",
        "Reverse binding sequence (primer-oriented 5′→3′)"
      ),
      fontFamily = "ui-monospace, SFMono-Regular, Menlo, monospace",
      whiteSpace = "nowrap"
    )
  })

  output$claimed_primer_sources <- renderUI({
    claim <- primer_target_claims |>
      filter(pair_id == input$detail_pair) |>
      slice(1)
    pair_rows <- order_lens_primers() |>
      filter(pair_id == input$detail_pair)
    keys <- if (nrow(claim)) {
      trimws(str_split(claim$source_keys, "\\|")[[1]])
    } else {
      unique(pair_rows$source_key)
    }
    family_view <- identical(input$claimed_taxon_rank, "family")
    if (isTRUE(full_general_detail()) || isTRUE(targeted_zbj_active()) ||
        (family_view && isTRUE(custom_detail_active()) && isTRUE(claimed_family_evidence()$available))) {
      keys <- unique(c(keys, "ncbi_nucleotide", "rentrez2017"))
    } else if (!family_view) {
      keys <- unique(c(keys, "beeprime2026_suppl5"))
    }
    if (!isTRUE(full_general_detail()) && identical(input$detail_order, "Lepidoptera") &&
        (!family_view || isTRUE(targeted_zbj_active()))) {
      keys <- unique(c(keys, "mitter2017", "kristensen2007"))
    }
    source_rows <- citations |> filter(key %in% keys)
    div(
      h5(if (nrow(claim)) {
        "Claim and validation sources"
      } else {
        "Primer and expanded-reference sources"
      }),
      p(if (family_view) {
        if (nrow(claim)) claim$claim_note else if (isTRUE(custom_detail_active())) {
          "This pair uses the primer sequences and binding coordinates selected in the current session."
        }
      } else if (isTRUE(full_general_detail())) {
        paste0("Primer provenance comes from the curated library. Taxonomy and binding-site evidence use the retained NCBI accession cohort ",
               coi_reference_current()$version, "; unresolved ranks remain explicit.",
               if (nrow(claim)) paste0(" Publication claim: ", claim$claim_note) else "")
      } else if (isTRUE(custom_detail_active())) {
        paste0(
          "The primer sequences were entered in this session. Their coordinates ",
          "were alignment-derived on NC_001322.1; the taxonomic drill-down was ",
          "calculated on the Gurten et al. clustered COI reference."
        )
      } else if (nrow(claim)) {
        claim$claim_note
      } else {
        paste0(
          "Primer provenance comes from the curated primer library. Family, genus, ",
          "accession, and binding-site evidence comes from the shared Gurten et al. ",
          "67,352-centroid reference."
        )
      }),
      tagList(lapply(seq_len(nrow(source_rows)), function(i) {
        div(
          class = "cite-card",
          strong(source_rows$short_citation[i]),
          div(source_rows$title[i]),
          citation_link(source_rows[i, ], "Open source ↗")
        )
      }))
    )
  })

  output$download_claimed_taxa <- downloadHandler(
    filename = function() {
      paste0(
        input$detail_pair, "_", input$detail_order, "_",
        input$claimed_taxon_rank,
        if (identical(input$claimed_taxon_rank, "family")) "_evidence.csv" else "_expanded_reference.csv"
      )
    },
    content = function(file) {
      write.csv(claimed_taxon_data(), file, row.names = FALSE, na = "")
    }
  )

  selected_sequence_filename <- reactive({
    selected <- claimed_selected_taxon()
    req(selected)
    taxon_slug <- gsub(
      "(^_+|_+$)",
      "",
      gsub("[^A-Za-z0-9]+", "_", selected$taxon)
    )
    paste(
      input$detail_pair,
      input$detail_order,
      input$claimed_taxon_rank,
      if (identical(input$claimed_taxon_rank, "family")) gsub("[^A-Za-z0-9]+", "_", selected$taxonomic_order),
      taxon_slug,
      sep = "_"
    )
  })

  output$download_claimed_sequence_evidence <- downloadHandler(
    filename = function() {
      paste0(selected_sequence_filename(), if (identical(input$detail_pair, "BEEPRIME")) paste0("_", beeprime_reference()$version) else "", "_sequence_evidence.csv")
    },
    content = function(file) {
      x <- claimed_selected_sequence_data()
      req(nrow(x) > 0L)
      write.csv(x, file, row.names = FALSE, na = "")
    }
  )

  targeted_zbj_fasta_path <- function() file.path(
    "data", "external", "targeted_zbj", "raw", paste0(input$detail_order, "_complete_COX1.fasta")
  )

  output$download_claimed_sequences_fasta <- downloadHandler(
    filename = function() {
      paste0(selected_sequence_filename(), if (identical(input$detail_pair, "BEEPRIME")) paste0("_", beeprime_reference()$version) else "", "_exact_sequences.fasta")
    },
    content = function(file) {
      selected_rows <- claimed_selected_sequence_data()
      req(nrow(selected_rows) > 0L)
      family_view <- identical(input$claimed_taxon_rank, "family")
      if (isTRUE(full_general_detail()) || (family_view && isTRUE(custom_detail_active()))) {
        sequences <- coi_reference_selected_alignments(coi_reference_current(), selected_rows$accession)
        writeLines(unlist(lapply(seq_along(sequences), function(i) {
          sequence <- sequences[[i]]
          starts <- seq(1L, nchar(sequence), by = 80L)
          c(paste0(">", names(sequences)[i]), substring(sequence, starts, pmin(starts + 79L, nchar(sequence))))
        }), use.names = FALSE), file, useBytes = TRUE)
        return(invisible(NULL))
      }
      source_path <- if (identical(input$detail_pair, "BEEPRIME") && beeprime_reference_mode() == "expanded") {
        beeprime_reference_alignment_path(beeprime_reference())
      } else if (isTRUE(targeted_zbj_active())) {
        targeted_zbj_fasta_path()
      } else {
        file.path(
          "data", "external", "gurten2026", "ClusteredReferences.fasta"
        )
      }
      validate(need(file.exists(source_path), "The source FASTA is unavailable."))
      sequences <- parse_fasta(source_path)
      fasta_accessions <- sub(
        "^_R_",
        "",
        sub(" .*", "", names(sequences))
      )
      keep <- fasta_accessions %in% selected_rows$accession
      validate(need(
        setequal(fasta_accessions[keep], selected_rows$accession),
        "The source FASTA does not contain every selected accession."
      ))
      sequences <- sequences[keep]
      lines <- unlist(lapply(seq_along(sequences), function(i) {
        sequence <- sequences[[i]]
        starts <- seq(1L, nchar(sequence), by = 80L)
        c(
          paste0(">", names(sequences)[i]),
          substring(
            sequence,
            starts,
            pmin(starts + 79L, nchar(sequence))
          )
        )
      }), use.names = FALSE)
      writeLines(lines, file, useBytes = TRUE)
    }
  )

  output$download_detail <- downloadHandler(
    filename = function() {
      paste0(input$detail_order, "_", input$detail_pair, "_PrimerMiner_components.csv")
    },
    content = function(file) {
      detail <- order_lens_position_scores() |>
        filter(order == input$detail_order, pair_id == input$detail_pair)
      write.csv(detail, file, row.names = FALSE, na = "")
    }
  )

  observeEvent(input$open_lineage, {
    updateSelectInput(session, "lineage_marker", selected = "COI")
    updateSelectizeInput(session, "lineage_pair", selected = input$detail_pair)
    updateSelectizeInput(session, "lineage_target", selected = input$detail_order)
    updateNavbarPage(session, "main_nav", selected = "taxa")
  })

  observeEvent(input$lineage_marker, {
    available <- if (identical(input$lineage_marker, "18S")) {
      pr2_map_sets |>
        transmute(pair_id, pair_label)
    } else {
      catalog_pairs |> filter(marker_id == input$lineage_marker)
    }
    updateSelectizeInput(
      session, "lineage_pair",
      choices = setNames(available$pair_id, available$pair_label),
      selected = available$pair_id[1], server = TRUE
    )
    targets <- if (input$lineage_marker == "COI") {
      sort(unique(c(claimed_primer_orders$order, names(coi_reference_current()$counts))))
    } else if (input$lineage_marker == "18S") {
      sort(unique(na.omit(pr2_18s_sets$specificity)))
    } else {
      "Fungi"
    }
    updateSelectizeInput(session, "lineage_target", choices = c("All", targets), selected = "All", server = TRUE)
  }, ignoreInit = FALSE)

  observe({
    req(identical(input$lineage_marker, "COI"), input$lineage_pair)
    targets <- if (input$lineage_pair == "BEEPRIME") sort(unique(claimed_primer_orders$order)) else sort(names(coi_reference_current()$counts))
    current <- isolate(input$lineage_target)
    choices <- c("All", targets)
    updateSelectizeInput(session, "lineage_target", choices = choices,
      selected = if (!is.null(current) && current %in% choices) current else "All", server = TRUE)
  })

  lineage_geography <- reactive({
    req(input$lineage_marker)
    if (input$lineage_marker != "COI") return(tibble())
    if (identical(input$lineage_pair, "BEEPRIME") && beeprime_reference_mode() == "expanded") {
      panel <- beeprime_reference()
      if (!panel$available) return(region_geography_catalog[0, ])
      return(as_tibble(panel$geography))
    }
    if (!identical(input$lineage_pair, "BEEPRIME")) return(as_tibble(coi_reference_geography(coi_reference_current())))
    region_geography_catalog
  }) |> bindCache(input$lineage_marker, input$lineage_pair, beeprime_reference_mode(), coi_reference_current()$version, cache = "session")

  lineage_eligible_origins <- reactive({
    req(input$lineage_marker, input$lineage_pair)
    if (input$lineage_marker != "COI") return(tibble())
    taxonomy <- if (identical(input$lineage_pair, "BEEPRIME") && beeprime_reference_mode() == "expanded") {
      as_tibble(beeprime_reference()$scores)
    } else if (!identical(input$lineage_pair, "BEEPRIME")) {
      as_tibble(coi_reference_current()$taxonomy)
    } else expanded_reference_taxonomy
    if (!nrow(taxonomy)) return(tibble())
    if (!is.null(input$lineage_target) && input$lineage_target != "All") taxonomy <- taxonomy |> filter(order == input$lineage_target)
    reference_origin_join(taxonomy, lineage_geography())
  })

  observe({
    geo <- lineage_eligible_origins()
    countries <- sort(unique(na.omit(geo[["country_or_territory"]])))
    selected <- isolate(input$lineage_country)
    choices <- c("All", countries)
    updateSelectizeInput(session, "lineage_country", choices = choices,
      selected = if (isTRUE(selected %in% choices)) selected else "All", server = TRUE)
  })
  observe({
    geo <- lineage_eligible_origins()
    if (nrow(geo) && !is.null(input$lineage_country) && input$lineage_country != "All") {
      geo <- geo |> filter(country_or_territory == input$lineage_country)
    }
    localities <- sort(unique(na.omit(geo[["locality"]])))
    selected <- isolate(input$lineage_locality)
    choices <- c("All", localities)
    updateSelectizeInput(session, "lineage_locality", choices = choices,
      selected = if (isTRUE(selected %in% choices)) selected else "All", server = TRUE)
  })

  lineage_scope <- reactive({
    eligible <- lineage_eligible_origins()
    selected <- eligible
    if (nrow(selected) && !is.null(input$lineage_country) && input$lineage_country != "All") {
      selected <- selected |> filter(country_or_territory == input$lineage_country)
    }
    if (nrow(selected) && !is.null(input$lineage_locality) && input$lineage_locality != "All") {
      selected <- selected |> filter(locality == input$lineage_locality)
    }
    list(taxonomy = selected, geography = eligible)
  })

  format_origin_count <- function(n) format(n, trim = TRUE, big.mark = ",")

  origin_breakdown <- function(rows) {
    counts <- reference_origin_counts(rows)
    paste(format_origin_count(counts), c("with coordinates", "locality only", "country only", "unknown"), collapse = " · ")
  }

  origin_location_table <- function(rows) {
    if (!nrow(rows)) return(data.frame(`Country / territory` = character(), Locality = character(),
      `Origin evidence` = character(), References = integer(), check.names = FALSE))
    rows |>
      transmute(`Country / territory` = coalesce(country_or_territory, "Unknown"),
        Locality = coalesce(locality, "Unreported"),
        `Origin evidence` = recode(geographic_resolution, coordinates = "Coordinates",
          locality = "Locality only", country = "Country only", unresolved = "Unknown")) |>
      count(`Country / territory`, Locality, `Origin evidence`, name = "References", sort = TRUE)
  }

  output$lineage_denominator <- renderUI({
    req(input$lineage_marker, input$lineage_pair)
    if (input$lineage_marker != "COI") return(div(
      class = "callout tiny",
      marker_registry$display_name[match(input$lineage_marker, marker_registry$marker_id)],
      " geography and lineage partitions are scheduled for an expanded reference release. Primer combinations and mapped positions are already available in Primer map."
    ))
    eligible <- lineage_scope()$geography
    if (!nrow(eligible)) return(div(class = "callout tiny", "No accession-level origin evidence is available for this reference and target group."))
    selected <- nrow(lineage_scope()$taxonomy)
    located <- sum(eligible$geographic_resolution != "unresolved")
    notice <- if (input$lineage_pair != "BEEPRIME") coi_reference_geography_notice(coi_reference_current())
    div(class = "callout tiny",
      strong(paste0(format_origin_count(located), " / ", format_origin_count(nrow(eligible)), " eligible references have a reported origin.")),
      br(), origin_breakdown(eligible),
      br(), "Country and locality filters retain ", format_origin_count(selected), if (selected == 1L) " reference." else " references.",
      if (!is.null(notice)) tagList(br(), notice))
  })

  output$lineage_origin_map <- renderUI({
    req(input$lineage_marker == "COI", input$lineage_pair)
    selected <- lineage_scope()$taxonomy
    if (!nrow(selected)) return(div(class = "callout", "No reference records match this origin selection."))
    points <- selected |> transmute(latitude, longitude, group = "Origin", label = normalized_location)
    tagList(p(class = "tiny", origin_breakdown(selected)),
      reference_origin_world_map(points, basemap_url = atlas_asset_url("world-origin-basemap.svg")))
  })

  output$lineage_origin_locations <- renderDT({
    datatable(origin_location_table(lineage_scope()$taxonomy), rownames = FALSE, selection = "none",
      options = list(pageLength = 10, scrollX = TRUE, order = list()))
  }, server = TRUE)

  lineage_summary_table <- function(source, rank) {
    if (input$lineage_marker != "COI" || is.null(input$lineage_pair)) return(tibble())
    if (input$lineage_pair != "BEEPRIME") {
      if (!nrow(coi_reference_current()$taxonomy)) return(tibble())
      rows <- lineage_raw_scores()
      if (!is.null(input$lineage_target) && input$lineage_target != "All") rows <- rows |> filter(order == input$lineage_target)
      rows <- rows |> filter(accession %in% lineage_scope()$taxonomy$accession)
      if (!nrow(rows)) return(tibble())
      groups <- c("pair_id", "pair_label", "order", "family")
      if (rank %in% c("subfamily", "genus")) groups <- c(groups, rank)
      return(as_tibble(summarize_expanded_primer_scores(rows, groups)) |>
        rename(n_sequences = n_centroids) |>
        mutate(reference_mode = "full", reference_version = coi_reference_current()$version))
    }
    if (beeprime_reference_mode() == "expanded") {
      panel <- beeprime_reference()
      if (!panel$available) return(tibble())
      rows <- lineage_raw_scores()
      if (!is.null(input$lineage_target) && input$lineage_target != "All") rows <- rows |> filter(order == input$lineage_target)
      allowed <- lineage_scope()$taxonomy$accession
      rows <- rows |> filter(accession %in% allowed)
      if (!nrow(rows)) return(tibble())
      groups <- c("pair_id", "pair_label", "order", "family")
      if (rank %in% c("subfamily", "genus")) groups <- c(groups, rank)
      return(as_tibble(summarize_expanded_primer_scores(rows, groups)) |>
               mutate(reference_mode = panel$mode, reference_version = panel$version))
    }
    x <- source |> filter(pair_id == input$lineage_pair)
    if (!is.null(input$lineage_target) && input$lineage_target != "All") x <- x |> filter(order == input$lineage_target)
    selected_accessions <- lineage_scope()$taxonomy$accession
    geo_filtered <- (!is.null(input$lineage_country) && input$lineage_country != "All") ||
      (!is.null(input$lineage_locality) && input$lineage_locality != "All")
    if (geo_filtered) {
      counts <- lineage_scope()$taxonomy |> count(.data[[rank]], name = "located_centroids")
      names(counts)[1] <- rank
      x <- x |> inner_join(counts, by = rank)
    }
    x
  }

  # Display projections retain the source row order used by DT selections.
  # Downloads below keep the complete scientific tables and their precision.
  lineage_summary_display <- function(x, rank = "order") {
    columns <- c(order = "Target group", family = "Family", subfamily = "Subfamily", genus = "Genus")
    context <- if (rank == "order") "order" else if (rank == "family") c("order", "family") else c("order", "family", rank)
    count_column <- intersect(c("n_sequences", "n_templates", "n_centroids"), names(x))[1]
    if (!is.na(count_column)) columns[count_column] <- if (count_column == "n_centroids") "Centroids" else "References"
    columns <- c(columns[intersect(context, names(columns))], columns[intersect(count_column, names(columns))],
      n_pair_scorable = "Both sites", pair_scorable_fraction = "Scorable %",
      perfect_match_fraction_among_scorable = "Perfect match %",
      pair_median_penalty = "Pair median", pair_p90_penalty = "Pair p90")
    terminal <- intersect(c("terminal_3_mismatch_fraction_among_scorable", "terminal_3_mismatch_fraction"), names(x))[1]
    if (!is.na(terminal)) columns[terminal] <- "3′ mismatch %"
    keep <- intersect(names(columns), names(x))
    if (!length(keep)) return(data.frame(`Reference fit` = character(), check.names = FALSE))
    display <- as.data.frame(x[, keep, drop = FALSE])
    for (name in keep) {
      if (is.numeric(display[[name]]) && grepl("fraction", name)) display[[name]] <- round(display[[name]] * 100, 1)
      else if (is.numeric(display[[name]]) && grepl("penalty", name)) display[[name]] <- round(display[[name]], 1)
    }
    names(display) <- unname(columns[keep])
    display
  }

  lineage_sequence_display <- function(x) {
    organism <- intersect(c("organism_label", "scientific_name_ncbi", "species"), names(x))[1]
    columns <- c(accession = "Accession")
    if (!is.na(organism)) columns[organism] <- "Organism"
    columns <- c(columns, order = "Target group", family = "Family", subfamily = "Subfamily", genus = "Genus",
      cluster_size = "Cluster size", pair_scorable = "Both sites", pair_penalty = "Pair penalty",
      forward_binding_sequence_primer_oriented = "Forward site", reverse_binding_sequence_primer_oriented = "Reverse site",
      country_or_territory = "Country / territory", locality = "Locality", geographic_resolution = "Origin evidence")
    optional <- intersect(c("subfamily", "country_or_territory", "locality"), names(x))
    absent <- optional[vapply(optional, function(name) all(is.na(x[[name]]) | !nzchar(trimws(x[[name]]))), logical(1))]
    if ("cluster_size" %in% names(x) && all(x$cluster_size %in% c(1L, NA))) absent <- c(absent, "cluster_size")
    keep <- setdiff(intersect(names(columns), names(x)), absent)
    if (!length(keep)) return(data.frame(Accession = character()))
    display <- as.data.frame(x[, keep, drop = FALSE])
    for (rank in intersect(c("family", "subfamily", "genus"), keep)) {
      unresolved <- is.na(display[[rank]]) | !nzchar(trimws(display[[rank]]))
      display[[rank]][unresolved] <- "Unresolved"
    }
    if ("pair_scorable" %in% keep) display$pair_scorable <- ifelse(is.na(display$pair_scorable), "Unresolved", ifelse(display$pair_scorable, "Yes", "No"))
    if ("pair_penalty" %in% keep) display$pair_penalty <- round(display$pair_penalty, 1)
    names(display) <- unname(columns[keep])
    display
  }

  output$lineage_overview <- renderUI({
    marker <- marker_registry |> filter(marker_id == input$lineage_marker) |> slice(1)
    if (input$lineage_marker != "COI") {
      claims <- catalog_claims |> filter(marker_id == input$lineage_marker, pair_id == input$lineage_pair)
      return(tagList(
        h3(marker$display_name, " pilot"),
        div(class = "callout", strong("Screening reference only. "), "Primer coordinates are aligned to ", marker$coordinate_reference, ". Family-to-sequence claims are intentionally unavailable until a fungal expanded reference is released."),
        if (nrow(claims)) tags$ul(lapply(claims$claim_note, tags$li))
      ))
    }
    tagList(
      h3("Reference fit by target group"),
      p("Penalty is calculated only when both binding sites are scorable. Perfect-match and 3′-mismatch percentages use those scorable references; the scorable percentage uses every reference."),
      if (input$lineage_pair == "BEEPRIME") {
        div(class = "callout tiny", strong("Study-specific exception: "), paste0("BeePrime uses the selected reference: ", beeprime_reference()$label, "."))
      } else {
        div(class = "callout tiny", strong("General reference policy: "), "This primer is evaluated on full order-specific alignments. Gurten centroids are deliberately not substituted when its full artifact is unavailable.")
      },
      div(class = "reference-origin-panel mt-3",
        h4("Reported specimen origins"),
        uiOutput("lineage_origin_map"),
        tags$details(class = "atlas-detail", tags$summary("Country and locality counts"),
          DTOutput("lineage_origin_locations"))),
      DTOutput("lineage_overview_table"),
      uiOutput("lineage_geography_interpretation"),
      DTOutput("lineage_geography_stratified")
    )
  })
  lineage_overview_data <- reactive({
    origin_filtered <- any(vapply(list(input$lineage_country, input$lineage_locality), function(value) {
      !is.null(value) && value != "All"
    }, logical(1)))
    if (origin_filtered) {
      rows <- lineage_raw_scores()
      if (!nrow(rows)) return(tibble())
      rows <- rows[rows$accession %in% lineage_scope()$taxonomy$accession, , drop = FALSE]
      return(as_tibble(summarize_expanded_primer_scores(rows, c("pair_id", "pair_label", "order"))))
    }
    summary <- if (input$lineage_pair == "BEEPRIME") {
      if (beeprime_reference_mode() == "expanded") {
        panel <- beeprime_reference()
        if (panel$available) as_tibble(summarize_expanded_primer_scores(panel$scores, c("pair_id", "pair_label", "order"))) else tibble()
      } else claimed_primer_orders |> filter(pair_id == input$lineage_pair)
    } else {
      current_order_scores() |> filter(pair_id == input$lineage_pair) |>
        mutate(evidence_source = reference_evidence)
    }
    if (!is.null(input$lineage_target) && input$lineage_target != "All") summary <- summary |> filter(order == input$lineage_target)
    summary
  })
  output$lineage_overview_table <- renderDT({
    datatable(lineage_summary_display(lineage_overview_data()), options = list(pageLength = 12, scrollX = TRUE, order = list()), filter = "top", rownames = FALSE)
  }, server = TRUE)

  output$lineage_families <- renderDT({
    x <- lineage_summary_table(claimed_primer_families, "family")
    family <- lineage_selected_family()
    order <- lineage_selected_family_order()
    selected <- if (is.null(family)) integer() else which(x$family == family & x$order == order)
    datatable(lineage_summary_display(x, "family"), filter = "top", selection = list(mode = "single", selected = selected), rownames = FALSE, options = list(pageLength = 15, scrollX = TRUE, order = list()))
  }, server = TRUE)
  output$lineage_subfamilies_ui <- renderUI({
    if (input$lineage_marker != "COI") return(div(class = "callout", "Subfamily evidence is not available for this marker release."))
    DTOutput("lineage_subfamilies")
  })
  output$lineage_subfamilies <- renderDT({
    datatable(lineage_summary_display(lineage_summary_table(claimed_primer_subfamilies, "subfamily"), "subfamily"), filter = "top", selection = "single", rownames = FALSE, options = list(pageLength = 15, scrollX = TRUE, order = list()))
  }, server = TRUE)
  output$lineage_genera_ui <- renderUI({
    if (input$lineage_marker != "COI") return(div(class = "callout", "Genus evidence is not available for this marker release."))
    DTOutput("lineage_genera")
  })
  output$lineage_genera <- renderDT({
    datatable(lineage_summary_display(lineage_summary_table(claimed_primer_genera, "genus"), "genus"), filter = "top", selection = "single", rownames = FALSE, options = list(pageLength = 15, scrollX = TRUE, order = list()))
  }, server = TRUE)

  lineage_raw_scores <- reactive({
    req(input$lineage_marker == "COI", input$lineage_pair)
    if (identical(input$lineage_pair, "BEEPRIME") && beeprime_reference_mode() == "expanded") {
      return(as_tibble(beeprime_reference()$scores))
    }
    read_pair_sequence_evidence(input$lineage_pair)
  }) |> bindCache(input$lineage_pair, beeprime_reference_mode(), coi_reference_current()$version, cache = "session")

  output$lineage_geography_interpretation <- renderUI({
    if (input$lineage_marker != "COI") return(NULL)
    if (is.null(input$lineage_country) || input$lineage_country == "All") {
      return(div(class = "callout tiny", "Choose a reference country or territory to compare its mismatch pattern with the global reference after stratifying by order."))
    }
    div(
      class = "callout tiny",
      strong("Taxon-stratified reference-geography check. "),
      "For each order represented at the selected location, the table compares its local median with the same order globally. Remaining differences are descriptive reference patterns—not regional amplification probabilities—and may reflect sparse or biased sampling."
    )
  })
  output$lineage_geography_stratified <- renderDT({
    req(input$lineage_marker == "COI", input$lineage_country != "All")
    x <- lineage_raw_scores()
    validate(need(nrow(x) > 0L, "Exact per-accession scores are unavailable for this reference."))
    x <- reference_origin_join(x, lineage_geography())
    if (!is.null(input$lineage_target) && input$lineage_target != "All") x <- x |> filter(order == input$lineage_target)
    summarize_order <- function(rows, prefix) {
      rows |>
        filter(!is.na(order), nzchar(order)) |>
        group_by(order) |>
        summarise(
          n = n(), n_pair_scorable = sum(pair_scorable %in% TRUE),
          pair_scorable_fraction = mean(pair_scorable %in% TRUE),
          pair_median_penalty = if (any(pair_scorable %in% TRUE)) median(pair_penalty[pair_scorable %in% TRUE], na.rm = TRUE) else NA_real_,
          .groups = "drop"
        ) |>
        rename_with(~paste0(prefix, .x), -order)
    }
    global <- summarize_order(x, "global_")
    local <- x |> filter(country_or_territory == input$lineage_country)
    if (!is.null(input$lineage_locality) && input$lineage_locality != "All") local <- local |> filter(locality == input$lineage_locality)
    comparison <- summarize_order(local, "selected_") |>
      left_join(global, by = "order") |>
      mutate(median_difference_within_order = selected_pair_median_penalty - global_pair_median_penalty)
    datatable(comparison, filter = "top", rownames = FALSE, options = list(pageLength = 12, scrollX = TRUE))
  }, server = TRUE)

  lineage_family_selection <- reactiveVal(NULL)
  lineage_family_selection_observer <- observeEvent(input$lineage_families_rows_selected, {
    row <- input$lineage_families_rows_selected
    table <- lineage_summary_table(claimed_primer_families, "family")
    if (length(row) != 1L || row < 1L || row > nrow(table)) {
      lineage_family_selection(NULL)
    } else {
      lineage_family_selection(list(marker = input$lineage_marker, pair = input$lineage_pair,
        target = input$lineage_target, country = input$lineage_country, locality = input$lineage_locality,
        family = table$family[row], order = table$order[row]))
    }
  }, ignoreInit = TRUE)
  lineage_selected_family <- reactive({
    selected <- lineage_family_selection()
    if (is.null(selected) || !identical(selected$marker, input$lineage_marker) ||
        !identical(selected$pair, input$lineage_pair) || !identical(selected$target, input$lineage_target) ||
        !identical(selected$country, input$lineage_country) || !identical(selected$locality, input$lineage_locality)) return(NULL)
    selected$family
  })
  lineage_selected_family_order <- reactive({
    if (is.null(lineage_selected_family())) return(NULL)
    lineage_family_selection()$order
  })
  lineage_sequence_data <- reactive({
    if (input$lineage_marker != "COI") return(tibble())
    x <- lineage_raw_scores()
    if (!nrow(x)) return(x)
    if (!is.null(input$lineage_target) && input$lineage_target != "All" && "order" %in% names(x)) x <- x |> filter(order == input$lineage_target)
    family <- lineage_selected_family()
    if (!is.null(family) && "family" %in% names(x)) {
      x <- as_tibble(coi_reference_taxon_filter(x, "family", family))
      selected_order <- lineage_selected_family_order()
      if (!is.null(selected_order)) x <- x |> filter(order == selected_order)
    }
    x <- reference_origin_join(x, lineage_geography())
    if (!is.null(input$lineage_country) && input$lineage_country != "All") x <- x |> filter(country_or_territory == input$lineage_country)
    if (!is.null(input$lineage_locality) && input$lineage_locality != "All") x <- x |> filter(locality == input$lineage_locality)
    x
  })
  output$lineage_sequence_note <- renderUI({
    if (input$lineage_marker != "COI") return(div(class = "callout", "Exact fungal sequence evidence will appear only after the expanded-reference artifact is released."))
    if (identical(input$lineage_pair, "BEEPRIME") && !beeprime_reference()$available) return(NULL)
    if (input$lineage_pair != "BEEPRIME" && !nrow(lineage_raw_scores())) {
      issue <- attr(lineage_raw_scores(), "pair_issue")
      return(div(class = "callout", strong("Full sequence partition unavailable. "), if (is.null(issue)) "The selected release does not supply verified exact-sequence evidence for this primer." else issue))
    }
    family <- lineage_selected_family()
    div(class = "tiny", if (is.null(family)) "Select a family row to restrict exact sequence evidence." else paste("Showing exact evidence for", family, "in", lineage_selected_family_order()), " Sequence artifacts load only when this tab is opened.")
  })
  output$lineage_sequences <- renderDT({
    datatable(lineage_sequence_display(lineage_sequence_data()), filter = "top", rownames = FALSE, options = list(pageLength = 15, scrollX = TRUE, order = list()))
  }, server = TRUE)

  lineage_download_stem <- reactive({
    family <- lineage_selected_family()
    target <- if (!is.null(family)) lineage_selected_family_order() else input$lineage_target
    values <- c(input$lineage_pair, target, if (!is.null(family)) family)
    paste(gsub("[^A-Za-z0-9]+", "_", values), collapse = "_")
  })
  lineage_selected_alignments <- reactive({
    req(input$lineage_marker == "COI", input$lineage_pair != "BEEPRIME", coi_reference_current()$alignment_mode == "full")
    rows <- lineage_sequence_data()
    req(nrow(rows) > 0L)
    coi_reference_selected_alignments(coi_reference_current(), rows$accession)
  })
  write_lineage_sequence_csv <- function(file) {
    rows <- lineage_sequence_data()
    req(nrow(rows) > 0L)
    write.csv(rows, file, row.names = FALSE, na = "")
  }
  write_lineage_alignment_fasta <- function(file) {
    sequences <- lineage_selected_alignments()
    writeLines(unlist(lapply(seq_along(sequences), function(i) {
      sequence <- sequences[[i]]
      starts <- seq(1L, nchar(sequence), by = 80L)
      c(paste0(">", names(sequences)[i]), substring(sequence, starts, pmin(starts + 79L, nchar(sequence))))
    }), use.names = FALSE), file, useBytes = TRUE)
  }
  output$download_lineage_sequence_csv <- downloadHandler(
    filename = function() paste0(lineage_download_stem(), "_sequence_evidence.csv"),
    content = write_lineage_sequence_csv
  )
  output$download_lineage_alignment_fasta <- downloadHandler(
    filename = function() paste0(lineage_download_stem(), "_aligned_sequences.fasta"),
    content = write_lineage_alignment_fasta
  )
  output$download_lineage_overview_csv <- downloadHandler(
    filename = function() paste0(input$lineage_pair, "_", input$lineage_target, "_reference_summary.csv"),
    content = function(file) write.csv(lineage_overview_data(), file, row.names = FALSE, na = "")
  )
  output$download_lineage_family_csv <- downloadHandler(
    filename = function() paste0(input$lineage_pair, "_", input$lineage_target, "_family_summary.csv"),
    content = function(file) write.csv(lineage_summary_table(claimed_primer_families, "family"), file, row.names = FALSE, na = "")
  )
  output$download_lineage_subfamily_csv <- downloadHandler(
    filename = function() paste0(input$lineage_pair, "_", input$lineage_target, "_subfamily_summary.csv"),
    content = function(file) write.csv(lineage_summary_table(claimed_primer_subfamilies, "subfamily"), file, row.names = FALSE, na = "")
  )
  output$download_lineage_genus_csv <- downloadHandler(
    filename = function() paste0(input$lineage_pair, "_", input$lineage_target, "_genus_summary.csv"),
    content = function(file) write.csv(lineage_summary_table(claimed_primer_genera, "genus"), file, row.names = FALSE, na = "")
  )
  lineage_growth_qa <- reactive({
    if (!identical(input$lineage_marker, "COI") || is.null(input$lineage_pair) || input$lineage_pair == "BEEPRIME") return(tibble())
    reference <- coi_reference_current()
    if (!identical(reference$alignment_mode, "full") || !nrow(reference$growth_qa)) return(tibble())
    as_tibble(reference$growth_qa)
  })
  lineage_growth_data <- reactive({
    rows <- lineage_growth_qa()
    if (nrow(rows) && !is.null(input$lineage_target) && input$lineage_target != "All") {
      rows <- rows |> filter(target_group == input$lineage_target)
    }
    rows
  })
  output$lineage_growth_table <- renderDT({
    rows <- lineage_growth_data()
    req(nrow(rows) > 0L)
    display <- rows |> transmute(
      `Target group` = target_group,
      `Previous retained` = previous_retained,
      Added = added_new,
      Retained = retained_after,
      `Verified COI` = verified_marker_records
    )
    datatable(display, rownames = FALSE, selection = "none", class = "compact stripe",
      options = list(dom = "t", pageLength = 22, scrollX = TRUE, scrollY = "360px", scrollCollapse = TRUE, order = list())) |>
      formatRound(c("Previous retained", "Added", "Retained", "Verified COI"), digits = 0, mark = ",")
  }, server = TRUE)
  write_lineage_growth_qa_csv <- function(file) {
    rows <- lineage_growth_qa()
    req(nrow(rows) > 0L)
    write.csv(rows, file, row.names = FALSE, na = "")
  }
  output$download_lineage_growth_qa_csv <- downloadHandler(
    filename = function() paste0("COI_", gsub("[^A-Za-z0-9._-]+", "_", coi_reference_current()$version), "_growth_QA.csv"),
    content = write_lineage_growth_qa_csv
  )
  output$lineage_sources <- renderUI({
    claims <- catalog_claims |> filter(marker_id == input$lineage_marker, pair_id == input$lineage_pair)
    marker <- marker_registry |> filter(marker_id == input$lineage_marker) |> slice(1)
    tagList(
      h4("Coordinate and reference source"), tags$a(href = marker$source_url, target = "_blank", marker$source_name),
      h4("Publication claims"),
      if (!nrow(claims)) p("No target-specific publication claim is registered; primer citations remain attached to the oligos.") else tags$ul(lapply(seq_len(nrow(claims)), function(i) tags$li(claims$claim_label[i], ": ", claims$claim_note[i]))),
      div(
        class = "callout tiny",
        strong("Scoring reference: "),
        if (input$lineage_marker == "COI" && input$lineage_pair == "BEEPRIME") paste(beeprime_reference()$label, beeprime_reference()$version) else if (input$lineage_marker == "COI") "Append-only full order reference alignment; no cross-primer reuse of Gurten centroids." else "Marker-specific pilot screening reference."
      ),
      if (identical(input$lineage_marker, "COI") && !is.null(input$lineage_pair) && input$lineage_pair != "BEEPRIME") {
        reference <- coi_reference_current()
        growth <- lineage_growth_qa()
        tagList(
          h4("COI reference growth"),
          p(strong("Current reference: "), reference$version),
          if (nrow(growth)) {
            policy <- reference$policy
            minimum <- if (is.null(policy$minimum_per_group)) 100L else policy$minimum_per_group
            total <- if (is.null(policy$minimum_total)) 10000L else policy$minimum_total
            tagList(
              p("Marker-verified target: at least ", format(minimum, big.mark = ","),
                " COI records per target group and ", format(total, big.mark = ","), " overall. This cohort has ",
                format(reference$n_references, big.mark = ","), " retained records and ",
                format(reference$n_verified_marker, big.mark = ","), " marker-verified COI records."),
              p(class = "tiny", "Retained counts preserve historical records, including those with unresolved or failed current marker QC. Verified COI records pass the marker-feature checks. Added is the change from the previous frozen panel recorded in this release's QA. Counts describe each entire target group before primer, family or location filters."),
              DTOutput("lineage_growth_table"),
              div(class = "d-flex gap-2 flex-wrap my-3", downloadButton("download_lineage_growth_qa_csv", "Complete growth QA CSV")),
              p(class = "tiny", "The table follows the selected target group; the CSV includes all ", nrow(growth), " groups and every original QA field.")
            )
          } else div(class = "callout tiny", "Growth evidence is unavailable for this legacy reference. A complete frozen growing-reference release is required to show retained counts and additions.")
        )
      },
      if (input$lineage_marker == "COI" && input$lineage_pair != "BEEPRIME" && identical(coi_reference_current()$alignment_mode, "full")) {
        rows <- lineage_sequence_data()
        tagList(
          h4("Filtered reference downloads"),
          p(format(nrow(rows), big.mark = ","), " selected references · ", coi_reference_current()$version,
            if (!is.null(lineage_selected_family())) paste0(" · ", lineage_selected_family(), " · ", lineage_selected_family_order())),
          if (nrow(rows)) {
            sequences <- lineage_selected_alignments()
            widths <- unique(nchar(sequences))
            tagList(
              div(class = "callout tiny", "The FASTA preserves every gap and the frozen alignment coordinates (",
                  paste(format(sort(widths), big.mark = ","), collapse = ", "), " alignment columns). Alignment columns are distinct from raw sequence length or amplicon length."),
              div(class = "d-flex gap-2 flex-wrap mb-3",
                downloadButton("download_lineage_sequence_csv", "Sequence evidence CSV"),
                downloadButton("download_lineage_alignment_fasta", "Exact aligned FASTA"))
            )
          } else p("No reference records match the current selection."),
          p("CSV downloads retain all fields and unrounded values. Summary downloads retain each table's current scope; sequence downloads also use the selected family."),
          div(class = "d-flex gap-2 flex-wrap mb-3",
            downloadButton("download_lineage_overview_csv", "Overview CSV"),
            downloadButton("download_lineage_family_csv", "Families CSV"),
            downloadButton("download_lineage_subfamily_csv", "Subfamilies CSV"),
            downloadButton("download_lineage_genus_csv", "Genera CSV"))
        )
      },
      div(class = "callout tiny", "Original third-party licensing and attribution apply. Annual software and redistributable-data snapshots are prepared for Zenodo DOI deposition.")
    )
  })

  region_inventory <- reactive(!is.null(origin_review) && identical(input$region_pair, "INVENTORY"))
  output$region_expanded <- reactive({
    !is.null(coi_reference_current()$state$manifest$reference_panels$beeprime_expanded)
  })
  outputOptions(output, "region_expanded", suspendWhenHidden = FALSE)
  output$region_has_hawaii <- reactive({
    rows <- region_scope()
    nrow(rows) > 0L && any(reference_region_hawaii(rows))
  })
  outputOptions(output, "region_has_hawaii", suspendWhenHidden = FALSE)
  region_has_alignment <- reactive(!region_inventory() && !region_study() &&
    identical(coi_reference_current()$alignment_mode, "full"))
  observeEvent(coi_reference_current(), {
    choices <- region_sources(coi_reference_current())
    current <- isolate(input$region_pair)
    updateSelectizeInput(session, "region_pair", choices = choices,
      selected = if (isTRUE(current %in% choices)) current else unname(choices[1L]))
  }, ignoreInit = TRUE)
  observeEvent(region_inventory(), {
    ranks <- region_ranks(region_inventory())
    current <- isolate(input$region_rank)
    updateSelectInput(session, "region_rank", choices = ranks,
      selected = if (isTRUE(current %in% ranks)) current else "family")
  })
  observe({
    req(input$region_pair)
    controls <- c("Binding-site differences" = !region_inventory() && nrow(region_all_rows()) > 0L,
                  "COI alignment" = region_has_alignment())
    current <- isolate(input$region_tabs)
    if (isTRUE(current %in% names(controls)[!controls])) {
      bslib::nav_select("region_tabs", selected = "Lineages", session = session)
    }
    for (tab in names(controls)) {
      if (controls[[tab]]) bslib::nav_show("region_tabs", tab, session = session)
      else bslib::nav_hide("region_tabs", tab, session = session)
    }
  })
  output$region_source_note <- renderUI({
    req(input$region_pair)
    if (region_inventory()) {
      return(div(class = "small", strong("19 Nov 2026 · ", format_origin_count(nrow(origin_review$rows)),
        " specimens · ", length(reference_region_values(origin_review$rows$country_or_territory)),
        " country or territory labels. "),
        "Counts only. This inventory has no primer scores or alignments. ",
        if (!region_has_scored_origins(coi_reference_current()))
          "The active COI scores lack matching origins. Choose BeePrime for separate study scores."))
    }
    if (region_study()) {
      rows <- region_all_rows()
      return(div(class = "small", strong("BeePrime study. "),
        if (nrow(rows)) paste0(format_origin_count(sum(!is.na(rows$country_or_territory))),
          " of ", format_origin_count(nrow(rows)), " records report a country or territory. "),
        "This study has no full COI alignment here. ",
        if (!is.null(origin_review)) "Choose Specimen origins for broader coverage."))
    }
  })

  region_geography <- reactive({
    if (!region_study()) return(as_tibble(coi_reference_geography(coi_reference_current())))
    if (beeprime_reference_mode() == "expanded") {
      panel <- beeprime_reference()
      if (!panel$available) return(region_geography_catalog[0, ])
      return(as_tibble(panel$geography))
    }
    region_geography_catalog
  })

  region_pair_scores <- reactive({
    req(input$region_pair)
    if (region_study() && beeprime_reference_mode() == "expanded") return(as_tibble(beeprime_reference()$scores))
    if (identical(input$region_pair, "BEEPRIME") && !region_study()) {
      value <- tryCatch(coi_reference_pair_sequences(coi_reference_current(), "BEEPRIME", publication = FALSE), error = identity)
      return(if (inherits(value, "error")) tibble() else as_tibble(value))
    }
    scores <- read_pair_sequence_evidence(input$region_pair)
    if (region_study() && !nrow(scores)) return(beeprime_hymenoptera_scores)
    scores
  }) |> bindCache(input$region_pair, region_study(), beeprime_reference_mode(), coi_reference_current()$version, cache = "session")

  observe({
    scores <- region_all_rows()
    orders <- sort(unique(na.omit(scores[["order"]])))
    choices <- c("All", orders[nzchar(orders)])
    current <- isolate(input$region_order)
    updateSelectizeInput(session, "region_order", choices = choices,
      selected = if (isTRUE(current %in% choices)) current else "All", server = TRUE)
  })

  region_all_rows <- reactive({
    if (region_inventory()) return(as_tibble(origin_review$rows) |>
      transmute(accession, order = target_group, family, species, organism_label = organism,
        country_or_territory, locality, normalized_location, geographic_resolution, latitude, longitude))
    scores <- region_pair_scores()
    if (!nrow(scores)) return(tibble())
    reference_origin_join(scores, region_geography())
  })

  region_scope <- reactive({
    rows <- region_all_rows()
    if (nrow(rows) && isTruthy(input$region_order) && input$region_order != "All") {
      rows <- rows |> filter(order == input$region_order)
    }
    rows
  })

  observe({
    countries <- sort(reference_region_values(region_scope()[["country_or_territory"]]))
    weights <- table(factor(region_scope()[["country_or_territory"]], levels = countries))
    choices <- countries
    if (length(countries)) names(choices) <- paste0(countries, " · ", format_origin_count(as.integer(weights)))
    a <- intersect(reference_region_values(isolate(input$region_a)), countries)
    b <- intersect(reference_region_values(isolate(input$region_b)), countries)
    updateSelectizeInput(session, "region_a", choices = choices, selected = a, server = TRUE)
    updateSelectizeInput(session, "region_b", choices = choices, selected = b, server = TRUE)
  })

  for (side in c("a", "b")) local({
    country_id <- paste0("region_", side)
    locality_id <- paste0("region_locality_", side)
    observe({
      choices <- reference_region_localities(region_scope(), countries = input[[country_id]])
      current <- isolate(input[[locality_id]])
      updateSelectizeInput(session, locality_id, choices = choices,
        selected = intersect(reference_region_values(current), choices), server = TRUE)
    })
  })

  region_settings <- reactive({
    settings <- function(countries, localities, hawaii) {
      if (isTRUE(hawaii)) return(list(preset = "hawaii"))
      list(countries = reference_region_values(countries), localities = reference_region_values(localities))
    }
    list(A = settings(input$region_a, input$region_locality_a, input$region_hawaii_a),
         B = settings(input$region_b, input$region_locality_b, input$region_hawaii_b))
  })

  region_labels <- reactive({
    vapply(region_settings(), function(selection) {
      if (identical(selection$preset, "hawaii")) return("Hawaiʻi")
      if (length(selection$localities) == 1L) return(selection$localities)
      if (length(selection$localities) > 1L) return(paste(length(selection$localities), "reported localities"))
      if (length(selection$countries) > 2L) return(paste(length(selection$countries), "countries or territories"))
      paste(selection$countries, collapse = " + ")
    }, character(1))
  })

  region_membership <- reactive({
    selected <- region_settings()
    reference_region_subsets(region_scope(), selected$A, selected$B)
  })

  region_joined <- reactive({
    membership <- region_membership()
    if (length(membership$overlap)) return(membership$rows[0, , drop = FALSE])
    membership$rows
  })

  region_rank <- reactive({
    if (isTRUE(input$region_rank %in% region_ranks(region_inventory()))) input$region_rank else "family"
  })
  region_lineage_table <- reactive({
    rows <- region_joined()
    if (!nrow(rows)) return(tibble())
    as_tibble(reference_lineage_comparison(rows, region_rank(), include_scores = !region_inventory()))
  })
  observe({
    table <- region_lineage_table()
    choices <- c("All lineages" = "all", stats::setNames(table[["lineage_key"]], table[["lineage"]]))
    current <- isolate(input$region_lineage)
    updateSelectizeInput(session, "region_lineage", choices = choices,
      selected = if (isTRUE(current %in% choices)) current else "all", server = TRUE)
  })
  region_active_lineage <- reactive({
    table <- region_lineage_table()
    if (isTRUE(input$region_lineage %in% table[["lineage_key"]])) {
      return(table[table$lineage_key == input$region_lineage, , drop = FALSE])
    }
    table[0, , drop = FALSE]
  })
  region_selected_rows <- reactive({
    rows <- region_joined()
    lineage <- region_active_lineage()
    if (!nrow(lineage)) return(rows)
    rows[reference_lineage_keys(rows, region_rank()) == lineage$lineage_key, , drop = FALSE]
  })
  region_scope_note <- reactive({
    labels <- region_labels()
    if (length(region_membership()$overlap)) return(div(class = "callout tiny", "Refine the geographic subsets to remove overlap."))
    if (!any(nzchar(labels))) return(div(class = "callout tiny", "Use Filters to choose a country or locality in each subset."))
    lineage <- region_active_lineage()
    counts <- table(factor(region_selected_rows()$region_subset, levels = c("A", "B")))
    div(class = "callout tiny",
      strong(if (nrow(lineage)) lineage$lineage else "All lineages in the selected target group"), br(),
      paste(paste0(names(labels)[nzchar(labels)], " · ", labels[nzchar(labels)], " · ",
        format_origin_count(as.integer(counts[nzchar(labels)])), " references"), collapse = " | "))
  })
  output$region_lineage_scope <- renderUI(region_scope_note())
  output$region_binding_scope <- renderUI(region_scope_note())
  output$region_sequence_scope <- renderUI(region_scope_note())
  output$region_alignment_scope <- renderUI(region_scope_note())

  output$region_origin_map <- renderUI({
    if (!is.null(origin_review) && !region_inventory() && !any(region_all_rows()[["geographic_resolution"]] %in% "coordinates"))
      return(div(class = "callout tiny",
        "No coordinate evidence for this active reference. Open Specimen map to explore the separate November inventory."))
    labels <- region_labels()
    if (!any(nzchar(labels))) return(div(class = "callout tiny", "Use Filters to choose a country or locality to map."))
    if (length(region_membership()$overlap)) return(div(class = "callout tiny",
      "Some records belong to both subsets. Use Filters to separate them before mapping."))
    rows <- region_selected_rows()
    if (!nrow(rows)) return(div(class = "callout tiny", "No reference records in the selected subsets."))
    points <- rows |> transmute(latitude, longitude, group = region_subset, label = normalized_location)
    tagList(p(class = "tiny", origin_breakdown(rows)), reference_origin_world_map(points,
      group_labels = labels[nzchar(labels)], basemap_url = atlas_asset_url("world-origin-basemap.svg")))
  })

  output$region_origin_locations <- renderDT({
    datatable(origin_location_table(region_selected_rows()), rownames = FALSE, selection = "none",
      options = list(pageLength = 10, scrollX = TRUE, order = list()))
  }, server = TRUE)

  output$region_denominator_note <- renderUI({
    rows <- region_scope()
    if (!nrow(region_all_rows())) return(div(class = "callout tiny", "Exact per-accession score rows are unavailable for this primer and reference."))
    if (!nrow(rows)) return(div(class = "callout tiny", "No eligible reference records in this target group."))
    labels <- region_labels()
    membership <- region_membership()
    counts <- membership$selected_counts
    country_reports <- sum(!is.na(rows$country_or_territory))
    notice <- if (!region_inventory() && !region_study()) coi_reference_geography_notice(coi_reference_current())
    div(class = "callout tiny",
      strong(paste0(format_origin_count(country_reports), " / ", format_origin_count(nrow(rows)), " eligible references report a country or territory.")),
      br(), origin_breakdown(rows),
      if (!is.null(notice)) tagList(br(), notice),
      if (any(nzchar(labels))) tagList(br(), paste(paste0(names(labels)[nzchar(labels)], " · ",
        labels[nzchar(labels)], " · ", format_origin_count(counts[nzchar(labels)])), collapse = " | ")))
  })

  output$region_metrics <- renderUI({
    rows <- region_selected_rows()
    labels <- region_labels()
    if (!any(nzchar(labels)) || length(region_membership()$overlap)) return(NULL)
    div(class = "metric-row", lapply(names(labels)[nzchar(labels)], function(side) {
      subset <- rows[rows$region_subset == side, , drop = FALSE]
      if (region_inventory()) return(div(class = "metric",
        tags$b(format_origin_count(nrow(subset))), span(paste(labels[[side]], "records"))))
      scored <- sum(subset$pair_scorable %in% TRUE)
      div(class = "metric", tags$b(paste0(format_origin_count(scored), " / ", format_origin_count(nrow(subset)))),
        span(paste(labels[[side]], "with both sites scorable")))
    }))
  })

  output$region_interpretation <- renderUI({
    membership <- region_membership()
    labels <- region_labels()
    if (length(membership$overlap)) return(div(class = "callout taxon-alert",
      strong(format_origin_count(length(membership$overlap)), " accessions match both subsets. "),
      "Refine the country or locality selections to compare disjoint subsets."))
    if (!nrow(region_scope())) return(div(class = "callout tiny",
      "No records for this source and target group. Change the comparison source or select All groups."))
    if (any(nzchar(labels) & membership$selected_counts == 0L)) return(div(class = "callout tiny",
      "No records for subset ", paste(names(labels)[nzchar(labels) & membership$selected_counts == 0L], collapse = " or "),
      ". Check the target group, country and locality in Filters."))
    if (any(!nzchar(labels))) return(div(class = "callout tiny", "Use Filters to choose a country or locality for each subset, A and B."))
    comparison <- region_lineage_table()
    if (!nrow(comparison)) return(div(class = "callout", "No reported origins match these subsets in the selected target group."))
    n <- sum(comparison$coverage == "shared")
    if (all(comparison$coverage == "unresolved")) return(div(class = "callout tiny",
      "No resolved assignments at this rank in the selected references."))
    div(class = "callout tiny",
      strong(paste(format_origin_count(n), if (n == 1L) "shared lineage." else "shared lineages.")),
      " A shared lineage can contain different species. Inspect one lineage to filter the map and records.")
  })

  output$region_lineage_comparison <- renderDT({
    table <- region_lineage_table()
    if (!nrow(table)) return(NULL)
    display <- if (region_inventory()) table |> transmute(
      Lineage = lineage, Coverage = coverage,
      `A records` = a_n_references, `B records` = b_n_references,
      `Named species A / B` = paste(a_n_named_species, b_n_named_species, sep = " / "),
      `Shared named species` = n_shared_named_species
    ) else table |> transmute(
      Lineage = lineage, Coverage = coverage,
      `A scorable / total` = paste(a_n_pair_scorable, a_n_references, sep = " / "),
      `B scorable / total` = paste(b_n_pair_scorable, b_n_references, sep = " / "),
      `Named species A / B` = paste(a_n_named_species, b_n_named_species, sep = " / "),
      `Shared named species` = n_shared_named_species,
      `A median penalty` = round(a_pair_median_penalty, 2), `B median penalty` = round(b_pair_median_penalty, 2),
      `Median B − A` = round(median_penalty_difference_b_minus_a, 2))
    datatable(display, filter = "top", rownames = FALSE, selection = "none",
      options = list(pageLength = 10, scrollX = TRUE, order = list()))
  }, server = TRUE)

  region_export_context <- function(rows) {
    labels <- region_labels()
    settings <- region_settings()
    version <- if (region_inventory()) aquatic_release else if (region_study()) beeprime_reference()$version else coi_reference_current()$version
    rows |> mutate(reference_version = .env$version, rank = region_rank(),
      pair_id = if (region_inventory()) NA_character_ else input$region_pair,
      region_a = labels[["A"]], region_b = labels[["B"]],
      region_a_definition = as.character(jsonlite::toJSON(settings$A, auto_unbox = FALSE)),
      region_b_definition = as.character(jsonlite::toJSON(settings$B, auto_unbox = FALSE)))
  }

  output$region_lineage_download <- renderUI({
    if (nrow(region_lineage_table())) downloadButton("download_region_lineages", "Lineage summary CSV", class = "btn-sm")
  })
  output$download_region_lineages <- downloadHandler(
    filename = function() paste0(input$region_pair, "_regional_", region_rank(), ".csv"),
    content = function(file) {
      rows <- region_lineage_table()
      req(nrow(rows) > 0L)
      write.csv(region_export_context(rows), file, row.names = FALSE, na = "")
    }
  )

  region_position_table <- reactive({
    if (region_inventory()) return(tibble())
    rows <- region_selected_rows()
    if (!nrow(rows) || any(!nzchar(region_labels()))) return(tibble())
    pair_primers <- primers |> filter(pair_id == input$region_pair)
    profiles <- lapply(c("forward", "reverse"), function(direction) {
      primer_sequence <- pair_primers$sequence[pair_primers$direction == direction][1]
      if (is.na(primer_sequence) || !nzchar(primer_sequence)) return(tibble())
      a <- reference_binding_profile(rows, "A", direction, primer_sequence, country_column = "region_subset") |>
        rename_with(~paste0("a_", .x), -c(direction, primer_position_5_to_3, primer_base))
      b <- reference_binding_profile(rows, "B", direction, primer_sequence, country_column = "region_subset") |>
        rename_with(~paste0("b_", .x), -c(direction, primer_position_5_to_3, primer_base))
      full_join(a, b, by = c("direction", "primer_position_5_to_3", "primer_base")) |>
        mutate(consensus_differs = a_consensus != b_consensus,
          incompatible_fraction_difference_b_minus_a = b_incompatible_fraction - a_incompatible_fraction)
    })
    bind_rows(profiles) |> arrange(direction, primer_position_5_to_3)
  })

  output$region_position_differences <- renderDT({
    rows <- region_position_table()
    if (!nrow(rows)) return(NULL)
    datatable(rows, filter = "top", rownames = FALSE,
      class = "compact stripe region-position-diff", options = list(pageLength = 25, scrollX = TRUE))
  }, server = TRUE)

  region_alignment_ready <- reactive({
    if (!region_has_alignment()) return(FALSE)
    lineage <- region_active_lineage()
    nrow(lineage) == 1L && identical(lineage$coverage, "shared")
  })
  region_alignment_table <- reactive({
    if (!region_alignment_ready()) return(tibble())
    rows <- region_selected_rows()
    aligned <- coi_reference_selected_alignments(coi_reference_current(), rows$accession)
    reference_lineage_alignment_profile(aligned, rows$region_subset)
  })
  output$region_alignment_note <- renderUI({
    if (!region_has_alignment()) {
      return(div(class = "callout tiny", "This source has no full COI alignment. Return to Lineages to compare origins."))
    }
    if (!region_alignment_ready()) return(div(class = "callout tiny", "Select a resolved shared lineage in Lineages to compare its aligned COI bases."))
    rows <- region_alignment_table()
    n <- sum(is.finite(rows$base_frequency_total_variation))
    tagList(p(class = "tiny", format_origin_count(n), " alignment columns have A/C/G/T evidence in both subsets. The frequency difference ranges from 0 for identical base frequencies to 1 for no overlap. Gaps and ambiguous bases reduce the observed denominator."),
      if (nrow(rows)) downloadButton("download_region_alignment_profile", "COI column profile CSV", class = "btn-sm mb-2"))
  })
  output$region_alignment_differences <- renderDT({
    rows <- region_alignment_table()
    if (!nrow(rows)) return(NULL)
    display <- rows |> filter(is.finite(base_frequency_total_variation)) |>
      arrange(desc(base_frequency_total_variation), alignment_column) |>
      transmute(`Alignment column` = alignment_column,
        `A observed / total` = paste(a_n_canonical, a_n_references, sep = " / "),
        `B observed / total` = paste(b_n_canonical, b_n_references, sep = " / "),
        `A consensus` = a_consensus, `B consensus` = b_consensus,
        `Base frequency difference` = round(base_frequency_total_variation, 3))
    datatable(display, rownames = FALSE, selection = "none", options = list(pageLength = 15, scrollX = TRUE, order = list()))
  }, server = TRUE)
  output$download_region_alignment_profile <- downloadHandler(
    filename = function() paste0(input$region_pair, "_regional_COI_alignment_columns.csv"),
    content = function(file) {
      rows <- region_alignment_table()
      req(nrow(rows) > 0L)
      lineage <- region_active_lineage()
      rows$lineage <- lineage$lineage
      write.csv(region_export_context(rows), file, row.names = FALSE, na = "")
    }
  )

  output$region_sequence_download <- renderUI({
    if (nrow(region_selected_rows())) downloadButton("download_region_sequences",
      if (region_inventory()) "Specimen records CSV" else "Regional sequence evidence CSV", class = "btn-sm mb-2")
  })
  output$download_region_sequences <- downloadHandler(
    filename = function() if (region_inventory()) "COI_20261119_specimen_origins.csv" else paste0(input$region_pair, "_regional_sequence_evidence.csv"),
    content = function(file) {
      rows <- region_selected_rows()
      req(nrow(rows) > 0L)
      if (region_inventory()) rows <- region_export_context(rows)
      write.csv(rows, file, row.names = FALSE, na = "")
    }
  )

  output$region_sequences <- renderDT({
    rows <- region_selected_rows()
    if (!nrow(rows)) return(NULL)
    keep <- intersect(c("region_subset", "accession", "organism_label", "scientific_name_ncbi", "order",
      "family", "subfamily", "genus", "species", "country_or_territory", "locality",
      "geographic_resolution", "latitude", "longitude", "pair_scorable", "pair_penalty",
      "forward_binding_sequence_primer_oriented", "reverse_binding_sequence_primer_oriented"), names(rows))
    datatable(rows[, keep, drop = FALSE], filter = "top", rownames = FALSE,
      options = list(pageLength = 20, scrollX = TRUE))
  }, server = TRUE)

  thermal_session_oligos <- reactive({
    custom <- bind_rows(lapply(custom_pair_collection(), function(record) {
      rows <- record$primers
      rows$marker_id <- record$marker_id
      primer_thermal_rows(thermal_source_links(rows))
    }))
    marker <- explore_marker()
    if (guided_coi_active()) {
      selected <- primer_thermal_filter_rows(thermal_catalog_oligos, pair_ids = guided_coi_picks()$ids)
    } else if (identical(marker, "ITS_FUNGAL")) {
      forward <- fungal_builder_forward()
      reverse <- fungal_builder_reverse()
      if (length(forward) && length(reverse)) {
        pairs <- fungal_builder_result()$selected_pairs |>
          rename(forward_id = forward_catalog_id, reverse_id = reverse_catalog_id)
        selected <- primer_thermal_pair_components(pairs, marker)
      } else {
        variants <- fungal_builder_variants()
        selected <- variants[variants$catalog_id %in% c(forward, reverse), , drop = FALSE] |>
          mutate(pair_id = catalog_id, pair_label = primer_name, primer_id = catalog_id,
            marker_id = marker, source_label = reference, source_url = primary_reference_url) |>
          primer_thermal_rows()
      }
    } else {
      selected <- primer_thermal_rows(NULL)
    }
    mixer <- primer_thermal_mixer_rows(explore_workspace$catalog(),
      explore_workspace$forward(), explore_workspace$reverse(), marker)
    bind_rows(selected, mixer, custom)
  })

  thermal_oligo_rows <- reactive({
    if (identical(input$thermal_scope, "session")) thermal_session_oligos() else thermal_catalog_oligos
  })
  thermal_scope <- temperatureScopeServer("thermal_scope", thermal_catalog)
  thermal_visible_oligos <- reactive({
    rows <- thermal_oligo_rows()
    region <- thermal_scope$region()
    group <- thermal_scope$group()
    if (!identical(region, "ALL") || !identical(group, "ALL")) {
      scope_ids <- unique(thermal_scope$ids()$pair_id)
      memberships <- strsplit(rows$evidence_pair_ids, "|", fixed = TRUE)
      selected <- rows$pair_id %in% scope_ids |
        vapply(memberships, function(ids) any(ids %in% scope_ids), logical(1))
      if (identical(group, "ALL")) selected <- selected | rows$marker_id %in% region
      rows <- primer_thermal_filter_rows(rows, pair_ids = unique(rows$pair_id[selected]))
    }
    primer_thermal_search_rows(rows, input$thermal_primer_query, pr2_18s_primers)
  })
  output$thermal_scope_status <- renderUI({
    selected <- thermal_visible_oligos()
    count <- length(unique(selected$pair_id))
    total <- length(unique(thermal_oligo_rows()$pair_id))
    region_label <- names(thermal_catalog$region_choices)[match(thermal_scope$region(), thermal_catalog$region_choices)]
    group_label <- names(thermal_catalog$group_choices)[match(thermal_scope$group(), thermal_catalog$group_choices)]
    div(class = "atlas-context-line mb-3", role = "status",
      strong(sprintf("%d of %d assays · %d primer entries", count, total, nrow(selected))),
      div(paste(region_label, group_label, sep = " · ")),
      if (!total) p("No assays in this selection. Try Curated assays or broaden the filters.")
      else if (!count) p("No assays match these filters. Change a selection or clear the primer search."))
  })

  thermal_selected_pair <- reactive({
    ids <- unique(thermal_visible_oligos()$pair_id)
    selected <- input$thermal_pair
    if (length(selected) == 1L && selected %in% ids) return(selected)
    head(union(intersect("BF2_BR2", ids), ids), 1L)
  })

  output$thermal_pair_picker <- renderUI({
    rows <- thermal_visible_oligos() |> distinct(pair_id, pair_label, marker_id)
    if (!nrow(rows)) return(NULL)
    labels <- rows$pair_label
    duplicates <- duplicated(labels) | duplicated(labels, fromLast = TRUE)
    labels[duplicates] <- paste0(labels[duplicates], " · ", rows$pair_id[duplicates])
    choices <- setNames(rows$pair_id, labels)
    groups <- marker_registry$display_name[match(rows$marker_id, marker_registry$marker_id)]
    groups[is.na(groups)] <- rows$marker_id[is.na(groups)]
    choices <- split(choices, factor(groups, levels = unique(groups)))
    selectizeInput("thermal_pair", "Primer pair or oligo", choices = choices,
      selected = isolate(thermal_selected_pair()))
  })

  output$thermal_result <- renderUI({
    rows <- primer_thermal_filter_rows(thermal_visible_oligos(), pair_ids = thermal_selected_pair())
    if (!nrow(rows) && identical(input$thermal_scope, "session") && !nrow(thermal_oligo_rows())) {
      return(p(class = "thermal-empty", "Select oligos or assays on the Primer map to check them here."))
    }
    sodium <- input$sodium %||% 50
    offset <- input$ta_offset %||% 4
    validate(need(length(sodium) == 1L && is.finite(sodium) && sodium >= 1 && sodium <= 500,
      "Enter a sodium concentration from 1 to 500 mM."))
    validate(need(length(offset) == 1L && is.finite(offset) && offset >= 2 && offset <= 8,
      "Choose a gradient offset from 2 to 8 °C."))
    primer_thermal_result(rows, thermal_protocols, sodium, offset)
  })

  output$citation_list <- renderUI({
    citation_card <- function(row) {
      div(
        class = "cite-card",
        span(class = paste("pill", if (row$category == "primer") "coral"), row$category),
        strong(row$short_citation),
        div(row$title),
        div(
          class = "tiny",
          if (!is.na(row$doi) && nzchar(row$doi)) paste0("doi:", row$doi, " · ") else "",
          row$note
        ),
        citation_link(row, "Open source ↗")
      )
    }
    sections <- list(
      "Primer and dietary studies" = public_citations |> filter(category == "primer", !grepl("^pr2_18s_set_", key)),
      "Validation studies" = public_citations |> filter(category == "validation"),
      "Original fungal primer references" = public_citations |> filter(category == "original primer reference"),
      "PR2 documented 18S sets" = public_citations |> filter(grepl("^pr2_18s_set_", key)),
      "Reference data and compilations" = public_citations |> filter(category %in% c("data", "primer catalog", "taxonomy")),
      "Methods and software" = public_citations |> filter(category %in% c("method", "software"))
    )
    tagList(lapply(seq_along(sections), function(i) {
      rows <- sections[[i]]
      tags$details(
        open = if (i == 1L) "open" else NULL,
        tags$summary(paste0(names(sections)[i], " (", nrow(rows), ")")),
        lapply(seq_len(nrow(rows)), function(j) citation_card(rows[j, ]))
      )
    }))
  })

  output$unite_primer_catalog <- renderDT({
    datatable(
      unite_catalog_table(), escape = FALSE, filter = "top", rownames = FALSE,
      class = "compact stripe",
      options = list(pageLength = 20, lengthMenu = c(10, 20, 50, 100), scrollX = TRUE)
    )
  }, server = TRUE)

  output$download_bib <- downloadHandler(
    filename = "primer-atlas-references.bib",
    content = function(file) {
      entries <- vapply(seq_len(nrow(public_citations)), function(i) {
        row <- public_citations[i, ]
        key <- row$key
        doi_line <- if (!is.na(row$doi) && nzchar(row$doi)) paste0("  doi = {", row$doi, "},\n") else ""
        paste0(
          "@misc{", key, ",\n",
          "  title = {", row$title, "},\n",
          "  year = {", row$year, "},\n",
          doi_line,
          "  url = {", row$url, "}\n",
          "}"
        )
      }, character(1))
      writeLines(entries, file)
    }
  )

  output$download_catalog <- downloadHandler(
    filename = function() paste0("primer-atlas-metadata-", Sys.Date(), ".csv"),
    content = function(file) readr::write_csv(catalog_download_rows(), file, na = "")
  )
}

shinyApp(ui, server)
