# Long-form inputs shared by the thermal pair picker and result. Pair and
# primer identities are separate from labels, which need not be unique.
primer_thermal_rows <- function(rows) {
  if (is.null(rows)) rows <- data.frame()
  fields <- c("pair_id", "pair_label", "marker_id", "primer_id", "primer_name",
    "direction", "sequence", "source_label", "source_url", "evidence_pair_ids")
  for (field in setdiff(fields, names(rows))) rows[[field]] <- rep("", nrow(rows))
  rows <- as.data.frame(lapply(rows[, fields, drop = FALSE], as.character))
  missing <- is.na(rows$primer_id) | !nzchar(rows$primer_id)
  rows$primer_id[missing] <- paste(rows$pair_id[missing], rows$direction[missing], sep = ":")
  rows
}

primer_thermal_pair_components <- function(pairs, marker_id = NULL) {
  if (!nrow(pairs)) return(primer_thermal_rows(NULL))
  marker <- if (is.null(marker_id)) pairs$marker_id else rep(marker_id, nrow(pairs))
  field <- function(role, key) {
    value <- pairs[[paste(role, key, sep = "_")]]
    if (is.null(value)) rep("", nrow(pairs)) else value
  }
  dplyr::bind_rows(lapply(c("forward", "reverse"), function(role) {
    primer_thermal_rows(data.frame(
      pair_id = pairs$pair_id, pair_label = pairs$pair_label, marker_id = marker,
      primer_id = field(role, "id"), primer_name = field(role, "primer"),
      sequence = field(role, "sequence"), direction = role,
      source_label = field(role, "source_citation"), source_url = field(role, "source_url")
    ))
  }))
}

primer_thermal_documented_rows <- function(components) {
  memberships <- strsplit(components$documented_pair_ids, "|", fixed = TRUE)
  ids <- unique(unlist(memberships, use.names = FALSE))
  ids <- ids[!is.na(ids) & nzchar(ids)]
  dplyr::bind_rows(lapply(ids, function(id) {
    rows <- components[vapply(memberships, function(keys) id %in% keys, logical(1)), , drop = FALSE]
    if (nrow(rows) != 2L || !setequal(rows$direction, c("forward", "reverse"))) return(NULL)
    label <- rows$pair_name[which(rows$pair_id == id & nzchar(rows$pair_name))]
    rows$pair_id <- id
    rows$pair_label <- if (length(label)) label[1L] else {
      paste(rows$primer_name[match(c("forward", "reverse"), rows$direction)], collapse = " + ")
    }
    rows$source_label <- rows$citation
    primer_thermal_rows(rows)
  }))
}

primer_thermal_pr2_rows <- function(sets, components) {
  sets$pair_id <- sprintf("PR2_18S_%03d", sets$primer_set_id)
  sets$pair_label <- paste(trimws(sets$forward_primer), trimws(sets$reverse_primer), sep = " + ")
  for (role in c("forward", "reverse")) {
    component_keys <- with(components, paste(trimws(primer_name), sequence, direction))
    ids <- split(components$primer_id, component_keys)
    pair_keys <- paste(trimws(sets[[paste0(role, "_primer")]]),
      sets[[paste0(role, "_sequence")]], role)
    sets[[paste0(role, "_id")]] <- vapply(ids[pair_keys], function(id) {
      if (length(id) == 1L) paste0("pr2_18s_", id) else ""
    }, character(1))
    sets[[paste0(role, "_source_citation")]] <- sets$reference
    sets[[paste0(role, "_source_url")]] <- ifelse(!is.na(sets$doi) & nzchar(sets$doi),
      paste0("https://doi.org/", sets$doi), sets$source_url)
  }
  primer_thermal_pair_components(sets, marker_id = "18S")
}

primer_thermal_mixer_rows <- function(catalog, forward_ids, reverse_ids, marker_id) {
  selected <- catalog[match(intersect(c(forward_ids, reverse_ids), catalog$primer_id),
    catalog$primer_id), , drop = FALSE]
  if (!nrow(selected)) return(primer_thermal_rows(NULL))
  # The mixer exposes both the original oligo and the normalized binding query.
  selected$source_label <- selected$citation
  if ("source_sequence" %in% names(selected)) {
    present <- !is.na(selected$source_sequence) & nzchar(selected$source_sequence)
    selected$sequence[present] <- selected$source_sequence[present]
  }
  if (!length(forward_ids) || !length(reverse_ids)) {
    selected$pair_id <- selected$primer_id
    selected$pair_label <- selected$primer_name
    return(primer_thermal_rows(selected))
  }

  # Reuse the mixer's exact pair IDs without running any reference scans.
  result <- primer_mixer_build(selected, forward_ids, reverse_ids, templates = NULL, marker_id = marker_id)
  dplyr::bind_rows(lapply(seq_len(nrow(result$pairs)), function(i) {
    pair <- result$pairs[i, ]
    rows <- selected[match(c(pair$forward_id, pair$reverse_id), selected$primer_id), , drop = FALSE]
    rows$pair_id <- pair$pair_id
    rows$pair_label <- pair$pair_label
    if ("documented_pair_ids" %in% names(rows)) {
      memberships <- strsplit(rows$documented_pair_ids, "|", fixed = TRUE)
      rows$evidence_pair_ids <- paste(intersect(memberships[[1L]], memberships[[2L]]), collapse = "|")
    }
    primer_thermal_rows(rows)
  }))
}

# The caller may supply retained pair IDs, exact primer IDs, or both.
# A matched component keeps its pair's other oligo as calculation context.
primer_thermal_filter_rows <- function(rows, pair_ids = NULL, primer_ids = NULL) {
  if (!is.null(primer_ids)) {
    matched <- rows$pair_id[rows$primer_id %in% primer_ids]
    pair_ids <- if (is.null(pair_ids)) matched else intersect(pair_ids, matched)
  }
  if (is.null(pair_ids)) return(rows)
  rows[rows$pair_id %in% pair_ids, , drop = FALSE]
}

primer_thermal_protocols <- function(rows, protocols) {
  if (!nrow(protocols) || nrow(rows) != 2L ||
      !setequal(rows$direction, c("forward", "reverse"))) return(protocols[FALSE, , drop = FALSE])
  rows <- rows[match(c("forward", "reverse"), rows$direction), , drop = FALSE]
  ids <- c(rows$pair_id, unlist(strsplit(rows$evidence_pair_ids, "|", fixed = TRUE)))
  # Historical versions and orientation variants can share a label. Attach
  # study conditions only if the source records both exact oligos for this ID.
  keep <- protocols$pair_id %in% ids &
    normalize_primer_input(protocols$forward_sequence) %in% normalize_primer_input(rows$sequence[1L]) &
    normalize_primer_input(protocols$reverse_sequence) %in% normalize_primer_input(rows$sequence[2L])
  protocols[keep, , drop = FALSE]
}

primer_thermal_method <- function() {
  shiny::tags$details(
    class = "atlas-detail thermal-method",
    shiny::tags$summary("Calculation assumptions"),
    shiny::p("The model uses oligo length and GC content with a monovalent sodium correction. ",
      "It assumes perfectly matched DNA and omits nearest-neighbor effects, Mg²⁺, dNTPs, oligo concentration and secondary structure. Treat short oligo estimates as approximate."),
    shiny::p(shiny::tags$code("Tm (°C) = 81.5 + 16.6 × log₁₀([Na⁺]) + 0.41 × %GC − 600 / n"),
      " where [Na⁺] is in mol/L and n is the number of bases. The model uses each IUPAC oligo’s minimum and maximum GC content. Fixed inosine and uracil are outside this model."),
    shiny::p("The calculated window is centered on the lowest oligo Tm bound minus the selected offset, with ±1 °C on either side."),
    shiny::tags$a(href = "https://primer3.org/manual.html#PRIMER_PRODUCT_MAX_TM",
      target = "_blank", rel = "noopener", "Empirical product Tm equation in the Primer3 manual")
  )
}

primer_thermal_result <- function(rows, protocols, sodium_mM, offset) {
  if (!nrow(rows)) return(shiny::p(class = "thermal-empty", "No oligos match this selection."))
  x <- pair_thermal_summary(rows, sodium_mM, offset)
  x <- x[order(match(x$direction, c("forward", "reverse"))), , drop = FALSE]
  evidence <- primer_thermal_protocols(x, protocols)
  tag <- shiny::tags
  paired <- anyDuplicated(x$direction) == 0L && setequal(x$direction, c("forward", "reverse"))
  limiting <- x[x$limiting, , drop = FALSE]
  source_link <- function(label, url) {
    if (is.na(url) || !grepl("^https?://", url)) return(NULL)
    if (is.na(label) || !nzchar(label)) label <- "Oligo source"
    tag$a(href = url, target = "_blank", rel = "noopener", label)
  }
  shiny::div(
    class = "thermal-result", `data-pair-id` = x$pair_id[1L],
    tag$header(shiny::h3(x$pair_label[1L]),
      shiny::p(class = "thermal-settings", paste0(sodium_mM, " mM Na⁺ · ", offset, " °C below the lowest Tm bound"))),
    shiny::div(class = "thermal-oligos", lapply(seq_len(nrow(x)), function(i) {
      estimate <- thermal_range_label(x$tm_min[i], x$tm_max[i])
      if (!is.finite(x$tm_min[i]) && nzchar(x$tm_issue[i])) estimate <- x$tm_issue[i]
      shiny::div(class = "thermal-oligo", `data-primer-id` = x$primer_id[i], `data-direction` = x$direction[i],
        shiny::h4(paste(tools::toTitleCase(x$direction[i]), x$primer_name[i], sep = " · ")),
        tag$code(class = "thermal-sequence", if (is.na(x$sequence[i]) || !nzchar(x$sequence[i])) "—" else
          paste0("5′–", x$sequence[i], "–3′")),
        shiny::p(class = "thermal-estimate", tag$strong("Estimated Tm "), estimate),
        if (is.finite(x$degeneracy[i])) shiny::p(class = "thermal-meta", x$length[i], "nt · ",
          format(x$degeneracy[i], big.mark = ",", trim = TRUE), if (x$degeneracy[i] == 1) " variant" else " variants"),
        source_link(x$source_label[i], x$source_url[i])
      )
    })),
    shiny::div(class = "thermal-conditions",
      tag$section(class = "thermal-gradient",
        shiny::h4("Calculated gradient starting window"),
        if (is.finite(x$ta_low[1L])) shiny::tagList(
          shiny::p(class = "thermal-value", thermal_range_label(x$ta_low[1L], x$ta_high[1L])),
          shiny::p(tag$strong(if (nrow(limiting) > 1L) "Shared lowest Tm bound " else "Limiting oligo "),
            paste(limiting$primer_name, collapse = " and "), " (", thermal_range_label(min(limiting$tm_min), min(limiting$tm_min)), ")"),
          if (any(limiting$limiting_may_vary)) shiny::p("The limiting direction can vary among individual variants.")
        ) else shiny::p(if (!paired) "Select a forward and reverse oligo to calculate a window." else
          if (nrow(limiting)) "Enter a valid gradient offset to calculate a window." else
            "Both oligos need a Tm estimate to calculate a window.")
      ),
      tag$section(class = "thermal-published",
        shiny::h4("Published annealing conditions"),
        if (nrow(evidence)) tag$ul(lapply(seq_len(nrow(evidence)), function(i) {
          tag$li(tag$strong(evidence$ta_label[i]), " · ", evidence$protocol_context[i],
            shiny::div(source_link(evidence$source_label[i], evidence$source_url[i])))
        })) else shiny::p(if (paired) "No verified published condition is recorded for these exact oligos." else
          "Published conditions are recorded for complete primer pairs.")
      )
    )
  )
}
