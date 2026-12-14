# Exact catalog identities drive navigation. A length prefix makes the key
# unambiguous even when a native ID contains a separator.
primer_search_result_id <- function(assay_id, component_id) {
  assay_id <- as.character(assay_id)
  assay_id[is.na(assay_id)] <- ""
  if (!length(component_id)) return(character())
  paste0(nchar(enc2utf8(assay_id), type = "bytes"), ":", assay_id, ":", component_id)
}

# Catalog rows describe an assay/component membership or a standalone oligo.
# Scope tokens are supplied by the caller from documented catalog metadata.
primer_search_lookup <- function(catalog, query, organism_group = "ALL",
                                 region = "ALL", assay_ids = NULL) {
  field <- function(name) {
    value <- catalog[[name]]
    if (is.null(value)) return(rep("", nrow(catalog)))
    value <- as.character(value)
    value[is.na(value)] <- ""
    value
  }
  text_key <- function(value) tolower(trimws(value, whitespace = "[\\h\\v]"))
  sequence_key <- function(value) toupper(gsub("[\\h\\v]", "", value, perl = TRUE))
  tokens <- function(value) strsplit(text_key(value), "|", fixed = TRUE)
  in_scope <- function(name, selected) {
    selected <- text_key(as.character(selected))
    selected <- selected[!is.na(selected) & nzchar(selected)]
    if (!length(selected) || "all" %in% selected) return(rep(TRUE, nrow(catalog)))
    vapply(tokens(field(name)), function(values) any(text_key(values) %in% selected), logical(1))
  }

  query <- text_key(as.character(query))
  if (length(query) != 1L || is.na(query) || !nzchar(query)) {
    empty <- catalog[0L, , drop = FALSE]
    empty$result_id <- character()
    empty$match_type <- character()
    return(empty)
  }

  assay <- field("assay_id")
  component <- field("component_id")
  catalog <- catalog[nzchar(component) & (is.null(assay_ids) | assay %in% assay_ids) &
    in_scope("organism_groups", organism_group) & in_scope("region", region), , drop = FALSE]
  catalog$result_id <- primer_search_result_id(field("assay_id"), field("component_id"))
  names_key <- text_key(field("primer_name"))
  assay_key <- text_key(field("assay_label"))
  aliases <- lapply(tokens(field("aliases")), text_key)
  matches <- list(
    exact_name = names_key == query,
    exact_sequence = sequence_key(field("sequence")) == sequence_key(query),
    exact_alias = vapply(aliases, function(values) query %in% values, logical(1)),
    partial_name = grepl(query, names_key, fixed = TRUE),
    partial_alias = vapply(aliases, function(values) any(grepl(query, values, fixed = TRUE)), logical(1)),
    exact_assay = assay_key == query,
    partial_assay = grepl(query, assay_key, fixed = TRUE)
  )
  catalog$match_type <- rep(NA_character_, nrow(catalog))
  for (type in names(matches))
    catalog$match_type[is.na(catalog$match_type) & matches[[type]]] <- type

  matched <- which(!is.na(catalog$match_type))
  ranked <- matched[order(match(catalog$match_type[matched], names(matches)),
    names_key[matched], assay_key[matched], catalog$result_id[matched], method = "radix")]
  catalog[ranked[!duplicated(catalog$result_id[ranked])], , drop = FALSE]
}
