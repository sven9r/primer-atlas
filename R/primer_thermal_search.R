# Only an exact PR2 component identity with the original oligo and role
# inherits that source's synonyms.
primer_thermal_search_aliases <- function(rows, pr2_primers) {
  aliases <- rep("", nrow(rows))
  if (!NROW(pr2_primers)) return(aliases)
  source_id <- paste0("pr2_18s_", pr2_primers$primer_id)
  unique_id <- !is.na(pr2_primers$primer_id) &
    !duplicated(source_id) & !duplicated(source_id, fromLast = TRUE)
  source <- pr2_primers[unique_id, , drop = FALSE]
  owner <- match(rows$primer_id, source_id[unique_id])
  sequence_key <- function(value) toupper(gsub("[[:space:]]", "", value))
  verified <- which(rows$marker_id == "18S" & !is.na(owner) &
    tolower(trimws(rows$primer_name)) == tolower(trimws(source$primer_name[owner])) &
    rows$direction == source$direction[owner] &
    sequence_key(rows$sequence) == sequence_key(source$sequence[owner]))
  recorded <- as.character(source$synonyms[owner[verified]])
  aliases[verified] <- ifelse(is.na(recorded), "", gsub(",", "|", recorded, fixed = TRUE))
  aliases
}

# Search the rows already admitted by the temperature scope. A matched oligo
# keeps its assay's other component so the pair calculation stays intact.
primer_thermal_search_rows <- function(rows, query, pr2_primers = NULL) {
  query <- trimws(query, whitespace = "[\\h\\v]")
  if (!nrow(rows) || length(query) != 1L || is.na(query) || !nzchar(query)) return(rows)
  catalog <- data.frame(assay_id = rows$pair_id, component_id = rows$primer_id,
    primer_name = rows$primer_name, assay_label = rows$pair_label,
    sequence = rows$sequence, aliases = primer_thermal_search_aliases(rows, pr2_primers))
  hits <- primer_search_lookup(catalog, query)
  priority <- match(rows$pair_id, unique(hits$assay_id))
  rows[order(priority, seq_len(nrow(rows)), na.last = NA), , drop = FALSE]
}
