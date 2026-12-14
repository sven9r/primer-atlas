.libPaths(c(file.path(getwd(), ".Rlib"), .libPaths()))
source("R/atlas_family_gaps.R")
x <- family_gap_load()
public_fields <- c("group", "order", "family", "family_taxid", "verified", "with_origin",
                   "with_coordinates", "distinct_pairs", "origin_labels", "matched",
                   "matched_with_origin", "matched_with_coordinates", "matched_distinct_pairs",
                   "matched_labels", "proposed")
stopifnot(identical(names(x), public_fields), !anyNA(x), sum(x$verified) == 11711L,
          sum(x$proposed) == 245L, sum(x$matched) == 3057L,
          all(x$verified >= x$with_origin), all(x$with_origin >= x$with_coordinates),
          all(x$with_coordinates >= x$distinct_pairs), all(x$matched >= x$matched_with_origin),
          all(x$matched_with_origin >= x$matched_with_coordinates),
          all(x$matched_with_coordinates >= x$matched_distinct_pairs),
          !any(grepl("[0-9:@/]", c(x$origin_labels, x$matched_labels))))

# Reproduce a clean Connect bundle. Only the aggregate table and manifest exist.
check_bundle <- function() {
  root <- tempfile("family-review-")
  on.exit(unlink(root, recursive = TRUE))
  target <- file.path(root, family_gap_root)
  dir.create(target, recursive = TRUE)
  inputs <- c("families.csv", "manifest.json")
  stopifnot(all(file.copy(file.path(family_gap_root, inputs), target)),
            identical(family_gap_load(root), x))
  manifest <- file.path(target, "manifest.json")
  m <- jsonlite::read_json(manifest)
  stopifnot(length(m$references) == 5L, all(startsWith(unlist(m$references), "https://")))
  m$origins <- "other-cohort"
  jsonlite::write_json(m, manifest, auto_unbox = TRUE)
  stopifnot(inherits(try(family_gap_load(root), silent = TRUE), "try-error"))
  file.copy(file.path(family_gap_root, "manifest.json"), manifest, overwrite = TRUE)
  cat("\n", file = file.path(target, "families.csv"), append = TRUE)
  stopifnot(inherits(try(family_gap_load(root), silent = TRUE), "try-error"))
}
check_bundle()
sub <- function(gap, group = "*", label = "*") family_gap_filter(x, gap, group, label)
a <- sub("lead")
b <- sub("nolead")
stopifnot(nrow(x) == 2230L, nrow(sub("missing")) == 1658L,
          nrow(sub("sparse")) == 260L, nrow(sub("origin")) == 117L, nrow(sub("point")) == 281L,
          !any(a$family_taxid %in% b$family_taxid), nrow(a) + nrow(b) == 1658L,
          sum(a$matched > 0) == 443L, sum(a$matched_distinct_pairs > 0) == 393L,
          nrow(sub("repair")) == 56L, nrow(a) == 446L, nrow(b) == 1212L,
          sum(a$proposed > 0) == 7L, sum(a$proposed > 0 & a$matched > 0) == 4L,
          nrow(sub("lead", "Araneae", "Madagascar")) == 7L,
          !nrow(sub("missing", "Megaloptera")), nrow(sub("all")) == nrow(x))
shiny::testServer(family_gap_server, args = list(x = x), {
  session$setInputs(gap = "lead", group = "*", label = "*")
  stopifnot(nrow(rows()) == nrow(a), grepl("443", output$summary), nzchar(output$families))
  session$setInputs(group = "Araneae", label = "Madagascar")
  stopifnot("Liocranidae" %in% rows()$family, all(rows()$group == "Araneae"))
  download <- read.csv(output$csv, stringsAsFactors = FALSE, na.strings = character())
  stopifnot(identical(names(download), public_fields), nrow(download) == 7L,
            identical(download$family_taxid, rows()$family_taxid),
            all(download$verified == 0L), all(download$proposed == 0L),
            all(download$matched > 0L), sum(download$matched_distinct_pairs > 0L) == 3L)
  session$setInputs(group = "Megaloptera")
  stopifnot(!nrow(rows()), grepl("0 families", output$summary))
})
message("Pinned family snapshot, integrity checks, filters and public aggregate download passed.")
