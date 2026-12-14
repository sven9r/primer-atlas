# The existing taxon joins cover target bees only. Empty joins cannot establish
# whether a taxon was tested, particularly in the wider Hymenoptera views.
beeprime_target_labels <- function(x, scope) {
  if (!scope %in% c("bee_family", "bee_subfamily", "bee_genus")) {
    return(rep("Not grouped here", nrow(x)))
  }
  ifelse(x$n_empirical_tested > 0,
         paste0(x$n_empirical_detected, "/", x$n_empirical_tested),
         "No linked target rows")
}

beeprime_empirical_ui <- function(rows) {
  link <- function(doi, label) {
    tags$a(href = paste0("https://doi.org/", doi), target = "_blank",
           rel = "noopener noreferrer", label)
  }
  group <- function(flag, label) {
    x <- rows[rows$target %in% flag, ]
    outcome <- ifelse(x$detected %in% "yes", "Detected",
                      ifelse(x$detected %in% "no", "Not detected", "Unknown"))
    tags$details(
      class = "atlas-detail",
      tags$summary(sprintf(
        "%s · %d/%d detected · %d not detected · %d unknown",
        label, sum(outcome == "Detected"), nrow(x),
        sum(outcome == "Not detected"), sum(outcome == "Unknown")
      )),
      div(class = "table-responsive",
        tags$table(class = "table-atlas",
          tags$thead(tags$tr(lapply(c("Source row", "Group", "Taxon as listed", "Outcome"),
                                    function(title) tags$th(scope = "col", title)))),
          tags$tbody(lapply(seq_len(nrow(x)), function(i) {
            tags$tr(tags$td(x$source_table_row[i]), tags$td(x$order[i]),
                    tags$td(x$taxon[i]), tags$td(tags$strong(outcome[i])))
          }))
        )
      )
    )
  }

  targets <- rows$detected[rows$target %in% "yes"]
  discrepancy <- if (length(targets) == 37L && sum(targets %in% "yes") == 32L &&
                     sum(targets %in% "no") == 5L) {
    " lists one fewer target and one fewer target detection. Both sources imply five target non-detections. The reason for the difference is unknown."
  } else {
    " counts listed rows separately from the article’s extract totals."
  }

  div(class = "mb-3",
    h5("BeePrime observations in Gurten et al. (2026)"),
    p(link(rows$source_doi[1], "The article"),
      " reports amplification in ", strong("33 of 38 bee extracts (86.8%)."),
      " The study focused on Central European bees. Changing the reference alignment ",
      "affects sequence scores only. These observations apply to the study samples."),
    p(class = "mb-1", link(rows$source_supplement_doi[1], "Supplement 1"), discrepancy),
    p(class = "tiny mb-1",
      "Expand each group to inspect the source rows. Each denominator counts all listed rows in that group, ",
      "including any unknown outcomes. Non-target rows 53 and 75 both list ",
      tags$em("Ephedrus plagiator"), " and count separately."),
    group("yes", "Target bees"),
    group("no", "Non-targets"),
    p(class = "tiny mt-2 mb-0",
      "In the publication reference, genus and family totals include all 37 target rows. ",
      "Subfamily totals include 30 detections in 35 rows. Two detected rows (",
      tags$em("Panurgus"), " and ", tags$em("Systropha"),
      ") lack a mapped subfamily. Broader Hymenoptera views omit these summaries.")
  )
}
