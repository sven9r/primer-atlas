regional_coi_pilot_ui <- function() {
  folder <- "data/pinned/COI/regional-pilots/2026-11-20-madagascar-finland"
  manifest <- jsonlite::read_json(file.path(folder, "manifest.json"))
  read_summary <- function(name) {
    path <- file.path(folder, name)
    if (!identical(atlas_sha256(path), manifest$artifacts[[name]])) stop("Regional pilot checksum failed for ", name)
    read.csv(path)
  }
  coverage <- read_summary("order_summary.csv")
  common <- read_summary("paired_order_summary.csv")
  families <- read_summary("paired_family_summary.csv")
  key <- c("region", "pair_id")
  index <- match(do.call(paste, coverage[key]), do.call(paste, common[key]))
  common <- common[index, , drop = FALSE]
  percent <- function(values) sprintf("%.1f%%", 100 * values)
  show_table <- function(values) {
    rows <- lapply(seq_len(nrow(values)), function(i) {
      shiny::tags$tr(lapply(values[i, ], shiny::tags$td))
    })
    shiny::div(class = "table-responsive", shiny::tags$table(class = "table table-striped table-sm",
      shiny::tags$thead(shiny::tags$tr(lapply(names(values), shiny::tags$th))), shiny::tags$tbody(rows)))
  }
  order_rows <- data.frame(
    Region = coverage$region, `Primer pair` = coverage$pair_label,
    `Both sites scorable` = paste(coverage$n_pair_scorable, coverage$n_specimens, sep = " / "),
    `Shared comparison specimens` = common$n_specimens,
    `Collection cells` = common$n_localities,
    `Mean penalty` = round(common$equal_family_locality_mean_penalty, 1),
    `3′ mismatch` = percent(common$equal_family_locality_terminal_3_fraction), check.names = FALSE
  )
  family_rows <- data.frame(
    Region = families$region, Family = families$family, `Primer pair` = families$pair_label,
    `Shared comparison specimens` = families$n_specimens,
    `Collection cells` = families$n_localities,
    `Mean penalty` = round(families$equal_locality_mean_penalty, 1),
    `3′ mismatch` = percent(families$equal_locality_terminal_3_fraction), check.names = FALSE
  )
  shiny::tagList(
    shiny::h4("Madagascar and Finland · Lepidoptera pilot"),
    shiny::p("Two BOLD studies cover four shared families. Each region comes from a different study, so these results cannot separate geography from sampling differences."),
    show_table(order_rows),
    shiny::p(class = "tiny", "Coverage uses every selected specimen. Penalties and the fraction with a mismatch in the final three bases of either primer use the same scorable specimens for all three assays. Order summaries weight families equally and collection grid cells equally within each family."),
    shiny::tags$details(class = "atlas-detail", shiny::tags$summary("Family-level evidence"),
      show_table(family_rows)),
    shiny::p(class = "tiny mt-3", "Lower penalties indicate closer sequence fit. PCR performance requires separate validation. ",
      shiny::tags$a(href = manifest$datasets[["DS-MICROMA"]], "Madagascar data"), " · ",
      shiny::tags$a(href = manifest$datasets[["DS-FILEPRO"]], "Finland data"))
  )
}
