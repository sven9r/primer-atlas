# A fixed regression control for the November preview, using only existing catalog data.
.libPaths(c(file.path(getwd(), ".Rlib"), .libPaths()))
if (!identical(Sys.getenv("ATLAS_PREVIEW_COI_RELEASE"), "20261119-coi-family-inventory-qa")) {
  message("Full preview absent. Use the November QA cohort for the catalog replay.")
} else {
  source("app.R")
  fixture <- primers[primers$pair_id == "BF2_BR2", ]
  stopifnot(nrow(fixture) == 2L)
  shiny::testServer(server, {
    session$setInputs(main_nav = "find", fit_marker = "COI",
      map_organism = "ARTHROPODS", map_marker = "COI", map_sort = "binding_site",
      amplicon_range = c(100, 1800), pair_select = c("BF2_BR2"),
      application_filter = character(), environment_filter = character(),
      intent_filter = character(), show_custom = TRUE,
      order_pair_select = "BF2_BR2", detail_order = "Araneae", detail_pair = "BF2_BR2",
      detail_example = "p90", custom_marker = "COI", custom_target_order = "__NONE__",
      custom_pair_name = "Catalog control", custom_expected_amplicon = "",
      custom_forward = fixture$sequence[fixture$direction == "forward"],
      custom_reverse = fixture$sequence[fixture$direction == "reverse"])
    elapsed <- system.time(session$setInputs(locate_custom = 1L))
    print(elapsed)
    x <- custom_location()
    if (!is.null(x$error)) stop(x$error)
    actual <- x$order_scores
    expected <- current_order_scores()
    expected <- expected[expected$pair_id == "BF2_BR2", ]
    stopifnot(nrow(actual) == 22L, nrow(expected) == 22L, setequal(actual$order, expected$order))
    expected <- expected[match(actual$order, expected$order), ]
    idx <- which(actual$order == "Acari")
    cat("Acari medians", sprintf("%.17g",c(actual$pair_median_penalty[idx],expected$pair_median_penalty[idx])), "\n")
    for (field in c("n_templates","n_pair_scorable","pair_scorable_fraction","pair_median_penalty",
                    "pair_p90_penalty","terminal_3_mismatch_fraction")) {
      cat(field, "maximum absolute difference",
          max(abs(actual[[field]] - expected[[field]]), na.rm = TRUE),"\n")
      stopifnot(isTRUE(all.equal(actual[[field]], expected[[field]], tolerance = 1e-10)))
    }
    cat("Totals",sum(actual$n_templates),sum(actual$n_pair_scorable),"\n")
    stopifnot(!is.null(custom_record_summary(x)))
    cat(custom_record_summary(x), "\n")
    session$setInputs(order_pair_select = c("BF2_BR2", "CUSTOM_1"))
    mat <- order_matrix_view()
    stopifnot(nrow(mat$cells) == 44L)
    for (field in c("pair_median_penalty", "pair_p90_penalty")) {
      stopifnot(identical(coi_heatmap_number(actual[[field]]), coi_heatmap_number(expected[[field]])))
    }
    session$setInputs(clear_custom = 1L)
    stopifnot(length(custom_pair_collection()) == 0L, is.null(custom_location()))
  })
}
