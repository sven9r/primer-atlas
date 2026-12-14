# Verify direct exports against observed rows on both pinned mixer routes.
suppressPackageStartupMessages(library(shiny))
suppressPackageStartupMessages(library(dplyr))
`%||%` <- function(x,y) if(is.null(x)) y else x
for (n in c("primer_mixer", "primer_mixer_exports", "primer_site_overview", "primer_overview",
            "animal_fit", "primer_explore_server", "primer_publication_export", "primer_alignment_export"))
  source(paste0("R/", n, ".R"))

view_ids <- function(path, field) {
  doc <- xml2::read_xml(path)
  root <- xml2::xml_root(doc)
  stopifnot(xml2::xml_name(root) == "svg", all(as.numeric(xml2::xml_attrs(root)[c("width", "height")]) > 0),
    !length(xml2::xml_find_all(doc, "//*[local-name()='script' or local-name()='image' or local-name()='foreignObject']")),
    !length(xml2::xml_find_all(doc, "//@href|//@tabindex|//@onclick|//@data-tooltip|//@data-pair-input|//@data-primer-input")),
    length(xml2::xml_find_all(doc, "//*[local-name()='text']")) > 0)
  xml2::xml_attr(xml2::xml_find_all(doc, paste0("//*[local-name()='g' and @",field,"]")),field)
}
for (group in c("BIRDS", "FISH")) {
  shiny::testServer(primerExploreServer, args = list(marker = function() "12S_MT",
    target_group = function() group, guided = TRUE), {
    session$setInputs(platform="ALL", mismatches="2", min_bp=0, max_bp=10000, region="ALL",
                      width=620, overview_width=360, comparison_width=370, forward=character(), reverse=character())
    stopifnot(nrow(overview_sites()$sites) > 0, is.null(output$comparison_exports))
    sites <- utils::read.csv(output$overview_csv)
    ids <- view_ids(output$overview_svg, "data-primer-id")
    stopifnot(nrow(sites) == length(ids), setequal(sites$primer_id, ids),
              setequal(sites$primer_id, overview_sites()$sites$primer_id),
              all(sites$template_id == selected_reference()), all(!sites$selected))
    session$setInputs(example=1L)
    session$setInputs(forward=shiny::isolate(state$forward), reverse=shiny::isolate(state$reverse))
    csv <- utils::read.csv(output$comparison_csv, na.strings="")
    lanes <- view_ids(output$comparison_svg, "data-pair-id")
    stopifnot(nrow(csv) > 0, length(lanes) > 0,
              identical(csv$pair_id, comparison_rows()$pair_id),
              identical(csv$pair_id[csv$in_graphic], lanes),
              all(csv$template_id == selected_reference()),
              identical(csv$n_templates, comparison_rows()$n_templates),
              all(c("forward_primer_name","reverse_primer_name","forward_source_sequence","reverse_source_sequence",
                    "forward_citation","reverse_citation","physical_length_bp") %in% names(csv)))
    selected <- utils::read.csv(output$overview_csv)
    stopifnot(all(selected$selected == selected$primer_id %in% c(forward(),reverse())))
    session$setInputs(max_bp=1)
    stopifnot(!nrow(comparison_rows()), is.null(output$comparison_exports),
              inherits(try(output$comparison_svg, silent=TRUE), "try-error"),
              inherits(try(output$comparison_csv, silent=TRUE), "try-error"))
    message(group, " validated ", nrow(sites), " visible sites, ", length(lanes), " plotted pairs and ",
      nrow(csv), " comparison rows.")
  })
}
path <- tempfile(fileext = ".csv")
primer_mixer_view_csv(data.frame(name = c("=1+1", "Primer & <name>"), position = c(1L, 3L)), path)
safe <- read.csv(path)
stopifnot(safe$name[1] == "'=1+1", safe$name[2] == "Primer & <name>", identical(safe$position, c(1L,3L)))
