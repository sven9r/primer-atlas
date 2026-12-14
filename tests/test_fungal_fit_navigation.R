#!/usr/bin/env Rscript
# Exercise cross-page navigation in the real app server. Evidence calculations
# have separate unit checks; this test guards routing and immutable context.
.libPaths(c(file.path(getwd(), ".Rlib"), .libPaths()))
env <- new.env()
source("app.R", local = env)
# Capture the app's actual download callback and still register it with Shiny.
# This avoids reaching into private MockShinySession download internals.
downloads <- list()
env$downloadHandler <- function(filename, content, ...) {
  downloads[[length(downloads) + 1L]] <<- list(filename = filename, content = content)
  shiny::downloadHandler(filename = filename, content = content, ...)
}
ui <- as.character(env$ui)
stopifnot(grepl("Taxonomic fit", ui, fixed = TRUE),
          !grepl("Check taxonomic fit · COI", ui, fixed = TRUE),
          !grepl('id="fungal_explore_source"',ui,fixed=TRUE),
          grepl('id="primer-evidence-inspector"',ui,fixed=TRUE),
          grepl('id="primer_overview_controls"',ui,fixed=TRUE))
stopifnot(length(regmatches(ui,gregexpr('id="primer_map"',ui,fixed=TRUE))[[1L]])==1L,
          !grepl('<details[^>]*id="primer-evidence-inspector"[^>]* open',ui))
stopifnot(grepl('id="primer-investigation-nav"',ui,fixed=TRUE),
          grepl('data-coi-stage="compare"',ui,fixed=TRUE),
          grepl('data-explore-stage="evidence"',ui,fixed=TRUE))
for (route in c("start", "find", "fit", "taxa", "regions", "thermal", "sources")) {
  stopifnot(grepl(paste0('data-value="', route, '"'), ui, fixed = TRUE))
}
buttons <- c("go_fit", "go_fungal_fit", "go_fungal_explore", "go_coi_explore",
             "go_fungal_library", "go_coi_library", "go_fungal_fit_library",
             "go_find", "go_18s", "go_18s_start")
for (id in buttons) {
  matches <- regmatches(ui, gregexpr(paste0('id="', id, '"'), ui, fixed = TRUE))[[1L]]
  stopifnot(length(matches) == 1L)
}
for (id in c("fit_marker", "fungal-open_fit", "fungal_fit-open_explorer")) {
  stopifnot(grepl(paste0('id="', id, '"'), ui, fixed = TRUE))
}
fit_ui <- xml2::read_html(ui)
heatmap_heading <- xml2::xml_find_all(fit_ui,
  '//h2[@id="coi-mismatch-overview" and not(ancestor::details)]')
stopifnot(length(heatmap_heading) == 1L,
          length(xml2::xml_find_all(fit_ui, '//button[@id="coi-open-families"]')) == 1L)
fit_conditions <- xml2::xml_attr(xml2::xml_find_all(xml2::read_html(ui),
  '//*[@data-display-if and contains(@data-display-if, "input.fit_marker")]'), "data-display-if")
stopifnot(setequal(fit_conditions, c("input.fit_marker == 'COI'", "input.fit_marker == 'ITS_FUNGAL'")))

versions <- fungal_read_index(remote = FALSE)
v1_id <- versions$id[startsWith(versions$id, "v1-")][1]
v3_id <- tail(versions$id, 1)
snapshot <- fungal_read_snapshot(v3_id, remote = FALSE)
pair <- snapshot$pairs$pair_id[snapshot$pairs$pair_label == "ITS1 + ITS4"][1]
stopifnot(length(pair) == 1L, !is.na(pair))

shiny::testServer(env$server, {
  session$setInputs(main_nav = "start", fit_marker = "COI",
    map_organism = "ALL", map_marker = "COI", map_sort = "binding_site",
    amplicon_range = c(100, 1800), pair_select = c("MCO", "ANML"),
    application_filter = character(), environment_filter = character(),
    intent_filter = character(), show_custom = TRUE,
    order_pair_select = c("MCO", "ANML"), detail_order = "Araneae",
    detail_pair = "MCO", detail_example = "p90",
    lineage_marker = "COI", lineage_pair = "MCO", lineage_target = "Araneae",
    lineage_country = "All", lineage_locality = "All",
    "fungal-version" = v3_id, "fungal-platform" = "ALL",
    "fungal-illumina_max" = 500, "fungal-pacbio_max" = 2000,
    "fungal-nanopore_max" = 3500, "fungal-phylum" = "ALL",
    "fungal-class" = "ALL", "fungal-locus" = "ALL", "fungal-search" = "",
    "fungal-examples_only" = TRUE, "fungal-show_unresolved" = TRUE,
    "fungal_fit-version" = v3_id, "fungal_fit-pair" = pair,
    "fungal_fit-rank" = "class", "fungal_fit-platform" = "ALL")
  session$flushReact()
  # The broad ITS collection has an independent cohort; changing its view
  # cannot silently replace the NCBI rDNA version or pair denominator.
  broad <- unite_explorer_workspace$data()
  stopifnot(unite_explorer_workspace$available(), nrow(broad$metadata) == broad$manifest$n_selected,
      broad$manifest$n_selected > 10000L, broad$manifest$n_source > 100000L,
      length(fungal_workspace$snapshot()$sequences) == 21L)
  sent <- list()
  session$sendInputMessage <- function(inputId, message) sent[[inputId]] <<- message

  # Each landing entry specifies the evidence mode and uses the same fit page.
  session$setInputs(go_fungal_fit = 1L)
  session$flushReact()
  stopifnot(sent$main_nav$value == "fit", sent$fit_marker$value == "ITS_FUNGAL",
      sent$fungal_fit_source$value == "UNITE", is.null(sent$map_marker), is.null(sent$map_organism),
      unite_fit_workspace$pair() %in% unite_fit_workspace$data()$pairs$pair_id)
  session$setInputs(fit_marker = "ITS_FUNGAL")
  session$flushReact()
  session$setInputs(go_fit = 1L)
  session$flushReact()
  stopifnot(sent$main_nav$value == "fit", sent$fit_marker$value == "COI",
    is.null(sent$map_marker), is.null(sent$map_organism),
    input$detail_order == "Araneae", input$detail_pair == "MCO",
    identical(input$order_pair_select, c("MCO", "ANML")))

  # Marker-specific primer entries cannot inherit another marker's old scope.
  session$setInputs(go_fungal_explore = 1L)
  session$flushReact()
  stopifnot(sent$main_nav$value == "find", sent$map_marker$value == "ITS_FUNGAL",
            sent$map_organism$value == "FUNGI")
  session$setInputs(go_coi_explore = 1L)
  session$flushReact()
  stopifnot(sent$main_nav$value == "find", sent$map_marker$value == "COI")
  session$setInputs(go_find = 1L)
  session$flushReact()
  stopifnot(sent$main_nav$value == "find")

  # All markers use the same primer overview. The broad DNA alignment is a
  # closed evidence inspector, with a deliberate pair+oligo handoff.
  session$setInputs(map_marker="ITS_FUNGAL",primer_overview_region="ITS",
      primer_overview_reference="PZ962702.1",primer_overview_platform="ALL")
  session$flushReact()
  fit_selection_update <- sent$fit_marker
  session$setInputs(main_nav="fit",fit_marker="COI")
  session$flushReact()
  stopifnot(identical(sent$fit_marker,fit_selection_update), input$map_marker=="ITS_FUNGAL")
  session$setInputs(main_nav="find")
  stopifnot(nrow(fungal_builder_result()$selected_pairs)==0L,nrow(fungal_atlas_data()$rows)>0L)
  session$setInputs(fungal_builder_examples=1L)
  session$flushReact()
  overview <- fungal_overview_data()
  stopifnot(nrow(overview$pair_meta)>=10L,length(unique(overview$pair_meta$accession))==1L,
      all(overview$pair_meta$aligned_amplicon_bp==overview$pair_meta$reverse_end-overview$pair_meta$forward_start+1L),
      nrow(overview_visible_rows())<=10L,
      grepl('class="primer-map"',output$primer_map$html,fixed=TRUE),
      !grepl('unite-alignment-row',output$primer_map$html,fixed=TRUE))
  session$setInputs(primer_overview_pair_click=list(pair=pair,nonce=91L))
  session$flushReact()
  stopifnot(overview_selected_pair()==pair,fungal_overview_broad_selection()$available,
      fungal_overview_broad_selection()$pair==pair,unite_explorer_workspace$pair()==pair,
      fungal_workspace$snapshot()$manifest$id==v3_id)
  session$setInputs(fungal_builder_open_fit=1L)
  session$flushReact()
  stopifnot(sent$main_nav$value=="fit",sent$fit_marker$value=="ITS_FUNGAL",sent$fungal_fit_source$value=="UNITE",
    fungal_unite_fit_context()$request$pair==pair,unite_fit_workspace$pair()==pair)
  request <- fungal_overview_evidence()
  request$forward_sequence <- "AAAA"
  fungal_overview_evidence(request)
  session$flushReact()
  stopifnot(!fungal_overview_broad_selection()$available,
      grepl("not both covered",output$primer_overview_evidence_status$html,fixed=TRUE),
      identical(unite_fit_workspace$pair(),pair),
      fungal_workspace$snapshot()$manifest$id==v3_id)
  set_fungal_overview_evidence(pair,92L)
  arthropod_pairs <- env$pair_organisms$pair_id[env$pair_organisms$group_id=="ARTHROPODS"]
  session$setInputs(map_organism="ARTHROPODS",map_marker="COI",amplicon_range=c(100,750),
    pair_select=arthropod_pairs,primer_overview_platform="ILLUMINA",primer_map_width=610)
  session$flushReact()
  coi <- output$primer_map$html
  stopifnot(nrow(overview_rows())==20L,identical(overview_rows(),overview_visible_rows()),
      grepl('viewBox="0 0 610 ',coi,fixed=TRUE),
      !grepl("Start bp",coi,fixed=TRUE),!grepl("Citation(s)",coi,fixed=TRUE),
      !grepl('<a href=',coi,fixed=TRUE),!grepl('class="primer-overview-length"',coi,fixed=TRUE),
      grepl("primer-tooltip-target",coi,fixed=TRUE),grepl("Folmer region",coi,fixed=TRUE),
      grepl("B (BR5)",coi,fixed=TRUE),
      grepl('data-layout="compact"',coi,fixed=TRUE),
      !grepl('data-pair-input="primer_overview_pair_click"',coi,fixed=TRUE))
  folded <- xml2::read_html(coi)
  toggles <- xml2::xml_find_all(folded,
    '//svg//g[@role="button" and @tabindex="0" and @data-pair-input="guided_coi_pair_click"]')
  stopifnot(length(toggles)==20L,
      all(xml2::xml_attr(toggles,"aria-pressed")=="false"),
      length(xml2::xml_find_all(toggles,'.//*[@tabindex]'))==0L)
  session$setInputs(guided_coi_pair_click=list(pair="BF2_BR2",nonce=1L))
  session$flushReact()
  stopifnot(identical(guided_coi_focus(),"BF2_BR2"),identical(output$primer_map$html,coi))
  session$setInputs(coi_overview_details=TRUE)
  session$flushReact()
  unfolded <- xml2::read_html(output$primer_map$html)
  lanes <- xml2::xml_find_all(unfolded,'//svg//g[@data-pair-id]')
  br5_lane <- xml2::xml_find_first(unfolded,'//svg//g[@data-pair-id="BR5_ARR5"]')
  stopifnot(length(lanes)==20L,
      grepl("Start bp",output$primer_map$html,fixed=TRUE),grepl("Citation(s)",output$primer_map$html,fixed=TRUE),
      grepl("353 bp",xml2::xml_text(br5_lane),fixed=TRUE),
      grepl("310 bp",xml2::xml_text(br5_lane),fixed=TRUE),
      grepl("10.1371/journal.pone.0220953",xml2::xml_attr(xml2::xml_find_first(br5_lane,'.//a'),"href"),fixed=TRUE))
  for(i in c(1L,length(lanes))) {
    lane <- lanes[[i]]
    product <- xml2::xml_find_first(lane,'.//line[@stroke-width="5"]')
    product_bp <- paste(xml2::xml_attr(lane,"data-product-bp"),"bp")
    length_label <- xml2::xml_find_first(lane,sprintf('.//text[normalize-space(.)="%s"]',product_bp))
    stopifnot(abs(as.numeric(xml2::xml_attr(product,"y1"))-as.numeric(xml2::xml_attr(length_label,"y")))<=8)
  }
  session$setInputs(coi_overview_details=FALSE)
  session$flushReact()
  stopifnot(identical(output$primer_map$html,coi))
  session$setInputs(guided_coi_pair_click=list(pair="BF2_BR2",nonce=2L))
  session$flushReact()
  stopifnot(nrow(guided_coi_rows())==0L,length(guided_coi_focus())==0L)
  session$setInputs(guided_coi_pair_click=list(pair="BF2_BR2",nonce=3L))
  session$flushReact()
  stopifnot(identical(guided_coi_focus(),"BF2_BR2"),identical(output$primer_map$html,coi))
  stopifnot(grepl("Open COI mismatch overview", output[["guided_coi-evidence"]]$html, fixed = TRUE))
  session$setInputs(`guided_coi-full_fit` = 1L)
  stopifnot(identical(sent$order_pair_select$value, c("BF2_BR2", "MCO", "ANML")),
            sent$fit_marker$value == "COI", sent$main_nav$value == "fit",
            input$detail_pair == "MCO", input$detail_order == "Araneae")
  session$setInputs(amplicon_range=c(100,300))
  session$flushReact()
  stopifnot(nrow(overview_rows())<20L,all(overview_rows()$aligned_amplicon_bp<=300),
      identical(overview_rows(),overview_visible_rows()),
      identical(guided_coi_rows()$pair_id,"BF2_BR2"),guided_coi_rows()$outside_overview)

  # The normal shared workspace starts inside the ITS region even when the
  # preceding COI workspace left "ALL" in the region input.
  session$setInputs(map_organism="FUNGI",map_marker="ITS_FUNGAL",
    `explore-region`="ALL",`explore-mismatches`="2",`explore-example`=1L)
  session$flushReact()
  candidate <- explore_workspace$result()
  coordinate_id <- explore_workspace$selected_reference()
  cohort_fit <- animal_fit_workspace$data()
  coordinate_products <- candidate$products[candidate$products$template_id==coordinate_id,,drop=FALSE]
  its2 <- subset(candidate$components,primer_name=="ITS2")
  stopifnot(nrow(candidate$pairs)==25L,nrow(candidate$templates)==21L,
    nrow(cohort_fit$details)==25L*21L,
    any(cohort_fit$summary$taxon=="Agaricomycetes"),
    any(coordinate_products$amplicon_bp>=452L & coordinate_products$amplicon_bp<=500L,na.rm=TRUE),
    any(coordinate_products$amplicon_bp>2000L & coordinate_products$amplicon_bp<=3500L,na.rm=TRUE),
    explore_workspace$domain()[1L]>1L,
    nrow(its2)==1L,its2$direction=="reverse",its2$source_direction=="forward")

  # Explorer→fit transfers exactly one snapshot/pair, not a current catalog
  # selection assembled independently by the destination module.
  session$setInputs("fungal-pair_click" = list(pair = pair, nonce = 1L))
  session$flushReact()
  stopifnot(fungal_workspace$snapshot()$manifest$id == v3_id,
            fungal_workspace$active_pair()$pair_id == pair)
  session$setInputs("fungal-open_fit" = 1L)
  session$flushReact()
  context <- fungal_fit_context()
  stopifnot(context$version == v3_id, context$pair == pair,
            length(context$nonce) == 1L, sent$main_nav$value == "fit",
            sent$fit_marker$value == "ITS_FUNGAL", sent$fungal_fit_source$value == "NCBI")

  # Apply browser input updates explicitly: MockShinySession records an
  # updateSelectInput message but does not synthesize the client response.
  session$setInputs(fit_marker = "ITS_FUNGAL", "fungal_fit-version" = v3_id,
                    "fungal_fit-pair" = pair)
  session$flushReact()
  stopifnot(fungal_fit_workspace$snapshot()$manifest$id == v3_id,
            fungal_fit_workspace$selected_pair() == pair,
            sum(fungal_fit_workspace$fit_data()$summary$n_panel) == length(snapshot$sequences),
            nrow(fungal_fit_workspace$fit_data()$details) == length(snapshot$sequences),
            is.null(fungal_fit_workspace$selected_taxon()))
  group <- fungal_fit_workspace$fit_data()$summary$group_id[1]
  session$setInputs("fungal_fit-taxon_click" = list(group = group, nonce = 1L))
  session$flushReact()
  details <- fungal_fit_workspace$taxon_details()
  stopifnot(fungal_fit_workspace$selected_taxon() == group, nrow(details) > 0L,
            all(details$group_id == group), all(details$pair_id == pair),
            all(details$version_id == v3_id))

  session$setInputs(go_fungal_library = 1L)
  session$flushReact()
  stopifnot(sent$lineage_organism$value == "FUNGI", sent$lineage_marker$value == "ITS_FUNGAL")
  session$setInputs(lineage_organism = "FUNGI", lineage_marker = "ITS_FUNGAL")
  session$flushReact()
  stopifnot(grepl(paste(length(snapshot$sequences), "retained templates"), output$fungal_library_context$html, fixed = TRUE))
  matches <- vapply(downloads, function(value) {
    filename <- tryCatch(value$filename(), error = function(e) "")
    if (length(filename) != 1L) return(FALSE)
    grepl("-reference-metadata[.]csv$", filename)
  }, logical(1))
  stopifnot(sum(matches) == 1L)
  library_download <- downloads[[which(matches)]]
  file <- tempfile(fileext = ".csv")
  library_download$content(file)
  records <- read.csv(file, stringsAsFactors = FALSE)
  stopifnot(nrow(records) == length(snapshot$sequences),
            setequal(records$accession, snapshot$taxonomy$accession),
            all(records$snapshot_id == v3_id),
            library_download$filename() == paste0(v3_id, "-reference-metadata.csv"))
  unlink(file)
  session$setInputs(go_fungal_fit_library = 1L)
  session$flushReact()
  stopifnot(sent$main_nav$value == "fit", sent$fit_marker$value == "ITS_FUNGAL")
  session$setInputs("fungal_fit-open_explorer" = 1L)
  session$flushReact()
  context <- fungal_explorer_context()
  stopifnot(context$version == v3_id, context$pair == pair,
            length(context$nonce) == 1L, sent$main_nav$value == "find",
            sent$map_marker$value == "ITS_FUNGAL")

  # Returning from historical evidence must preserve that version too.
  historical <- fungal_read_snapshot(v1_id, remote = FALSE)
  old_pair <- historical$pairs$pair_id[historical$pairs$n_scorable > 0][1]
  session$setInputs("fungal_fit-version" = v1_id, "fungal_fit-pair" = old_pair)
  session$flushReact()
  stopifnot(length(fungal_fit_workspace$snapshot()$sequences) == 1L,
            fungal_fit_workspace$snapshot()$manifest$id == v1_id,
            sum(fungal_fit_workspace$fit_data()$summary$n_panel) == 1L,
            nrow(fungal_fit_workspace$fit_data()$details) == 1L,
            is.null(fungal_fit_workspace$selected_taxon()))
  file <- tempfile(fileext = ".csv")
  library_download$content(file)
  records <- read.csv(file, stringsAsFactors = FALSE)
  stopifnot(nrow(records) == 1L, records$accession == "FN812768.2",
            records$snapshot_id == v1_id,
            library_download$filename() == paste0(v1_id, "-reference-metadata.csv"))
  unlink(file)
  session$setInputs(go_coi_library = 1L)
  session$flushReact()
  stopifnot(sent$lineage_organism$value == "ALL", sent$lineage_marker$value == "COI")
  session$setInputs("fungal_fit-open_explorer" = 2L)
  session$flushReact()
  stopifnot(fungal_explorer_context()$version == v1_id,
            fungal_explorer_context()$pair == old_pair)

  # The existing COI inspector still opens exact taxa/sequences with its own
  # pair/order. Fungal mode/context changes must not leak into these controls.
  session$setInputs(open_lineage = 1L)
  session$flushReact()
  stopifnot(sent$main_nav$value == "taxa", sent$lineage_marker$value == "COI",
            sent$lineage_pair$value == "MCO", sent$lineage_target$value == "Araneae",
            input$detail_pair == "MCO", input$detail_order == "Araneae",
            identical(input$order_pair_select, c("MCO", "ANML")))

  # Ignore a cell from a different matrix cohort. A valid cell carries its
  # exact pair and order and starts at family resolution.
  sent <- list()
  session$setInputs(heatmap_cell_click = list(order = "Diptera", pair = "ANML",
    reference = "stale-reference"))
  stopifnot(is.null(sent$detail_pair), is.null(sent$detail_order))
  session$setInputs(heatmap_cell_click = list(order = "Diptera", pair = "ANML",
    reference = coi_reference_current()$version))
  stopifnot(sent$detail_pair$value == "ANML", sent$detail_order$value == "Diptera",
            sent$claimed_taxon_rank$value == "family")

  # An empty explorer selection cannot silently open an unrelated prior/default
  # fit pair. Both the exact context and current route remain unchanged.
  session$setInputs("fungal-search" = "no_such_pair_987654321")
  session$flushReact()
  stopifnot(nrow(fungal_workspace$active_pair()) == 0L)
  previous_context <- fungal_fit_context()
  previous_route <- sent$main_nav$value
  session$setInputs("fungal-open_fit" = 2L)
  session$flushReact()
  stopifnot(identical(fungal_fit_context(), previous_context),
            identical(sent$main_nav$value, previous_route))
})
message("Animal/fungal fit routes, frozen-context round trips, exact library CSVs, historical/empty states and preserved COI drill-down passed.")
