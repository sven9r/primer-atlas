# The shared Shiny investigation flow must keep marker/group context, the
# selected chemical oligos, raw template evidence and display filters together.
suppressPackageStartupMessages(library(shiny))
suppressPackageStartupMessages(library(dplyr))
`%||%` <- function(x,y) if(is.null(x)) y else x
source("R/primer_mixer.R")
source("R/primer_mixer_exports.R")
source("R/primer_site_overview.R")
source("R/primer_overview.R")
source("R/animal_fit.R")
source("R/primer_explore_server.R")
source("R/primer_publication_export.R")
source("R/primer_alignment_export.R")

chosen_marker <- shiny::reactiveVal("12S_MT")
chosen_group <- shiny::reactiveVal("FISH")
shiny::testServer(primerExploreServer,args=list(marker=chosen_marker,target_group=chosen_group),{
  session$setInputs(platform="ALL",mismatches="0",min_bp=0,max_bp=10000,region="ALL",width=620)
  session$flushReact()
  stopifnot(active_marker()=="12S_MT",nrow(templates())==3L,
    all(templates()$marker_id=="12S_MT"),all(templates()$target_group=="FISH"),
    !length(forward()),!length(reverse()))
  acknowledge <- function() {
    session$setInputs(forward=shiny::isolate(state$forward),reverse=shiny::isolate(state$reverse))
    session$flushReact()
  }
  acknowledge()
  session$setInputs(example=1L)
  session$flushReact()
  acknowledge()
  initial <- result()
  stopifnot(length(forward())==4L,length(reverse())==4L,nrow(initial$pairs)==16L,
    nrow(initial$products)==48L,all(initial$summary$n_templates==3L),
    all(initial$summary$n_exact_products<=initial$summary$n_templates))
  pair_button <- function(id) paste0('data-explore-pair="',id,'"')
  stopifnot(all(vapply(initial$pairs$pair_id,function(id)
    grepl(pair_button(id),output$comparison$html,fixed=TRUE),logical(1))))
  other_pair <- setdiff(initial$pairs$pair_id,inspect_pair())[1L]
  session$setInputs(comparison_pair=list(pair=other_pair,nonce=1L))
  session$flushReact()
  stopifnot(identical(inspect_pair(),other_pair),
    grepl(initial$pairs$pair_label[match(other_pair,initial$pairs$pair_id)],output$pair_inspector$html,fixed=TRUE))
  another_pair <- setdiff(initial$pairs$pair_id,other_pair)[1L]
  session$setInputs(pair_click=list(pair=another_pair,nonce=2L))
  session$flushReact()
  stopifnot(identical(inspect_pair(),another_pair))
  # Exercise actual registered download callbacks through the public mock
  # output API. Tables/figures must carry the same input sequences and sources.
  result_file <- output$download_results
  primer_file <- output$download_primers
  template_file <- output$download_templates
  figure_file <- output$download_figure
  table_file <- output$download_table
  package_file <- output$download_package
  stopifnot(all(file.exists(c(result_file,primer_file,template_file,figure_file,table_file,package_file))))
  exported <- utils::read.csv(result_file,stringsAsFactors=FALSE,check.names=FALSE)
  oligos <- utils::read.csv(primer_file,stringsAsFactors=FALSE,check.names=FALSE)
  stopifnot(nrow(exported)==48L,nrow(oligos)==8L,
    setequal(exported$pair_id,initial$pairs$pair_id),
    all(c("forward_primer_id","reverse_primer_id","forward_citation","reverse_citation",
      "minimum_product_bp","maximum_product_bp","platform_ceiling_bp") %in% names(exported)),
    all(exported$allowed_substitutions_per_primer==0L),
    identical(exported$forward_sequence,initial$pairs$forward_sequence[match(exported$pair_id,initial$pairs$pair_id)]),
    all(nzchar(oligos$citation)),all(nzchar(oligos$source_url)))
  expected_hashes <- vapply(templates()$sequence,function(x) digest::digest(x,algo="sha256",serialize=FALSE),character(1))
  stopifnot(identical(exported$template_sha256,unname(expected_hashes[match(exported$template_id,templates()$template_id)])))
  template_lines <- readLines(template_file,warn=FALSE)
  stopifnot(sum(startsWith(template_lines,">"))==3L,
    identical(template_lines[!startsWith(template_lines,">")],templates()$sequence))
  svg <- paste(readLines(figure_file,warn=FALSE),collapse="\n")
  raw_id <- selected_reference()
  mapped_source <- initial$components$source_url[initial$components$primer_name=="12S-V5f"][1L]
  stopifnot(grepl("<svg",svg,fixed=TRUE),grepl(raw_id,svg,fixed=TRUE),
    grepl(expected_hashes[match(raw_id,templates()$template_id)],svg,fixed=TRUE),
    grepl(mapped_source,svg,fixed=TRUE),grepl("PCR",svg,fixed=TRUE),grepl("candidate",svg,ignore.case=TRUE))
  table_html <- paste(readLines(table_file,warn=FALSE),collapse="\n")
  table_xml <- xml2::read_html(table_html)
  stopifnot(length(xml2::xml_find_all(table_xml,"//table[contains(@class,'combination-table')]/tbody/tr"))==16L,
    grepl(mapped_source,table_html,fixed=TRUE),grepl("@page{size:A4 landscape",table_html,fixed=TRUE))
  package_directory <- tempfile("module-evidence-")
  dir.create(package_directory)
  files <- utils::unzip(package_file,list=TRUE)$Name
  stopifnot(all(c("template-results.csv","primer-components.csv","primer-sites.csv","source-template-metadata.csv",
    "templates.fasta","paper-table.html","amplicons.svg","methods.json","METHODS.txt","SHA256SUMS") %in% files),
    !"taxonomic-fit.csv" %in% files)
  utils::unzip(package_file,exdir=package_directory)
  checksums <- readLines(file.path(package_directory,"SHA256SUMS"),warn=FALSE)
  names <- sub("^[a-f0-9]{64}[[:space:]]+","",checksums)
  hashes <- substr(checksums,1L,64L)
  stopifnot(setequal(names,setdiff(files,"SHA256SUMS")),all(file.exists(file.path(package_directory,names))))
  observed <- vapply(file.path(package_directory,names),digest::digest,character(1),algo="sha256",file=TRUE)
  stopifnot(identical(unname(observed),hashes),
    nrow(utils::read.csv(file.path(package_directory,"template-results.csv")))==48L)
  methods <- jsonlite::read_json(file.path(package_directory,"methods.json"),simplifyVector=TRUE)
  stopifnot(methods$n_templates==3L,nrow(methods$requested_combinations)==16L)
  unlink(package_directory,recursive=TRUE)
  exact0 <- sum(initial$products$status=="exact_product")
  session$setInputs(mismatches="1")
  session$flushReact()
  stopifnot(sum(result()$products$status=="exact_product")==exact0,
    sum(result()$products$status=="mismatch_product")>0L,
    result()$settings$max_mismatches==1L)
  requested_ids <- result()$pairs$pair_id
  session$setInputs(platform="ILLUMINA",max_bp=150)
  session$flushReact()
  stopifnot(identical(result()$pairs$pair_id,requested_ids),result()$settings$max_bp==150,
    all(result()$products$amplicon_bp[result()$products$passes_length_filter]<=150L))
  session$setInputs(platform="ALL",max_bp=10000,mismatches="0")
  session$flushReact()
  # A platform ceiling below the requested minimum removes mapped products
  # without deleting candidates or pretending the underlying exact sites failed.
  session$setInputs(platform="ILLUMINA",min_bp=600)
  session$flushReact()
  stopifnot(nrow(result()$pairs)==16L,!any(result()$products$passes_length_filter),
    sum(result()$products$status=="exact_product")==exact0)
  session$setInputs(eligible_only=TRUE)
  session$flushReact()
  stopifnot(!nrow(comparison_rows()),identical(inspect_pair(),another_pair),nrow(result()$pairs)==16L,
    grepl("No evaluation template yields a product within the active range",output$selected_pair_status$html,fixed=TRUE))
  session$setInputs(platform="ILLUMINA_BAND",min_bp=0,max_bp=450)
  session$flushReact()
  stopifnot(result()$settings$platform_floor_bp==452L,result()$settings$platform_ceiling_bp==500L,
    !any(result()$products$passes_length_filter),!nrow(comparison_rows()))
  session$setInputs(platform="ALL",min_bp=0,max_bp=10000,eligible_only=FALSE)
  session$flushReact()
  stopifnot(nrow(comparison_rows())==16L,identical(initial$sites,result()$sites))

  # Custom oligos combine with curated components without acquiring citations
  # or changing any original catalog row.
  template_sequence <- templates()$sequence[1L]
  custom_sequence <- substr(template_sequence,1L,20L)
  before_catalog <- base_catalog
  session$setInputs(custom_name="My additional forward",custom_sequence=custom_sequence,
    custom_direction="forward",add_custom=1L)
  session$flushReact()
  acknowledge()
  stopifnot(length(forward())==5L,length(reverse())==4L,nrow(result()$pairs)==20L,
    any(result()$components$catalog_origin=="custom_session_input"),identical(before_catalog,base_catalog))
  added <- state$custom[state$custom$primer_name=="My additional forward",,drop=FALSE]
  stopifnot(nrow(added)==1L,added$source_key=="custom",!nzchar(added$source_url))

  # Two explicit FASTA templates replace the starter panel only in this
  # marker/group session; header names do not become inferred taxonomy.
  fasta <- paste0(">input_A\n",template_sequence,"\n>input_B\n",templates()$sequence[2L])
  session$setInputs(fasta=fasta,use_fasta=1L)
  session$flushReact()
  stopifnot(nrow(templates())==2L,all(templates()$version=="session_input"),
    nrow(result()$products)==40L,all(result()$summary$n_templates==2L),
    identical(templates()$template_id,c("input_A","input_B")))
  saved_forward <- forward(); saved_reverse <- reverse()
  chosen_marker("COI")
  session$flushReact()
  stopifnot(active_marker()=="COI",!length(forward()),!length(reverse()),
    all(templates()$marker_id=="COI"),all(templates()$target_group=="FISH"),nrow(templates())==3L)
  chosen_marker("12S_MT")
  session$flushReact()
  acknowledge()
  stopifnot(setequal(forward(),saved_forward),setequal(reverse(),saved_reverse),
    identical(templates()$template_id,c("input_A","input_B")),nrow(result()$pairs)==20L)
  session$setInputs(reset_templates=1L)
  session$flushReact()
  stopifnot(nrow(templates())==3L,all(templates()$target_group=="FISH"))

  # The visible derived arrow must be the third click in the three-state
  # cycle. It cannot create a chain of nested reverse-complement children.
  session$setInputs(clear=1L)
  session$flushReact()
  acknowledge()
  candidate <- catalog()[catalog()$marker_id=="12S_MT" & catalog()$direction=="forward",,drop=FALSE][1L,]
  parent_id <- candidate$primer_id
  session$setInputs(primer_click=list(id=parent_id,nonce=1L))
  session$flushReact()
  acknowledge()
  stopifnot(identical(forward(),parent_id),!length(reverse()))
  session$setInputs(primer_click=list(id=parent_id,nonce=2L))
  session$flushReact()
  acknowledge()
  stopifnot(!length(forward()),length(reverse())==1L)
  child_id <- reverse()
  child <- catalog()[match(child_id,catalog()$primer_id),,drop=FALSE]
  stopifnot(child$catalog_origin=="derived_reverse_complement",child$parent_primer_id==parent_id,
    child$sequence==.primer_mixer_complement(candidate$sequence),child$direction=="reverse",
    candidate$primer_id %in% base_catalog$primer_id)
  session$setInputs(primer_click=list(id=child_id,nonce=3L))
  session$flushReact()
  acknowledge()
  stopifnot(!length(forward()),!length(reverse()),!any(startsWith(catalog()$primer_id,"rc_rc_")))

  # Target-group changes cannot transfer the fish cohort into arthropods.
  chosen_group("ARTHROPODS")
  chosen_marker("COI")
  session$flushReact()
  stopifnot(all(templates()$target_group=="ARTHROPODS"),all(templates()$marker_id=="COI"),
    !any(templates()$template_id %in% primer_mixer_templates(marker_id="COI",target_group="FISH")$template_id))
  for(next_marker in c("18S","28S")) {
    chosen_marker(next_marker)
    session$flushReact()
    acknowledge()
    session$setInputs(example=if(next_marker=="18S") 10L else 11L)
    session$flushReact()
    acknowledge()
    stopifnot(nrow(templates())>=1L,all(templates()$target_group=="ARTHROPODS"),
      all(templates()$marker_id==next_marker),nrow(result()$pairs)>=1L,
      nrow(result()$products)==nrow(result()$pairs)*nrow(templates()),
      all(result()$summary$n_templates==nrow(templates())))
  }
  chosen_group("BIRDS")
  chosen_marker("COI")
  session$flushReact()
  acknowledge()
  session$setInputs(example=12L)
  session$flushReact()
  acknowledge()
  selected_names <- result()$components$primer_name
  stopifnot(all(c("BirdF1","BirdR1") %in% selected_names),all(templates()$target_group=="BIRDS"),
    all(templates()$marker_id=="COI"),nrow(templates())>=1L)
  for(next_marker in c("12S_MT","18S","28S")) {
    chosen_marker(next_marker)
    session$flushReact()
    stopifnot(nrow(templates())>=1L,all(templates()$target_group=="BIRDS"),
      all(templates()$marker_id==next_marker),!any(grepl("^FISH_",templates()$template_id)))
  }
})

# A supported planned marker starts with no catalog or templates. Empty
# selectors must synchronize safely and remain usable for custom candidates.
planned_marker <- shiny::reactiveVal("16S_PROK")
planned_group <- shiny::reactiveVal("BACTERIA")
shiny::testServer(primerExploreServer,args=list(marker=planned_marker,target_group=planned_group),{
  session$setInputs(platform="ALL",mismatches="0",min_bp=0,max_bp=10000,region="ALL",width=620)
  session$flushReact()
  stopifnot(nrow(catalog())==0L,nrow(templates())==0L,
    all(c("primer_id","primer_name","sequence","direction","marker_id") %in% names(catalog())),
    all(c("template_id","sequence","marker_id") %in% names(templates())),nrow(result()$pairs)==0L)
  sync()
  session$setInputs(custom_name="Planned marker forward",custom_sequence="ACGTACGTACGTACGTACGT",custom_direction="forward",add_custom=1L)
  session$flushReact()
  stopifnot(length(forward())==1L,!length(reverse()),nrow(catalog())==1L)
  session$setInputs(custom_name="Planned marker reverse",custom_sequence="TGCATGCATGCATGCATGCA",custom_direction="reverse",add_custom=2L)
  session$flushReact()
  stopifnot(length(forward())==1L,length(reverse())==1L,nrow(result()$pairs)==1L,
    nrow(result()$products)==0L,result()$summary$n_templates==0L,
    all(result()$components$catalog_origin=="custom_session_input"),all(result()$components$marker_id=="16S_PROK"))
})

# Independent reference evidence is loaded only for the inspected pair and
# only when opened. It cannot replace the requested pairs or template results.
callback_marker <- shiny::reactiveVal("COI")
callback_group <- shiny::reactiveVal("ARTHROPODS")
callback_report <- shiny::reactiveVal(NULL)
evidence_calls <- list(); version_calls <- character()
shiny::testServer(primerExploreServer,args=list(marker=callback_marker,target_group=callback_group,
  taxonomic_report=callback_report,
  broad_fit=function(pair,components) {
    evidence_calls[[length(evidence_calls)+1L]] <<- list(pair=pair,components=components)
    list(available=FALSE,scope="Test broad panel",version="fixture",n_references=NA_integer_,
      reason="This exact pair has no precomputed score.")
  },
  on_version=function(version) version_calls <<- c(version_calls,version)),{
  session$setInputs(platform="ALL",mismatches="0",min_bp=0,max_bp=10000,region="ALL",width=620)
  session$flushReact()
  session$setInputs(broader_fit_open=FALSE,snapshot_version="unrelated-marker-version")
  session$flushReact()
  stopifnot(!length(evidence_calls),!length(version_calls))
  session$setInputs(example=1L)
  session$flushReact()
  before_pairs <- result()$pairs
  selected <- tail(before_pairs$pair_id,1L)
  session$setInputs(comparison_pair=list(pair=selected,nonce=1L))
  session$flushReact()
  stopifnot(!length(evidence_calls))
  session$setInputs(broader_fit_open=TRUE)
  session$flushReact()
  stopifnot(grepl("no precomputed score",output$broader_fit$html,fixed=TRUE),
    length(evidence_calls)==1L,nrow(evidence_calls[[1L]]$pair)==1L,
    identical(evidence_calls[[1L]]$pair$pair_id,selected),
    all(c(evidence_calls[[1L]]$pair$forward_id,evidence_calls[[1L]]$pair$reverse_id) %in% evidence_calls[[1L]]$components$primer_id),
    identical(before_pairs,result()$pairs),!length(version_calls))
  # The common package preserves explicit user taxonomy separately from the
  # original NCBI source-template metadata and includes both taxonomic tables.
  ids <- result()$templates$template_id
  taxonomy_csv <- paste0("template_id,family\n",ids[1L],",My reviewed & supplied family\n")
  user_rows <- animal_fit_parse_taxonomy_csv(taxonomy_csv,ids)
  callback_report(animal_fit_data(result(),"family",user_taxonomy=user_rows))
  session$flushReact()
  annotated_package <- output$download_package
  annotated_html <- paste(readLines(output$download_table,warn=FALSE),collapse="\n")
  stopifnot(grepl("My reviewed &amp; supplied family",annotated_html,fixed=TRUE),
    grepl("user_provided_metadata",annotated_html,fixed=TRUE))
  annotated_directory <- tempfile("annotated-evidence-")
  dir.create(annotated_directory)
  annotated_files <- utils::unzip(annotated_package,list=TRUE)$Name
  stopifnot(all(c("taxonomic-fit.csv","taxonomic-template-evidence.csv") %in% annotated_files))
  utils::unzip(annotated_package,exdir=annotated_directory)
  original_metadata <- utils::read.csv(file.path(annotated_directory,"source-template-metadata.csv"),stringsAsFactors=FALSE)
  annotated_metadata <- utils::read.csv(file.path(annotated_directory,"taxonomic-template-evidence.csv"),stringsAsFactors=FALSE)
  stopifnot(all(original_metadata$taxonomy_status=="source_taxid_verified"),
    all(annotated_metadata$taxonomy_status=="user_provided_metadata"),
    all(annotated_metadata$taxonomy_source_sha256==user_rows$taxonomy_source_sha256),
    all(annotated_metadata$taxonomy_version=="session_metadata"))
  unlink(annotated_directory,recursive=TRUE)
})
# Pin one reference case per marker before refining either detailed map.
source("R/data_layer.R")
source("R/fungal_versions.R")
source("R/fungal_explorer.R")
source("R/fungal_primer_atlas.R")
source("R/fungal_primer_overview.R")
source("R/primer_detail_its.R")
source("R/primer_detail_server.R")
source("R/primer_detail_ui.R")
source("R/primer_explore_ui.R")
# The surrounding Evidence stage controls visibility. A hidden attribute on
# the disclosure would prevent users from ever setting detail_open.
detail_ui <- xml2::read_html(as.character(primerDetailUI("explore")))
detail_summary <- xml2::xml_find_all(detail_ui,
  '//details[@id="explore-detail_panel" and not(@hidden) and not(@open)]/summary')
stopifnot(length(detail_summary)==1L, grepl("Detailed map",xml2::xml_text(detail_summary),fixed=TRUE))
guided_ui <- as.character(primerExploreUI("guided", guided=TRUE))
guided_stages <- vapply(c("overview","compare","evidence"),function(stage)
  regexpr(paste0('data-explore-stage="',stage,'"'),guided_ui,fixed=TRUE)[1L],integer(1))
stopifnot(all(guided_stages>0L),all(diff(guided_stages)>0L),
  regexpr('id="guided-platform"',guided_ui,fixed=TRUE)[1L]<guided_stages[2L],
  regexpr('<div id="guided-amplicon_map">',guided_ui,fixed=TRUE)[1L]>guided_stages[2L],
  regexpr('aria-controls="guided-overview-measurements-panel"',guided_ui,fixed=TRUE)[1L]>guided_stages[1L],
  regexpr('aria-controls="guided-overview-measurements-panel"',guided_ui,fixed=TRUE)[1L]<guided_stages[2L],
  regexpr('aria-controls="guided-map-measurements-panel"',guided_ui,fixed=TRUE)[1L]>guided_stages[2L],
  regexpr('aria-controls="guided-map-measurements-panel"',guided_ui,fixed=TRUE)[1L]<guided_stages[3L],
  regexpr('id="guided-comparison"',guided_ui,fixed=TRUE)[1L]<guided_stages[3L],
  regexpr('id="guided-pair_inspector"',guided_ui,fixed=TRUE)[1L]>guided_stages[3L])
reference_snapshot <- fungal_read_snapshot("v3-c6fa87f256e1", remote=FALSE)
reference_marker <- shiny::reactiveVal("ITS_FUNGAL")
reference_group <- shiny::reactiveVal("FUNGI")
shiny::testServer(primerExploreServer, args=list(marker=reference_marker, target_group=reference_group,
  fungal_snapshot=function() reference_snapshot, fungal_components=fungal_catalog(),detailed_map=TRUE,guided=TRUE), {
  choose_component <- function(name, direction, source=NULL) {
    rows <- catalog()
    matches <- rows$primer_name==name & rows$direction==direction
    if(!is.null(source)) matches <- matches & rows$source_key==source
    id <- rows$primer_id[matches]
    stopifnot(length(id)==1L)
    id
  }
  coordinate_product <- function() {
    products <- result()$products
    products[products$template_id==selected_reference(), , drop=FALSE]
  }

  session$setInputs(reference="PZ276773.1", region="ITS", mismatches="2", width=620,
    forward=character(), reverse=character())
  session$setInputs(forward=choose_component("ITS1", "forward"), reverse=choose_component("ITS4", "reverse"))
  session$setInputs(overview_width=320)
  glyphs <- xml2::xml_find_all(xml2::read_html(output$overview$html),'//g[@data-primer-id]')
  site_rows <- xml2::xml_find_all(xml2::read_html(output$overview_measurements$html),'//tr[@data-primer-id]')
  stopifnot(length(glyphs)>0L,setequal(xml2::xml_attr(glyphs,"data-primer-id"),xml2::xml_attr(site_rows,"data-primer-id")),
    grepl("PZ276773.1",output$overview_measurements$html,fixed=TRUE))
  stopifnot(identical(result()$pairs$pair_label, "ITS1 + ITS4"), nrow(templates())==21L,
    all(templates()$version=="v3-c6fa87f256e1"), identical(selected_reference(), "PZ276773.1"),
    all(domain()==c(6570L,10126L)),
    grepl("643[[:space:]]+bp with primers",output$comparison$html),
    grepl("604[[:space:]]+bp between sites",output$comparison$html))
  fungi <- coordinate_product()
  stopifnot(fungi$status=="exact_product", fungi$forward_start==7542L, fungi$forward_end==7560L,
    fungi$reverse_start==8165L, fungi$reverse_end==8184L,
    fungi$amplicon_bp==643L, fungi$internal_bp==604L)
  fungal_pair <- result()$pairs$pair_id
  chart <- xml2::read_html(output$map$html)
  lane <- xml2::xml_find_first(chart, sprintf('//svg//g[@data-pair-id="%s"]',fungal_pair))
  stopifnot(identical(xml2::xml_attr(lane,"data-product-bp"),"643"),
    grepl("ITS1 + ITS4",xml2::xml_text(lane),fixed=TRUE),
    grepl("643 bp",xml2::xml_text(lane),fixed=TRUE),
    grepl("604 bp",xml2::xml_text(lane),fixed=TRUE),
    grepl("PZ276773.1",output$map$html,fixed=TRUE))
  # The first LSU copy is far from this product. Keep the selected ruler
  # and retain the actual coordinates in the out-of-window row.
  session$setInputs(region="landmark:28S_FEATURE_1")
  chart <- xml2::read_html(output$map$html)
  outside <- xml2::xml_find_first(chart, sprintf('//svg//g[@data-pair-id="%s"]',fungal_pair))
  stopifnot(all(domain()==c(1L,3182L)), xml2::xml_attr(outside,"data-window-state")=="outside",
    xml2::xml_attr(outside,"data-start-bp")=="7542", xml2::xml_attr(outside,"data-end-bp")=="8184",
    grepl("1–3182 bp shown",output$map$html,fixed=TRUE),
    grepl("Outside this bp window",output$comparison$html,fixed=TRUE))
  session$setInputs(region="ITS")
  session$setInputs(comparison_pair=list(pair=fungal_pair,nonce=1L),max_bp=1)
  stopifnot(!nrow(comparison_rows()),!settings$eligible_only,
    identical(inspect_pair(),fungal_pair),nrow(result()$templates)==21L,
    grepl("No selected pair has a product in this range",output$map$html,fixed=TRUE),
    grepl("643[[:space:]]+bp including both primer sites",output$pair_inspector$html))
  session$setInputs(max_bp=10000)
  session$setInputs(detail_open=TRUE,detail_mode="amplicons",detail_width=620)
  amplicons <- output$detail_map$html
  session$setInputs(detail_mode="sites")
  sites <- output$detail_map$html
  for(html in list(amplicons,sites)) stopifnot(
    grepl('data-domain-start="6570"',html,fixed=TRUE),
    grepl('data-domain-end="10126"',html,fixed=TRUE),
    grepl('data-parent-landmark="28S_FEATURE_9"',html,fixed=TRUE))
  stopifnot(grepl('class="primer-detail-product"',amplicons,fixed=TRUE),
    grepl('data-start-bp="7542"',sites,fixed=TRUE))
  session$setInputs(reference="PZ962702.1",region="LSU",platform="ILLUMINA_BAND",min_bp=100,max_bp=850,
    eligible_only=TRUE,all_sites=TRUE)

  reference_marker("COI")
  reference_group("ARTHROPODS")
  session$setInputs(reference="NC_001322.1_COX1", region="ALL", mismatches="2")
  stopifnot(settings$platform=="ALL", settings$min_bp==0, settings$max_bp==10000,
    !settings$eligible_only,!settings$all_sites)
  session$setInputs(forward=character(), reverse=character())
  session$setInputs(forward=choose_component("LCO1490", "forward", "folmer1994"),
    reverse=choose_component("HCO2198", "reverse", "folmer1994"))
  coi <- coordinate_product()
  stopifnot(identical(result()$pairs$pair_label, "LCO1490 + HCO2198"), nrow(templates())==1L,
    identical(selected_reference(), "NC_001322.1_COX1"),
    coi$status=="one_eligible_site", is.na(coi$amplicon_bp),
    coi$reverse_start==700L, coi$reverse_end==725L)

  session$setInputs(mismatches="3")
  coi <- coordinate_product()
  stopifnot(coi$status=="mismatch_product", coi$forward_start==17L, coi$forward_end==41L,
    coi$forward_mismatches==3L, coi$forward_terminal_5_mismatches==0L,
    coi$reverse_start==700L, coi$reverse_end==725L, coi$reverse_mismatches==0L,
    coi$internal_bp==658L, coi$amplicon_bp==709L,
    grepl("658[[:space:]]+bp between primer sites",output$pair_inspector$html),
    grepl("709[[:space:]]+bp including both primer sites",output$pair_inspector$html))
  coi_pair <- result()$pairs$pair_id
  session$setInputs(comparison_pair=list(pair=coi_pair,nonce=2L),platform="PACBIO",max_bp=900)

  reference_marker("ITS_FUNGAL")
  reference_group("FUNGI")
  session$flushReact()
  stopifnot(identical(selected_reference(),"PZ962702.1"),identical(selected_region(),"LSU"),
    identical(inspect_pair(),fungal_pair),settings$platform=="ILLUMINA_BAND",max_mismatches()==2L,
    settings$min_bp==100,settings$max_bp==850,settings$eligible_only,settings$all_sites,
    grepl("452–500 bp",output$result_status$html,fixed=TRUE))

  reference_marker("COI")
  reference_group("ARTHROPODS")
  session$flushReact()
  stopifnot(identical(selected_reference(),"NC_001322.1_COX1"),identical(selected_region(),"ALL"),
    identical(inspect_pair(),coi_pair),max_mismatches()==3L,settings$platform=="PACBIO",
    settings$min_bp==0,settings$max_bp==900,!settings$eligible_only,!settings$all_sites)

  reference_marker("ITS_FUNGAL")
  reference_group("FUNGI")
  session$flushReact()
  session$setInputs(reference="FJ430740.1",region="ITS",platform="ALL",eligible_only=FALSE,
    min_bp=0,max_bp=10000,forward=shiny::isolate(state$forward),reverse=shiny::isolate(state$reverse))
  session$setInputs(forward=choose_component("gITS7","forward"),reverse=choose_component("LF340","reverse"))
  stopifnot(identical(selected_reference(),"FJ430740.1"), result()$pairs$pair_label=="gITS7 + LF340")
  gap <- coordinate_product()
  stopifnot(gap$status=="exact_product", gap$forward_start==2134L, gap$reverse_end==2810L,
    gap$amplicon_bp==677L, gap$internal_bp==641L, gap$length_status=="unknown_source_gap",
    is.na(gap$physical_length_bp), !gap$passes_length_filter, gap$source_gap_intervals=="2403..2502")
  map <- xml2::read_html(output$map$html)
  gap_lane <- xml2::xml_find_first(map, '//svg//g[@data-length-status="unknown_source_gap"]')
  stopifnot(xml2::xml_attr(gap_lane,"data-product-bp")=="677",is.na(xml2::xml_attr(gap_lane,"data-platform-tier")),
    grepl("Physical length and platform fit unresolved",output$comparison$html,fixed=TRUE))
  session$setInputs(detail_reference="FJ430740.1",detail_region="ITS",detail_pair=gap$pair_id,
    detail_mode="amplicons")
  stopifnot(grepl("677 encoded bp",output$detail_map$html,fixed=TRUE),
    grepl("Physical length and platform fit are unresolved",output$detail_map$html,fixed=TRUE))
  csv <- utils::read.csv(output$download_results, na.strings="")
  csv <- csv[csv$template_id=="FJ430740.1",,drop=FALSE]
  stopifnot(nrow(csv)==1L,csv$amplicon_bp==677L,csv$length_status=="unknown_source_gap",
    is.na(csv$planning_platform_tier),!csv$passes_length_filter)
  session$setInputs(platform="PACBIO")
  stopifnot(!nrow(map_data()$rows), !coordinate_product()$passes_length_filter)

})
plant_marker <- shiny::reactiveVal("ITS_PLANT")
plant_group <- shiny::reactiveVal("PLANTS")
shiny::testServer(primerExploreServer,args=list(marker=plant_marker,target_group=plant_group,guided=TRUE),{
  session$setInputs(mismatches="2",region="ALL",width=850,platform="ALL",min_bp=0,max_bp=10000)
  session$flushReact()
  stopifnot(nrow(catalog())==27L,nrow(overview_sites()$sites)==27L,
    sum(catalog()$direction=="forward")==15L,
    identical(annotations()$label,c("18S / SSU (partial)","ITS1","5.8S","ITS2","25S / LSU (partial)")),
    nrow(templates())==1L,templates()$target_group=="PLANTS",
    templates()$accession_version=="X52320.1",templates()$version=="plant-starter-v1",
    nchar(templates()$sequence)==1100L,templates()$source_start==1L,templates()$source_end==1100L,
    !any(primer_mixer_templates(target_group="METAZOA")$target_group=="PLANTS"))
  session$setInputs(example=1L)
  session$flushReact()
  stopifnot(length(forward())==1L,length(reverse())==1L,
    result()$pairs$pair_label=="ITS-3p62plF1 + ITS-4unR1",
    result()$pairs$evidence_status=="documented_pair",
    result()$products$amplicon_bp==345L,result()$products$internal_bp==303L,
    grepl("Paper in silico",output$overview_measurements$html,fixed=TRUE),
    grepl("https://doi.org/10.1016/",output$overview_measurements$html,fixed=TRUE))
  original <- forward()
  session$setInputs(primer_click=list(id=original,nonce=1L))
  session$flushReact()
  stopifnot(!length(forward()),length(reverse())==2L,
    any(catalog()$catalog_origin[catalog()$primer_id %in% reverse()]=="derived_reverse_complement"))
  alternate <- catalog()$primer_id[catalog()$primer_name=="ITS-D"]
  session$setInputs(primer_click=list(id=alternate,nonce=2L))
  session$flushReact()
  stopifnot(nrow(result()$pairs)>0L,all(result()$pairs$evidence_status=="newly_assembled_candidate"))
})
message("Shared primer exploration passed: combination selection, reference geometry, marker context, raw FASTA and reverse-complement clicks.")
