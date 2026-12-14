primerExploreServer <- function(id, marker, target_group, fungal_snapshot=NULL, root=".", on_evidence=NULL, on_version=NULL, taxonomic_report=NULL, broad_fit=NULL, fungal_components=NULL, detailed_map=FALSE, guided=FALSE,
  alignment_provider=NULL, alignment_citations=NULL, fungal_opening_reference=NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    base_catalog <- primer_mixer_catalog(root,fungal_components)
    state <- shiny::reactiveValues(key=NULL, forward=character(), reverse=character(),
      custom=data.frame(), supplied=NULL, cache=list(), message="", message_error=FALSE)
    defaults <- list(reference=NULL, region=NULL, mismatches="2", platform="ALL",
      min_bp=0, max_bp=10000, eligible_only=FALSE, all_sites=FALSE)
    settings <- do.call(shiny::reactiveValues,defaults)
    pending <- new.env(parent=emptyenv())
    focused_pair <- shiny::reactiveVal(NULL)
    ack <- new.env(parent=emptyenv()); ack$forward <- ack$reverse <- NULL
    context <- shiny::reactive(paste(target_group(), marker(), sep="::"))
    active_marker <- shiny::reactive({ shiny::req(marker()); as.character(marker()) })
    catalog <- shiny::reactive({
      rows <- base_catalog[base_catalog$marker_id==active_marker(),,drop=FALSE]
      if(!nrow(rows) && !nrow(state$custom)) return(rows)
      .primer_mixer_bind(list(rows,state$custom))
    })
    selection <- function(role) intersect(state[[role]],catalog()$primer_id[catalog()$direction==role])
    forward <- shiny::reactive(selection("forward"))
    reverse <- shiny::reactive(selection("reverse"))
    sync <- function() {
      rows <- shiny::isolate(catalog())
      for(role in c("forward","reverse")) {
        own <- rows[rows$direction==role,,drop=FALSE]
        scope <- ifelse(nzchar(own$target_scope),paste0(" · ",own$target_scope),"")
        labels <- if(nrow(own)) paste0(own$primer_name,scope," · ",own$source_sequence) else character()
        chosen <- intersect(shiny::isolate(state[[role]]),own$primer_id)
        state[[role]] <- chosen
        previous <- shiny::isolate(input[[role]]) %||% character()
        ack[[role]] <- if(setequal(previous,chosen)) NULL else chosen
        shiny::updateSelectizeInput(session,role,choices=stats::setNames(own$primer_id,labels),selected=chosen,server=FALSE)
      }
    }
    # Keep the server's context authoritative while the browser acknowledges
    # updates to inputs whose IDs are shared by every marker.
    expect_control <- function(name,value) {
      previous <- shiny::isolate(input[[name]])
      pending[[name]] <- if(!identical(previous,value)) list(previous=previous) else NULL
    }
    for(name in names(defaults)) local({
      control <- name
      shiny::observeEvent(input[[control]], {
        value <- input[[control]]
        if(!is.null(pending[[control]]) && identical(value,pending[[control]]$previous)) return()
        pending[[control]] <- NULL
        settings[[control]] <- value
      })
    })
    shiny::observeEvent(context(), {
      switching <- !is.null(shiny::isolate(state$key))
      if(switching) {
        previous <- shiny::isolate(state$cache)
        previous[[shiny::isolate(state$key)]] <- shiny::isolate(list(
          forward=state$forward,reverse=state$reverse,custom=state$custom,supplied=state$supplied,
          pair=focused_pair(),settings=shiny::reactiveValuesToList(settings)))
        state$cache <- previous
      }
      saved <- shiny::isolate(state$cache[[context()]])
      state$key <- context()
      focused_pair(saved$pair)
      state$forward <- if(is.null(saved)) character() else saved$forward
      state$reverse <- if(is.null(saved)) character() else saved$reverse
      state$custom <- if(is.null(saved)) data.frame() else saved$custom
      state$supplied <- if(is.null(saved)) NULL else saved$supplied
      state$message <- ""
      if(switching) {
        restored <- saved$settings %||% defaults
        for(name in names(defaults)) {
          settings[[name]] <- restored[[name]]
          expect_control(name,restored[[name]])
        }
        for(name in c("mismatches","platform"))
          shiny::updateSelectInput(session,name,selected=restored[[name]])
        for(name in c("min_bp","max_bp"))
          shiny::updateNumericInput(session,name,value=restored[[name]])
        for(name in c("eligible_only","all_sites"))
          shiny::updateCheckboxInput(session,name,value=restored[[name]])
      }
      sync()
    },priority=100,ignoreInit=FALSE)
    for(role in c("forward","reverse")) local({
      assigned <- role
      shiny::observeEvent(input[[assigned]], {
        values <- input[[assigned]]
        if(is.null(values)) values <- character()
        expected <- ack[[assigned]]
        if(!is.null(expected)) {
          if(!setequal(values,expected)) return()
          ack[[assigned]] <- NULL
        }
        rows <- catalog()
        state[[assigned]] <- head(intersect(values,rows$primer_id[rows$direction==assigned]),5L)
      },ignoreInit=TRUE,ignoreNULL=FALSE)
    })
    snapshot <- shiny::reactive({
      if(is.null(fungal_snapshot) || !(active_marker()=="ITS_FUNGAL" ||
          (target_group()=="FUNGI" && active_marker() %in% c("18S","28S")))) return(NULL)
      fungal_snapshot()
    })
    fungal_source_records <- shiny::reactive(primer_detail_its_frozen_records(snapshot(), root))
    frozen_fungal_rDNA <- shiny::reactive(active_marker()=="ITS_FUNGAL" &&
      is.null(state$supplied) && !is.null(snapshot()))
    raw_fungal_reference <- function(id, region="ITS") {
      primer_detail_its_reference(snapshot(),id,region,records=fungal_source_records())
    }
    fungal_reference <- shiny::reactive({
      if(frozen_fungal_rDNA() && length(selected_reference()))
        raw_fungal_reference(selected_reference(),selected_region())
    })
    pinned_templates <- shiny::reactive({
      if(target_group()=="FUNGI" && active_marker() %in% c("18S","28S") && !is.null(snapshot()))
        return(primer_mixer_fungal_templates(snapshot(),active_marker()))
      if(active_marker()=="ITS_FUNGAL" && !is.null(snapshot())) {
        data <- snapshot(); taxonomy <- data$taxonomy
        ids <- names(data$sequences)
        tax <- taxonomy[match(ids,taxonomy$accession),,drop=FALSE]
        rows <- data.frame(template_id=ids, sequence=unname(unlist(data$sequences,use.names=FALSE)),
          marker_id="ITS_FUNGAL",organism=as.character(tax$organism),
          source_url=paste0("https://www.ncbi.nlm.nih.gov/nuccore/",ids),version=data$manifest$id,
          target_group="FUNGI",source_status="Frozen NCBI rDNA snapshot",stringsAsFactors=FALSE)
        rows <- cbind(rows,tax[,intersect(names(tax),c(.animal_fit_ranks,"taxid","taxonomy_source_sha256")),drop=FALSE])
        rows$taxonomy_status <- ifelse(is.na(tax$accession),"unresolved_or_unsourced_metadata","frozen_NCBI_taxonomy")
        rows$taxonomy_version <- data$manifest$id
        taxid <- .primer_mixer_text(tax$taxid)
        rows$taxonomy_source_url <- ifelse(nzchar(taxid),
          paste0("https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=",taxid),"")
        return(rows)
      }
      group <- target_group()
      if(group %in% c("ALL","METAZOA")) return(primer_mixer_templates(root,active_marker(),"ALL"))
      primer_mixer_templates(root,active_marker(),group)
    })
    templates <- shiny::reactive({
      if(!is.null(state$supplied)) state$supplied else pinned_templates()
    })
    selected_reference <- shiny::reactive({
      rows <- templates()
      if(!nrow(rows)) return(NULL)
      value <- settings$reference
      if(length(value)==1L && value %in% rows$template_id) return(value)
      if(active_marker()=="ITS_FUNGAL" && is.null(state$supplied) && !is.null(snapshot())) {
        preferred <- if (is.null(fungal_opening_reference)) {
          fungal_primer_overview_default_accession(snapshot())
        } else fungal_opening_reference()
        if(preferred %in% rows$template_id) return(preferred)
      }
      if(target_group()=="FUNGI" && active_marker() %in% c("18S","28S") && is.null(state$supplied) && "partial" %in% names(rows))
        return(rows$template_id[order(rows$partial %in% TRUE,-nchar(rows$sequence))][1L])
      if(target_group()=="FISH" && active_marker()=="18S" && is.null(state$supplied)) {
        predicted <- if("source_status" %in% names(rows)) grepl("model|predicted",rows$source_status,ignore.case=TRUE) else rep(FALSE,nrow(rows))
        return(rows$template_id[order(predicted,-nchar(rows$sequence))][1L])
      }
      rows$template_id[1L]
    })
    shiny::observeEvent(list(context(),templates()), {
      rows <- templates()
      predicted <- if("source_status" %in% names(rows)) grepl("MODEL",rows$source_status) else rep(FALSE,nrow(rows))
      partial <- if("partial" %in% names(rows)) rows$partial %in% TRUE else rep(FALSE,nrow(rows))
      labels <- if(nrow(rows)) paste0(rows$organism," · ",rows$template_id,
        ifelse(predicted," · predicted model",""),ifelse(partial," · partial","")) else character()
      selected <- shiny::isolate(selected_reference())
      expect_control("reference",selected)
      shiny::updateSelectInput(session,"reference",choices=stats::setNames(rows$template_id,labels),selected=selected)
    },ignoreInit=FALSE)
    shiny::observeEvent(input$use_fasta, {
      tryCatch({
        value <- primer_mixer_parse_fasta(input$fasta,active_marker())
        if(!nrow(value)) stop("Paste at least one FASTA template first.")
        state$supplied <- value
        shiny::showNotification(paste(nrow(value),"session templates loaded."),type="message")
      },error=function(e) shiny::showNotification(conditionMessage(e),type="error",duration=8))
    })
    shiny::observeEvent(input$reset_templates,{ state$supplied <- NULL })
    annotations <- shiny::reactive({
      id <- selected_reference(); rows <- templates()
      if(is.null(id)) return(data.frame())
      if(frozen_fungal_rDNA()) {
        reference <- fungal_reference()
        return(.primer_mixer_bind(list(reference$landmarks,reference$gap_landmarks)))
      }
      if(!is.null(state$supplied)) return(data.frame(label="Supplied sequence · marker assigned by user",
        start=1L,end=nchar(rows$sequence[match(id,rows$template_id)]),stringsAsFactors=FALSE))
      if(active_marker()=="ITS_PLANT") {
        own <- .primer_mixer_read_starter_csv(file.path(root,"data/pinned/PLANT_STARTER/v1/landmarks.csv"))
        partial <- grepl("partial",own$boundary_status)
        own$label[partial] <- paste0(own$label[partial]," (partial)")
        return(own[own$template_id==id,,drop=FALSE])
      }
      if(target_group()=="FUNGI" && active_marker() %in% c("18S","28S") && !is.null(snapshot()) &&
          all(c("source_start","source_end","accession_version") %in% names(rows))) {
        row <- rows[rows$template_id==id,,drop=FALSE]
        gene <- data.frame(landmark_id="extracted_interval",label=paste(active_marker(),"source interval",if(isTRUE(row$partial)) "· partial" else ""),
          start=1L,end=nchar(row$sequence),landmark_type="gene",source_note=row$source_note,stringsAsFactors=FALSE)
        source <- snapshot(); parent <- row$accession_version
        own <- .fungal_atlas_landmarks(source,parent,nchar(source$sequences[[parent]]))
        own <- own[own$is_domain & own$end>=row$source_start & own$start<=row$source_end,,drop=FALSE]
        if(nrow(own)) {
          own$parent_start <- own$start; own$parent_end <- own$end
          own$start <- pmax(own$start,row$source_start)-row$source_start+1L
          own$end <- pmin(own$end,row$source_end)-row$source_start+1L
          own$label <- paste0(own$label,ifelse(own$parent_start<row$source_start | own$parent_end>row$source_end," · partial displayed interval",""))
        }
        return(.primer_mixer_bind(list(gene,own)))
      }
      label <- switch(active_marker(),COI="COI / COX1",`12S_MT`="12S rRNA",`18S`="18S rRNA",`28S`="28S rRNA",
        `16S_MT`="Mitochondrial 16S",`16S_PROK`="16S rRNA",active_marker())
      data.frame(label=label,start=1L,end=nchar(rows$sequence[match(id,rows$template_id)]),stringsAsFactors=FALSE)
    })
    region_choices <- shiny::reactive({
      context()
      choices <- c("Full supplied marker"="ALL")
      if(frozen_fungal_rDNA() && length(selected_reference()))
        return(primer_detail_its_region_choices(raw_fungal_reference(selected_reference()),
          shiny::isolate(settings$region)))
      if(target_group()=="FUNGI" && active_marker() %in% c("18S","28S") && is.null(state$supplied)) {
        own <- annotations()
        if(nrow(own) && "landmark_id" %in% names(own)) choices <- c(choices,
          stats::setNames(paste0("landmark:",own$landmark_id),paste0(own$label," · annotated interval")))
      }
      if(active_marker()=="ITS_PLANT" && is.null(state$supplied)) {
        choices <- c("Plant ITS and flanking rDNA"="ALL")
        own <- annotations()
        choices <- c(choices,stats::setNames(paste0("landmark:",own$landmark_id),own$label))
      }
      choices
    })
    selected_region <- shiny::reactive({
      choices <- region_choices()
      current <- settings$region
      if(length(current)==1L && current %in% choices) current else unname(choices[1L])
    })
    shiny::observeEvent(region_choices(), {
      selected <- shiny::isolate(selected_region())
      expect_control("region",selected)
      shiny::updateSelectInput(session,"region",choices=region_choices(),selected=selected)
    })
    domain <- shiny::reactive({
      id <- selected_reference(); rows <- templates()
      if(is.null(id)) return(NULL)
      size <- nchar(rows$sequence[match(id,rows$template_id)])
      region <- selected_region()
      if(frozen_fungal_rDNA()) {
        window <- fungal_reference()$domain
        return(if(length(window)) window else NULL)
      }
      if(!is.null(region) && startsWith(region,"landmark:") && is.null(state$supplied)) {
        own <- annotations(); own <- own[own$landmark_id==sub("^landmark:","",region),,drop=FALSE]
        if(nrow(own)!=1L) return(NULL)
        return(c(max(1,own$start-1000),min(size,own$end+2000)))
      }
      c(1,size)
    })
    max_mismatches <- shiny::reactive({
      value <- suppressWarnings(as.integer(settings$mismatches))
      if(length(value)!=1L || is.na(value)) 0L else value
    })
    length_limits <- shiny::reactive({
      platform <- settings$platform
      ceiling <- switch(platform,ILLUMINA=500,ILLUMINA_BAND=500,PACBIO=2000,NANOPORE=3500,Inf)
      lower <- settings$min_bp; upper <- settings$max_bp
      shiny::validate(shiny::need(is.finite(lower) && is.finite(upper) && lower>=0 && upper>=lower,
        "Choose an increasing, nonnegative product-length range."))
      platform_floor <- if(platform=="ILLUMINA_BAND") 452 else 0
      # An incompatible platform ceiling is an empty product filter, not an
      # invalid search or a change to the underlying template evidence.
      c(lower,upper,ceiling,platform_floor)
    })
    source_gaps <- shiny::reactive({
      if(is.null(snapshot()) || !is.null(state$supplied)) return(NULL)
      primer_detail_its_source_gaps(snapshot(),templates(),fungal_source_records())
    })
    sequence_result <- shiny::reactive({
      primer_mixer_build(catalog(),forward(),reverse(),templates(),active_marker(),
        max_mismatches=max_mismatches(),min_bp=0,max_bp=Inf,source_gaps=source_gaps())
    })
    unfiltered_lengths <- shiny::reactive(settings$platform==defaults$platform &&
      settings$min_bp==defaults$min_bp && settings$max_bp==defaults$max_bp &&
      !isTRUE(settings$eligible_only))
    result <- shiny::reactive({
      limits <- length_limits()
      value <- sequence_result()
      if(nrow(value$products)) {
        bp <- value$products$physical_length_bp
        value$products$passes_length_filter <- !is.na(bp) & bp>=max(limits[c(1,4)]) & bp<=min(limits[2:3])
        value$summary$n_length_eligible <- vapply(value$summary$pair_id,function(pair)
          sum(value$products$passes_length_filter[value$products$pair_id==pair]),integer(1))
      }
      value$settings$show_uncertain_products <- unfiltered_lengths()
      value$settings$min_bp <- limits[1]
      value$settings$max_bp <- limits[2]
      value$settings$platform_ceiling_bp <- limits[3]
      value$settings$platform_floor_bp <- limits[4]
      value
    })
    output$scope <- shiny::renderUI({
      rows <- templates()
      shiny::span(class="atlas-status-chip",if(!is.null(state$supplied)) "Session templates" else "Reference examples",
        " · ",nrow(rows),ngettext(nrow(rows)," template"," templates"))
    })
    output$version_ui <- shiny::renderUI({
      if(is.null(snapshot()) || is.null(on_version) || !is.null(state$supplied)) return(NULL)
      versions <- fungal_read_index(remote=FALSE)
      shiny::selectInput(ns("snapshot_version"),"Frozen fungal reference version",stats::setNames(versions$id,versions$label),selected=snapshot()$manifest$id)
    })
    shiny::observeEvent(input$snapshot_version, {
      if(!is.null(snapshot()) && !is.null(on_version) && input$snapshot_version!=snapshot()$manifest$id)
        on_version(input$snapshot_version)
    },ignoreInit=TRUE)
    output$template_sources <- shiny::renderUI({
      rows <- templates()
      if(!nrow(rows)) return(shiny::p(attr(rows,"unavailable_reason") %||%
        "No marker-matched starter templates are bundled for this target group. Add FASTA templates to investigate it."))
      shiny::tagList(shiny::p(class="atlas-context-line","These are explicit sequence examples, not a representative taxonomic coverage panel. Product coordinates start at base 1 of each extracted or supplied marker. Predicted and partial sources retain those labels."),
        shiny::tags$ul(lapply(seq_len(nrow(rows)),function(i) shiny::tags$li(
          if(nzchar(rows$source_url[i])) shiny::tags$a(href=rows$source_url[i],target="_blank",rel="noopener",rows$template_id[i]) else rows$template_id[i],
          " · ",rows$organism[i]," · ",nchar(rows$sequence[i])," bp · ",rows$version[i],
          if("source_status" %in% names(rows)) paste0(" · ",rows$source_status[i]),
          if("partial" %in% names(rows) && isTRUE(rows$partial[i])) " · partial source record"))))
    })
    site_data <- shiny::reactive({
      id <- selected_reference(); rows <- templates()
      if(is.null(id)) return(data.frame())
      components <- catalog()
      components <- components[nchar(components$sequence)>=8L & nchar(components$sequence)<=120L,,drop=FALSE]
      own <- rows[rows$template_id==id,,drop=FALSE]
      limit <- max(1L,min(500L,floor(2500000/nchar(own$sequence))))
      n_total <- nrow(components)
      if(n_total>limit) {
        selected <- which(components$primer_id %in% c(forward(),reverse()))
        chosen <- unique(c(selected,seq_len(n_total)))
        components <- components[head(chosen,limit),,drop=FALSE]
      }
      sites <- primer_mixer_sites(components,own,active_marker(),max_mismatches(),source_gaps=source_gaps())
      attr(sites,"scan_notice") <- if(n_total>limit) paste0("Overview search is limited to ",nrow(components),
        " of ",n_total," components on this long template, including your selected primers. The full catalog remains searchable below.") else ""
      sites
    })
    overview_sites <- shiny::reactive({
      shiny::req(selected_reference(),domain())
      sites <- site_data(); scan_notice <- attr(sites,"scan_notice"); rows <- catalog()
      sites <- sites[sites$status %in% c("exact_site","mismatch_site"),,drop=FALSE]
      sites$primer_name <- rows$primer_name[match(sites$primer_id,rows$primer_id)]
      sites$match_type <- sites$status
      variants <- rows[rows$catalog_origin=="derived_reverse_complement",,drop=FALSE]
      active_variants <- variants[variants$primer_id %in% c(forward(),reverse()),,drop=FALSE]
      if(nrow(variants)) sites <- sites[!sites$primer_id %in% variants$primer_id | sites$primer_id %in% active_variants$primer_id,,drop=FALSE]
      if(nrow(active_variants)) sites <- sites[!sites$primer_id %in% active_variants$parent_primer_id,,drop=FALSE]
      sites <- sites[sites$end>=domain()[1] & sites$start<=domain()[2],,drop=FALSE]
      n_sites <- nrow(sites)
      per_direction <- if((input$width %||% 650)<800) 5L else 7L
      if(active_marker()!="ITS_PLANT" && !isTRUE(settings$all_sites) && n_sites>2L*per_direction) {
        picked <- unlist(lapply(c("forward","reverse"),function(role) {
          indices <- which(sites$direction==role)
          indices <- indices[order(sites$start[indices],sites$primer_name[indices])]
          if(length(indices)>per_direction) indices[unique(round(seq(1,length(indices),length.out=per_direction)))] else indices
        }))
        picked <- unique(c(picked,which(sites$primer_id %in% c(forward(),reverse()))))
        sites <- sites[picked,,drop=FALSE]
      }
      list(sites=sites,total=n_sites,scan_notice=scan_notice)
    })
    overview_chart <- shiny::reactive({
      id <- selected_reference()
      if(is.null(id)) return(shiny::div(class="callout",attr(templates(),"unavailable_reason") %||%
        "Add FASTA templates below to draw this marker and test combinations."))
      if(is.null(domain())) return(shiny::div(class="callout","This template has no verified boundary for the selected region. Choose another region or template."))
      shown <- overview_sites()
      marker_label <- switch(active_marker(),ITS_FUNGAL="Fungal rDNA",ITS_PLANT="Plant nuclear ITS",`12S_MT`="Mitochondrial 12S",
        `16S_MT`="Mitochondrial 16S",`16S_PROK`="16S rRNA",active_marker())
      shiny::tagList(primer_site_overview(shown$sites,id,nchar(templates()$sequence[match(id,templates()$template_id)]),
        marker_label,click_input=ns("primer_click"),selected_forward=forward(),selected_reverse=reverse(),
        viewport_width=input$overview_width %||% input$width %||% 650,annotations=annotations(),domain=domain(),
        fungal_evidence=frozen_fungal_rDNA()),
        if(frozen_fungal_rDNA()) primer_detail_its_source_ui(fungal_reference()),
        shiny::p(class="atlas-context-line",nrow(shown$sites)," of ",shown$total," uniquely placed primers shown in this region. Search the full catalog below.",
          if(shown$total==0L) " No unique sites meet the current sequence-match setting; this does not establish PCR failure."),
        if(nzchar(shown$scan_notice %||% "")) shiny::p(class="atlas-context-line",shown$scan_notice))
    })
    output$overview <- shiny::renderUI(overview_chart())
    if(guided) output$overview_measurements <- shiny::renderUI({
      id <- selected_reference()
      window <- domain()
      if(is.null(id) || is.null(window)) return(shiny::p(class="atlas-context-line",
        "Choose a coordinate template and region to see primer positions."))
      sites <- overview_sites()$sites
      template <- templates()[match(id,templates()$template_id),,drop=FALSE]
      source_link <- function(url,label) {
        if(nzchar(url)) shiny::tags$a(href=url,target="_blank",rel="noopener noreferrer",label) else label
      }
      heading <- shiny::p(class="atlas-context-line","Binding sites on ",
        source_link(.primer_mixer_text(template$source_url),id),
        if(nzchar(.primer_mixer_text(template$version))) paste0(" · ",template$version))
      if(!nrow(sites)) return(shiny::tagList(heading,shiny::p("No uniquely placed primer sites in this view.")))
      sites <- sites[order(match(sites$direction,c("forward","reverse")),sites$start,sites$primer_name),,drop=FALSE]
      oligos <- catalog()
      oligos <- oligos[match(sites$primer_id,oligos$primer_id),,drop=FALSE]
      shiny::tagList(heading,shiny::tags$table(class="primer-measurements-table",
        shiny::tags$thead(shiny::tags$tr(shiny::tags$th(scope="col","Primer and binding site"),
          shiny::tags$th(scope="col","Oligo source"))),
        shiny::tags$tbody(lapply(seq_len(nrow(sites)),function(i) {
          site <- sites[i,,drop=FALSE]
          oligo <- oligos[i,,drop=FALSE]
          cite <- .primer_mixer_text(oligo$citation)
          if(!nzchar(cite)) cite <- if(identical(oligo$catalog_origin,"custom_session_input")) "Session input" else "Source unavailable"
          shiny::tags$tr(`data-primer-id`=site$primer_id,shiny::tags$th(scope="row",
            shiny::span(class="primer-measurements-name",site$primer_name),
            shiny::span(class="primer-measurements-line",tools::toTitleCase(site$direction),
              " · ",paste0(format(site$start,big.mark=","),"–",format(site$end,big.mark=",")," bp")),
            shiny::span(class="primer-measurements-line",
              if(site$status=="exact_site") "Exact match" else "Match with substitutions",
              if(site$start<window[1L] || site$end>window[2L]) " · partly in view")),
            shiny::tags$td(source_link(.primer_mixer_text(oligo$source_url),cite),
              if(active_marker()=="ITS_PLANT" && oligo$catalog_origin=="plant_assay_catalog")
                shiny::tagList(
                  shiny::div(class="primer-measurements-line",
                    source_link(if(nzchar(.primer_mixer_text(oligo$original_reference_doi)))
                      paste0("https://doi.org/",oligo$original_reference_doi) else "",
                      .primer_mixer_text(oligo$original_reference))),
                  shiny::div(class="primer-measurements-line",
                    title=oligo$distance_basis,
                    "Table 1 offset ",oligo$distance_to_its_from_3prime_bp," bp from primer 3′ to ITS"),
                  shiny::div(class="primer-measurements-line",title=oligo$evidence_note,
                    "Paper in silico ",if(isTRUE(oligo$evaluated_in_silico)) "✓" else "—",
                    " · in vitro ",if(isTRUE(oligo$evaluated_in_vitro)) "✓" else "—"),
                  if(oligo$primer_name=="58SPL") shiny::div(class="primer-measurements-line",
                    "Table 3 reports experimental testing despite Table 1’s flag."))))
        }))))
    })
    output$selection_count <- shiny::renderUI({
      total <- length(forward()) * length(reverse())
      shiny::span(class="atlas-status-chip",length(forward())," forward × ",length(reverse()),
        " reverse = ",total,ngettext(total," combination"," combinations"))
    })
    output$study_context <- shiny::renderUI({
      if(active_marker()!="ITS_PLANT") return(NULL)
      shiny::p(class="atlas-context-line","27 primers from ",
        shiny::tags$a(href="https://doi.org/10.3897/mbmg.5.68155",target="_blank",rel="noopener",
          "Kolter & Gemeinholzer (2021)"),". Their study recommends ITS-3p62plF1 + ITS-4unR1 for ITS2.",
        " Click primer labels to select or reverse them. Load an example to start with the recommended pair.")
    })
    shiny::observeEvent(input$clear,{
      state$forward <- state$reverse <- character()
      focused_pair(NULL)
      sync()
    })
    load_example <- function() {
      rows <- catalog(); group <- target_group()
      preferred <- switch(active_marker(),
        `12S_MT`=if(group=="BIRDS") list(f=c("MiBird-U-F","BirT-F"),r=c("MiBird-U-R","BirT-R")) else
          list(f=c("MiFish-U-F","MiFish-E-F","L1848 / teleo_F","12S-V5f"),r=c("MiFish-U-R","MiFish-E-R","H1913 / teleo_R","12S-V5r")),
        COI=if(group=="FISH") list(f=c("FishF1","FishF2","coi.175f"),r=c("FishR1","FishR2","coi.226r")) else if(group=="BIRDS")
          list(f=c("BirdF1"),r=c("BirdR1","BirdR2","BirdR3")) else
          list(f=c("mlCOIintF","BF2","fwhF2"),r=c("Fol-degen-rev","BR2","fwhR2n")),
        `18S`=list(f=c("TAReuk454FWD1","1380F","1389F"),r=c("TAReukREV3","1510R")),
        `28S`=if(group=="ARTHROPODS") list(f=c("D2F"),r=c("D3R")) else list(f=c("C1′"),r=c("C2")),
        ITS_PLANT=list(f="ITS-3p62plF1",r="ITS-4unR1"),
        ITS_FUNGAL=list(f=c("NS5","ITS1","ITS1F","ITS3","fITS7"),r=c("ITS2","ITS4","ITS4B1","LR3","LR7")),list(f=character(),r=character()))
      choose <- function(role,names) {
        own <- rows[rows$direction==role,,drop=FALSE]
        ids <- unlist(lapply(names,function(name) head(own$primer_id[own$primer_name==name],1L)),use.names=FALSE)
        if(!length(ids)) ids <- head(own$primer_id,3L)
        unique(ids)
      }
      state$forward <- choose("forward",preferred$f); state$reverse <- choose("reverse",preferred$r)
      sync()
    }
    shiny::observeEvent(input$example,load_example())
    shiny::observeEvent(input$add_custom, {
      tryCatch({
        row <- primer_mixer_custom(input$custom_name,input$custom_sequence,input$custom_direction,active_marker())
        role <- row$direction
        if(row$primer_id %in% state[[role]]) stop("This primer is already selected.")
        if(length(shiny::isolate(state[[role]]))>=5L) stop("Remove one selected primer in this direction before adding another.")
        custom <- shiny::isolate(state$custom)
        if(nrow(custom)) custom <- custom[custom$primer_id!=row$primer_id,,drop=FALSE]
        state$custom <- .primer_mixer_bind(list(custom,row))
        state[[role]] <- unique(c(shiny::isolate(state[[role]]),row$primer_id))
        sync()
        state$message_error <- FALSE
        state$message <- paste(row$primer_name,"added to the selection.",row$normalization_note)
      },error=function(e) {
        state$message_error <- TRUE
        state$message <- conditionMessage(e)
      })
    })
    shiny::observeEvent(list(input$custom_name,input$custom_sequence,input$custom_direction,
      input$clear,input$example),state$message <- "",ignoreInit=TRUE,priority=10)
    output$custom_status <- shiny::renderUI({
      if(!nzchar(state$message)) return(NULL)
      if(state$message_error) shiny::div(class="callout mt-2",shiny::strong("Not added. "),state$message)
      else shiny::p(class="atlas-context-line",state$message)
    })
    shiny::observeEvent(input$primer_click, {
      id <- input$primer_click$id
      rows <- catalog(); own <- rows[rows$primer_id %in% id,,drop=FALSE]
      if(nrow(own)!=1L) return()
      if(own$catalog_origin=="derived_reverse_complement") {
        state$forward <- setdiff(state$forward,id); state$reverse <- setdiff(state$reverse,id)
        sync(); return()
      }
      variant <- primer_mixer_reverse(own)
      variant_id <- variant$primer_id
      role <- own$direction; opposite <- if(role=="forward") "reverse" else "forward"
      if(variant_id %in% c(state$forward,state$reverse)) {
        state$forward <- setdiff(state$forward,variant_id); state$reverse <- setdiff(state$reverse,variant_id)
      } else if(id %in% state[[role]]) {
        if(length(state[[opposite]])>=5L) { shiny::showNotification("The opposite direction already has five primers. Remove one first."); return() }
        state$custom <- .primer_mixer_bind(list(state$custom[state$custom$primer_id!=variant_id,,drop=FALSE],variant))
        state[[role]] <- setdiff(state[[role]],id)
        state[[opposite]] <- c(state[[opposite]],variant_id)
      } else {
        if(length(state[[role]])>=5L) { shiny::showNotification("This direction already has five primers. Remove one first."); return() }
        state[[role]] <- c(state[[role]],id)
      }
      sync()
    })
    map_data <- shiny::reactive({
      value <- result(); id <- selected_reference()
      if(is.null(id) || !nrow(value$pairs)) return(NULL)
      data <- primer_mixer_overview_data(value,id)
      data$domain <- domain(); data
    })
    output$result_status <- shiny::renderUI({
      value <- result()
      if(!nrow(value$pairs)) return(NULL)
      shiny::span(class="atlas-status-chip",filter_range_label()," · ",
        nrow(comparison_rows())," of ",nrow(value$pairs),
        if(guided) " pairs in comparison" else " pairs shown")
    })
    filter_range_label <- function() {
      limits <- length_limits()
      lower <- max(limits[c(1,4)])
      upper <- min(limits[2:3])
      if(lower>upper) return("No overlapping length range")
      paste0(format(lower,big.mark=",",trim=TRUE),"–",format(upper,big.mark=",",trim=TRUE)," bp")
    }
    make_map <- function(width=NULL, compare=FALSE) {
      data <- map_data()
      if(is.null(data)) return(shiny::div(class="callout",
        if(!length(forward()) || !length(reverse())) "Select at least one forward and one reverse primer, or load an example." else
          "Choose a coordinate template to draw the selected products."))
      rows <- data$rows
      ruler <- data$domain
      if(is.null(ruler)) return(shiny::div(class="callout","This region has no verified bounds on the selected template."))
      comparison_note <- NULL
      if(compare) {
        pair_ids <- comparison_rows()$pair_id
        plotted_ids <- intersect(pair_ids,rows$pair_id)
        rows <- rows[match(plotted_ids,rows$pair_id),,drop=FALSE]
        if(!length(pair_ids)) return(shiny::div(class="callout",
          "No selected pair has a product in this range. Adjust the length or platform filters in Overview."))
        # Keep a selectable entry even where the chart has no drawable bar.
        missing_ids <- setdiff(pair_ids,plotted_ids)
        unplotted <- if(length(missing_ids)) {
          summary <- comparison_rows()
          selected <- inspect_pair()
          shiny::div(class="explore-unplotted atlas-context-line",
            shiny::strong("In comparison, off this map"),
            lapply(missing_ids,function(id) shiny::tags$button(
              type="button", class="explore-pair-choice", `data-explore-pair`=id,
              `aria-pressed`=if(identical(id,selected)) "true" else "false",
              summary$pair_label[match(id,summary$pair_id)])))
        }
        if(!nrow(rows)) return(shiny::tagList(shiny::div(class="callout",
          "No selected pair has an unambiguous product in range on ",shiny::strong(data$template_id),
          ". Open Measurements and sources for results across the evaluation templates."),unplotted))
        if(is.null(snapshot()) || !is.null(state$supplied))
          ruler <- range(c(ruler,rows$pair_start,rows$pair_end))
        absent <- length(pair_ids) - nrow(rows)
        comparison_note <- shiny::p(class="atlas-context-line",
          nrow(rows), " of ", length(pair_ids), " pairs plotted on ",shiny::strong(data$template_id),". ",
          "Click a bar to select its pair for Evidence.",
          if(absent) paste0(" The remaining ",absent,if(absent==1L) " pair has" else " pairs have",
            " no unambiguous product in range on this template. Open Measurements and sources for their template counts."))
      }
      if(!nrow(rows)) return(shiny::div(class="callout",
        "No unambiguous inward product meets these settings on the coordinate template. Inspect template results for site evidence, or change the template or filters."))
      annotation <- annotations()
      if(!"landmark_id" %in% names(annotation)) annotation$landmark_id <- paste0("region_",seq_len(nrow(annotation)))
      chart <- primer_overview_map(rows,data$primers,data$marker,landmarks=annotation,
        focus=data$domain %||% ruler,domain=ruler,citations=data$citations,
        active_pair_id=inspect_pair(),pair_click_input=ns("pair_click"),viewport_width=width,comparison=compare)
      if(compare) shiny::tagList(comparison_note,unplotted,chart,
        if(frozen_fungal_rDNA()) primer_detail_its_source_ui(fungal_reference())) else chart
    }
    comparison_chart <- shiny::reactive(make_map(input$comparison_width %||% input$width %||% 650,compare=guided))
    output$map <- shiny::renderUI(shiny::tagList(
      comparison_chart(),
      if(!is.null(map_data()) && nrow(map_data()$rows)) shiny::p(class="atlas-context-line",
        "Product length colors · ",shiny::span(style="color:#2563eb","Illumina ≤500 bp")," · ",
        shiny::span(style="color:#7c3aed","PacBio ≤2,000 bp")," · ",
        shiny::span(style="color:#0f766e","Nanopore ≤3,500 bp")," · gray above 3,500 bp.",
        if(any(map_data()$rows$length_status=="unknown_source_gap"))
          shiny::span(style="color:#a16723"," Amber indicates an encoded span with unresolved physical length and platform fit."))))
    comparison_rows <- shiny::reactive({
      rows <- result()$summary
      filter_changed <- guided && (settings$platform!=defaults$platform ||
        settings$min_bp!=defaults$min_bp || settings$max_bp!=defaults$max_bp)
      if(filter_changed || isTRUE(settings$eligible_only)) rows <- rows[rows$n_length_eligible>0L,,drop=FALSE]
      rows[order(-rows$n_length_eligible,-rows$n_exact_products,rows$pair_label),,drop=FALSE]
    })
    inspect_pair <- shiny::reactive({
      chosen <- focused_pair()
      requested <- result()$pairs$pair_id
      if(length(chosen)==1L && chosen %in% requested) return(chosen)
      eligible <- comparison_rows()$pair_id
      if(guided && !length(eligible)) eligible <- requested
      head(eligible,1L)
    })
    # Publication alignment hook. Other marker routes can supply the same
    # checked source contract through alignment_provider(marker, templates).
    if (guided) {
      publication_source <- shiny::reactive({
        if (!is.null(state$supplied)) return(NULL)
        if (!is.null(alignment_provider)) {
          supplied <- alignment_provider(active_marker(), templates())
          if (!is.null(supplied)) return(supplied)
        }
        if (active_marker() == "ITS_FUNGAL") primer_alignment_fungal_source(snapshot()) else NULL
      })
      publication_study <- shiny::reactive({
        pair <- inspect_pair()
        if (length(pair) != 1L) return(NULL)
        if (!is.null(state$supplied)) return(list(reason = paste(
          "Session templates provide raw sequences. Restore reference templates in Overview,",
          "then choose a coordinate template from a verified alignment.")))
        tryCatch({
          source <- publication_source()
          if (is.null(source)) return(list(reason = if (active_marker() == "ITS_FUNGAL")
            "This snapshot has no verified alignment. Choose another frozen fungal version in Map and templates."
            else paste("This coordinate template has raw sequence evidence only.",
              "Choose a route with a verified alignment, such as Fungi → Fungal ITS, to export aligned bases.")))
          primer_alignment_mixer_study(source, result(), pair, selected_reference(), alignment_citations)
        }, error = function(e) list(reason = conditionMessage(e)))
      })
      primerAlignmentExportServer("alignment", publication_study)
    }
    if(detailed_map) primerDetailOutputs(input,output,session,active_marker,
      templates,selected_reference,selected_region,snapshot,catalog,sequence_result,
      max_mismatches,inspect_pair,raw_fungal_reference,source_gaps)
    choose_pair <- function(click) {
      pair <- click$pair
      if(length(pair)==1L && pair %in% result()$pairs$pair_id) focused_pair(pair)
    }
    shiny::observeEvent(input$comparison_pair,choose_pair(input$comparison_pair))
    shiny::observeEvent(input$pair_click,choose_pair(input$pair_click))
    output$has_inspected_pair <- shiny::reactive(length(inspect_pair())==1L)
    output$has_comparisons <- shiny::reactive(nrow(result()$pairs)>0L)
    shiny::outputOptions(output,"has_inspected_pair",suspendWhenHidden=FALSE)
    shiny::outputOptions(output,"has_comparisons",suspendWhenHidden=FALSE)
    output$selected_pair_status <- shiny::renderUI({
      pair <- inspect_pair()
      if(!length(pair)) return(NULL)
      outside <- !pair %in% comparison_rows()$pair_id
      if(!guided && !outside) return(NULL)
      label <- result()$pairs$pair_label[match(pair,result()$pairs$pair_id)]
      shiny::p(class="atlas-context-line",
        if(guided) shiny::strong(label) else shiny::tags$a(href=paste0("#",ns("evidence")),shiny::strong(label)),
        if(outside) " stays selected. No evaluation template yields a product within the active range." else
          " selected for evidence.")
    })
    output$comparison <- shiny::renderUI({
      value <- result()
      if(!nrow(value$pairs)) return(shiny::p(class="atlas-context-line",
        "Select one forward and one reverse primer to compare their products."))
      rows <- comparison_rows()
      if(!nrow(rows)) return(shiny::p(class="atlas-context-line",
        "No selected pair yields a product within these length limits."))
      products <- value$products
      reference <- products[products$template_id %in% selected_reference(),,drop=FALSE]
      reference_index <- match(rows$pair_id,reference$pair_id)
      bp <- reference$amplicon_bp[reference_index]
      coordinate_in_range <- reference$passes_length_filter[reference_index]
      tiers <- primer_mixer_platform_tier(reference$physical_length_bp[reference_index])
      uncertain <- reference$length_status[reference_index] %in% "unknown_source_gap"
      window <- domain()
      window_note <- function(i) {
        if(length(window)!=2L || is.na(bp[i])) return(NULL)
        product <- reference[reference_index[i],,drop=FALSE]
        if(product$reverse_end<window[1L] || product$forward_start>window[2L]) "Outside this bp window"
        else if(product$forward_start<window[1L] || product$reverse_end>window[2L]) "Partly in this bp window"
      }
      selected <- inspect_pair()
      platform_label <- c(ILLUMINA="Illumina",PACBIO="PacBio",NANOPORE="Nanopore",BEYOND="Over 3,500 bp")
      pair_button <- function(row, active) {
        shiny::tags$button(type="button",class="explore-pair-choice",
          `data-explore-pair`=row$pair_id,`aria-pressed`=if(active) "true" else "false",row$pair_label)
      }
      if(guided) {
        return(shiny::tagList(
          shiny::p(class="primer-side-meta", "Map coordinates are on ",
            selected_reference() %||% "the coordinate template", "."),
          shiny::tags$table(class="table table-sm explore-comparison primer-side-table",
            shiny::tags$thead(shiny::tags$tr(
              shiny::tags$th(scope="col","Pair and oligo sources"),
              shiny::tags$th(scope="col","Product and template counts"))),
            shiny::tags$tbody(lapply(seq_len(nrow(rows)),function(i) {
              row <- rows[i,,drop=FALSE]
              active <- identical(row$pair_id,selected)
              pair <- value$pairs[match(row$pair_id,value$pairs$pair_id),,drop=FALSE]
              oligos <- value$components[match(c(pair$forward_id,pair$reverse_id),
                value$components$primer_id),,drop=FALSE]
              product <- reference[reference_index[i],,drop=FALSE]
              shiny::tags$tr(class=if(active) "is-selected" else NULL,
                shiny::tags$th(scope="row",pair_button(row,active),
                  lapply(seq_len(nrow(oligos)),function(j) {
                    oligo <- oligos[j,,drop=FALSE]
                    label <- .primer_mixer_text(oligo$citation)
                    url <- .primer_mixer_text(oligo$source_url)
                    if(!nzchar(label)) label <- "Source unavailable"
                    shiny::div(class="primer-side-meta", paste0(oligo$direction, " · "),
                      if(nzchar(url)) shiny::tags$a(href=url,target="_blank",rel="noopener",label) else label)
                  })),
                shiny::tags$td(
                  if(is.na(bp[i])) shiny::div("No product on this reference") else shiny::tagList(
                    shiny::div(paste0(format(product$forward_start,big.mark=",",trim=TRUE),
                      "–",format(product$reverse_end,big.mark=",",trim=TRUE)," bp")),
                    shiny::div(format(bp[i],big.mark=",",trim=TRUE),if(uncertain[i]) "encoded bp with primers" else "bp with primers"),
                    shiny::div(format(product$internal_bp,big.mark=",",trim=TRUE),if(uncertain[i]) "encoded bp between sites" else "bp between sites"),
                    if(uncertain[i]) shiny::div(class="primer-side-meta","Physical length and platform fit unresolved") else
                      if(!isTRUE(coordinate_in_range[i])) shiny::div(class="primer-side-meta","Outside active range"),
                    if(length(window_note(i))) shiny::div(class="primer-side-meta",window_note(i))),
                  shiny::div(class="primer-side-meta","Exact",paste0(row$n_exact_products,"/",row$n_templates)),
                  shiny::div(class="primer-side-meta","With substitutions",paste0(row$n_mismatch_products,"/",row$n_templates)),
                  shiny::div(class="primer-side-meta","In range",paste0(row$n_length_eligible,"/",row$n_templates))))
            })))))
      }
      shiny::tagList(
        shiny::p(class="atlas-context-line",
          "The coordinate product includes both primers and uses ungapped bases on ",selected_reference() %||% "the coordinate template",
          ". The filter checks each of the ",nrow(value$templates)," evaluation templates. Select a pair to inspect its taxonomic fit."),
        shiny::div(class="explore-table-wrap",shiny::tags$table(class="table explore-comparison",
          shiny::tags$thead(shiny::tags$tr(lapply(c("Primer pair","Coordinate product","Exact","With substitutions","Templates in range"),
            function(label) shiny::tags$th(scope="col",label)))),
          shiny::tags$tbody(lapply(seq_len(nrow(rows)),function(i) {
            row <- rows[i,,drop=FALSE]
            active <- identical(row$pair_id,selected)
            in_range <- row$n_length_eligible
            shiny::tags$tr(class=if(active) "is-selected" else NULL,
              shiny::tags$th(scope="row",pair_button(row,active)),
              shiny::tags$td(if(is.na(bp[i])) "—" else shiny::tagList(
                format(bp[i],big.mark=",",trim=TRUE),if(uncertain[i]) " encoded bp " else " bp ",
                if(uncertain[i]) shiny::div(class="atlas-context-line","Physical length and platform fit unresolved") else
                  shiny::tagList(shiny::span(class="explore-platform",`data-tier`=tiers[i],unname(platform_label[tiers[i]])),
                    if(!isTRUE(coordinate_in_range[i])) shiny::div(class="atlas-context-line","Outside active range")),
                if(length(window_note(i))) shiny::div(class="atlas-context-line",window_note(i)))),
              shiny::tags$td(paste(row$n_exact_products,"/",row$n_templates)),
              shiny::tags$td(paste(row$n_mismatch_products,"/",row$n_templates)),
              shiny::tags$td(paste(in_range,"/",row$n_templates)))
          })))))
    })
    display_table <- function(rows) {
      shiny::div(class="explore-table-wrap",shiny::tags$table(class="table table-sm",
        shiny::tags$thead(shiny::tags$tr(lapply(names(rows),shiny::tags$th))),
        shiny::tags$tbody(lapply(seq_len(nrow(rows)),function(i) shiny::tags$tr(lapply(rows[i,,drop=FALSE],function(value)
          shiny::tags$td(if(is.na(value)) "—" else as.character(value))))))))
    }
    output$pair_inspector <- shiny::renderUI({
      value <- result()
      pair <- value$pairs[value$pairs$pair_id %in% inspect_pair(),,drop=FALSE]
      if(nrow(pair)!=1L) return(NULL)
      reference <- selected_reference()
      product <- value$products[value$products$pair_id==pair$pair_id &
        value$products$template_id %in% reference,,drop=FALSE]
      shiny::tagList(shiny::h3(pair$pair_label),
        if(active_marker()=="ITS_PLANT") shiny::p(class="atlas-context-line",
          if(pair$evidence_status=="documented_pair")
            shiny::tagList("This pair was evaluated in the paper’s mock communities. ",
              shiny::tags$a(href="https://mbmg.pensoft.net/article/68155/#T3",target="_blank",rel="noopener",
                "Kolter & Gemeinholzer 2021, Table 3"))
          else "Exploratory combination of the selected primers."),
        if(nrow(product)==1L && !is.na(product$amplicon_bp)) shiny::p(class="atlas-context-line",
          paste0(reference," · ",product$internal_bp,
            if(product$length_status=="unknown_source_gap") " encoded bp" else " bp",
            " between primer sites · ",product$amplicon_bp,
            if(product$length_status=="unknown_source_gap") " encoded bp" else " bp",
            " including both primer sites",
            if(product$length_status=="unknown_source_gap") " · Physical length and platform fit unresolved")))
    })
    has_broad_scope <- shiny::reactive(active_marker()=="ITS_FUNGAL" ||
      (active_marker()=="COI" && target_group() %in% c("ALL","ARTHROPODS","METAZOA")))
    output$broader_fit_available <- shiny::reactive(!is.null(broad_fit) && has_broad_scope())
    shiny::outputOptions(output,"broader_fit_available",suspendWhenHidden=FALSE)
    broad_result <- shiny::reactive({
      shiny::req(isTRUE(input$broader_fit_open),!is.null(broad_fit),has_broad_scope(),length(inspect_pair())==1L)
      value <- result()
      broad_fit(value$pairs[value$pairs$pair_id==inspect_pair(),,drop=FALSE],value$components)
    })
    output$broader_fit <- shiny::renderUI({
      evidence <- broad_result()
      shiny::tagList(
        shiny::p(shiny::strong(evidence$scope),
          if(length(evidence$version)==1L && nzchar(evidence$version)) paste0(" · ",evidence$version),
          if(is.finite(evidence$n_references)) paste0(" · ",format(evidence$n_references,big.mark=",",trim=TRUE)," retained records"),
          if(!is.null(evidence$source_url)) shiny::tagList(" · ",
            shiny::tags$a(href=evidence$source_url,target="_blank",rel="noopener","Source"))),
        if(isTRUE(evidence$available)) shiny::tagList(
          shiny::p(class="atlas-context-line",evidence$method,
            " This collection has independent template counts and settings."),
          display_table(evidence$summary)) else
          shiny::p(class="atlas-context-line",evidence$reason))
    })
    output$template_results <- shiny::renderUI({
      value <- result(); pair <- inspect_pair()
      if(!length(pair)) return(shiny::p("Choose a combination first."))
      rows <- value$products[value$products$pair_id==pair,,drop=FALSE]
      if(!nrow(rows)) return(shiny::p("No templates are loaded. Add marker-matched FASTA to evaluate this candidate."))
      uncertain <- rows$length_status %in% "unknown_source_gap"
      out <- data.frame(Template=rows$template_id,State=gsub("_"," ",rows$status),
        `Product bp`=ifelse(uncertain,paste(rows$amplicon_bp,"encoded"),rows$amplicon_bp),
        `Internal bp`=ifelse(uncertain,paste(rows$internal_bp,"encoded"),rows$internal_bp),
        `F substitutions`=rows$forward_mismatches,`R substitutions`=rows$reverse_mismatches,
        `F 3′ last 5`=rows$forward_terminal_5_mismatches,`R 3′ last 5`=rows$reverse_terminal_5_mismatches,
        `Length eligible`=ifelse(uncertain,"Unresolved source gap",rows$passes_length_filter),check.names=FALSE)
      display_table(out)
    })
    output$binding_trace <- shiny::renderUI({
      value <- result(); id <- selected_reference(); pair <- value$pairs[value$pairs$pair_id %in% inspect_pair(),,drop=FALSE]
      if(is.null(id) || nrow(pair)!=1L) return(NULL)
      components <- value$components[value$components$primer_id %in% c(pair$forward_id,pair$reverse_id),,drop=FALSE]
      shiny::tagList(shiny::h4("Primer bases on the coordinate template"),
        lapply(seq_len(nrow(components)),function(i) {
          component <- components[i,,drop=FALSE]
          site <- value$sites[value$sites$template_id==id & value$sites$primer_id==component$primer_id,,drop=FALSE]
          if(nrow(site)!=1L) return(NULL)
          shiny::div(class="explore-binding-trace",shiny::strong(component$primer_name," · ",gsub("_"," ",site$status)),
            shiny::div(class="atlas-context-line",if(!is.na(site$start)) paste0("Raw bases ",site$start,"–",site$end,"; both rows shown in primer 5′→3′ orientation.")),
            shiny::tags$pre(paste0("Primer    5′ ",component$sequence," 3′\n",
              "Template  5′ ",if(nzchar(site$binding_sequence_primer_oriented)) site$binding_sequence_primer_oriented else "No unique eligible full-length site"," 3′")),
            if(nzchar(site$mismatch_positions_5_to_3)) shiny::p(class="atlas-context-line","Substitution positions in primer orientation: ",site$mismatch_positions_5_to_3))
        }))
    })
    output$selected_sources <- shiny::renderUI({
      rows <- result()$components
      if(!nrow(rows)) return(shiny::p("Select primers to view their source sequences and citations."))
      shiny::tagList(shiny::p(class="atlas-context-line",result()$method),
        shiny::tags$ul(lapply(seq_len(nrow(rows)),function(i) shiny::tags$li(shiny::strong(rows$primer_name[i]),
          " · ",rows$source_sequence[i]," · ",rows$direction[i]," · ",
          if(nzchar(rows$source_url[i])) shiny::tags$a(href=rows$source_url[i],target="_blank",rel="noopener",rows$citation[i]) else rows$citation[i],
          shiny::div(class="atlas-context-line",rows$evidence_note[i]," ",rows$normalization_note[i])))))
    })
    # Quick exports follow the exact view. The complete input cohort and raw
    # sequences stay in the separately labelled evidence download.
    has_sites <- shiny::reactive({
      !is.null(selected_reference()) && !is.null(domain()) && nrow(overview_sites()$sites) > 0L
    })
    mapped_ids <- shiny::reactive({
      data <- map_data()
      if (is.null(data) || is.null(data$domain)) return(character())
      if (guided) intersect(comparison_rows()$pair_id, data$rows$pair_id) else data$rows$pair_id
    })
    direct_actions <- function(view, graphic, scope) {
      shiny::div(class = "atlas-card-actions", style = "align-items:center",
        if (graphic) shiny::downloadButton(ns(paste0(view, "_svg")), "Download SVG", class = "btn-sm"),
        shiny::downloadButton(ns(paste0(view, "_csv")), "Table CSV", class = "btn-sm"),
        shiny::span(class = "atlas-context-line", scope))
    }
    output$overview_exports <- shiny::renderUI({
      if (has_sites()) direct_actions("overview", TRUE, "Visible primer sites on this template")
    })
    output$comparison_exports <- shiny::renderUI({
      if (nrow(comparison_rows())) direct_actions("comparison", length(mapped_ids()) > 0L,
        if (length(mapped_ids())) "SVG shows plotted pairs. CSV includes every pair in this comparison."
        else "Table only. No pairs are mapped on this template.")
    })
    view_name <- function(view, ext) paste0("primer-atlas-", active_marker(), "-", view, ".", ext)
    output$overview_svg <- shiny::downloadHandler(
      filename = function() view_name("sites", "svg"), contentType = "image/svg+xml",
      content = function(file) {
        shiny::req(has_sites())
        writeLines(primer_mixer_view_svg(overview_chart(), active_marker(), selected_reference(),
          "Primer sites"), file, useBytes = TRUE)
      })
    output$overview_csv <- shiny::downloadHandler(
      filename = function() view_name("sites", "csv"), contentType = "text/csv",
      content = function(file) {
        shiny::req(has_sites())
        sites <- overview_sites()$sites
        sites <- sites[order(match(sites$direction, c("forward", "reverse")), sites$start, sites$primer_name), , drop = FALSE]
        oligos <- catalog()[match(sites$primer_id, catalog()$primer_id), , drop = FALSE]
        template <- templates()[match(selected_reference(), templates()$template_id), , drop = FALSE]
        table <- data.frame(marker = active_marker(), template_id = selected_reference(),
          template_version = .primer_mixer_export_field(template, "version"),
          template_source = .primer_mixer_export_field(template, "source_url"),
          window_start = domain()[1L], window_end = domain()[2L],
          sites[c("primer_id", "primer_name", "direction", "start", "end", "match_type")],
          partly_in_view = sites$start < domain()[1L] | sites$end > domain()[2L],
          selected = sites$primer_id %in% c(forward(), reverse()),
          oligos[c("source_sequence", "catalog_origin", "citation", "source_url")],
          row.names = NULL, stringsAsFactors = FALSE)
        primer_mixer_view_csv(table, file)
      })
    output$comparison_svg <- shiny::downloadHandler(
      filename = function() view_name("comparison", "svg"), contentType = "image/svg+xml",
      content = function(file) {
        shiny::req(length(mapped_ids()) > 0L)
        writeLines(primer_mixer_view_svg(comparison_chart(), active_marker(), selected_reference(),
          "Compared amplicons"), file, useBytes = TRUE)
      })
    output$comparison_csv <- shiny::downloadHandler(
      filename = function() view_name("comparison", "csv"), contentType = "text/csv",
      content = function(file) {
        shiny::req(nrow(comparison_rows()) > 0L)
        table <- primer_mixer_comparison_table(result(), comparison_rows(), selected_reference(),
          mapped_ids(), domain())
        primer_mixer_view_csv(table, file)
      })
    output$downloads_ui <- shiny::renderUI({
      shiny::div(class="atlas-card-actions",
        shiny::downloadButton(ns("download_results"),"Template results CSV",class="btn-sm"),
        shiny::downloadButton(ns("download_primers"),"Primer sequences CSV",class="btn-sm"),
        shiny::downloadButton(ns("download_table"),"Paper table HTML",class="btn-sm"),
        if(!is.null(map_data()) && nrow(map_data()$rows)>0L && !is.null(domain()))
          shiny::downloadButton(ns("download_figure"),"Amplicon SVG",class="btn-sm"),
        if(nrow(templates())) shiny::downloadButton(ns("download_templates"),"Templates FASTA",class="btn-sm"))
    })
    output$download_results <- shiny::downloadHandler(
      filename=function() paste0("primer-atlas-",active_marker(),"-template-results.csv"),
      content=function(file) {
        utils::write.csv(primer_mixer_results_table(result()),file,row.names=FALSE,na="")
      })
    output$download_primers <- shiny::downloadHandler(filename=function() paste0("primer-atlas-",active_marker(),"-primers.csv"),
      content=function(file) utils::write.csv(result()$components,file,row.names=FALSE,na=""))
    output$download_templates <- shiny::downloadHandler(filename=function() paste0("primer-atlas-",active_marker(),"-templates.fasta"),
      content=function(file) {
        rows <- templates()
        writeLines(unlist(lapply(seq_len(nrow(rows)),function(i) c(paste0(">",rows$template_id[i]," | ",rows$version[i]),rows$sequence[i]))),file)
      })
    output$download_figure <- shiny::downloadHandler(filename=function() paste0("primer-atlas-",active_marker(),"-amplicons.svg"),content=function(file) {
      writeLines(primer_mixer_export_svg(make_map(NULL),result(),selected_reference(),domain()),file)
    })
    current_taxonomic_report <- function() {
      if(is.null(taxonomic_report)) return(NULL)
      report <- taxonomic_report()
      if(is.null(report)) return(NULL)
      value <- result()
      if(!identical(as.character(report$metadata$marker_id),as.character(value$marker_id)) ||
          !setequal(report$templates$template_id,value$templates$template_id))
        stop("The taxonomic report does not belong to the current marker/template cohort.")
      report
    }
    write_template_fasta <- function(file) {
      rows <- templates()
      sequence <- if("source_sequence" %in% names(rows)) rows$source_sequence else rows$sequence
      writeLines(unlist(lapply(seq_len(nrow(rows)),function(i) c(paste0(">",rows$template_id[i]," | ",rows$version[i]),sequence[i]))),file)
    }
    output$download_table <- shiny::downloadHandler(filename=function() paste0("primer-atlas-",active_marker(),"-paper-table.html"),content=function(file)
      writeLines(primer_mixer_export_html(result(),current_taxonomic_report()),file))
    output$download_package <- shiny::downloadHandler(filename=function() paste0("primer-atlas-",active_marker(),"-evidence.zip"),content=function(file) {
      value <- result(); report <- current_taxonomic_report()
      directory <- tempfile("primer-atlas-evidence-"); dir.create(directory)
      on.exit(unlink(directory,recursive=TRUE),add=TRUE)
      utils::write.csv(primer_mixer_results_table(value),file.path(directory,"template-results.csv"),row.names=FALSE,na="")
      utils::write.csv(value$components,file.path(directory,"primer-components.csv"),row.names=FALSE,na="")
      utils::write.csv(value$sites,file.path(directory,"primer-sites.csv"),row.names=FALSE,na="")
      utils::write.csv(value$templates[,setdiff(names(value$templates),c("sequence","source_sequence")),drop=FALSE],
        file.path(directory,"source-template-metadata.csv"),row.names=FALSE,na="")
      write_template_fasta(file.path(directory,"templates.fasta"))
      writeLines(primer_mixer_export_html(value,report),file.path(directory,"paper-table.html"))
      if(!is.null(map_data()) && nrow(map_data()$rows)>0L && !is.null(domain()))
        writeLines(primer_mixer_export_svg(make_map(NULL),value,selected_reference(),domain()),file.path(directory,"amplicons.svg"))
      if(!is.null(report)) {
        utils::write.csv(report$summary,file.path(directory,"taxonomic-fit.csv"),row.names=FALSE,na="")
        utils::write.csv(report$details,file.path(directory,"taxonomic-template-evidence.csv"),row.names=FALSE,na="")
      }
      metadata <- list(app_version="2026.10.31",marker_id=value$marker_id,method=value$method,settings=value$settings,
        coordinate_reference=selected_reference(),display_domain=domain(),components=value$components,
        requested_combinations=value$pairs,n_templates=nrow(value$templates),
        taxonomy=if(!is.null(report)) report$metadata else NULL)
      jsonlite::write_json(metadata,file.path(directory,"methods.json"),pretty=TRUE,auto_unbox=TRUE,na="null",null="null")
      writeLines(c("Primer Atlas: session candidate evidence",value$method,.primer_mixer_export_scope,
        "Inclusive encoded product bp = reverse site end - forward site start + 1.",
        "Internal bp = reverse site start - forward site end - 1.",
        "Unknown-length source gap crossings retain encoded spans and original coordinates. Physical length, platform tier and length eligibility are unresolved.",
        "Source-template metadata retains original taxonomy. Taxonomic evidence additionally retains any explicitly user-provided session annotation.",
        "Predicted and partial source records remain labelled. Encoded sequence spans do not establish genomic PCR products or experimental amplification.",
        "Every requested combination is retained. Length/platform filters change displayed eligibility without changing template denominators."),
        file.path(directory,"METHODS.txt"))
      artifacts <- list.files(directory,full.names=TRUE)
      hashes <- vapply(artifacts,digest::digest,character(1),algo="sha256",file=TRUE)
      writeLines(paste(hashes,basename(artifacts)),file.path(directory,"SHA256SUMS"))
      zip::zipr(file,list.files(directory,full.names=TRUE),root=directory,include_directories=FALSE)
    })
    list(catalog=catalog,templates=templates,forward=forward,reverse=reverse,result=result,
      selected_reference=selected_reference,selected_pair=inspect_pair,site_data=site_data,domain=domain,state=state,load_example=load_example)
  })
}
