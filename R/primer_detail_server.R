# Both fungal detail modes use the same reference coordinates.
primerDetailOutputs <- function(input, output, session, marker, templates,
    selected_reference, selected_region, snapshot, catalog, sequence_result,
    max_mismatches, inspect_pair, raw_reference, source_gaps) {
  ns <- session$ns
  empty_sites <- data.frame(primer_id=character(),primer_name=character(),
    direction=character(),start=integer(),end=integer())
  open <- shiny::reactive(isTRUE(input$detail_open) && identical(marker(),"ITS_FUNGAL"))
  choice <- function(value, choices, fallback) {
    if(length(value)==1L && value %in% choices) return(value)
    if(length(fallback)==1L && fallback %in% choices) return(fallback)
    head(choices,1L)
  }

  detail_data <- shiny::reactive({
    shiny::req(open())
    own <- templates()
    id <- choice(input$detail_reference,own$template_id,selected_reference())
    shiny::req(length(id)==1L)
    template <- own[match(id,own$template_id),,drop=FALSE]
    value <- sequence_result()
    example <- !nrow(value$pairs)
    if(example) {
      oligos <- catalog()
      forward <- head(oligos$primer_id[oligos$primer_name=="ITS1" & oligos$direction=="forward"],1L)
      reverse <- head(oligos$primer_id[oligos$primer_name=="ITS4" & oligos$direction=="reverse"],1L)
      value <- primer_mixer_build(oligos,forward,reverse,template,"ITS_FUNGAL",
        max_mismatches=max_mismatches(),min_bp=0,max_bp=Inf,source_gaps=source_gaps())
    }
    frozen <- !is.null(snapshot()) && id %in% names(snapshot()$sequences) &&
      identical(as.character(template$version),as.character(snapshot()$manifest$id))
    regions <- c("Full template"="RDNA_ALL")
    if(frozen) regions <- primer_detail_its_region_choices(raw_reference(id),
      shiny::isolate(input$detail_region) %||% selected_region())
    list(template=template,value=value,regions=regions,pairs=value$pairs,
      default_pair=if(!example) inspect_pair() else value$pairs$pair_id,
      default_region=if(frozen) selected_region() else "RDNA_ALL",
      frozen=frozen,example=example)
  })
  detail_pair <- function(data) choice(input$detail_pair,data$pairs$pair_id,data$default_pair)
  detail_region <- function(data) choice(input$detail_region,unname(data$regions),data$default_region)
  output$detail_controls <- shiny::renderUI({
    data <- detail_data()
    own <- templates()
    labels <- paste0(own$template_id," · ",own$organism)
    shiny::div(class="primer-detail-control-row",
      shiny::selectInput(ns("detail_reference"),"Coordinate reference",stats::setNames(own$template_id,labels),
        selected=data$template$template_id,selectize=FALSE),
      shiny::selectInput(ns("detail_region"),"Region",data$regions,
        selected=shiny::isolate(detail_region(data)),selectize=FALSE),
      shiny::selectInput(ns("detail_pair"),"Primer pair",stats::setNames(data$pairs$pair_id,data$pairs$pair_label),
        selected=shiny::isolate(detail_pair(data)),selectize=FALSE))
  })
  shiny::outputOptions(output,"detail_controls",suspendWhenHidden=FALSE)

  output$detail_map <- shiny::renderUI({
    data <- detail_data()
    mode <- input$detail_mode %||% "amplicons"
    width <- max(320L,input$detail_width %||% 650)
    id <- data$template$template_id
    size <- nchar(data$template$sequence)
    window <- c(1L,size)
    region <- detail_region(data)
    pair <- data$pairs[data$pairs$pair_id %in% detail_pair(data),,drop=FALSE]
    sites <- empty_sites
    evidence <- NULL
    uncertain <- FALSE
    region_note <- NULL
    clipped <- FALSE
    landmarks <- data.frame()
    reference_note <- "Source annotations are unavailable for this supplied sequence."
    if(data$frozen) {
      reference <- raw_reference(id,region)
      landmarks <- .primer_mixer_bind(list(reference$landmarks,reference$gap_landmarks))
      window <- reference$domain
      clipped <- reference$clipped
      reference_note <- paste("Frozen fungal reference",reference$version_id)
      if(length(window)!=2L) return(shiny::p(class="callout",
        "This region has no supported boundary on the selected accession. Choose another region or reference."))
    }
    if(nrow(pair)==1L) {
      value <- data$value
      sites <- value$sites[value$sites$template_id==id &
        value$sites$primer_id %in% c(pair$forward_id,pair$reverse_id),,drop=FALSE]
      sites$primer_name <- value$components$primer_name[match(sites$primer_id,value$components$primer_id)]
      sites$match_type <- gsub("_"," ",sites$status)
      sites$selected <- rep(TRUE,nrow(sites))
      evidence <- primer_mixer_overview_data(value,id,include_uncertain=TRUE)$rows
      evidence <- evidence[evidence$pair_id==pair$pair_id,,drop=FALSE]
      if(data$frozen && nrow(evidence)) {
        uncertain <- isTRUE(evidence$length_status=="unknown_source_gap")
        coverage <- primer_detail_its_region_coverage(evidence$pair_start,evidence$pair_end,reference$focus_intervals)
        if(nzchar(coverage)) region_note <- coverage
      }
    }
    if(data$example) reference_note <- paste0(reference_note,". Reference example ITS1 + ITS4.")

    mapped <- NROW(evidence)==1L && is.finite(evidence$aligned_amplicon_bp)
    product <- NULL
    if(mapped) {
      bp <- evidence$aligned_amplicon_bp
      tier <- evidence$platform_tier
      colours <- c(ILLUMINA="#2563eb",PACBIO="#7c3aed",NANOPORE="#0f766e",BEYOND="#64748b")
      product <- list(start=evidence$pair_start,end=evidence$pair_end,
        colour=if(uncertain) "#a16723" else unname(colours[tier]),uncertain=uncertain,
        label=paste0(format(bp,big.mark=",",trim=TRUE),if(uncertain) " encoded bp" else " bp"))
    }
    shiny::tagList(
      shiny::p(class="atlas-context-line",reference_note,
        if(isTRUE(clipped)) " · Flanks clipped at the reference edge."),
      if(mapped) shiny::p(class="primer-detail-measurement",
        shiny::strong(pair$pair_label)," · ",product$label," including both primer sites · ",
        evidence$targeted_region_bp,if(uncertain) " encoded bp between primer sites" else " bp between primer sites"),
      if(uncertain) shiny::p(class="callout",
        "This product crosses a source assembly gap. The map shows the encoded span. Physical length and platform fit are unresolved."),
      if(!mapped) shiny::p(class="atlas-context-line","No inward product is resolved on this reference for the selected pair."),
      if(mapped && (product$end<window[1L] || product$start>window[2L])) shiny::p(class="atlas-context-line",
        "The selected product lies outside this window.")
      else if(mapped && (product$start<window[1L] || product$end>window[2L])) shiny::p(class="atlas-context-line",
        "The selected product is partly in this window."),
      if(!is.null(region_note)) shiny::p(class="atlas-context-line",region_note),
      primer_site_overview(sites,id,size,"Fungal rDNA",
        viewport_width=width,annotations=landmarks,domain=window,detail_view=mode,product=product,
        fungal_evidence=data$frozen),
      if(data$frozen) primer_detail_its_source_ui(reference))
  })
  shiny::outputOptions(output,"detail_map",suspendWhenHidden=FALSE)
}
