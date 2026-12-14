.primer_overview_domain <- function(
  pairs,
  folmer_start,
  folmer_end,
  tick_bp = 100,
  reference_length = 1536
) {
  stopifnot(
    is.data.frame(pairs),
    is.numeric(folmer_start),
    is.numeric(folmer_end),
    length(folmer_start) == 1L,
    length(folmer_end) == 1L,
    is.finite(tick_bp),
    tick_bp > 0,
    is.finite(reference_length),
    reference_length > 0
  )
  coordinate_columns <- intersect(
    c("forward_start", "forward_end", "reverse_start", "reverse_end"),
    names(pairs)
  )
  selected_coordinates <- if (length(coordinate_columns) && nrow(pairs)) {
    unlist(pairs[, coordinate_columns, drop = FALSE], use.names = FALSE)
  } else {
    numeric()
  }
  selected_coordinates <- selected_coordinates[is.finite(selected_coordinates)]
  requested_min <- min(c(folmer_start, selected_coordinates), na.rm = TRUE)
  requested_max <- max(c(folmer_end, selected_coordinates), na.rm = TRUE)
  domain_min <- max(0, floor(requested_min / tick_bp) * tick_bp)
  domain_max <- min(
    ceiling(reference_length / tick_bp) * tick_bp,
    ceiling(requested_max / tick_bp) * tick_bp
  )
  if (domain_max <= domain_min) {
    domain_max <- min(
      ceiling(reference_length / tick_bp) * tick_bp,
      domain_min + tick_bp
    )
  }
  c(min = domain_min, max = domain_max)
}


.primer_overview_use_tags <- function(use_case, target = NA_character_) {
  use_case <- ifelse(is.na(use_case), "", trimws(as.character(use_case)))
  target <- ifelse(is.na(target), "", trimws(as.character(target)))
  search_text <- tolower(paste(use_case, target))
  tags <- character()
  add_tag <- function(condition, label) {
    if (isTRUE(condition)) tags <<- c(tags, label)
  }
  add_tag(grepl("edna", search_text, fixed = TRUE), "eDNA metabarcoding")
  add_tag(
    grepl("diet", search_text, fixed = TRUE) ||
      grepl("gut content", search_text, fixed = TRUE),
    "diet metabarcoding"
  )
  add_tag(grepl("bulk", search_text, fixed = TRUE), "bulk metabarcoding")
  add_tag(
    grepl("freshwater", search_text, fixed = TRUE),
    "freshwater metabarcoding"
  )
  add_tag(
    grepl("broad metabarcoding", search_text, fixed = TRUE),
    "broad metabarcoding"
  )
  add_tag(
    grepl("regular barcoding", search_text, fixed = TRUE) ||
      grepl("fish barcoding", search_text, fixed = TRUE),
    "DNA barcoding"
  )
  add_tag(
    grepl("degraded dna", search_text, fixed = TRUE),
    "degraded-DNA assay"
  )
  add_tag(
    grepl("plant-associated", search_text, fixed = TRUE),
    "plant-associated arthropods"
  )
  add_tag(
    grepl("custom input", search_text, fixed = TRUE),
    "custom primer"
  )
  if (!length(tags) && nzchar(use_case)) {
    tags <- use_case
  }
  if (nzchar(target)) {
    tags <- c(tags, paste0("target: ", target))
  }
  unique(tags)
}


# Shared COI-style primer overview. All cohort, geometry, thermal and source
# data are explicit arguments; alignment columns must never be passed as bp.
primer_overview_pair_label <- function(pair_id, label) {
  ifelse(pair_id %in% "BR5_ARR5", "BR5 · B + ArR5", label)
}

primer_comparison_layout <- function(chart, side_details) {
  tags <- htmltools::tags
  panel_id <- paste0(chart$attribs$id,"-measurements-panel")
  tags$div(class="primer-comparison-layout",
    tags$button(type="button",class="primer-measurements-toggle",
      `aria-expanded`="false",`aria-controls`=panel_id,"Show measurements and sources"),
    tags$div(class="primer-comparison-body",
      tags$div(class="primer-comparison-chart",chart),
      tags$div(id=panel_id,class="primer-comparison-details",hidden=NA,side_details)))
}

primer_overview_map <- function(rows,primers,marker,landmarks=data.frame(),focus=NULL,
  thermal_rows=data.frame(),sodium_mM=50,ta_offset_c=4,citations=data.frame(),
  primer_facets=data.frame(),diet_uses=data.frame(),arthropod_off_target_ids=character(),
  folmer_region=NULL,domain=NULL,active_pair_id=NULL,pair_click_input=NULL,viewport_width=NULL,
  comparison=FALSE,show_measurements=TRUE,inline_measurements=FALSE,toggle_selection=FALSE,
  export_scope=NULL) {
  tags <- htmltools::tags
  div <- tags$div
  tagList <- htmltools::tagList
  if(!is.null(viewport_width) && (length(viewport_width)!=1L || !is.numeric(viewport_width) ||
      !is.finite(viewport_width) || viewport_width<=0)) stop("The map viewport width must be one positive pixel measurement.")
  inline_measurements <- inline_measurements && !comparison
  compact <- comparison || inline_measurements || !show_measurements || (!is.null(viewport_width) && viewport_width<1600)
  x <- rows
  if(!is.data.frame(x) || !nrow(x)) return(div(class="callout","No primer pairs match the current filters. "))
  stopifnot(is.data.frame(marker),nrow(marker)==1L)
  required <- c("pair_id","pair_label","forward_start","forward_end","reverse_start","reverse_end",
    "pair_start","pair_end","aligned_amplicon_bp","targeted_region_bp")
  if(!all(required %in% names(x))) stop("Primer overview geometry is missing: ",paste(setdiff(required,names(x)),collapse=", "))
  x$pair_label <- primer_overview_pair_label(x$pair_id,x$pair_label)
  complete <- stats::complete.cases(x[,required[3:10],drop=FALSE])
  if(!all(complete)) stop("Primer overview rows require complete measured intervals; unresolved products cannot be drawn as complete lanes")
  for(name in c("use_case","target","placement_status")) if(!name %in% names(x)) x[[name]] <- rep(NA_character_,nrow(x))
  if(!"folmer_overlap_bp" %in% names(x)) x$folmer_overlap_bp <- rep(NA_real_,nrow(x))
  ensure_columns <- function(data,columns) {
    stopifnot(is.data.frame(data))
    for(column in columns) if(!column %in% names(data)) data[[column]] <- rep(NA_character_,nrow(data))
    data
  }
  primers <- ensure_columns(primers,c("pair_id","direction","primer_name","source_key"))
  citations <- ensure_columns(citations,c("key","url","short_citation","title"))
  primer_facets <- ensure_columns(primer_facets,c("pair_id","facet_type","facet_value"))
  diet_uses <- ensure_columns(diet_uses,c("pair_id","study_use","predator","sample_material","amplified_role","evidence_status","source_key","note"))
  thermal_rows <- ensure_columns(thermal_rows,c("pair_id","direction","primer_name","tm_min","tm_max","ta_low","ta_high","reported_ta_c"))
  landmarks <- ensure_columns(landmarks,c("landmark_id","label","start","end","landmark_type","source_note"))
  marker_id <- as.character(marker$marker_id[1L])
  fungal_evidence <- identical(marker_id, "ITS_FUNGAL")
  landmark_field <- function(row, field) {
    value <- row[[field]]
    if (length(value) == 1L && !is.na(value) && nzchar(value)) value
  }
  landmark_title <- function(row, label) {
    coordinates <- paste(label, "·", row$start, "–", row$end, "bp")
    if (!fungal_evidence) return(paste(coordinates, "·", row$source_note))
    fields <- c("boundary_status", "evidence_status", "source_note", "source_location",
      "source_reference", "source_url")
    provenance <- unique(unlist(lapply(fields, function(field) landmark_field(row, field)), use.names = FALSE))
    paste(c(coordinates, provenance), collapse = " · ")
  }
  reference_length <- as.numeric(marker$reference_length[1L])
  if(length(reference_length)!=1L || !is.finite(reference_length) || reference_length<=0L) stop("A positive reference length is required")
  map_primers <- primers
  if(!"source_key" %in% names(map_primers)) map_primers$source_key <- rep(NA_character_,nrow(map_primers))
  if(is.null(focus)) {
    focus <- if(marker_id=="COI" && !is.null(folmer_region)) folmer_region else list(start=1,end=reference_length)
  }
  range_values <- function(value) {
    if(is.list(value)) {
      if(!is.null(value$start) && !is.null(value$end)) value <- c(value$start,value$end)
      else if(!is.null(value$min) && !is.null(value$max)) value <- c(value$min,value$max)
    }
    value <- as.numeric(value)
    if(length(value)!=2L || any(!is.finite(value)) || value[2L]<=value[1L]) stop("A bp view requires finite increasing start/end coordinates")
    value
  }
  focus_bounds <- range_values(focus)
  focus <- list(start=focus_bounds[1L],end=focus_bounds[2L])
    width <- 1680
    left <- 112
    right <- 1000
    if(compact) {
      width <- max(240L,as.integer(floor(if(is.null(viewport_width)) 800L else viewport_width)))
      left <- if(comparison) 20 else 44
      right <- width-24
    }
    if(inline_measurements) {
      inline_min_width <- 560L
      width <- max(inline_min_width,width)
      coordinate_width <- min(72,max(46,round(width*.062)))
      length_width <- coordinate_width+10
      citation_width <- min(224,max(132,round(width*.22)))
      measurement_left <- width - 12 - 2*coordinate_width - 2*length_width - citation_width
      right <- measurement_left - 16
    }
    stack_label <- comparison && width<630
    axis_domain <- if(is.null(domain)) .primer_overview_domain(
      x,
      folmer_start = focus$start,
      folmer_end = focus$end,
      tick_bp = 100,
      reference_length = reference_length
    ) else setNames(range_values(domain),c("min","max"))
    if(!is.null(domain) && (axis_domain[1L]<0L || axis_domain[2L]>reference_length)) stop("The raw bp view lies outside the supplied reference")
    axis_min <- unname(axis_domain["min"])
    axis_max <- unname(axis_domain["max"])
    scale_x <- function(bp) {
      bounded <- pmin(pmax(bp, axis_min), axis_max)
      left + (bounded - axis_min) / (axis_max - axis_min) * (right - left)
    }
    row_h <- if(comparison) if(stack_label) 67 else 54 else if(inline_measurements || !show_measurements) 62 else if(compact) 82 else 58
    first_row_y <- if(comparison && stack_label) 103 else 88
    last_row_y <- first_row_y + (nrow(x) - 1) * row_h
    folmer_y <- last_row_y + if(compact) 70 else 54
    landmark_coordinates <- suppressWarnings(cbind(as.numeric(landmarks$start),as.numeric(landmarks$end)))
    landmark_valid <- if(nrow(landmarks)) stats::complete.cases(landmark_coordinates) &
      landmark_coordinates[,1L]>=1L & landmark_coordinates[,2L]>=landmark_coordinates[,1L] &
      (is.null(domain) | landmark_coordinates[,2L]<=reference_length) else logical()
    if(nrow(landmarks)) {
      landmarks$start <- landmark_coordinates[,1L]
      landmarks$end <- landmark_coordinates[,2L]
    }
    child_types <- c("domain", "divergent_domain", if (fungal_evidence) "assembly_gap")
    child_landmark <- landmarks$landmark_type %in% child_types
    domain_landmarks <- landmarks[landmark_valid & child_landmark,,drop=FALSE]
    gene_landmarks <- landmarks[landmark_valid & !child_landmark,,drop=FALSE]
    domain_y <- folmer_y+30
    coi_y <- folmer_y + if(compact && marker_id=="COI" && !is.null(folmer_region)) 70L else 40L
    coi_y <- coi_y + if(nrow(domain_landmarks)) 32L else 0L
    height <- coi_y + 42
    start_col <- 1090
    end_col <- 1160
    inclusive_col <- 1250
    informative_col <- 1350
    citation_col <- 1440
    if(inline_measurements) {
      start_col <- measurement_left + coordinate_width/2
      end_col <- start_col + coordinate_width
      inclusive_col <- measurement_left + 2*coordinate_width + length_width/2
      informative_col <- inclusive_col + length_width
      citation_col <- measurement_left + 2*coordinate_width + 2*length_width + 5
    }
    number_x <- 16
    measurements <- list()
    forward_color <- "#2563eb"
    informative_color <- "#9aa6b2"
    reverse_color <- "#dc2626"
    shared_source_color <- "#7c3aed"
    source_link <- function(source_row, x, y, color, prefix = "") {
      if (!nrow(source_row) || is.na(source_row$url[1]) ||
        !nzchar(source_row$url[1])) {
        return(tags$text(
          x = x, y = y, fill = "#6b746f", `font-size` = 10.5,
          paste0(prefix, "source unavailable")
        ))
      }
      tags$a(
        href = source_row$url[1],
        target = "_blank",
        rel = "noopener noreferrer",
        style = "cursor:pointer",
        tags$text(
          x = x, y = y, fill = color, `font-size` = 10.5,
          `text-decoration` = "underline",
          paste0(prefix, source_row$short_citation[1]),
          tags$title(source_row$title[1])
        )
      )
    }
    inline_source <- function(source_row,prefix="",color="#6b746f",fallback="source unavailable") {
      label <- source_row$short_citation[1L]
      if(is.na(label) || !nzchar(label)) label <- fallback
      label <- paste0(prefix,label)
      url <- source_row$url[1L]
      title <- source_row$title[1L]
      if(is.na(title) || !nzchar(title)) title <- label
      line_capacity <- floor((citation_width-10)/6.2)
      lines <- strwrap(label,width=line_capacity)
      if(length(lines)>2L) lines <- c(lines[1L],paste(lines[-1L],collapse=" "))
      list(label=label,url=url,title=title,lines=lines,color=color,line_capacity=line_capacity)
    }
    inline_source_tags <- function(sources,y) {
      line_step <- 12
      source_gap <- 3
      total_height <- (sum(lengths(lapply(sources,`[[`,"lines")))-1)*line_step + (length(sources)-1)*source_gap
      baseline <- y+4-total_height/2
      lapply(sources,function(source) {
        line_tags <- lapply(source$lines,function(line) {
          tag <- tags$tspan(x=citation_col,y=baseline,
            textLength=if(nchar(line)>source$line_capacity) citation_width-10 else NULL,
            lengthAdjust=if(nchar(line)>source$line_capacity) "spacingAndGlyphs" else NULL,line)
          baseline <<- baseline+line_step
          tag
        })
        baseline <<- baseline+source_gap
        linked <- !is.na(source$url) && nzchar(source$url)
        label_tag <- tags$text(fill=if(linked) source$color else "#6b746f",`font-size`=11,
          `text-decoration`=if(linked) "underline" else NULL,tags$title(source$title),line_tags)
        if(linked) tags$a(href=source$url,target="_blank",rel="noopener noreferrer",
          `aria-label`=source$label,style="cursor:pointer",label_tag) else label_tag
      })
    }
    heading_y <- if(inline_measurements) 40 else 20
    children <- list(
      tags$text(
        x = start_col, y = heading_y, `text-anchor` = "middle",
        fill = "#48554e", `font-size` = 11, `font-weight` = 700, "Start bp"
      ),
      tags$text(
        x = end_col, y = heading_y, `text-anchor` = "middle",
        fill = "#48554e", `font-size` = 11, `font-weight` = 700, "End bp"
      ),
      tags$text(
        x = inclusive_col, y = heading_y, `text-anchor` = "middle",
        fill = "#48554e", `font-size` = 11, `font-weight` = 700, "+ primers"
      ),
      tags$text(
        x = informative_col, y = heading_y, `text-anchor` = "middle",
        fill = "#48554e", `font-size` = 11, `font-weight` = 700, "− primers"
      ),
      tags$text(
        x = citation_col, y = heading_y,
        fill = "#48554e", `font-size` = 11, `font-weight` = 700, "Citation(s)"
      ),
      tags$text(
        x = right, y = 20, `text-anchor` = "end",
        fill = "#48554e", `font-size` = if(compact) 13 else 11, `font-weight` = 700,
        paste0("View ", axis_min, "–", axis_max, " bp")
      ),
      tags$line(
        x1 = left, y1 = 52, x2 = right, y2 = 52,
        stroke = "#6d756f", `stroke-width` = 1.5
      )
    )
    if(compact && !inline_measurements) children <- children[6:7]
    if(inline_measurements) children <- append(children,list(tags$line(
      x1=measurement_left,y1=52,x2=width-12,y2=52,stroke="#6d756f",`stroke-width`=1.5)))
    tick_bp <- if(is.null(domain) || axis_max-axis_min<=1500L) 100L else if(axis_max-axis_min<=5000L) 500L else 1000L
    if(compact) {
      target_step <- (axis_max-axis_min)/max(1,(right-left)/62)
      steps <- as.vector(outer(c(1,2,5),10^seq(0,8)))
      tick_bp <- min(steps[steps>=target_step])
    }
    ticks <- if(is.null(domain) && !compact) seq(axis_min,axis_max,100L) else {
      limits <- c(ceiling(axis_min/tick_bp)*tick_bp,floor(axis_max/tick_bp)*tick_bp)
      if(limits[2L]>=limits[1L]) seq(limits[1L],limits[2L],tick_bp) else numeric()
    }
    for (tick in ticks) {
      tx <- scale_x(tick)
      children <- append(children, list(
        tags$line(
          x1 = tx, y1 = 46, x2 = tx, y2 = last_row_y + 25,
          stroke = "#dedbd2", `stroke-width` = 1
        ),
        tags$text(
          x = tx, y = 40, `text-anchor` = "middle",
          fill = "#68736c", `font-size` = if(compact) 12 else 11, tick
        )
      ))
    }
    children <- append(children, list(
      tags$rect(
        x = scale_x(focus$start), y = 55,
        width = scale_x(focus$end) - scale_x(focus$start),
        height = last_row_y - 30, fill = "#f5df73", opacity = .15
      )
    ))
    if(!is.null(export_scope)) export_rows <- vector("list", nrow(x))
    for (i in seq_len(nrow(x))) {
      row <- x[i, ]
      length_status <- row[["length_status"]]
      source_gap <- isTRUE(length_status == "unknown_source_gap")
      tier <- row[["platform_tier"]]
      if (source_gap || is.null(tier) || is.na(tier)) tier <- NULL
      product_color <- if (source_gap) "#a16723" else if (is.null(tier)) informative_color else switch(tier,
        ILLUMINA="#2563eb",PACBIO="#7c3aed",NANOPORE="#0f766e",BEYOND="#64748b",informative_color)
      encoded <- if (source_gap) " encoded" else ""
      product_bp_label <- paste0(row$aligned_amplicon_bp, " bp", encoded)
      internal_bp_label <- paste0(row$targeted_region_bp, " bp", encoded)
      y <- first_row_y + (i - 1) * row_h
      f <- map_primers |> dplyr::filter(pair_id == row$pair_id, direction == "forward") |> dplyr::slice(1)
      r <- map_primers |> dplyr::filter(pair_id == row$pair_id, direction == "reverse") |> dplyr::slice(1)
      if(!nrow(f)) f <- data.frame(primer_name=if("forward_primer" %in% names(row)) row$forward_primer else "Forward primer",source_key=NA_character_)
      if(!nrow(r)) r <- data.frame(primer_name=if("reverse_primer" %in% names(row)) row$reverse_primer else "Reverse primer",source_key=NA_character_)
      forward_label <- if(identical(as.character(row$pair_id),"BR5_ARR5") &&
        identical(as.character(f$primer_name),"B")) "B (BR5)" else f$primer_name
      forward_visible <- row$forward_end>=axis_min && row$forward_start<=axis_max
      reverse_visible <- row$reverse_end>=axis_min && row$reverse_start<=axis_max
      forward_tip_visible <- row$forward_end>=axis_min && row$forward_end<=axis_max
      reverse_tip_visible <- row$reverse_start>=axis_min && row$reverse_start<=axis_max
      product_visible <- row$pair_end>=axis_min && row$pair_start<=axis_max
      product_clipped <- row$pair_start<axis_min || row$pair_end>axis_max
      f1 <- scale_x(row$forward_start)
      f2 <- scale_x(row$forward_end)
      r1 <- scale_x(row$reverse_start)
      r2 <- scale_x(row$reverse_end)
      forward_source <- citations |> dplyr::filter(key == f$source_key[1]) |> dplyr::slice(1)
      reverse_source <- citations |> dplyr::filter(key == r$source_key[1]) |> dplyr::slice(1)
      # Capture the renderer's resolved labels and full intervals, even for clipped lanes.
      if(!is.null(export_scope)) export_rows[[i]] <- list(
        row=i, pair_id=row$pair_id, pair_label=row$pair_label,
        forward_primer=f$primer_name, forward_label=forward_label, reverse_primer=r$primer_name,
        forward_sequence=f[["sequence"]][1], reverse_sequence=r[["sequence"]][1],
        forward_start_bp=row$forward_start, forward_end_bp=row$forward_end,
        reverse_start_bp=row$reverse_start, reverse_end_bp=row$reverse_end,
        pair_start_bp=row$pair_start, pair_end_bp=row$pair_end,
        aligned_amplicon_bp=row$aligned_amplicon_bp, targeted_region_bp=row$targeted_region_bp,
        length_status=length_status, placement_status=row$placement_status,
        window_state=if(!product_visible) "outside" else if(product_clipped) "clipped" else "full",
        outside_overview=row[["outside_overview"]],
        forward_source_key=f$source_key, forward_citation=forward_source$short_citation[1],
        forward_url=forward_source$url[1], reverse_source_key=r$source_key,
        reverse_citation=reverse_source$short_citation[1], reverse_url=reverse_source$url[1])
      application_values <- primer_facets$facet_value[
        primer_facets$pair_id == row$pair_id &
          primer_facets$facet_type == "application"
      ]
      application_labels <- c(
        barcoding = "DNA barcoding", bulk_community = "bulk community",
        edna = "environmental DNA", diet = "dietary metabarcoding"
      )
      use_tags <- if (length(application_values)) {
        unname(application_labels[application_values])
      } else {
        .primer_overview_use_tags(row$use_case, row$target)
      }
      diet <- diet_uses |> dplyr::filter(pair_id == row$pair_id)
      diet_detail <- if (nrow(diet)) paste(paste0(
        "\nDocumented study use: ", diet$study_use,
        "; predator: ", diet$predator,
        "; sample: ", diet$sample_material,
        "; amplified target: ", diet$amplified_role,
        "\nDiet evidence status: ", diet$evidence_status,
        "; source: ", diet$source_key,
        "\nUse note: ", diet$note
      ), collapse = "\n") else ""
      pair_temperatures <- thermal_rows |>
        dplyr::filter(pair_id == row$pair_id) |>
        dplyr::arrange(match(direction, c("forward", "reverse")))
      tm_detail <- if (nrow(pair_temperatures)) {
        paste0(
          "\nEstimated primer Tm (", sodium_mM, " mM salt): ",
          paste(ifelse(is.finite(pair_temperatures$tm_min),
            sprintf("%s %.1f–%.1f °C", pair_temperatures$primer_name, pair_temperatures$tm_min, pair_temperatures$tm_max),
            paste(pair_temperatures$primer_name, "unavailable")
          ), collapse = "; "),
          "\nSuggested pair Ta (starting estimate): ",
          if (is.finite(pair_temperatures$ta_low[1L])) {
            sprintf("%.1f–%.1f °C", pair_temperatures$ta_low[1L], pair_temperatures$ta_high[1L])
          } else "unavailable",
          "\nReported Ta: ",
          if (all(is.na(pair_temperatures$reported_ta_c))) {
            "not reported"
          } else {
            paste0(
              paste(unique(na.omit(pair_temperatures$reported_ta_c)), collapse = ", "),
              " °C"
            )
          }
        )
      } else "\nTemperatures: unavailable for this pair"
      tooltip <- paste0(
        "Map row ", i, ": ", row$pair_label,
        "\nTags: ", paste(use_tags, collapse = " · "),
        "\nIntended target: ", row$target,
        diet_detail,
        if (row$pair_id %in% arthropod_off_target_ids) {
          "\nArthropod reference: off-target binding check only; target coverage not established here"
        } else "",
        "\nPrimers: ", f$primer_name, " + ", r$primer_name,
        tm_detail,
        "\nGene coordinates: ", row$pair_start, "–", row$pair_end,
        "\nAmplicon + primers: ", product_bp_label,
        "\nAmplicon − primers (informative): ", internal_bp_label,
        if (source_gap) "\nThe product crosses an annotated source gap. Physical length and platform fit are unresolved." else "",
        if (marker_id == "COI") paste0("\nInformative bp inside Folmer: ", row$folmer_overlap_bp) else "",
        "\nCoordinates derived from ", marker$coordinate_reference,
        if(!is.null(domain) && !product_visible) "\nOutside this bp window. Full reference coordinates are retained." else
          if(!is.null(domain) && product_clipped) "\nPartly in this bp window; arrowheads appear only at real primer 3′ endpoints within the view." else "",
        if (!is.na(row$placement_status) && row$placement_status != "sequence_aligned") {
          paste0(
            if (marker_id == "18S") "\nPlacement provenance: " else "\nPlacement warning: ",
            row$placement_status
          )
        } else ""
      )
      number_tooltip <- paste0(
        "Map row ", i, "\nPair: ", row$pair_label,
        "\nOligos: ", f$primer_name, " + ", r$primer_name,
        "\nSorting and filtering recalculate this number."
      )
      row_children <- list(
        tags$circle(
          cx = number_x, cy = y, r = 13,
          fill = "#17241d",
          class = "primer-tooltip-target",
          `data-tooltip` = tooltip,
          `aria-label` = paste0("Show map-row details for ", row$pair_label),
          tabindex = "0",
          tags$title(number_tooltip)
        ),
        tags$text(
          x = number_x, y = y + 4,
          `text-anchor` = "middle",
          fill = "#fffdf8", `font-size` = 11, `font-weight` = 800,
          class = "primer-tooltip-target",
          `data-tooltip` = tooltip,
          `aria-label` = paste0("Show map-row details for ", row$pair_label),
          tabindex = "0",
          i,
          tags$title(number_tooltip)
        ),
        tags$line(
          x1 = left, y1 = y + row_h / 2 - 2,
          x2 = width - 12, y2 = y + row_h / 2 - 2,
          stroke = "#e5e2d9", `stroke-width` = 1
        ),
        tags$line(
          x1 = f2, y1 = y, x2 = r1, y2 = y,
          class = "primer-tooltip-target",
          `data-tooltip` = tooltip,
          `aria-label` = paste0("Show map-row details for ", row$pair_label),
          tabindex = "0",
          stroke = product_color, `stroke-width` = 5, `stroke-linecap` = "round",
          `stroke-dasharray` = if (source_gap) "6 4",
          `pointer-events` = "stroke"
        ),
        tags$line(
          x1 = f1, y1 = y, x2 = f2, y2 = y,
          class = "primer-tooltip-target",
          `data-tooltip` = tooltip,
          `aria-label` = paste0("Show map-row details for ", row$pair_label),
          tabindex = "0",
          stroke = forward_color, `stroke-width` = 7, `stroke-linecap` = "round"
        ),
        tags$polygon(
          points = paste(f2, y, f2 - 8, y - 6, f2 - 8, y + 6),
          fill = forward_color,
          class = "primer-tooltip-target",
          `data-tooltip` = tooltip,
          `aria-label` = paste0("Show map-row details for ", row$pair_label),
          tabindex = "0"
        ),
        tags$text(
          x = if(compact) max(left,min(f1,right-nchar(forward_label)*8.4)) else f1 - 7,
          y = if(compact) y-16 else y + 4, `text-anchor` = if(compact) "start" else "end",
          class = "primer-tooltip-target",
          `data-tooltip` = tooltip,
          `aria-label` = paste0("Show map-row details for ", row$pair_label),
          tabindex = "0",
          fill = forward_color, `font-size` = if(compact) 14 else 12, `font-weight` = 700,
          forward_label
        ),
        tags$line(
          x1 = r1, y1 = y, x2 = r2, y2 = y,
          class = "primer-tooltip-target",
          `data-tooltip` = tooltip,
          `aria-label` = paste0("Show map-row details for ", row$pair_label),
          tabindex = "0",
          stroke = reverse_color, `stroke-width` = 7, `stroke-linecap` = "round"
        ),
        tags$polygon(
          points = paste(r1, y, r1 + 8, y - 6, r1 + 8, y + 6),
          fill = reverse_color,
          class = "primer-tooltip-target",
          `data-tooltip` = tooltip,
          `aria-label` = paste0("Show map-row details for ", row$pair_label),
          tabindex = "0"
        ),
        tags$text(
          x = if(compact) min(right,max(r2,left+nchar(r$primer_name)*8.4)) else r2 + 7,
          y = if(compact) y+22 else y + 4, `text-anchor` = if(compact) "end" else "start",
          class = "primer-tooltip-target",
          `data-tooltip` = tooltip,
          `aria-label` = paste0("Show map-row details for ", row$pair_label),
          tabindex = "0",
          fill = reverse_color, `font-size` = if(compact) 14 else 12, `font-weight` = 700,
          r$primer_name
        ),
        tags$text(
          x = start_col, y = y + 4, `text-anchor` = "middle",
          fill = "#34423a", `font-size` = 11, row$pair_start
        ),
        tags$text(
          x = end_col, y = y + 4, `text-anchor` = "middle",
          fill = "#34423a", `font-size` = 11, row$pair_end
        ),
        tags$text(
          x = inclusive_col, y = y + 4, `text-anchor` = "middle",
          fill = "#34423a", `font-size` = 11,
          product_bp_label
        ),
        tags$text(
          x = informative_col, y = y + 4, `text-anchor` = "middle",
          fill = "#34423a", `font-size` = 11,
          internal_bp_label
        )
      )
      if(compact && !inline_measurements) row_children <- row_children[1:10]
      if(comparison) row_children[c(1L,2L,7L,10L)] <- list(NULL)
      if(!is.null(domain)) {
        remove <- c(if(!forward_visible) 5L,if(!forward_tip_visible) 6L,
          if(!reverse_visible) 8L,if(!reverse_tip_visible) 9L,
          if(!product_visible || row$reverse_start-1L<axis_min || row$forward_end+1L>axis_max) 4L)
        if(length(remove)) row_children <- row_children[-unique(remove)]
        if(!comparison && (!product_visible || product_clipped)) row_children <- append(row_children,list(tags$text(
          x=(left+right)/2,y=y+if(compact) 42 else 20,fill="#6b746f",`font-size`=if(compact) 12 else 10,
          if(compact) paste0(if(!product_visible) "Outside this bp window" else "Partly in view", " · ",
            product_bp_label, if (source_gap) " span" else " full length") else
            if(!product_visible) "Outside this bp window" else if (source_gap) "Partly in view · encoded span retained" else
              "Partly in view · full bp length retained")))
      }
      if(compact && show_measurements && !inline_measurements && !comparison && product_visible && !product_clipped) row_children <- append(row_children,list(tags$text(
        class="primer-overview-length",x=(left+right)/2,y=y+42,`text-anchor`="middle",
        fill="#526176",`font-size`=12,
        paste0(product_bp_label," + primers · ",internal_bp_label," internal",
          if (source_gap) " · physical length unresolved"))))
      if(comparison) {
        formatted_bp <- format(row$aligned_amplicon_bp, big.mark=",", trim=TRUE)
        measurement <- if (source_gap) paste0(formatted_bp, " bp encoded · physical length unresolved") else
          paste0(formatted_bp, " bp with primers · ", format(row$targeted_region_bp,big.mark=",",trim=TRUE)," bp between sites")
        length_text <- paste0(measurement,
          if(!product_visible) " · outside view" else if(product_clipped) " · partly shown" else "")
        fit_length_text <- source_gap && 6.4 * nchar(length_text) > right - left
        name_width <- right-left-if(stack_label) 0 else 7*nchar(length_text)+16
        max_name <- max(14L,floor(name_width/7.6))
        label <- row$pair_label
        if(nchar(label)>max_name) label <- paste0(substr(label,1,max_name-1L),"…")
        row_children <- append(row_children,list(
          tags$text(class="primer-comparison-label",x=left,y=y-if(stack_label) 31 else 16,
            fill="#172033",`font-size`=13,`font-weight`=700,label,tags$title(row$pair_label)),
          tags$text(class="primer-overview-length",x=if(stack_label) left else right,y=y-16,
            `text-anchor`=if(stack_label) "start" else "end",
            fill=if (source_gap) "#8a541a" else "#526176",`font-size`=12,
            textLength=if (fit_length_text) right - left, lengthAdjust=if (fit_length_text) "spacingAndGlyphs",
            length_text)))
        row_children <- lapply(row_children,function(tag) {
          if(!is.null(tag)) tag$attribs$tabindex <- NULL
          tag
        })
      } else if(inline_measurements) {
        sources <- if(identical(f$source_key[1],"custom") || identical(r$source_key[1],"custom"))
          list(inline_source(citations[0,,drop=FALSE],fallback="Session input · not saved")) else
          if(identical(f$source_key[1],r$source_key[1])) list(inline_source(forward_source,color=shared_source_color)) else
            list(inline_source(forward_source,"F: ",forward_color),inline_source(reverse_source,"R: ",reverse_color))
        row_children <- append(row_children,inline_source_tags(sources,y))
      } else if(compact) {
        html_source <- function(source_row,prefix="") {
          if(!nrow(source_row)) return(tags$span(paste0(prefix,"source unavailable")))
          label <- as.character(source_row$short_citation[1L])
          if(is.na(label) || !nzchar(label)) label <- "source unavailable"
          url <- as.character(source_row$url[1L])
          if(is.na(url) || !nzchar(url)) tags$span(paste0(prefix,label)) else
            tags$a(href=url,target="_blank",rel="noopener noreferrer",paste0(prefix,label))
        }
        sources <- if(identical(f$source_key[1],"custom") || identical(r$source_key[1],"custom")) tags$span("Session input · not saved") else
          if(identical(f$source_key[1],r$source_key[1])) html_source(forward_source) else
            tagList(html_source(forward_source,"F: "),tags$br(),html_source(reverse_source,"R: "))
        label <- paste0(i," · ",row$pair_label)
        measurements[[i]] <- tags$tr(`data-pair-id`=row$pair_id,`data-product-bp`=row$aligned_amplicon_bp,
          tags$th(scope="row",if(is.null(pair_click_input)) label else tags$button(type="button",class="pair-inspect primer-overview-measurement-button",
            `data-pair-id`=row$pair_id,`data-pair-input`=pair_click_input,`aria-pressed`=if(row$pair_id %in% active_pair_id) "true" else "false",label)),
          tags$td(row$pair_start),tags$td(row$pair_end),tags$td(product_bp_label,
            if (source_gap) tags$small(" · physical length unresolved")),
          tags$td(internal_bp_label),tags$td(sources))
      } else if (identical(f$source_key[1], "custom") ||
        identical(r$source_key[1], "custom")) {
        row_children <- append(row_children, list(tags$text(
          x = citation_col, y = y + 4, fill = "#6b746f", `font-size` = 10.5,
          "Session input · not saved"
        )))
      } else if (identical(f$source_key[1], r$source_key[1])) {
        row_children <- append(row_children, list(
          source_link(forward_source, citation_col, y + 4, shared_source_color)
        ))
      } else {
        row_children <- append(row_children, list(
          source_link(forward_source, citation_col, y - 5, forward_color, "F: "),
          source_link(reverse_source, citation_col, y + 11, reverse_color, "R: ")
        ))
      }
      if(toggle_selection) {
        row_children <- lapply(row_children,function(tag) {
          if(!is.null(tag) && identical(tag$attribs$class,"primer-tooltip-target")) {
            tag$attribs$tabindex <- tag$attribs$`aria-label` <- NULL
          }
          tag
        })
      }
      if(comparison || inline_measurements || !is.null(pair_click_input) || !is.null(active_pair_id) || !is.null(domain)) {
        row_group <- tags$g(class="primer-overview-row",`data-pair-id`=row$pair_id,
          `data-start-bp`=row$pair_start,`data-end-bp`=row$pair_end,`data-product-bp`=row$aligned_amplicon_bp,
          `data-length-status`=length_status,`data-platform-tier`=tier,
          `data-forward-start-bp`=row$forward_start,`data-forward-end-bp`=row$forward_end,
          `data-reverse-start-bp`=row$reverse_start,`data-reverse-end-bp`=row$reverse_end,
          `data-window-state`=if(!product_visible) "outside" else if(product_clipped) "clipped" else "full",
          `data-pair-input`=pair_click_input,role=if(!is.null(pair_click_input)) "button" else NULL,
          tabindex=if(!is.null(pair_click_input)) "0" else NULL,
          `aria-label`=if(!is.null(pair_click_input)) {
            if(toggle_selection) paste0(row$pair_label," · ",row$aligned_amplicon_bp," bp with primers · Compare")
            else if(comparison) paste0("Select ",row$pair_label," · ",length_text) else paste("Inspect",row$pair_label)
          } else NULL,
          `aria-pressed`=if(!is.null(pair_click_input)) if(row$pair_id %in% active_pair_id) "true" else "false" else NULL,
          tags$rect(x=0,y=y-if(comparison) if(stack_label) 43 else 29 else 25,width=width-12,
            height=if(comparison || inline_measurements || !show_measurements) row_h-2 else if(compact) 72 else 52,rx=5,
            fill=if(row$pair_id %in% active_pair_id) "#eef2ff" else "transparent",
            `pointer-events`="all",style=if(!is.null(pair_click_input)) "cursor:pointer" else NULL),row_children,
          if(toggle_selection) tags$path(class="primer-overview-picked-mark",`aria-hidden`="true",
            d=paste0("M 32 ",y-1," l 3 4 l 6 -8"),fill="none",stroke="#4338ca",`stroke-width`=2,
            `stroke-linecap`="round",`stroke-linejoin`="round",`pointer-events`="none"))
        children <- append(children,list(row_group))
      } else children <- append(children, row_children)
    }
    if (marker_id == "COI" && !is.null(folmer_region)) {
      children <- append(children, list(
        tags$text(x = if(compact) left else left - 14, y = if(compact) folmer_y-13 else folmer_y + 4, `text-anchor` = if(compact) "start" else "end", fill = "#6b5720", `font-size` = 12, `font-weight` = 700, "Folmer region"),
        tags$line(x1 = scale_x(folmer_region$start), y1 = folmer_y, x2 = scale_x(folmer_region$end), y2 = folmer_y, stroke = "#d7a62b", `stroke-width` = 10, `stroke-linecap` = "round"),
        tags$text(x = if(compact) left else scale_x(folmer_region$end) + 10, y = if(compact) folmer_y+23 else folmer_y + 4, fill = "#6b5720", `font-size` = if(compact) 12 else 11, paste0(folmer_region$start, "–", folmer_region$end, " · ", folmer_region$length_bp, " bp"))
      ))
    } else {
      for (j in seq_len(nrow(gene_landmarks))) {
        lm <- gene_landmarks[j, ]
        if(lm$end<axis_min || lm$start>axis_max) next
        partial <- fungal_evidence && isTRUE(grepl("partial", lm$boundary_status, ignore.case=TRUE))
        label <- paste0(lm$label, if (partial) " (partial)")
        landmark_children <- list(
          tags$rect(x = scale_x(lm$start), y = folmer_y - 9, width = max(2, scale_x(lm$end) - scale_x(lm$start)),
            height = 18, fill = if (j %% 2) "#9aa6a0" else "#d7dad7",
            stroke = if (partial) "#526176", `stroke-dasharray` = if (partial) "4 2"),
          tags$text(x = (scale_x(lm$start) + scale_x(lm$end)) / 2, y = folmer_y + 4, `text-anchor` = "middle",
            fill = "#17241d", `font-size` = if(compact) 12 else 10, `font-weight` = 700, label)
        )
        if(!fungal_evidence && is.null(domain) && !nrow(domain_landmarks)) children <- append(children,landmark_children)
        else children <- append(children,list(tags$g(class="primer-overview-landmark",
          `data-landmark-id`=lm$landmark_id,`data-landmark-type`=lm$landmark_type,
          `data-start-bp`=lm$start,`data-end-bp`=lm$end,
          `data-boundary-status`=if (fungal_evidence) landmark_field(lm, "boundary_status"),
          `data-evidence-status`=if (fungal_evidence) landmark_field(lm, "evidence_status"),
          `data-source-url`=if (fungal_evidence) landmark_field(lm, "source_url"),
          tags$title(landmark_title(lm, label)),landmark_children)))
      }
    }
    if(nrow(domain_landmarks)) {
      track_label <- paste(c(if (any(domain_landmarks$landmark_type != "assembly_gap")) "Domains",
        if (any(domain_landmarks$landmark_type == "assembly_gap")) "Source gaps"), collapse = " / ")
      children <- append(children,list(tags$text(x=if(compact) left else left-14,y=if(compact) domain_y-13 else domain_y+4,
        `text-anchor`=if(compact) "start" else "end",fill="#6b746f",`font-size`=if(compact) 12 else 11,track_label)))
      for(j in seq_len(nrow(domain_landmarks))) {
        lm <- domain_landmarks[j,,drop=FALSE]
        if(lm$end<axis_min || lm$start>axis_max) next
        partial <- "boundary_status" %in% names(lm) && !is.na(lm$boundary_status) && grepl("partial",lm$boundary_status,ignore.case=TRUE)
        label <- paste0(lm$label,if(partial) " (partial)" else "")
        gap <- lm$landmark_type == "assembly_gap"
        children <- append(children,list(tags$g(class=if (gap) "primer-overview-source-gap" else "primer-overview-domain",
          `data-landmark-id`=lm$landmark_id,`data-parent-landmark`=landmark_field(lm, "parent_landmark"),
          `data-start-bp`=lm$start,`data-end-bp`=lm$end,
          `data-boundary-status`=if (fungal_evidence) landmark_field(lm, "boundary_status"),
          `data-evidence-status`=if (fungal_evidence) landmark_field(lm, "evidence_status"),
          `data-source-url`=if (fungal_evidence) landmark_field(lm, "source_url"),
          tags$title(landmark_title(lm, label)),
          tags$rect(x=scale_x(lm$start),y=domain_y-8,width=max(2,scale_x(lm$end)-scale_x(lm$start)),height=16,
            fill=if (gap) "#f5e8d7" else "#d7dad7",stroke=if (gap) "#a16723" else "#9aa6a0",
            `stroke-dasharray`=if(partial || gap) "3 2"),
          tags$text(x=(scale_x(lm$start)+scale_x(lm$end))/2,y=domain_y+4,`text-anchor`="middle",fill="#17241d",`font-size`=if(compact) 12 else 10,`font-weight`=700,label))))
      }
    }
    children <- append(children, list(
      tags$text(x = if(compact) left else left - 14, y = if(compact) coi_y-13 else coi_y + 4, `text-anchor` = if(compact) "start" else "end", fill = "#17241d", `font-size` = 12, `font-weight` = 700, marker$display_name),
      tags$line(x1 = left, y1 = coi_y, x2 = right, y2 = coi_y, stroke = "#17241d", `stroke-width` = 8, `stroke-linecap` = "round"),
      if(!compact) tags$text(x = right + 10, y = coi_y + 4, fill = "#48554e", `font-size` = 11, paste0(axis_min, "–", min(axis_max, reference_length), " shown · ", marker$reference_version, " is ", format(reference_length, big.mark = ","), " bp"))
    ))
    div(
      class = "primer-map-wrap",
      `data-layout`=if(compact) "compact" else if(!is.null(viewport_width)) "wide" else NULL,
      `data-comparison`=if(comparison) "true" else NULL,
      `data-domain-start`=if(fungal_evidence) axis_min,
      `data-domain-end`=if(fungal_evidence) axis_max,
      `data-inline-measurements`=if(inline_measurements) "true" else NULL,
      if(compact) tags$style(htmltools::HTML(".primer-map-wrap[data-layout='compact']{overflow-x:visible}.primer-map-wrap[data-layout='compact']>.primer-map{width:100%!important;min-width:0!important;max-width:100%;height:auto}.primer-overview-reference{font-size:12px;color:#526176;overflow-wrap:anywhere;margin:4px 0 12px}.primer-overview-measurements{border:1px solid #dbe3ee;border-radius:8px;padding:10px 12px}.primer-overview-measurements>summary{font-size:13px;font-weight:650;cursor:pointer}.primer-overview-measurement-scroll{max-width:100%;overflow:auto;margin-top:10px}.primer-overview-measurements table{border-collapse:collapse;white-space:nowrap;font-size:13px;width:100%}.primer-overview-measurements th,.primer-overview-measurements td{padding:9px 12px;border-bottom:1px solid #e2e8f0;text-align:left;vertical-align:top}.primer-overview-measurement-button{font:inherit;color:#4338ca;background:transparent;border:0;padding:0;text-align:left;cursor:pointer}.primer-overview-measurement-button[aria-pressed='true']{font-weight:750;text-decoration:underline}.primer-overview-measurement-button:focus-visible{outline:2px solid #4f46e5;outline-offset:3px}")),
      if(inline_measurements) tags$style(htmltools::HTML(".primer-map-wrap[data-inline-measurements='true']{overflow-x:auto}")),
      if(!is.null(pair_click_input)) tags$script(htmltools::HTML("if(!window.atlasPrimerOverviewClick){window.atlasPrimerOverviewClick=true;function atlasPrimerOverviewSelect(e){var row=e.target.closest('.primer-overview-row[data-pair-input]');if(!row||e.target.closest('a')||!window.Shiny)return;if(e.type==='keydown'&&(e.repeat||(e.key!=='Enter'&&e.key!==' ')))return;if(e.type==='keydown')e.preventDefault();Shiny.setInputValue(row.dataset.pairInput,{pair:row.dataset.pairId,nonce:Date.now()},{priority:'event'});}document.addEventListener('click',atlasPrimerOverviewSelect);document.addEventListener('keydown',atlasPrimerOverviewSelect);}")),
      if(!is.null(export_scope)) div(class="primer-direct-exports",
        style="display:flex;flex-wrap:wrap;align-items:center;gap:6px;margin:0 0 8px",
        `data-export`=as.character(jsonlite::toJSON(list(
          view=list(marker_id=marker_id,coordinate_reference=marker$coordinate_reference,
            reference_version=marker$reference_version,axis_start_bp=axis_min,axis_end_bp=axis_max,
            scope=export_scope),rows=export_rows),auto_unbox=TRUE,na="null",null="null",digits=NA)),
        lapply(c("svg","csv","html"),function(fmt)
          tags$button(type="button",class="btn btn-outline-secondary btn-sm",`data-map-format`=fmt,
            switch(fmt,svg="Download SVG",csv="Table CSV",html="Printable table"))),
        tags$small(paste0(export_scope," · ",nrow(x),if(nrow(x)==1L) " pair" else " pairs"))),
      tags$svg(
        class = "primer-map", viewBox = paste(0, 0, width, height),
        style=if(inline_measurements) paste0("min-width:",inline_min_width,"px!important;") else NULL,
        role = if(comparison || inline_measurements || !is.null(pair_click_input)) "group" else "img",
        `aria-label` = paste0(
          "Interactive ", marker$display_name, " primer binding map showing base pairs ",
          axis_min, " through ", axis_max,
          if(comparison) ". Each row shows the product length with primers and the bases between sites."
            else if(inline_measurements) ". Measurements and sources are shown beside each numbered row."
            else ". Rows are numbered in their current displayed order."
        ),
        children
      ),
      if(compact) tags$p(class="primer-overview-reference",paste0(axis_min,"–",min(axis_max,reference_length)," bp shown · ",marker$coordinate_reference," · ",
        marker$reference_version," is ",format(reference_length,big.mark=",")," bp. Product lengths include both primers.")),
      if(compact && !comparison && !inline_measurements && show_measurements) tags$details(class="primer-overview-measurements",tags$summary("Measurements and sources"),
        div(class="primer-overview-measurement-scroll",tags$table(
          tags$thead(tags$tr(lapply(c("Combination","Start bp","End bp","+ primers","− primers","Citation(s)"),function(label) tags$th(scope="col",label)))),
          tags$tbody(measurements))))
    )
}
