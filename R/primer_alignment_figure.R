# Shared point-based layout for the editable SVG and landscape print PDF.
# The caller supplies an already verified slice and mapped primer spans.
.primer_alignment_wrap <- function(value, width) {
  lines <- strwrap(value, width = width + 1L)
  unlist(lapply(lines, function(line) {
    start <- seq.int(1L, nchar(line), by = width)
    substring(line, start, start + width - 1L)
  }), use.names = FALSE)
}

.primer_alignment_figure_layout <- function(context) {
  page_width <- 792
  page_height <- 612
  labels <- paste0(names(context$aligned), ifelse(names(context$aligned) == context$reference_accession, " (ref.)", ""))
  label_width <- min(32L, max(nchar(labels, type = "width")))
  label_lines <- lapply(labels, .primer_alignment_wrap, width = label_width)
  row_height <- max(23, 12 + 10 * max(lengths(label_lines)))
  x_first <- max(132, 46 + 5.4 * label_width)
  cell_width <- 9.5
  n_columns <- floor((page_width - 34 - x_first) / cell_width)

  title <- .primer_alignment_wrap(context$pair_label, width = 58L)
  snapshot <- .primer_alignment_wrap(
    paste("Reference", context$reference_accession, "| Frozen snapshot", context$snapshot_id), width = 80L)
  content_top <- 106 + 16 * (length(title) - 1L) + 13 * (length(snapshot) - 1L)
  panel_overhead <- 58
  content_bottom <- page_height - 85
  usable_height <- content_bottom - content_top
  n_rows <- floor((usable_height - panel_overhead) / row_height)
  if (n_rows < 1L) stop("The alignment figure labels exceed the print page dimensions.")

  split_every <- function(n, size) split(seq_len(n), (seq_len(n) - 1L) %/% size)
  column_groups <- split_every(length(context$columns), n_columns)
  row_groups <- split_every(length(context$aligned), n_rows)
  panels <- unlist(lapply(column_groups, function(columns) {
    lapply(row_groups, function(rows) list(columns = columns, rows = rows))
  }), recursive = FALSE)
  pages <- list()
  page <- list()
  top <- content_top
  for (panel in panels) {
    panel_height <- panel_overhead + length(panel$rows) * row_height
    if (top + panel_height > content_bottom) {
      pages[[length(pages) + 1L]] <- page
      page <- list()
      top <- content_top
    }
    panel$top <- top
    page[[length(page) + 1L]] <- panel
    top <- top + panel_height
  }
  pages[[length(pages) + 1L]] <- page
  list(width = page_width, height = page_height, pages = pages, title = title,
       snapshot = snapshot, x_first = x_first, cell_width = cell_width,
       row_height = row_height, label_lines = label_lines)
}

# A tick is centered on an actual column. Near-adjacent endpoint and decade
# labels are omitted to keep both coordinate rulers legible at print size.
.primer_alignment_ticks <- function(coordinates, labels_width = 4L) {
  available <- which(!is.na(coordinates))
  if (!length(available)) return(integer())
  endpoints <- unique(c(available[1L], tail(available, 1L)))
  if (length(endpoints) == 2L && diff(endpoints) < labels_width) endpoints <- endpoints[1L]
  interior <- available[coordinates[available] %% 10L == 0L]
  interior <- interior[vapply(interior, function(i) all(abs(i - endpoints) >= labels_width), logical(1))]
  sort(c(endpoints, interior))
}

.primer_alignment_draw_page <- function(context, layout, page, draw) {
  ink <- "#20262D"
  muted <- "#4F5A65"
  rule <- "#CBD1D8"
  difference <- "#FCE2C8"
  difference_ink <- "#713719"
  gap <- "#EBEDF1"
  site_color <- c(forward = "#00666B", reverse = "#553B83")
  reference <- strsplit(context$aligned[[context$reference_accession]], "", fixed = TRUE)[[1L]]
  sequences <- strsplit(context$aligned, "", fixed = TRUE)
  sites_by_accession <- split(context$sites, context$sites$accession)

  arrow <- function(x0, x1, y, strand, color, continues = FALSE, dashed = FALSE) {
    draw$line(x0, y, x1, y, color, 1.25, dashed = dashed)
    tip <- if (strand == 1L) x1 else x0
    if (continues) tip <- (x0 + x1) / 2 + 3 * strand
    if (x1 - x0 >= 6) {
      back <- tip - 4 * strand
      if (continues) {
        draw$line(back, y - 2.4, tip, y, color, 0.85)
        draw$line(back, y + 2.4, tip, y, color, 0.85)
      } else {
        draw$polygon(c(back, tip, back), c(y - 2.7, y, y + 2.7), color)
      }
    }
  }
  draw$rect(0, 0, layout$width, layout$height, "white")
  draw$text(34, 39, "Primer alignment", 21, ink, bold = TRUE)
  pair_y <- 62 + 16 * (seq_along(layout$title) - 1L)
  draw$text(34, pair_y, layout$title, 13, ink, bold = TRUE)
  snapshot_y <- tail(pair_y, 1L) + 17 + 13 * (seq_along(layout$snapshot) - 1L)
  draw$text(34, snapshot_y, layout$snapshot, 9.3, muted)
  draw$text(34, tail(snapshot_y, 1L) + 14, paste0(
    "Selected window ", min(context$columns), "-", max(context$columns), " alignment columns | ",
    length(context$aligned), if (length(context$aligned) == 1L) " template" else " templates"
  ), 9.3, muted)

  for (panel in layout$pages[[page]]) {
    indices <- panel$columns
    columns <- context$columns[indices]
    bp <- context$reference_bp[indices]
    left <- layout$x_first + (seq_along(columns) - 1L) * layout$cell_width
    center <- left + layout$cell_width / 2
    right <- tail(left, 1L) + layout$cell_width
    top <- panel$top
    panel_title <- paste0("Alignment columns ", columns[1L], "-", tail(columns, 1L))
    if (length(panel$rows) != length(context$aligned)) {
      panel_title <- paste0(panel_title, " | templates ", panel$rows[1L], "-",
                            tail(panel$rows, 1L), " of ", length(context$aligned))
    }
    draw$line(34, top + 5, layout$width - 34, top + 5, rule, 0.65)
    draw$text(34, top + 20, panel_title, 10, ink, bold = TRUE)
    draw$text(34, top + 35, "Alignment col.", 8, muted)
    draw$text(34, top + 49, "Reference bp", 8, muted)
    for (axis in list(list(values = columns, y = top + 35), list(values = bp, y = top + 49))) {
      ticks <- .primer_alignment_ticks(axis$values)
      if (length(ticks)) {
        draw$text(center[ticks], axis$y, as.character(axis$values[ticks]), 8, muted, center = TRUE, mono = TRUE)
        draw$line(center[ticks], axis$y + 2.5, center[ticks], axis$y + 4.5, muted, 0.6)
      } else {
        draw$text(left[1L], axis$y, "No reference bases in this strip", 8, muted)
      }
    }
    draw$line(left[1L], top + 55, right, top + 55, rule, 0.65)

    for (j in seq_along(panel$rows)) {
      row <- panel$rows[j]
      accession <- names(sequences)[row]
      y <- top + 68 + (j - 1L) * layout$row_height
      is_reference <- accession == context$reference_accession
      if (!is.null(draw$begin_row)) draw$begin_row(accession, min(columns), max(columns))
      labels <- layout$label_lines[[row]]
      draw$text(34, y + 10 * (seq_along(labels) - 1L), labels, 8.7, ink, bold = is_reference, mono = TRUE)
      bases <- sequences[[row]][indices]
      gaps <- bases == "-"
      differs <- !gaps & bases != reference[indices]
      states <- ifelse(gaps, "gap", ifelse(differs, "difference", "match"))
      fills <- c(gap = gap, difference = difference, match = "white")
      draw$rect(left, y - 7.4, layout$cell_width, 10.5, fills[states], states)
      draw$text(center[!differs], y, bases[!differs], 9, ifelse(gaps[!differs], muted, ink),
                mono = TRUE, center = TRUE, columns = columns[!differs])
      draw$text(center[differs], y, bases[differs], 9, difference_ink,
                mono = TRUE, center = TRUE, bold = TRUE, columns = columns[differs])
      sites <- sites_by_accession[[accession]]
      for (i in seq_len(if (is.null(sites)) 0L else nrow(sites))) {
        site <- sites[i, , drop = FALSE]
        bounds <- sort(c(site$start_col, site$end_col), na.last = TRUE)
        if (anyNA(bounds) || bounds[1L] > tail(columns, 1L) || bounds[2L] < columns[1L]) next
        strand <- site$strand
        color <- unname(site_color[site$direction])
        overlaps <- which(columns >= bounds[1L] & columns <= bounds[2L])
        site_left <- left[overlaps[1L]]
        site_right <- tail(left[overlaps], 1L) + layout$cell_width
        clipped <- if (strand == 1L) bounds[2L] > tail(columns, 1L) else bounds[1L] < columns[1L]
        lane_y <- y + if (site$direction == "forward") 6.4 else 10
        if (!is.null(draw$begin_site)) draw$begin_site(site, bounds)
        arrow(site_left + 0.4, site_right - 0.4, lane_y, strand, color, clipped, dashed = site$direction == "reverse")
        if (!is.null(draw$end_site)) draw$end_site()
      }
      if (!is.null(draw$end_row)) draw$end_row()
    }
  }

  legend_y <- layout$height - 54
  draw$line(34, legend_y - 16, layout$width - 34, legend_y - 16, rule, 0.65)
  draw$rect(34, legend_y - 7.2, 10, 10, difference)
  draw$text(39, legend_y, "A", 8, difference_ink, bold = TRUE, mono = TRUE, center = TRUE)
  draw$text(49, legend_y, "Different base symbol", 8.8, ink)
  draw$rect(159, legend_y - 7.2, 10, 10, gap)
  draw$text(164, legend_y, "-", 8, muted, mono = TRUE, center = TRUE)
  draw$text(174, legend_y, "Alignment gap", 8.8, ink)
  arrow(265, 284, legend_y - 2, 1L, site_color[["forward"]])
  draw$text(290, legend_y, "Forward primer", 8.8, ink)
  arrow(378, 397, legend_y - 2, -1L, site_color[["reverse"]], dashed = TRUE)
  draw$text(403, legend_y, "Reverse primer", 8.8, ink)
  draw$text(34, legend_y + 16, "Differences are relative to the reference. Reference gaps have no bp coordinate.", 8.6, muted)
  draw$text(34, legend_y + 28,
            "Arrows point 5' to 3' across each site span, including intervening gaps. Open heads indicate continuation.", 8.6, muted)
  draw$text(layout$width - 34, layout$height - 20,
            paste0(page, " / ", length(layout$pages)), 8.6, muted, right = TRUE)
}

.primer_alignment_svg_page <- function(context, layout, page) {
  elements <- list()
  number <- function(x) formatC(x, digits = 2L, format = "f", decimal.mark = ".")
  add <- function(value) {
    elements[[length(elements) + 1L]] <<- value
  }
  draw <- list(
    begin_row = function(accession, first, last) add(sprintf(
      '<g class="alignment-row" data-accession="%s" data-first-column="%d" data-last-column="%d">',
      htmltools::htmlEscape(accession, attribute = TRUE), first, last)),
    end_row = function() add("</g>"),
    begin_site = function(site, bounds) add(sprintf(
      '<g class="primer-span" data-direction="%s" data-strand="%d" data-start-column="%d" data-end-column="%d">',
      site$direction, site$strand, bounds[1L], bounds[2L])),
    end_site = function() add("</g>"),
    rect = function(x, y, w, h, color, state = NULL) {
      state <- if (is.null(state)) "" else sprintf(' data-state="%s"', state)
      add(sprintf('<rect x="%s" y="%s" width="%s" height="%s" fill="%s"%s/>',
                  number(x), number(y), number(w), number(h), color, state))
    },
    text = function(x, y, label, size, color, bold = FALSE, mono = FALSE, center = FALSE, right = FALSE, columns = NULL) {
      if (!length(label)) return(invisible(NULL))
      anchor <- if (center) "middle" else if (right) "end" else "start"
      family <- if (mono) "Courier New, monospace" else "Helvetica, Arial, sans-serif"
      columns <- if (is.null(columns)) "" else sprintf(' data-alignment-column="%d"', columns)
      add(sprintf(paste0('<text x="%s" y="%s" font-family="%s" font-size="%s" text-anchor="%s" ',
                        'font-weight="%s" fill="%s"%s>%s</text>'),
                  number(x), number(y), family, number(size), anchor, if (bold) "bold" else "normal", color, columns,
                  htmltools::htmlEscape(label)))
    },
    line = function(x0, y0, x1, y1, color, width, dashed = FALSE) {
      style <- if (dashed) ' stroke-dasharray="3 2"' else ""
      add(sprintf('<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="%s" stroke-width="%s"%s/>',
                  number(x0), number(y0), number(x1), number(y1), color, number(width), style))
    },
    polygon = function(x, y, color) {
      add(sprintf('<polygon points="%s" fill="%s"/>', paste(sprintf("%s,%s", number(x), number(y)), collapse = " "), color))
    }
  )
  .primer_alignment_draw_page(context, layout, page, draw)
  c(sprintf('<g id="page-%d" transform="translate(0 %d)">', page, (page - 1L) * layout$height),
    unlist(elements, use.names = FALSE), "</g>")
}

.primer_alignment_write_pdf <- function(context, layout, path) {
  grDevices::pdf(path, width = layout$width / 72, height = layout$height / 72,
                 title = "Primer alignment", encoding = "WinAnsi", useDingbats = FALSE)
  on.exit(grDevices::dev.off(), add = TRUE)
  point <- function(x) grid::unit(x, "bigpts")
  y_point <- function(y) point(layout$height - y)
  draw <- list(
    rect = function(x, y, w, h, color, state = NULL) {
      grid::grid.rect(point(x), y_point(y), width = point(w), height = point(h), just = c("left", "top"),
                      gp = grid::gpar(fill = color, col = NA))
    },
    text = function(x, y, label, size, color, bold = FALSE, mono = FALSE, center = FALSE, right = FALSE, columns = NULL) {
      if (!length(label)) return(invisible(NULL))
      anchor <- if (center) "centre" else if (right) "right" else "left"
      # PDF's portable core fonts cover WinAnsi. The SVG and caption retain the
      # full Unicode strings if a display label falls outside that repertoire.
      labels <- iconv(iconv(enc2utf8(label), from = "UTF-8", to = "CP1252", sub = "?"), from = "CP1252", to = "UTF-8")
      grid::grid.text(labels, point(x), y_point(y - 0.07 * size), just = c(anchor, "bottom"),
                      gp = grid::gpar(col = color, fontsize = size, fontfamily = if (mono) "mono" else "sans",
                                      fontface = if (bold) "bold" else "plain"))
    },
    line = function(x0, y0, x1, y1, color, width, dashed = FALSE) {
      grid::grid.segments(point(x0), y_point(y0), point(x1), y_point(y1),
                          gp = grid::gpar(col = color, lwd = width / 0.75, lineend = "butt",
                                          lty = if (dashed) "dashed" else "solid"))
    },
    polygon = function(x, y, color) {
      grid::grid.polygon(point(x), y_point(y), gp = grid::gpar(col = NA, fill = color))
    }
  )
  for (page in seq_along(layout$pages)) {
    grid::grid.newpage()
    .primer_alignment_draw_page(context, layout, page, draw)
  }
  invisible(path)
}

primer_alignment_write_figure <- function(context, svg_file, pdf_file = NULL) {
  layout <- .primer_alignment_figure_layout(context)
  pages <- seq_along(layout$pages)
  height <- layout$height * length(pages)
  svg <- c('<?xml version="1.0" encoding="UTF-8"?>',
    sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="11in" height="%sin" viewBox="0 0 %d %d" xml:lang="en">',
            format(height / 72, decimal.mark = ".", trim = TRUE), layout$width, height),
    '<title>Primer alignment</title>',
    paste0('<desc>', htmltools::htmlEscape(paste("Primer pair", context$pair_label, "| Reference",
      context$reference_accession, "| Frozen snapshot", context$snapshot_id)), '</desc>'),
    unlist(lapply(pages, function(page) .primer_alignment_svg_page(context, layout, page)), use.names = FALSE),
    '</svg>')
  writeLines(enc2utf8(svg), svg_file, useBytes = TRUE)
  if (!is.null(pdf_file)) .primer_alignment_write_pdf(context, layout, pdf_file)
  invisible(list(svg = svg_file, pdf = pdf_file, pages = length(pages)))
}
