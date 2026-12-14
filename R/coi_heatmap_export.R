# File serialization and live computation can fall on opposite sides of a
# decimal rounding tie. Normalize numerical noise for display only.
coi_heatmap_number <- function(value) round(signif(value, 12) * 10) / 10

# The Shiny grid and both downloads use one ordered comparison snapshot.
coi_heatmap_view <- function(scores, pairs, choices, version) {
  pairs <- intersect(pairs, unname(choices))
  if (!length(pairs) || !nrow(scores)) return(NULL)
  scores <- as.data.frame(scores[scores$pair_id %in% pairs, , drop = FALSE])
  orders <- sort(unique(as.character(scores$order)))
  if (!length(orders)) return(NULL)
  key <- function(x, y) paste(x, y, sep = "\034")
  ids <- key(scores$order, scores$pair_id)
  if (anyDuplicated(ids)) stop("The COI comparison has multiple rows for one group and pair.")
  group <- rep(orders, each = length(pairs))
  pair <- rep(pairs, times = length(orders))
  i <- match(key(group, pair), ids)
  labels <- names(choices)[match(pairs, choices)]
  fields <- c("n_templates", "n_pair_scorable", "pair_scorable_fraction", "pair_median_penalty",
              "pair_p90_penalty", "terminal_3_mismatch_fraction", "evaluation_mode", "evidence_class")
  cells <- data.frame(reference_version = version, order = group, pair_id = pair,
    pair_label = rep(labels, times = length(orders)), scores[i, intersect(fields, names(scores)), drop = FALSE],
    row.names = NULL, stringsAsFactors = FALSE)
  v <- cells$pair_median_penalty
  valid <- is.finite(v)
  cap <- if (any(valid)) max(1, unname(stats::quantile(v[valid], .95))) else 1
  palette <- grDevices::colorRampPalette(c("#b9ddc9", "#efd787", "#efaa90"))(101)
  cells$state <- ifelse(is.na(i), "absent", ifelse(valid, "scored", "unscorable"))
  cells$color <- NA_character_
  cells$color[valid] <- palette[1 + round(100 * pmin(1, log1p(v[valid]) / log1p(cap)))]
  list(cells = cells, pairs = pairs, orders = orders, labels = labels, cap = cap, version = version)
}

coi_heatmap_csv <- function(view, path) {
  x <- view$cells
  # The pair label can be a user-supplied name. Preserve it as literal spreadsheet text.
  for (field in names(x)[vapply(x, is.character, logical(1))]) {
    unsafe <- which(grepl("^[[:space:]]*[=+@-]", x[[field]]))
    if (length(unsafe)) x[[field]][unsafe] <- paste0("'", x[[field]][unsafe])
  }
  utils::write.csv(x, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
}

coi_heatmap_svg <- function(view) {
  stopifnot(nrow(view$cells) > 0L)
  escape <- function(x) as.character(htmltools::htmlEscape(
    gsub("[[:cntrl:]]", " ", as.character(x)), attribute = TRUE))
  text <- function(x, y, value, size = 14, weight = 400, color = "#152e36", anchor = "start") {
    sprintf('<text x="%s" y="%s" font-size="%s" font-weight="%s" fill="%s" text-anchor="%s">%s</text>',
            x, y, size, weight, color, anchor, escape(value))
  }
  nx <- length(view$pairs)
  ny <- length(view$orders)
  rh <- 49L
  x0 <- max(170L, 36L + 10L * max(nchar(view$orders)))
  # Distribute the space reserved for the legend across small comparisons.
  cw <- max(142L, ceiling((790L - x0 - 22L) / nx))
  chars <- max(1L, floor((cw - 12L) / 10L))
  # Wrap long session names even if they contain no spaces.
  lines <- lapply(view$labels, function(s) {
    start <- seq.int(1L, max(1L, nchar(s)), by = chars)
    substring(s, start, start + chars - 1L)
  })
  y0 <- 98L + max(lengths(lines)) * 17L
  w <- x0 + nx * cw + 22L
  y1 <- y0 + ny * rh
  h <- y1 + 130L
  header <- c(
    sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" role="img" aria-labelledby="heading description">', w, h, w, h),
    '<title id="heading">COI mismatch overview</title>',
    sprintf('<desc id="description">%d groups and %d primer pairs. The numbers are model penalties and reference availability. They do not predict amplification.</desc>', ny, nx),
    '<defs><pattern id="na" width="8" height="8" patternUnits="userSpaceOnUse"><rect width="8" height="8" fill="#eef2f6"/><path d="M0 8L8 0" stroke="#d7dfe7" stroke-width="2"/></pattern></defs>',
    '<rect width="100%" height="100%" fill="white"/><g font-family="Arial, Helvetica, sans-serif">',
    text(22, 38, "COI mismatch overview", 25, 700),
    text(22, 63, paste("Primer Atlas", view$version, paste(ny, "groups"), paste(nx, "primer pairs"), sep = "   ·   "), 14, 400, "#445769"),
    text(22, y0 - 12, "Study group", 14, 700))
  columns <- vapply(seq_len(nx), function(j) {
    s <- lines[[j]]
    paste(text(x0 + (j - 0.5) * cw, y0 - 12 - (length(s) - seq_along(s)) * 17,
               s, 13, 700, anchor = "middle"), collapse = "\n")
  }, character(1))
  groups <- text(22, y0 + (seq_len(ny) - 0.5) * rh + 4, view$orders, 14, 600)
  d <- view$cells
  cells <- vapply(seq_len(nrow(d)), function(i) {
    x <- x0 + ((i - 1L) %% nx) * cw
    y <- y0 + ((i - 1L) %/% nx) * rh
    scored <- d$state[i] == "scored"
    absent <- d$state[i] == "absent"
    fill <- if (scored) d$color[i] else "url(#na)"
    value <- if (scored) coi_heatmap_number(d$pair_median_penalty[i]) else if (absent) "—" else "NA"
    sub <- if (absent) "No row" else if (!scored) "0% available" else
      paste0(round(d$pair_scorable_fraction[i] * 100), "% available")
    paste0('<g data-pair="', escape(d$pair_id[i]), '" data-order="', escape(d$order[i]), '">',
      '<title>', escape(paste(d$order[i], d$pair_label[i], value, sub, sep = " · ")), '</title>',
      sprintf('<rect x="%s" y="%s" width="%s" height="%s" rx="5" fill="%s"/>', x+2, y+2, cw-4, rh-4, fill),
      text(x+cw/2, y+21, value, 16, 700, anchor = "middle"),
      text(x+cw/2, y+37, sub, 12, 400, anchor = "middle"), '</g>')
  }, character(1))
  legend <- c("#b9ddc9", "#efd787", "#efaa90", "url(#na)")
  lx <- c(22, 143, 260, 440)
  footer <- c(
    sprintf('<rect x="%s" y="%s" width="19" height="15" rx="2" fill="%s"/>', lx, y1 + 18, legend),
    text(lx + 25, y1 + 31, c("Lower", "Middle", "Higher", "Unavailable"), 13),
    text(22, y1 + 56, sprintf("Median PrimerMiner pair penalty. Relative log scale capped at %.2f for this selection.", view$cap), 13),
    text(22, y1 + 80, "Availability is the share of templates with both sites scorable. NA means none were scorable. A dash means no row.", 13),
    text(22, y1 + 104, "Reference evidence alone cannot establish PCR success. The companion CSV includes counts and unrounded values.", 13),
    '</g></svg>')
  paste(c(header, columns, groups, cells, footer), collapse = "\n")
}
