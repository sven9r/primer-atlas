# The vendored Natural Earth basemap uses a 720 x 360 equirectangular projection.
# Points use the same projection and are grouped only at identical coordinates.
reference_origin_world_map <- function(points, group_labels = c(Origin = "Reported origins"),
                                       basemap_url = "world-origin-basemap.svg") {
  tags <- htmltools::tags
  colors <- c(Origin = "#22684d", A = "#165ea8", B = "#a44228")
  groups <- intersect(names(group_labels), names(colors))
  if (nrow(points)) {
    points <- dplyr::filter(
      points, group %in% groups, is.finite(latitude), is.finite(longitude),
      abs(latitude) <= 90, abs(longitude) <= 180
    )
    if (!"n" %in% names(points)) points$n <- rep(1L, nrow(points))
    if (!"label" %in% names(points)) points$label <- rep(NA_character_, nrow(points))
    if (any(!is.finite(points$n) | points$n < 1 | points$n != floor(points$n))) {
      stop("Map reference counts must be positive whole numbers.")
    }
    points$group <- as.character(points$group)
    points <- points |>
      dplyr::group_by(group, latitude, longitude) |>
      dplyr::summarise(
        n = sum(n),
        label = paste(sort(unique(label[!is.na(label) & nzchar(label)])), collapse = " / "),
        .groups = "drop"
      ) |>
      dplyr::arrange(group) |>
      dplyr::group_by(latitude, longitude) |>
      dplyr::mutate(
        radius = pmin(10, 4 + 2 * log10(n)),
        ring = dplyr::row_number() - 1L,
        radius = ifelse(ring == 0L, radius, max(radius) + 2.5 * ring)
      ) |>
      dplyr::ungroup() |>
      dplyr::arrange(ring, dplyr::desc(n))
  }

  count_text <- function(n, singular, plural) {
    paste(format(n, big.mark = ",", scientific = FALSE, trim = TRUE),
          if (n == 1L) singular else plural)
  }
  map_count <- function(rows) {
    positions <- nrow(unique(rows[c("latitude", "longitude")]))
    paste(count_text(sum(rows$n), "reference", "references"), "at",
          count_text(positions, "reported position", "reported positions"))
  }

  if (!nrow(points)) {
    return(tags$p(class = "callout tiny", "No usable reported coordinates in this selection."))
  }

  legend <- lapply(groups, function(group) {
    label <- group_labels[[group]]
    color <- colors[[group]]
    rows <- points[points$group == group, , drop = FALSE]
    tags$li(
      tags$span(
        `aria-hidden` = "true",
        style = paste0("display:inline-block;width:.7em;height:.7em;border-radius:50%;",
                       "margin-right:.45em;background:", color)
      ),
      tags$strong(label), " · ", map_count(rows)
    )
  })
  circles <- lapply(seq_len(nrow(points)), function(i) {
    point <- points[i, , drop = FALSE]
    group <- point$group
    label <- paste(unique(c(group_labels[[group]], if (nzchar(point$label)) point$label)), collapse = " · ")
    is_ring <- point$ring > 0L
    coordinates <- paste(format(point$latitude, scientific = FALSE, trim = TRUE),
                         format(point$longitude, scientific = FALSE, trim = TRUE), sep = "°, ")
    tags$circle(
      cx = 360 + 2 * point$longitude, cy = 180 - 2 * point$latitude,
      r = point$radius, fill = if (is_ring) "none" else colors[[group]], `fill-opacity` = 0.8,
      stroke = if (is_ring) colors[[group]] else "#fff",
      `stroke-width` = if (is_ring) 1.8 else 1.2,
      `data-group` = group, `data-references` = point$n,
      tags$title(paste(label, count_text(point$n, "reference", "references"),
                       paste0(coordinates, "° (lat, lon)"), sep = " · "))
    )
  })
  tags$div(
    class = "atlas-origin-world-map",
    tags$svg(
      xmlns = "http://www.w3.org/2000/svg", viewBox = "-12 -12 744 384",
      role = "img", `aria-label` = paste("World map of specimen origins.", map_count(points)),
      style = "display:block;width:100%;height:auto;max-width:62rem;",
      tags$image(href = basemap_url, width = 720, height = 360, `aria-hidden` = "true"),
      circles
    ),
    tags$ul(class = "d-flex flex-wrap gap-3 list-unstyled small mb-2", legend)
  )
}
