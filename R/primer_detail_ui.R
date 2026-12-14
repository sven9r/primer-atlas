# Optional fungal detail view.
primerDetailUI <- function(id) {
  ns <- shiny::NS(id)
  ids <- jsonlite::toJSON(list(
    panel = ns("detail_panel"), canvas = ns("detail_canvas"),
    open = ns("detail_open"), width = ns("detail_width")
  ), auto_unbox = TRUE)

  shiny::tagList(
    shiny::tags$details(
      id = ns("detail_panel"), class = "primer-detail atlas-workspace",
      shiny::tags$summary(
        shiny::span(class = "primer-detail-open-label", "Detailed map"),
        shiny::span(class = "primer-detail-close-label", "Back to evidence")
      ),
      shiny::tags$section(class = "primer-detail-body atlas-panel",
        shiny::h2("Detailed map"),
        shiny::div(class = "primer-detail-toolbar",
          shiny::div(class = "atlas-segmented primer-detail-mode",
            shiny::radioButtons(ns("detail_mode"), "Map view",
              choices = c("Amplicons" = "amplicons", "Primer sites" = "sites"),
              selected = "amplicons", inline = TRUE)),
          shiny::uiOutput(ns("detail_controls"), class = "primer-detail-controls")),
        shiny::div(id = ns("detail_canvas"), class = "primer-detail-canvas",
          shiny::uiOutput(ns("detail_map"))))
    ),
    shiny::tags$script(shiny::HTML(paste0(
      "(function(ids) {
        $(function() {
          var panel = document.getElementById(ids.panel);
          var canvas = document.getElementById(ids.canvas);
          if (!panel || !canvas || panel.dataset.primerDetailBound) return;
          panel.dataset.primerDetailBound = 'true';
          var lastWidth = 0;

          function sendWidth() {
            if (!panel.open || !window.Shiny || typeof Shiny.setInputValue !== 'function') return;
            var width = Math.floor(canvas.getBoundingClientRect().width);
            if (width > 0 && width !== lastWidth) {
              lastWidth = width;
              Shiny.setInputValue(ids.width, width, {priority: 'event'});
            }
          }

          function reportOpen() {
            if (!window.Shiny || typeof Shiny.setInputValue !== 'function') return;
            Shiny.setInputValue(ids.open, panel.open, {priority: 'event'});
            if (panel.open) requestAnimationFrame(sendWidth);
          }

          // The surrounding workflow controls visibility. A hidden open
          // disclosure would also suppress the next marker's evidence.
          function closeIfHidden() {
            if (panel.open && !panel.getClientRects().length) panel.open = false;
          }

          panel.addEventListener('toggle', reportOpen);
          $(panel.closest('#primer-workspaces')).on('shown', closeIfHidden);
          $(document).on('shown.bs.tab', '#main_nav a', closeIfHidden);
          $(document).on('shiny:connected', function() {
            lastWidth = 0;
            reportOpen();
          });
          if (window.ResizeObserver) new ResizeObserver(sendWidth).observe(canvas);
          else window.addEventListener('resize', sendWidth);
        });
      })(", ids, ");")
    ))
  )
}
