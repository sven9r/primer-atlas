# Keep the map, selected oligos and comparisons in the same investigation.
primerExploreUI <- function(id, fit_ui = NULL, guided = FALSE) {
  ns <- shiny::NS(id)
  primer_selector <- function(input, label) {
    shiny::selectizeInput(ns(input), label, choices = character(), multiple = TRUE,
      options = list(plugins = list("remove_button"), maxItems = 5, placeholder = "Search primers",
        render = I("({ item: function(item, escape) {
          var label = item.label || item.text || '';
          return '<div class=item>' + escape(label.split(' · ')[0]) + '</div>';
        } })")))
  }
  ids <- jsonlite::toJSON(list(
    workspace = ns("workspace"), width = ns("width"), primer = ns("primer_click"),
    pair = ns("comparison_pair"), broad = ns("broader_fit_section"),
    broadOpen = ns("broader_fit_open")), auto_unbox = TRUE)
  stage <- function(name, ...) {
    if (guided) shiny::tags$section(class = "explore-stage", `data-explore-stage` = name, ...)
    else shiny::tagList(...)
  }
  stage_button <- function(name, label) {
    shiny::tags$button(type = "button", `data-investigation-stage` = name,
      class = "btn btn-primary btn-sm", label)
  }
  length_controls <- shiny::tagList(
    shiny::div(class = "explore-length-grid",
      shiny::selectInput(ns("platform"), "Platform ceiling",
        c("All platforms" = "ALL", "Illumina · up to 500 bp" = "ILLUMINA",
          "Illumina · 452–500 bp" = "ILLUMINA_BAND", "PacBio · 2,000 bp" = "PACBIO",
          "Nanopore · 3,500 bp" = "NANOPORE")),
      shiny::numericInput(ns("min_bp"), "Min bp", value = 0, min = 0, step = 10),
      shiny::numericInput(ns("max_bp"), "Max bp", value = 10000, min = 1, step = 50)),
    if (!guided) shiny::checkboxInput(ns("eligible_only"), "Only show pairs with a product in range", FALSE))

  shiny::tagList(
    shiny::div(class = "explore-flow atlas-workspace atlas-panel", id = ns("workspace"),
      stage("overview",
        shiny::div(id = ns("overview_card"),
          shiny::div(class = "explore-panel-heading",
            shiny::h3("Primer map overview"), shiny::uiOutput(ns("scope"))),
          if (!guided) shiny::uiOutput(ns("study_context")),
          if (guided) shiny::div(class = "explore-overview-toolbar",
            shiny::selectInput(ns("region"), "Region", choices = character()),
            shiny::tags$details(class = "explore-options explore-overview-filters",
              shiny::tags$summary("Length and platform"),
              shiny::div(class = "explore-options-body", length_controls))),
          shiny::uiOutput(ns("overview_exports")),
          if (guided) primer_comparison_layout(shiny::uiOutput(ns("overview")),
            shiny::uiOutput(ns("overview_measurements"))) else shiny::uiOutput(ns("overview")),
          shiny::p(class = "atlas-context-line explore-map-help",
            if (guided) "Choose forward and reverse primers on the map or below. Compare shows every forward × reverse pairing that meets the filters." else
              "Click an arrow to select the primer. Click again to use its reverse complement, and a third time to remove it."),
          if (guided) shiny::tags$details(class = "explore-options",
            shiny::tags$summary("Primer selection help"),
            shiny::p(class = "atlas-context-line",
              "Click a primer arrow to select it. Click again to use its reverse complement, and a third time to remove it.")),
          shiny::tags$details(class = "explore-options", id = ns("map_settings"),
            shiny::tags$summary("Map and templates"),
            shiny::div(class = "explore-options-body",
              shiny::div(class = "explore-reference-tools",
                shiny::selectInput(ns("reference"), "Coordinate template", choices = character()),
                shiny::div(
                  if (!guided) shiny::selectInput(ns("region"), "Region", choices = character()),
                  shiny::checkboxInput(ns("all_sites"), "Show all mapped primer labels", value = FALSE)),
                shiny::selectInput(ns("mismatches"), "Substitutions allowed per primer",
                  c("Exact IUPAC match" = "0", "Up to 1" = "1", "Up to 2" = "2", "Up to 3" = "3",
                    "Up to 4" = "4", "Up to 5" = "5"), selected = "2")),
              if (guided) shiny::uiOutput(ns("study_context")),
              shiny::uiOutput(ns("version_ui")),
              shiny::uiOutput(ns("template_sources")),
              shiny::textAreaInput(ns("fasta"), "Your own templates (FASTA)", rows = 4,
                placeholder = ">template_name\nACGT…"),
              shiny::div(class = "atlas-card-actions",
                shiny::actionButton(ns("use_fasta"), "Use these templates", class = "btn-outline-primary btn-sm"),
                shiny::actionButton(ns("reset_templates"), "Restore reference templates", class = "btn-outline-secondary btn-sm")),
              shiny::p(class = "atlas-context-line",
                "Use marker-matched sequences. The session accepts up to 100 templates and 200,000 bases. Taxonomy can be supplied separately."))))),
      # A single set of inputs retains its selections while the stages change.
      stage("selection",
        shiny::div(class = "explore-selection", id = ns("mix_card"),
          shiny::div(class = "explore-panel-heading",
            shiny::h3("Selected primers"), shiny::uiOutput(ns("selection_count"), role = "status")),
          if (guided) shiny::p(class = "atlas-context-line explore-edit-hint",
            "Add or remove primers here. Each forward primer is paired with every reverse primer, up to five of each."),
          shiny::div(class = "explore-selector-grid",
            primer_selector("forward", "Forward primers"),
            primer_selector("reverse", "Reverse primers")),
          shiny::div(class = "explore-selection-actions",
            shiny::actionButton(ns("example"), "Load an example", class = "btn-outline-primary btn-sm"),
            shiny::actionButton(ns("clear"), "Clear selection", class = "btn-outline-secondary btn-sm"),
            if (guided) shiny::conditionalPanel(condition = "output.has_comparisons", ns = ns,
              stage_button("compare", "Compare amplicons"))),
          shiny::tags$details(class = "explore-options explore-custom",
            shiny::tags$summary("Add a custom primer"),
            shiny::div(class = "explore-options-body",
              shiny::div(class = "explore-selector-grid",
                shiny::textInput(ns("custom_name"), "Primer name", placeholder = "My primer"),
                shiny::selectInput(ns("custom_direction"), "Direction", c("Forward" = "forward", "Reverse" = "reverse"))),
              shiny::textAreaInput(ns("custom_sequence"), "Sequence (5′→3′)", rows = 2,
                placeholder = "IUPAC nucleotide sequence without adapters"),
              shiny::actionButton(ns("add_custom"), "Add primer to selection", class = "btn-primary btn-sm"),
              shiny::uiOutput(ns("custom_status"), role = "status"))))),
      stage("compare",
        shiny::div(class = "explore-comparison", id = ns("map_card"),
          shiny::div(class = "explore-panel-heading",
            shiny::h3("Compare amplicons"), shiny::uiOutput(ns("result_status"), role = "status")),
          if (guided) shiny::div(class = "explore-panel-heading",
            shiny::uiOutput(ns("selected_pair_status"), role = "status"),
            shiny::conditionalPanel(condition = "output.has_inspected_pair", ns = ns,
              stage_button("evidence", "View evidence"))) else
            shiny::uiOutput(ns("selected_pair_status"), role = "status"),
          if (!guided) shiny::conditionalPanel(condition = "output.has_comparisons", ns = ns,
            shiny::tags$details(class = "explore-options explore-filters",
              shiny::tags$summary("Length and platform"),
              shiny::div(class = "explore-options-body",
                length_controls,
                shiny::p(class = "atlas-context-line", "Length includes both primers. Platform ceilings are project planning limits.")))),
          shiny::uiOutput(ns("comparison_exports")),
          if (guided) shiny::div(id = ns("amplicon_map"),
            primer_comparison_layout(shiny::uiOutput(ns("map")),
              shiny::uiOutput(ns("comparison")))) else
            shiny::conditionalPanel(condition = "output.has_comparisons", ns = ns,
              shiny::tags$details(class = "explore-options", id = ns("amplicon_map"),
                shiny::tags$summary("Amplicon map"),
                shiny::div(class = "explore-options-body", shiny::uiOutput(ns("map"))))),
          if (!guided)
            shiny::uiOutput(ns("comparison"), class = "explore-comparison-table"))),
      stage("evidence",
        if (guided) shiny::conditionalPanel(condition = "!output.has_inspected_pair", ns = ns,
          shiny::p(class = "atlas-context-line", "Choose a forward and reverse primer in Overview to inspect their evidence.")),
        shiny::conditionalPanel(condition = "output.has_inspected_pair", ns = ns,
          shiny::div(class = "explore-inspector", id = ns("evidence"),
            shiny::uiOutput(ns("pair_inspector")),
            # Publication alignment hook in the guided Evidence stage.
            if (guided) shiny::div(class = "explore-export", id = ns("alignment-download"),
              shiny::uiOutput(ns("alignment-controls"))),
            fit_ui,
            shiny::tags$details(class = "explore-options",
              shiny::tags$summary("Template results and primer bases"),
              shiny::div(class = "explore-options-body",
                shiny::uiOutput(ns("template_results")), shiny::uiOutput(ns("binding_trace")))),
            shiny::conditionalPanel(condition = "output.broader_fit_available", ns = ns,
              shiny::tags$details(class = "explore-options", id = ns("broader_fit_section"),
                shiny::tags$summary("Broader reference evidence"),
                shiny::div(class = "explore-options-body", shiny::uiOutput(ns("broader_fit"), class = "explore-broad-fit")))))),
        shiny::conditionalPanel(condition = "output.has_comparisons", ns = ns,
          shiny::div(class = "explore-export",
            shiny::downloadButton(ns("download_package"), "Download evidence package", class = "btn-primary btn-sm"),
            shiny::tags$details(class = "explore-options",
              shiny::tags$summary("Sources and individual downloads"),
              shiny::div(class = "explore-options-body",
                shiny::uiOutput(ns("selected_sources")), shiny::uiOutput(ns("downloads_ui")))))))),
    shiny::tags$script(shiny::HTML(paste0(
      "(function(ids) {
        function send(input, value) {
          if (window.Shiny && typeof window.Shiny.setInputValue === 'function') {
            window.Shiny.setInputValue(input, value, {priority: 'event'});
          }
        }
        function sendWidth() {
          var root = document.getElementById(ids.workspace);
          if (!root) return;
          var width = root.getBoundingClientRect().width;
          if (width > 200) send(ids.width, Math.max(320, Math.floor(width - 38)));
        }
        $(function() {
          var root = document.getElementById(ids.workspace);
          if (!root || root.dataset.exploreBound) return;
          root.dataset.exploreBound = '1';
          var last = 0;
          new ResizeObserver(function() {
            var width = root.getBoundingClientRect().width;
            if (Math.abs(width - last) > 4) {
              last = width;
              sendWidth();
            }
          }).observe(root);
          root.addEventListener('click', function(event) {
            var primer = event.target.closest('.primer-site-choice');
            if (primer) send(ids.primer, {id: primer.dataset.primerId, nonce: Date.now()});
            var pair = event.target.closest('[data-explore-pair]');
            if (pair) send(ids.pair, {pair: pair.dataset.explorePair, nonce: Date.now()});
          });
          root.addEventListener('keydown', function(event) {
            var primer = event.target.closest('.primer-site-choice');
            if (primer && (event.key === 'Enter' || event.key === ' ')) {
              event.preventDefault();
              primer.dispatchEvent(new MouseEvent('click', {bubbles: true}));
            }
          });
          var broad = document.getElementById(ids.broad);
          if (broad) broad.addEventListener('toggle', function() { send(ids.broadOpen, broad.open); });
          sendWidth();
          $(document).on('shiny:connected shown.bs.tab', sendWidth);
        });
      })(", ids, ");"))))
}
