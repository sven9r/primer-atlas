.libPaths(c(".Rlib", .libPaths()))
source("R/data_layer.R")
source("R/coi_reference.R")
source("R/reference_region_selection.R")
source("R/aquatic_regions.R")
snapshot <- aquatic_load()
app <- shiny::shinyApp(shiny::fluidPage(aquatic_regions_ui("water")),
  function(input, output, session) aquatic_regions_server("water", snapshot))
shiny::runApp(app, host = "127.0.0.1", port = 3845, launch.browser = FALSE)
