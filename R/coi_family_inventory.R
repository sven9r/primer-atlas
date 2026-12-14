# Stage the exact normalized inputs and coverage files so a release can be
# verified offline against its own acquired COI cohort.
coi_family_inventory_files <- list(
  source = c(manifest = "source.json", families = "families.csv", groups = "groups.csv",
             constituent_orders = "constituent_orders.csv", taxon_lineages = "taxon_lineages.csv"),
  coverage = c(manifest = "manifest.json", families = "families.csv", groups = "groups.csv",
               constituent_orders = "constituent_orders.csv", assignments = "assignments.csv")
)

coi_family_source_dir <- function(root = getwd()) {
  Sys.getenv("COI_FAMILY_TAXONOMY_DIR",
    file.path(root, "data/family_inventory/COI/sources/ncbi-2026-11-01"))
}

coi_family_inventory_command <- function(action, source_dir, panel_dir, output_dir, root = getwd(),
                                         python = Sys.getenv("COI_PYTHON", Sys.which("python3")),
                                         env = character()) {
  if (!nzchar(python)) stop("Python 3 is required for the COI family inventory")
  args <- c(file.path(root, "scripts/build_coi_family_inventory.py"), action,
    "--source-dir", source_dir, "--panel-dir", panel_dir, "--output-dir", output_dir)
  if (system2(python, vapply(args, shQuote, character(1)), env = env) != 0L) {
    stop("COI family inventory ", action, " failed")
  }
  invisible(TRUE)
}

coi_family_stage_release_inventory <- function(source_dir, coverage_dir, release_dir, release_id, data_base) {
  sections <- c(source = source_dir, coverage = coverage_dir)
  metadata <- jsonlite::read_json(file.path(coverage_dir, "manifest.json"))
  descriptor <- list(schema_version = "1.0.0", inventory_id = metadata$inventory_id,
    source_id = metadata$source_id, panel_run_manifest_sha256 = metadata$panel_run_manifest_sha256)
  artifacts <- list()
  for (section in names(sections)) {
    files <- coi_family_inventory_files[[section]]
    for (name in names(files)) {
      filename <- files[[name]]
      relative <- file.path("coi_family_inventory", section, filename)
      target <- file.path(release_dir, relative)
      dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
      if (!file.copy(file.path(sections[[section]], filename), target, overwrite = FALSE)) {
        stop("Could not stage immutable COI family inventory artifact: ", relative)
      }
      artifact <- list(
        url = paste(data_base, "releases/COI", release_id, relative, sep = "/"),
        local_path = target, bytes = unname(file.info(target)$size), sha256 = atlas_sha256(target)
      )
      if (endsWith(filename, ".csv")) {
        artifact$rows <- nrow(read.csv(target, colClasses = "character"))
      }
      key <- paste(c("coi_family_inventory", if (section == "source") "source", name), collapse = "_")
      artifacts[[key]] <- artifact
      descriptor[[section]][[name]] <- key
    }
  }
  list(descriptor = descriptor, artifacts = artifacts)
}

coi_family_validate_release_inventory <- function(manifest, release_dir, records, growth_qa,
                                                  root = getwd(), required = FALSE) {
  descriptor <- manifest$coi_family_inventory
  keys <- names(manifest$artifacts)
  if (is.null(descriptor)) {
    if (required || dir.exists(file.path(release_dir, "coi_family_inventory")) ||
        any(grepl("^coi_family_inventory_", keys))) {
      stop("COI release is missing its family inventory descriptor")
    }
    return(invisible(FALSE))
  }
  stopifnot(identical(descriptor$schema_version, "1.0.0"))
  for (section in names(coi_family_inventory_files)) {
    files <- coi_family_inventory_files[[section]]
    links <- descriptor[[section]]
    stopifnot(setequal(names(links), names(files)), !anyDuplicated(unlist(links)))
    for (name in names(files)) {
      key <- paste(c("coi_family_inventory", if (section == "source") "source", name), collapse = "_")
      path <- file.path(release_dir, "coi_family_inventory", section, files[[name]])
      artifact <- manifest$artifacts[[key]]
      stopifnot(identical(links[[name]], key), identical(artifact$local_path, path),
                file.exists(path), identical(atlas_sha256(path), artifact$sha256))
    }
  }
  source_dir <- file.path(release_dir, "coi_family_inventory/source")
  coverage_dir <- file.path(release_dir, "coi_family_inventory/coverage")
  state <- manifest$coi_retained_state$artifacts
  panel_dir <- dirname(state$panel_panel$local_path)
  metadata <- jsonlite::read_json(file.path(coverage_dir, "manifest.json"))
  stopifnot(
    is.character(metadata$inventory_id), nzchar(metadata$inventory_id),
    identical(metadata$inventory_id, descriptor$inventory_id),
    identical(metadata$source_id, descriptor$source_id),
    identical(metadata$panel_run_manifest_sha256, descriptor$panel_run_manifest_sha256),
    identical(metadata$panel_run_manifest_sha256, state$panel_run_manifest$sha256),
    identical(state$panel_run_manifest$local_path, file.path(panel_dir, "run_manifest.json"))
  )
  coi_family_inventory_command("verify", source_dir, panel_dir, coverage_dir, root)
  assignments <- read.csv(file.path(coverage_dir, "assignments.csv"), colClasses = "character")
  groups <- read.csv(file.path(coverage_dir, "groups.csv"), stringsAsFactors = FALSE)
  growth_index <- match(groups$display_group, growth_qa$target_group)
  assignment_index <- match(paste(records$target_group, records$accession),
                            paste(assignments$display_group, assignments$accession))
  stopifnot(
    nrow(assignments) == nrow(records), !anyDuplicated(assignments$accession), !anyNA(assignment_index),
    identical(assignments$sequence_sha256[assignment_index], records$sequence_sha256),
    identical(assignments$header_sha256[assignment_index], records$header_sha256),
    !anyDuplicated(groups$display_group),
    setequal(groups$display_group, growth_qa$target_group),
    all(groups$retained_records == growth_qa$retained_after[growth_index]),
    all(groups$verified_records == growth_qa$verified_marker_records[growth_index])
  )
  invisible(TRUE)
}
