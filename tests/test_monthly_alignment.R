# Exercise the real installation boundary without loading the acquisition program.
source("R/coi_retention.R")
source("R/data_layer.R")
source("R/functions.R")
for (expr in parse(file = "scripts/build_22_group_alignments.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      identical(expr[[2]], as.name("run_mafft"))) eval(expr)
}
local({
  tmp <- tempfile("monthly test ")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE))
  mafft <- file.path(tmp, "fake")
  aligner_version <- "fixture"
  environment(run_mafft) <- environment()
  reference <- file.path(tmp, "reference")
  fragments <- file.path(tmp, "fragments")
  output <- file.path(tmp, "output")
  log <- file.path(tmp, "stderr")
  writeLines(c(">NC_001322.1_COX1_reference", strrep("N", 1536)), reference)
  writeLines(c(">TEST1.1", strrep("N", 1536)), fragments)
  inputs <- coi_alignment_inputs(fragments, reference, aligner_version)
  writeLines("last good", output)
  invoke <- function(command) {
    writeLines(c("#!/bin/sh", command), mafft)
    Sys.chmod(mafft, "0755")
    tryCatch(run_mafft(reference, fragments, output, log, inputs), error = identity)
  }
  failure <- invoke("echo partial; echo diagnostic >&2; exit 17")
  stopifnot(grepl("exit status 17", conditionMessage(failure)),
            grepl("diagnostic", conditionMessage(failure)), readLines(output) == "last good")
  for (bad in c("exit 0", "echo invalid", 'cat "$6"')) {
    stopifnot(inherits(invoke(bad), "error"), readLines(output) == "last good")
  }
  stopifnot(!inherits(invoke('cat "$6" "$5"'), "error"),
            identical(readLines(output), c(readLines(reference), readLines(fragments))),
            !length(list.files(tmp, "^coi_alignment_")))
})
message("Monthly atomic alignment installation passed")
