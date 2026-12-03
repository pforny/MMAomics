# Run the complete MMAomics pipeline from the repository root:
#   Rscript run_all.R            all steps
#   Rscript run_all.R 10 11      only the steps whose number is given
#
# Each step runs in its own R process; the pipeline stops at the first failing step.

steps <- sort(list.files("pipeline", pattern = "^[0-9]{2}_.*\\.R$", full.names = TRUE))
only <- commandArgs(trailingOnly = TRUE)
if (length(only)) steps <- steps[substr(basename(steps), 1, 2) %in% sprintf("%02d", as.integer(only))]

rscript <- file.path(R.home("bin"), "Rscript")
for (s in steps) {
  message("\n==== ", s, " ====")
  t0 <- Sys.time()
  status <- system2(rscript, s)
  if (status != 0) stop("Step failed: ", s)
  message("==== done in ", format(round(difftime(Sys.time(), t0, units = "mins"), 1)))
}
message("\nAll steps finished. Figures: output/figures/")
