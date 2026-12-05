# Run the complete MMAomics pipeline from the repository root:
#   Rscript run_all.R            all steps
#   Rscript run_all.R 10 11      only the steps whose number is given
#
# Steps 00-02 prepare the shared inputs and run in order. The analysis steps (10-19) only depend on
# those and run side by side, at most MMAOMICS_CORES at a time (default 2). Every step runs in its
# own R process at low CPU priority, so the computer stays usable; the run stops if a step fails.

cores <- max(1L, as.integer(Sys.getenv("MMAOMICS_CORES", "2")))
steps <- sort(list.files("pipeline", pattern = "^[0-9]{2}_.*\\.R$", full.names = TRUE))
only <- commandArgs(trailingOnly = TRUE)
if (length(only)) steps <- steps[substr(basename(steps), 1, 2) %in% sprintf("%02d", as.integer(only))]

rscript <- file.path(R.home("bin"), "Rscript")
log_dir <- file.path(Sys.getenv("MMAOMICS_OUTPUT", "output"), "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

run_step <- function(s) {
  log <- file.path(log_dir, sub("\\.R$", ".log", basename(s)))
  t0 <- Sys.time()
  cmd <- if (.Platform$OS.type == "unix") "nice" else rscript
  args <- if (.Platform$OS.type == "unix") c("-n", "10", rscript, s) else s
  status <- system2(cmd, args, stdout = log, stderr = log)
  list(step = basename(s), status = status, minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), log = log)
}
report <- function(r) {
  message(sprintf("  %-38s %s (%.1f min)", r$step, if (r$status == 0) "done" else "FAILED", r$minutes))
  if (r$status != 0) stop("Step failed: ", r$step, " - see ", r$log)
}

t_start <- Sys.time()
prep <- steps[substr(basename(steps), 1, 1) == "0"]
analysis <- setdiff(steps, prep)

for (s in prep) report(run_step(s))

if (length(analysis)) {
  # longest step first so it overlaps with the others
  analysis <- analysis[order(!grepl("outrider", analysis))]
  message("Running ", length(analysis), " analysis steps, ", cores, " at a time ...")
  results <- parallel::mclapply(analysis, run_step, mc.cores = cores, mc.preschedule = FALSE)
  invisible(lapply(results, report))
}

message(sprintf("\nAll steps finished in %.1f min. Figures: output/figures/  Logs: %s/",
                as.numeric(difftime(Sys.time(), t_start, units = "mins")), log_dir))
