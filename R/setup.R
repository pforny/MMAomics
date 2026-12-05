# Shared setup, sourced at the top of every pipeline script.
# Defines the folder layout and small helpers for locating inputs and writing outputs.

suppressPackageStartupMessages(library(data.table))

# The original analyses ran under an English locale. String sorting (and therefore factor level order,
# plot colours and the stratified train/test split in the LDA) depends on the collation locale.
invisible(Sys.setlocale("LC_COLLATE", "en_US.UTF-8"))

# Plots that are not saved as panels go to an off-screen device instead of Rplots.pdf.
if (!interactive()) options(device = function(...) grDevices::pdf(file = NULL, ...))

find_repo_root <- function(start = getwd()) {
  dir <- normalizePath(start, mustWork = TRUE)
  repeat {
    if (file.exists(file.path(dir, "run_all.R")) && dir.exists(file.path(dir, "pipeline"))) return(dir)
    parent <- dirname(dir)
    if (parent == dir) stop("Cannot find the repository root (folder containing run_all.R).")
    dir <- parent
  }
}

REPO <- find_repo_root()
PATHS <- list(
  data      = Sys.getenv("MMAOMICS_DATA", file.path(REPO, "data")),
  output    = Sys.getenv("MMAOMICS_OUTPUT", file.path(REPO, "output")),
  resources = file.path(REPO, "resources")
)
PATHS$interim <- file.path(PATHS$output, "intermediate")
PATHS$figures <- file.path(PATHS$output, "figures")
PATHS$tables  <- file.path(PATHS$output, "tables")
for (p in PATHS[c("data", "interim", "figures", "tables")]) dir.create(p, recursive = TRUE, showWarnings = FALSE)

SOURCES <- fread(file.path(REPO, "config", "sources.csv"))

# Number of CPU cores the pipeline may use (OUTRIDER fit, parallel steps in run_all.R).
# Default 2 keeps the computer usable during a run; set e.g. MMAOMICS_CORES=6 for a faster run.
CORES <- max(1L, as.integer(Sys.getenv("MMAOMICS_CORES", "2")))

# Path of a published / external input listed in config/sources.csv.
data_file <- function(source_id) {
  f <- SOURCES$file[SOURCES$id == source_id]
  if (length(f) != 1) stop("Unknown data id: ", source_id)
  path <- file.path(PATHS$data, f)
  if (!file.exists(path)) stop("Missing input ", path, " - run pipeline/00_fetch_data.R or download it manually (see README).")
  path
}

resource_file <- function(...) file.path(PATHS$resources, ...)

interim_file <- function(...) {
  path <- file.path(PATHS$interim, ...)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  path
}

table_file <- function(...) {
  path <- file.path(PATHS$tables, ...)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  path
}

# Figure panels are named after the published panel IDs, e.g. "Fig3c", "ED6c", "Supp2b".
panel_file <- function(panel, name, ext = "pdf") {
  file.path(PATHS$figures, paste0(panel, "_", name, ".", ext))
}

save_panel <- function(plot, panel, name, width, height, ...) {
  ggplot2::ggsave(panel_file(panel, name), plot, device = "pdf", width = width, height = height, ...)
  invisible(panel_file(panel, name))
}

# Bin width for `geom_histogram(bins = n)` as computed by ggplot2 before version 4.0 (range / (n - 1), with
# bin edges at half a bin width from zero, i.e. `boundary = width / 2`); keeps histograms as published.
legacy_binwidth <- function(x, bins) diff(range(x, na.rm = TRUE)) / (bins - 1)

# Base-graphics / grid panels (pheatmap, circlize, ComplexHeatmap): open a pdf device.
open_panel <- function(panel, name, width, height) {
  grDevices::pdf(panel_file(panel, name), width = width, height = height)
}

# Helper code from D. Lamparter's csrproject (pinned commit, see config/sources.csv).
source_csrproject <- function() {
  source(data_file("csr_norm"))
  source(data_file("csr_fastlmm"))
  source(data_file("csr_fastlmm_group"))
}

# Sample groups follow the published row order of the cohort (MOESM4):
# MMA001-MMA150 MMUT-deficient, MMA151-MMA210 other MMA, MMA211-MMA230 unaffected controls.
mma_number <- function(mma_id) as.numeric(sub("MMA", "", mma_id))
