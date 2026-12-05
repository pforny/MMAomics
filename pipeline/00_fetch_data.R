# Download all published and external inputs listed in config/sources.csv into data/
# and verify their MD5 checksums. Files that are already present with the correct
# checksum are skipped, so inputs can also be downloaded manually and placed in data/.

source(file.path("R", "setup.R"))

options(timeout = max(3600, getOption("timeout")))

md5 <- function(path) unname(tools::md5sum(path))

status <- vapply(seq_len(nrow(SOURCES)), function(i) {
  s <- SOURCES[i]
  dest <- file.path(PATHS$data, s$file)
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(dest) && md5(dest) == s$md5) return("present")
  message("Downloading ", s$id, " -> ", s$file)
  tmp <- paste0(dest, ".part")
  ok <- tryCatch({
    utils::download.file(s$url, tmp, mode = "wb", quiet = TRUE)
    TRUE
  }, error = function(e) { message("  download failed: ", conditionMessage(e)); FALSE })
  if (!ok) { unlink(tmp); return("FAILED") }
  if (md5(tmp) != s$md5) {
    message("  checksum mismatch for ", s$id, " (expected ", s$md5, ", got ", md5(tmp), ")")
    unlink(tmp)
    return("BAD CHECKSUM")
  }
  file.rename(tmp, dest)
  "downloaded"
}, character(1))

print(data.table(id = SOURCES$id, file = SOURCES$file, status = status))
if (any(!status %in% c("present", "downloaded"))) {
  stop("Some inputs could not be obtained. Download them manually from the URL in ",
       "config/sources.csv and place them at data/<file>.")
}
