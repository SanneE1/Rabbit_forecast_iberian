# =============================================================================
# Convert existing text input files of the rabbit model to the binary format
# (see R/write_model_binary.R). A .bin file is written next to each .txt file;
# the model uses the .bin file when it exists. Files whose .bin is newer than
# the .txt are skipped.
#
# Usage: Rscript analysis/convert_model_inputs_to_binary.R [folder ...]
#        (default: data/model_input)
# =============================================================================

source("R/write_model_binary.R")

args    <- commandArgs(trailingOnly = TRUE)
folders <- if (length(args) > 0) args else "data/model_input"

needs_update <- function(txt) {
  bin <- sub("\\.txt$", ".bin", txt)
  file.size(txt) > 0 && (!file.exists(bin) || file.mtime(bin) < file.mtime(txt))
}

for (folder in folders) {
  # Climate files: breeding_months_YYYY.txt and consecutive_dry_months_YYYY.txt
  clim_files <- list.files(folder, pattern = "^(breeding_months|consecutive_dry_months)_[0-9]{4}\\.txt$",
                           recursive = TRUE, full.names = TRUE)
  # Maps: model input text maps (first line "ncols nrows")
  map_files  <- list.files(folder, pattern = "^Rabbit_HabitatMap.*\\.txt$",
                           recursive = TRUE, full.names = TRUE)

  clim_files <- Filter(needs_update, clim_files)
  map_files  <- Filter(needs_update, map_files)
  cat(sprintf("%s: %d climate file(s) and %d map(s) to convert\n", folder, length(clim_files), length(map_files)))

  for (f in clim_files) {
    climate_txt_to_model_bin(f, sub("\\.txt$", ".bin", f))
    cat("  ", f, "\n")
  }
  for (f in map_files) {
    txt_map_to_model_bin(f, sub("\\.txt$", ".bin", f))
    cat("  ", f, "\n")
  }
}
