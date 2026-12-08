# Binary input files for the rabbit model (Pascal_program), read by ReadBinaryGrid
# in general_functions.pas. Reading these is much faster than parsing text files.
#
# Layout (little-endian):
#   4 bytes  "RBIN"
#   int32    format version (1)
#   int32    ncols, nrows, nlayers
#   int16    values, ordered by row (top to bottom), then column (left to right),
#            then layer (e.g. month)
#
# Habitat / carrying capacity maps have 1 layer (NA -> -9999, treated as 0 by
# the model). Climate files (breeding months, consecutive dry months) have 12
# layers, one per month; cells not in the climate table are written as 0.

write_model_bin <- function(values, ncols, nrows, nlayers, output_path) {
  if (length(values) != ncols * nrows * nlayers) stop("Number of values does not match ncols * nrows * nlayers")

  values <- round(values)
  values[is.na(values)] <- -9999
  if (any(values < -32768 | values > 32767)) stop("Values outside the int16 range in ", output_path)

  dir.create(dirname(output_path), showWarnings = FALSE, recursive = TRUE)
  con <- file(output_path, "wb")
  on.exit(close(con))
  writeChar("RBIN", con, eos = NULL)
  writeBin(as.integer(c(1, ncols, nrows, nlayers)), con, size = 4, endian = "little")
  writeBin(as.integer(values), con, size = 2, endian = "little")
  invisible(output_path)
}

# Map from a raster file (.asc, .tif); terra returns values by row, then column
raster_to_model_bin <- function(input_path, output_path) {
  r <- terra::rast(input_path)
  write_model_bin(terra::values(r, mat = FALSE), terra::ncol(r), terra::nrow(r), 1, output_path)
}

# Map from a model input text file (first line "ncols nrows", then one line per row)
txt_map_to_model_bin <- function(input_path, output_path) {
  dims <- scan(input_path, what = integer(), n = 2, quiet = TRUE)
  m <- as.matrix(data.table::fread(input_path, skip = 1, header = FALSE, fill = TRUE))
  m <- m[, colSums(!is.na(m)) > 0, drop = FALSE]   # trailing spaces give empty columns
  if (ncol(m) != dims[1] || nrow(m) != dims[2]) stop("Dimensions in header do not match the data in ", input_path)
  write_model_bin(as.vector(t(m)), dims[1], dims[2], 1, output_path)
}

# Climate table with columns col, row and the 12 months (as written by
# calculate_BM_cDM in R/Format_climate_data_for_rabbit.R)
climate_df_to_model_bin <- function(df, output_path, ncols = max(df[[1]]), nrows = max(df[[2]])) {
  if (ncol(df) != 14) stop("Expected 14 columns (col, row, 12 months)")
  vals <- as.matrix(df[, 3:14])
  arr  <- array(0L, dim = c(12, ncols, nrows))
  arr[cbind(rep(1:12, each = nrow(df)), rep(df[[1]], 12), rep(df[[2]], 12))] <- as.vector(vals)
  write_model_bin(as.vector(arr), ncols, nrows, 12, output_path)
}

climate_txt_to_model_bin <- function(input_path, output_path) {
  climate_df_to_model_bin(as.data.frame(data.table::fread(input_path)), output_path)
}

# Read a binary model input file written by write_model_bin. Returns an array
# with dim c(nlayers, ncols, nrows), i.e. arr[month, col, row].
read_model_bin <- function(input_path) {
  con <- file(input_path, "rb")
  on.exit(close(con))
  if (readChar(con, 4, useBytes = TRUE) != "RBIN") stop("Not a model binary file: ", input_path)
  hdr <- readBin(con, integer(), n = 4, size = 4, endian = "little")
  if (hdr[1] != 1) stop("Unsupported format version ", hdr[1], " in ", input_path)
  n <- prod(hdr[2:4])
  vals <- readBin(con, integer(), n = n, size = 2, signed = TRUE, endian = "little")
  if (length(vals) != n) stop("File is shorter than expected: ", input_path)
  array(vals, dim = c(hdr[4], hdr[2], hdr[3]))
}

# Summarise a 12-layer climate .bin file per cell (e.g. fun = sum or max over
# months). Returns a vector in terra cell order (by row, then column).
summarise_model_bin <- function(input_path, fun) {
  arr <- read_model_bin(input_path)
  as.vector(apply(arr, c(2, 3), fun))
}
