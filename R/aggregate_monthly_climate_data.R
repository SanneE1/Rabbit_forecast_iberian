# Aggregate monthly climate data by month across all years
# This script calculates the mean value for each spatial location (row)
# across all files for each month (Jan-Dec)
#
# Output: 12 files (one per month) with mean values per spatial location
# Output naming: tas_mean_MM.txt, pr_mean_MM.txt (when pr files are available)


# Function to aggregate a climate variable by month
aggregate_by_month <- function(var_prefix, input_dir, output_dir) {
  
  message(paste("Starting aggregation for variable:", var_prefix))
  
  # Loop through each month (01-12)
  for (month in sprintf("%02d", 1:12)) {
    
    message(paste("  Processing month", month))
    
    # Find all files matching the pattern: var_prefix_YYYY_MM.txt
    pattern <- paste0(var_prefix, "_[0-9]{4}_", month, "\\.txt$")
    files <- list.files(
      path = input_dir,
      pattern = pattern,
      full.names = TRUE
    )
    
    if (length(files) == 0) {
      message(paste("    WARNING: No files found for month", month))
      next
    }
    
    message(paste("    Found", length(files), "files for month", month))
    
    # Initialize accumulator matrix and file count
    data_sum <- NULL
    file_count <- 0
    
    # Read each file and accumulate
    for (file in files) {
      
      # Read the file (single column of values, one per spatial location)
      data <- read.table(file, header = FALSE)
      
      if (is.null(data_sum)) {
        # Initialize on first file
        data_sum <- data
      } else {
        # Add to running sum (row-wise)
        data_sum <- data_sum + data
      }
      
      file_count <- file_count + 1
    }
    
    # Calculate mean for each spatial location (row)
    data_mean <- data_sum / file_count
    
    # Write output file
    output_file <- file.path(output_dir, paste0(var_prefix, "_mean_", month, ".txt"))
    write.table(
      data_mean,
      file = output_file,
      row.names = FALSE,
      col.names = FALSE,
      quote = FALSE
    )
    
    message(paste("    Saved:", basename(output_file)))
  }
  
  message(paste("Completed aggregation for variable:", var_prefix))
}

get_mean_climate_from_monthly_files <- function(input_dir = "data/original_data/CDS/downscaled_monthly_files_peninsula", 
                                                output_dir = "data/original_data/CDS/downscaled_monthly_means_peninsula"){
  
  # Ensure output directory exists
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # Process temperature data (tas)
  aggregate_by_month("tas", input_dir, output_dir)
  
  # Process precipitation data (pr) if available
  pr_files <- list.files(
    path = input_dir,
    pattern = "^pr_[0-9]{4}_[0-9]{2}\\.txt$"
  )
  
  if (length(pr_files) > 0) {
    aggregate_by_month("pr", input_dir, output_dir)
  } else {
    message("NOTE: No pr (precipitation) files found. Skipping pr aggregation.")
  }
  
  message("All aggregations complete!")
  message(paste("Output files saved to:", output_dir))
}
