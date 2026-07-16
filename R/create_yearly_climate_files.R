# Create year-specific climate files from monthly means
# This duplicates monthly mean files for specified years
# replacing "mean" with the year in the filename
#
# Input: tas_mean_MM.txt and pr_mean_MM.txt files
# Output: tas_YYYY_MM.txt and pr_YYYY_MM.txt files

# Function to create yearly files from monthly means
create_yearly_climate_files <- function(input_dir, output_dir, years, var_prefixes = c("tas", "pr")) {
  
  if(!dir.exists(output_dir)) dir.create(output_dir)
  
  months <- sprintf("%02d", 1:12)
  
  # Loop through each variable
  for (var_prefix in var_prefixes) {
    
    # Check if mean files exist for this variable
    mean_files <- list.files(
      path = input_dir,
      pattern = paste0("^", var_prefix, "_mean_[0-9]{2}\\.txt$")
    )
    
    if (length(mean_files) == 0) {
      message(paste("NOTE: No mean files found for variable", var_prefix, "- skipping"))
      next
    }
    
    message(paste("Creating yearly files for variable:", var_prefix))
    
    # Loop through each year
    for (year in years) {
      
      message(paste("  Processing year", year))
      
      # Loop through each month
      for (month in months) {
        
        # Source file (monthly mean)
        source_file <- file.path(input_dir, paste0(var_prefix, "_mean_", month, ".txt"))
        
        # Check if source file exists
        if (!file.exists(source_file)) {
          message(paste("    WARNING: Source file not found:", basename(source_file)))
          next
        }
        
        # Destination file (year-specific)
        dest_file <- file.path(output_dir, paste0(var_prefix, "_", year, "_", month, ".txt"))
        
        # Copy file
        file.copy(source_file, dest_file, overwrite = TRUE)
      }
      
      message(paste("    Completed year", year))
    }
    
    message(paste("Completed creating yearly files for variable:", var_prefix))
  }
  
  message(paste("\nAll yearly files created successfully!"))
  message(paste("Output directory:", output_dir))
  message(paste("Total files created per variable:", length(years) * length(months)))
}

# Example usage:
# create_yearly_climate_files(
#   input_dir = "data/original_data/CDS/downscaled_monthly_files_peninsula/monthly_means",
#   output_dir = "data/original_data/CDS/downscaled_monthly_files_peninsula",
#   years = 2002:2020
# )
