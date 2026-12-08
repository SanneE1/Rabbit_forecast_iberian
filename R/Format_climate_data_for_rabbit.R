
library(dplyr)

source("R/write_model_binary.R")

##------------------------------------------------------------------------------------------------------------
## Use downloaded data to calculate breeding months and consecutive dry months
##------------------------------------------------------------------------------------------------------------

# Function copied from the geosphere package
daylength <- function(lat, doy) {
  P <- asin(0.39795 * cos(0.2163108 + 2 * atan(0.9671396 * 
                                                 tan(0.0086 * (doy - 186)))))
  a <- (sin(0.8333 * pi/180) + sin(lat * pi/180) * sin(P))/(cos(lat * 
                                                                  pi/180) * cos(P))
  a <- pmin(pmax(a, -1), 1)
  DL <- 24 - (24/pi) * acos(a)
  return(DL)
}

calculate_BM_cDM <- function(download_location, 
                             coord_file, 
                             year_min = 2002, 
                             year_max = 2018,
                             result_dir,
                             temperature_type = c("chelsafut", "ERA5")) {
  
  if (!dir.exists(result_dir)) {dir.create(result_dir)}
  
  # Full file of tas/pr per cell
  files <- list.files(download_location, full.names = TRUE, recursive = TRUE)
  
  # Check time range for which we have both rain and temperature information
  files_pr <- list.files(download_location, full.names = TRUE, recursive = TRUE, pattern = "pr")
  
  if (temperature_type == "chelsafut") {
    files_tasmax <- list.files(download_location, full.names = TRUE, recursive = TRUE, pattern = "tasmax")
    files_tasmin <- list.files(download_location, full.names = TRUE, recursive = TRUE, pattern = "tasmin")
    tas_time <- stringr::str_extract(files_tasmax, '\\d{4}_\\d{2}_')
    pr_time <- stringr::str_extract(files_pr, '\\d{4}_\\d{2}_')
    } else {
      files_tas <- list.files(download_location, full.names = TRUE, recursive = TRUE, pattern = "tas")
      tas_time <- stringr::str_extract(files_tas, '_\\d{4}_\\d{2}')
      pr_time <- stringr::str_extract(files_pr, '_\\d{4}_\\d{2}')
    }
  
  # Check for mismatches
  tas_time[which(!(tas_time %in% pr_time))]
  pr_time[which(!(pr_time %in% tas_time))]
  
  # Define breeding probability function
  P_B <- function(Temp, D, delta, W) {
    1 / (1 + exp(-(-4.542 + (0.605 * Temp) + (-0.029 * Temp^2) + (0.006 * D) + (0.017 * delta) + W)))
  }
  
  # Daylength calculations
  mL <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
  mE <- cumsum(mL)
  
  dL <- lapply(as.list(c(1:12)), function(x) {
    read.table(coord_file)[,c("V1", "V2")] %>% 
      as.data.frame() %>%
      rowwise() %>%
      mutate(dayL = mean(daylength(V2, c((mE[x] - mL[x]):mE[x])) * 60),
             .keep = "none")
  }) %>% bind_cols()
  
  # Calculate delta (day length differences)
  ddL <- data.frame(diff_1 = dL[,1] - dL[,12],
                    diff_2 = dL[,2] - dL[,1],
                    diff_3 = dL[,3] - dL[,2],
                    diff_4 = dL[,4] - dL[,3],
                    diff_5 = dL[,5] - dL[,4],
                    diff_6 = dL[,6] - dL[,5],
                    diff_7 = dL[,7] - dL[,6],
                    diff_8 = dL[,8] - dL[,7],
                    diff_9 = dL[,9] - dL[,8],
                    diff_10 = dL[,10] - dL[,9],
                    diff_11 = dL[,11] - dL[,10],
                    diff_12 = dL[,12] - dL[,11])
  
  # Load initial data for wet/dry calculations (November and December of previous year)
  if (temperature_type == "chelsafut"){
    tas_11 <- (rowMeans(cbind(
      read.table(list.files(download_location, full.names = TRUE, recursive = TRUE, 
                            pattern = paste0("tasmin_X", year_min - 1, "_11")))[, 1],
      read.table(list.files(download_location, full.names = TRUE, recursive = TRUE, 
                            pattern = paste0("tasmax_X", year_min - 1, "_11")))[, 1]
    ))) - 273.15
    pr_11 <- (read.table(list.files(download_location, full.names = TRUE, recursive = TRUE, 
                                    pattern = paste0("pr_X", year_min - 1, "_11")))[, 1] * 86400 * 30.4)
    
    tas_12 <- (rowMeans(cbind(
      read.table(list.files(download_location, full.names = TRUE, recursive = TRUE, 
                            pattern = paste0("tasmin_X", year_min - 1, "_12")))[, 1],
      read.table(list.files(download_location, full.names = TRUE, recursive = TRUE, 
                            pattern = paste0("tasmax_X", year_min - 1, "_12")))[, 1]
    ))) - 273.15
    pr_12 <- (read.table(list.files(download_location, full.names = TRUE, recursive = TRUE, 
                                    pattern = paste0("pr_X", year_min - 1, "_12")))[, 1] * 86400 * 30.4)
  } else if (temperature_type == "ERA5") {    
    tas_11 <- (read.table(list.files(download_location, full.names = TRUE, recursive = TRUE, 
                                     pattern = paste0("tas_", (year_min - 1), "_11")))[, 1]) 
    pr_11 <- read.table(list.files(download_location, full.names = TRUE, recursive = TRUE, 
                                   pattern = paste0("pr_", (year_min - 1), "_11")))[, 1]
    
    tas_12 <- (read.table(list.files(download_location, full.names = TRUE, recursive = TRUE, 
                                     pattern = paste0("tas_", (year_min - 1), "_12")))[, 1])
    pr_12 <- read.table(list.files(download_location, full.names = TRUE, recursive = TRUE, 
                                   pattern = paste0("pr_", (year_min - 1), "_12")))[, 1]
  }
  
  # Calculate initial wet/dry conditions
  dry_2 <- ifelse(pr_11 < (2 * tas_11), TRUE, FALSE)
  dry_1 <- ifelse(pr_12 < (2 * tas_12), TRUE, FALSE)
  
  # Initialize result data frames
  breed_df_empty <- read.table(coord_file)[, c("V3", "V4")]
  dry_df_empty <- read.table(coord_file)[, c("V3", "V4")]
  
  colnames(breed_df_empty) <- c("col", "row")
  colnames(dry_df_empty) <- c("col", "row")
  
  breed_df <- breed_df_empty
  dry_df <- dry_df_empty
  
  b <- rep(0, length(dry_df[, 1]))
  
  # Clean up temporary variables
  rm(tas_11, pr_11, tas_12, pr_12)
  gc()
  
  # Main calculation loop
  for (yr in year_min:year_max) {
    for (m in 1:12) {
      
      # Load temperature and precipitation data based on type
      if (temperature_type == "chelsafut"){
        tasmin_file <- list.files(download_location, full.names = TRUE, recursive = TRUE, 
                                  pattern = paste("tasmin", paste0("X", yr), sprintf("%02d", m), sep = "_"))
        tasmax_file <- list.files(download_location, full.names = TRUE, recursive = TRUE, 
                                  pattern = paste("tasmax", paste0("X", yr), sprintf("%02d", m), sep = "_"))
        pr_file <- list.files(download_location, full.names = TRUE, recursive = TRUE, 
                              pattern = paste("pr", paste0("X", yr), sprintf("%02d", m), sep = "_"))
        
        if ((length(tasmin_file) != 1) | (length(tasmax_file) != 1) | (length(pr_file) != 1)) {
          print(paste("tasmin_file:", tasmin_file))
          print(paste("tasmax_file:", tasmax_file))
          print(paste("pr_file:", pr_file))
          stop("Multiple or missing temperature/precipitation files found for specific month/year")
        }
        
        tas <- (rowMeans(cbind(read.table(tasmin_file)[, 1], 
                               read.table(tasmax_file)[, 1]))) - 273.15
        pr <- (read.table(pr_file)[, 1] * 86400 * 30.4)
        
        } else if (temperature_type == "ERA5"){
          
          tas_file <- list.files(download_location, full.names = TRUE, recursive = TRUE, 
                                    pattern = paste("tas", yr, sprintf("%02d", m), sep = "_"))
          pr_file <- list.files(download_location, full.names = TRUE, recursive = TRUE, 
                                pattern = paste("pr", yr, sprintf("%02d", m), sep = "_"))
          
          if ((length(tas_file) != 1) | (length(pr_file) != 1)) {
            print(paste("temp_file:", tas_file))
            print(paste("pr_file:", pr_file))
            stop("Multiple or missing temperature/precipitation files found for specific month/year")
          }
          
          tas <- (read.table(tas_file)[, 1]) 
          pr <- (read.table(pr_file)[, 1])
          
        }
      
      # Get day length and delta for current month
      D <- dL[, m]
      delta <- ddL[, m]
      
      # Calculate W parameter
      W <- ifelse(dry_1 & dry_2, 0, -1.592)
      
      # Calculate breeding probability
      a <- ifelse(P_B(Temp = tas, D = D, delta = delta, W = W) >= 0.5, 1, 0)
      a[which(is.na(a))] <- -1
      
      # Update dry conditions for next iteration
      dry_2 <- dry_1
      dry_1 <- ifelse(pr < (2 * tas), TRUE, FALSE)
      
      # Update consecutive dry months counter
      b <- b + 1
      b[which(dry_1 == FALSE)] <- 0
      b[which(is.na(W))] <- b-1
      
      # Add results to data frames
      breed_df <- cbind(breed_df, a)
      dry_df <- cbind(dry_df, b)
      
      
      gc()
    }
    
    colnames(breed_df)[c(3:14)] <- c(1:12)
    colnames(dry_df)[c(3:14)] <- c(1:12)
    
    which(is.na(breed_df))
    
    breeding_file <- file.path(result_dir, 
                               paste0("breeding_months_", yr, '.txt'))
    dry_months_file <- file.path(result_dir, 
                                 paste0("consecutive_dry_months_", yr, '.txt'))
    
    # Write results
    write.table(breed_df, breeding_file, quote = FALSE, row.names = FALSE)
    write.table(dry_df, dry_months_file, quote = FALSE, row.names = FALSE)

    # Binary versions read by the rabbit model (much faster than the text files)
    climate_df_to_model_bin(breed_df, sub("\\.txt$", ".bin", breeding_file))
    climate_df_to_model_bin(dry_df, sub("\\.txt$", ".bin", dry_months_file))

    breed_df <- breed_df_empty
    dry_df <- dry_df_empty
    
    gc()
    
  }
  
  
  
}

##------------------------------------------------------------------------------------------------------------
## Cut climate files for a smaller grid out of the files for a larger grid
##------------------------------------------------------------------------------------------------------------
# Both grids need the same resolution and cell alignment, e.g. the calibration
# area, which is a crop of the peninsula map. Column and row numbers in the
# output refer to the smaller grid, so they match its habitat maps. Writes the
# text files and the binary files read by the rabbit model.

crop_climate_files <- function(input_dir,
                               output_dir,
                               grid_from,   # raster file of the larger grid (e.g. peninsula template)
                               grid_to,     # raster file of the smaller grid (e.g. calibration template)
                               years) {

  r_from <- terra::rast(grid_from)
  r_to   <- terra::rast(grid_to)

  col_off <- (terra::xmin(r_to) - terra::xmin(r_from)) / terra::xres(r_to)
  row_off <- (terra::ymax(r_from) - terra::ymax(r_to)) / terra::yres(r_to)

  if (any(terra::res(r_from) != terra::res(r_to)) ||
      col_off %% 1 != 0 || row_off %% 1 != 0 || col_off < 0 || row_off < 0 ||
      col_off + terra::ncol(r_to) > terra::ncol(r_from) ||
      row_off + terra::nrow(r_to) > terra::nrow(r_from)) {
    stop("grid_to is not an aligned crop of grid_from")
  }

  if (!dir.exists(output_dir)) {dir.create(output_dir, recursive = TRUE)}

  for (yr in years) {
    for (v in c("breeding_months", "consecutive_dry_months")) {
      df <- data.table::fread(file.path(input_dir, paste0(v, "_", yr, ".txt")))
      df <- df[col > col_off & col <= col_off + terra::ncol(r_to) &
                 row > row_off & row <= row_off + terra::nrow(r_to)]
      df[, `:=`(col = col - col_off, row = row - row_off)]

      out_file <- file.path(output_dir, paste0(v, "_", yr, ".txt"))
      write.table(df, out_file, quote = FALSE, row.names = FALSE)
      climate_df_to_model_bin(as.data.frame(df), sub("\\.txt$", ".bin", out_file),
                              ncols = terra::ncol(r_to), nrows = terra::nrow(r_to))
    }
  }
}
