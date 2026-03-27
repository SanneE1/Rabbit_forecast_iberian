# devtools::install_github("https://github.com/ErikKusch/KrigR", ref = "Development")

library(KrigR)
library(terra)

install.load.package <- function(x){
  if (!require(x, character.only = TRUE))
    install.packages(x, repos='http://cran.us.r-project.org')
  require(x, character.only = TRUE)
}
package_vec <- c("tidyr", # for turning rasters into ggplot-dataframes
                 "ggplot2", # for plotting
                 "viridis", # colour palettes
                 "cowplot", # gridding multiple plots
                 # "ggmap", # obtaining satellite maps
                 # "gimms", # to get some pre-existing data to match in our downscaling
                 "rnaturalearth", # for shapefiles
                 "rnaturalearthdata"#, # for high-resolution shapefiles
                 # "mapview" # for generating mapview outputs
)
sapply(package_vec, install.load.package)

# this file just assigns two objects: API_User and API_Key but stored in data to keep it private
source("data/CDS_API_info.R")  

make_spatial_tiles <- function(master_ext, nx, ny, buf) {
  xmin <- master_ext$xmin;  xmax <- master_ext$xmax
  ymin <- master_ext$ymin;  ymax <- master_ext$ymax
  
  x_breaks <- seq(xmin, xmax, length.out = nx + 1)
  y_breaks <- seq(ymin, ymax, length.out = ny + 1)
  
  tiles <- list()
  for (row in seq_len(ny)) {
    for (col in seq_len(nx)) {
      tile_xmin <- x_breaks[col];     tile_xmax <- x_breaks[col + 1]
      tile_ymin <- y_breaks[row];     tile_ymax <- y_breaks[row + 1]
      
      # Unbuffered extent — used only for final trim after kriging
      crop_ext <- terra::ext(tile_xmin, tile_xmax, tile_ymin, tile_ymax)
      
      # Buffered extent — passed to Kriging() so edge cells have neighbours
      # DRAWBACK: tiles that share edges will have redundant computation in
      # the overlap zone, but this is necessary for variogram stability.
      buf_ext <- terra::ext(
        max(xmin, tile_xmin - buf),
        min(xmax, tile_xmax + buf),
        max(ymin, tile_ymin - buf),
        min(ymax, tile_ymax + buf)
      )
      
      tiles[[length(tiles) + 1]] <- list(
        buf_ext  = buf_ext,
        crop_ext = crop_ext,
        label    = sprintf("r%dc%d", row, col)
      )
    }
  }
  tiles
}

Dir.Base <- getwd() # identifying the current directory
Dir.Data <- file.path(Dir.Base, "data", "original_data", "CDS") # folder path for data

## create directories, if they don't exist yet
if (!dir.exists(Dir.Data)) dir.create(Dir.Data)
if (!dir.exists(file.path(Dir.Data, "downscaled_monthly_files_peninsula"))) {dir.create(file.path(Dir.Data, "downscaled_monthly_files_peninsula"), recursive = T)}
if (!dir.exists(file.path(Dir.Data, "downscaled_monthly_files_calibration"))) {dir.create(file.path(Dir.Data, "downscaled_monthly_files_calibration"), recursive = T)}
if (!dir.exists(file.path("data", "model_input", "climate_calibration_historic"))) {dir.create(file.path("data", "model_input", "climate_calibration_historic"), recursive = T)}
if (!dir.exists(file.path("data", "model_input", "climate_peninsula_historic"))) {dir.create(file.path("data", "model_input", "climate_peninsula_historic"), recursive = T)}


hab_rast <- rast("data/GIS_maps/Rabbit_HabitatMap_Fordham_2013.asc")
hab_rast <- project(hab_rast,"epsg:4326")
hab_rast <- extend(hab_rast, 100)

dem_rast <- rast("data/original_data/Copernicus_GLO90_Europe_250m.tif")
dem_rast <- crop(dem_rast, hab_rast)

coords_calibration <- read.table("data/coordinates_calibration_EPSG4326.txt")[,c(1,2)]
coords_peninsula <- read.table("data/coordinates_peninsula_EPSG4326.txt")[,c(1,2)]

n_tiles_x <- 5
n_tiles_y <- 5
buffer_deg <- 0.5

tiles <- make_spatial_tiles(ext(hab_rast), n_tiles_x, n_tiles_y, buffer_deg)

for (year in 2005:2025) {
  for (half in 1:2) {
    if (half == 1) {
      start_date <- paste0(year, "-01-01 00:00")
      end_date   <- paste0(year, "-06-30 23:00")
    } else {
      start_date <- paste0(year, "-07-01 00:00")
      end_date   <- paste0(year, "-12-31 23:00")
    }
    
    if(!file.exists(file.path(Dir.Data, paste0("CDSTemp_Raw_", year, "_", half, ".nc")))){
      CDSTemp_Raw <- CDownloadS(
        ## Variable and Data Product
        Variable = "2m_temperature", # this is air temperature
        DataSet = "reanalysis-era5-land", # data product from which we want to download
        ## Time-Window
        DateStart = start_date, # date at which time window opens
        DateStop = end_date, # date at which time window terminates
        TZone = "CET", # European Central Time to align with our study region
        ## Temporal Aggregation
        TResolution = "month", # we want daily aggregates
        TStep = 1, # we want aggregates of 1 day each
        ## Spatial Limiting
        Extent = hab_rast, # our rectangular bounding box
        ## File Storing
        Dir = Dir.Data, # where to store the data
        FileName = paste("CDSTemp_Raw", year, half, sep = "_"), # what to call the resulting file
        ## API User Credentials
        API_User = API_User,
        API_Key = API_Key
      )} else {
        cat('reading existing nc file for year:', year, 'half:', half, fill = T)
        CDSTemp_Raw <- rast(file.path(Dir.Data, paste0("CDSTemp_Raw_", year, "_", half, ".nc")))
      }
    
    CDSTemp_Raw <- project(CDSTemp_Raw, hab_rast)
    
    if(!exists("Covs_ls")) {
      Covs_ls <- CovariateSetup(
        Training = CDSTemp_Raw,
        Target = res(hab_rast)[1],
        Covariates = dem_rast,
        Source = "Drive",
        Dir = Dir.Data,
        Keep_Global = TRUE
      )
    } 
    
    for(i in c(1:length(time(CDSTemp_Raw)))){
      name <- paste(lubridate::year(time(CDSTemp_Raw[[i]])), lubridate::month(time(CDSTemp_Raw[[i]])), "Krigged.nc", sep = "_")
      
      if(file.exists(name)) {
        CDSTemp_Krig <- rast(name)
      } else {
        tile_rasts <- vector("list", length(tiles))
        for (t in seq_along(tiles)) {
          tile <- tiles[[t]]
          name_tile <- paste(lubridate::year(time(CDSTemp_Raw[[i]])), lubridate::month(time(CDSTemp_Raw[[i]])), tile$label,  "Krigged.nc", sep = "_")
          
          if(file.exists(name_tile)){
            tile_rasts[[t]] <- rast(name_tile)
          } else {
            
            data_tile <- terra::crop(CDSTemp_Raw[[i]], tile$buf_ext)
            cov_train_tile <- terra::crop(Covs_ls[[1]], tile$buf_ext)
            cov_target_tile <- terra::crop(Covs_ls[[2]], tile$buf_ext)
            
            if (all(is.na(terra::values(data_tile)))) {
              message(sprintf("  Tile %d/%d (%s) is all NA — skipping.",
                              t, length(tiles), tile$label))
              tile_rasts[[t]] <- NULL
              next
            }
            tryCatch({
              tile_Krig <- Kriging(
                Data = data_tile, # data we want to krig as a raster object
                Covariates_training = cov_train_tile, # training covariate as a raster object
                Covariates_target = cov_target_tile, # target covariate as a raster object
                # Equation = "output_hh", # the covariate(s) we want to use
                nmax = 40, # degree of localisation
                Cores = 3, # we want to krig using three cores to speed this process up
                FileName = name_tile, # the file name for our full kriging output
                Dir = Dir.Data # which directory to save our final input in
              )
              
              # Trim the buffer zone — keep only the core tile area
              tile_rasts[[t]] <- terra::crop(tile_Krig[[1]], tile$crop_ext)
            }, error = function(e) {
              warning(sprintf("  Tile %d/%d (%s) FAILED: %s",
                              t, length(tiles), tile$label, conditionMessage(e)))
              tile_rasts[[t]] <<- NULL
            })
            
            
          }
        }
        valid_tiles <- Filter(Negate(is.null), tile_rasts)
        
        tile_sprc  <- terra::sprc(valid_tiles)
        CDSTemp_Krig   <- terra::mosaic(tile_sprc, fun = "mean")
      }
      
      
      temp_calibration <- terra::extract(CDSTemp_Krig, coords_calibration) - 273.15
      temp_peninsula <- terra::extract(CDSTemp_Krig, coords_peninsula) - 273.15
      
      write.table(temp_calibration,
                  file.path("data", "original_data", "ERA5L_historical_climate", "monthly_files_calibration",
                            paste0("tas_", year(date), "_", sprintf("%02d", month(date)), ".txt")),
                  quote = FALSE, row.names = FALSE, col.names = F)
      write.table(temp_peninsula,
                  file.path("data", "original_data", "ERA5L_historical_climate", "monthly_files_peninsula",
                            paste0("tas_", year(date), "_", sprintf("%02d", month(date)), ".txt")),
                  quote = FALSE, row.names = FALSE, col.names = F)
      
    }
    
  }
}




