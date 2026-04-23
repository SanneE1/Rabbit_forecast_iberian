# devtools::install_github("https://github.com/ErikKusch/KrigR", ref = "Development")

args = commandArgs(trailingOnly = T)
print(args)

library(KrigR)
library(terra)
library(lubridate)

source("data/CDS_API_info.R")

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
#source("data/CDS_API_info.R")  

Dir.Base <- getwd() # identifying the current directory
Dir.Data <- file.path(Dir.Base, "data", "original_data", "CDS") # folder path for data

## create directories, if they don't exist yet
if (!dir.exists(Dir.Data)) dir.create(Dir.Data)
if (!dir.exists(file.path(Dir.Data, "downscaled_monthly_files_peninsula"))) {dir.create(file.path(Dir.Data, "downscaled_monthly_files_peninsula"), recursive = T)}
if (!dir.exists(file.path(Dir.Data, "downscaled_monthly_files_calibration"))) {dir.create(file.path(Dir.Data, "downscaled_monthly_files_calibration"), recursive = T)}
if (!dir.exists(file.path("data", "model_input", "climate_calibration_historic"))) {dir.create(file.path("data", "model_input", "climate_calibration_historic"), recursive = T)}
if (!dir.exists(file.path("data", "model_input", "climate_peninsula_historic"))) {dir.create(file.path("data", "model_input", "climate_peninsula_historic"), recursive = T)}

if(!exists("hab_rast")) {
  hab_rast <- rast("data/GIS_maps/Rabbit_HabitatMap_Fordham_2013.asc")
  hab_rast <- project(hab_rast,"epsg:4326")
  hab_rast <- extend(hab_rast, 100)
}

if(!exists("dem_rast")){
  dem_rast <- rast("data/original_data/Copernicus_GLO90_Europe_250m.tif")
  dem_rast <- crop(dem_rast, hab_rast)
}

if(!exists("coords_calibration")) { 
  coords_calibration <- read.table("data/coordinates_calibration_EPSG4326.txt")[,c(1,2)]
}
if(!exists("coords_peninsula")) {
  coords_peninsula <- read.table("data/coordinates_peninsula_EPSG4326.txt")[,c(1,2)]  
}


if(!exists(year) | !exists(half)) {
  cat('Using trailing arguments for timeframe')
  year = args[1]
  half = args[2]
} else {
  cat('year and half were already in the environment, ignoring trailing arguments (if provided)')
}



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

Covs_ls <- CovariateSetup(
  Training = CDSTemp_Raw,
  Target = res(hab_rast)[1],
  FilePrefix = paste(year,half, sep = "_"),
  Covariates = dem_rast,
  Source = "Drive",
  Dir = Dir.Data,
  Keep_Global = TRUE
)


for(i in c(1:length(time(CDSTemp_Raw)))){
  name <- paste(lubridate::year(time(CDSTemp_Raw[[i]])), lubridate::month(time(CDSTemp_Raw[[i]])), "Krigged.nc", sep = "_")
  
  CDSTemp_Krig <- Kriging(
    Data = crop(CDSTemp_Raw[[i]], terra::ext(Covs_ls$Training)), # data we want to krig as a raster object
    Covariates_training = Covs_ls[[1]], # training covariate as a raster object
    Covariates_target = Covs_ls[[2]], # target covariate as a raster object
    # Equation = "output_hh", # the covariate(s) we want to use
    nmax = 40, # degree of localisation
    Cores = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")), # we want to krig using three cores to speed this process up
    FileName = name, # the file name for our full kriging output
    Dir = Dir.Data # which directory to save our final input in
  )
  
  temp_calibration <- terra::extract(CDSTemp_Krig$Prediction, coords_calibration)[,2] - 273.15
  temp_peninsula <- terra::extract(CDSTemp_Krig$Prediction, coords_peninsula)[,2] - 273.15
  
  write.table(temp_calibration,
              file.path("data", "original_data", "CDS", "downscaled_monthly_files_calibration",
                        paste0("tas_", year(time(CDSTemp_Raw[[i]])), "_", sprintf("%02d", month(time(CDSTemp_Raw[[i]]))), ".txt")),
              quote = FALSE, row.names = FALSE, col.names = F)
  write.table(temp_peninsula,
              file.path("data", "original_data", "CDS", "downscaled_monthly_files_peninsula",
                        paste0("tas_", year(time(CDSTemp_Raw[[i]])), "_", sprintf("%02d", month(time(CDSTemp_Raw[[i]]))), ".txt")),
              quote = FALSE, row.names = FALSE, col.names = F)
  
}

#  }
#}




