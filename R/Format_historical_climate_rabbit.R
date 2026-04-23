library(terra)
library(lubridate)
library(reticulate)

if (!dir.exists(file.path("data", "original_data", "CDS", "monthly_files_peninsula"))) {dir.create(file.path("data", "original_data", "CDS", "monthly_files_peninsula"), recursive = T)}
if (!dir.exists(file.path("data", "original_data", "CDS", "monthly_files_calibration"))) {dir.create(file.path("data", "original_data", "CDS", "monthly_files_calibration"), recursive = T)}
if (!dir.exists(file.path("data", "model_input", "climate_calibration_historic"))) {dir.create(file.path("data", "model_input", "climate_calibration_historic"), recursive = T)}
if (!dir.exists(file.path("data", "model_input", "climate_peninsula_historic"))) {dir.create(file.path("data", "model_input", "climate_peninsula_historic"), recursive = T)}

dem <- rast("data/original_data/Copernicus_GLO90_Europe_250m.tif")

coords_calibration <- read.table("data/coordinates_calibration_EPSG4326.txt")[,c(1,2)]
coords_peninsula <- read.table("data/coordinates_peninsula_EPSG4326.txt")[,c(1,2)]

location_files_calibration = file.path("data", "original_data", "CDS", "monthly_files_calibration") 
location_files_peninsula = file.path("data", "original_data", "CDS", "monthly_files_peninsula")

# ---------------------------------------------------------------------------------------------
# get krigged temperature files
# ---------------------------------------------------------------------------------------------

if(length(list.files(location_files_calibration)) > 0 & length(list.files(location_files_peninsula))> 0){
  cat('this will take a while! Downloading and krigging temperature')
  
  for (year in 2004:2025) {
    for (half in 1:2) {
      source("R/KrigR_historical_climate_data.R")
    }
  }
}


# ---------------------------------------------------------------------------------------------
# get precipitation values
# ---------------------------------------------------------------------------------------------

if(!file.exists(file.path("data", "original_data", "CDS", "precipitation.grib"))){
  cat('Downloading precipitation data, using python')
  
  reticulate::py_install("cdsapi")
  py_run_string('
  
  # API request for data - Python:
import cdsapi

dataset = "reanalysis-era5-land-monthly-means"
request = {
    "product_type": ["monthly_averaged_reanalysis"],
    "variable": ["total_precipitation"],
    "year": [ "2004", "2005",
      "2006", "2007", "2008",
      "2009", "2010", "2011",
      "2012", "2013", "2014",
      "2015", "2016", "2017",
      "2018", "2019", "2020",
      "2021", "2022", "2023",
      "2024", "2025", "2026"
    ],
    "month": [
      "01", "02", "03",
      "04", "05", "06",
      "07", "08", "09",
      "10", "11", "12"
    ],
    "time": ["00:00"],
    "data_format": "grib",
    "download_format": "unarchived",
    "area": [45.3831869151541, -11.8091501887745, 34.7325737729313, 4.24153981962996]
}
target = "data/original_data/CDS/precipitation.grib"

client = cdsapi.Client()
client.retrieve(dataset, request, target)
')
  
}

precip <- rast(file.path("data", "original_data", "CDS", "precipitation.grib"))

for(i in c(1:length(time(precip)))){
  date <-  time(precip)[i]
  
  precip_calibration <- terra::extract(subset(precip, i), coords_calibration)
  precip_peninsula <- terra::extract(subset(precip, i), coords_peninsula)
  
  # Precipitation here is the monthly average of a days's precipitation in m 
  precip_calibration$precip_month <- days_in_month(date) * 1000 * precip_calibration$`SFC (Ground or water surface); Total precipitation [m]`
  precip_peninsula$precip_month <- days_in_month(date) * 1000 * precip_peninsula$`SFC (Ground or water surface); Total precipitation [m]`
  
  write.table(precip_calibration[,2],
              file.path("data", "original_data", "CDS", "monthly_files_calibration",
                        paste0("pr_", year(date), "_", sprintf("%02d", month(date)), ".txt")),
              quote = FALSE, row.names = FALSE, col.names = F)
  write.table(precip_peninsula[,2],
              file.path("data", "original_data", "CDS", "monthly_files_peninsula",
                        paste0("pr_", year(date), "_", sprintf("%02d", month(date)), ".txt")),
              quote = FALSE, row.names = FALSE, col.names = F)
}

# ---------------------------------------------------------------------------------------------
# Format to rabbit variables
# ---------------------------------------------------------------------------------------------

source("R/Format_climate_data_for_rabbit.R")

# # ERA5-Land 
calculate_BM_cDM(download_location = file.path("data", "original_data", "CDS", "monthly_files_calibration"),
                 year_min = 2005,
                 year_max = 2024,
                 result_dir = "data/model_input/climate_calibration_historic/",
                 coord_file = "data/coordinates_calibration_EPSG4326.txt",
                 temperature_type = "ERA5")

calculate_BM_cDM(download_location = file.path("data", "original_data", "CDS", "monthly_files_peninsula"),
                 year_min = 2002,
                 year_max = 2024,
                 result_dir = "data/model_input/climate_peninsula_historic/",
                 coord_file = "data/coordinates_peninsula_EPSG4326.txt",
                 temperature_type = "ERA5")

