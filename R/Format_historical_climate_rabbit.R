library(terra)
library(lubridate)

# ---------------------------------------------------------------------------------------------
# ERA5-Land monthly precipitation & temperature (2000–2024)
# Download
# ---------------------------------------------------------------------------------------------
#
# API request for data - Python:
# 
# dataset = "reanalysis-era5-land-monthly-means"
# request = {
#   "product_type": ["monthly_averaged_reanalysis"],
#   "variable": [
#     "2m_temperature",
#     "total_precipitation"
#   ],
#   "year": [
#     "2006", "2007", "2008",
#     "2009", "2010", "2011",
#     "2012", "2013", "2014",
#     "2015", "2016", "2017",
#     "2018", "2019", "2020",
#     "2021", "2022", "2023",
#     "2024", "2025"
#   ],
#   "month": [
#     "01", "02", "03",
#     "04", "05", "06",
#     "07", "08", "09",
#     "10", "11", "12"
#   ],
#   "time": ["00:00"],
#   "data_format": "netcdf",
#   "download_format": "zip",
#   "area": [45.3831869151541, -11.8091501887745, 34.7325737729313, 4.24153981962996]
# }
# 
# client = cdsapi.Client()
# client.retrieve(dataset, request).download()


# ---------------------------------------------------------------------------------------------
# Extract values from Corpernicus NetCDF files
# ---------------------------------------------------------------------------------------------
if (!dir.exists(file.path("data", "original_data", "ERA5L_historical_climate", "monthly_files_peninsula"))) {dir.create(file.path("data", "original_data", "ERA5L_historical_climate", "monthly_files_peninsula"), recursive = T)}
if (!dir.exists(file.path("data", "original_data", "ERA5L_historical_climate", "monthly_files_calibration"))) {dir.create(file.path("data", "original_data", "ERA5L_historical_climate", "monthly_files_calibration"), recursive = T)}
if (!dir.exists(file.path("data", "model_input", "climate_calibration_historic"))) {dir.create(file.path("data", "model_input", "climate_calibration_historic"), recursive = T)}
if (!dir.exists(file.path("data", "model_input", "climate_peninsula_historic"))) {dir.create(file.path("data", "model_input", "climate_peninsula_historic"), recursive = T)}

dem <- rast("data/original_data/DEM_rasters_COP90/output_hh.tif")

coords_calibration <- read.table("data/coordinates_calibration_EPSG4326.txt")[,c(1,2)]
coords_peninsula <- read.table("data/coordinates_peninsula_EPSG4326.txt")[,c(1,2)]

temp <- rast("data/original_data/ERA5L_historical_climate/temperature.grib")
precip <- rast("data/original_data/ERA5L_historical_climate/precipitation.grib")

alt_calibration <- terra::extract(dem, coords_calibration)
alt_peninsula <- terra::extract(dem, coords_peninsula)

for(i in c(1:length(time(temp)))){
  date <- time(temp)[i]

  temp_calibration <- extract(subset(temp, i), coords_calibration) - 273.15
  temp_peninsula <- extract(subset(temp,i), coords_peninsula) - 273.15

  #apply the 6.5 degrees decrease per 1000m elevation
  corrected_calibration <- temp_calibration$`SFC (Ground or water surface); 2 metre temperature [C]` - (6.5 * (alt_calibration$output_hh/1000))
  corrected_peninsula <- temp_peninsula$`SFC (Ground or water surface); 2 metre temperature [C]` - (6.5 * (alt_peninsula$output_hh/1000))

  write.table(corrected_calibration,
              file.path("data", "original_data", "ERA5L_historical_climate", "monthly_files_calibration",
                        paste0("tas_", year(date), "_", sprintf("%02d", month(date)), ".txt")),
              quote = FALSE, row.names = FALSE, col.names = F)
  write.table(corrected_peninsula,
              file.path("data", "original_data", "ERA5L_historical_climate", "monthly_files_peninsula",
                        paste0("tas_", year(date), "_", sprintf("%02d", month(date)), ".txt")),
              quote = FALSE, row.names = FALSE, col.names = F)
}

for(i in c(1:length(time(precip)))){
  date <-  time(precip)[i]

  precip_calibration <- extract(subset(precip, i), coords_calibration)
  precip_peninsula <- extract(subset(precip, i), coords_peninsula)
  # Precipitation here is the monthly average of a days's precipitation in m 
  # precip_calibration$precip_month <- days_in_month(date) * 1000 * precip_calibration$`SFC (Ground or water surface); Total precipitation [m]`
  # precip_peninsula$precip_month <- days_in_month(date) * 1000 * precip_peninsula$`SFC (Ground or water surface); Total precipitation [m]`
  
  write.table(precip_calibration[,2],
              file.path("data", "original_data", "ERA5L_historical_climate", "monthly_files_calibration",
                        paste0("pr_", year(date), "_", sprintf("%02d", month(date)), ".txt")),
              quote = FALSE, row.names = FALSE, col.names = F)
  write.table(precip_peninsula[,2],
              file.path("data", "original_data", "ERA5L_historical_climate", "monthly_files_peninsula",
                        paste0("pr_", year(date), "_", sprintf("%02d", month(date)), ".txt")),
              quote = FALSE, row.names = FALSE, col.names = F)
}

# ---------------------------------------------------------------------------------------------
# Format to rabbit variables
# ---------------------------------------------------------------------------------------------

source("R/Format_climate_data_for_rabbit.R")

# # ERA5-Land 
 calculate_BM_cDM(download_location = file.path("data", "original_data", "ERA5L_historical_climate", "monthly_files_calibration"),
                  year_min = 2001,
                  year_max = 2024,
                  result_dir = "data/model_input/climate_calibration_historic/",
                  coord_file = "data/coordinates_calibration_EPSG4326.txt",
                  temperature_type = "ERA5")

calculate_BM_cDM(download_location = file.path("data", "original_data", "ERA5L_historical_climate", "monthly_files_peninsula"),
                 year_min = 2002,
                 year_max = 2024,
                 result_dir = "data/model_input/climate_peninsula_historic/",
                 coord_file = "data/coordinates_peninsula_EPSG4326.txt",
                 temperature_type = "ERA5")

