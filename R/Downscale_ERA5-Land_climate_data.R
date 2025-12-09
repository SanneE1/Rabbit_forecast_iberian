

library(terra)
library(parallel)

# Load habitat raster as template
template <- rast("data/Rabbit_HabitatMap_500_Peninsula_Fordham_2013.asc")

# Load DEM and align to template extent/CRS
# dem <- rast("data/original_data/rasters_COP90/output_hh.tif")   
# dem <- project(dem, crs_target)         # match projection to template
# dem <- crop(dem, extent_target)

# dem <- aggregate(dem, fact = 5, fun = mean, na.rm = TRUE)

# Save processed DEM (for reuse)
# writeRaster(dem, "data/DEM_500m.tif", overwrite = TRUE)
dem <- rast("data/DEM_500m.tif")

crs_target <- crs(template)
extent_target <- ext(template)

# Output dir
out_dir <- file.path("data", "ERA5L_downscaled_historical_climate")

# Era5-Land files downloaded through the API request above
# era5_raw_temp <- rast("data/ERA5L_downscaled_historical_climate/temperature.nc")
# era5_raw_pr <- rast("data/ERA5L_downscaled_historical_climate/precipitation.nc")

# era5_raw_temp <- project(era5_raw_temp, template)
# era5_raw_pr <- project(era5_raw_pr, template)
# writeCDF(era5_raw_temp, "data/ERA5L_downscaled_historical_climate/temperature_projected.nc", varname = "temperature", overwrite = T)
# writeCDF(era5_raw_pr, "data/ERA5L_downscaled_historical_climate/precipitation_projected.nc", varname = "total_precipitation", overwrite = T)

era5_raw_temp <- rast("data/ERA5L_downscaled_historical_climate/temperature_projected.nc")
era5_raw_pr <- rast("data/ERA5L_downscaled_historical_climate/precipitation_projected.nc")

# Ensure DEM matches template
dem_aligned <- project(dem, template)
dem_aligned <- resample(dem_aligned, template, method = "bilinear")


# Temperature Downscaling (Lapse Rate Method)

template_wgs84 <- project(template, "EPSG:4326")
extent_wgs84 <- ext(template_wgs84)









# Prepare coarse resolution DEM (resample to ERA5 resolution for training)
dem_training_temp <- resample(dem_aligned, era5_raw_temp, method = "bilinear")
dem_training_pr <- resample(dem_aligned, era5_raw_pr, method = "bilinear")

# Now krig temperature
downscaled_temp <- KrigR::Kriging(
  Data = era5_raw_temp[[1]],
  Covariates_training = dem_training_temp,  # DEM at ERA5 resolution
  Covariates_target = dem_aligned,          # DEM at target (template) resolution
  Keep_Temporary = FALSE,
  nmax = 40,
  Cores = 1,
  FileName = "temp_downscaled",
  Dir = out_dir,
  verbose = T
)

writeCDF(downscaled_temp, 
         filename = "data/ERA5L_downscaled_historical_climate/temperature_downscaled.nc",
         varname = "downscaled_temperature",
         overwrite = T)

downscaled_pr <- KrigR::Kriging(
  Data = era5_raw_pr,
  Covariates_training = dem_training_pr,
  Covariates_target = dem_aligned,
  Keep_Temporary = FALSE,
  nmax = 40,
  Cores = 1,
  FileName = "pr_downscaled",
  Dir = out_dir,
  verbose = T
)
  

  # Convert units
  if (var == "2m_temperature") {
    r <- r - 273.15  # K → °C
  } else if (var == "total_precipitation") {
    r <- r * 1000    # m → mm
  }
  

