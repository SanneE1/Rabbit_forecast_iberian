# Load required libraries
library(raster)
library(ncdf4)
library(terra)

corine_raster_path = "data/original_data/U2018_CLC2018_V2020_20u1.tif"
output_folder = "data/GIS_maps/"

# Load the CORINE raster
corine_raster <- rast(corine_raster_path)

# Define the boundaries and crop the CORINE to size
peninsula <- crop(corine_raster, ext(2574200, 3801100, 1515200, 2497800))

# Create template rasters with 500m resolution
peninsula_template <- rast(
  xmin = xmin(peninsula), 
  xmax = xmax(peninsula),
  ymin = ymin(peninsula), 
  ymax = ymax(peninsula),
  resolution = c(500, 500),
  crs = crs(peninsula)
)

template <- resample(peninsula, peninsula_template)
template <- ifel(template < 45, 1, NA)

writeRaster(template, "data/GIS_maps/Peninsula_500_template.tif", 
            datatype = "INT2S", overwrite = TRUE, NAflag = -9999)

# Load transects
transects <- vect("data/observation_data/IberLince_conejo_census/transects.shp")
transects <- project(transects, crs(peninsula_template))
transects <- buffer(transects, 10000)

template_cal <- crop(template, transects)

writeRaster(template_cal, "data/GIS_maps/Peninsula_500_template_calibration.tif", 
            datatype = "INT2S", overwrite = TRUE, NAflag = -9999)



## Historic land cover LANDMAtE ----------------------------------------------------------------------------------
print("Get the dominant category per raster cell in 2015")
LUCAS_rast <- rast("data/original_data/LUC_historic_landcover/LUCAS_LUC_v1.1_historical_Europe_0.1deg_2010_2015.nc")
LUCAS_rast <- LUCAS_rast[[c(81:96)]]

writeRaster(LUCAS_rast, "data/original_data/LUC_historic_landcover/LUCAS_LUC_2015.nc", 
            datatype = "INT2S", overwrite = TRUE, NAflag = -9999)

LUCAS_rast <- project(LUCAS_rast, crs(peninsula_template))

tree <- sum(LUCAS_rast[[c(1:6)]])
shrub <- sum(LUCAS_rast[[c(7,8)]])
grass <- sum(LUCAS_rast[[c(9,10)]])
tundra <- LUCAS_rast[[11]]
swamp <- LUCAS_rast[[12]]
NonCrop <- LUCAS_rast[[13]]
IRRCrop <- LUCAS_rast[[14]]
Urban <- LUCAS_rast[[15]]
Bare <- LUCAS_rast[[16]]

new_cat <- c(tree, shrub, grass, tundra, swamp, NonCrop, IRRCrop, Urban, Bare)
names(new_cat) <- c(1:9)
new_cat <- resample(new_cat, peninsula_template, method = "mode") 

new_cat <- which.max(new_cat)


writeRaster(new_cat, "data/GIS_maps/Rabbit_HabitatMap_LUCAS_2015.asc", 
            datatype = "INT2S", overwrite = TRUE, NAflag = -9999)

cal_rast <- crop(new_cat, transects)

writeRaster(cal_rast, "data/GIS_maps/Rabbit_HabitatMap_LUCAS_2015_calibration.asc", 
            datatype = "INT2S", overwrite = TRUE, NAflag = -9999)


## Future land cover LANDMAtE ----------------------------------------------------------------------------------

landmade_raster_files = list.files("data/original_data/LUC_future_landcover/", full.names = T)

#go through all files
for (file in landmade_raster_files) {
  
  print(file)
  # get scenario
  model <- regmatches(file, regexpr("ssp[[:alnum:]]+", file))
  
  # Load nc file
  full_rast <- rast(file)
  full_rast <- project(full_rast, crs(peninsula_template))
  full_rast <-  resample(full_rast, peninsula_template, method = "mode")
  
  dates <- unique(time(full_rast))
  years <- format(dates, "%Y")
  
  for(i in c(1:length(dates))){

    yearly_rast <- subset(full_rast, time(full_rast) == dates[i])
    tree <- sum(yearly_rast[[c(1:6)]])
    shrub <- sum(yearly_rast[[c(7,8)]])
    grass <- sum(yearly_rast[[c(9,10)]])
    tundra <- yearly_rast[[11]]
    swamp <- yearly_rast[[12]]
    NonCrop <- yearly_rast[[13]]
    IRRCrop <- yearly_rast[[14]]
    Urban <- yearly_rast[[15]]
    Bare <- yearly_rast[[16]]
    
    yearly_rast <- c(tree, shrub, grass, tundra, swamp, NonCrop, IRRCrop, Urban, Bare)
    names(yearly_rast) <- c(1:9)
    
    yearly_rast <- which.max(yearly_rast)
    
    if(!dir.exists(file.path(output_folder, "landmate", model))){
      dir.create(file.path(output_folder, "landmate", model), recursive = T)
    }
    
    writeRaster(yearly_rast, file.path(output_folder, "landmate", model, paste0("Rabbit_HabitatMap_", years[i], ".asc")), 
                datatype = "INT2S", overwrite = TRUE, NAflag = 0)
    
  }
}

# Nature for Future (Natura Connect) --------------------------------------------------------------------------------------------------
# 
# if(!dir.exists(file.path(output_folder, "Nature_For_Future", "N4N"))){
#   dir.create(file.path(output_folder, "Nature_For_Future", "N4N"), recursive = T)
# }
# 
# if(!dir.exists(file.path(output_folder, "Nature_For_Future", "N4S"))){
#   dir.create(file.path(output_folder, "Nature_For_Future", "N4S"), recursive = T)
# }
# 
# if(!dir.exists(file.path(output_folder, "Nature_For_Future", "NaC"))){
#   dir.create(file.path(output_folder, "Nature_For_Future", "NaC"), recursive = T)
# }
# 
# for(type in c("N4N", "N4S", "NaC")){
#   for(yr in c(0:30)) {
#     current_year = yr + 2020
#     
#     N4N_south <- rast(paste0("data/original_data/Nature_for_future_NC/", type, "/South/cov_all.", yr, ".asc"))
#     N4N_west <- rast(paste0("data/original_data/Nature_for_future_NC/", type, "/West/cov_all.", yr, ".asc"))
#     
#     N4N <- merge(N4N_south, N4N_west)
#     crs(N4N) <- st_crs(3035)$wkt           ### There's nothing about CRS in the docs that I could find, but this one fits
#     
#     reclass_mat_NFF <- as.matrix(data.frame(
#       old = c(0:15),
#       new = c(rep(0,4), 2,2,1,1,0,2,2,2,1,0,1,0)
#     ))
#     
#     N4N <- crop(N4N, peninsula)
#     N4N_reclas <- classify(N4N, reclass_mat_NFF)
#     
#     N4N_resample <- resample(N4N_reclas, peninsula_template, method = "mode")
#     
#     
#     writeRaster(N4N_resample, file.path(output_folder, "Nature_For_Future", type, paste0("Rabbit_HabitatMap_", current_year, ".asc")), 
#                 datatype = "INT2S", overwrite = TRUE, NAflag = 0)
#     
#     
#   }
# }


# CORINE map classifications -----------------------------------------------------------------

# Reclassification table --- Based on Fordham 2013 Table S3
reclass_mat <- as.matrix(data.frame(
  old = c(1:44, 48),
  new = c(rep(0,9), 1, 0,1,0,0, 1,1,1,2,1,1,1,1,0,0,1,2,1,1,2,1,0,2,1,rep(0,12))
))

reclas_peninsula <- classify(peninsula, reclass_mat)

# Resample instead of project
reproj_peninsula <- resample(reclas_peninsula, peninsula_template, method = "mode")

writeRaster(reproj_peninsula, "data/GIS_maps/Rabbit_HabitatMap_Fordham_2013.asc", 
            datatype = "INT2S", overwrite = TRUE, NAflag = -9999)


reproj_calibration <- crop(reproj_peninsula, transects)

writeRaster(reproj_calibration, "data/GIS_maps/Rabbit_HabitatMap_Fordham_2013_calibration.asc", 
            datatype = "INT2S", overwrite = TRUE, NAflag = -9999)













