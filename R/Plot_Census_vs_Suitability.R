library(terra)
library(dplyr)
library(ggplot2)
source("R/transform_maps_to_model_input.R")

transectsI = "data/GIS_maps/IberConejoTransects_CRStemplate.gpkg"
habitat_path    <- "data/original_data/NaturaConnect_SDMs/rabbit_WeightedMeanHabSuit_1km_3035.tif"
template        <- "data/GIS_maps/Peninsula_500_template.tif"

r_template <- rast(template)

r_habitat <- rast(habitat_path) / 10000
r_habitat <- project(r_habitat, crs(r_template))
r_habitat <- crop(r_habitat, r_template)
r_habitat <- resample(r_habitat, r_template)

t <- vect(transectsI)
t <- project(t, crs(r_template))
t <- buffer(t, 10000)


df <- data.frame(
  ID = t$Id,
  obs = t$KAI_calc,
  suitability = extract(r_habitat, t, fun = mean, na.rm = TRUE, ID = F))


ggplot(df, aes(x = obs, y = Oryctolagus.cuniculus)) + 
  geom_point() +
  geom_smooth()

plot(r_habitat)
plot(ifel(r > 0.35, 15,0))

cal_r <- ifel(r > 0.35, 15,0)
cal_r <- crop(cal_r, t)


writeRaster(cal_r, "data/GIS_maps/Rabbit_HabitatMap_NCThreshold35_calibration.asc", datatype = "INT2S", overwrite = TRUE, NAflag = -9999)
transform_asc_file("data/GIS_maps/Rabbit_HabitatMap_NCThreshold35_calibration.asc", 
                   "data/model_input/maps/Rabbit_HabitatMap_NCThreshold35_calibration.txt")




  




