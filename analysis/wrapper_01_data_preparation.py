import os
from python.transform_asc_to_input_txt_map import process_folder
from python.get_matrix_cell_coordinates import extract_and_transform_coordinates

os.environ["R_HOME"] =  "C:\Program Files\R\R-4.5.1"  
import rpy2.robjects as robjects

# Set variables
output_dir = os.path.join("data", "GIS_maps")
txt_dir = os.path.join("data", "model_input", "maps")

#robjects.r.assign("corine_raster_path", "data/original_data/U2018_CLC2018_V2020_20u1.tif")
robjects.r.assign("output_folder", output_dir)

# HABITAT CLASSIFICATION ---------------------------------------------------------------------------------------
robjects.r.source('R/Reclassify_Rabbit_spatial_map.R')

# ASC TO TXT CONVERTER for maps --------------------------------------------------------------------------------
process_folder(output_dir, txt_dir)

# GET CELL CENTER COORDINATES ----------------------------------------------------------------------------------
rast_file_peninsula = os.path.join(output_dir, "Rabbit_HabitatMap_LUCAS_2015.asc")
output_peninsula = os.path.join("data", "coordinates_peninsula_EPSG4326.txt")
extract_and_transform_coordinates(rast_file_peninsula, output_peninsula)

rast_file_calibration = os.path.join(output_dir, "Rabbit_HabitatMap_LUCAS_2015_calibration.asc")
output_calibration = os.path.join("data", "coordinates_calibration_EPSG4326.txt")
extract_and_transform_coordinates(rast_file_calibration, output_calibration)


rast_file_donana = os.path.join("data", "GIS_Donana", "Rabbit_HabitatMap_LUCAS_2015.asc")
output_donana = os.path.join("data", "coordinates_donana_EPSG4326.txt")
extract_and_transform_coordinates(rast_file_donana, output_donana)


# FORMAT HISTORICAL CLIMATE DATA -------------------------------------------------------------------------------
robjects.r.source('R/Format_historical_climate_rabbit.R')







