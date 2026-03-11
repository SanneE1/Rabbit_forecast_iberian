library(terra)
library(ncdf4)
library(sf)
library(dplyr)
library(tidyr)

# Load your data
LUCAS_file <- rast("data/GIS_maps/Rabbit_HabitatMap_LUCAS_2015.asc")

transectsD <- vect("data/original_data/Rabbit_donana_KAI_PacoCarro/Transect_oryctolagus.kml")
transectsIL <- rbind(
  vect("data/original_data/IberLince_Conejo_Censuses/2018_IBERLINCE_TRACKS_CRG.shp"),
  vect("data/original_data/IberLince_Conejo_Censuses/2023_LYNXCONNECT_tracks.shp"),
  vect("data/original_data/IberLince_Conejo_Censuses/2024_LYNXCONNECT_tracks.shp")
  )

transectsD <- project(transectsD, crs(LUCAS_file))
transectsIL <- project(transectsIL, crs(LUCAS_file))

transects <- rbind(transectsD, transectsIL)
rm(transectsD, transectsIL)

extract_lucas <- terra::extract(LUCAS_file, transects)

names(extract_lucas)[2] <- "LUCAS"

extract_lucas %>%
  group_by(LUCAS) %>% 
  summarise(n = n())




# Write parameter combinations for calibration
KTrees <- c(0)
KShrubs <- c(10, 15)
Kgrass <- c(10, 15)
KCrops <- c(5, 10, 15)
KIrrCrops <- c(0, 5, 10)

D <- c(5, 10)
l <- c(0.05,0.1,0.4)
s <- c(0.5,1,2.5)

df <- expand.grid(KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, D, l, s)

write.table(df, file = "parameter_combinations_calibration.txt",
            col.names = F, row.names = F, quote = F, eol = "\n")

df1 <- expand.grid(D, l, s)
write.table(df1, file = "parameters_combinations_calibration_CORINE.txt",
            col.names = F, row.names = F, quote = F, eol = "\n")
