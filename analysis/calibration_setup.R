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

summary_cat_lucas <- extract_lucas %>%
  pivot_longer(
    cols = starts_with("landC"),
    names_to = "layer_name",
    values_to = "percentage"
  ) %>%
  mutate(
    category = as.integer(sub(".*lctype=(\\d+)_.*", "\\1", layer_name)),
    percentage = ifelse(is.na(percentage), 0, percentage)
  ) %>%
  select(ID, category, percentage)

main_cat_lucas <- summary_cat_lucas %>%
  group_by(ID) %>%
  slice_max(percentage, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  group_by(category) %>%
  summarise(
    cell_count = n(),
    n_transects = n_distinct(ID),
    avg_percentage = mean(percentage)
  ) %>%
  arrange(category)

percentage_cat_lucas <- summary_cat_lucas %>%
  group_by(ID, category) %>%
  summarise(
    total_percentage = sum(percentage),
    n_cells = n(),
    .groups = "drop"
  ) %>%
  arrange(ID, category) %>%
  select(ID, category, total_percentage) %>%
  pivot_wider(
    names_from = category,
    values_from = total_percentage,
    values_fill = 0,
    names_prefix = "cat_"
  )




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

