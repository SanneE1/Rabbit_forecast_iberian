library(tidyr)
library(lubridate)

source("R/function_rabbit_distances.R")

args = commandArgs(trailingOnly = T)

sim_output = args[1]
hab_file = "data/GIS_maps/Rabbit_HabitatMap_LUCAS_2015_calibration.asc"
transectsI = "data/observation_data/IberLince_conejo_census/transects.shp"
transectsD = "data/observation_data/Donana_conejos/Transect_oryctolagus.kml"

Dkai <- read.csv("data/observation_data/Donana_conejos/KAI_Rabbit_Night_2024_v1.csv") %>% 
  filter(complete.cases(.)) %>%
  select(-c(`Fecha.1`, `Media.END`)) %>% 
  pivot_longer(-Fecha, names_to = "transect", values_to = "obs_KAI") %>%
  mutate(Fecha = as.Date(Fecha, format = "%d/%m/%Y")) %>%
  group_by(year(Fecha), month(Fecha)) %>%
  mutate(obs_KAI_scale = obs_KAI/max(obs_KAI, na.rm = T)) %>%
  rename(year = `year(Fecha)`,
         month = `month(Fecha)`) %>%
  mutate(transect = stringr::str_replace_all(transect, pattern = "[[:punct:]]|\\s", replacement = "")) %>%
  select(-Fecha)

D_sim <- get_sim_data(sim_output = sim_output, hab_file = hab_file, transectsD = transectsD, obs_data = Dkai) %>%
  mutate(transect = stringr::str_replace_all(transect, pattern = "[[:punct:]]|\\s", replacement = "")) %>%
  select(-Fecha)

Ddf <- left_join(Dkai, D_sim, by=c("transect", "year", "month"))
Ddf$KTrees = args[2]
Ddf$KShrubs = args[3]
Ddf$Kgrass = args[4]
Ddf$KCrops = args[5]
Ddf$KIrrCrops = args[6]
Ddf$DensOpt = args[7]
Ddf$lambda = args[8]
Ddf$sigma = args[9]
Ddf$rep = args[10]

write.csv(Ddf, file.path("results", "calibration", paste0(paste("distance_donana", paste(args[-1], collapse = "_"), sep = "_"), ".csv")))

ILdf <- get_IL_sim_data(sim_output = sim_output, hab_file = hab_file, transectsI = transectsI)
ILdf$KTrees = args[2]
ILdf$KShrubs = args[3]
ILdf$Kgrass = args[4]
ILdf$KCrops = args[5]
ILdf$KIrrCrops = args[6]
ILdf$DensOpt = args[7]
ILdf$lambda = args[8]
ILdf$sigma = args[9]
ILdf$rep = args[10]

write.csv(ILdf, file.path("results", "calibration", paste0(paste("distance_IL", paste(args[-1], collapse = "_"), sep = "_"), ".csv")))

