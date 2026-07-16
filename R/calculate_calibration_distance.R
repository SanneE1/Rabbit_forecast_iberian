library(tidyr)
library(lubridate)
library(terra)

source("R/function_rabbit_distances.R")

args = commandArgs(trailingOnly = T)

sim_output = args[1]
hab_file = "data/GIS_maps/Peninsula_500_template_calibration.tif"
transectsI = "data/GIS_maps/IberConejoTransects_CRStemplate.gpkg"
transectsD = "data/GIS_maps/DonanaNightDrivesTransects_CRStemplate.gpkg"

Dkai <- read.csv("data/original_data/Rabbit_donana_KAI_PacoCarro/KAI_Rabbit_Night_2024_v1.csv") %>% 
  filter(complete.cases(.)) %>%
  dplyr::select(-c(`Fecha.1`, `Media.END`)) %>% 
  pivot_longer(-Fecha, names_to = "transect", values_to = "obs_KAI") %>%
  mutate(Fecha = as.Date(Fecha, format = "%d/%m/%Y")) %>%
  group_by(year(Fecha), month(Fecha)) %>%
  mutate(obs_KAI_scale = obs_KAI/max(obs_KAI, na.rm = T)) %>%
  rename(year = `year(Fecha)`,
         month = `month(Fecha)`) %>%
  mutate(transect = stringr::str_replace_all(transect, pattern = "[[:punct:]]|\\s", replacement = "")) %>%
  dplyr::select(-Fecha)

D_sim <- get_sim_data(sim_output = sim_output, hab_file = hab_file, transectsD = transectsD, obs_data = Dkai) %>%
  mutate(transect = stringr::str_replace_all(transect, pattern = "[[:punct:]]|\\s", replacement = "")) %>%
  select(-Fecha)

Ddf <- left_join(Dkai, D_sim, by=c("transect", "year", "month"))
Ddf$DensOpt = args[2]
Ddf$lambda = args[3]
Ddf$sigma = args[4]
Ddf$rep = args[5]

write.csv(Ddf, file.path("results", "calibration", paste0(paste("distance_donana", paste(args[-1], collapse = "_"), sep = "_"), ".csv")))

ILdf <- get_IL_sim_data(sim_output = sim_output, hab_file = hab_file, transectsI = transectsI)
ILdf$DensOpt = args[2]
ILdf$lambda = args[3]
ILdf$sigma = args[4]
ILdf$rep = args[5]

write.csv(ILdf, file.path("results", "calibration", paste0(paste("distance_IL", paste(args[-1], collapse = "_"), sep = "_"), ".csv")))

