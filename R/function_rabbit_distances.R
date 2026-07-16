library(dplyr)
library(terra)
library(sf)

get_sim_data <- function(sim_output, hab_file, transectsD, obs_data) {
  
  dates <- unique(data.frame(year = obs_data$year, month = obs_data$month)) 
  
  hab_rast <- rast(hab_file)
  transects <- vect(transectsD)
  # transects <- project(transects, crs(hab_rast))
  
  vect_length <- terra::perim(transects)/1000  # Perim gives m, but need km for KAI - not that it matters as we're working with relative index
  # vect_cells <- cells(hab_rast, transects)
  # vect_cells <- vect_cells %>% as.data.frame %>% group_by(ID) %>% summarise(n = length(unique(cell)))
  # vect_cells <- vect_cells$n
  # Above doesn't want to work on the HPC?
  vect_cells = c(41, 12,  2,  3, 26, 39, 12, 38, 41, 12,  9,  6,  7,  4,  6, 19,  
                 6, 23, 10,  3,  9,  7, 12,  5,  5,  7,  3,  5,  4,  4, 10,  6,  4, 14, 10,  8, 10)
  
  area_trans <- data.frame(ID = c(1:37),
                           transect = c("Abalario", "Algaida-Sotos", "Coto del Rey", "Coto del Rey", "Hinojos",
                                        "Hinojos-Guadiamar", "Marismillas", "Muro", "Matochal", "Puntal",
                                        "RBD-este", "Sabinar-Mogea", "Sabinar-Mogea", "Sabinar-Mogea", "Sabinar-Mogea",  
                                        "Sabinar-Mogea", "RBD-este", "RBD-este", "Algaida-Sotos", "Algaida-Sotos", 
                                        "Algaida-Sotos", "Algaida-Sotos", "Coto del Rey", "Coto del Rey", "Coto del Rey", 
                                        "Coto del Rey", "Coto del Rey", "Coto del Rey", "Coto del Rey", "Hinojos", 
                                        "Hinojos", "Marismillas", "Marismillas", "Marismillas", "Puntal",
                                        "Puntal", "Puntal"
                           ))
  
  length_trans <- cbind(area_trans, vect_length, vect_cells) %>% 
    group_by(transect) %>%
    summarise(trans_length = sum(vect_length),
              trans_km2 = sum(vect_cells) * 0.25)
  
  
  
  df <- c()
  
  for (d in c(1:nrow(dates))) {
    tryCatch({
      file = file.path(sim_output, "maps", paste0("Rabbit_Population_distribution_", dates$year[d], "_", dates$month[d], ".csv"))
      
      sim_mat <- as.matrix(read.csv(file, header = F))
      sim_rast <- terra::rasterize(sim_mat, hab_rast)
      values(sim_rast) <- sim_mat  
      
      #--------------------------------------------------------------------------------------------------
      # RBD nigth censuses
      #--------------------------------------------------------------------------------------------------
      date <- paste("15", dates$month[d], dates$year[d], sep = "/") 
      
      cellsT <- terra::extract(sim_rast, transects)
      
      suppressMessages(
        df_yr <- left_join(cellsT, area_trans) %>%
          group_by(transect) %>%
          summarise(totR = sum(last)) %>%
          ungroup() %>%
          left_join(., length_trans) %>%
          mutate(sim_KAI = totR/trans_km2) %>% 
          select(transect, sim_KAI) %>%
          mutate(Fecha = as.Date(date, format = "%d/%m/%Y"),
                 year = year(Fecha),
                 month = month(Fecha)) %>%
          filter(transect %in% c("Coto del Rey", "Algaida-Sotos", "Sabinar-Mogea", "RBD-este", "Puntal", "Marismillas", "Abalario", "Hinojos")) %>%
          mutate(sim_KAI_scale = sim_KAI/max(sim_KAI, na.rm = T))
      )
      df <- rbind(df, df_yr)
    },  error=function(e){})    
  }
  
  return(df)
}



get_IL_sim_data <- function(sim_output, hab_file, transectsI) {
  
  transects <- vect(transectsI)
  hab_rast <- rast(hab_file)
  
  # transects <- terra::project(transects, crs(hab_rast))
  
  dates <- unique(data.frame(year = transects$year, month = transects$month))
  
  df_results <- c()
  
  for(d in c(1:nrow(dates))){
    tryCatch({
      file = file.path(sim_output, "maps", paste0("Rabbit_Population_distribution_", dates$year[d], "_", dates$month[d], ".csv"))
      
      sub_transects <- subset(transects, transects$year == dates$year[d])
      sub_transects <- subset(sub_transects, sub_transects$month == dates$month[d])
      
      vect_cells <- cells(hab_rast, sub_transects)
      vect_cells <- vect_cells %>% as.data.frame %>% group_by(ID) %>% summarise(n = length(unique(cell)))
      vect_cells <- vect_cells$n * 0.25
      
      sim_mat <- as.matrix(read.csv(file, header = F))
      sim_rast <- terra::rasterize(sim_mat, hab_rast)
      values(sim_rast) <- sim_mat  
      
      sim_values <- terra::extract(sim_rast, sub_transects, fun = sum, bind = T)
      
      sim_values$sim_KAI = sim_values$last / vect_cells
      sim_values$sim_scale <- sim_values$sim_KAI / max(sim_values$last, na.rm = T)                 
      
      df_results <- rbind(df_results, as.data.frame(sim_values))                 
    },  error=function(e){})                 
  }
  
  return(df_results) 
}








