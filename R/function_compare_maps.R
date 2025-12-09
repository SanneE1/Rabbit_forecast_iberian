
source("R/Rasterize_output_maps.R")


plot_compare_map <- function(base, year_base, compare,  year_compare, plot_title, hab_map){
  
  mean_0 <- csvToRaster(paste0("results/simulations/", base, "/Rabbit_Population_distribution_", year_base, "_6_mean.csv"), hab_map)
  lower_0_95 <- csvToRaster(paste0("results/simulations/", base, "/Rabbit_Population_distribution_", year_base, "_6_lower_ci.csv"), hab_map)
  upper_0_95 <- csvToRaster(paste0("results/simulations/", base, "/Rabbit_Population_distribution_", year_base, "_6_upper_ci.csv"), hab_map)
  
  mean_1 <- csvToRaster(paste0("results/simulations/", compare, "/Rabbit_Population_distribution_", year_compare, "_6_mean.csv"), hab_map)
  lower_1_95 <- csvToRaster(paste0("results/simulations/", compare, "/Rabbit_Population_distribution_", year_compare, "_6_lower_ci.csv"), hab_map)
  upper_1_95 <- csvToRaster(paste0("results/simulations/", compare, "/Rabbit_Population_distribution_", year_compare, "_6_upper_ci.csv"), hab_map)
  
  SE_size_0 <- (upper_0_95 - lower_0_95) / (2*1.96)
  lower_0_99 <- mean_0 - (2*SE_size_0)
  upper_0_99 <- mean_0 + (2*SE_size_0)
  
  SE_size_1 <- (upper_1_95 - lower_1_95) / (2*1.96)
  lower_1_99 <- mean_1 - (2*SE_size_1)
  upper_1_99 <- mean_1 + (2*SE_size_1)
  
  # Create significance layers
  increase_95 <- lower_1_95 > upper_0_95
  decrease_95 <- upper_1_95 < lower_0_95
  
  increase_99 <- lower_1_99 > upper_0_99
  decrease_99 <- upper_1_99 < lower_0_99
  
  result_10 <- ifel(increase_99, 2,      
                    ifel(increase_95, 1,                                
                         ifel(decrease_99, -2, 
                              ifel(decrease_95, -1, 0))))
  
  
  result_10_factor <- as.factor(result_10)
  
  plot <- ggplot() +
    geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
    geom_spatraster(data = result_10_factor) +
    scale_fill_manual(breaks = seq(2,-2,-1),
                      labels = c("Increase (99%)",
                                 "Increase (95%)",
                                 "No change",
                                 "Decrease (95%)",
                                 "Decrease (99%)" 
                      ),
                      values = c("olivedrab4", "green3",
                                 NA,
                                 "red1","firebrick4"),
                      name = "Change") +
    theme_minimal() +
    labs(title = plot_title) +
    theme(legend.position = "bottom",
          legend.key = element_rect(colour = "grey80", linewidth = 0.5)
          )
  
  return(plot)
  
  
}