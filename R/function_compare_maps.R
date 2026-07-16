
source("R/Rasterize_output_maps.R")


plot_compare_map <- function(base, year_base, compare,  year_compare, plot_title, hab_map){
  
  world <- ne_countries(scale = "medium", returnclass = "sf")
  world_cropped <- world %>%
    st_transform(crs(hab_map)) %>%
    st_crop(ext(hab_map))
  
  mean_0 <- csvToRaster(paste0("results/simulations/", base, "/Rabbit_Population_distribution_", year_base, "_6_mean.csv"), hab_map)
  lower_0_95 <- csvToRaster(paste0("results/simulations/", base, "/Rabbit_Population_distribution_", year_base, "_6_lower_ci.csv"), hab_map)
  upper_0_95 <- csvToRaster(paste0("results/simulations/", base, "/Rabbit_Population_distribution_", year_base, "_6_upper_ci.csv"), hab_map)
  
  mean_1 <- csvToRaster(paste0("results/simulations/", compare, "/Rabbit_Population_distribution_", year_compare, "_6_mean.csv"), hab_map)
  lower_1_95 <- csvToRaster(paste0("results/simulations/", compare, "/Rabbit_Population_distribution_", year_compare, "_6_lower_ci.csv"), hab_map)
  upper_1_95 <- csvToRaster(paste0("results/simulations/", compare, "/Rabbit_Population_distribution_", year_compare, "_6_upper_ci.csv"), hab_map)
  
  # Create significance layers
  increase_95 <- lower_1_95 > upper_0_95
  decrease_95 <- upper_1_95 < lower_0_95
  
  sig_10 <- ifel(increase_95, T,                                
                 ifel(decrease_95, T, NA))
  
  rel_dif <- (mean_1 - mean_0) / (mean_0 + 0.001)
  # result_10_factor <- as.factor(result_10)
  # print(minmax(rel_dif))
  
  plot <- ggplot() +
    geom_sf(data = world_cropped, fill = "grey40", color = "grey30", linewidth = 0.3) +
    geom_spatraster(data = mask(rel_dif, sig_10)) +
    scale_fill_gradientn(colours  = RColorBrewer::brewer.pal(11, "RdYlBu"),
                         values   = scales::rescale(c(-1, 0, 0, 1)),
                         limits   = c(-1, 1),
                         oob      = scales::squish,
                         na.value = "transparent",
                         name     = "Relative Change\n in density") +
    theme_minimal() +
    labs(title = plot_title) +
    theme(legend.position = "bottom",
          legend.key = element_rect(colour = "grey80", linewidth = 0.5)
    )
  
  
  return(plot)
  
  
}


find_area_change <- function(base, year_base,
                             compare, year_compare,
                             hab_map) {
  
  mean_0 <- csvToRaster(paste0("results/simulations/", base, "/Rabbit_Population_distribution_", year_base, "_6_mean.csv"), hab_map)
  lower_0_95 <- csvToRaster(paste0("results/simulations/", base, "/Rabbit_Population_distribution_", year_base, "_6_lower_ci.csv"), hab_map)
  upper_0_95 <- csvToRaster(paste0("results/simulations/", base, "/Rabbit_Population_distribution_", year_base, "_6_upper_ci.csv"), hab_map)
  
  mean_1 <- csvToRaster(paste0("results/simulations/", compare, "/Rabbit_Population_distribution_", year_compare, "_6_mean.csv"), hab_map)
  lower_1_95 <- csvToRaster(paste0("results/simulations/", compare, "/Rabbit_Population_distribution_", year_compare, "_6_lower_ci.csv"), hab_map)
  upper_1_95 <- csvToRaster(paste0("results/simulations/", compare, "/Rabbit_Population_distribution_", year_compare, "_6_upper_ci.csv"), hab_map)
  
  # Create significance layers
  increase_95 <- lower_1_95 > upper_0_95
  decrease_95 <- upper_1_95 < lower_0_95
  
  sig_10 <- ifel(increase_95, T,                                
                 ifel(decrease_95, T, NA))
  
  rel_dif <- (mean_1 - mean_0) / (mean_0 + 0.001)

  return(list(
    "sig_diff" = sig_10,
    "rel_diff" = rel_dif))
  
  
}
