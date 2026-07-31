plot_two_maps <- function(left_file, left_title, 
                          right_file, right_title,
                          template_rast, guide_max = 16, save_plot = F, file_name = NA) {
  
  world <- ne_countries(scale = "medium", returnclass = "sf")
  world_cropped <- world %>%
    st_transform(crs(template_rast)) %>%
    st_crop(ext(template_rast))
  
  left_rast <- csvToRaster(left_file, template_rast)
  right_rast <- csvToRaster(right_file, template_rast)
  
  two_plot <- (ggplot() +
                  geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
                  geom_spatraster(data = left_rast) +
                  scale_fill_gradientn(colours = c("transparent", "lightgreen", "darkgreen"),
                                       values = c(0, 1/guide_max, 1),
                                       limits = c(0, guide_max),
                                       oob = scales::oob_squish,
                                       na.value = NA,
                                       name = "Rabbit/ha") +
                  theme_minimal() +
                  labs(title = left_title) +
                  theme(legend.position = "bottom")) + 
    (ggplot() +
       geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
       geom_spatraster(data = right_rast) +
       scale_fill_gradientn(colours = c("transparent", "lightgreen", "darkgreen"),
                            values = c(0, 1/guide_max, 1),
                            limits = c(0, guide_max),
                            oob = scales::oob_squish,
                            na.value = NA,
                            name = "Rabbit/ha") +
       theme_minimal() +
       labs(title = right_title) +
       theme(legend.position = "bottom")) +
    plot_layout(guides = "collect") & theme(legend.position = "bottom")
  
  if(save_plot){
    ggsave(two_plot, file = file.path("results", file_name), width = 9, height = 4, dpi = 300)
  }
  
  return(list("plot" = two_plot,
              "left_rast" = left_rast,
              "right_rast" = right_rast)
         )
}