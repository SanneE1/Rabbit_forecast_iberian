library(dplyr)
library(ggplot2)
library(terra)
library(tidyterra)
library(rnaturalearth)
library(sf)
library(patchwork)


# calibration results ----------------------------------------------------------------------------------------

calD <- lapply(list.files("results/calibration/", pattern = "donana", full.names = T, recursive = T), read.csv) %>%
  bind_rows() %>%
  dplyr::select(-X) %>%
  mutate(date = as.Date(paste("15", sprintf("%02d", month) , year, sep = "/"), format = "%d/%m/%Y")) 

calIL <- lapply(list.files("results/calibration/", pattern = "IL", full.names = T, recursive = T), read.csv) %>%
  bind_rows() %>%
  dplyr::select(-X) %>%
  mutate(date = as.Date(paste("15", sprintf("%02d", month) , year, sep = "/"), format = "%d/%m/%Y"),
         diff = (sim_KAI - KAI_calc) )

cal_combos <- read.table("results/calibration_param_values.txt")[,c(1:3)]
colnames(cal_combos) <- colnames(calD)[c(8:10)]
cal_combos <- cal_combos %>% mutate(across(c(lambda, sigma), ~ round(., 3)))
cal_combos$type <- "IL"  
cal_combos$type[1:15] <- "D"

calD <- left_join(calD%>% mutate(across(c(lambda, sigma), ~ round(., 3))), 
                  cal_combos)
calIL <- left_join(calIL%>% mutate(across(c(lambda, sigma), ~ round(., 3))), 
                   cal_combos)

calD$type[which(is.na(calD$type))] <- "Not"
calD$type <- factor(calD$type, levels = c("IL", "D", "Not"))

Dplot <- ggplot(calD %>% group_by(type, date, transect, obs_KAI) %>%
                  summarise(mean = mean(sim_KAI, na.rm = T),
                            lower = mean - (1.96*sd(sim_KAI, na.rm = T)),
                            upper = mean + (1.96*sd(sim_KAI, na.rm = T)))) +
  geom_ribbon(aes(x = date, ymin = lower, ymax = upper, 
                  fill = type), alpha = 0.5) +
  geom_line(aes(x = date, y = mean, group = type, colour = type))  +
  geom_line(aes(x = date, y = obs_KAI * 20, linetype = "Observed"), colour = "black") +
  facet_wrap(vars(transect), scales = "free") +
  scale_y_continuous(name = "Simulated KAI",
                     sec.axis = sec_axis( ~./20 , name = "Observed KAI")) +
  scale_colour_manual(name = "Parameters selected\nbased on",
                      limits = c("D", "IL", "Not"),
                      labels = c("Doñana", "IberLince", "Not selected"),
                      values = c("orange","purple","grey50")) +
  scale_fill_manual(name = "Parameters selected\nbased on",
                    limits = c("D", "IL", "Not"),
                    labels = c("Doñana", "IberLince", "Not selected"),
                    values = c("orange","purple","grey50")) +
  scale_linetype_manual(name = "",          # empty string removes the title
                        values = c("Observed" = 1),
                        labels = c("Observed" = "Observed data")) +
  guides(linetype = guide_legend(
    override.aes = list(colour = "black")
  )) + xlab("Year") + ggtitle("Simulated vs observed KAI from the Doñana transects")

ggsave("results/calibration_D_comparison_plot.png", Dplot,
       dpi = 300, width = 7, height = 4)



df <- calIL %>% group_by(Id, year, KAI_calc, type) %>%
  summarise(mean = mean(sim_KAI, na.rm = T),
            lower = mean - (1.96*sd(sim_KAI, na.rm = T)),
            upper = mean + (1.96*sd(sim_KAI, na.rm = T)))
df$type[which(is.na(df$type))] <- "Not"
df$type <- factor(df$type, levels = c("IL", "D", "Not"))

ILplot <- ggplot(df) + 
  geom_linerange(aes(x = KAI_calc, ymin = upper, ymax = lower, group = type, colour = type), alpha = 0.3) +
  geom_point(aes(x = KAI_calc, y = mean, group = type, colour = type), alpha = 0.3) +
  geom_smooth(aes(x = KAI_calc, y = mean, group = type, colour = type, linetype = type),
              method = "lm") +
  scale_colour_manual(name = "Parameters selected\nbased on",
                      limits = c("D", "IL", "Not"),
                      labels = c("Doñana", "IberLince", "Not selected"),
                      values = c("orange","purple","grey50")) +
  scale_linetype_manual(limits = c("D", "IL", "Not"), 
                        values = c(2,1,1),
                        guide = "none") +
  coord_cartesian(ylim = c(0,200)) +
  xlab("Simulated KAI") + ylab("Observed KAI") +
  ggtitle("Simulated vs observed KAI from the IberLince project")

ggsave("results/calibration_IL_comparison_plot.png", ILplot,
       dpi = 300, width = 5.5, height = 4)


DCI <- calD %>%
  group_by(KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma, transect, obs_KAI, year) %>%
  summarise(mean = mean(sim_KAI, na.rm = T),
            sd = sd(sim_KAI, na.rm = T),
            se = sd/sqrt(n()),
            L95 = mean - (1.96 * se),
            U95 = mean + (1.96 * se)) %>%
  mutate(hit = ifelse((obs_KAI > L95) & (obs_KAI < U95), 1, 0 )) %>%
  group_by(KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma) %>%
  summarise(cor_pearson = cor(obs_KAI, mean, use = "complete.obs"),
            cor_spearman = cor(obs_KAI, mean, method = "spearman", use = "complete.obs"),
            hits = sum(hit, na.rm = T))

ILCI <- calIL %>%
  group_by(KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma, Id, KAI_calc) %>%
  summarise(mean = mean(sim_KAI, na.rm = T),
            sd = sd(sim_KAI, na.rm = T),
            se = sd/sqrt(n()),
            L95 = mean - (1.96 * se),
            U95 = mean + (1.96 * se)) %>%
  mutate(hit = ifelse((KAI_calc > L95) & (KAI_calc < U95), 1, 0 ))%>%
  group_by(KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma) %>%
  summarise(cor_pearson = cor(KAI_calc, mean, use = "complete.obs"),
            cor_spearman = cor(KAI_calc, mean, method = "spearman", use = "complete.obs"),
            hits = sum(hit, na.rm = T))



# hist population sizes  ----------------------------------------------------------------------------------------
source("R/function_compare_maps.R")
source("R/function_plot_densities.R")

hab_map <- rast("data/GIS_maps/Rabbit_HabitatMap_NCsuitability.asc")

hist_plot <- plot_two_maps(left_file = "results/simulations/NC_historic_simulation/Rabbit_Population_distribution_2024_6_mean.csv", 
                           right_file = "results/simulations/NC_historic_simulation/Rabbit_Population_distribution_2024_6_std.csv", 
                           left_title = "Mean density", right_title = "Standard deviation", 
                           template_rast = hab_map, save_plot = T, file_name = "Population_densities_Historical_2025.png")

hist_plot$plot

# Population densities ----------------------------------------------------------------------------------------

plot_two_maps(left_file = "results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2025_6_mean.csv", 
              right_file = "results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2100_6_mean.csv", 
              left_title = "Year 2025", right_title = "Year 2100", 
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_SSP245_2025&2100.png")

plot_two_maps(left_file = "results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2025_6_std.csv", 
              right_file = "results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2100_6_std.csv", 
              left_title = "Year 2025", right_title = "Year 2100", 
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_SSP245_2025&2100_standard_deviation.png")


plot_two_maps(left_file = "results/simulations/NC_simulation_ssp585/Rabbit_Population_distribution_2025_6_mean.csv", 
              right_file = "results/simulations/NC_simulation_ssp585/Rabbit_Population_distribution_2100_6_mean.csv", 
              left_title = "Year 2025", right_title = "Year 2100", 
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_SSP585_2025&2100.png")

plot_two_maps(left_file = "results/simulations/NC_simulation_ssp585/Rabbit_Population_distribution_2025_6_std.csv", 
              right_file = "results/simulations/NC_simulation_ssp585/Rabbit_Population_distribution_2100_6_std.csv", 
              left_title = "Year 2025", right_title = "Year 2100", 
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_SSP585_2025&2100_standard_deviation.png")





# Scenario comparisons ----------------------------------------------------------------------------------------

S2 <- plot_compare_map("NC_simulation_ssp245",2025, "NC_simulation_ssp245", 2100, "A: Moderate", hab_map)
S5 <- plot_compare_map("NC_simulation_ssp585", 2025, "NC_simulation_ssp585", 2100, "B: Severe", hab_map)

# Figure 1
Fig_1 <- S2 + S5 + plot_layout(guides = "collect") & theme(legend.position = "bottom") 

ggsave(Fig_1, file = "results/Population_trends_SSP245_SSP585.png", width = 9, height = 4, dpi = 300)

# Figure 2
A <- plot_compare_map("NC_simulation_ssp245",2100, "NC_simulation_Climate", 2100, "A: Severe Climate", hab_map) & theme(legend.position = "none")
B <- plot_compare_map("NC_simulation_ssp245",2100, "NC_simulation_Landcover", 2100, "B: Severe Landcover", hab_map) & theme(legend.position = "none") 
C <- plot_compare_map("NC_simulation_ssp245",2100, "NC_simulation_ssp585", 2100, "C: Overal difference", hab_map) 

ggsave(A + B, file = "results/Landcover_VS_Climate_upper.png", width = 9, height = 3.5, dpi = 300 )
ggsave(C, file = "results/Landcover_VS_Climate_lower.png", width = 9, height = 4, dpi = 300 )



dif_A <- find_area_change("NC_simulation_ssp245",2100, "NC_simulation_Climate", 2100, hab_map)
dif_B <- find_area_change("NC_simulation_ssp245",2100, "NC_simulation_Landcover", 2100, hab_map)

overlap  <- ifel(dif_A$sig_diff == dif_B$sig_diff, 1, NA)
only_A   <- ifel(!(dif_A$sig_diff == overlap), 1, NA)

dif_C <- find_area_change("NC_simulation_ssp245",2100, "NC_simulation_ssp585", 2100, hab_map)

world <- ne_countries(scale = "medium", returnclass = "sf")
world_cropped <- world %>%
  st_transform(crs(hab_map)) %>%
  st_crop(ext(hab_map))

plot <- (ggplot() +
  geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  # geom_spatraster(data = overlap, fill = "blue") +
  geom_spatraster(data = mask(dif_A$rel_diff, overlap, inverse = T)) +
  scale_fill_gradientn(colours  = RColorBrewer::brewer.pal(11, "RdYlBu"),
                       values   = scales::rescale(c(-1, 0, 0, 2)),
                       limits   = c(-1, 2),
                       oob      = scales::squish,
                       na.value = "transparent",
                       name     = "Relative Change\n in density") +
  theme_minimal() +
  labs(title = "Area's with significant change \nunder climate or landcover change") +
  theme(legend.position = "bottom",
        legend.key = element_rect(colour = "grey80", linewidth = 0.5)
  )) + (ggplot() +
          geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
          # geom_spatraster(data = overlap, fill = "blue") +
          geom_spatraster(data = mask(dif_B$rel_diff, overlap, inverse = T)) +
          scale_fill_gradientn(colours  = RColorBrewer::brewer.pal(11, "RdYlBu"),
                               values   = scales::rescale(c(-1, 0, 0, 2)),
                               limits   = c(-1, 2),
                               oob      = scales::squish,
                               na.value = "transparent",
                               name     = "Relative Change\n in density") +
          theme_minimal() +
          labs(title = "Area's with significant change \nunder climate or landcover change") +
          theme(legend.position = "bottom",
                legend.key = element_rect(colour = "grey80", linewidth = 0.5)
          ))

plot

# landcover changes driving increase/decrease ----------------------------------------------------------------------------

mean_S2 <-  csvToRaster("results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)
lower_S2 <- csvToRaster("results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2100_6_lower_ci.csv", hab_map)
upper_S2 <- csvToRaster("results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2100_6_upper_ci.csv", hab_map)

mean_S54 <- csvToRaster("results/simulations/NC_simulation_ssp585/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)
lower_S54 <- csvToRaster("results/simulations/NC_simulation_ssp585/Rabbit_Population_distribution_2100_6_lower_ci.csv", hab_map)
upper_S54 <- csvToRaster("results/simulations/NC_simulation_ssp585/Rabbit_Population_distribution_2100_6_upper_ci.csv", hab_map)

# Create significance layers
increase_95 <- lower_S54 > upper_S2
decrease_95 <- upper_S54 < lower_S2

LUC_S2 <- rast("data/GIS_maps/suitability/ssp245/Rabbit_HabitatMap_2100.asc")
LUC_S5 <- rast("data/GIS_maps/suitability/ssp585/Rabbit_HabitatMap_2100.asc")

changes <- list("Increase_CI95" = increase_95, 
                "Decrease_CI95" = decrease_95)

Lchange_df <- lapply(names(changes), function(m) {
  
  change <- changes[[m]]
  
  # Extract values where changes is TRUE
  values_2 <- LUC_S2[change]
  colnames(values_2) <- "SSP2"
  values_5 <- LUC_S5[change]
  colnames(values_5) <- "SSP5"
  
  # Create dataframe for this changes
  df <- data.frame(
    SSP2 = values_2,
    SSP5 = values_5) %>%
    group_by(SSP2, SSP5) %>%
    summarise(n = n(), .groups = "drop")
  df$type <- m
  
  return(df)
}) %>%
  bind_rows()

A <- Lchange_df %>%
  mutate(SSP2 = case_when(SSP2 == 1 ~ "Tree",
                          SSP2 == 2 ~ "Shrubs",
                          SSP2 == 3 ~ "Grass",
                          SSP2 == 4 ~ "Tundra",
                          SSP2 == 5 ~ "Swamp", 
                          SSP2 == 6 ~ "Non-Irr. Crops",
                          SSP2 == 7 ~ "Irr. Crops",
                          SSP2 == 8 ~ "Urban",
                          SSP2 == 9 ~ "Bare",
                          TRUE ~ NA),
         SSP5 = case_when(SSP5 == 1 ~ "Tree",
                          SSP5 == 2 ~ "Shrubs",
                          SSP5 == 3 ~ "Grass",
                          SSP5 == 4 ~ "Tundra",
                          SSP5 == 5 ~ "Swamp", 
                          SSP5 == 6 ~ "Non-Irr. Crops",
                          SSP5 == 7 ~ "Irr. Crops",
                          SSP5 == 8 ~ "Urban",
                          SSP5 == 9 ~ "Bare",
                          TRUE ~ NA) 
  ) %>%
  group_by(SSP2, SSP5, type) %>%
  summarise(n = sum(n)) %>%
  pivot_wider(names_from = type, values_from = n) 

write.table(A, file = "clipboard", quote = F, sep = "\t", row.names = F)

head(arrange(A, desc(Increase_CI95)))
sum(A$Increase_CI95, na.rm = T)

head(arrange(A, desc(Decrease_CI95)))
sum(A$Decrease_CI95, na.rm = T)



# climate changes driving increase/decreases ----------------------------------------------------------------

# breeding months
bd45 <- lapply(list.files("data/model_input/peninsula_CESM1-BGC_rcp45/", pattern = "breeding", full.names = T),
               function(x) read.table(x, header = T))

bd45 <- lapply(bd45, function(x) {
  rowSums(x[,-c(1,2)])
}) %>% bind_cols()

bdm <- apply(bd45, 1, mean)
bds <- apply(bd45, 1, sd)

breeding_mean_45 <- hab_map
values(breeding_mean_45) <- bdm
# plot(mask(breeding_mean_45, world_cropped))

breeding_sd_45 <- hab_map
values(breeding_sd_45) <- bds
# plot(mask(breeding_sd_45, world_cropped))


bd85 <- lapply(list.files("data/model_input/peninsula_CESM1-BGC_rcp85/", pattern = "breeding", full.names = T),
               function(x) read.table(x, header = T))

bd85 <- lapply(bd85, function(x) {
  rowSums(x[,-c(1,2)])
}) %>% bind_cols()

bdm8 <- apply(bd85, 1, mean)
bds8 <- apply(bd85, 1, sd)

breeding_mean_85 <- hab_map
values(breeding_mean_85) <- bdm8
# plot(mask(breeding_mean_85, world_cropped))

breeding_sd_85 <- hab_map
values(breeding_sd_85) <- bds8
# plot(mask(breeding_sd_85, world_cropped))

breed45 <- ggplot() +
  geom_spatraster(data = mask(breeding_mean_45, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, limits = c(0, 9))+ 
  ggtitle("RCP 4.5")

breed45sd <- ggplot() +
  geom_spatraster(data = mask(breeding_sd_45, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, limits = c(0, 1.8))+ 
  ggtitle("RCP 4.5")

breed85 <- ggplot() +
  # geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(breeding_mean_85, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, limits = c(0, 9))+ 
  ggtitle("RCP 8.5")

breed85sd <- ggplot() +
  # geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(breeding_sd_85, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, limits = c(0, 1.8))+ 
  ggtitle("RCP 8.5")

breed45
breed85

breed_comparison <- breed45 + breed85 + plot_layout(guides = "collect") + plot_annotation(title = "Average annual number of breeding months\nfrom 2091 to 2100")
breed_sd_comparison <- breed45sd + breed85sd + plot_layout(guides = "collect") + plot_annotation(title = "Standard deviation in number of breeding months\nfrom 2091 to 2100")

ggsave(breed_comparison, file = "results/breeding_months_comparison.png", dpi = 300, width = 7, height = 4)
ggsave(breed_sd_comparison, file = "results/breeding_months_comparison_std.png", dpi = 300, width = 7, height = 4)


diff_breeding <- breeding_mean_85 - breeding_mean_45
diff_breed_sd <- breeding_sd_85 - breeding_sd_45


diff_breeding_plot <- ggplot() +
  # geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(diff_breeding, world_cropped)) +
  scale_fill_viridis_c(na.value = NA) + 
  ggtitle("Difference in average number of breeding months between RCP 4.5 and 8.5")

ggplot() +
  # geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(diff_breed_sd, world_cropped)) +
  scale_fill_viridis_c(na.value = NA)+ 
  ggtitle("Difference in standard deviation of number of breeding months between RCP 4.5 and 8.5")

ggsave(diff_breeding_plot, file = "results/breeding_months_differences.png", dpi = 300, width = 4, height = 4)


# consecutive dry months
cd45 <- lapply(list.files("data/model_input/peninsula_CESM1-BGC_rcp45/", pattern = "dry", full.names = T),
               function(x) read.table(x, header = T))

cd45 <- lapply(cd45, function(x) {
  apply(x[,-c(1,2)], 1, max)
}) %>% bind_cols()

cdm <- apply(cd45, 1, mean)
cds <- apply(cd45, 1, sd)

dry_mean_45 <- hab_map
values(dry_mean_45) <- cdm

dry_sd_45 <- hab_map
values(dry_sd_45) <- cds


cd85 <- lapply(list.files("data/model_input/peninsula_CESM1-BGC_rcp85/", pattern = "dry", full.names = T),
               function(x) read.table(x, header = T))

cd85 <- lapply(cd85, function(x) {
  apply(x[,-c(1,2)], 1, max)
}) %>% bind_cols()

cdm8 <- apply(cd85, 1, mean)
cds8 <- apply(cd85, 1, sd)

dry_mean_85 <- hab_map
values(dry_mean_85) <- cdm8

dry_sd_85 <- hab_map
values(dry_sd_85) <- cds8

dry45 <- ggplot() +
  geom_spatraster(data = mask(dry_mean_45, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, limits = c(0, 15))+ 
  ggtitle("RCP 4.5")

dry45sd <- ggplot() +
  geom_spatraster(data = mask(dry_sd_45, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, limits = c(0, 12.2))+ 
  ggtitle("RCP 4.5")

dry85 <- ggplot() +
  # geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(dry_mean_85, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, limits = c(0, 15))+ 
  ggtitle("RCP 8.5")

dry85sd <- ggplot() +
  # geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(dry_sd_85, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, limits = c(0, 12.2))+ 
  ggtitle("RCP 8.5")

dry_comparison <- dry45 + dry85 + plot_layout(guides = "collect") + plot_annotation(title = "Average maximum number of consecutive dry months per year \nfrom 2091 to 2100")
dry_comparisonsd <- dry45sd + dry85sd + plot_layout(guides = "collect") + plot_annotation(title = "Stadard deviation in maximum number of consecutive dry months per year \nfrom 2091 to 2100")

ggsave(dry_comparison, file = "results/consecutive_dry_months_comparison.png", dpi = 300, width = 7, height = 4)
ggsave(dry_comparisonsd, file = "results/consecutive_dry_months_comparison_std.png", dpi = 300, width = 7, height = 4)

diff_dry <- dry_mean_85 - dry_mean_45
diff_dry_sd <- dry_sd_85 - dry_sd_45


ggplot() +
  # geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(diff_dry, world_cropped)) +
  scale_fill_viridis_c(na.value = NA) + 
  ggtitle("Difference in average maximum number of consecutive dry months between RCP 4.5 and 8.5")

ggplot() +
  # geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(diff_dry_sd, world_cropped)) +
  scale_fill_viridis_c(na.value = NA)+ 
  ggtitle("Difference in standard deviation of maximum number of breeding months between RCP 4.5 and 8.5")



# Changes in projected habitat suitability

hist_suit <- rast("data/GIS_maps/suitability/Rabbit_HabitatMap_historic.asc")
ssp245_2100 <- rast("data/GIS_maps/suitability/ssp245/Rabbit_HabitatMap_2100.asc")
ssp585_2100 <- rast("data/GIS_maps/suitability/ssp585/Rabbit_HabitatMap_2100.asc")

across_time_245 <- ssp245_2100 - hist_suit
across_time_858 <- ssp585_2100 - hist_suit
diff_suit_2100  <- ssp585_2100 - ssp245_2100


ggplot() +
  # geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(across_time_245, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, 
                       limits = c(-1,1),
                       oob = scales::squish) +
  ggtitle("Change in suitability from 2015 to 2100 under SSP245")


ggplot() +
  # geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(across_time_858, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, 
                       limits = c(-1,1),
                       oob = scales::squish) +
  ggtitle("Change in suitability from 2015 to 2100 under SSP585")


ggplot() +
  # geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(diff_suit_2100, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, 
                       limits = c(-1,1),
                       oob = scales::squish) +
  ggtitle("Difference in suitability in 2100 between SSP scenarios")


















