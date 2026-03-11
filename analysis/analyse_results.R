library(dplyr)
library(ggplot2)
library(terra)
library(tidyterra)
library(rnaturalearth)
library(sf)
library(patchwork)

source("R/function_compare_maps.R")

hab_map <- rast("data/GIS_maps/Rabbit_HabitatMap_LUCAS_2015.asc")
world <- ne_countries(scale = "medium", returnclass = "sf")
world_cropped <- world %>%
  st_transform(crs(hab_map)) %>%
  st_crop(ext(hab_map))


# calibration results ----------------------------------------------------------------------------------------

calD <- lapply(list.files("results/calibration_2004/", pattern = "donana", full.names = T), read.csv) %>%
  bind_rows() %>%
  dplyr::select(-X) %>%
  mutate(date = as.Date(paste("15", sprintf("%02d", month) , year, sep = "/"), format = "%d/%m/%Y")) 

calIL <- lapply(list.files("results/calibration_2004/", pattern = "IL", full.names = T), function(x) {
  s <- stringr::str_split(x, pattern = "_", simplify = T)[,c(3:11)]
  s[9] <- gsub(".csv", "", s[9])
  df <- read.csv(x)
  df$rep <- as.numeric(s[9])
  df$sigma <- as.numeric(s[8])
  return(df)}) %>%
  bind_rows() %>%
  dplyr::select(-X) %>%
  mutate(date = as.Date(paste("15", sprintf("%02d", month) , year, sep = "/"), format = "%d/%m/%Y"),
         diff = (sim_KAI - KAI_calc) )

cal_combos <- read.table("results/calibration_param_values.txt")
cal_combos <- cal_combos[,-9]
colnames(cal_combos) <- colnames(calD)[c(8:15)]
cal_combos$type <- "IL"  
cal_combos$type[1:15] <- "D"

calD <- left_join(calD, cal_combos)
calIL <- left_join(calIL, cal_combos)



ggplot() +
  geom_line(data = calD %>% filter(is.na(type)), 
              aes(x = date, y = sim_KAI, group = interaction(KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma, rep)), colour = "grey") +
  geom_line(data = calD %>% filter(type == "IL"), 
              aes(x = date, y = sim_KAI, group = interaction(KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma, rep)), colour = "darkgreen")+
  geom_line(data = calD %>% filter(type == "IL"), aes(x = date, y = obs_KAI * 20), colour = "black") +
  facet_wrap(vars(transect), scales = "free") + ggplot("IberLince") +
  scale_y_continuous(name = "Simulated KAI",
                     sec.axis = sec_axis( ~./20 , name = "Observed KAI")) 
 
ggplot() +
  geom_line(data = calD %>% filter(is.na(type)), 
            aes(x = date, y = sim_KAI, group = interaction(KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma, rep)), colour = "grey") +
  geom_line(data = calD %>% filter(type == "D"), 
            aes(x = date, y = sim_KAI, group = interaction(KTrees, KShrubs, Kgrass, KCrops, KIrrCrops, DensOpt, lambda, sigma, rep)), colour = "darkblue")+
  geom_line(data = calD %>% filter(type == "D"), aes(x = date, y = obs_KAI * 20), colour = "black") +
  facet_wrap(vars(transect), scales = "free") + ggtitle("Donana") +
  scale_y_continuous(name = "Simulated KAI",
                     sec.axis = sec_axis( ~./20 , name = "Observed KAI"))
  


(ggplot() +
    geom_point(data = calIL %>% filter(is.na(type)), aes(x = KAI_calc, y = mean_sim_KAI), colour = "grey") +
    geom_point(data = calIL %>% filter(type == "IL"), aes(x = KAI_calc, y = mean_sim_KAI), colour = "darkblue") +
    facet_grid(rows = vars(year)) +
    scale_colour_discrete(name = "Combination \nselected") +
    xlab("Observed Kilometer Abundance Index (KAI)") + ylab("mean simulated KAI")+ ggtitle("Selected by IberLince data")
) + (ggplot() +
       geom_point(data = calIL %>% filter(is.na(type)), aes(x = KAI_calc, y = mean_sim_KAI), colour = "grey") +
       geom_point(data = calIL %>% filter(type == "D"), aes(x = KAI_calc, y = mean_sim_KAI), colour = "darkgreen") +
       facet_grid(rows = vars(year)) +
       scale_colour_discrete(name = "Combination \nselected") +
       xlab("Observed Kilometer Abundance Index (KAI)") + ylab("mean simulated KAI")+ ggtitle("Selected by Donana data")
) + plot_layout(guide = "collect")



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


mean_hist <- csvToRaster("results/simulations/Out_hist_sim/Rabbit_Population_distribution_2024_6_mean.csv", hab_map)
std_hist <- csvToRaster("results/simulations/Out_hist_sim/Rabbit_Population_distribution_2024_6_std.csv", hab_map)

hist_plot <- (ggplot() +
                geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
                geom_spatraster(data = mean_hist) +
                scale_fill_gradientn(colours = c("transparent", "lightgreen", "darkgreen"),
                                     values = c(0, 1/25, 1),
                                     limits = c(0, 25),
                                     na.value = NA) +
                theme_minimal() +
                labs(title = "Average population size") +
                theme(legend.position = "right")) + 
  (ggplot() +
     geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
     geom_spatraster(data = std_hist) +
     scale_fill_gradientn(colours = c("transparent", "lightgreen", "darkgreen"),
                          values = c(0, 1/25, 1),
                          limits = c(0, 25),
                          na.value = NA) +
     theme_minimal() +
     labs(title = "Standard deviation") +
     theme(legend.position = "right")) +
  plot_layout(guides = "collect")





# Scenario comparisons ----------------------------------------------------------------------------------------

S2 <- plot_compare_map("Out_ssp245_45",2025, "Out_ssp245_45", 2100, "Moderate", hab_map)
S5 <- plot_compare_map("Out_ssp585_85", 2025, "Out_ssp585_85", 2100, "Severe", hab_map)

# Figure 1
Fig_1 <- S2 + S5 + plot_layout(guides = "collect") & theme(legend.position = "bottom") 

ggsave(Fig_1, file = "results/Population_trends_SSP245_SSP585.png", width = 9, height = 4, dpi = 300)

# Figure 2
A <- plot_compare_map("Out_ssp245_45",2100, "Out_ssp245_85", 2100, "A: Severe Climate", hab_map) & theme(legend.position = "none")
B <- plot_compare_map("Out_ssp245_45",2100, "Out_ssp585_45", 2100, "B: Severe Landcover", hab_map) & theme(legend.position = "none") 
C <- plot_compare_map("Out_ssp245_45",2100, "Out_ssp585_85", 2100, "C: Overal difference", hab_map) 

ggsave(A + B, file = "results/Landcover_VS_Climate_upper.png", width = 9, height = 3.5, dpi = 300 )
ggsave(C, file = "results/Landcover_VS_Climate_lower.png", width = 9, height = 4, dpi = 300 )


# landcover changes driving increase/decrease ----------------------------------------------------------------------------

mean_S2 <-  csvToRaster("results/simulations/Out_ssp245_45/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)
lower_S2 <- csvToRaster("results/simulations/Out_ssp245_45/Rabbit_Population_distribution_2100_6_lower_ci.csv", hab_map)
upper_S2 <- csvToRaster("results/simulations/Out_ssp245_45/Rabbit_Population_distribution_2100_6_upper_ci.csv", hab_map)

mean_S54 <- csvToRaster("results/simulations/Out_ssp585_45/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)
lower_S54 <- csvToRaster("results/simulations/Out_ssp585_45/Rabbit_Population_distribution_2100_6_lower_ci.csv", hab_map)
upper_S54 <- csvToRaster("results/simulations/Out_ssp585_45/Rabbit_Population_distribution_2100_6_upper_ci.csv", hab_map)

SE_size_S2 <- (upper_S2 - lower_S2) / (2*1.96)
lower_S2_99 <- mean_S2 - (2*SE_size_S2)
upper_S2_99 <- mean_S2 + (2*SE_size_S2)

SE_size_S54 <- (upper_S54 - lower_S54) / (2*1.96)
lower_S54_99 <- mean_S54 - (2*SE_size_S54)
upper_S54_99 <- mean_S54 + (2*SE_size_S54)

# Create significance layers
increase_95 <- lower_S54 > upper_S2
decrease_95 <- upper_S54 < lower_S2
increase_99 <- lower_S54_99 > upper_S2_99
decrease_99 <- upper_S54_99 < lower_S2_99

LUC_S2 <- rast("data/GIS_maps/landmate/ssp245/Rabbit_HabitatMap_2100.asc")
LUC_S5 <- rast("data/GIS_maps/landmate/ssp585/Rabbit_HabitatMap_2100.asc")

changes <- list("Increase_CI95" = increase_95, 
                "Decrease_CI95" = decrease_95,
                "Increase_CI99" = increase_99,
                "Decrease_CI99" = decrease_99)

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
  mutate(SSP2 = case_when(SSP2 < 7 ~ "Tree",
                          SSP2 < 9 ~ "Shrubs",
                          SSP2 < 11 ~ "Grass",
                          SSP2 < 13 ~ "Swamp", 
                          SSP2 == 13 ~ "Non-Irr. Crops",
                          SSP2 == 14 ~ "Irr. Crops",
                          SSP2 == 15 ~ "Urban",
                          SSP2 == 16 ~ "Bare",
                          TRUE ~ NA),
         SSP5 = case_when(SSP5 < 7 ~ "Tree",
                          SSP5 < 9 ~ "Shrubs",
                          SSP5 < 11 ~ "Grass",
                          SSP5 < 13 ~ "Swamp", 
                          SSP5 == 13 ~ "Non-Irr. Crops",
                          SSP5 == 14 ~ "Irr. Crops",
                          SSP5 == 15 ~ "Urban",
                          SSP5 == 16 ~ "Bare",
                          TRUE ~ NA) 
  ) %>%
  group_by(SSP2, SSP5, type) %>%
  summarise(n = sum(n)) %>%
  pivot_wider(names_from = type, values_from = n) %>%
  select(contains("95"))

write.table(A, file = "clipboard", quote = F, sep = "\t", row.names = F)

head(arrange(A, desc(Increase_CI95)))
head(arrange(A, desc(Decrease_CI95)))

sum(A$Increase_CI95, na.rm = T)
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

breed85 <- ggplot() +
  # geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(breeding_mean_85, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, limits = c(0, 9))+ 
  ggtitle("RCP 8.5")

breed45
breed85

breed_comparison <- breed45 + breed85 + plot_layout(guides = "collect") + plot_annotation(title = "Average annual number of breeding months\nfrom 2091 to 2100")

ggsave(breed_comparison, file = "results/breeding_months_comparison.png", dpi = 300, width = 7, height = 4)


diff_breeding <- breeding_mean_85 - breeding_mean_45
diff_breed_sd <- breeding_sd_85 - breeding_sd_45


ggplot() +
  # geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(diff_breeding, world_cropped)) +
  scale_fill_viridis_c(na.value = NA) + 
  ggtitle("Difference in average number of breeding months between RCP 4.5 and 8.5")

ggplot() +
  # geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(diff_breed_sd, world_cropped)) +
  scale_fill_viridis_c(na.value = NA)+ 
  ggtitle("Difference in standard deviation of number of breeding months between RCP 4.5 and 8.5")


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
plot(mask(dry_mean_45, world_cropped))

dry_sd_45 <- hab_map
values(dry_sd_45) <- cds
# plot(mask(dry_sd_45, world_cropped))


cd85 <- lapply(list.files("data/model_input/peninsula_CESM1-BGC_rcp85/", pattern = "dry", full.names = T),
               function(x) read.table(x, header = T))

cd85 <- lapply(cd85, function(x) {
  apply(x[,-c(1,2)], 1, max)
}) %>% bind_cols()

cdm8 <- apply(cd85, 1, mean)
cds8 <- apply(cd85, 1, sd)

dry_mean_85 <- hab_map
values(dry_mean_85) <- cdm8
# plot(mask(dry_mean_85, world_cropped))

dry_sd_85 <- hab_map
values(dry_sd_85) <- cds8
# plot(mask(dry_sd_85, world_cropped))

dry45 <- ggplot() +
  geom_spatraster(data = mask(dry_mean_45, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, limits = c(0, 15))+ 
  ggtitle("RCP 4.5")

dry85 <- ggplot() +
  # geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(dry_mean_85, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, limits = c(0, 15))+ 
  ggtitle("RCP 8.5")

dry_comparison <- dry45 + dry85 + plot_layout(guides = "collect") + plot_annotation(title = "Average maximum number of consecutive dry months per year \nfrom 2091 to 2100")

ggsave(dry_comparison, file = "results/consecutive_dry_months_comparison.png", dpi = 300, width = 7, height = 4)

diff_dry <- dry_mean_85 - dry_mean_45
diff_dry_sd <- dry_sd_85 - dry_sd_45


ggplot() +
  # geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(diff_breeding, world_cropped)) +
  scale_fill_viridis_c(na.value = NA)+ 
  ggtitle("Difference in average maximum number of consecutive dry months between RCP 4.5 and 8.5")

ggplot() +
  # geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(diff_breed_sd, world_cropped)) +
  scale_fill_viridis_c(na.value = NA)+ 
  ggtitle("Difference in standard deviation of maximum number of breeding months between RCP 4.5 and 8.5")






