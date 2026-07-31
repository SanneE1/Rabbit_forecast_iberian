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
  # dplyr::select(-X) %>%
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

# Baseline
plot_two_maps(left_file = "results/simulations/NC_simulation_Baseline/Rabbit_Population_distribution_2025_6_mean.csv", 
              right_file = "results/simulations/NC_simulation_Baseline/Rabbit_Population_distribution_2100_6_mean.csv", 
              left_title = "Year 2025", right_title = "Year 2100", 
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_Baseline_2025&2100.png")

plot_two_maps(left_file = "results/simulations/NC_simulation_Baseline/Rabbit_Population_distribution_2025_6_std.csv", 
              right_file = "results/simulations/NC_simulation_Baseline/Rabbit_Population_distribution_2100_6_std.csv", 
              left_title = "Year 2025", right_title = "Year 2100", 
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_Baseline_2025&2100_standard_deviation.png")
# Climate
plot_two_maps(left_file = "results/simulations/NC_simulation_Climate/Rabbit_Population_distribution_2025_6_mean.csv", 
              right_file = "results/simulations/NC_simulation_Climate/Rabbit_Population_distribution_2100_6_mean.csv", 
              left_title = "Year 2025", right_title = "Year 2100", 
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_Climate_2025&2100.png")

plot_two_maps(left_file = "results/simulations/NC_simulation_Climate/Rabbit_Population_distribution_2025_6_std.csv", 
              right_file = "results/simulations/NC_simulation_Climate/Rabbit_Population_distribution_2100_6_std.csv", 
              left_title = "Year 2025", right_title = "Year 2100", 
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_Climate_2025&2100_standard_deviation.png")

# Land Cover
plot_two_maps(left_file = "results/simulations/NC_simulation_Landcover/Rabbit_Population_distribution_2025_6_mean.csv", 
              right_file = "results/simulations/NC_simulation_Landcover/Rabbit_Population_distribution_2100_6_mean.csv", 
              left_title = "Year 2025", right_title = "Year 2100", 
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_LandCover_2025&2100.png")

plot_two_maps(left_file = "results/simulations/NC_simulation_Landcover/Rabbit_Population_distribution_2025_6_std.csv", 
              right_file = "results/simulations/NC_simulation_Landcover/Rabbit_Population_distribution_2100_6_std.csv", 
              left_title = "Year 2025", right_title = "Year 2100", 
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_LandCover_2025&2100_standard_deviation.png")

# Future (SSP585)
plot_two_maps(left_file = "results/simulations/NC_simulation_ssp585/Rabbit_Population_distribution_2025_6_mean.csv", 
              right_file = "results/simulations/NC_simulation_ssp585/Rabbit_Population_distribution_2100_6_mean.csv", 
              left_title = "Year 2025", right_title = "Year 2100", 
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_SSP585_2025&2100.png")

plot_two_maps(left_file = "results/simulations/NC_simulation_ssp585/Rabbit_Population_distribution_2025_6_std.csv", 
              right_file = "results/simulations/NC_simulation_ssp585/Rabbit_Population_distribution_2100_6_std.csv", 
              left_title = "Year 2025", right_title = "Year 2100", 
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_SSP585_2025&2100_standard_deviation.png")


# Population density comparison between Baseline and Future
plot_two_maps(left_file = "results/simulations/NC_simulation_Baseline/Rabbit_Population_distribution_2100_6_mean.csv", 
              right_file = "results/simulations/NC_simulation_ssp585/Rabbit_Population_distribution_2100_6_mean.csv", 
              left_title = "A: Baseline scenario", right_title = "B: Future scenario", 
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_Baseline_SSP585_2100.png")

plot_two_maps(left_file = "results/simulations/NC_simulation_Baseline/Rabbit_Population_distribution_2100_6_std.csv", 
              right_file = "results/simulations/NC_simulation_ssp585/Rabbit_Population_distribution_2100_6_std.csv", 
              left_title = "A: Baseline scenario", right_title = "B: Future scenario", 
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_Baseline_SSP585_2100_standard_deviation.png")




# Scenario comparisons ----------------------------------------------------------------------------------------

S2 <- plot_compare_map("NC_simulation_ssp245",2025, "NC_simulation_ssp245", 2100, "A: Moderate", hab_map)
S5 <- plot_compare_map("NC_simulation_ssp585", 2025, "NC_simulation_ssp585", 2100, "B: Severe", hab_map)

future_comparisons <- S2 + S5 + plot_layout(guides = "collect") & theme(legend.position = "bottom") 

ggsave(future_comparisons, file = "results/Population_trends_SSP245_SSP585.png", width = 9, height = 4, dpi = 300)

# Figure 1
ggsave(S5 + theme(legend.position = "bottom") + ggtitle("Rabbit Population Trends under SSP585", subtitle =  "from 2025 to 2100 "), 
       file = "results/Population_trends_SSP585.png", width = 5, height = 4, dpi = 300)


# Figure 2
A <- plot_compare_map("NC_simulation_Baseline",2100, "NC_simulation_Climate", 2100, "A: Climate", hab_map) & theme(legend.position = "none")
B <- plot_compare_map("NC_simulation_Baseline",2100, "NC_simulation_Landcover", 2100, "B: Land Cover", hab_map) & theme(legend.position = "none") 
C <- plot_compare_map("NC_simulation_Baseline",2100, "NC_simulation_ssp585", 2100, "C: Future", hab_map) 

ggsave(A + B, file = "results/Landcover_VS_Climate_upper.png", width = 9, height = 3.5, dpi = 300 )
ggsave(C, file = "results/Landcover_VS_Climate_lower.png", width = 9, height = 4, dpi = 300 )


# landcover changes driving increase/decrease ----------------------------------------------------------------------------

mean_B <-  csvToRaster("results/simulations/NC_simulation_Baseline/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)
lower_B <- csvToRaster("results/simulations/NC_simulation_Baseline/Rabbit_Population_distribution_2100_6_lower_ci.csv", hab_map)
upper_B <- csvToRaster("results/simulations/NC_simulation_Baseline/Rabbit_Population_distribution_2100_6_upper_ci.csv", hab_map)

mean_S54 <- csvToRaster("results/simulations/NC_simulation_ssp585/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)
lower_S54 <- csvToRaster("results/simulations/NC_simulation_ssp585/Rabbit_Population_distribution_2100_6_lower_ci.csv", hab_map)
upper_S54 <- csvToRaster("results/simulations/NC_simulation_ssp585/Rabbit_Population_distribution_2100_6_upper_ci.csv", hab_map)

mean_C <-  csvToRaster("results/simulations/NC_simulation_Climate/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)
lower_C <- csvToRaster("results/simulations/NC_simulation_Climate/Rabbit_Population_distribution_2100_6_lower_ci.csv", hab_map)
upper_C <- csvToRaster("results/simulations/NC_simulation_Climate/Rabbit_Population_distribution_2100_6_upper_ci.csv", hab_map)

mean_L <-  csvToRaster("results/simulations/NC_simulation_Landcover/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)
lower_L <- csvToRaster("results/simulations/NC_simulation_Landcover/Rabbit_Population_distribution_2100_6_lower_ci.csv", hab_map)
upper_L <- csvToRaster("results/simulations/NC_simulation_Landcover/Rabbit_Population_distribution_2100_6_upper_ci.csv", hab_map)

# Create significance layers
increase_95 <- lower_S54 > upper_B
decrease_95 <- upper_S54 < lower_B

sig_mask <- ifel(increase_95, T, ifel(decrease_95, T, NA))

# there are no significant area's in Climate and Landcover that do not appear in 
# the Future scenario (so no total compensation)
sig_clim <- ifel(lower_C > upper_B, T, ifel(upper_C < lower_B, T, NA))
sig_land <- ifel(lower_L > upper_B, T, ifel(upper_L < lower_B, T, NA))
sig_driv <- sig_clim | sig_land
sig_diff <- ifel(sig_mask != sig_driv, T, F)

## ----------------


global(increase_95, fun = "sum", na.rm = T)
global(decrease_95, fun = "sum", na.rm = T)

Dbase <- csvToRaster("results/simulations/NC_simulation_Baseline/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)
Dclim <- csvToRaster("results/simulations/NC_simulation_Climate/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)
Dland <- csvToRaster("results/simulations/NC_simulation_Landcover/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)
Dfut <- csvToRaster("results/simulations/NC_simulation_ssp585/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)

delta_c <- Dclim - Dbase
delta_l <- Dland - Dbase
delta_i <- Dfut - Dclim - Dland + Dbase
delta_f <- Dfut - Dbase

# how many increases vs decreases are there?
a <- values(ifel(mask(delta_c, sig_clim) > 0, 1, ifel(mask(delta_c, sig_clim) < 0, -1, NA)))
cat('\nClimate driven increases: ', length(which(a == 1))/length(which(!is.na(a))) * 100, '%\n')
cat('\nClimate driven decreases: ', length(which(a == -1))/length(which(!is.na(a))) * 100, '%\n')

b <- values(ifel(mask(delta_l, sig_land) > 0, 1, ifel(mask(delta_l, sig_land) < 0, -1, NA)))
cat('\nLand Cover driven increases: ', length(which(b == 1))/length(which(!is.na(b))) * 100, '%\n')
cat('\nLand Cover driven decreases: ', length(which(b == -1))/length(which(!is.na(b))) * 100, '%\n')

c <- values(ifel(mask(delta_f, sig_mask) > 0, 1, ifel(mask(delta_f, sig_mask) < 0, -1, NA)))
cat('\nFuture increases: ', length(which(c == 1))/length(which(!is.na(c))) * 100, '%\n')
cat('\nFuture decreases: ', length(which(c == -1))/length(which(!is.na(c))) * 100, '%\n')

d <- length(which(!is.na(values(sig_driv))))
cat('\nNumber of cells where sig. changes in Landcover and Climate overlap:', d)

# create change overview table ------------------------------------------------------------------------------------

classify_change <- function(mean_raster, lower_raster, upper_raster,
                            mean_base, lower_base, upper_base,
                            mask_r = NULL) {
  if(is.null(mask_r)){
    increase <- lower_raster > upper_base
    decrease <- upper_raster < lower_base
  } else {
    increase <- mask(lower_raster > upper_base, mask_r)
    decrease <- mask(upper_raster < lower_base, mask_r)
  }
  
  ifel(increase, 1,
       ifel(decrease, -1, 0))
}

## Change Table for whole raster
clim_class <- classify_change(mean_C, lower_C, upper_C, mean_B, lower_B, upper_B)
land_class <- classify_change(mean_L, lower_L, upper_L, mean_B, lower_B, upper_B)
future_class <- classify_change(mean_S54, lower_S54, upper_S54, mean_B, lower_B, upper_B)

comparison <- data.frame(climate = values(clim_class)[,1],
                         landcover = values(land_class)[,1],
                         future = values(future_class)[,1]
                         )

comparison <- comparison |>
  transform(
    climate = factor(climate,
                     levels=c(-1,0,1),
                     labels=c("Decrease","No change","Increase")),
    landcover = factor(landcover,
                       levels=c(-1,0,1),
                       labels=c("Decrease","No change","Increase")),
    future = factor(future,
                    levels=c(-1,0,1),
                    labels=c("Decrease","No change","Increase"))
  )

table_all <- as.data.frame(
  table(
    Climate = comparison$climate,
    Landcover = comparison$landcover,
    Future = comparison$future
  )
)
table_all$Percent <- 
  round(table_all$Freq / sum(table_all$Freq) * 100, 3)

table_all

## Change Table for significant areas

clim_class_sig <- classify_change(mean_C, lower_C, upper_C, mean_B, lower_B, upper_B, mask_r = sig_mask | sig_driv)
land_class_sig <- classify_change(mean_L, lower_L, upper_L, mean_B, lower_B, upper_B, mask_r = sig_mask | sig_driv)
future_class_sig <- classify_change(mean_S54, lower_S54, upper_S54, mean_B, lower_B, upper_B, mask_r = sig_mask | sig_driv)

comparison_sig <- data.frame(climate = values(clim_class_sig)[,1],
                         landcover = values(land_class_sig)[,1],
                         future = values(future_class_sig)[,1]
                         ) 
comparison_sig <- comparison_sig |>
  transform(
    climate = factor(climate,
                     levels=c(-1,0,1),
                     labels=c("Decrease","No change","Increase")),
    landcover = factor(landcover,
                       levels=c(-1,0,1),
                       labels=c("Decrease","No change","Increase")),
    future = factor(future,
                    levels=c(-1,0,1),
                    labels=c("Decrease","No change","Increase"))
  )

table_sig <- as.data.frame(
  table(
    Climate = comparison_sig$climate,
    Landcover = comparison_sig$landcover,
    Future = comparison_sig$future
  )
) |>
  filter(Freq > 0)

table_sig$Percent <- 
  round(table_sig$Freq / sum(table_sig$Freq) * 100, 3)

table_sig

write.csv(table_sig, "clipboard", row.names = FALSE, quote = FALSE)






# Mean Absolute Change
mac_c <- global(abs(delta_c), fun = "sum", na.rm = T)
mac_l <- global(abs(delta_l), fun = "sum", na.rm = T)
mac_i <- global(abs(delta_i), fun = "sum", na.rm = T)

rel_contribution <- mask(abs(delta_c)/(abs(delta_c) + abs(delta_l)), increase_95 + decrease_95, maskvalues = 0)
plot(rel_contribution)
global(rel_contribution, 
       fun = "mean", na.rm = T)

plot(sign(mask(delta_c, sig_mask)) != sign(mask(delta_l, sig_mask)))

mins <- min(abs(delta_c), abs(delta_l))
comp_mag <- ifel(delta_c * delta_l < 0, mins, 0)
reinf_mag <- ifel(delta_c * delta_l > 0, mins, 0)

plot(comp_mag)
plot(reinf_mag)





# changes in input variables ----------------------------------------------------------------

world <- ne_countries(scale = "medium", returnclass = "sf")
world_cropped <- world %>%
  st_transform(crs(hab_map)) %>%
  st_crop(ext(hab_map))


# breeding months
BM_files <- list.files("data/model_input/peninsula_CESM1-BGC_rcp85/", pattern = "breeding", full.names = T)

years <- as.integer(sub("^.*_(\\d{4})\\.txt$", "\\1", basename(BM_files)))

BMhistoric <- lapply(BM_files[years %in% 2015:2024], function(f) {
  x <- read.table(f, skip = 1)
  rowSums(x[,-c(1,2)])
}) %>% bind_cols()

BMfuture <-lapply(BM_files[years %in% 2091:2100], function(f) {
  x <- read.table(f, skip = 1)
  rowSums(x[,-c(1,2)])
}) %>% bind_cols()

bdhist <- apply(BMhistoric, 1, mean)
bdhist_sd <- apply(BMhistoric, 1, sd)

bdfut <- apply(BMfuture, 1, mean)
bdfut_sd <- apply(BMfuture, 1, sd)

bdhist_map <- hab_map
values(bdhist_map) <- bdhist
bdhist_map_sd <- hab_map
values(bdhist_map_sd) <- bdhist_sd


bdfut_map <- hab_map
values(bdfut_map) <- bdfut
bdfut_map_sd <- hab_map
values(bdfut_map_sd) <- bdfut_sd

breedhist <- ggplot() +
  geom_spatraster(data = mask(bdhist_map, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, limits = c(0, 9))+ 
  ggtitle("2015 to 2025")

breedhistsd <- ggplot() +
  geom_spatraster(data = mask(bdhist_map_sd, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, limits = c(0, 1.8))+ 
  ggtitle("2015 to 2025")

breedfut <- ggplot() +
  geom_spatraster(data = mask(bdfut_map, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, limits = c(0, 9))+ 
  ggtitle("2091 to 2100")

breedfutsd <- ggplot() +
  geom_spatraster(data = mask(bdfut_map_sd, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, limits = c(0, 1.8))+ 
  ggtitle("2091 to 2100")

breed_comparison <- breedhist + breedfut + plot_layout(guides = "collect") + plot_annotation(title = "Average annual number of breeding months")
breed_sd_comparison <- breedfutsd + breedfutsd + plot_layout(guides = "collect") + plot_annotation(title = "Standard deviation in number of breeding months")

ggsave(breed_comparison, file = "results/breeding_months_comparison.png", dpi = 300, width = 7, height = 4)
ggsave(breed_sd_comparison, file = "results/breeding_months_comparison_std.png", dpi = 300, width = 7, height = 4)


diff_breeding <- bdfut_map - bdhist_map
diff_breed_sd <- bdfut_map_sd - bdhist_map_sd


diff_breeding_plot <- ggplot() +
  geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(diff_breeding, world_cropped)) +
  scale_fill_viridis_c(na.value = NA) + 
  ggtitle("Difference in average number of breeding months \nbetween 2015:2025 and 2091:2100")

ggplot() +
  # geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(diff_breed_sd, world_cropped)) +
  scale_fill_viridis_c(na.value = NA)+ 
  ggtitle("Difference in standard deviation of number of breeding months between RCP 4.5 and 8.5")

ggsave(diff_breeding_plot, file = "results/breeding_months_differences.png", dpi = 300, width = 4, height = 4)


# consecutive dry months
DM_files <- list.files("data/model_input/peninsula_CESM1-BGC_rcp85/", pattern = "dry", full.names = T)

years <- as.integer(sub("^.*_(\\d{4})\\.txt$", "\\1", basename(DM_files)))

DMhistoric <- lapply(DM_files[years %in% 2015:2024], function(f) {
  x <- read.table(f, header = T)
  apply(x[,-c(1,2)], 1, max)
}) %>% bind_cols()

DMfuture <- lapply(DM_files[years %in% 2091:2100], function(f) {
  x <- read.table(f, header = T)
  apply(x[,-c(1,2)], 1, max)
}) %>% bind_cols()

ddhist <- apply(DMhistoric, 1, mean)
ddhist_sd <- apply(DMhistoric, 1, sd)

ddfut <- apply(DMfuture, 1, mean)
ddfut_sd <- apply(DMfuture, 1, sd)

ddhist_map <- hab_map
values(ddhist_map) <- ddhist
ddhist_map_sd <- hab_map
values(ddhist_map_sd) <- ddhist_sd


ddfut_map <- hab_map
values(ddfut_map) <- ddfut
ddfut_map_sd <- hab_map
values(ddfut_map_sd) <- ddfut_sd


dryhist <- ggplot() +
  geom_spatraster(data = mask(ddhist_map, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, limits = c(0, 15))+ 
  ggtitle("2015 to 2025")

dryhistsd <- ggplot() +
  geom_spatraster(data = mask(ddhist_map_sd, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, limits = c(0, 12.2))+ 
  ggtitle("2015 to 2025")

dryfut <- ggplot() +
  geom_spatraster(data = mask(ddfut_map, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, limits = c(0, 15))+ 
  ggtitle("2091 to 2100")

dryfutsd <- ggplot() +
  geom_spatraster(data = mask(ddfut_map_sd, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, limits = c(0, 12.2))+ 
  ggtitle("2091 to 2100")


dry_comparison <- dryhist + dryfut + plot_layout(guides = "collect") + plot_annotation(title = "Average maximum number of consecutive dry months per year")
dry_sd_comparison <- dryhistsd + dryfutsd + plot_layout(guides = "collect") + plot_annotation(title = "Standard deviation in maximum number of consecutive dry months per year")


ggsave(dry_comparison, file = "results/consecutive_dry_months_comparison.png", dpi = 300, width = 7, height = 4)
ggsave(dry_sd_comparison, file = "results/consecutive_dry_months_comparison_std.png", dpi = 300, width = 7, height = 4)


diff_dry <- ddfut_map - ddhist_map
diff_dry_sd <- ddfut_map_sd - ddhist_map_sd


diff_dry_plot <- ggplot() +
  geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(diff_dry, world_cropped)) +
  scale_fill_viridis_c(na.value = NA) + 
  ggtitle("Difference in average maximum number of consecutive dry months between 2015:2025 and 2091:2100")
diff_dry_plot

ggplot() +
  geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(diff_dry_sd, world_cropped)) +
  scale_fill_viridis_c(na.value = NA)+ 
  ggtitle("Difference in standard deviation of maximum number of consecutive dry months between 2015:2025 and 2091:2100")

ggsave(diff_dry_plot, file = "results/Consecutive_drymonths_differences.png", dpi = 300, width = 4, height = 4)




# Changes in projected habitat suitability

hist_suit <- rast("data/GIS_maps/suitability/Rabbit_HabitatMap_historic.asc")
ssp585_2100 <- rast("data/GIS_maps/suitability/ssp585/Rabbit_HabitatMap_2100.asc")

across_time_858 <- ssp585_2100 - hist_suit


ggplot() +
  # geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(across_time_858, world_cropped)) +
  scale_fill_viridis_c(na.value = NA, 
                       limits = c(-1,1),
                       oob = scales::squish) +
  ggtitle("Change in suitability from 2015 to 2100 under SSP585")









