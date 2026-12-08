library(dplyr)
library(tidyr)
library(ggplot2)
library(terra)
library(tidyterra)
library(rnaturalearth)
library(sf)
library(patchwork)

source("R/function_compare_maps.R")
source("R/function_plot_densities.R")
source("R/write_model_binary.R")

hab_map <- rast("data/GIS_maps/Rabbit_HabitatMap_NCsuitability.asc")

world <- ne_countries(scale = "medium", returnclass = "sf")
world_cropped <- world %>%
  st_transform(crs(hab_map)) %>%
  st_crop(ext(hab_map))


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


## 3D cloud of tested dispersal parameter combinations, with the selected ones highlighted
library(scatterplot3d)   # install.packages("scatterplot3d") if needed

# all combinations tried = union of those evaluated against Doñana and IberLince
all_combos <- bind_rows(
  read.table("results/calibration_distances_Donana.txt")[, 1:3],
  read.table("results/calibration_distances_IL.txt")[, 1:3]
) %>%
  setNames(c("DensOpt", "lambda", "sigma")) %>%
  distinct()

sel_combos <- read.table("results/calibration_param_values_MS.txt",
                         col.names = c("DensOpt", "lambda", "sigma"))

combo_key <- function(d) paste(round(d$DensOpt), round(d$lambda, 3), round(d$sigma, 3))
all_combos$selected <- combo_key(all_combos) %in% combo_key(sel_combos)
all_combos <- all_combos %>% arrange(selected)   # draw selected points on top

png("results/calibration_parameter_cloud_3D.png", width = 6, height = 5.5, units = "in", res = 300)
scatterplot3d(all_combos$DensOpt, all_combos$lambda, all_combos$sigma,
              color = ifelse(all_combos$selected, "orange", "grey60"),
              pch = 16, cex.symbols = ifelse(all_combos$selected, 1.4, 1),
              type = "h", angle = 55, box = TRUE,
              xlab = "Dens_opt", ylab = "lambda", zlab = "sigma",
              main = "Tested dispersal parameter combinations")
legend("topleft", legend = c("Selected", "Not selected"),
       col = c("orange", "grey60"), pch = 16, bty = "n")
dev.off()


## 3D cloud of tested parameter combinations, coloured by Spearman correlation with observed KAI
dist_cols <- c("DensOpt", "lambda", "sigma", "se", "cor_pearson", "cor_spearman", "hits", "shots")
cor_D  <- read.table("results/calibration_distances_Donana.txt", col.names = dist_cols)
cor_IL <- read.table("results/calibration_distances_IL.txt", col.names = dist_cols)

plot_cor_cloud <- function(d, title, file) {
  pal <- hcl.colors(100, "viridis")
  d$selected <- combo_key(d) %in% combo_key(sel_combos)
  d <- d %>% arrange(cor_spearman)                        # highest correlations drawn on top
  rng <- range(d$cor_spearman, na.rm = TRUE)
  idx <- 1 + round(99 * (d$cor_spearman - rng[1]) / diff(rng))

  png(file, width = 6.5, height = 5.5, units = "in", res = 300)
  s3d <- scatterplot3d(d$DensOpt, d$lambda, d$sigma, color = pal[idx], pch = 16,
                       cex.symbols = 1.3, type = "h", angle = 55, mar = c(3, 3, 3, 6),
                       xlab = "Dens_opt", ylab = "lambda", zlab = "sigma", main = title)
  s3d$points3d(d$DensOpt[d$selected], d$lambda[d$selected], d$sigma[d$selected],
               pch = 1, cex = 1.9, lwd = 1.5, col = "black")

  # colour bar
  usr <- par("usr")
  x0 <- usr[2] + 0.03 * diff(usr[1:2]); x1 <- x0 + 0.04 * diff(usr[1:2])
  ys <- seq(usr[3] + 0.25 * diff(usr[3:4]), usr[4] - 0.25 * diff(usr[3:4]), length.out = 101)
  rect(x0, ys[-101], x1, ys[-1], col = pal, border = NA, xpd = NA)
  text(x1, ys[c(1, 51, 101)], sprintf("%.2f", rng[1] + c(0, 0.5, 1) * diff(rng)),
       pos = 4, cex = 0.8, xpd = NA)
  text((x0 + x1) / 2, ys[101], "Spearman r", pos = 3, cex = 0.8, xpd = NA)
  mtext("Black rings = selected parameter sets", side = 3, line = 0.3, cex = 0.8)
  dev.off()
}

plot_cor_cloud(cor_D,  "Doñana: correlation with observed KAI",
               "results/calibration_correlation_cloud_3D_Donana.png")
plot_cor_cloud(cor_IL, "IberLince: correlation with observed KAI",
               "results/calibration_correlation_cloud_3D_IL.png")


## Tables of the 15 best parameter sets per dataset, with the Spearman correlation for both datasets
# rows are matched on the parameter values, so each row shows the correlation of the
# same parameter set against Doñana and against IberLince
cor_both <- inner_join(
  cor_D  %>% select(DensOpt, lambda, sigma, cor_D  = cor_spearman),
  cor_IL %>% select(DensOpt, lambda, sigma, cor_IL = cor_spearman),
  by = c("DensOpt", "lambda", "sigma")
)

top15_table <- function(rank_by) {
  cor_both %>%
    arrange(desc(.data[[rank_by]])) %>%
    slice_head(n = 15) %>%
    mutate(across(c(cor_D, cor_IL), ~ round(.x, 3))) %>%
    rename(Densopt = DensOpt, Lambda = lambda, Sigma = sigma,
           `Correlation-Doñana` = cor_D, `Correlation-IberLince` = cor_IL)
}

top15_D  <- top15_table("cor_D")
top15_IL <- top15_table("cor_IL")

write.csv(top15_D,  "results/calibration_top15_Donana.csv",    row.names = FALSE, fileEncoding = "UTF-8")
write.csv(top15_IL, "results/calibration_top15_IberLince.csv", row.names = FALSE, fileEncoding = "UTF-8")


# hist population sizes  ----------------------------------------------------------------------------------------

hist_plot <- plot_two_maps(left_file = "results/simulations/NC_historic_simulation/Rabbit_Population_distribution_2024_6_mean.csv", 
                           right_file = "results/simulations/NC_historic_simulation/Rabbit_Population_distribution_2024_6_std.csv", 
                           left_title = "Mean density", right_title = "Standard deviation", 
                           template_rast = hab_map, save_plot = T, file_name = "Population_densities_Historical_2025.png")

hist_plot$plot


# compare historical simulation with IberConejo predictions - independent validation ----------------------------------------------------------------------------------------
iberconejo <- vect("data/original_data/IberConejo working model/predicciones_mediana_CI_holdout80_siete_modelos.gpkg")
iberconejo <- project(iberconejo, crs(hab_map))

ic_col <- "pred_med_HY_DS"

plot_ic_map <- function(vec, col, limits, name = col, option = "viridis", direction = 1) {
  ggplot(vec) +
    geom_spatvector(aes(fill = .data[[col]]), colour = NA) +   # colour = NA: no cell borders
    scale_fill_viridis_c(option = option, direction = direction,
                         limits = limits, oob = scales::squish,
                         name = name, na.value = "grey90") +
    theme_minimal() +
    theme(legend.position = "bottom")
}

# usage
plot_ic_map(iberconejo, ic_col, limits = c(0, 200), name = "IberConejo density")


hist_mean <- csvToRaster("results/simulations/NC_historic_simulation/Rabbit_Population_distribution_2024_6_mean.csv", hab_map)

# 1. Make the maps comparable ------------------------------------------------------------------------
# IberConejo prediction used: 
# hunting yields (HY), latrine data (LET), and distance sampling data (DS).
# Models were calibrated on 80% of data, and remaining 20% was used to evaluate predictive performance, across several metrics.
# Overall, the DS_HY and DS_HY_LET models performed well, combining good predictive ability with relatively low uncertainty.
# Here I'm checking against the preferred, more parsimonious model: DS_HY 


# Common grid = the IberConejo 2x2 km cells. The simulation (25 ha cells) is aggregated to these cells
# (mean of all 25 ha cells inside each polygon), so that every IberConejo cell is compared once.
# Cells with no data in either map are excluded from both.
cmp <- data.frame(id   = iberconejo$id_municipio_2x2,
                  ibc  = iberconejo[[ic_col]][, 1],
                  sim  = terra::extract(hist_mean, iberconejo, fun = "mean", na.rm = TRUE)[, 2])
cmp <- cmp[complete.cases(cmp) & is.finite(cmp$ibc) & is.finite(cmp$sim), ]
cat("\nCells compared (no-data excluded from both maps):", nrow(cmp), "\n")

# Standardise each map separately (z-scores) -> puts both maps on the same scale for the difference maps
# (the correlations below are computed on the raw densities)
cmp$z_sim <- as.numeric(scale(cmp$sim))
cmp$z_ibc <- as.numeric(scale(cmp$ibc))

# Cell centroids (used for spatial blocks) and a 2 km raster of the compared cells (used for the maps)
cent <- centroids(iberconejo[match(cmp$id, iberconejo$id_municipio_2x2), ])
cmp[, c("x", "y")] <- crds(cent)

r2km <- rast(ext(iberconejo), resolution = 2000, crs = crs(iberconejo))


# Similarity on the standardised values ---------------------------------------------------------------
# Correlations are computed on the raw densities: Pearson and Spearman are invariant to z-scoring,
# so this gives identical values to using the z-scores. The z-scores are only needed for the difference maps.
r_pearson  <- cor(cmp$sim, cmp$ibc, method = "pearson")
r_spearman <- cor(cmp$sim, cmp$ibc, method = "spearman")
r_logpears <- cor(log1p(cmp$sim), log1p(cmp$ibc))   # Pearson on log scale, second robustness check

# Spatial block bootstrap CI: resample whole blocks (default 50 x 50 km) with replacement so that the
# autocorrelation within blocks is kept.
block_size <- 50000
set.seed(1)
cmp$block <- paste(floor(cmp$x / block_size), floor(cmp$y / block_size))
blocks <- split(seq_len(nrow(cmp)), cmp$block)
n_boot <- 1000

boot_r <- t(replicate(n_boot, {
  idx <- unlist(blocks[sample(length(blocks), replace = TRUE)], use.names = FALSE)
  c(pearson  = cor(cmp$sim[idx], cmp$ibc[idx]),
    spearman = cor(cmp$sim[idx], cmp$ibc[idx], method = "spearman"),
    log1p    = cor(log1p(cmp$sim[idx]), log1p(cmp$ibc[idx])))
}))
boot_ci <- apply(boot_r, 2, quantile, probs = c(0.025, 0.975))

similarity <- data.frame(
  metric = c("Pearson", "Spearman", "Pearson (log1p)"),
  r      = round(c(r_pearson, r_spearman, r_logpears), 3),
  block_boot_L95 = round(boot_ci[1, c("pearson", "spearman", "log1p")], 3),
  block_boot_U95 = round(boot_ci[2, c("pearson", "spearman", "log1p")], 3)
)
cat("\n--- Similarity between simulated density and IberConejo (", nrow(cmp), " cells, ",
    length(blocks), " blocks of ", block_size / 1000, " km) ---\n", sep = "")
print(similarity, row.names = FALSE)


# 2. Quantify the differences -------------------------------------------------------------------------
# Residual d_i = z_sim - z_ibc (positive = simulation relatively higher than IberConejo);
# |d_i| = local disagreement.
cmp$d     <- cmp$z_sim - cmp$z_ibc
cmp$abs_d <- abs(cmp$d)

cent$d     <- cmp$d
cent$abs_d <- cmp$abs_d
d_r     <- rasterize(cent, r2km, field = "d")
abs_d_r <- rasterize(cent, r2km, field = "abs_d")

# Maps: signed residual and absolute disagreement
resid_plot <- ggplot() +
  geom_spatraster(data = d_r) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0,
                       limits = c(-3, 3), oob = scales::squish, na.value = NA,
                       name = "z(sim) - z(IberConejo)") +
  theme_minimal() + theme(legend.position = "bottom") +
  ggtitle("A: Standardised difference")

absd_plot <- ggplot() +
  geom_spatraster(data = abs_d_r) +
  scale_fill_viridis_c(option = "magma", limits = c(0, 3), oob = scales::squish, na.value = NA,
                       name = "|d|") +
  theme_minimal() + theme(legend.position = "bottom") +
  ggtitle("B: Absolute disagreement")


scatter_plot <- ggplot(cmp, aes(z_ibc, z_sim)) +
  geom_hex(bins = 80) +
  scale_fill_viridis_c(trans = "log10", name = "Cells") +
  geom_abline(slope = 1, intercept = 0, colour = "red", linetype = 2) +        # 1:1 line
  coord_cartesian(xlim = c(-1, 6), ylim = c(-2, 6)) +
  theme_minimal() +
  labs(x = "IberConejo (z-score)", y = "Simulation (z-score)",
       title = paste0("C: r = ", round(r_pearson, 2), ", Spearman = ", round(r_spearman, 2)),
       subtitle = "Dashed red = 1:1 line")

validation_plot <- resid_plot + absd_plot + scatter_plot
validation_plot
ggsave("results/Validation_IberConejo_comparison.png", validation_plot, width = 12, height = 4.5, dpi = 300)
write.csv(similarity, "results/Validation_IberConejo_similarity.csv", row.names = FALSE)
write.csv(cmp[, c("id", "sim", "ibc", "z_sim", "z_ibc", "d", "abs_d")],
          "results/Validation_IberConejo_cell_residuals.csv", row.names = FALSE)




# Population densities ----------------------------------------------------------------------------------------

# Baseline
plot_two_maps(left_file = "results/simulations/NC_simulation_Baseline/Rabbit_Population_distribution_2025_6_mean.csv", 
              right_file = "results/simulations/NC_simulation_Baseline/Rabbit_Population_distribution_2100_6_mean.csv", 
              left_title = "Year 2025", right_title = "Year 2100", 
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_Baseline_2025&2100.png")

plot_two_maps(left_file = "results/simulations/NC_simulation_Baseline/Rabbit_Population_distribution_2025_6_std.csv", 
              right_file = "results/simulations/NC_simulation_Baseline/Rabbit_Population_distribution_2100_6_std.csv", 
              left_title = "Year 2025", right_title = "Year 2100", guide_max = 4,
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_Baseline_2025&2100_standard_deviation.png")
# Climate
plot_two_maps(left_file = "results/simulations/NC_simulation_Climate/Rabbit_Population_distribution_2025_6_mean.csv", 
              right_file = "results/simulations/NC_simulation_Climate/Rabbit_Population_distribution_2100_6_mean.csv", 
              left_title = "Year 2025", right_title = "Year 2100", 
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_Climate_2025&2100.png")

plot_two_maps(left_file = "results/simulations/NC_simulation_Climate/Rabbit_Population_distribution_2025_6_std.csv", 
              right_file = "results/simulations/NC_simulation_Climate/Rabbit_Population_distribution_2100_6_std.csv", 
              left_title = "Year 2025", right_title = "Year 2100", guide_max = 4, 
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_Climate_2025&2100_standard_deviation.png")

# Land Cover
plot_two_maps(left_file = "results/simulations/NC_simulation_Landcover/Rabbit_Population_distribution_2025_6_mean.csv", 
              right_file = "results/simulations/NC_simulation_Landcover/Rabbit_Population_distribution_2100_6_mean.csv", 
              left_title = "Year 2025", right_title = "Year 2100", 
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_LandCover_2025&2100.png")

plot_two_maps(left_file = "results/simulations/NC_simulation_Landcover/Rabbit_Population_distribution_2025_6_std.csv", 
              right_file = "results/simulations/NC_simulation_Landcover/Rabbit_Population_distribution_2100_6_std.csv", 
              left_title = "Year 2025", right_title = "Year 2100", guide_max = 4,
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_LandCover_2025&2100_standard_deviation.png")

# Future (ssp245)
plot_two_maps(left_file = "results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2025_6_mean.csv", 
              right_file = "results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2100_6_mean.csv", 
              left_title = "A: Year 2025", right_title = "B: Year 2100", 
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_ssp245_2025&2100.png")

plot_two_maps(left_file = "results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2025_6_std.csv", 
              right_file = "results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2100_6_std.csv", 
              left_title = "Year 2025", right_title = "Year 2100", guide_max = 4,
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_ssp245_2025&2100_standard_deviation.png")


# Population density comparison between Baseline and Future
plot_two_maps(left_file = "results/simulations/NC_simulation_Baseline/Rabbit_Population_distribution_2100_6_mean.csv", 
              right_file = "results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2100_6_mean.csv", 
              left_title = "A: Baseline scenario", right_title = "B: Future scenario", 
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_Baseline_ssp245_2100.png")

plot_two_maps(left_file = "results/simulations/NC_simulation_Baseline/Rabbit_Population_distribution_2100_6_std.csv", 
              right_file = "results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2100_6_std.csv", 
              left_title = "A: Baseline scenario", right_title = "B: Future scenario", guide_max = 4,
              template_rast = hab_map, save_plot = T, file_name = "Population_densities_Baseline_ssp245_2100_standard_deviation.png")


# Figure 1: Future density AND change from 2025

DC <- (ggplot() +
         geom_sf(data = world_cropped, fill = "grey40", color = "grey30", linewidth = 0.3) +
         geom_spatraster(data = csvToRaster("results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)) +
         scale_fill_gradientn(colours = c("transparent", "lightgreen", "darkgreen"),
                              values = c(0, 1/16, 1),
                              limits = c(0, 16),
                              oob = scales::oob_squish,
                              na.value = NA,
                              name = "Rabbit/ha") +
         theme_minimal() +
         labs(title = "A: Population density in 2100") +
         theme(legend.position = "bottom")) +
  plot_compare_map("NC_simulation_ssp245", 2025, 
                   "NC_simulation_ssp245", 2100, 
                   "B: Population density changes \n   from 2025 to 2100", hab_map)

ggsave(DC, file = "results/Population_density_N_change_SSP245.png", width = 9, height = 4, dpi = 300)


# Scenario comparisons ----------------------------------------------------------------------------------------

S2 <- plot_compare_map("NC_simulation_ssp245",2025, "NC_simulation_ssp245", 2100, "A: Moderate", hab_map)
S5 <- plot_compare_map("NC_simulation_ssp585", 2025, "NC_simulation_ssp585", 2100, "B: Severe", hab_map)

future_comparisons <- S2 + S5 + plot_layout(guides = "collect") & theme(legend.position = "bottom") 

ggsave(future_comparisons, file = "results/Population_trends_SSP245_SSP585.png", width = 9, height = 4, dpi = 300)

ggsave(S2 + theme(legend.position = "bottom") + ggtitle("Rabbit Population Trends under SSP245", subtitle =  "from 2025 to 2100 "), 
       file = "results/Population_trends_ssp245.png", width = 5, height = 4, dpi = 300)


# Figure 2
A <- plot_compare_map("NC_simulation_Baseline",2100, "NC_simulation_Climate", 2100, "A: Climate", hab_map) & theme(legend.position = "none")
B <- plot_compare_map("NC_simulation_Baseline",2100, "NC_simulation_Landcover", 2100, "B: Land Cover", hab_map) & theme(legend.position = "none") 
C <- plot_compare_map("NC_simulation_Baseline",2100, "NC_simulation_ssp245", 2100, "C: Future", hab_map) 

ggsave(A + B, file = "results/Landcover_VS_Climate_upper.png", width = 9, height = 3.5, dpi = 300 )
ggsave(C, file = "results/Landcover_VS_Climate_lower.png", width = 9, height = 4, dpi = 300 )


# Driver specific changes driving increase/decrease ----------------------------------------------------------------------------

mean_B <-  csvToRaster("results/simulations/NC_simulation_Baseline/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)
lower_B <- csvToRaster("results/simulations/NC_simulation_Baseline/Rabbit_Population_distribution_2100_6_lower_ci.csv", hab_map)
upper_B <- csvToRaster("results/simulations/NC_simulation_Baseline/Rabbit_Population_distribution_2100_6_upper_ci.csv", hab_map)

mean_S24 <- csvToRaster("results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)
lower_S24 <- csvToRaster("results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2100_6_lower_ci.csv", hab_map)
upper_S24 <- csvToRaster("results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2100_6_upper_ci.csv", hab_map)

mean_S2425 <- csvToRaster("results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2025_6_mean.csv", hab_map)
lower_S2425 <- csvToRaster("results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2025_6_lower_ci.csv", hab_map)
upper_S2425 <- csvToRaster("results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2025_6_upper_ci.csv", hab_map)

mean_C <-  csvToRaster("results/simulations/NC_simulation_Climate/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)
lower_C <- csvToRaster("results/simulations/NC_simulation_Climate/Rabbit_Population_distribution_2100_6_lower_ci.csv", hab_map)
upper_C <- csvToRaster("results/simulations/NC_simulation_Climate/Rabbit_Population_distribution_2100_6_upper_ci.csv", hab_map)

mean_L <-  csvToRaster("results/simulations/NC_simulation_Landcover/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)
lower_L <- csvToRaster("results/simulations/NC_simulation_Landcover/Rabbit_Population_distribution_2100_6_lower_ci.csv", hab_map)
upper_L <- csvToRaster("results/simulations/NC_simulation_Landcover/Rabbit_Population_distribution_2100_6_upper_ci.csv", hab_map)

# Create significance layers
increase_95 <- lower_S24 > upper_B
decrease_95 <- upper_S24 < lower_B

sig_mask <- ifel(increase_95, T, ifel(decrease_95, T, NA))

# Create significance layers across time
increase_time <- lower_S24 > upper_S2425
decrease_time <- upper_S24 < lower_S2425

sig_time <- ifel(increase_time, T, ifel(decrease_time, T, NA))


sig_clim <- ifel(lower_C > upper_B, T, ifel(upper_C < lower_B, T, NA))
sig_land <- ifel(lower_L > upper_B, T, ifel(upper_L < lower_B, T, NA))
sig_driv <- sig_clim | sig_land  # where is a significan difference caused by one of the drivers
sig_diff <- sig_mask != sig_driv # anywhere where future is significant but the driver isn't? or visa versa

sig_all <- sig_mask | sig_clim | sig_land # Any cell that has a significant difference across the 3 scenarios

plot(ifel(sig_driv & is.na(sig_mask), 1, 
          ifel(is.na(sig_driv) & sig_mask, 2, 
               ifel(sig_all, 3, NA))))

nrow(as.data.frame(ifel(sig_driv & is.na(sig_mask), 1, ifel(is.na(sig_driv) & sig_mask, 2, NA)), na.rm = T))


## ----------------


global(increase_95, fun = "sum", na.rm = T)
global(decrease_95, fun = "sum", na.rm = T)

Dbase <- csvToRaster("results/simulations/NC_simulation_Baseline/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)
Dclim <- csvToRaster("results/simulations/NC_simulation_Climate/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)
Dland <- csvToRaster("results/simulations/NC_simulation_Landcover/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)
Dfut <- csvToRaster("results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2100_6_mean.csv", hab_map)
DF25 <- csvToRaster("results/simulations/NC_simulation_ssp245/Rabbit_Population_distribution_2025_6_mean.csv", hab_map)

delta_c <- Dclim - Dbase
delta_l <- Dland - Dbase
delta_i <- Dfut - Dclim - Dland + Dbase
delta_f <- Dfut - Dbase
delta_t <- Dfut - DF25

# how many increases vs decreases are there?
a <- values(ifel(mask(delta_c, sig_clim) > 0, 1, ifel(mask(delta_c, sig_clim) < 0, -1, NA)))
cat('\nClimate driven increases: ', length(which(a == 1))/length(which(!is.na(a))) * 100, '%\n')
cat('\nClimate driven decreases: ', length(which(a == -1))/length(which(!is.na(a))) * 100, '%\n')

b <- values(ifel(mask(delta_l, sig_land) > 0, 1, ifel(mask(delta_l, sig_land) < 0, -1, NA)))
cat('\nLand Cover driven increases: ', length(which(b == 1))/length(which(!is.na(b))) * 100, '%\n')
cat('\nLand Cover driven decreases: ', length(which(b == -1))/length(which(!is.na(b))) * 100, '%\n')

c <- values(ifel(mask(delta_f, sig_mask) > 0, 1, ifel(mask(delta_f, sig_mask) < 0, -1, NA)))
cat('\nFuture increases (compared to Baseline): ', length(which(c == 1))/length(which(!is.na(c))) * 100, '%\n')
cat('\nFuture decreases (compared to Baseline): ', length(which(c == -1))/length(which(!is.na(c))) * 100, '%\n')

d <- values(ifel(mask(delta_t, sig_time) > 0, 1, ifel(mask(delta_t, sig_time) < 0, -1, NA)))
cat('\nFuture increases (compared to 2025): ', length(which(d == 1))/length(which(!is.na(d))) * 100, '%\n')
cat('\nFuture decreases (compared to 2025): ', length(which(d == -1))/length(which(!is.na(d))) * 100, '%\n')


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
future_class <- classify_change(mean_S24, lower_S24, upper_S24, mean_B, lower_B, upper_B)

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
write.csv(table_all, "clipboard", row.names = FALSE, quote = FALSE)

no_change = table_all$Freq[which(table_all$Climate == "No change" &
                                   table_all$Landcover == "No change" &
                                   table_all$Future == "No change")]

table_sig <- table_all[- which(table_all$Climate == "No change" &
                                 table_all$Landcover == "No change" &
                                 table_all$Future == "No change"),]
table_sig$Percent <- 
  round(table_sig$Freq / sum(table_sig$Freq) * 100, 3)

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

# breeding months
BM_files245 <- list.files("data/model_input/peninsula_CESM1-BGC_rcp45/", pattern = "^breeding_months_[0-9]{4}\\.bin$", full.names = T)
BM_filesHist <- list.files("data/model_input/climate_peninsula_historic/", pattern = "^breeding_months_[0-9]{4}\\.bin$", full.names = T)

file_year <- function(f) as.integer(sub("^.*_(\\d{4})\\.bin$", "\\1", basename(f)))

# number of breeding months per cell (rows, in raster cell order) and year (columns)
BMhistoric <- sapply(BM_filesHist[file_year(BM_filesHist) %in% 2015:2024], summarise_model_bin, fun = sum)
BMfuture <- sapply(BM_files245[file_year(BM_files245) %in% 2091:2100], summarise_model_bin, fun = sum)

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
breed_sd_comparison <- breedhistsd + breedfutsd + plot_layout(guides = "collect") + plot_annotation(title = "Standard deviation in number of breeding months")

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
DM_files245 <- list.files("data/model_input/peninsula_CESM1-BGC_rcp45/", pattern = "^consecutive_dry_months_[0-9]{4}\\.bin$", full.names = T)
DM_filesHist <- list.files("data/model_input/climate_peninsula_historic/", pattern = "^consecutive_dry_months_[0-9]{4}\\.bin$", full.names = T)

# maximum number of consecutive dry months per cell (rows) and year (columns)
DMhistoric <- sapply(DM_filesHist[file_year(DM_filesHist) %in% 2015:2024], summarise_model_bin, fun = max)
DMfuture <- sapply(DM_files245[file_year(DM_files245) %in% 2091:2100], summarise_model_bin, fun = max)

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
ssp245_2100 <- rast("data/GIS_maps/suitability/ssp245/Rabbit_HabitatMap_2100.asc")

across_time_245 <- ssp245_2100 - hist_suit


ggplot() +
  # geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = mask(across_time_245, world_cropped)) +
  scale_fill_gradientn(colours  = RColorBrewer::brewer.pal(11, "RdYlBu"),
                       values   = scales::rescale(c(-1, 0, 0, 1)),
                       limits   = c(-1, 1),
                       oob      = scales::squish,
                       na.value = "transparent",
                       name     = "Change in\nsuitability") +
  theme_minimal() +
  ggtitle("Change in suitability from 2015 to 2100 under ssp245") +
  theme(legend.position = "bottom",
        legend.key = element_rect(colour = "grey80", linewidth = 0.5))











# =====================================================================================================
# NUMBERS FOR THE RESULTS SECTION -----------------------------------------------------------------------
# Every number, percentage and table quoted in the results text is (re)calculated here.
# Requires the objects created above: mean_*/lower_*/upper_* rasters, delta_* rasters, classify_change(),
# clim_class, land_class, future_class, table_all, table_sig and no_change.
# Significance = non-overlapping 95% CI of the simulated densities.
# =====================================================================================================

cell_area_ha <- 25   # each cell is 25 ha

total_cells <- sum(table_all$Freq)   # all non-NA cells in the peninsula (text: 2,355,429)
cat("\nTotal number of cells:", format(total_cells, big.mark = ","), "\n")


# 1. Future scenario: change from 2025 to 2100 ----------------------------------------------------------
# (Fig. 2B / Fig. S5) -> "Of these changes, X% are decreases"
time_class <- classify_change(mean_S24, lower_S24, upper_S24,        # Future 2100
                              mean_S2425, lower_S2425, upper_S2425)  # Future 2025
time_vals <- values(time_class)[, 1]
time_vals <- time_vals[!is.na(time_vals)]

time_n_change   <- sum(time_vals != 0)
time_n_decrease <- sum(time_vals == -1)
time_n_increase <- sum(time_vals == 1)

time_summary <- data.frame(
  comparison          = "Future 2100 vs Future 2025",
  cells_with_change   = time_n_change,
  pct_of_all_cells    = round(time_n_change / total_cells * 100, 2),
  n_decrease          = time_n_decrease,
  pct_decrease        = round(time_n_decrease / total_cells * 100, 2),   # text: 73.46%
  n_increase          = time_n_increase,
  pct_increase        = round(time_n_increase / total_cells * 100, 2)
)
cat("\n--- Future 2025 -> 2100 ---\n")
print(time_summary, row.names = FALSE)


# 2. Table 2: change in 2100 relative to the Baseline, per scenario ------------------------------------
summarise_scenario <- function(class_raster, label) {
  x <- values(class_raster)[, 1]
  x <- x[!is.na(x)]
  n_change <- sum(x != 0)
  n_up     <- sum(x == 1)
  n_down   <- sum(x == -1)
  data.frame(
    Scenario            = label,
    Cells_with_change_N = n_change,
    Area_with_change_Mha = round(n_change * cell_area_ha / 1e6, 1),  # text: 10.4 (climate), 18.6 (land cover)
    Pct_of_all_cells    = round(n_change / total_cells * 100, 2),
    Higher_N            = n_up,
    Higher_pct          = round(n_up / total_cells * 100, 2),
    Lower_N             = n_down,
    Lower_pct           = round(n_down / total_cells * 100, 2)
  )
}

table2 <- bind_rows(
  summarise_scenario(clim_class,   "Climate"),
  summarise_scenario(land_class,   "Land Cover"),
  summarise_scenario(future_class, "Future")
)
cat("\n--- Table 2 ---\n")
print(table2, row.names = FALSE)

# Ratio of area affected by land cover vs climate
cat("\nArea affected by land cover / area affected by climate:",
    round(table2$Cells_with_change_N[2] / table2$Cells_with_change_N[1], 2), "\n")


# 3. Cell-by-cell comparison across the three scenarios ------------------------------------------------
n_no_change   <- no_change                      # all three scenarios overlap with Baseline
n_any_change  <- total_cells - n_no_change      # at least one scenario differs from Baseline

overview <- data.frame(
  category = c("No significant change in any scenario",
               "Significant change in at least one scenario"),
  N        = c(n_no_change, n_any_change),
  Percent  = round(c(n_no_change, n_any_change) / total_cells * 100, 2)
)
cat("\n--- Cell-by-cell comparison with Baseline ---\n")
print(overview, row.names = FALSE)

# Table S4: all combinations over the whole peninsula (incl. 'no change' everywhere)
table_S4 <- table_all
# Table S5: all combinations, only cells with at least one significant change
table_S5 <- table_sig


# 4. Table 3: compensation and amplification ------------------------------------------------------------
# Percentages are % of cells with at least one significant change (denominator = n_any_change)
# Compensation: Climate and/or Land Cover differ from Baseline, Future does not
# Amplification: neither Climate nor Land Cover differ from Baseline, Future does
is_comp <- table_S5$Future == "No change"
is_amp  <- table_S5$Climate == "No change" & table_S5$Landcover == "No change" &
  table_S5$Future != "No change"

fmt_rows <- function(df) {
  df <- df[order(-df$Freq), ]
  data.frame(Type = "", Climate = as.character(df$Climate), Landcover = as.character(df$Landcover),
             Future = as.character(df$Future), Freq = df$Freq, Percent = round(df$Percent, 3))
}

comp_rows <- table_S5[is_comp, ]
amp_rows  <- table_S5[is_amp, ]

table3 <- bind_rows(
  data.frame(Type = "Compensation", Climate = "", Landcover = "", Future = "",
             Freq = sum(comp_rows$Freq), Percent = round(sum(comp_rows$Freq) / n_any_change * 100, 3)),  # text: 41.53%
  fmt_rows(comp_rows),
  data.frame(Type = "Amplification", Climate = "", Landcover = "", Future = "",
             Freq = sum(amp_rows$Freq), Percent = round(sum(amp_rows$Freq) / n_any_change * 100, 3)),    # text: 24.67%
  fmt_rows(amp_rows)
)
cat("\n--- Table 3 ---\n")
print(table3, row.names = FALSE)

# Cells with a significant change that are neither compensation nor amplification
n_other <- n_any_change - sum(comp_rows$Freq) - sum(amp_rows$Freq)
cat("\nOther significant cells (neither compensation nor amplification):",
    format(n_other, big.mark = ","), "=", round(n_other / n_any_change * 100, 2), "%\n")


# 5. Save all tables ------------------------------------------------------------------------------------
write.csv(time_summary, "results/numbers_future_2025_vs_2100.csv", row.names = FALSE)
write.csv(table2,       "results/Table2_change_vs_baseline.csv",   row.names = FALSE)
write.csv(overview,     "results/numbers_cell_by_cell_overview.csv", row.names = FALSE)
write.csv(table3,       "results/Table3_compensation_amplification.csv", row.names = FALSE)
write.csv(table_S4,     "results/TableS4_all_combinations.csv",    row.names = FALSE)
write.csv(table_S5,     "results/TableS5_significant_combinations.csv", row.names = FALSE)

write.table(table3, "clipboard", sep="\t", quote = F, 
            row.names = F, col.names = F)
