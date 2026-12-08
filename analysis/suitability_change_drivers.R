# =============================================================================
# Which LUCAS land cover categories drive the change in habitat suitability?
# =============================================================================
# Elevation and s(x, y) do not change over time, so the change in the GAM's
# linear predictor (logit scale) is the sum of the changes in the PC smooths:
#   d_eta = sum_k [ f_k(PC_k,fut) - f_k(PC_k,hist) ]
# Each PC is linear in the standardised LUCAS fractions:
#   d_PC_k = sum_j rot[j,k] * d_x_j / scale_j
# Using the secant slope of each smooth (slope_k = d_f_k / d_PC_k) the change
# can be split exactly over the LUCAS categories:
#   contrib_j = d_x_j / scale_j * sum_k slope_k * rot[j,k]
#   sum_j contrib_j = d_eta
# The contributions are then rescaled from the logit to the suitability scale
# and multiplied by K_at_1, so they sum to the change in carrying capacity.
#
# LUCAS layers are put on the model grid exactly as in PCA_habitat_suitability.R
# (one bilinear projection onto the template). The check at the end of section 2
# compares the result with the saved suitability maps; with maps made by the
# current version of that script the two should agree (up to mgcv's discrete
# prediction). Maps made before the regridding fix contain a resampling artefact.
#
# The raster is processed in blocks of rows to keep memory use low.
# =============================================================================

library(tidyverse)
library(terra)
library(tidyterra)
library(mgcv)
library(rnaturalearth)
library(sf)
library(patchwork)

# --- Settings -----------------------------------------------------------------
scenario   <- "ssp245"
fut_year   <- 2100
K_at_1     <- 15     # carrying capacity at suitability 1 (as in PCA_habitat_suitability.R)
n_top      <- 5      # number of categories shown individually in the maps
min_change <- 0.05   # cells with |change in K| below this get no "main driver"
block_rows <- 100

OUT_DIR <- file.path("results/suitability_change_drivers", scenario)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

lucas_categores <- c("Tropical.broadleaf.evergreen.trees",
                     "Tropical.deciduous.trees",
                     "Temperate.broadleaf.evergreen.trees",
                     "Temperate.deciduous.trees",
                     "Evergreen.coniferous.trees",
                     "Deciduous.coniferous.trees",
                     "Coniferous.shrubs",
                     "Deciduous.shrubs",
                     "C3.grass",
                     "C4.grass",
                     "Tundra",
                     "Swamp",
                     "Non.irrigated.crops",
                     "Irrigated.crops",
                     "Urban",
                     "Bare")

pca_fit   <- readRDS("results/NC_suitability/veg_pca.rds")
gam_model <- readRDS("results/NC_suitability/gam_model.rds")

veg_cols <- rownames(pca_fit$rotation)
pc_terms <- grep("^PC[0-9]+$", names(gam_model$var.summary), value = TRUE)
rot      <- pca_fit$rotation[, pc_terms, drop = FALSE]
n_cat    <- length(veg_cols)

# Unrounded suitability predictions (0-1); also used as the model grid
suit_hist  <- rast("results/predicted_suitability/Rabbit_HabitatMap_historic.tif")
suit_fut   <- rast(paste0("results/predicted_suitability/", scenario, "/Rabbit_HabitatMap_", fut_year, ".tif"))
r_template <- rast(suit_hist)

# =============================================================================
# 1. LUCAS land cover on the model grid (same steps as PCA_habitat_suitability.R)
# =============================================================================
lonlat_box <- terra::ext(terra::project(terra::as.polygons(terra::ext(r_template), crs = terra::crs(r_template)),
                                        "EPSG:4326")) + 1

prepare_lucas <- function(r, filename) {
  names(r) <- lucas_categores
  terra::crop(r[[veg_cols]], lonlat_box) %>%
    terra::toMemory() %>%   # projecting straight from the .nc fails in some GDAL versions
    terra::project(r_template, method = "bilinear", filename = filename, overwrite = TRUE)
}

lucas_hist <- rast("data/original_data/LUC_historic_landcover/LUCAS_LUC_v1.1_historical_Europe_0.1deg_2010_2015.nc")
lucas_hist <- subset(lucas_hist, time(lucas_hist) == as.Date("2015-01-01"))
lucas_hist <- prepare_lucas(lucas_hist, file.path(tempdir(), "lucas_hist.tif"))

lucas_fut <- lapply(list.files("data/original_data/LUC_future_landcover/", pattern = scenario, full.names = T),
                    rast) %>%
  rast(.)
lucas_fut <- subset(lucas_fut, format(time(lucas_fut), "%Y") == as.character(fut_year))
lucas_fut <- prepare_lucas(lucas_fut, file.path(tempdir(), "lucas_fut.tif"))

# =============================================================================
# 2. Decomposition per block
# =============================================================================
# Only the PC smooths are returned; elevation, x and y are set to a constant
# because their terms are identical in both periods and cancel out.
pc_smooths <- function(pcs) {
  nd <- data.frame(pcs,
                   elevation = median(gam_model$model$elevation),
                   x = median(gam_model$model$x),
                   y = median(gam_model$model$y))
  predict(gam_model, newdata = nd, type = "terms",
          terms = paste0("s(", pc_terms, ")"), discrete = FALSE)
}

decompose_change <- function(x_hist, x_fut, s_hist) {
  pc_hist <- predict(pca_fit, newdata = x_hist)[, pc_terms, drop = FALSE]
  pc_fut  <- predict(pca_fit, newdata = x_fut)[,  pc_terms, drop = FALSE]
  d_pc    <- pc_fut - pc_hist
  d_f     <- pc_smooths(pc_fut) - pc_smooths(pc_hist)

  # Secant slope of each smooth; local derivative where the PC barely changes
  slope <- d_f / d_pc
  small <- abs(d_pc) < 1e-6
  rows  <- which(rowSums(small) > 0)
  if (length(rows) > 0) {
    h     <- 1e-3
    deriv <- (pc_smooths(pc_hist[rows, , drop = FALSE] + h) -
                pc_smooths(pc_hist[rows, , drop = FALSE] - h)) / (2 * h)
    slope_rows <- slope[rows, , drop = FALSE]
    slope_rows[small[rows, , drop = FALSE]] <- deriv[small[rows, , drop = FALSE]]
    slope[rows, ] <- slope_rows
  }

  d_x_std       <- sweep(x_fut - x_hist, 2, pca_fit$scale[veg_cols], "/")
  contrib_logit <- d_x_std * (slope %*% t(rot))
  d_eta         <- rowSums(contrib_logit)

  # Logit -> carrying capacity scale (proportional allocation of the change)
  eta_hist     <- qlogis(s_hist)
  suit_fut_hat <- plogis(eta_hist + d_eta)
  to_resp <- ifelse(abs(d_eta) > 1e-8, (suit_fut_hat - s_hist) / d_eta, dlogis(eta_hist))

  list(contrib    = contrib_logit * to_resp * K_at_1,
       contrib_pc = d_f * to_resp * K_at_1)
}

in_stack <- c(suit_hist, suit_fut, lucas_hist, lucas_fut)
i_hist   <- 2 + seq_len(n_cat)
i_fut    <- 2 + n_cat + seq_len(n_cat)

out_contrib <- rast(r_template, nlyrs = n_cat); names(out_contrib) <- veg_cols
out_dx      <- rast(r_template, nlyrs = n_cat); names(out_dx)      <- veg_cols
out_dK      <- rast(r_template, nlyrs = 2);     names(out_dK)      <- c("change_K", "main_driver")

f_contrib <- file.path(OUT_DIR, paste0("contribution_per_category_", fut_year, ".tif"))
f_dx      <- file.path(OUT_DIR, paste0("lucas_change_", fut_year, ".tif"))
f_dK      <- file.path(OUT_DIR, paste0("change_K_and_main_driver_", fut_year, ".tif"))

# Accumulators for the summaries
acc <- list(n = 0, d_x = 0, contrib = 0, gain = 0, loss = 0, abs = 0,
            pc = 0, pc_abs = 0)

readStart(in_stack)
writeStart(out_contrib, f_contrib, overwrite = TRUE)
writeStart(out_dx,      f_dx,      overwrite = TRUE)
writeStart(out_dK,      f_dK,      overwrite = TRUE)

n_row <- nrow(r_template)
for (start in seq(1, n_row, by = block_rows)) {
  nrows <- min(block_rows, n_row - start + 1)
  v     <- readValues(in_stack, row = start, nrows = nrows, mat = TRUE)
  ok    <- complete.cases(v)

  blk_contrib <- matrix(NA_real_, nrow(v), n_cat)
  blk_dx      <- matrix(NA_real_, nrow(v), n_cat)
  blk_dK      <- matrix(NA_real_, nrow(v), 2)

  if (any(ok)) {
    x_hist <- v[ok, i_hist, drop = FALSE]; colnames(x_hist) <- veg_cols
    x_fut  <- v[ok, i_fut,  drop = FALSE]; colnames(x_fut)  <- veg_cols
    d_x    <- x_fut - x_hist
    res    <- decompose_change(x_hist, x_fut, v[ok, 1])
    d_K    <- rowSums(res$contrib)

    dom <- max.col(abs(res$contrib), ties.method = "first")
    dom[abs(d_K) < min_change] <- NA

    blk_contrib[ok, ] <- res$contrib
    blk_dx[ok, ]      <- d_x
    blk_dK[ok, ]      <- cbind(d_K, dom)

    acc$n       <- acc$n + sum(ok)
    acc$d_x     <- acc$d_x + colSums(d_x)
    acc$contrib <- acc$contrib + colSums(res$contrib)
    acc$gain    <- acc$gain + colSums(pmax(res$contrib, 0))
    acc$loss    <- acc$loss + colSums(pmin(res$contrib, 0))
    acc$abs     <- acc$abs + colSums(abs(res$contrib))
    acc$pc      <- acc$pc + colSums(res$contrib_pc)
    acc$pc_abs  <- acc$pc_abs + colSums(abs(res$contrib_pc))
  }

  writeValues(out_contrib, blk_contrib, start, nrows)
  writeValues(out_dx,      blk_dx,      start, nrows)
  writeValues(out_dK,      blk_dK,      start, nrows)
}

readStop(in_stack)
out_contrib <- writeStop(out_contrib)
out_dx      <- writeStop(out_dx)
out_dK      <- writeStop(out_dK)

# Check: land cover driven change vs. the change in the saved predictions
check <- spatSample(c(out_dK[["change_K"]], (suit_fut - suit_hist) * K_at_1), 1e5,
                    method = "regular", na.rm = TRUE)
names(check) <- c("here", "saved")
cat(sprintf("Change in K, here vs saved maps: cor = %.3f, mean |diff| = %.3f, mean |saved change| = %.3f\n",
            cor(check$here, check$saved), mean(abs(check$here - check$saved)), mean(abs(check$saved))))

# =============================================================================
# 3. Summaries
# =============================================================================
summary_cat <- tibble(
  category          = veg_cols,
  mean_change_frac  = acc$d_x / acc$n,        # mean change in LUCAS fraction
  mean_contrib      = acc$contrib / acc$n,    # net effect on K per cell
  mean_contrib_gain = acc$gain / acc$n,
  mean_contrib_loss = acc$loss / acc$n,
  share_abs_change  = acc$abs / sum(acc$abs)
) %>%
  arrange(desc(share_abs_change))

summary_pc <- tibble(
  PC               = pc_terms,
  mean_contrib     = acc$pc / acc$n,
  share_abs_change = acc$pc_abs / sum(acc$pc_abs)
)

print(summary_cat, width = Inf)
print(summary_pc)
cat(sprintf("Mean change in K per cell: %.4f\n", sum(acc$contrib) / acc$n))

write.csv(summary_cat, file.path(OUT_DIR, paste0("category_contributions_", fut_year, ".csv")), row.names = FALSE)
write.csv(summary_pc,  file.path(OUT_DIR, paste0("pc_contributions_", fut_year, ".csv")), row.names = FALSE)

# =============================================================================
# 4. Figures
# =============================================================================
world <- ne_countries(scale = "medium", returnclass = "sf")
world_cropped <- world %>%
  st_transform(crs(r_template)) %>%
  st_crop(ext(r_template))

top_cats  <- summary_cat$category[seq_len(n_top)]
cat_label <- function(x) gsub("\\.", " ", x)

col_loss <- "#c8372d"
col_gain <- "#2a78d6"
col_mid  <- "#f0efec"

# Gains and losses per category
cat_levels <- rev(cat_label(summary_cat$category))

p_bar <- summary_cat %>%
  select(category, Gain = mean_contrib_gain, Loss = mean_contrib_loss) %>%
  pivot_longer(c(Gain, Loss), names_to = "direction", values_to = "contribution") %>%
  mutate(category = factor(cat_label(category), levels = cat_levels)) %>%
  ggplot(aes(x = contribution, y = category, fill = direction)) +
  geom_col(width = 0.7) +
  geom_point(data = summary_cat %>% mutate(category = factor(cat_label(category), levels = cat_levels)),
             aes(x = mean_contrib, y = category), inherit.aes = FALSE, size = 2) +
  geom_vline(xintercept = 0, colour = "grey40") +
  scale_fill_manual(values = c(Gain = col_gain, Loss = col_loss), name = NULL) +
  labs(x = "Mean contribution to change in K per cell (point = net)", y = NULL,
       title = paste0("Contribution of LUCAS categories to suitability change\n2015 to ", fut_year, " (", scenario, ")")) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.major.y = element_blank())

# Dominant driver per cell (category with largest |contribution|)
dom_levels <- c(cat_label(top_cats), "Other")
r_dom <- classify(out_dK[["main_driver"]],
                  cbind(seq_len(n_cat), ifelse(veg_cols %in% top_cats,
                                               match(veg_cols, top_cats), n_top + 1)))
levels(r_dom) <- data.frame(id = seq_along(dom_levels), driver = dom_levels)

p_change <- ggplot() +
  geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = out_dK[["change_K"]]) +
  scale_fill_gradient2(low = col_loss, mid = col_mid, high = col_gain, midpoint = 0,
                       limits = c(-1, 1), oob = scales::squish, na.value = NA,
                       name = "Change in K") +
  ggtitle("Change in suitability (K)") +
  theme_minimal(base_size = 10)

p_dom <- ggplot() +
  geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = r_dom) +
  scale_fill_manual(values = setNames(c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "grey55")[seq_along(dom_levels)],
                                      dom_levels),
                    na.value = NA, na.translate = FALSE, name = "Main driver") +
  ggtitle(paste0("Category with largest contribution (|change| >= ", min_change, ")")) +
  theme_minimal(base_size = 10)

# Contribution maps and land cover change maps for the top categories
p_contrib_maps <- ggplot() +
  geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = out_contrib[[top_cats]]) +
  facet_wrap(~lyr, ncol = 3, labeller = as_labeller(cat_label)) +
  scale_fill_gradient2(low = col_loss, mid = col_mid, high = col_gain, midpoint = 0,
                       limits = c(-1, 1), oob = scales::squish, na.value = NA,
                       name = "Contribution\nto change in K") +
  ggtitle(paste0("Contribution to suitability change, 2015 to ", fut_year, " (", scenario, ")")) +
  theme_minimal(base_size = 9)

dx_sample <- spatSample(out_dx[[top_cats]], 1e5, method = "regular", na.rm = TRUE)
dx_lim    <- max(abs(quantile(as.matrix(dx_sample), c(0.01, 0.99), na.rm = TRUE)))

p_dx_maps <- ggplot() +
  geom_sf(data = world_cropped, fill = "grey90", color = "grey30", linewidth = 0.3) +
  geom_spatraster(data = out_dx[[top_cats]]) +
  facet_wrap(~lyr, ncol = 3, labeller = as_labeller(cat_label)) +
  scale_fill_gradient2(low = "#a6611a", mid = col_mid, high = "#018571", midpoint = 0,
                       limits = c(-dx_lim, dx_lim), oob = scales::squish, na.value = NA,
                       name = "Change in\nLUCAS fraction") +
  ggtitle(paste0("Change in LUCAS land cover, 2015 to ", fut_year, " (", scenario, ")")) +
  theme_minimal(base_size = 9)

ggsave(p_bar, file = file.path(OUT_DIR, paste0("category_contributions_", fut_year, ".png")),
       dpi = 300, width = 7, height = 5, bg = "white")
ggsave(p_change + p_dom, file = file.path(OUT_DIR, paste0("main_driver_map_", fut_year, ".png")),
       dpi = 300, width = 11, height = 5, bg = "white")
ggsave(p_contrib_maps, file = file.path(OUT_DIR, paste0("contribution_maps_", fut_year, ".png")),
       dpi = 300, width = 10, height = 7, bg = "white")
ggsave(p_dx_maps, file = file.path(OUT_DIR, paste0("lucas_change_maps_", fut_year, ".png")),
       dpi = 300, width = 10, height = 7, bg = "white")
