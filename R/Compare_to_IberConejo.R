library(terra)
library(ggplot2)
library(tidyterra)
library(GWmodel)

source("R/Rasterize_output_maps.R")

r_template <- rast("data/GIS_maps/Peninsula_500_template.tif")

hist <- csvToRaster("results/simulations/NC_historic_simulation/Rabbit_Population_distribution_2024_6_mean.csv", r_template)
hist <- hist/15

IC <- vect("data/original_data/IberConejo working model/ggJoin.shp")
IC <- rasterize(IC, r_template, field = "mPred_h")


vals <- c(hist, IC)  # stack them
vals_df <- as.data.frame(vals, na.rm = TRUE)
names(vals_df) <- c("simulated", "IberConejo")


# Cell by Cell comparison
cor(vals_df$simulated, vals_df$IberConejo)   # Pearson correlation
sqrt(mean((vals_df$simulated - vals_df$IberConejo)^2))  # RMSE



# With spatial context

# Aggregate by factor 100 → 10km resolution, much fewer cells
histA <- aggregate(hist, fact = 20, fun = "mean")
ICA <- aggregate(IC,      fact = 20, fun = "mean")


resids <- values(histA - ICA, na.rm = FALSE)

# Create a spatial weights matrix from raster cell neighborhoods
xy <- as.data.frame(histA, xy = TRUE, na.rm = FALSE)
coords <- xy[!is.na(resids), c("x","y")]

r_vals <- values(histA, na.rm = FALSE)[,1]
v_vals <- values(ICA,      na.rm = FALSE)[,1]
mask   <- !is.na(r_vals) & !is.na(v_vals)

# Convert to SpatialPointsDataFrame first
df <- data.frame(r = r_vals[mask], v = v_vals[mask])
spdf <- SpatialPointsDataFrame(coords, df)

bw <- bw.gwr(r ~ v, data = spdf, approach = "AIC", kernel = "bisquare", adaptive = TRUE)
gwr_res <- gwr.basic(r ~ v, data = spdf, bw = bw, kernel = "bisquare", adaptive = TRUE)

# Map the local R² 
r2_rast <- rasterize(vect(gwr_res$SDF), histA, field = "Local_R2")
plot(r2_rast, main = "Local R² (GWR)")




# --- Define a grid of subregions ---
# Create a coarse grid over the extent (e.g. 10x10 blocks)
ext_ip   <- ext(hist)
n_rows   <- 50
n_cols   <- 50

x_breaks <- seq(ext_ip$xmin, ext_ip$xmax, length.out = n_cols + 1)
y_breaks <- seq(ext_ip$ymin, ext_ip$ymax, length.out = n_rows + 1)

results <- list()

for (i in 1:n_cols) {
  for (j in 1:n_rows) {
    # Crop both rasters to the subregion
    sub_ext <- ext(x_breaks[i], x_breaks[i+1],
                   y_breaks[j], y_breaks[j+1])
    
    r_sub <- crop(hist, sub_ext)
    v_sub <- crop(IC,      sub_ext)
    
    r_vals <- values(r_sub, na.rm = FALSE)[,1]
    v_vals <- values(v_sub, na.rm = FALSE)[,1]
    mask   <- !is.na(r_vals) & !is.na(v_vals)
    
    # Skip tiles with too few valid cells
    if (sum(mask) < 30) next
    
    r_vals <- r_vals[mask]
    v_vals <- v_vals[mask]
    
    cx <- mean(x_breaks[i:(i+1)])
    cy <- mean(y_breaks[j:(j+1)])
    
    results[[length(results) + 1]] <- data.frame(
      x    = cx,
      y    = cy,
      cor  = cor(r_vals, v_vals, use = "complete.obs"),
      n    = sum(mask),
      rmse = sqrt(mean((r_vals - v_vals)^2))
    )
  }
}

results_df <- do.call(rbind, results)

# Map the correlation per tile
corr_vect <- rast(results_df[,c('x', 'y', 'cor')], type = "xyz", crs = crs(hist))
plot(corr_vect, "cor", main = "Correlation by subregion")






# Spatial Similarity Index
# --- Normalize both rasters to 0-1 first (important for SSIM) ---
normalize <- function(r) (r - global(r, "min", na.rm=TRUE)[[1]]) /
  (global(r, "max", na.rm=TRUE)[[1]] - 
     global(r, "min", na.rm=TRUE)[[1]])

r1 <- normalize(hist)
r2 <- normalize(IC)

# --- SSIM constants (standard values) ---
k1 <- 0.01; k2 <- 0.03
L  <- 1          # data range (1 after normalization)
C1 <- (k1 * L)^2
C2 <- (k2 * L)^2

# --- Local statistics via moving window ---
w <- 11  # window size in cells — increase for smoother, decrease for more local

mu1    <- focal(r1,    w = w, fun = "mean", na.rm = TRUE)
mu2    <- focal(r2,    w = w, fun = "mean", na.rm = TRUE)
mu1_sq <- mu1^2
mu2_sq <- mu2^2
mu12   <- mu1 * mu2

sig1_sq <- focal(r1^2, w = w, fun = "mean", na.rm = TRUE) - mu1_sq
sig2_sq <- focal(r2^2, w = w, fun = "mean", na.rm = TRUE) - mu2_sq
sig12   <- focal(r1 * r2, w = w, fun = "mean", na.rm = TRUE) - mu12

# --- SSIM per cell ---
ssim_rast <- ((2 * mu12 + C1) * (2 * sig12 + C2)) /
  ((mu1_sq + mu2_sq + C1) * (sig1_sq + sig2_sq + C2))

ggplot() + geom_spatraster(data = ssim_rast) +
  scale_fill_viridis_c(limits = c(0,1),
                       oob = scales::squish,
                       na.value = NA)
