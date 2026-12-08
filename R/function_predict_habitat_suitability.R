# Predict habitat suitability from PCA axis based on LUCAS vegetation categories and elevation using a GAM
#
# The linear predictor is split in two parts:
#   static = intercept + s(elevation) + s(x, y)   -> identical for every year
#   PC part = sum of s(PC1) ... s(PCn)             -> changes with land cover
# The static part is the expensive one (s(x, y) with k = 400). It is predicted
# once and cached in static_path; it is recomputed automatically when the GAM
# file is newer than the cache. Delete the cache if the elevation raster or the
# template change.
# Smooths are evaluated exactly with PredictMat. predict.bam() on a model fitted
# with discrete = TRUE also discretises the covariates when predicting, which
# left stripes in the maps of change in suitability.

# Value of one smooth term, evaluated in chunks to limit memory use
smooth_term <- function(model, label, data, chunk = 50000) {
  sm   <- model$smooth[[which(vapply(model$smooth, function(s) s$label, "") == label)]]
  beta <- coef(model)[sm$first.para:sm$last.para]
  out  <- numeric(nrow(data))
  for (i in seq(1, nrow(data), by = chunk)) {
    rows <- i:min(i + chunk - 1, nrow(data))
    out[rows] <- drop(mgcv::PredictMat(sm, data[rows, , drop = FALSE]) %*% beta)
  }
  out
}

predict_habitat_suitability <- function(
    veg_rast,
    elev_rast,
    template_raster,
    pca_path     = "veg_pca.rds",
    gam_path     = "gam_model.rds",
    output_path  = "predicted_habitat.tif",
    static_path  = "results/NC_suitability/gam_static_terms.tif",
    pca_var_threshold = PCA_VAR_THRESHOLD,
    pca_max_pcs       = PCA_MAX_PCS
) {
  
  cat("\n=== Prediction ===\n")
  
  # Load saved objects
  pca_obj  <- readRDS(pca_path)
  gam_obj  <- readRDS(gam_path)
  r_tmpl   <- template_raster
  
  # Determine how many PCs the GAM was trained on
  gam_pc_terms <- grep("^PC[0-9]+$", names(gam_obj$var.summary), value = TRUE)
  n_pc_gam     <- length(gam_pc_terms)
  cat(sprintf("  GAM expects %d PC(s): %s\n", n_pc_gam,
              paste(gam_pc_terms, collapse = ", ")))
  
  # Load rasters
  r_veg  <- veg_rast
  r_elev <- elev_rast
  
  # Project onto the template grid in a single step (only if not there already)
  if (!terra::compareGeom(r_veg,  r_tmpl, stopOnError = FALSE)) r_veg  <- terra::project(r_veg,  r_tmpl, method = "bilinear")
  if (!terra::compareGeom(r_elev, r_tmpl, stopOnError = FALSE)) r_elev <- terra::project(r_elev, r_tmpl, method = "bilinear")

  names(r_elev) <- "elevation"

  # Static part of the linear predictor (computed once, then read from cache)
  if (!file.exists(static_path) || file.mtime(static_path) < file.mtime(gam_path)) {
    cat("  Computing static terms (intercept + s(elevation) + s(x,y)) ...\n")
    if (gam_obj$nsdf != 1) stop("Static terms assume the GAM has an intercept as its only parametric term")

    xy_all <- terra::xyFromCell(r_tmpl, seq_len(terra::ncell(r_tmpl)))
    r_x <- terra::rast(r_tmpl); terra::values(r_x) <- xy_all[, 1]; names(r_x) <- "x"
    r_y <- terra::rast(r_tmpl); terra::values(r_y) <- xy_all[, 2]; names(r_y) <- "y"
    rm(xy_all)

    static_fun <- function(model, data, ...) {
      coef(model)[1] +
        smooth_term(model, "s(elevation)", data) +
        smooth_term(model, "s(x,y)", data)
    }
    r_static <- terra::predict(c(r_elev, r_x, r_y), gam_obj, fun = static_fun, na.rm = TRUE)
    names(r_static) <- "static_terms"
    dir.create(dirname(static_path), showWarnings = FALSE, recursive = TRUE)
    terra::writeRaster(r_static, static_path, overwrite = TRUE)
  }
  r_static <- terra::rast(static_path)
  
  # Apply the same veg_cols filter used during training
  current_veg_cols <- veg_cols  # captured from parent environment
  veg_names <- make.names(names(r_veg))
  names(r_veg) <- veg_names
  
  missing_cols <- setdiff(current_veg_cols, veg_names)
  if (length(missing_cols) > 0) {
    cat("  WARNING: Future vegetation raster is missing layers present during training:\n")
    cat("  ", paste(missing_cols, collapse = ", "), "\n")
    cat("  These will be treated as 0 (absent).\n")
    for (mc in missing_cols) {
      r_zero <- r_tmpl; terra::values(r_zero) <- 0; names(r_zero) <- mc
      r_veg <- c(r_veg, r_zero)
    }
  }
  r_veg <- r_veg[[current_veg_cols]]  # enforce column order
  
  # Project to PCA space
  veg_vals <- terra::values(r_veg)
  na_rows_f <- apply(is.na(veg_vals), 1, any)
  
  fpc_vals  <- matrix(NA_real_, nrow = nrow(veg_vals), ncol = n_pc_gam)
  if (any(!na_rows_f)) {
    fpc_vals[!na_rows_f, ] <- predict(pca_obj, newdata = veg_vals[!na_rows_f, ])[, seq_len(n_pc_gam)]
  }
  colnames(fpc_vals) <- gam_pc_terms

  # PC part of the linear predictor
  eta_pc <- rep(NA_real_, nrow(veg_vals))
  if (any(!na_rows_f)) {
    pc_df <- as.data.frame(fpc_vals[!na_rows_f, , drop = FALSE])
    eta_pc[!na_rows_f] <- rowSums(sapply(gam_pc_terms, function(p) {
      smooth_term(gam_obj, paste0("s(", p, ")"), pc_df)
    }))
  }

  # Extrapolation risk for future data
  full_pcs  <- fpc_vals[!na_rows_f, , drop = FALSE]
  mahal_all <- rep(NA_real_, nrow(veg_vals))
  if (nrow(full_pcs) > 0) {
    pc_cov   <- cov(as.matrix(df_train[, gam_pc_terms]))
    pc_cent  <- colMeans(as.matrix(df_train[, gam_pc_terms]))
    mahal_all[!na_rows_f] <- mahalanobis(full_pcs, center = pc_cent, cov = pc_cov)
  }
  
  r_mahal <- r_tmpl
  terra::values(r_mahal) <- mahal_all
  names(r_mahal) <- "mahalanobis_distance"
  
  # Predict: inverse link of static + PC part
  r_pred <- r_tmpl
  terra::values(r_pred) <- gam_obj$family$linkinv(terra::values(r_static)[, 1] + eta_pc)
  names(r_pred) <- "predicted_habitat_suitability"
  
  # Only keep the mainland iberia area's (spain/portugal)
  iberia <- rbind(gadm("ESP", level = 0, path = tempdir()),
                  gadm("PRT", level = 0, path = tempdir())) 
  iberia <- project(iberia, crs(template_raster))  
  
  r_pred  <- terra::mask(r_pred, iberia)
  r_mahal <- terra::mask(r_mahal, iberia)
  
  
  terra::writeRaster(r_pred,   output_path, overwrite = TRUE)
  terra::writeRaster(r_mahal,  sub("\\.tif", "_extrapolation_risk.tif", output_path), overwrite = TRUE)
  
  cat(sprintf("  Saved future prediction → %s\n", output_path))
  cat(sprintf("  Saved extrapolation risk → %s\n",
              sub("\\.tif", "_extrapolation_risk.tif", output_path)))
  
  return(list(predicted = r_pred,
              extrapolation_risk = r_mahal))
  # return(plot(r_pred))
}

