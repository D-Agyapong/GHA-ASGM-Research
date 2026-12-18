
# Logistic regression on land-cover change 

# Load required packages (install if needed)

library(spdep)
library(terra)
library(sf)
library(dplyr)
library(broom)
library(knitr)
library(pROC)
library(car)
library(gstat)
library(tidyr)
library(ggplot2)


# Directory to classified land-cover rasters (images)
setwd("file-directory_path/")
lc_dir      <- "foldername"   # folder with  rasters
lc_year1    <- file.path(lc_dir, "image.tif")
lc_year2    <- file.path(lc_dir, "image.tif")
lc_year3    <- file.path(lc_dir, "image.tif")


# Independent rasters for model training (corresponding to years 1–2)
indep_dir        <- "independent_variables"

# Independent rasters for validation (corresponding to years 2–3)
val_indep_dir    <- "validation-independent"

# Output shapefile for stratified sample
sample_shp_out   <- "stratified_sample.shp"

# Sampling and classification settings
# sample size per class (0/1) for training
n_per_class      <- 2000

set.seed(123)   

## LOAD LAND-COVER RASTERS AND BUILD CHANGE MAPS
lc1 <- rast(lc_year1)
lc2 <- rast(lc_year2)
lc3 <- rast(lc_year3)

# Check extent, resolution and CRS for all input data
stopifnot(compareGeom(lc1, lc2, stopOnError = FALSE))
stopifnot(compareGeom(lc2, lc3, stopOnError = FALSE))


# Change raster between year 1 and 2:
# pixels that changed from "not 2" to "2"
# i.e. lc1 != 2 AND lc2 == 2  ->  1, else 0 (so 1 means pixels recently converted to mining)

chg_1_2 <- ifel(lc1 != 2 & lc2 == 2, 1, 0)
names(chg_1_2) <- "chg_1_2_not2_to_2"

# Change raster between year 2 and 3:
# pixels that changed from "not 1" to "1"
chg_2_3 <- ifel(lc2 != 2 & lc3 == 2, 1, 0)
names(chg_2_3) <- "chg_2_3_not2_to_2"


## 2. LOAD INDEPENDENT TRAINING RASTERS 

indep_files <- list.files(indep_dir, pattern = "\\.tif$", full.names = TRUE)

indep_list <- lapply(indep_files, terra::rast)

# check that CRS and resolution are identical
crs_list <- sapply(indep_list, function(x) as.character(crs(x)))
if (length(unique(crs_list)) > 1) {
  stop("Independent rasters have different CRS. Harmonize CRS first.")
}

res_list <- sapply(indep_list, function(x) res(x)[1])
if (length(unique(res_list)) > 1) {
  stop("Independent rasters have different resolutions. Harmonize resolution first.")
}

# 2. Compute the common (intersection) extent
ext_list    <- lapply(indep_list, terra::ext)
common_ext  <- Reduce(terra::intersect, ext_list)

# 3. Crop each raster to the common extent
indep_list_crop <- lapply(indep_list, terra::crop, y = common_ext)

# 4. Combine into a single SpatRaster
indep_r <- do.call(c, indep_list_crop)   # or do.call(terra::c, indep_list_crop)

# Check alignment with chg_1_2
stopifnot(compareGeom(chg_1_2, indep_r, stopOnError = FALSE))

# Make the layer categorical in the training predictors 
indep_r[["tano_2020"]] <- as.factor(indep_r[["tano_2020"]])
indep_r[["Geology"]] <- as.factor(indep_r[["Geology"]])
indep_r[["soil_texture"]] <- as.factor(indep_r[["soil_texture"]])

names(indep_r)[7] <- "landcover"


## Spatial autocorrelation assessment using Moran's I
# with systematic distance thinning Velazco et al. (2021) 

candidate_dists <- c(1000, 2000, 3000, 4000, 5000)  
n_per_class_ac  <- 2000   
k_neighbors     <- 4      
variog_cutoff   <- 10000  
variog_width    <- 500    
set.seed(123)


## STEP 1: GLOBAL MORAN'S I ON THE RAW BINARY OUTCOME

dep_r    <- chg_1_2
dep_vals <- values(dep_r, mat = FALSE)
valid    <- !is.na(dep_vals)
cell_ids <- which(valid)
dep_vals_valid <- dep_vals[valid]

idx0 <- which(dep_vals_valid == 0)
idx1 <- which(dep_vals_valid == 1)

n0_raw <- min(n_per_class_ac, length(idx0))
n1_raw <- min(n_per_class_ac, length(idx1))

raw_cells  <- c(sample(cell_ids[idx0], n0_raw), sample(cell_ids[idx1], n1_raw))
raw_coords <- as.data.frame(terra::xyFromCell(dep_r, raw_cells))
colnames(raw_coords) <- c("x", "y")
raw_dep    <- dep_vals[raw_cells]

raw_sf <- st_as_sf(
  data.frame(raw_coords, dep = raw_dep),
  coords = c("x", "y"),
  crs    = crs(dep_r)
)

# k-nearest-neighbour spatial weights
raw_knn   <- knearneigh(st_coordinates(raw_sf), k = k_neighbors)
raw_nb    <- knn2nb(raw_knn)
raw_lw    <- nb2listw(raw_nb, style = "W")

moran_raw <- moran.mc(raw_sf$dep, raw_lw, nsim = 999)

cat("\n=== Global Moran's I on raw binary outcome ===\n")
cat("Moran's I:", round(moran_raw$statistic, 4), "\n")
cat("p-value (Monte Carlo, 999 sim):", round(moran_raw$p.value, 4), "\n\n")

moran_analytical <- moran.test(
  raw_sf$dep,
  raw_lw,
  randomisation = TRUE,
  alternative = "greater"
)

print(moran_analytical)


## STEP 2: THINNING FUNCTION (same as your main script)
thin_points_min_dist <- function(sf_points, min_dist) {
  n    <- nrow(sf_points)
  keep <- logical(n)
  
  for (i in seq_len(n)) {
    if (!any(keep)) {
      keep[i] <- TRUE
    } else {
      d <- as.numeric(st_distance(sf_points[i, ], sf_points[keep, ]))
      d[is.na(d)] <- 0          
      if (all(d >= min_dist)) keep[i] <- TRUE
    }
  }
  sf_points[keep, ]
}

### STEP 3: LOOP OVER CANDIDATE THINNING DISTANCES
## Classes thinned separately to preserve rare transition (ASGM) observations.
## For each distance: thin class 0 and class 1 separately, then combine

# Pre-extract independent variables at raw sample points
raw_vect    <- vect(raw_sf)
raw_indep   <- terra::extract(indep_r, raw_vect)[, -1, drop = FALSE]
raw_df_full <- data.frame(dep = raw_dep, raw_indep)
raw_df_full <- na.omit(raw_df_full)

# Attach geometry back after na.omit
raw_sf_full     <- raw_sf[as.integer(rownames(raw_df_full)), ]
raw_sf_full$dep <- raw_df_full$dep

# Remove ASGM pixels (mirrors main script)
raw_df_full <- subset(raw_df_full, landcover != 2)
raw_sf_full <- raw_sf_full[as.integer(rownames(raw_df_full)), ]

# Remove exact coordinate duplicates
coords_mat  <- st_coordinates(raw_sf_full)
dupes       <- duplicated(coords_mat)
raw_sf_full <- raw_sf_full[!dupes, ]
raw_df_full <- raw_df_full[!dupes, ]
cat("Removed", sum(dupes), "duplicate coordinate(s)\n")

sample_points_sf_unthinned <- sample_points_sf

report_counts <- function(label, x) {
  tab <- table(factor(x$dep, levels = c(0, 1)))
  cat(
    label,
    " — class 0:", unname(tab["0"]),
    " class 1:", unname(tab["1"]), "\n"
  )
}

report_counts("Before thinning", sample_points_sf_unthinned)

# Split by class for separate thinning
sf_class0 <- raw_sf_full[raw_sf_full$dep == 0, ]
sf_class1 <- raw_sf_full[raw_sf_full$dep == 1, ]

cat("Available before thinning — class 0:", nrow(sf_class0),
    "  class 1:", nrow(sf_class1), "\n\n")

results_list <- vector("list", length(candidate_dists))

for (i in seq_along(candidate_dists)) {
  d <- candidate_dists[i]
  cat("--- Thinning distance:", d, "m ---\n")
  
  # (a) Thin each class separately, then combine
  thinned_0  <- thin_points_min_dist(sf_class0, d)
  thinned_1  <- thin_points_min_dist(sf_class1, d)
  
  cat("  Class 0 after thinning:", nrow(thinned_0), "\n")
  cat("  Class 1 after thinning:", nrow(thinned_1), "\n")
  
  # Downsample class 0 to 5:1 ratio if needed
  n1        <- nrow(thinned_1)
  n0_target <- min(nrow(thinned_0), 5 * n1)
  set.seed(123)
  thinned_0_bal <- thinned_0[sample(nrow(thinned_0), n0_target), ]
  
  thinned_sf <- rbind(thinned_0_bal, thinned_1)
  n_thin     <- nrow(thinned_sf)
  
  cat("  Combined after balancing (5:1):", n_thin,
      " [0:", nrow(thinned_0_bal), "| 1:", n1, "]\n")
  
  if (n_thin < 30 || n1 < 5) {
    cat("  Too few points; skipping.\n")
    results_list[[i]] <- data.frame(
      thinning_dist = d, n = n_thin, n_class0 = nrow(thinned_0_bal),
      n_class1 = n1, morans_I = NA, morans_p = NA, nugget_sill = NA
    )
    next
  }
  
  # (b) Match thinned points back to raw_df_full for GLM data
  thinned_coords <- paste(st_coordinates(thinned_sf)[, 1],
                          st_coordinates(thinned_sf)[, 2])
  full_coords    <- paste(st_coordinates(raw_sf_full)[, 1],
                          st_coordinates(raw_sf_full)[, 2])
  thin_idx       <- which(full_coords %in% thinned_coords)
  thin_df        <- raw_df_full[thin_idx, ]
  
  glm_thin <- glm(dep ~ 1, data = thin_df, family = binomial())
  
  # (c) Pearson residuals
  thinned_sf$resid <- residuals(glm_thin, type = "pearson")
  
  # (d) Moran's I on residuals (k = 4, as per Velazco et al. 2021)
  if (n_thin >= k_neighbors + 1) {
    knn_thin <- knearneigh(st_coordinates(thinned_sf), k = k_neighbors)
    nb_thin  <- knn2nb(knn_thin)
    lw_thin  <- nb2listw(nb_thin, style = "W")
    mi_resid <- moran.mc(thinned_sf$resid, lw_thin, nsim = 499)
    mi_val   <- mi_resid$statistic
    mi_p     <- mi_resid$p.value
  } else {
    mi_val <- NA; mi_p <- NA
  }
  
  cat("  Residual Moran's I:", round(mi_val, 4),
      "  p =", round(mi_p, 4), "\n")
  
  # (e) Empirical variogram + nugget:sill ratio
  vg <- tryCatch(
    variogram(resid ~ 1, thinned_sf,
              cutoff = variog_cutoff, width = variog_width),
    error = function(e) NULL
  )
  
  nug_sill <- NA
  if (!is.null(vg) && nrow(vg) >= 3) {
    
    sill0  <- max(vg$gamma)
    nug0   <- min(vg$gamma)
    psill0 <- max(sill0 - nug0, sill0 * 0.1)
    range0 <- vg$dist[which.max(vg$gamma)] / 2
    
    m_vg <- tryCatch(
      fit.variogram(vg, vgm(psill = psill0, model = "Exp",
                            range = range0, nugget = nug0)),
      warning = function(w) {
        tryCatch(
          fit.variogram(vg, vgm(psill = psill0, model = "Sph",
                                range = range0, nugget = nug0)),
          warning = function(w2) NULL,
          error   = function(e)  NULL
        )
      },
      error = function(e) NULL
    )
    
    if (!is.null(m_vg)) {
      nug      <- m_vg$psill[m_vg$model == "Nug"]
      sill     <- sum(m_vg$psill)
      nug_sill <- if (sill > 0) nug / sill else NA
      cat("  Nugget:sill ratio:", round(nug_sill, 3), "\n")
    } else {
      cat("  Variogram did not converge; nugget:sill set to NA\n")
    }
  }
  
  results_list[[i]] <- data.frame(
    thinning_dist = d,
    n             = n_thin,
    n_class0      = nrow(thinned_0_bal),
    n_class1      = n1,
    morans_I      = mi_val,
    morans_p      = mi_p,
    nugget_sill   = nug_sill
  )
}


##  SUMMARY TABLE AND RECOMMENDED DISTANCE

ac_summary <- bind_rows(results_list)

cat("\n=== Autocorrelation diagnostics by thinning distance ===\n")
print(ac_summary, digits = 4)
write.csv(ac_summary, "autocorrelation_thinning_summary.csv", row.names = FALSE)

# Recommend: smallest distance where Moran's I p-value > 0.05
recommended <- ac_summary %>%
  filter(!is.na(morans_p), morans_p > 0.05) %>%
  slice_min(thinning_dist, n = 1)

if (nrow(recommended) > 0) {
  rec_dist <- recommended$thinning_dist
  cat("\n>>> Recommended thinning distance:", rec_dist, "m",
      "(smallest distance with non-significant residual Moran's I)\n")
} else {
  rec_dist <- max(candidate_dists)
  cat("\n>>> No distance achieved p > 0.05; using largest candidate:",
      rec_dist, "m\n")
}

## PASS RECOMMENDED DISTANCE TO MAIN SCRIPT
min_training_sep <- rec_dist

cat("\nmin_training_sep set to:", min_training_sep, "m\n")

# SAMPLE ON TRAINING CHANGE RASTER (chg_1_2)

dep_r    <- chg_1_2   
dep_vals <- values(dep_r, mat = FALSE)

# keep only non-NA dep cells
valid <- !is.na(dep_vals)
dep_vals_valid <- dep_vals[valid]

cell_ids <- which(valid)

# indices of 0 and 1 in the valid set
idx0 <- which(dep_vals_valid == 0)
idx1 <- which(dep_vals_valid == 1)

set.seed(123)

# how many to take from each class (0/1)
n0_take <- min(n_per_class, length(idx0))
n1_take <- min(n_per_class, length(idx1))

samp_cells <- c(
  sample(cell_ids[idx0], size = n0_take, replace = FALSE),
  sample(cell_ids[idx1], size = n1_take, replace = FALSE)
)

length(samp_cells)  # total sampled before thinning

# coordinates of sampled cells
samp_coords <- terra::xyFromCell(dep_r, samp_cells)
samp_coords <- as.data.frame(samp_coords)
colnames(samp_coords) <- c("x", "y")

# dependent value at sampled cells
samp_dep <- dep_vals[samp_cells]

# sf point object
sample_points_sf <- st_as_sf(
  data.frame(samp_coords, dep = samp_dep),
  coords = c("x", "y"),
  crs    = crs(dep_r)
)

# ---- Class-separate thinning (consistent with autocorrelation diagnostics) ----
sp_class0 <- sample_points_sf[sample_points_sf$dep == 0, ]
sp_class1 <- sample_points_sf[sample_points_sf$dep == 1, ]

sp_class0_thin <- thin_points_min_dist(sp_class0, min_training_sep)
sp_class1_thin <- thin_points_min_dist(sp_class1, min_training_sep)

cat("After thinning — class 0:", nrow(sp_class0_thin),
    "  class 1:", nrow(sp_class1_thin), "\n")

# Downsample class 0 to 5:1
n1_train  <- nrow(sp_class1_thin)
n0_target <- min(nrow(sp_class0_thin))
set.seed(123)
sp_class0_thin <- sp_class0_thin[sample(nrow(sp_class0_thin), n0_target), ]

sample_points_sf <- rbind(sp_class0_thin, sp_class1_thin)
cat("Final training sample:", nrow(sample_points_sf),
    " [0:", nrow(sp_class0_thin), "| 1:", nrow(sp_class1_thin), "]\n")

# write shapefile
st_write(sample_points_sf, sample_shp_out, delete_layer = TRUE)

## SAMPLE INDEPENDENT VARIABLES AT SAMPLE POINTS
## AND BUILD DATA FRAME

sample_points_vect <- vect(sample_points_sf)

indep_vals_samp <- terra::extract(indep_r, sample_points_vect)  

# add an ID to link back to sample_points_sf rows
data_df <- cbind(
  id  = seq_len(nrow(sample_points_sf)),
  dep = sample_points_sf$dep,
  indep_vals_samp[, -1, drop = FALSE]
)

# remove rows with any NA (id is kept)
data_df <- as.data.frame(na.omit(data_df))
data_df$dep <- as.integer(data_df$dep)


str(data_df)

# REMOVE mining pixels (landcover == 2)
data_df <- subset(data_df, landcover != 2)


# Simple frequency table
table(data_df$Geology)

# sorted by count
data_df %>%
  count(Geology, sort = TRUE)

table(data_df$soil_texture)

data_df %>%
  count(soil_texture, sort = TRUE)

table(data_df$landcover)

data_df %>%
  count(landcover, sort = TRUE)


rare_soil_texture <- c("7", "4", "3", "1")
data_df <- subset(data_df, !(soil_texture %in% rare_soil_texture))
data_df$soil_texture <- droplevels(data_df$soil_texture)

rare_geo <- c("7", "13")

data_df <- subset(data_df, !(Geology %in% rare_geo))
data_df$Geology <- droplevels(data_df$Geology)


# Drop the unused factor level “2” (optional but cleaner)
if (is.factor(data_df$landcover)) {
  data_df$landcover <- droplevels(data_df$landcover)
}

str(data_df)  # check

# Class counts: 0 = no ASGM transition; 1 = ASGM transition
table(data_df$dep, useNA = "ifany")

# Class percentages (excluding missing outcomes)
round(100 * prop.table(table(data_df$dep)), 2)


## LOGISTIC REGRESSION: dep (change 1->2) ~ independents

# Check current levels (should be "1" and "3")
levels(data_df$landcover)

data_df$landcover <- relevel(data_df$landcover, ref = "4")
levels(data_df$landcover)
# Use geology "2" as reference (if present)
data_df$Geology <- droplevels(data_df$Geology)
data_df$Geology <- relevel(data_df$Geology, ref = "2")
levels(data_df$Geology)

data_df$soil_texture <- droplevels(data_df$soil_texture)
data_df$soil_texture <- relevel(data_df$soil_texture, ref = "6")
levels(data_df$soil_texture)


# 1. Make sure glm was fit WITHOUT id, p_hat, resid_pearson
# Drop only id (and any derived columns you don’t want in the model)
cols_drop <- c("id", "p_hat", "resid_pearson")
data_df_model <- data_df[, !(names(data_df) %in% cols_drop)]

num_cols <- data_df_model %>%
  dplyr::select(dplyr::where(is.numeric), -dep) %>%
  names()

# Compute training means and standard deviations on the *unscaled* training data
train_means <- sapply(data_df_model[num_cols], mean, na.rm = TRUE)
train_sds   <- sapply(data_df_model[num_cols], sd,   na.rm = TRUE)

# Standardize training predictors using these parameters
data_df_model[num_cols] <- lapply(
  num_cols,
  function(cl) (data_df_model[[cl]] - train_means[cl]) / train_sds[cl]
)


names(data_df_model)

# Fit logistic regression model with predictor variables

glm_fit <- glm(
  dep ~ .,                     
  data   = data_df_model,
  family = binomial(link = "logit"),
)

glm_fit$call$formula

# covert to table
glm_tidy <- broom::tidy(glm_fit, conf.int = TRUE, exponentiate = TRUE)  # odds ratios
kable(glm_tidy, digits = 3, caption = "Logistic regression results (odds ratios)")

# Fit a pairwise rgression model to assess interraction between predictors

glm_int <- glm(
  dep ~
    dist_road_train +
    dist_river_train +
    tpi_10m_aligned_v2 +
    dem_10m_aligned_v2 +
    popdens_aligned_v2 +
    landcover +
    Geology +
    soil_texture  + 
    dist_road_train*dist_river_train +
    dist_road_train*tpi_10m_aligned_v2 +
    dist_road_train*dem_10m_aligned_v2 +
    dist_road_train*popdens_aligned_v2 +
    tpi_10m_aligned_v2*dist_river_train+
    tpi_10m_aligned_v2*dem_10m_aligned_v2 +
    tpi_10m_aligned_v2*popdens_aligned_v2,
  data = data_df_model,
  family = binomial(link = "logit")
)

tidy(glm_int, conf.int = TRUE, exponentiate = TRUE) |>
  subset(grepl(":", term))   

int_tab <- tidy(glm_int, conf.int = TRUE, exponentiate = TRUE) |>
  subset(grepl(":", term))   
write.csv(int_tab,
          file = "interaction_effects.csv",
          row.names = FALSE)


# Estimate Variance Inflation Factor (VIF) for Multicollinearity check
vif_df <- as.data.frame(vif(glm_fit))
# 2. Add the term names as a column
vif_df$term <- rownames(vif_df)
rownames(vif_df) <- NULL

# 3. Optional: reorder columns so term is first
vif_df <- vif_df[, c("term", setdiff(names(vif_df), "term"))]

# 4. Write to CSV
write.csv(vif_df, "vif_results.csv", row.names = FALSE)


## 1. COMPUTE PEARSON RESIDUALS AND ATTACH TO SPATIAL OBJECT

# Both objects must contain an ID column
data_df$p_hat <- predict(
  glm_fit, newdata = data_df_model, type = "response"
)
data_df$resid_pearson <- residuals(glm_fit, type = "pearson")

# IDs are original spatial row positions in your preparation code
stopifnot(
  "id" %in% names(data_df),
  !anyNA(data_df$id),
  all(data_df$id >= 1 & data_df$id <= nrow(sample_points_sf))
)

sample_points_model <- sample_points_sf[data_df$id, ]

sample_points_model$resid_pearson <- data_df$resid_pearson
sample_points_model$p_hat         <- data_df$p_hat
sample_points_model$dep           <- data_df$dep

cat("Points with residuals:", nrow(sample_points_model), "\n")
print(summary(sample_points_model$resid_pearson))


## 2. MORAN'S I ON RESIDUALS using Monte Carlo simulation test (k = 4, nsim = 999) Velazco et al. 2021)

coords_model <- st_coordinates(sample_points_model)

knn_model <- knearneigh(coords_model, k = 4)
nb_model  <- knn2nb(knn_model)
lw_model  <- nb2listw(nb_model, style = "W")

mi_final <- moran.mc(
  sample_points_model$resid_pearson,
  lw_model,
  nsim = 999
)

cat("\n=== Global Moran's I on final model residuals ===\n")
cat("Moran's I :", round(mi_final$statistic, 4), "\n")
cat("p-value   :", round(mi_final$p.value,   4),
    ifelse(mi_final$p.value < 0.05,
           " *** Significant residual autocorrelation",
           " Non-significant"), "\n")

# Save to CSV
moran_results <- data.frame(
  statistic    = "Moran's I",
  value        = round(mi_final$statistic, 4),
  p_value      = round(mi_final$p.value,   4),
  nsim         = 999,
  k_neighbours = 4,
  significant  = mi_final$p.value < 0.05
)
write.csv(moran_results, "final_model_moran's_I.csv", row.names = FALSE)

# Predict probabilities for calibration data
data_df$pred_prob_cal <- predict(glm_fit, newdata = data_df_model, type = "response")

# Calculate ROC and AUC
roc_cal <- roc(
  response = data_df$dep,
  predictor = data_df$pred_prob_cal,
  levels = c(0, 1),
  direction = "<"
)
auc_cal <- auc(roc_cal)
ci_cal <- ci.auc(roc_cal)

cat("\nCalibration AUC (2020–2022):", round(as.numeric(auc_cal), 3), "\n")
cat("95% CI:", round(as.numeric(ci_cal[1]), 3), "to", round(as.numeric(ci_cal[3]), 3), "\n")

# Find optimal threshold (Youden's J statistic: sensitivity + specificity - 1)
coords_cal <- coords(roc_cal, "best", best.method = "youden", ret = c("threshold", "sensitivity", "specificity"))
best_thresh_cal <- coords_cal["threshold"]

# Youden threshold: maximises sensitivity + specificity - 1
coords_cal <- pROC::coords(
  roc_cal,
  x = "best",
  best.method = "youden",
  ret = c("threshold", "sensitivity", "specificity"),
  transpose = FALSE
)

coords_cal <- as.data.frame(coords_cal)

best_thresh_cal <- as.numeric(coords_cal[["threshold"]][1])
sens_cal <- as.numeric(coords_cal[["sensitivity"]][1])
spec_cal <- as.numeric(coords_cal[["specificity"]][1])

cat("\nCalibration performance (2020–2022)\n")
cat("AUC:", round(as.numeric(auc_cal), 3), "\n")
cat(
  "95% CI:",
  round(as.numeric(ci_cal[1]), 3), "to",
  round(as.numeric(ci_cal[3]), 3), "\n"
)
cat("Optimal Youden threshold:", round(best_thresh_cal, 3), "\n")
cat("Sensitivity at threshold:", round(sens_cal, 3), "\n")
cat("Specificity at threshold:", round(spec_cal, 3), "\n")


calibration_performance <- data.frame(
  Period = "Calibration (2020–2022)",
  AUC = round(as.numeric(auc_cal), 3),
  CI_lower = round(as.numeric(ci_cal[1]), 3),
  CI_upper = round(as.numeric(ci_cal[3]), 3),
  AUC_95_CI = paste0(
    round(as.numeric(ci_cal[1]), 3),
    "–",
    round(as.numeric(ci_cal[3]), 3)
  ),
  Youden_threshold = round(best_thresh_cal, 3),
  Sensitivity = round(sens_cal, 3),
  Specificity = round(spec_cal, 3)
)

print(calibration_performance)
write.csv(
  calibration_performance,
  "calibration_model_performance.csv",
  row.names = FALSE
)

threshold        <- 0.27

# Convert probabilities to binary classes using optimal threshold
data_df$pred_class_cal <- ifelse(data_df$pred_prob_cal >= best_thresh_cal, 1, 0)

# Confusion matrix and metrics
conf_mat_cal <- confusionMatrix(
  factor(data_df$pred_class_cal, levels = c(0, 1)),
  factor(data_df$dep, levels = c(0, 1)),
  positive = "1"
)

print(conf_mat_cal)


## MODEL VALIDATION USING VALIDATION DEPENDENT RASTER = CHANGE 2->3

val_dep_r <- chg_2_3   

## LOAD VALIDATION INDEPENDENT RASTERS

val_indep_files <- list.files(val_indep_dir, pattern = "\\.tif$", full.names = TRUE)
val_indep_list  <- lapply(val_indep_files, terra::rast)

# Crop to training grid extent, for example:
val_indep_list_crop <- lapply(val_indep_list, terra::crop, y = ext(indep_r))

val_indep_r <- do.call(c, val_indep_list_crop)
names(val_indep_r) <- names(indep_r) 


# Check alignment with validation dep raster
stopifnot(compareGeom(val_dep_r, val_indep_r, stopOnError = FALSE))
val_indep_r[["landcover"]] <- as.factor(val_indep_r[["landcover"]])
val_indep_r[["Geology"]] <- as.factor(val_indep_r[["Geology"]])
val_indep_r[["soil_texture"]] <- as.factor(val_indep_r[["soil_texture"]])


#  Remove rare categories from validation by setting to NA ----
keep_geo <- c(1, 2, 4, 5, 7, 9)

geo_val <- val_indep_r[["Geology"]]
geo_val[!(geo_val %in% keep_geo)] <- NA
val_indep_r[["Geology"]] <- as.factor(geo_val)

# 1) Keep only classes in model
keep_texture <- c(6, 9)

tex <- val_indep_r[["soil_texture"]]
tex <- ifel(tex %in% keep_texture, tex, NA)
val_indep_r[["soil_texture"]] <- tex


# Check
freq(val_indep_r[["Geology"]])
freq(val_indep_r[["soil_texture"]])

lc <- val_indep_r[["landcover"]]
lc <- terra::ifel(lc == 2, NA, lc)
val_indep_r[["landcover"]] <- as.factor(lc)

##standardize numeric (continuous). predictors
scale_pred <- function(r, num_cols, train_means, train_sds) {
  for (nm in num_cols) {
    if (nm %in% names(r)) {
      r[[nm]] <- (r[[nm]] - train_means[nm]) / train_sds[nm]
    }
  }
  r
}

val_indep_r <- scale_pred(val_indep_r, num_cols, train_means, train_sds)


## APPLY MODEL TO VALIDATION INDEPENDENT RASTERS

pred_prob_r <- terra::predict(
  val_indep_r, 
  glm_fit,
  type = "response",
  na.rm = TRUE
)

pred_class_r <- pred_prob_r >= threshold
hist(pred_prob_r)# plot the predicted probabilities

# Validation AUC from raster at observed points 
# Extract predicted probabilities at validation point locations
# Check that the prediction and validation rasters align

val_dep_vals   <- values(val_dep_r,   mat = FALSE)
pred_prob_vals <- values(pred_prob_r, mat = FALSE)

idx <- !is.na(val_dep_vals) & !is.na(pred_prob_vals)
obs  <- val_dep_vals[idx]       
prob <- pred_prob_vals[idx]     
pred <- ifelse(prob >= threshold, 1, 0)

roc_val <- roc(
  response = obs,
  predictor = prob,
  levels = c(0, 1),
  direction = "<"
)
auc_val <- auc(roc_val)
ci_val <- ci.auc(roc_val)

cat("\nTemporal validation AUC (2022–2024):", round(as.numeric(auc_val), 3), "\n")
cat("95% CI:", round(as.numeric(ci_val[1]), 3), "to", round(as.numeric(ci_val[3]), 3), "\n")



# Plot ROC curves

plot(roc_cal, col = "blue", main = "ROC Curve - Calibration (2020–2022)")
abline(a = 0, b = 1, lty = 2, col = "gray")

pROC::plot.roc(
  roc_val,
  col = "red",
  lwd = 2,
  legacy.axes = TRUE,
  main = "ROC Curve – Validation (2022–2024)"
)
abline(a = 0, b = 1, lty = 2, col = "gray")


save_roc <- function(roc_object, filename, colour, title) {
  png(filename, width = 1800, height = 1500, res = 250)
  
  tryCatch(
    {
      pROC::plot.roc(
        roc_object, col = colour, lwd = 2, main = title
      )
      abline(a = 1, b = -1, lty = 2, col = "gray")
    },
    finally = dev.off()
  )
}

save_roc(roc_cal, "ROC_calibration.png", "blue",
         "Calibration (2020–2022)")

save_roc(roc_val, "ROC_validation.png", "red",
         "Validation (2022–2024)")


# confusion matrix components
TP <- sum(pred == 1 & obs == 1, na.rm=T)
TN <- sum(pred == 0 & obs == 0, na.rm=T)
FP <- sum(pred == 1 & obs == 0, na.rm=T)
FN <- sum(pred == 0 & obs == 1, na.rm=T)

conf_mat <- matrix(
  c(TP, FP, FN, TN),
  nrow = 2,
  byrow = TRUE,
  dimnames = list(
    "Predicted" = c("1", "0"),
    "Observed"  = c("1", "0")
  )
)

cat("Confusion matrix (counts):\n")
print(conf_mat)

sensitivity <- TP / (TP + FN)
specificity <- TN / (TN + FP)

cat("\nSensitivity (TPR):", round(sensitivity, 3), "\n")
cat("Specificity (TNR):", round(specificity, 3), "\n")


# Write logistic regression table to CSV
write.csv(glm_tidy,
          file = "logistic_regression_results_odds_ratios.csv",
          row.names = FALSE)

# Save confusion matrix as CSV
write.csv(conf_mat,
          file = "confusion_matrix_2x2.csv")
# Overall accuracy
accuracy <- (TP + TN) / (TP + TN + FP + FN)

# Create a table with performance metrics
metrics_df <- data.frame(
  Metric = c("Accuracy", "Sensitivity", "Specificity", "AUC"),
  Value  = c(accuracy, sensitivity, specificity, as.numeric(auc_val))
)

print(metrics_df)

# Save metrics to CSV
write.csv(metrics_df,
          file = "model_performance_metrics.csv",
          row.names = FALSE)


#Univariate AUC for individual predictor variables

set.seed(123)
k <- 10L
block_size_m <- 4000  # Initial setting: justify against spatial dependence.
output_prefix <- "tano_univariate_auc"

categorical_predictors <- c("landcover", "Geology", "soil_texture")
if (!all(categorical_predictors %in% names(data_df_model))) {
  stop("Check the categorical predictor names.")
}
# Only model predictors; never include ID, coordinates, or derived predictions.
numeric_predictors <- names(data_df_model)[
  vapply(data_df_model, is.numeric, logical(1))
]
numeric_predictors <- setdiff(
  numeric_predictors,
  c("dep", categorical_predictors, "id", "x", "y", "X_UTM", "Y_UTM",
    "p_hat", "resid_pearson", "fold", "Fold")
)


# Column dropping/scaling in your shown script preserves row names.

row_match <- match(rownames(data_df_model), rownames(data_df))
if (anyNA(row_match)) stop("Model rows cannot be matched to data_df.")
for (v in c("dep", categorical_predictors)) {
  if (!identical(as.character(data_df_model[[v]]),
                 as.character(data_df[[v]][row_match]))) {
    stop("Row alignment failed for: ", v)
  }
}
point_ids <- data_df$id[row_match]
if (!is.numeric(point_ids) || anyNA(point_ids) || anyDuplicated(point_ids) ||
    any(point_ids != as.integer(point_ids)) ||
    any(point_ids < 1 | point_ids > nrow(sample_points_sf))) {
  stop("Original point IDs are invalid.")
}
points_model <- sample_points_sf[as.integer(point_ids), ]
if (!identical(as.character(points_model$dep), as.character(data_df_model$dep))) {
  stop("Sample point outcomes do not match model outcomes.")
}
if (is.na(st_crs(points_model))) stop("Original sample CRS is missing.")
if (!all(as.character(st_geometry_type(points_model)) == "POINT")) {
  stop("Expected one POINT per observation.")
}
xy <- st_coordinates(st_transform(points_model, 32630))[, 1:2, drop = FALSE]


# Keep the same observations for every predictor for comparable AUCs.
dat <- data_df_model[, c("dep", numeric_predictors, categorical_predictors),
                     drop = FALSE]
if (!is.numeric(dat$dep) || !all(na.omit(dat$dep) %in% c(0, 1))) {
  stop("dep must be numeric 0/1, as in your original script.")
}

# Record every level available BEFORE this script's complete-case filtering.
category_levels <- setNames(lapply(categorical_predictors, function(v) {
  if (is.factor(dat[[v]])) levels(dat[[v]]) else
    sort(unique(as.character(na.omit(dat[[v]]))))
}), categorical_predictors)
for (v in numeric_predictors) dat[[v]][!is.finite(dat[[v]])] <- NA_real_
keep <- complete.cases(dat) & is.finite(xy[, 1]) & is.finite(xy[, 2])
dat <- dat[keep, , drop = FALSE]
xy <- xy[keep, , drop = FALSE]
point_ids <- point_ids[keep]
if (length(unique(dat$dep)) != 2L) stop("Both outcome classes are required.")
cat("Analysis observations:", nrow(dat), "\n")
cat("Numeric predictors:", paste(numeric_predictors, collapse = ", "), "\n")


# Whole grid blocks, not individual observations, are allocated to folds.

block <- paste(floor(xy[, 1] / block_size_m),
               floor(xy[, 2] / block_size_m), sep = "_")
blocks <- unique(block)
if (length(blocks) < k) stop("Fewer than 10 spatial blocks; reconsider fold design.")
blocks <- sample(blocks, length(blocks))
block_fold <- setNames(rep(seq_len(k), length.out = length(blocks)), blocks)
fold <- unname(block_fold[block])
print(table(Fold = fold, Outcome = dat$dep))
write.csv(data.frame(id = point_ids, X_UTM = xy[, 1], Y_UTM = xy[, 2],
                     dep = dat$dep, Block = block, Fold = fold),
          paste0(output_prefix, "_folds.csv"), row.names = FALSE)


# AUC uses held-out MODEL PROBABILITIES, with fixed direction 

run_univariate <- function(x, predictor, category = NA_character_) {
  do.call(rbind, lapply(seq_len(k), function(f) {
    train <- data.frame(dep = dat$dep[fold != f], x = x[fold != f])
    test <- data.frame(dep = dat$dep[fold == f], x = x[fold == f])
    out <- data.frame(Predictor = predictor, Category = category, Fold = f,
                      n_train = nrow(train), n_test = nrow(test),
                      AUC = NA_real_, Status = "not_evaluated", Warning = "",
                      stringsAsFactors = FALSE)
    if (length(unique(train$dep)) < 2 || length(unique(test$dep)) < 2) {
      out$Status <- "missing_outcome_class"
      return(out)
    }
    if (length(unique(train$x)) < 2) {
      out$Status <- "constant_training_predictor"
      return(out)
    }
    # For category indicators, a zero outcome cell gives boundary MLE estimates.
    if (!is.na(category) && any(table(factor(train$x, levels = c(0, 1)),
                                      factor(train$dep, levels = c(0, 1))) == 0)) {
      out$Status <- "category_separation"
      return(out)
    }
    x0 <- train$x[train$dep == 0]
    x1 <- train$x[train$dep == 1]
    if (max(x0) <= min(x1) || max(x1) <= min(x0)) {
      out$Status <- "numeric_separation"
      return(out)
    }
    # Re-scale using training-only parameters; binary indicators need no scaling.
    if (is.na(category)) {
      m <- mean(train$x)
      s <- sd(train$x)
      train$x <- (train$x - m) / s
      test$x <- (test$x - m) / s
    }
    warnings <- character()
    result <- tryCatch(withCallingHandlers({
      fit <- glm(dep ~ x, data = train, family = binomial())
      if (!isTRUE(fit$converged) || any(!is.finite(coef(fit)))) {
        stop("Unstable model fit")
      }
      prob <- predict(fit, newdata = test, type = "response")
      if (any(!is.finite(prob))) stop("Invalid predictions")
      as.numeric(pROC::auc(pROC::roc(test$dep, as.numeric(prob),
                                     levels = c(0, 1), direction = "<", quiet = TRUE)))
    }, warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = function(e) e)
    out$Warning <- paste(unique(warnings), collapse = " | ")
    if (inherits(result, "error")) {
      out$Status <- paste0("error: ", conditionMessage(result))
    } else if (length(warnings)) {
      out$Status <- "model_warning_check_diagnostics"
    } else {
      out$AUC <- result
      out$Status <- "ok"
    }
    out
  }))
}

# NUMERIC VARIABLES AND CATEGORY LEVELS 

results <- list()
for (v in numeric_predictors) {
  results[[length(results) + 1L]] <- run_univariate(dat[[v]], v)
}
for (v in categorical_predictors) {
  for (lev in category_levels[[v]]) {
    indicator <- as.integer(as.character(dat[[v]]) == lev)
    results[[length(results) + 1L]] <- run_univariate(indicator, v, as.character(lev))
  }
}
fold_results <- do.call(rbind, results)
write.csv(fold_results, paste0(output_prefix, "_fold_tano_auc.csv"), row.names = FALSE)


# Keep ALL results, even when an AUC cannot be estimated

key <- interaction(fold_results$Predictor,
                   ifelse(is.na(fold_results$Category), "<numeric>", fold_results$Category),
                   drop = TRUE)
auc_results <- do.call(rbind, lapply(split(fold_results, key), function(z) {
  a <- z$AUC[z$Status == "ok" & is.finite(z$AUC)]
  complete <- length(a) == k
  v <- z$Predictor[1]
  lev <- z$Category[1]
  data.frame(
    Predictor = v, Category = lev, n = nrow(dat),
    n_category = if (is.na(lev)) NA_integer_ else sum(as.character(dat[[v]]) == lev),
    Valid_folds = length(a),
    Mean_AUC = if (complete) mean(a) else NA_real_,
    SD_AUC = if (complete) sd(a) else NA_real_,
    Status = if (complete) "complete_10fold" else "incomplete_check_fold_auc_file",
    stringsAsFactors = FALSE
  )
}))
auc_results <- auc_results[order(-auc_results$Mean_AUC, na.last = TRUE), ]
rownames(auc_results) <- NULL
print(auc_results, digits = 3, row.names = FALSE)
write.csv(auc_results, paste0(output_prefix, "AUC_summary.csv"), row.names = FALSE)
