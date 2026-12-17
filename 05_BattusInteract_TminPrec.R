# Load libraries

library(raster)
library(terra) # allows to extract climate data at points?
library(dplyr)
library(maxnet)
library(geodata) # allows to download data
library(dismo)
library(ggplot2)


## Subset data for testing

# Import data
filtered_data <- read.csv("/project/samc/ashleyh/filtered_five_species.csv")

# CHANGE: Subset to species 
presence <- subset(filtered_data, ScientificName %in% c("Battus philenor"))


## Associate presence data with current climate data from worldclim

# Set path for saving data..
path1 <- ("/project/samc/ashleyh/data")

# CHANGE: Download climactic variables for USA at 2.5 arc-minute resolution. We're looking at minimum temp. 
# This should be the average from 1970-2000
# Download tmin
tmin_usa <- worldclim_country(country = "USA", var = "tmin", res = 10, path = path1)

# Download precipitation
prec_usa <- worldclim_country(country = "USA", var = "prec", res = 10, path = path1)

# Make sure they share the same extent/resolution/projection (they should, but enforce if needed)
prec_usa <- terra::resample(prec_usa, tmin_usa)

# Combine into a single SpatRaster
bioclim_data <- c(tmin_usa, prec_usa)

# Bioclim comes in as a SpatRaster, so need to convert first layer to raster
bioclim_raster <- raster(bioclim_data[[1]])

# Extract environmental data at presence points.
pres_xy <- presence %>% select(Lng, Lat)
pres_val <- terra::extract(bioclim_data, as.matrix(pres_xy))

# Add presence label
pres_dat <- cbind(pres_val, presence = 1)

# Generate random background points. How many background points do we want?
set.seed(42)
bg_xy <- randomPoints(bioclim_raster, n = 10000)

# Extract predictor values at background points using terra::extract. 
bg_val <- terra::extract(bioclim_data, bg_xy)
bg_dat <- cbind(bg_val, presence = 0)

# Combine presence and absence data.
sdm_data <- rbind(pres_dat, bg_dat)

# Clean data (remove NAs).
sdm_data_clean <- sdm_data[complete.cases(sdm_data), ]

# Separate predictors and response
predictors <- sdm_data_clean[, colnames(sdm_data_clean) != "presence"]
response <- sdm_data_clean$presence


## Maxent modeling

# Fit maxnet model
mx_formula <- maxnet.formula(response, predictors)
mx_model <- maxnet(response, predictors, f = mx_formula)

# Predict habitat suitability (cloglog output) across study region.
# Custom predict function wrapper function.
predict_fun <- function(model, newdata, ...) {
  predict(model, newdata, type = "cloglog", ...)
}

# Can make data courser to try to run faster
#bioclim_coarse <- aggregate(bioclim_data, fact = 2)  # 2x coarser in each dimension

#Predict habitat suitability for current climate over entire raster extent.
suitability_current <- terra::predict(bioclim_data, mx_model, fun = predict_fun, na.rm = TRUE)

# CHANGE: Install future predictions data
# Install tmin
tmin_future <- cmip6_world(
  model = "BCC-CSM2-MR",   # choose a GCM 
  ssp   = "585",           # e.g., high emissions
  time  = "2041-2060",     # mid-century
  var   = "tmin",          # Choose variable
  res   = 10,              # Choose resolution
  path  = path1,
  country = "USA"
)

# Intall prec
prec_future <- cmip6_world(
  model = "BCC-CSM2-MR",   # choose a GCM 
  ssp   = "585",           # e.g., high emissions
  time  = "2041-2060",     # mid-century
  var   = "prec",          # Choose variable
  res   = 10,              # Choose resolution
  path  = path1,
  country = "USA"
)

# Combine
prec_future <- terra::resample(prec_future, tmin_future)
bioclim_future <- c(tmin_future, prec_future)

# Resample to match extent/resolution
bioclim_future <- resample(bioclim_future, bioclim_data) 

# Fix names used in model (future comes out written differently, so need to convert)
names(bioclim_data)      # current (used for fitting)
names(bioclim_future)    # future (used for projection)
names(bioclim_future) <- names(bioclim_data)

# Predict onto future climate
suitability_future <- terra::predict(
  bioclim_future,
  mx_model,
  fun   = predict_fun,
  na.rm = TRUE
)

#### Write rasters ####
##add this code###
# create Output directory
raster_dir <- "/project/samc/ashleyh/results/rasters"

# Save current suitability
terra::writeRaster(
  suitability_current,
  file.path(raster_dir, "Battus_Current_Interact.tif"),
  overwrite = TRUE
)
# Save future suitability
terra::writeRaster(
  suitability_future,
  file.path(raster_dir, "Battus_Future_Interact_SSP585.tif"),
  overwrite = TRUE
)
# Save fitted MaxEnt model
saveRDS(
  mx_model,
  file.path(raster_dir, "Battus_MaxEnt_Interact.rds")
)


#### Plot and save SDMs ####

# CHANGE: Plot and save current SDM
pdf("/project/samc/ashleyh/results/BattusphilenorInteract_TminPrec_Current.pdf",
    width = 10, height = 6)

# CHANGE:
plot(
  suitability_current,
  col = colorRampPalette(c("red2", "white", "blue2"))(101),
  main = "Battus philenor – Current Habitat Suitability - Interact",
  xlab = "Longitude",
  ylab = "Latitude",
  cex.main = 1.0,          # Title
  cex.axis = 1.0,          # Axis tick numbers
  cex.lab = 1.0,           # Axis labels, if present
  plg = list(cex = 1.5),   # terra color legend text
  xlim = c(-130, -50),
  ylim = c(20, 50)
)
points(pres_xy$lon, pres_xy$lat, pch = 20, col = "black")

dev.off()


# CHANGE: Plot and save future SDM
pdf("/project/samc/ashleyh/results/BattusphilenorInteract_TminPrec_Future_2041_2060_SSP585.pdf",
    width = 10, height = 6)

# CHANGE:
plot(
  suitability_future,
  col = colorRampPalette(c("red2", "white", "blue2"))(101),
  main = "Battus philenor – Future Habitat Suitability - Interact (2041–2060)",
  xlab = "Longitude",
  ylab = "Latitude",
  cex.main = 1.0,          # Title
  cex.axis = 1.0,          # Axis tick numbers
  cex.lab = 1.0,           # Axis labels, if present
  plg = list(cex = 1.5),   # terra color legend text
  xlim = c(-130, -50),
  ylim = c(20, 50)
)
points(pres_xy$lon, pres_xy$lat, pch = 20, col = "black")

dev.off()



#### AUC Curve ####
# Evaluate performance 
# Plots true positive rate against false positive rate at thresholds. 
# AUC = 0.5 --> random chance model
# AUC = 0.8-1 --> good to excellent performance
# AUC close to 1 --> look for overfitting

# Modify presence data for formatting
presence_coord <- data.frame(
  x = presence$Lng,
  y = presence$Lat
)

# Background coordinates in same format
bg_coord <- data.frame(
  x = bg_xy[, 1],
  y = bg_xy[, 2]
)

# Calculate AUC 
auc <- dismo::evaluate(model = mx_model, p = presence_coord, a = bg_xy, x = bioclim_data)

#### Calculate Percent Suitability — Current and Future ####

# Assumes both single-layer rasters use the same CRS
# as the presence coordinates
current_values <- terra::extract(
  suitability_current,
  as.matrix(presence_coord)
)[, 1]

future_values <- terra::extract(
  suitability_future,
  as.matrix(presence_coord)
)[, 1]

# Function to summarize suitability at presence points (extracts % above 0.5 suitability)
summarize_suitability <- function(values, scenario) {
  n_valid <- sum(!is.na(values))
  n_above <- sum(values > 0.5, na.rm = TRUE)
  
  data.frame(
    scenario = scenario,
    total_points = length(values),
    valid_points = n_valid,
    missing_points = sum(is.na(values)),
    points_above_05 = n_above,
    percent_above_05 = if (n_valid > 0) {
      100 * n_above / n_valid
    } else {
      NA_real_
    }
  )
}

suitability_summary <- rbind(
  summarize_suitability(current_values, "Current"),
  summarize_suitability(future_values, "Future")
)

# Print both results in the console
print(suitability_summary)

#### Export ROC Plot with Both Statistics ####

pdf(
  "/project/samc/ashleyh/results/auc/Battus_AUC_InteractTminPrec.pdf",
  width = 8, height = 6)

plot(auc, "ROC")

legend(
  "bottomright",
  legend = c(
    sprintf("Current-model AUC = %.3f", auc@auc),
    sprintf(
      "Current suitability > 0.5: %.1f%% (%d/%d)",
      suitability_summary$percent_above_05[1],
      suitability_summary$points_above_05[1],
      suitability_summary$valid_points[1]
    ),
    sprintf(
      "Future suitability > 0.5: %.1f%% (%d/%d)",
      suitability_summary$percent_above_05[2],
      suitability_summary$points_above_05[2],
      suitability_summary$valid_points[2]
    )
  ),
  bty = "n",
  cex = 0.85,
  inset = 0.03
)

dev.off()