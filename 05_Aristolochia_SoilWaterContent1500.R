# Load libraries

library(raster)
library(terra) # allows to extract climate data at points?
library(dplyr)
library(maxnet)
library(geodata) # allows to download data
library(dismo)
library(ggplot2)

#### Import Soil Data ####
# Set path for saving data..
path1 <- ("/project/samc/ashleyh/data")

# Download data
# wv1500 = water volume content at 1500
wv1500_file <- "/project/samc/ashleyh/data/wv1500_0-5cm_mean_1000.tif"

wv1500 <- rast(wv1500_file)

# Download national USA boundary; includes Alaska/Hawaii
usa <- geodata::gadm(
  country = "USA",
  level = 0,
  path = "/project/samc/ashleyh/data/gadm_data"
)

# Lower-48 bounding rectangle in longitude/latitude
conus_ll <- ext(-125, -66, 24, 50)

# Make the rectangle a polygon, then project it to the raster CRS
conus_poly <- as.polygons(conus_ll, crs = "EPSG:4326")
conus_poly_sg <- project(conus_poly, crs(wv1500))

# Project USA boundary to the raster CRS
usa_sg <- project(usa, crs(wv1500))

# Keep only the portion of the USA boundary inside the lower-48 box
conus_sg <- terra::intersect(usa_sg, conus_poly_sg)

# Crop and mask in one operation
wv1500_conus <- terra::crop(
  wv1500,
  conus_sg,
  mask = TRUE
)

# SoilGrids conversion: scaled integer to cm3/cm3
wv1500_conus <- wv1500_conus / 1000
names(wv1500_conus) <- "wv1500_0_5cm"

# Save and plot CONUS only
writeRaster(
  wv1500_conus,
  "/project/samc/ashleyh/data/soilgrids_wv1500_0_5cm_CONUS_1km.tif",
  overwrite = TRUE
)

plot(wv1500_conus, main = "SoilGrids wv1500, 0-5 cm - CONUS")
terra::lines(conus_sg, col = "black", lwd = 0.7)

# Run checks
ext(wv1500_conus)
plot(conus_sg)
plot(wv1500_conus)

wv1500_conus_ll <- project(
  wv1500_conus,
  "EPSG:4326",
  method = "bilinear"
)

names(wv1500_conus_ll) <- "wv1500_0_5cm"

# Check its CRS and coordinate extent
crs(wv1500_conus_ll)
ext(wv1500_conus_ll)

# Plot with longitude/latitude axes
plot(
  wv1500_conus_ll,
  main = "SoilGrids wv1500, 0–5 cm"
)

# Write the lat/long version
writeRaster(
  wv1500_conus_ll,
  "/project/samc/ashleyh/data/soilgrids_wv1500_0_5cm_CONUS_WGS84.tif",
  overwrite = TRUE
)

# Check extent
ext(wv1500_conus_ll)


#### Subset data for testing ####

# Import data (importing all aristolochia as one) - if want to focus on one, change to filtered_data
presence <- read.csv("/project/samc/ashleyh/data/naba_filtered_five_species_aristolochia.csv")

# CHANGE: Subset to species 
#presence <- subset(filtered_data, ScientificName %in% c("Battus philenor"))


## Associate presence data with current soil data from SoilGrid

# Set path for saving data..
path1 <- ("/project/samc/ashleyh/data")

# Import soilgrid data
soil_path <- file.path("/project/samc/ashleyh/data/soilgrids_wv1500_0_5cm_CONUS_WGS84.tif")

# I think soilgrid is raster, going to try it with conversion from spatraster to raster. 
soil_raster <- raster::raster(soil_path)

# Raster layer name must match predictor column name 
names(soil_raster) <- "soil_wv1500"

# Extract environmental data at presence points.
pres_xy <- presence %>% dplyr::select(lon, lat)

pres_val <- raster::extract(
  soil_raster,
  as.matrix(pres_xy)
)

# Add presence label
pres_dat <- data.frame(
  soil_wv1500 = pres_val,
  presence = 1L
)

# Generate random background points. How many background points do we want?
set.seed(42)
bg_xy <- randomPoints(soil_raster, n = 10000)

# Extract predictor values at background points using terra::extract. 
bg_val <- raster::extract(soil_raster, bg_xy)
bg_dat <- data.frame(
  soil_wv1500 = bg_val,
  presence = 0L
)

# Combine presence and absence data.
sdm_data <- rbind(pres_dat, bg_dat)

####CHECKS before cleaning
cat("\n--- Missing values in presence rows, by column ---\n",
    file = stderr())

cat(
  capture.output(
    colSums(is.na(
      sdm_data[sdm_data$presence == 1, , drop = FALSE]
    ))
  ),
  sep = "\n",
  file = stderr()
)

cat("\n--- First presence rows before cleaning ---\n",
    file = stderr())

cat(
  capture.output(
    head(sdm_data[sdm_data$presence == 1, , drop = FALSE])
  ),
  sep = "\n",
  file = stderr()
)

# Remove missing and non-finite predictor values.
sdm_data_clean <- sdm_data[
  is.finite(sdm_data$soil_wv1500),
  ,
  drop = FALSE
]

# Preserve a data frame even with just one predictor.
predictors <- sdm_data_clean[
  ,
  "soil_wv1500",
  drop = FALSE
]

response <- sdm_data_clean$presence

### CHECKS for 0 and 1 in response
cat("\n--- Response counts ---\n", file = stderr())
cat(
  capture.output(table(response, useNA = "ifany")),
  sep = "\n",
  file = stderr()
)

cat("\n--- Before cleaning ---\n", file = stderr())
cat(
  capture.output(table(sdm_data$presence, useNA = "ifany")),
  sep = "\n",
  file = stderr()
)

cat("\n--- After cleaning ---\n", file = stderr())
cat(
  capture.output(table(sdm_data_clean$presence, useNA = "ifany")),
  sep = "\n",
  file = stderr()
)

# Check that both groups remain.
print(table(response))
stopifnot(all(c(0L, 1L) %in% response))


## Maxent modeling

# Fit maxnet model
mx_formula <- maxnet::maxnet.formula(
  p = response,
  data = predictors,
  classes = "default"
)

mx_model <- maxnet::maxnet(
  p = response,
  data = predictors,
  f = mx_formula,
  addsamplestobackground = FALSE
)
# Predict habitat suitability (cloglog output) across study region.
# Custom predict function wrapper function.
predict_fun <- function(model, newdata, ...) {
  predict(model, newdata, type = "cloglog", ...)
}

# Can make data courser to try to run faster
#bioclim_coarse <- aggregate(bioclim_data, fact = 2)  # 2x coarser in each dimension

#Predict habitat suitability for current climate over entire raster extent.
suitability_current <- raster::predict(soil_raster, mx_model, fun = predict_fun, na.rm = TRUE)

#### Write rasters ####
##add this code###
# create Output directory
raster_dir <- "/project/samc/ashleyh/results/rasters"

# Save current suitability
terra::writeRaster(
  suitability_current,
  file.path(raster_dir, "Aristolochia_SoilWaterContent1500.tif"),
  overwrite = TRUE
)

# Save fitted MaxEnt model
saveRDS(
  mx_model,
  file.path(raster_dir, "Aristolochia_MaxEnt_SoilWaterContent1500.rds")
)


#### Plot and save SDMs ####

# CHANGE: Plot and save current SDM
pdf("/project/samc/ashleyh/results/Aristolochia_Soil_WaterVolumeContent1500.pdf",
    width = 10, height = 5)

# CHANGE:
plot(
  suitability_current,
  col = colorRampPalette(RColorBrewer::brewer.pal(9, "YlGn"))(255),
  main = "Aristolochia – Current Habitat Suitability - Soil Water Volume Content at 1500 kPa",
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
  x = pres_xy$lon,
  y = pres_xy$lat
)

# Background coordinates
bg_coord <- data.frame(
  x = bg_xy[, 1],
  y = bg_xy[, 2]
)

# Keep the predictor name when extracting a single soil layer
soil_stack <- raster::stack(soil_raster)
names(soil_stack) <- "soil_wv1500"

# Calculate AUC
auc <- dismo::evaluate(
  model = mx_model,
  p = presence_coord,
  a = bg_coord,
  x = soil_stack,
  type = "cloglog"
)

# Reuse the presence predictions for your percentage calculation
current_values <- auc@presence

#### Calculate Percent Suitability — Current and Future ####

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
  summarize_suitability(current_values, "Current")
)

# Print both results in the console
print(suitability_summary)

#### Export ROC Plot with Both Statistics ####

pdf(
  "/project/samc/ashleyh/results/auc/Aristolochia_AUC_SoilWaterContent1500.pdf",
  width = 8,
  height = 6
)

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
    )
  ),
  bty = "n",
  cex = 0.85,
  inset = 0.03
)

dev.off()
