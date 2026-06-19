
# This script performs Generalized Dissimilarity Modelling (GDM)-based
# estimation of Genomic Offset (GO) for all demographic sites.

# The GDM model was previously fitted using data from sites with genomic data.

# LIBRARIES

# Spatial transformations
library(sf)

# Generalized dissimilarity modelling
library(gdm)

# Functiin for predictin Genomic Offset using GDM
predict_gdm_change <- function(gdm_model, env_curr, env_future) {
  
  # Transform predictors using GDM splines
  trans_curr   <- gdm.transform(gdm_model, env_curr)
  trans_future <- gdm.transform(gdm_model, env_future)
  
  # Euclidean distance in GDM-transformed space
  euclidean_change <- sqrt(rowSums((trans_curr - trans_future)^2))
  
  # Standardized turnover (0-1 scale)

  scaled_turnover <- 1 - exp(-rowSums(abs(trans_curr - trans_future)))
  
  # Combine results
  result <- data.frame(
    Euclidean_Change = euclidean_change,
    Scaled_Turnover  = scaled_turnover
  )
  
  return(result)
}


# LOAD CLIMATE DATA FOR DEMOGRAPHIC SITES
load("../climate_data/demographic_data_average_baseline_and_current_climatedt.RData") 
# Use baseline standardized climate as reference
climdat_clean <- climatedt_1961_1990_scaled
# Select bioclimatic predictors used in GDM
clim_vars <- colnames(climdat_clean)[5:7]

# Baseline and current climate matrices
clim_baseline <- climdat_clean[, clim_vars]
clim_current  <- climatedt_1991_2020_scaled[, clim_vars]

# Extract population ID and geographic coordinates
real_coords <- climatedt_1961_1990[, c("ID", "Longitude", "Latitude")]


# PROJECT COORDINATES FOR GDM CALCULATIONS

# Convert geographic coordinates (lon/lat) to projected CRS for proper distance calculations
coords_sf <- st_as_sf(real_coords, coords = c("Longitude", "Latitude"), crs = 4326)

# Project to NAD83 / Conus Albers (EPSG:5070)
coords_proj <- st_transform(coords_sf, crs = 5070)

# Extract projected coordinates
coords_proj$Longitude <- st_coordinates(coords_proj)[,1]
coords_proj$Latitude  <- st_coordinates(coords_proj)[,2]

real_coords_proj <- data.frame(
  Longitude = coords_proj$Longitude,
  Latitude  = coords_proj$Latitude
)

# PREPARE CLIMATE DATA FOR PREDICTION

# Combine coordinates with climate predictors for GDM input
curr_clim <- cbind(real_coords_proj, clim_baseline)
fut_clim  <- cbind(real_coords_proj, clim_current)


# LOAD FITTED GDM MODEL

load("../GO_GDM/gdm_go_non_outlier_small_random_subset.RData")


# PREDICT GENOMIC OFFSET USING GDM

gdm_changes <- predict_gdm_change(
  gdm_model = gdm_fit,
  env_curr  = curr_clim,
  env_future = fut_clim
)



# COMBINE RESULTS WITH POPULATION COORDINATES
gdm_go <- cbind(real_coords, gdm_changes)

# Correlation between Euclidean and scaled turnover metrics
cor(gdm_go$Euclidean_Change, gdm_go$Scaled_Turnover)

# SAVE GDM MODEL AND GENOMIC OFFSET RESULTS

save(
  gdm_fit,
  gdm_go,
  file = "demographic_data_gdm_go_non_outlier_small_random_subset.RData"
)



