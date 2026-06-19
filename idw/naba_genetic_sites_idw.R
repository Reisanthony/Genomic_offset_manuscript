# Inverse distance weighted Interpolation of Demographic Trends to Genetic Sites

# Packages                                              
library(sf)
library(dplyr)
library(gstat)
library(geosphere)
library(corrplot)

# Load Demographic Data                             
# NABA demographic trends
load("../demographic_analysis/lycaeides_naba_beta.RData")

# Site ID, latitude, longitude, beta 
dem <- lc_naba_beta[, 1:4]
# Rename 
colnames(dem)[1:4] <- c("site", "latitude", "longitude", "beta")

cat("Number of demographic sites:", nrow(dem), "\n")



# Sites sampled for genomic data 
load("../climate_data/Average_baseline_and_current_climatedt.RData")

# Site ID, longitude, latitude, elevation
gen <- climatedt_1961_1990[, 1:4]
colnames(gen)[1:4] <- c("site", "longitude", "latitude", "elevation")

cat("Number of genetic sampling sites:", nrow(gen), "\n")




# Compute Geodesic Distance for Filtering
dist_matrix <- distm(
  x = cbind(gen$longitude, gen$latitude),
  y = cbind(dem$longitude, dem$latitude),
  fun = distVincentyEllipsoid
)

# Convert to numeric and km
nearest_dist_km <- apply(dist_matrix, 1, min) / 1000
gen$nearest_dem_km <- nearest_dist_km
summary(nearest_dist_km)

# Filter Genetic Sites by Distance Threshold         
# Keep only genetic sites within 50 km of any demographic site
dist_threshold_km <- 50
gen_filtered <- gen[gen$nearest_dem_km <= dist_threshold_km, ]

cat("Number of genetic sites within", dist_threshold_km,
    "km:", nrow(gen_filtered), "\n")


# Convert to Spatial Objects and project to planar CRS
# Create sf objects in geographic coordinates (WGS84)
dem_sf <- st_as_sf(dem, coords = c("longitude", "latitude"), crs = 4326)
gen_sf_filtered  <- st_as_sf(gen_filtered, coords = c("longitude", "latitude"), crs = 4326)

# Project to EPSG:5070 (CONUS Albers Equal Area - Meters) 
# This ensures gstat calculates true physical distances for the IDW weights
dem_sf_proj <- st_transform(dem_sf, crs = 5070)
gen_sf_proj <- st_transform(gen_sf_filtered, crs = 5070)


# Fit IDW Model and Predict at Filtered Sites 
# IDW model with 5 nearest neighbors and power idp = 2
idw_model_5 <- gstat(
  formula = beta ~ 1,
  locations = dem_sf_proj,
  nmax = 5,
  set = list(idp = 2)
)

# Predict beta at filtered genomic sampling sites
gen_pred_5 <- predict(idw_model_5, newdata = gen_sf_proj)
gen_sf_proj$predicted_beta <- gen_pred_5$var1.pred


# Sensitivity Analysis: Different Numbers of Neighbors
n_neighbors <- 2:10
pred_list <- list()

for (n in n_neighbors) {
  idw_mod <- gstat(
    formula = beta ~ 1,
    locations = dem_sf_proj,
    nmax = n,
    set = list(idp = 2)
  )
  pred_list[[paste0("IDW_", n, "_neighbors")]] <- predict(idw_mod, newdata = gen_sf_proj)$var1.pred
}

# Combine results into a sensitivity table
sensitivity <- data.frame(
  site           = gen_sf_proj$site,
  nearest_dem_km = gen_filtered$nearest_dem_km,
  pred_list
)


cor_matrix <- cor(sensitivity[, -c(1,2)])

# Replace underscores with spaces
colnames(cor_matrix) <- gsub("_", " ", colnames(cor_matrix))
rownames(cor_matrix) <- gsub("_", " ", rownames(cor_matrix))

pdf("naba_IDW_neighbor_sensitivity_corrplot.pdf", width = 6.5, height = 6.5)

corrplot(
  cor_matrix,
  method = "number",
  type = "upper",
  tl.col = "black",
  tl.srt = 45,
  col = "black",
  cl.pos = "n"
)

dev.off()


# Transform back to WGS84
gen_sf_transformed <- st_transform(gen_sf_proj, crs = 4326)

# Extract coordinates
coords <- st_coordinates(gen_sf_transformed)
gen_output_filtered <- st_drop_geometry(gen_sf_transformed)
gen_output_filtered$longitude <- coords[,1]
gen_output_filtered$latitude  <- coords[,2]

head(gen_output_filtered)


# Save      
save(gen_output_filtered, file = "naba_genetic_sites_idw.RData")

