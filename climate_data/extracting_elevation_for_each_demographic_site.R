# libraries
library(elevatr)
library(sf)

# Demographic data

# LTREB sites: site ID, longitude, latitude, demographic trend (beta)
load("../demographic_analysis/lycaeides_ltreb_beta.RData")

# NABA sites: site ID, longitude, latitude, demographic trend (beta)
load("../demographic_analysis/lycaeides_naba_beta.RData")

# Combine demographic datasets into a single data frame
dem <- rbind(lc_ltreb_beta, lc_naba_beta[, c(1, 2, 3, 4)])
dem <- dem[!duplicated(dem$site), ]

# Coordinates 
coords <- dem[, c(3, 2)]
colnames(coords) <- c("x", "y")

# Extracting the elevation data 
elev <- get_elev_point(locations = coords, prj = "+proj=longlat +datum=WGS84")
elevation <- elev$elevation
dem$Elevation <- elevation

# file
write.csv(dem, "lycaeides_dem_sites_beta_coordinates_and_elevation.csv", row.names = FALSE)

# For upload to ClimateDT 
# format: ID, Latitude, Longitude, and Elevation
dem_elevation <- dem[, c(1, 2, 3, 5)]
write.csv(dem_elevation, "lycaeides_dem_sites_beta_coordinates_and_elevation_for_climatedt.csv", row.names = FALSE)



