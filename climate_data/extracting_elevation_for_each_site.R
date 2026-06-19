# libraries
library(elevatr)  
library(sf)       

# Site information for Lycaeides butterflies
# ID, Name, Taxa, Longitude, Latitude
lycaeides <- read.csv("lycaeides_sites_and_coordinates.csv")

# Coordinates 
coords <- lycaeides[, c(4, 5)] 
colnames(coords) <- c("x", "y")

# Extracting the elevation data 
elev <- get_elev_point(locations = coords, prj = "+proj=longlat +datum=WGS84")
elevation <- elev$elevation  
lycaeides$Elevation <- elevation  

# file
write.csv(lycaeides, "lycaeides_sites_coordinates_and_elevation.csv", row.names = FALSE)

# For upload to ClimateDT 
# format: ID, Latitude, Longitude, and Elevation
lycaeides_elevation <- lycaeides[, c(1, 5, 4, 6)] 
write.csv(lycaeides_elevation, "lycaeides_sites_coordinates_and_elevation_for_climatedt.csv", row.names = FALSE)



