# This script prepares climate data for sites sampled for genomic data

# I use this function to read a ClimateDT output CSV and collapse
# it to one row per site by averaging across the variables:
# coordinates, elevation, and the three bioclim variables
# (mean warm-quarter temperature, precipitation of wettest month,
# and precipitation seasonality).

climdt <- function(txt) {
  clim <- read.csv(txt)

  cols <- c("Longitude", "Latitude", "Elevation", "bio10", "bio13", "bio15")

  aggregate(
    clim[, cols],
    by  = list(ID = clim$ID),
    FUN = mean,
    na.rm = TRUE
  )
}


#  AVERAGE CLIMATE DATA
# Baseline time period (1961-1990)
climatedt_1961_1990 <- climdt("climatedt_1961_1990.csv")
# Current time period (1991-2020)
climatedt_1991_2020 <- climdt("climatedt_1991_2020.csv")



# STANDARDIZE CLIMATE VARIABLES
# Scale Baseline (excluding the ID column, which is column 1)
baseline_scaled <- scale(climatedt_1961_1990[, -1])

# Saved scaling parameters for reproducibility
# This ensures the same centering and scaling are applied to other datasets
center_climatedt_1961_1990 <- attr(baseline_scaled, "scaled:center")
scale_climatedt_1961_1990  <- attr(baseline_scaled, "scaled:scale")

# Reattach ID
climatedt_1961_1990_scaled <- data.frame(ID = climatedt_1961_1990$ID, baseline_scaled)



# Scale Current using Baseline parameters to keep them on the exact same scale
current_scaled <- scale(
  climatedt_1991_2020[, -1], 
  center = center_climatedt_1961_1990, 
  scale  = scale_climatedt_1961_1990
)

# Reattach ID
climatedt_1991_2020_scaled <- data.frame(ID = climatedt_1991_2020$ID, current_scaled)



# CLIMATE DISTANCE
# Multivariate climate distance between baseline (1961–1990)
#  and current (1991–2020) climate conditions for each site sampled for genomic data.

# Climate distance is calculated as the Euclidean distance in standardized
# bioclimatic space and is intended as a climate-only comparator to
# genomic offset estimates.

# Site metadata (coordinate and elevation), baseline and current bioclimatic predictors
bc_climate <- data.frame(
  climatedt_1961_1990[, c("ID", "Longitude", "Latitude", "Elevation")],
  bbio10 = climatedt_1961_1990_scaled$bio10,
  bbio13 = climatedt_1961_1990_scaled$bio13,
  bbio15 = climatedt_1961_1990_scaled$bio15,
  cbio10 = climatedt_1991_2020_scaled$bio10,
  cbio13 = climatedt_1991_2020_scaled$bio13,
  cbio15 = climatedt_1991_2020_scaled$bio15
)

# Compute Euclidean distance in standardized bioclimatic space
bc_climate$euclid_dist <- sqrt(
  (bc_climate$bbio10 - bc_climate$cbio10)^2 +
  (bc_climate$bbio13 - bc_climate$cbio13)^2 +
  (bc_climate$bbio15 - bc_climate$cbio15)^2
)

# SAVE 
save(
  climatedt_1961_1990, climatedt_1991_2020,
  climatedt_1961_1990_scaled, climatedt_1991_2020_scaled,
  scale_climatedt_1961_1990, center_climatedt_1961_1990, 
  bc_climate,
  file = "Average_baseline_and_current_climatedt.RData"
)
