# This script prepares climate data for NABA sites, ensuring that 
# all climate variables are standardized using scaling parameters
# derived from sites sampled for genomic data.

# This guarantees consistency with the climate data used to fit
# Genotype–Environment Association (GEA) models.

# Scaling parameters used for sites sampled for genomic data
# Load climate data for sites sampled for genomic data to get scaling parameters
load("Average_baseline_and_current_climatedt.RData")

# Exclude LTREB sites
ltreb <- c("Castle Peak", "Donner Pass", "Lang Crossing", "Sierra Valley")

# AGGREGATION FUNCTION FOR NABA SITES

# Reads CSV, removes excluded sites, and averages climate variables across years
climdt <- function(txt, exclude) {
  clim <- read.csv(txt)
  
  # Exclude ltreb sites
  clim <- clim[!(clim$ID %in% exclude), ]
  
  cols <- c("Longitude", "Latitude", "Elevation", "bio10", "bio13", "bio15")

  aggregate(
    clim[, cols],
    by  = list(ID = clim$ID),
    FUN = mean,
    na.rm = TRUE
  )
}


# AVERAGE CLIMATE DATA
climatedt_1961_1990 <- climdt("demographic_data_climatedt_1961_1990.csv", ltreb)
climatedt_1991_2020 <- climdt("demographic_data_climatedt_1991_2020.csv", ltreb)


# APPLY SCALING PARAMETERS USED FOR SITES SAMPLED FOR GENOMIC DATA
# variables to scale
vars <- c("Longitude", "Latitude", "Elevation", "bio10", "bio13", "bio15")

# Scaling parameters from sites sampled for genomic data
center <- center_climatedt_1961_1990[vars]
scale  <- scale_climatedt_1961_1990[vars]

# Scale baseline NABA climate data
climatedt_1961_1990_scaled <- data.frame(
  ID = climatedt_1961_1990$ID,
  scale(climatedt_1961_1990[, vars], center = center, scale = scale)
)

# Scale current NABA climate data
climatedt_1991_2020_scaled <- data.frame(
  ID = climatedt_1991_2020$ID,
  scale(climatedt_1991_2020[, vars], center = center, scale = scale)
)




# CLIMATE DISTANCE
# Multivariate climate distance between baseline (1961–1990)
#  and current (1991–2020) climate conditions for NABA sites.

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
  bc_climate, 
  file = "demographic_data_average_baseline_and_current_climatedt.RData"
)

