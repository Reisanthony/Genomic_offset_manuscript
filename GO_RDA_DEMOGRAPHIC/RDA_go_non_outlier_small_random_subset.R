# This script performs Redundancy Analysis (RDA)-based estimation of
# Genomic Offset (GO) for all demographic sites.


# The RDA model was previously fitted using baseline climate data and
# allele frequency estimates of sites with genetic data.

# Library
library(vegan)

# Compute Genomic Offset using RDA projections
# Function for computing genomic offset from an RDA model
genomic_offset <- function(RDA, K, env_pres, env_fut, method = "canonical") {

  # Use canonical coefficients to define the projection space
  RDA_coef        <- coef(RDA)
  env_pres_scaled <- as.matrix(env_pres[, rownames(RDA_coef)])
  env_fut_scaled  <- as.matrix(env_fut[,  rownames(RDA_coef)])

  if (method == "canonical") {
    RDA_pred_pres <- env_pres_scaled %*% RDA_coef[, 1:K]
    RDA_pred_fut  <- env_fut_scaled  %*% RDA_coef[, 1:K]

  } else if (method == "predict") {
    # Direct prediction via vegan
    RDA_pred_pres <- predict(RDA, newdata = as.data.frame(env_pres_scaled), type = "lc")[, 1:K]
    RDA_pred_fut  <- predict(RDA, newdata = as.data.frame(env_fut_scaled),  type = "lc")[, 1:K]

  } else {
    stop("method must be 'canonical' or 'predict'")
  }

  colnames(RDA_pred_pres) <- colnames(RDA_pred_fut) <- paste0("RDA", 1:K)

  # Per-axis unweighted offsets
  Proj_offset <- abs(RDA_pred_pres - RDA_pred_fut)

  # Axis weights proportional to constrained eigenvalues
  # weights <- RDA$CCA$eig[1:K] / sum(RDA$CCA$eig[1:K])
  weights <- RDA$CCA$eig / sum(RDA$CCA$eig)
  
  
  # Weight projections and compute Euclidean genomic offset
  pres_weighted  <- sweep(RDA_pred_pres, 2, weights, `*`)
  fut_weighted   <- sweep(RDA_pred_fut,  2, weights, `*`)
  global_offset  <- sqrt(rowSums((pres_weighted - fut_weighted)^2))

  return(list(
    Proj_pres          = RDA_pred_pres,
    Proj_fut           = RDA_pred_fut,
    Proj_offset        = Proj_offset,
    Proj_offset_global = global_offset,
    weights            = weights
  ))
}


# CLIMATE DATA FOR DEMOGRAPHIC SITES

# Load standardized baseline and current climate data
load("../climate_data/demographic_data_average_baseline_and_current_climatedt.RData")

# Use baseline standardized climate as reference
climdat_clean <- climatedt_1961_1990_scaled

# Select only bioclimatic predictor variables used in the RDA
vars <- colnames(climdat_clean)[5:7]

# Construct baseline and current climate matrices
climdat_baseline <- climdat_clean[, vars]
climdat_current  <- climatedt_1991_2020_scaled[, vars]

# BASELINE RDA MODEL
load("../GO_RDA/rda_go_non_outlier_small_random_subset.RData")

# COMPUTE GENOMIC OFFSET FOR CURRENT CLIMATE CONDITIONS
current_offset <- genomic_offset(
  RDA      = rda_fit_baseline,
  K        = 2,
  env_pres = climdat_baseline,
  env_fut  = climdat_current,
  method   = "canonical"
)

# GO estimates for each population
rda_go <- data.frame(
  lon           = climdat_clean$Longitude,
  lat           = climdat_clean$Latitude,
  Global_offset = current_offset$Proj_offset_global
)

# Save all RDA models and GO outputs
save(
  rda_fit_baseline,
  rda_go,
  file = "demographic_data_rda_go_non_outlier_small_random_subset.RData"
)


