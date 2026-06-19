# Redundancy Analysis (RDA) for estimating Genomic Offset (GO)

library(vegan)

# Allele frequency data (snp_clean)
load("../genetic_data/clean_allele_frequency_estimates.RData")

# Baseline and current climate data
load("../climate_data/Average_baseline_and_current_climatedt.RData")

# Select columns:
#   - 1: population ID
#   - 2–4: coordinates and elevation
#   - 14: Bio10 (mean temperature of warmest quarter)
#   - 17: Bio13 (precipitation of wettest month)
#   - 19: Bio15 (precipitation seasonality)
climdat_clean <- climatedt_1961_1990_scaled[, c(1, 2, 3, 4, 14, 17, 19)]

# Climate predictor variable names (only the bioclimatic variables)
vars             <- colnames(climdat_clean)[5:7]

# Baseline (1961–1990) and current (1991–2020) climate matrices
climdat_baseline <- climdat_clean[, vars]
climdat_current  <- climatedt_1991_2020_scaled[, vars]


# SNP selection 
# All SNP IDs
loci <- colnames(snp_clean)

# Load Adaptive SNPs from Multiple Methods
# LFMM-identified SNPs
load("../lfmm/adaptive_loci_LFMM.RData")    # produces sig_snp_names
lfmm <- sig_snp_names

# pRDA-identified SNPs
load("../pRDA/adaptive_loci_pRDA.RData")    # produces sig_snp_names
prda <- sig_snp_names

# RDA-identified SNPs
load("../RDA/adaptive_loci_RDA.RData")      # produces sig_snp_names
rda <- sig_snp_names

# BayPass-identified SNPs
load("../baypass/adaptive_loci/adaptive_loci_baypass.RData")  # produces sig_snp_names
sig_snp_names <- gsub(";", ".", sig_snp_names)
length(sig_snp_names)
baypass <- sig_snp_names

# Combine all outlier SNPs
outlier_snps <- unique(c(baypass, lfmm, prda, rda))
length(outlier_snps)

# Non outlier SNPs
non_outlier_snps <- setdiff(loci, outlier_snps)
length(non_outlier_snps)

# Randomly Subsampling non outlier SNPs
# Number of SNPs to randomly sample (1% of total SNPs)
total_snps <- ncol(snp_clean)
n_sample <- round(0.01 * total_snps)
n_sample

# Randomly select SNPs from non-outlier set
set.seed(123)
randSNPs <- sample(non_outlier_snps, n_sample)

# SNP list
SNPs <- randSNPs





# Ensure populations align between allele frequency and climate data
if (any(rownames(snp_clean) != climdat_clean$ID)) {
  stop("Allele frequency and environmental data do not align.")
}

# Subset allele frequencies to the adaptive SNP list
if (length(SNPs) > 1) {
  snp_clean <- snp_clean[, match(SNPs, colnames(snp_clean))]
}

# Fit RDA on baseline climate
formula          <- as.formula(paste("snp_clean ~", paste(vars, collapse = " + ")))
rda_fit_baseline <- rda(formula, climdat_baseline)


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


# Run genomic offset function for baseline climate
current_offset <- genomic_offset(
  RDA      = rda_fit_baseline,
  K        = 2,
  env_pres = climdat_baseline,
  env_fut  = climdat_current,
  method   = "predict"
)

# GO estimates for each population
rda_go <- data.frame(
  lon           = climdat_clean$Longitude,
  lat           = climdat_clean$Latitude,
  Global_offset = current_offset$Proj_offset_global
)

# Estimate C-RONA (Current Risk of Non-Adaptation) Using RDA Residuals
# Fit RDA on current climate
formula <- as.formula(paste("snp_clean ~", paste(vars, collapse = " + ")))
rda_fit_current <- rda(formula, climdat_current)

# Mean absolute residual per population as C-RONA estimate
residual    <- abs(residuals(rda_fit_current, type = "response"))
residual_go <- apply(residual, 1, mean)

rda_residual_current <- data.frame(
  lon           = climdat_clean$Longitude,
  lat           = climdat_clean$Latitude,
  Global_offset = residual_go
)


# Save 
save(
  rda_fit_baseline,
  rda_go,
  rda_fit_current,
  rda_residual_current,
  file = "rda_go_non_outlier_small_random_subset.RData"
)
