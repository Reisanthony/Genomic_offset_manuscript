# Generalized Dissimilarity Modelling (GDM) for estimating Genomic Offset (GO)

# GDM package
#if (!require("devtools")) install.packages("devtools")
#devtools::install_github("fitzLab-AL/gdm")  

library(sf)    # spatial transformations
library(gdm)   # generalized dissimilarity modelling

# Allele frequency data
load("../genetic_data/clean_allele_frequency_estimates.RData")  

# Climate data: baseline (1961-1990) and current (1991-2020)
load("../climate_data/Average_baseline_and_current_climatedt.RData") 

# Select relevant columns:
# 1: population ID
# 2-4: coordinates and elevation
# 14: Bio10 (mean temp warmest quarter)
# 17: Bio13 (precip wettest month)
# 19: Bio15 (precip seasonality)
climdat_clean <- climatedt_1961_1990_scaled[, c(1, 2, 3, 4, 14, 17, 19)]

# Bioclimatic predictors
clim_vars <- colnames(climdat_clean)[5:7]

# Baseline and current climate matrices
clim_baseline <- climdat_clean[, clim_vars]
clim_current  <- climatedt_1991_2020_scaled[, clim_vars]

# Extract real coordinates (population ID, longitude, latitude)
real_coords <- climatedt_1961_1990[, c("ID", "Longitude", "Latitude")]

# Project coordinates
# Convert site coordinates to projected system for proper calculation of geographic distances in GDM.
coords_sf <- st_as_sf(real_coords, coords = c("Longitude", "Latitude"), crs = 4326)
coords_proj <- st_transform(coords_sf, crs = 5070)  # NAD83 / Conus Albers
coords_proj$Longitude <- st_coordinates(coords_proj)[,1]
coords_proj$Latitude  <- st_coordinates(coords_proj)[,2]
real_coords_proj <- data.frame(Longitude = coords_proj$Longitude,
                               Latitude  = coords_proj$Latitude)
rownames(real_coords_proj) <- coords_proj$ID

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
baypass <- sig_snp_names

# Combine all outlier SNPs
outlier_snps <- unique(c(baypass, lfmm, prda, rda))
length(outlier_snps)

# Non outlier SNPs
non_outlier_snps <- setdiff(loci, outlier_snps)
length(non_outlier_snps)

# Randomly Subsampling non outlier SNPs
# Number of SNPs to sample (1% of total SNPs)
total_snps <- ncol(snp_clean)
n_sample <- round(0.01 * total_snps)
n_sample

# Randomly select SNPs from non-outlier set
set.seed(123)
randSNPs <- sample(non_outlier_snps, n_sample)

# SNP list
SNPs <- randSNPs

# Ensure matching populations between allele frequency and climate data
if (any(rownames(snp_clean) != climdat_clean$ID)) {
  stop("Allele frequency and environmental data do not align.")
}

# Subset allele frequencies to the selected SNP list
if (length(SNPs) > 1) {
  snp_clean <- snp_clean[, match(SNPs, colnames(snp_clean))]
}

# Pairwise FST calculation (Nei & Chesser framework)
P <- as.matrix(snp_clean)
ids <- rownames(P)
Npop <- nrow(P)

# Number of pairwise comparisons
Nx <- (Npop * (Npop - 1)) / 2

# Genome-wide mean FST
fstGw <- rep(NA, Nx)
# 90th percentile FST across loci
fst90 <- rep(NA, Nx)

x <- 1
for (i in 1:(Npop - 1)) {
  for (j in (i + 1):Npop) {
    pbar <- (P[i, ] + P[j, ]) / 2
    Ht <- 2 * pbar * (1 - pbar)
    Hs <- P[i, ] * (1 - P[i, ]) + P[j, ] * (1 - P[j, ])
    fstGw[x] <- mean(as.numeric(Ht - Hs)) / mean(as.numeric(Ht))

    fst <- (as.numeric(Ht - Hs)) / as.numeric(Ht)
    fst90[x] <- quantile(fst, 0.9, na.rm = TRUE)

    x <- x + 1
  }
}
  

# FST distance matrix for GDM
fstMat <- matrix(0, nrow = Npop, ncol = Npop)
# Numeric site IDs required by formatsitepair()
siteID <- 1:Npop
names(siteID) <- ids
rownames(fstMat) <- siteID
colnames(fstMat) <- siteID

x <- 1
for (i in 1:(Npop - 1)) {
  for (j in (i + 1):Npop) {
    fstMat[j, i] <- fstGw[x]
    fstMat[i, j] <- fstGw[x]  # symmetric
    x <- x + 1
  }
}

fst_pair <- as.data.frame(fstMat)
fst_pair$site <- as.numeric(rownames(fst_pair))
fst_pair <- fst_pair[, c("site", setdiff(names(fst_pair), "site"))]

# Prepare predictor table for GDM
clim_baseline$site <- fst_pair$site
coord_clim_baseline <- cbind(real_coords_proj, clim_baseline)

# Format site-pair table for GDM  
sitepair <- formatsitepair(
  bioData  = fst_pair,
  bioFormat= 3,               # FST
  siteColumn = "site",
  XColumn = "Longitude",
  YColumn = "Latitude",
  predData = coord_clim_baseline,
  verbose = TRUE
)

# Fit GDM
gdm_fit <- gdm(data = sitepair, geo = TRUE)

# Plot GDM splines
length(gdm_fit$predictors)  # number of predictors
plot(gdm_fit, plot.layout = c(3,3))

# Extract spline data for further exploration
gdm_splines <- isplineExtract(gdm_fit)
str(gdm_splines)

# Example: plot partial ecological distance for Bio10
plot(gdm_splines$x[,"bio10"],
  gdm_splines$y[,"bio10"],
  lwd = 3,
  type = "l",
  xlab = "Mean temperature of warmest quarter (Bio10)",
  ylab = "Partial ecological distance"
)

plot(gdm_splines$x[,"bio13"],
  gdm_splines$y[,"bio13"],
  lwd = 3,
  type = "l",
  xlab = "Precipitation of the wettest month (Bio13)",
  ylab = "Partial ecological distance"
)


plot(gdm_splines$x[,"bio15"],
  gdm_splines$y[,"bio15"],
  lwd = 3,
  type = "l",
  xlab = "Precipitation seasonality (Bio15)",
  ylab = "Partial ecological distance"
)


# Prepare data for future prediction
curr_clim <- cbind(real_coords_proj, clim_baseline[, !names(clim_baseline) %in% "site"])
fut_clim  <- cbind(real_coords_proj, clim_current)

# Predict genomic offset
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

gdm_changes <- predict_gdm_change(gdm_fit, curr_clim, fut_clim)

# Combine results with population coordinates
gdm_go <- cbind(real_coords, gdm_changes)

cor(gdm_go$Euclidean_Change, gdm_go$Scaled_Turnover)

# Save 
save(sitepair, gdm_fit, gdm_go, file = "gdm_go_non_outlier_small_random_subset.RData")




pdf("FstLycSpc_non_outlier_small_random_subset.pdf", width = 8, height = 10)

par(mfrow = c(5, 3))
par(mar = c(4, 5, 2.5, 0.5))

x <- 1
for (i in 1:(Npop - 1)) {
  for (j in (i + 1):Npop) {

    plot(1, fstGw[x], pch = 19, ylim = c(0, 1), xlim = c(0.5, 1.5), xaxt = "n", 
      xlab = "", ylab = expression(F[ST]), cex.lab = 1.3, cex.axis = 0.9)

    segments(1, fstGw[x], 1, fst90[x])

    title(main = paste(ids[i], " x ", ids[j], sep = ""), cex.main = 1.2)

    text(1, 0.9, round(fstGw[x], 2))

    x <- x + 1
  }
}

dev.off()


