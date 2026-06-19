# LATENT FACTOR MIXED MODEL (LFMM) ANALYSIS
# Web Reference: https://cran.r-project.org/web/packages/lfmm/vignettes/lfmm.html
# LFMM Equation:  Y = X B^T + U V^T + E
#   Y: n×p matrix of observations (n individuals × p response variables)
#   X: n×d matrix of explanatory variables
#   B: p×d matrix of effect sizes
#   U: n×K matrix of latent factors (confounders)
#   V: p×K matrix of loadings for latent factors
#   E: residual error


# Library
# LFMM package from GitHub
# devtools::install_github("bcm-uga/lfmm")
library(lfmm)


# Genetic data: allele frequency estimates
load("../genetic_data/clean_allele_frequency_estimates.RData")
Y <- snp_clean  

# Climate/environmental data
load("../climate_data/Average_baseline_and_current_climatedt.RData")
# Bioclimatic variable 10, 15, 13
clim <- climatedt_1961_1990_scaled[, c(1, 2, 3, 4, 14, 17, 19)]
climdat_clean <- clim[, c(5:7)]
X <- climdat_clean

# PCA to assess population structure
pc <- prcomp(Y, scale. = TRUE)

layout(matrix(1:3, ncol=3))

screeplot(pc)
screeplot(pc, type="lines")

plot(pc$sdev[1:20]^2, xlab = 'PC', ylab = 'Variance explained', 
     main = "PCA scree plot of genetic data")

# Number of latent factors based on PCA inspection)
nopc <- 3  

# Fit LFMM model using ridge regression  i.e, compute B, U, V estimates
mod.lfmm <- lfmm_ridge(
  Y = Y,  
  X = X,  
  K = nopc
)

# Association testing between SNPs and environmental variables
# p-values are calibrated using the genomic inflation factor (GIF)
pv <- lfmm_test(
  Y = Y,
  X = X,
  lfmm = mod.lfmm,
  calibrate = "gif"
)


# Adjust p-values for multiple testing using FDR (Benjamini-Hochberg method).

# significance threshold
fdr <- 0.05  

# Flatten p-values matrix for adjustment
pvalues <- pv$calibrated.pvalue
padj <- p.adjust(as.vector(as.matrix(pvalues)), method = "BH")

# Restore matrix shape
padj <- matrix(padj, nrow = nrow(pvalues), ncol = ncol(pvalues))
rownames(padj) <- rownames(pvalues)
colnames(padj) <- colnames(pvalues)


# QQ-plot for visualizing p-value distribution
qqplot(
  rexp(length(pvalues), rate = log(10)),
  -log10(pvalues),
  xlab = "Expected quantile",
  ylab = "-log10(p-value)",
  pch = 19,
  cex = 0.4,
  main = "QQ-Plot of LFMM p-values"
)
abline(0, 1, col = "red")



# Identify significant SNPs
# SNPs significantly associated with any environmental variable
sig_snp_any <- apply(padj < fdr, 1, any)

# Number of unique significant SNPs
num_sig_snps <- sum(sig_snp_any)
num_sig_snps

# Scaffold names of significant SNPs
sig_snp_names <- rownames(padj)[sig_snp_any]
sig_snp_names

# Save
save(padj, pvalues, sig_snp_names, file = "adaptive_loci_LFMM.RData")



