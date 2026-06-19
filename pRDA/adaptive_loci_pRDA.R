# PARTIAL REDUNDANCY ANALYSIS (pRDA)
# Based on Capblancq et al. (2018)
# Web references:
#   RDA tutorial: https://github.com/Capblancq/RDA-landscape-genomics
#   rdadapt package: https://landscape-genomics.github.io/rdadapt/
#                    https://landscape-genomics.github.io/rdadapt/articles/vignette_tutorial.html

# Libraries
library(vegan)  
# radapt package from GitHub
# devtools::install_github("landscape-genomics/rdadapt")
library(rdadapt)  # For adaptive locus detection
#library(ggplot2)  

# Genetic data: allele frequency estimates
load("../genetic_data/clean_allele_frequency_estimates.RData")

# Climate/environmental data
load("../climate_data/Average_baseline_and_current_climatedt.RData")
# Bioclimatic variable 10, 15, 13
clim <- climatedt_1961_1990_scaled[, c(1,2, 3, 4, 14, 17, 19)]
climdat_clean <- clim[, c(5:7)]
climate_vars <- colnames(climdat_clean) 

# PCA to assess Population Structure
# PCA in vegan uses the rda() call without any predictors
pc <- rda(snp_clean, scale=TRUE) 

# Scree plot
layout(matrix(1:3, ncol=3))

screeplot(pc)
screeplot(pc, type="lines")
#screeplot(pc, type = "barplot", npcs=10, main="PCA Eigenvalues")

# Number of PCs to account for population structure in RDA
num_pcs <- 3

# First 3 PC scores for all individuals
PCs <- scores(pc, choices=c(1:num_pcs), display="sites", scaling=0)
colnames(PCs) <- paste0("PC", 1:num_pcs)

# Combine environmental data with population structure
env_data <- cbind(climdat_clean, PCs)

# Partial Redundancy Analysis (pRDA)
env_formula <- as.formula(
  paste("snp_clean ~", 
        paste(climate_vars, collapse = " + "), 
        "+ Condition(", paste(colnames(PCs), collapse = " + "), ")")
)
#env_formula <- as.formula(paste("snp_clean ~", paste(climate, collapse = " + "), "+ Condition(",paste(c(pc_structure), collapse = " + "),")"))

# Run RDA
RDA_env <- rda(env_formula, env_data)

# Scree plot 
# Variance explained by each RDA axis
prop_var <- summary(RDA_env)$cont$importance[2, ]  # proportion of variance
perc_var <- round(prop_var * 100, 1)               # convert to percentage
# Create labels like "0.17 (16.6%)"
labels <- paste0(round(prop_var, 2), " (", perc_var, "%)")

# Plot variance explained by all axes
barplot(prop_var,
        names.arg = labels,
        las = 2,
        main = "Variance Explained by RDA Axes",
        ylab = "Proportion of variance",
        col = "skyblue")
        
# Constrained axes only (RDA)
screeplot(RDA_env, main = "Eigenvalues of Constrained Axes")

constrained_axes <- prop_var[grep("^RDA", names(prop_var))]
perc_constrained <- round(constrained_axes * 100, 1)
labels_constrained <- paste0(round(constrained_axes, 2), " (", perc_constrained, "%)")

barplot(constrained_axes,
        names.arg = labels_constrained,
        las = 2,
        main = "Constrained axes (RDA) Variance",
        ylab = "Proportion of variance",
        col = "lightgreen")

# screeplot(RDA_env, main="Eigenvalues of constrained axes")

# Identifying adaptive loci with rdadapt package
# Looking at the proportion of variance explained by each RDA axis 
# I decided to use the first two axes 
# Outliers are identified based on their extremeness along a distribution of Mahalanobis distances
# estimated between each locus and the center of the RDA space using a certain number of axes (K).

# Run rdadapt using first 2 RDA axes (K = 2)
rdadapt_env <- rdadapt(RDA_env, K = 2)

# Structure of the output
str(rdadapt_env)

# p-values and q-values (FDR-adjusted)
head(rdadapt_env$p.values)
head(rdadapt_env$q.values)

# Correct for Multiple Testing
fdr_threshold <- 0.05
#padj <- p.adjust(as.vector(as.matrix(rdadapt_env$p.values)), method = "BH")

# SNPs
df <- data.frame(
  SNP_index = 1:length(rdadapt_env$q.values),
  SNP_name = colnames(snp_clean),
  p_adj = rdadapt_env$q.values,  
  p_value = rdadapt_env$p.values
)

# QQ-Plot of p-values distribution
qqplot(
  rexp(length(df$p_value), rate = log(10)),
  -log10(df$p_value),
  xlab = "Expected quantile",
  ylab = "-log10(p-value)",
  pch = 19,
  cex = 0.4,
  main = "QQ-Plot of pRDA p-values"
)
abline(0, 1, col = "red")

# Which SNPs are significantly associated to any climatic variable
sig_snp_indices <- which(df$p_adj < fdr_threshold)

# Number of significant SNPs
num_sig_snps <- length(sig_snp_indices)
num_sig_snps

# Scaffold names of significant SNPs
sig_snp_names <- df$SNP_name[sig_snp_indices]
sig_snp_names

# Save 
save(df, sig_snp_names, file = "adaptive_loci_pRDA.RData")


