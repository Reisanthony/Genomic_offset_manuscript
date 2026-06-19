# Variable selection using ordiR2step() in Redundancy Analysis (RDA)

# Package
library(vegan)

# Genetic and climate data 
# snp_clean: allele frequency matrix (populations × SNPs)
load("../genetic_data/clean_allele_frequency_estimates.RData")

# climatedt_1961_1990_scaled: scaled baseline climate dataset
load("Average_baseline_and_current_climatedt.RData")

# Select Bioclimatic variables 1–19 
# These are commonly used environmental predictors
climdat_clean <- climatedt_1961_1990_scaled[, paste0("bio", 1:19)]


# Fit RDA models

# Null model:
#   SNP variation explained by no environmental variables.
#   This forms the baseline for stepwise model selection.
RDA0 <- rda(snp_clean ~ 1, climdat_clean)

# Full model:
#   SNP variation explained by all climate predictors.
#   Used as the upper limit for variable selection.
RDAfull <- rda(snp_clean ~ ., data = climdat_clean)


# Stepwise model selection (forward selection based on adjusted R² and p-value)
# ordiR2step performs constrained ordination model selection by adding
# climate variables one-by-one, optimizing adjusted R² without overfitting.

mod <- ordiR2step(
  RDA0,
  RDAfull,
  Pin = 0.01,
  R2permutations = 1000,
  R2scope = TRUE,
  trace = TRUE
)

# ANOVA-like summary of selected variables
mod$anova

# Save 
save(RDA0, RDAfull, mod, file = "rda_clim_select_bioclim.rdat")

