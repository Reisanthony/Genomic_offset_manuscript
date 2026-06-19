# R script to run hierarchical models for LTREB butterfly data
# Load libraries

library(rstan)        
rstan_options(auto_write = TRUE)                    
options(mc.cores = parallel::detectCores())  
library(maps)      

# Helper functions
# Standardize a numeric vector to mean=0, sd=1
stand <- function(x = NA) {
  (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}

# Load LTREB data
dat <- read.csv("Montane_sites_2024_data.csv")

# observations per site
table(dat$site_name)

# Filter for Lycaeides
dat <- dat[dat$genus_species %in% c("Lycaeides hybrid", "Lycaeides idas anna",
  "Lycaeides melissa melissa"), ]

# Remove sites with very few observations 
# Sum presence/absence per site and species
site_species_sums <- tapply(dat$pa, list(dat$site_name, dat$genus_species), sum)

# Keep sites where at least one Lycaeides species observed > 10 times
siteskeep <- names(which(apply(site_species_sums, 1, function(x) any(x > 10))))
dat <- dat[dat$site_name %in% siteskeep, ]

# Dropping Mt Rose, its a new site and has only been visited for a few years
dat <- dat[!(dat$site_name %in% "Mt Rose"), ]

# Donner Pass has both idas and melissa
# melissa was only seen for a few years so i am dropping it
# Keep only Lycaeides idas, set melissa counts to 0
dat$pa[dat$site_name == "Donner Pass" & 
           dat$genus_species == "Lycaeides melissa melissa"] <- 0

# Recalculate species sums after adjustment
site_species_sums <- tapply(dat$pa, list(dat$site_name, dat$genus_species), sum)

# Keep site-species combinations with > 10 observations
keep_combos <- which(site_species_sums > 10, arr.ind = TRUE)
keep_sites <- rownames(site_species_sums)[keep_combos[,1]]
keep_species <- colnames(site_species_sums)[keep_combos[,2]]

# Filter data to only include Lycaeides species at each site
dat <- dat[
  mapply(function(site, species) {
    any(site == keep_sites & species == keep_species)
  }, dat$site_name, dat$genus_species),
]

# Prepare covariates for Stan
bb <- as.matrix(stand(dat$Year))  

# Prepare Stan data list
D <- list(
  X = bb,                              
  N = length(bb),                      
  K = 1,                               
  S = length(unique(dat$site_name)),  
  y = dat$pa,                         
  ss = as.numeric(as.factor(dat$site_name))  
)

# Fit hierarchical model in Stan
fit <- stan("lycaeides_ltreb_model_fit.stan", data = D, iter = 20000, warmup = 10000)




# Extract and summarize site-level effects
st <- unique(dat$site_name)
betas <- extract(fit, "beta")[[1]]
all_beta <- apply(betas, 2, quantile, probs = c(.5, 0.05, 0.95))
beta <- all_beta[1,]
site_effects <- data.frame(site = st, beta = beta)

# Merge with site coordinates
lat <- c(39.3395, 39.3244, 39.3041, 39.32372, 39.5949, 39.3166)
long <- c(-120.3474, -120.3887, -120.6687, -119.9302, -120.3493, -120.8099)
site <- c("Castle Peak", "Donner Pass", "Lang Crossing", "Mt Rose", "Sierra Valley", "Washington")
ltreb <- data.frame(lat, long, site)

lc_ltreb_beta <- merge(ltreb, site_effects, by = "site")
lc_ltreb_beta$lat <- as.numeric(as.character(lc_ltreb_beta$lat))
lc_ltreb_beta$long <- as.numeric(as.character(lc_ltreb_beta$long))
lc_ltreb_beta$beta <- as.numeric(as.character(lc_ltreb_beta$beta))

# Save
save(lc_ltreb_beta, file = "lycaeides_ltreb_beta.RData")

