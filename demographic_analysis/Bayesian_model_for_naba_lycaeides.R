# R script to run hierarchical models for NABA butterfly data
# Load  libraries

library(rstan)       
rstan_options(auto_write = TRUE)                    
options(mc.cores = parallel::detectCores())         
library(maps)       

# Helper function
# Standardize a numeric vector: mean = 0, sd = 1
stand <- function(x = NA) {
  (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}

# Preprocess NABA data
naba <- read.csv("fourthData.csv", header = TRUE)

# NABA doesn't add zeros when they don't find a species at a site during a visit.
# so i added zeros to years where they visited but didn't count(find) that species at that

# Fill in zero counts for species not observed in a visited year
fullnaba <- data.frame()

for (i in 1:length(unique(naba$site))) {
  site_data <- naba[naba$site %in% unique(naba$site)[i],]
  visited_years <- unique(site_data$year)
  site_species <- unique(site_data$sp)

  # Expand grid over visited years and observed species
  expanded <- expand.grid(site = unique(naba$site)[i], sp   = site_species, year = visited_years)

  combined <- merge(expanded, site_data, by = c("site", "sp", "year"), all.x = TRUE)

  # Fill site-year constant variables (lat/long, date, etc.)
  cstvar <- c("fullDate", "state", "lat", "long", "hours", "date")

  for (j in 1:length(cstvar)) {
    v <- cstvar[j]
    combined[[v]] <- ave(combined[[v]], combined$site, combined$year, FUN = function(x) x[!is.na(x)][1])
  }

  # Replace missing counts with 0 (true non-detections)
  combined$count[is.na(combined$count)] <- 0

  # Append to full dataset
  fullnaba <- rbind(fullnaba, combined)
}

fullnaba$site <- as.character(fullnaba$site)

# Filter for Lycaeides
fullnaba <- fullnaba[fullnaba$sp %in% c("Lycaeides idas", "Lycaeides melissa"), ]

# Remove sites monitored < 10 years
#site_years <- sapply(unique(fullnaba$site), function(s) length(unique(fullnaba$year[fullnaba$site == s])))
#mima <- data.frame(site = names(site_years), n_years = as.numeric(site_years))
mima<- matrix(NA, length(unique(fullnaba$site)), 2)
for (i in 1:length(unique(fullnaba$site))){
  sit <- fullnaba[fullnaba$site %in% unique(fullnaba$site)[i], ]
  mima[i,1] <- as.character(unique(sit$site))
  mima[i,2] <- length(unique(sit$year))
}
mima <- as.data.frame(mima)
colnames(mima) <- c("site", "n_years")
mima$n_years <- as.numeric(mima$n_years)
mima
fullnaba <- fullnaba[fullnaba$site %in% mima$site[mima$n_years >= 10], ]

# Using both species as one
# Aggregate counts by site-year
lc_fullnaba <- aggregate(count ~ site + year + fullDate + state + lat + long + hours + date, data = fullnaba, sum, na.rm = TRUE)

# Remove sites with <5 individuals observed in at least 5 years
stKeep <- names(which(tapply(lc_fullnaba$count, lc_fullnaba$site, function(x) sum(x >= 5)) >= 5))
lc_fullnaba <- lc_fullnaba[lc_fullnaba$site %in% stKeep, ]

# Prepare data for Stan
bb <- as.matrix(cbind(stand(lc_fullnaba$year), stand(lc_fullnaba$date), stand(lc_fullnaba$hours)))
D <- list(
  X = bb,
  N = nrow(bb),        
  K = ncol(bb),        
  S = length(unique(lc_fullnaba$site)),
  y = lc_fullnaba$count,
  ss = as.numeric(as.factor(lc_fullnaba$site))
)

# Fit hierarchical model in Stan
fit <- stan("lycaeides_naba_model_fit.stan", data = D, iter = 20000, warmup = 10000)

# Extract and summarize site-level effects
st <- sort(unique(lc_fullnaba$site))
betas <- extract(fit, "beta")[[1]]
all_beta <- apply(betas[,,1], 2, quantile, probs = c(.5, 0.05, 0.95))
beta <- all_beta[1, ]
site_effects <- data.frame(site = st, beta = beta)

# Merge with site coordinates
naba_lc <- unique(lc_fullnaba[, c("lat", "long", "site")])
naba_lc <- naba_lc[!duplicated(naba_lc$site), ]
lc_naba_beta <- merge(naba_lc, site_effects, by = "site")
lc_naba_beta <- merge(lc_naba_beta, mima, by.x = "site", by.y = "site")

# Plot beta vs number of years monitored
plot(lc_naba_beta$n_years, lc_naba_beta$beta,
     xlab = "Number of years monitored",
     ylab = "Regression coefficient",
     pch = 19)
cor(lc_naba_beta$n_years, lc_naba_beta$beta)

# Save 
save(lc_naba_beta, file = "lycaeides_naba_beta.RData")


