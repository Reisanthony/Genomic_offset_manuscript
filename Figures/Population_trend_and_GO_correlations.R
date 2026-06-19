# Population trend map and correlations across genomic offset metrics 
# and GEA methods for each SNP set

# Packages 
library(sf)             
library(rnaturalearth) 

# Bootstrap function for Spearman correlations
bootstrap_cor <- function(x, y, n_boot = 1000, conf = 0.95) {
  n <- length(x)
  boot_corrs <- numeric(n_boot)
  for (i in 1:n_boot) {
    idx <- sample(1:n, size = n, replace = TRUE)
    boot_corrs[i] <- cor(x[idx], y[idx], method = "spearman", use = "pairwise.complete.obs")
  }
  list(cor = cor(x, y, method = "spearman", use = "pairwise.complete.obs"),
       ci_lower = quantile(boot_corrs, (1 - conf)/2),
       ci_upper = quantile(boot_corrs, 1 - (1 - conf)/2))
}


# Spatial data preparation
# U.S. states as sf object
states <- ne_states(country = "United States of America", returnclass = "sf")
# Western U.S. states
target_states <- c("Wyoming", "Washington", "Montana", "Oregon", "Idaho",
                   "California", "Utah", "Colorado", "Nevada", "Arizona", "New Mexico")
western_states <- states[states$name %in% target_states, ]

# Demographic data from NABA sites
load("../demographic_analysis/lycaeides_naba_beta.RData")
dem <- lc_naba_beta[, c("site", "lat", "long", "beta")]






# Genomic Offset (GO) data 
# name of sites sampled for genomic data
load("../idw/naba_genetic_sites_idw.RData")
site_ids <- gen_output_filtered$site

# SNP set labels
labels <- c(
  "Full SNPs",
  "pRDA SNPs",
  "RDA SNPs",
  "LFMM SNPs",
  "BayPass SNPs",
  "Common SNPs",
  "LSFL SNPs",
  "SSFL SNPs",
  "LSNO SNPs",
  "SSNO SNPs"
)

# Functions to extract genomic offset values

# GDM genomic offset
load_gdm_go <- function(path) {
  load(path)
  gdm_go$Euclidean_Change
}

# RDA genomic offset
load_rda_go <- function(path) {
  load(path)
  rda_go$Global_offset
}

# Residual RDA genomic offset
load_rda_residual <- function(path) {
  load(path)
  rda_residual_current$Global_offset
}


# File paths for genomic offset estimates

# GDM-based genomic offset files
gdm_files <- c(
  "../GO_GDM/gdm_go_full.RData",
  "../GO_GDM/gdm_go_pRDA.RData",
  "../GO_GDM/gdm_go_RDA.RData",
  "../GO_GDM/gdm_go_lfmm.RData",
  "../GO_GDM/gdm_go_baypass.RData",
  "../GO_GDM/gdm_go_common.RData",
  "../GO_GDM/gdm_go_big_random_subset.RData",
  "../GO_GDM/gdm_go_small_random_subset.RData",
  "../GO_GDM/gdm_go_non_outlier_big_random_subset.RData",
  "../GO_GDM/gdm_go_non_outlier_small_random_subset.RData"
)

# RDA-based genomic offset files
rda_files <- c(
  "../GO_RDA/rda_go_full.RData",
  "../GO_RDA/rda_go_pRDA.RData",
  "../GO_RDA/rda_go_RDA.RData",
  "../GO_RDA/rda_go_lfmm.RData",
  "../GO_RDA/rda_go_baypass.RData",
  "../GO_RDA/rda_go_common.RData",
  "../GO_RDA/rda_go_big_random_subset.RData",
  "../GO_RDA/rda_go_small_random_subset.RData",
  "../GO_RDA/rda_go_non_outlier_big_random_subset.RData",
  "../GO_RDA/rda_go_non_outlier_small_random_subset.RData"
)

# Assemble genomic offset estimates
# GDM genomic offset
#GO_GDM <- as.data.frame(sapply(gdm_files, load_gdm_go), col.names = labels, row.names = site_ids)
GO_GDM <- as.data.frame(sapply(gdm_files, load_gdm_go), row.names = site_ids)
colnames(GO_GDM) <- labels

# RDA genomic offset
GO_RDA <- as.data.frame(sapply(rda_files, load_rda_go), row.names = site_ids)
colnames(GO_RDA) <- labels

# Residual RDA genomic offset
Residual_RDA <- as.data.frame(sapply(rda_files, load_rda_residual), row.names = site_ids)
colnames(Residual_RDA) <- labels

# Correlation between genomic offset methods 
# Pairwise method correlations across SNP sets
# Bootstrapped Correlations
gdm_rda_ci <- setNames(lapply(labels, function(lab) bootstrap_cor(GO_GDM[[lab]], GO_RDA[[lab]])), labels)
gdm_res_ci <- setNames(lapply(labels, function(lab) bootstrap_cor(GO_GDM[[lab]], Residual_RDA[[lab]])), labels)
rda_res_ci <- setNames(lapply(labels, function(lab) bootstrap_cor(GO_RDA[[lab]], Residual_RDA[[lab]])), labels)

# Reordered outputs by SNP count
ord <- c("Full SNPs", "RDA SNPs", "pRDA SNPs", "LSFL SNPs", "LSNO SNPs",
         "LFMM SNPs", "BayPass SNPs", "SSFL SNPs", "SSNO SNPs", "Common SNPs")

gdm_rda_ci <- gdm_rda_ci[ord]
gdm_res_ci <- gdm_res_ci[ord]
rda_res_ci <- rda_res_ci[ord]

save(gdm_rda_ci, gdm_res_ci, rda_res_ci, file = "Population_trend_and_GO_correlations.RData")



# Figure
pdf("Population_trend_and_GO_correlations.pdf", width = 12, height = 6)

layout(matrix(2:1, nrow = 1, ncol = 2))
par(family = "Times", las = 1)

# Panel A: Population Trend Map
par(mar = c(4.2, 4, 4, 6)) 

# Color Scale
# Red (#b30000) for declines, Light Grey (#f7f7f7) for stable, Green (#238b45) for increases
cols <- colorRampPalette(c("#b30000", "#f7f7f7", "#238b45"))(100)

# Symmetrically scaled around zero to ensure the neutral color represents 0
max_abs_beta <- max(abs(dem$beta), na.rm = TRUE)
zlim <- c(-max_abs_beta, max_abs_beta)

# Mapped the beta values to the 100 color index
zcol <- cols[cut(dem$beta, breaks = seq(zlim[1], zlim[2], length.out = 101), include.lowest = TRUE)]

# Base map
plot(st_geometry(western_states), col = gray(0.9), border = NA, axes = TRUE)
# State borders
plot(st_geometry(western_states), add = TRUE, col = NA, border = "black", lwd = 0.5)
title("(b) NABA population trends", cex.main = 1.2)

# NABA monitoring sites colored by population trend
points(dem$long, dem$lat, pch = 21, bg = zcol, col = "black", cex = 1.5)

# State labels
state_labels <- data.frame(
  name = c("Arizona", "California", "Colorado", "Idaho", "Montana", "New Mexico", "Nevada", "Oregon", "Utah", "Washington", "Wyoming"),
  lon  = c(-112, -118, -106, -113.5, -109, -106, -116.5, -120, -111, -121, -107),
  lat  = c(35.5, 35, 38.5, 44, 47, 34.5, 40, 43, 39.5, 46.5, 43)
)
text(state_labels$lon, state_labels$lat, labels = state_labels$name, cex = 1.0)

# Custom diverging legend
par(xpd = NA)
usr <- par("usr")
legend_x <- usr[2] + diff(usr[1:2]) * 0.03
legend_y <- seq(usr[3], usr[4], length = 100)

rect(xleft = legend_x, ybottom = legend_y[-length(legend_y)],
     xright = legend_x + diff(usr[1:2]) * 0.035, ytop = legend_y[-1],
     col = cols, border = NA)

# Numeric ticks for the trend intensity     
ticks <- pretty(zlim, 5)
text(x = legend_x + diff(usr[1:2]) * 0.045, y = approx(zlim, usr[3:4], xout = ticks)$y,
     labels = round(ticks, 2), adj = 0, cex = 1.0)
     
# Legend title 
text(x = legend_x, y = usr[4] + diff(usr[3:4]) * 0.02, labels = "Population\nTrend",
     adj = c(0, 0), cex = 1.2, font = 2)

# set clipping to main plot region     
par(xpd = FALSE) # Reset clipping to main plot region

# Panel B: Correlation of GO Methods
par(mar = c(7.5, 4.5, 4, 2)) 
jit <- 0.2

plot(sapply(gdm_rda_ci, `[[`, "cor"), ylim = c(-1, 1), pch = 16, col = "#8B1A1A",
     xaxt = "n", ylab = "Correlation", xlab = "")
     
title("(a) GO consistency", cex.main = 1.2)

# Plot Points and Error Bars
for(i in seq_along(gdm_rda_ci)) {
  # GDM vs RDA CI
  arrows(i, gdm_rda_ci[[i]]$ci_lower, i, gdm_rda_ci[[i]]$ci_upper, code = 3, angle = 90, length = 0.03, col = "#8B1A1A", lwd = 1.5)
  
  # GDM vs Residual correlation and CI
  points(i+jit, gdm_res_ci[[i]]$cor, pch = 17, col = "#F2C94C")
  arrows(i+jit, gdm_res_ci[[i]]$ci_lower, i+jit, gdm_res_ci[[i]]$ci_upper, code = 3, angle = 90, length = 0.03, col = "#F2C94C", lwd = 1.5)
  
  # RDA vs Residual correlation and CI
  points(i-jit, rda_res_ci[[i]]$cor, pch = 15, col = "#3A3A3A")
  arrows(i-jit, rda_res_ci[[i]]$ci_lower, i-jit, rda_res_ci[[i]]$ci_upper, code = 3, angle = 90, length = 0.03, col = "#3A3A3A", lwd = 1.5)
}

axis(1, at = seq_along(gdm_rda_ci), labels = names(gdm_rda_ci), las = 2)
abline(h = 0, lty = 2, col = "grey")

legend("bottomleft", 
      legend = c("RDA C-RONA vs RDA WED", 
                 "RDA WED vs GDM WED", 
                 "RDA C-RONA vs GDM WED"),
       pch = c(15, 16, 17),
       col = c("#3A3A3A", "#8B1A1A", "#F2C94C"), bty = "n")

dev.off()
