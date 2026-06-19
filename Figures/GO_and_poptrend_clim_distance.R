# GO & Population Trend vs Climate Distance Correlations

# Labels and functions

# SNP set labels
labels <- c("Full SNPs", "pRDA SNPs", "RDA SNPs", "LFMM SNPs", "BayPass SNPs", 
            "Common SNPs", "LSFL SNPs", "SSFL SNPs", "LSNO SNPs", "SSNO SNPs")

# order by number of SNP 
ord <- c("Full SNPs", "RDA SNPs", "pRDA SNPs", "LSFL SNPs", "LSNO SNPs",
         "LFMM SNPs", "BayPass SNPs", "SSFL SNPs", "SSNO SNPs", "Common SNPs")

# Bootstrap function for Spearman correlation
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

# Plot function
plot_go_correlations <- function(cors_gdm, cors_rda, cors_res = NULL, cors_euclid, title_text, show_legend = FALSE) {
  jit <- 0.2
  
  # Combined all lower and upper confidence interval for ylim
  all_lower <- c(sapply(cors_gdm, `[[`, "ci_lower"), sapply(cors_rda, `[[`, "ci_lower"), cors_euclid$ci_lower)
  all_upper <- c(sapply(cors_gdm, `[[`, "ci_upper"), sapply(cors_rda, `[[`, "ci_upper"), cors_euclid$ci_upper)
  
  # To allow for demographic sites where we dont have RONA
  if (!is.null(cors_res)) {
    all_lower <- c(all_lower, sapply(cors_res, `[[`, "ci_lower"))
    all_upper <- c(all_upper, sapply(cors_res, `[[`, "ci_upper"))
  }
  
  plot(sapply(cors_gdm, `[[`, "cor"), ylab = "Correlation", xlab = "", pch = 16, col = "#0072B2", 
       xaxt = "n", ylim = range(all_lower, all_upper, na.rm = TRUE))
  
  # Points and error bars
  for(i in seq_along(cors_gdm)) {
    # GDM
    arrows(i, cors_gdm[[i]]$ci_lower, i, cors_gdm[[i]]$ci_upper, code = 3, angle = 90, length = 0.03, col = "#0072B2", lwd = 1.5)
    
    # RDA
    points(i-jit, cors_rda[[i]]$cor, pch = 17, col = "#E69F00")
    arrows(i-jit, cors_rda[[i]]$ci_lower, i-jit, cors_rda[[i]]$ci_upper, code = 3, angle = 90, length = 0.03, col = "#E69F00", lwd = 1.5)
    
    # RONA
    # To allow for demographic sites where we dont have RONA i used if statement here 
    if (!is.null(cors_res)) {
      points(i+jit, cors_res[[i]]$cor, pch = 15, col = "#009E73")
      arrows(i+jit, cors_res[[i]]$ci_lower, i+jit, cors_res[[i]]$ci_upper, code = 3, angle = 90, length = 0.03, col = "#009E73", lwd = 1.5)
    }
  }
  
  # Euclidean climate distance as a horizontal line
  abline(h = cors_euclid$cor, col = "#CC79A7", lwd = 2)
  
  # Reference line and axes
  axis(1, at = seq_along(cors_gdm), labels = names(cors_gdm), las = 2)
  abline(h = 0, lty = 2, col = "grey")
  title(title_text, cex.main = 1.4)
  
  # Legend 
  if (show_legend) {
    par(xpd = NA)
    usr <- par("usr")
    legend(x = usr[2] + 0.4, y = mean(usr[3:4]) + 0.05, 
           legend = c("RDA WED", "GDM WED", "RDA C-RONA", "Climate distance"),
           pch = c(17, 16, 15, NA), col = c("#E69F00", "#0072B2", "#009E73", "#CC79A7"),
           lty = c(NA, NA, NA, 1), bty = "O", xjust = 0, yjust = 0.5)
    par(xpd = FALSE)
  }
}



# Plots
pdf("GO_and_poptrend_clim_distance.pdf", width = 12, height = 6)
par(mar = c(7.5, 4.5, 2, 8.5), family = "Times")
layout(matrix(c(1, 2), 1, 2))

# Panel A: Sites sampled for genomic data 
# Load Data
# Population trends for the subset of sites sampled for genomic data 
# where trends were estimated using IDW
load("../idw/naba_genetic_sites_idw.RData")
beta_gen <- gen_output_filtered$predicted_beta
dem_ids_gen <- gen_output_filtered$site

# All sites sampled for genomic data 
load("../climate_data/Average_baseline_and_current_climatedt.RData")
site_ids_gen <- climatedt_1961_1990_scaled$ID

# File paths for genomic offset estimates
# GDM-based genomic offset files
gdm_files_gen <- c(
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
rda_files_gen <- c(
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


# GO Matrices
# GDM genomic offset
# Also subset only sites where trends were estimated using IDW
GO_GDM_gen <- as.data.frame(sapply(gdm_files_gen, load_gdm_go), row.names = site_ids_gen)[dem_ids_gen, ]
# RDA genomic offset
GO_RDA_gen <- as.data.frame(sapply(rda_files_gen, load_rda_go), row.names = site_ids_gen)[dem_ids_gen, ]
# Residual RDA genomic offset
Residual_RDA_gen <- as.data.frame(sapply(rda_files_gen, load_rda_residual), row.names = site_ids_gen)[dem_ids_gen, ]

colnames(GO_GDM_gen) <- colnames(GO_RDA_gen) <- colnames(Residual_RDA_gen) <- labels

# Bootstrapped Correlations
# Ordered by SNP set size
cors_gdm_ci_gen <- setNames(lapply(GO_GDM_gen, function(x) bootstrap_cor(beta_gen, x)), labels)[ord]
cors_rda_ci_gen <- setNames(lapply(GO_RDA_gen, function(x) bootstrap_cor(beta_gen, x)), labels)[ord]
cors_res_ci_gen <- setNames(lapply(Residual_RDA_gen, function(x) bootstrap_cor(beta_gen, x)), labels)[ord]

# Climate Distance
bc_climate_gen <- bc_climate[bc_climate$ID %in% dem_ids_gen, ]
cors_euclid_dist_gen <- bootstrap_cor(beta_gen, bc_climate_gen$euclid_dist)

save(cors_gdm_ci_gen, cors_rda_ci_gen, cors_res_ci_gen, cors_euclid_dist_gen, file = "GO_and_poptrend_clim_distance_genomic.RData")

# Panel A
plot_go_correlations(cors_gdm_ci_gen, cors_rda_ci_gen, cors_res_ci_gen, cors_euclid_dist_gen, "(a) Genomic sites", show_legend = TRUE)


# Panel B: NABA sites
# Load Data
# Site population trend
load("../demographic_analysis/lycaeides_naba_beta.RData")
dem <- lc_naba_beta[, c("site", "long", "lat", "beta")]

load("../climate_data/demographic_data_average_baseline_and_current_climatedt.RData")
dembeta <- cbind(climatedt_1961_1990, Beta = dem$beta)

# Population trend coefficients
beta_dem <- dembeta$Beta
site_ids_dem <- dembeta$ID

# File paths for genomic offset estimates

# GDM-based genomic offset files
gdm_files_dem <- c(
  "../GO_GDM_DEMOGRAPHIC/demographic_data_gdm_go_full.RData",
  "../GO_GDM_DEMOGRAPHIC/demographic_data_gdm_go_pRDA.RData",
  "../GO_GDM_DEMOGRAPHIC/demographic_data_gdm_go_RDA.RData",
  "../GO_GDM_DEMOGRAPHIC/demographic_data_gdm_go_lfmm.RData",
  "../GO_GDM_DEMOGRAPHIC/demographic_data_gdm_go_baypass.RData",
  "../GO_GDM_DEMOGRAPHIC/demographic_data_gdm_go_common.RData",
  "../GO_GDM_DEMOGRAPHIC/demographic_data_gdm_go_big_random_subset.RData",
  "../GO_GDM_DEMOGRAPHIC/demographic_data_gdm_go_small_random_subset.RData",
  "../GO_GDM_DEMOGRAPHIC/demographic_data_gdm_go_non_outlier_big_random_subset.RData",
  "../GO_GDM_DEMOGRAPHIC/demographic_data_gdm_go_non_outlier_small_random_subset.RData"
)


# RDA-based genomic offset files
rda_files_dem <- c(
  "../GO_RDA_DEMOGRAPHIC/demographic_data_rda_go_full.RData",
  "../GO_RDA_DEMOGRAPHIC/demographic_data_rda_go_pRDA.RData",
  "../GO_RDA_DEMOGRAPHIC/demographic_data_rda_go_RDA.RData",
  "../GO_RDA_DEMOGRAPHIC/demographic_data_rda_go_lfmm.RData",
  "../GO_RDA_DEMOGRAPHIC/demographic_data_rda_go_baypass.RData",
  "../GO_RDA_DEMOGRAPHIC/demographic_data_rda_go_common.RData",
  "../GO_RDA_DEMOGRAPHIC/demographic_data_rda_go_big_random_subset.RData",
  "../GO_RDA_DEMOGRAPHIC/demographic_data_rda_go_small_random_subset.RData",
  "../GO_RDA_DEMOGRAPHIC/demographic_data_rda_go_non_outlier_big_random_subset.RData",
  "../GO_RDA_DEMOGRAPHIC/demographic_data_rda_go_non_outlier_small_random_subset.RData"
)

# GO Matrices
# GDM genomic offset
GO_GDM_dem <- as.data.frame(sapply(gdm_files_dem, load_gdm_go), row.names = site_ids_dem)
# RDA genomic offset
GO_RDA_dem <- as.data.frame(sapply(rda_files_dem, load_rda_go), row.names = site_ids_dem)
colnames(GO_GDM_dem) <- colnames(GO_RDA_dem) <- labels

# Bootstrapped Correlations
# Ordered by SNP set size
cors_gdm_ci_dem <- setNames(lapply(GO_GDM_dem, function(x) bootstrap_cor(beta_dem, x)), labels)[ord]
cors_rda_ci_dem <- setNames(lapply(GO_RDA_dem, function(x) bootstrap_cor(beta_dem, x)), labels)[ord]

# Climate Distance
cors_euclid_dist_dem <- bootstrap_cor(beta_dem, bc_climate$euclid_dist) 

save(cors_gdm_ci_dem, cors_rda_ci_dem, cors_euclid_dist_dem, file = "GO_and_poptrend_clim_distance_NABA.RData")

# Panel B 
plot_go_correlations(cors_gdm_ci_dem, cors_rda_ci_dem, cors_res = NULL, cors_euclid_dist_dem, "(b) NABA sites", show_legend = FALSE)

dev.off()
