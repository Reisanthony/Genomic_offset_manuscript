# FIGURE: PCA Scree Plot (A) + RDA Constrained Variance (B)

library(vegan)

# Genomic and climate data
load("../genetic_data/clean_allele_frequency_estimates.RData")
load("../climate_data/Average_baseline_and_current_climatedt.RData")

# Subset climate predictors (BIO10, BIO15, BIO13)
clim          <- climatedt_1961_1990_scaled[, c(1, 2, 3, 4, 14, 17, 19)]
climdat_clean <- clim[, c(5:7)]
climate_vars  <- colnames(climdat_clean)

# PCA — population structure
pc <- rda(snp_clean, scale = TRUE)

eig_vals  <- pc$CA$eig
var_pca   <- eig_vals / sum(eig_vals) * 100   # individual % per PC
cum_pca   <- cumsum(var_pca)                   # cumulative %
n         <- 10                                # PCs to display
var_pca10 <- var_pca[1:n]
cum_pca10 <- cum_pca[1:n]




# RDA — GEA
env_formula <- as.formula(
  paste("snp_clean ~", paste(climate_vars, collapse = " + "))
)
RDA_env <- rda(env_formula, data = climdat_clean)

rda_imp <- summary(RDA_env)$cont$importance
rda_idx <- grep("^RDA", colnames(rda_imp))
rda_var <- rda_imp[2, rda_idx] * 100          # individual % per RDA axis
rda_cum <- cumsum(rda_var)
n_rda   <- length(rda_var)

# Colour palette  
col1   <- "#3A7DC9" # bars to emphasise (retained PC/RDA axes)
col2   <- "#C8D0DA"


# Figure
pdf("PCA_RDA.pdf", width = 10, height = 4.8, pointsize   = 10)
layout(matrix(c(1, 2), nrow = 1, ncol = 2))
par(oma = c(1, 1, 1, 1),
    mar     = c(4.5, 4.5, 2.5, 2.5), 
    mgp     = c(2.8, 0.6, 0),
    tcl     = -0.3,
    las     = 1,
    family = "Times",
    cex     = 1.2,
    cex.axis = 1.2,
    cex.lab  = 1.2)

# PANEL A — PCA SCREE PLOT
# Highlighted PC1–PC3
pca_col <- ifelse(seq_len(n) <= 3, col1, col2)
# Barplot
bp_pca <- barplot(
  var_pca10,
  col       = pca_col,
  border    = NA,
  ylim      = c(0, 18),
  xlab      = "Principal Component",
  ylab      = "Variance Explained (%)",
  names.arg = paste0("PC", 1:n)
)

box()

# Individual % labels above each bar
text(bp_pca, var_pca10 + 0.5,
     labels = paste0(round(var_pca10, 1), "%"), cex = 1)

# Panel label
mtext("a)", side = 3, line = 0.8, adj = 0, font = 2, cex = 1.5)







# PANEL B — RDA CONSTRAINED VARIANCE

# Highlighted RDA1 + RDA2
rda_col <- ifelse(seq_len(n_rda) <= 2, col1, col2)
# Barplot
bp_rda <- barplot(
  rda_var,
  col       = rda_col,
  border    = NA,
  ylim      = c(0, 26),
  xlab      = "RDA Axis",
  ylab      = "Variance Explained (%)",
  names.arg = paste0("RDA", seq_len(n_rda))
)

box()

# Individual % labels above each bar
text(bp_rda, rda_var + 0.5,
     labels = paste0(round(rda_var, 1), "%"), cex = 1)

# Panel label
mtext("b)", side = 3, line = 0.8, adj = 0, font = 2, cex = 1.5)

dev.off()


