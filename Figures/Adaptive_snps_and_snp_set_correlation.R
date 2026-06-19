# Distribution of climate associated loci and correlation between 
# Genomic Offset estimated using different SNP sets

# Packages 
library(VennDiagram)
library(gridExtra)
library(grid)
library(ggplot2)
library(ggcorrplot)

# Venn diagram showing overlap of adaptive SNPs identified using four
# different genome–environment association methods

# Adaptive SNPs identified by each method

# LFMM-identified adaptive SNPs
load("../lfmm/adaptive_loci_LFMM.RData")
lfmm <- sig_snp_names

# pRDA-identified adaptive SNPs
load("../pRDA/adaptive_loci_pRDA.RData")
prda <- sig_snp_names

# RDA-identified adaptive SNPs
load("../RDA/adaptive_loci_RDA.RData")
rda <- sig_snp_names

# BayPass-identified adaptive SNPs
# Replace semicolons with periods to ensure consistent SNP naming
load("../baypass/adaptive_loci/adaptive_loci_baypass.RData")
sig_snp_names <- gsub(";", ".", sig_snp_names)
baypass <- sig_snp_names

# Generate Venn Plot
# Color for each method
color <- c("red", "blue", "green", "orange")
venn.plot <- venn.diagram(
  x = list(lfmm, prda, rda, baypass),
  category.names = c("LFMM", "pRDA", "RDA", "BAYPASS"),
  filename = NULL, output = TRUE, col = color,
  fill = rep("white", 4), alpha = 0.5, lty = "solid", 
  cex = 1.0, cat.cex = 1.0, cat.col = color,
  cat.pos = c(-30, 30, 135, -135), cat.dist = c(0.05, 0.05, 0.07, 0.07),
  cat.fontfamily = "Times", fontfamily = "Times"
)

# Wrap Venn diagram as grobs
venn.title <- textGrob("(a) Climate associated loci", gp = gpar(fontfamily = "Times", fontsize = 16))
# Combine title and Venn diagram using arrangeGrob
venn.grob <- arrangeGrob(venn.title, grobTree(venn.plot), ncol = 1, heights = c(0.1, 0.9))




# Correlation between genomic offset (GO) derived using different SNP sets.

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
# Load GDM genomic offset
load_gdm_go <- function(path) {
  load(path)
  gdm_go$Euclidean_Change
}
# Load RDA genomic offset
load_rda_go <- function(path) {
  load(path)
  rda_go$Global_offset
}
# Load residual RDA genomic offset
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

# Extracted genomic offset values, attached column names and generated 
# correlation matrices

# GDM genomic offset
GO_GDM_COR <- cor(sapply(gdm_files, load_gdm_go), method = "spearman")

# RDA genomic offset
GO_RDA_COR <- cor(sapply(rda_files, load_rda_go), method = "spearman")

# Residual RDA genomic offset
Residual_RDA_COR <- cor(sapply(rda_files, load_rda_residual), method = "spearman")

colnames(GO_GDM_COR) <- rownames(GO_GDM_COR) <- labels
colnames(GO_RDA_COR) <- rownames(GO_RDA_COR) <- labels
colnames(Residual_RDA_COR) <- rownames(Residual_RDA_COR) <- labels

# Reordered outputs by SNP count
ord <- c("Full SNPs", "RDA SNPs", "pRDA SNPs", "LSFL SNPs", "LSNO SNPs",
         "LFMM SNPs", "BayPass SNPs", "SSFL SNPs", "SSNO SNPs", "Common SNPs")

GO_GDM_COR <- GO_GDM_COR[ord, ord]
GO_RDA_COR <- GO_RDA_COR[ord, ord]
Residual_RDA_COR <- Residual_RDA_COR[ord, ord]

save(GO_GDM_COR, GO_RDA_COR, Residual_RDA_COR, file = "Adaptive_snps_and_snp_set_correlation.RData")

# Plot Correlograms 

# Custom plotting function to keep code DRY
plot_correlogram <- function(cor_matrix, title_text) {
  ggcorrplot(cor_matrix, 
             type = "upper", 
             lab = TRUE, 
             lab_size = 2.3,
             colors = c("#BB4444", "#FFFFFF", "#4477AA")) +
    ggtitle(title_text) +
    scale_x_discrete(position = "top") +
    theme(
      text = element_text(family = "Times", color = "black"),
      axis.text.x = element_text(angle = 90, hjust = 1, color = "black", size = 14),
      axis.text.y = element_text(color = "black", size = 14),
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.1, size = 16, color = "black"),
      legend.text = element_text(size = 12, color = "black"),
      legend.title = element_text(size = 12, color = "black")
    )
}

gdm.plot <- plot_correlogram(GO_GDM_COR, "(b) GDM WED")
rda.plot <- plot_correlogram(GO_RDA_COR, "(c) RDA WED")
residual.plot <- plot_correlogram(Residual_RDA_COR, "(d) RDA C-RONA")

# PDF Generation 
pdf("Adaptive_snps_and_snp_set_correlation.pdf", height = 8, width = 11)
grid.arrange(venn.grob, gdm.plot, rda.plot, residual.plot, ncol = 2)
dev.off()


