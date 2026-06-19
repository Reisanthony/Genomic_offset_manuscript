#   Process BayPass outputs from multiple runs, compute 
#   median BF per SNP across runs and identify putatively adaptive SNPs 
#   with Bayes Factor (BF) > 20 dB (strong evidence of selection).


library(data.table)

# Filtered SNP IDs per chromosome
load("../snp_id_per_chromosome.RData") 
chromosomes <- names(final_scaffold_names)

# Compute median Bayes Factor across multiple BayPass runs

for (chr in chromosomes) {
  message("Processing chromosome ", chr)
  
  # BayPass outputs for three independent runs/seeds
  bf_data_1 <- fread(paste0("../baypass_gea_fit/gea_fit_1_baypass_combined_clean_filt_lycpool_", if (chr == "21") paste0(chr, "_combined") else chr, "_summary_betai_reg.out"), header = TRUE)
  bf_data_2 <- fread(paste0("../baypass_gea_fit/gea_fit_2_baypass_combined_clean_filt_lycpool_", if (chr == "21") paste0(chr, "_combined") else chr, "_summary_betai_reg.out"), header = TRUE)
  bf_data_3 <- fread(paste0("../baypass_gea_fit/gea_fit_3_baypass_combined_clean_filt_lycpool_", if (chr == "21") paste0(chr, "_combined") else chr, "_summary_betai_reg.out"), header = TRUE)

  # Convert to matrices and combine into a 3D array [SNP x variable x run]
  bf_array <- array(
    c(as.matrix(bf_data_1), as.matrix(bf_data_2), as.matrix(bf_data_3)), 
    dim = c(nrow(bf_data_1), ncol(bf_data_1), 3)
  )

  # Median across runs
  bf_median_df <- as.data.frame(apply(bf_array, c(1, 2), median))

  # Original column names
  colnames(bf_median_df) <- colnames(bf_data_1)

  # Save median BF per chromosome
  fwrite(bf_median_df, 
    file = paste0("gea_fit_baypass_combined_clean_filt_lycpool_", chr, "_summary_betai_reg.out"), 
    sep = "\t"
  )
}



# Identify outlier SNPs based on Bayes Factor

# BayPass data for all chromosomes
all_bf_data_list <- list()

for (chr in chromosomes) {
  message("Processing chromosome ", chr)
  
  # Mediian BayPass output for this chromosome
  baypass <- paste0("gea_fit_baypass_combined_clean_filt_lycpool_", chr, "_summary_betai_reg.out")  
  bf_data <- fread(baypass, header = TRUE)
  
  # Filtered SNP IDs for this chromosome
  snp_positions <- final_scaffold_names[[chr]]
  
  # Align with BayPass output (3 climatic variables per SNP)
  #bf_data$snp_id <- rep(snp_position, times = 3)
  bf_data[, snp_id := rep(snp_positions, times = 3)]
  
  all_bf_data_list[[chr]] <- bf_data
}

# Combine all chromosomes into a single data frame
all_bf_data <- rbindlist(all_bf_data_list, use.names = TRUE, fill = TRUE)

# Identify outlier SNPs based on Bayes Factor
# Strong evidence threshold: BF > 20 dB (Jeffreys’ scale)
outliers_bf_20 <- all_bf_data[all_bf_data[["BF(dB)"]] > 20]

# SNP with strong evidence of selection
sig_snp_names <- unique(outliers_bf_20$snp_id)


save(all_bf_data, outliers_bf_20, sig_snp_names, file = "adaptive_loci_baypass.RData")
