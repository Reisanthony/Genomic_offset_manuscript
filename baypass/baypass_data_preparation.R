# Preparing Data for BayPass
# This script generates:
#   1. Allele count files per chromosome
#   2. Environmental covariates file
#   3. Haploid sample sizes for autosomes and sex chromosomes

library(data.table)
# Preparing allele count data for BayPass
# BayPass requires a matrix with:
#   - One row per SNP
#   - 2 × number_of_populations columns
#   - For each population: column1 = reference allele count, column2 = alternate allele count

# Raw SNP allele counts (unfiltered)
# Reference allele counts (ad1) and alternate allele counts (ad2)
ad1_all_chrom <- fread("../genetic_data/allele_depth/ad1_filt_lycpool_allchrom.txt", header = FALSE)
ad2_all_chrom <- fread("../genetic_data/allele_depth/ad2_filt_lycpool_allchrom.txt", header = FALSE)

# Creating scaffold identifiers in "scaffold_position" format
# Scaffold names
x <- ad2_all_chrom[[1]]       
# Positions (remove whitespace)
y <- trimws(ad2_all_chrom[[2]]) 
# Concatenate scaffold and position
orig_scaffold_names <- paste0(x, "_", y) 
length(orig_scaffold_names)
head(orig_scaffold_names)


# Filtered SNPs used in other GEA analyses
load("../genetic_data/clean_allele_frequency_estimates.RData")
# Filtered SNP IDs
scaffold_names <- colnames(snp_clean)   
length(scaffold_names)
head(scaffold_names)

# Extract numeric scaffold IDs
scaffold <- as.numeric(gsub("Scaffold_([0-9]+).*", "\\1", scaffold_names))

# chromosome–scaffold mapping file
chrscaf <- read.csv("Lyc_chromosomes_scaffolds.csv")


# Prepare allele count file per chromosome
for (i in 1:nrow(chrscaf)) {

  # Identify SNPs on this chromosome
  chind <- which(scaffold == chrscaf$Scaffold[i])
  if (length(chind) > 0) {
    
    ch <- snp_clean[, chind]           
    ch_scaffold_names <- colnames(ch)
    
    message("Processing chromosome/scaffold: ", chrscaf$Scaffold[i])
    length(ch_scaffold_names)
    head(ch_scaffold_names)
    
    # Replace dots with semicolons to match previous naming
    ch_scaffold_names <- gsub("\\.", ";", ch_scaffold_names)
    
    # Match filtered SNPs with raw allele count data
    # Using only SNPs that have been filtered across population and used for other GEA analysis
    m <- match(ch_scaffold_names, orig_scaffold_names)
    
    # Remove first two columns (scaffold name and position)
    # Keep only allele counts
    ad1_chrom <- as.data.frame(ad1_all_chrom[m, -c(1, 2)])
    ad2_chrom <- as.data.frame(ad2_all_chrom[m, -c(1, 2)])
    
    # SNP and population counts
    n_snps <- nrow(ad1_chrom)
    n_pops <- ncol(ad1_chrom)
    
    n_snps
    n_pops
    
    # These values should match the SNP set used in earlier GEA analyses
    nrow(ch) == n_pops
    ncol(ch) == n_snps

    # Combined matrix for BayPass (ref + alt)
    # Matrix with 2× columns: ref1, alt1, ref2, alt2, ...
    combined <- matrix(NA, nrow = n_snps, ncol = 2 * n_pops)
    
    for (j in 1:n_pops) {
      combined[, (2*j) - 1] <- ad1_chrom[, j]  # reference allele counts
      combined[, 2*j]       <- ad2_chrom[, j]  # alternate allele counts
    }
    
    dim(combined)
    
    # BayPass-ready allele count file for this chromosome
    write.table(
      combined,
      file = paste0("baypass_combined_clean_filt_lycpool_", chrscaf$Chromosome[i], ".txt"),
      row.names = FALSE,
      col.names = FALSE,
      quote = FALSE,
      sep = "\t"
    )
  }
}


# Special case: combine chromosome 21 data
data1 <- fread("baypass_combined_clean_filt_lycpool_21B.txt", header = FALSE)
data2 <- fread("baypass_combined_clean_filt_lycpool_21.txt", header = FALSE)
combined <- rbind(data1, data2)

write.table(
  combined,
  file ="baypass_combined_clean_filt_lycpool_21_combined.txt",
  row.names = FALSE,
  col.names = FALSE,
  quote = FALSE,
  sep = "\t"
)


# Preparing environmental covariate data for BayPass
# BayPass requires:
#   - A matrix with one row per environmental variable
#   - One column per population
#   - The order of populations must match the allele count file


# climate/environmental data
load("../climate_data/Average_baseline_and_current_climatedt.RData")

# Bioclimatic variables 10, 13, and 15.
# These variables appear in columns 17, 14, and 19 of the dataset.
# Columns 1–4 are population ID, latitude, longitude and elevation.
clim <- climatedt_1961_1990_scaled[, c(1, 2, 3, 4, 14, 17, 19)]

# Extract only the climate variables
# Correspond to the selected climate variables
climdat_clean <- clim[, 5:7]

# Transpose 
#   - Rows = environmental variables
#   - Columns = populations (matching allele count input)
t_climdat_clean <- t(climdat_clean)

# BayPass-ready environmental covariate file
write.table(
  t_climdat_clean,
  file = "baypass_climdat_clean.txt",
  row.names = FALSE,
  col.names = FALSE,
  quote = FALSE,
  sep = "\t"
)





# Preparing haploid sample sizes for BayPass

# BayPass requires the number of haploid individuals per population.
# This script computes haploid sizes separately for:
#   1. Autosomes
#   2. Sex chromosomes (Z/W system)

# Autosomes: Each individual contributes 2 haploid genomes.
# Sex chromosomes: Males are ZZ, females are ZW.
#   - W chromosome is not aligned to reference genome, so only Z counts for females.
#   - Haploid size differs between males and females.

# Number of individuals pooled in each population
sample_size <- read.csv("Lyc_no_of_sampled_butterflies_per_population.csv")

# Total number of individuals per population
size <- sample_size$nTotal

# Haploid size for autosomes
# Each individual contributes 2 haploid genomes
haploid_size <- size * 2

# Convert vector to a single row for BayPass input
haploid_size <- t(haploid_size)

# Autosome haploid sizes to a text file
write.table(
  haploid_size,
  file = "baypass_autosomes_haploid_size.txt",
  row.names = FALSE,
  col.names = FALSE,
  quote = FALSE,
  sep = "\t"
)


# Haploid size for sex chromosomes (Z)
# Males: ZZ (2 haploid copies)
size_male <- sample_size$nM
haploid_size_male <- size_male * 2

# Females: ZW (1 haploid copy of Z, W is ignored)
size_female <- sample_size$nF
haploid_size_female <- size_female  # only Z counts

# Total haploid size per population for Z chromosome
haploid_size <- haploid_size_male + haploid_size_female

# Convert to a single row for BayPass input
haploid_size <- t(haploid_size)

# Sex chromosome haploid sizes to a text file
write.table(
  haploid_size,
  file = "baypass_sex_chromosomes_haploid_size.txt",
  row.names = FALSE,
  col.names = FALSE,
  quote = FALSE,
  sep = "\t"
)


