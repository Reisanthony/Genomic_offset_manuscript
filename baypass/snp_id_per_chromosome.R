#   Extract scaffold position identifiers for filtered SNPs used in downstream
#   genotype–environment association (GEA) analyses, grouped by chromosome.

library(data.table)

# Raw SNP allele counts (unfiltered)
# Reference allele counts (ad1) and alternate allele counts (ad2)
ad1_all_chrom <- fread("../genetic_data/allele_depth/ad1_filt_lycpool_allchrom.txt", header = FALSE)
ad2_all_chrom <- fread("../genetic_data/allele_depth/ad2_filt_lycpool_allchrom.txt", header = FALSE)

# Create scaffold identifiers in "scaffold_position" format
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

# Extract numeric scaffold IDs from filtered SNP names
scaffold <- as.numeric(gsub("Scaffold_([0-9]+).*", "\\1", scaffold_names))

# chromosome–scaffold mapping file
chrscaf <- read.csv("Lyc_chromosomes_scaffolds.csv")


final_scaffold_names <- list()


# extract snp names per chromosome
for (i in 1:nrow(chrscaf)) {

  # Identify SNPs on this chromosome
  chind <- which(scaffold == chrscaf$Scaffold[i])
  if (length(chind) > 0) {
    
    ch <- snp_clean[, chind]           
    ch_scaffold_names <- colnames(ch)
    
    message("Processing chromosome ", chrscaf$Chromosome[i], " (scaffold ", chrscaf$Scaffold[i], ")")

    length(ch_scaffold_names)
    head(ch_scaffold_names)
    
    # Replace dots with semicolons to match previous naming
    ch_scaffold_names <- gsub("\\.", ";", ch_scaffold_names)
    
    # Match filtered SNPs with raw allele count data
    # Using only SNPs that have been filtered across population and used for other GEA analysis
    m <- match(ch_scaffold_names, orig_scaffold_names)
    
    # Extract corresponding raw allele depth rows
    ad1_chrom <- as.data.frame(ad1_all_chrom[m, ])    
    
    # Reconstruct scaffold-position identifiers for each SNP 
    chrom_scaffold_names <- paste0(ad1_chrom[, "V1"], "_", trimws(ad1_chrom[, "V2"]))

    
    # Scaffold names of filtered snp for this chromosome
    final_scaffold_names[[chrscaf$Chromosome[i]]] <- chrom_scaffold_names
  
   }
}


# combine the chromosome 21
final_scaffold_names$`21` <- c(final_scaffold_names$`21`, final_scaffold_names$`21B`)
final_scaffold_names$`21B` <- NULL
length(final_scaffold_names)


sum(lengths(final_scaffold_names))
dim(snp_clean)

save(final_scaffold_names, file = "snp_id_per_chromosome.RData")
