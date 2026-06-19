# Genomic Data 

# Library
library(data.table)

#Raw SNP data
a1 <- as.data.frame(fread("allele_depth/ad1_filt_lycpool_allchrom.txt", header = FALSE))
a2 <- as.data.frame(fread("allele_depth/ad2_filt_lycpool_allchrom.txt", header = FALSE))

# Scaffold information
# scaffold name and position
scaffold_pos <- a1[, c(1, 2)]

# Only SNP counts (Allele depth)
a1 <- as.matrix(a1[, -c(1, 2)])
a2 <- as.matrix(a2[, -c(1, 2)])

# non-reference allele frequency
# Total allele count
n <- a1 + a2
# Frequency of non-reference allele
p <- a2 / n


# Filter SNPs

# Remove SNPs with any missing data (NA) across populations
has_na <- apply(p, 1, function(x) any(is.na(x)))
p <- p[!has_na, ]
scaffold_pos <- scaffold_pos[!has_na, ]

# Remove SNPs with zero variance across populations
non_zero_var <- apply(p, 1, var) != 0
p <- p[non_zero_var, ]
scaffold_pos <- scaffold_pos[non_zero_var, ]

# Filter SNPs with minor allele frequency (MAF) < 0.05
# maf_filter <- apply(p, 1, function(x) mean(pmin(x, 1 - x))) > 0.05
# p <- p[maf_filter, ]
# scaffold_pos <- scaffold_pos[maf_filter, ]

# Prepare allele frequency data for downstream analysis
# cleaned allele frequencies
chsnp <- p     
scaffold <- scaffold_pos

# Transpose so that rows = populations, columns = SNPs
t_chsnp <- t(chsnp)
t_scaffold <- t(scaffold)

# first SNP column
t_chsnp[,1]

# Verify dimensions match
stopifnot(ncol(t_chsnp) == ncol(t_scaffold))

# Convert to data frame 
snp_clean <- as.data.frame(t_chsnp)
dim(snp_clean)  # Should return: [1] 29 16285847                                           15513253

# Assign site names as row names       
sites <- c("ABM", "BCR", "BHP", "BKM", "BLD", "BNP", "BTB", "CLH", "CP", "EP", 
  "GNP", "HJ", "HNV", "HUM", "LAE", "LS", "MR", "MTU", "PSP", "RNV", 
  "SHC", "SIN", "SKI", "SUV", "TBY", "TIC", "USL", "VE", "YG")
 rownames(snp_clean) <- sites

# Combine scaffold name and position to create unique SNP names
scaffold_names <- paste0(t_scaffold["V1", ], "_", trimws(t_scaffold["V2", ]))

# Assign column names and ensure they are valid R names
colnames(snp_clean) <- make.names(scaffold_names)

# Save cleaned SNP data
save(snp_clean, file = "clean_allele_frequency_estimates.RData")


