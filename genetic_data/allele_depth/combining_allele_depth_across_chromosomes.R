library(data.table)


# Allele depth files
# AD1 files (reference allele)
ad1_files <- list.files(pattern = "ad1_filt")

# AD2 files (alternate allele)
ad2_files <- gsub("ad1", "ad2", ad1_files)

# Combine all AD1 files
ad1_all_chrom <- rbindlist(
  lapply(ad1_files, fread, header = FALSE),
  use.names = FALSE
)

# Combine all AD2 files
ad2_all_chrom <- rbindlist(
  lapply(ad2_files, fread, header = FALSE),
  use.names = FALSE
)

# Reference allele (AD1)
fwrite(
  ad1_all_chrom,
  file = "ad1_filt_lycpool_allchrom.txt",
  col.names = FALSE,
  row.names = FALSE,
  sep = "\t",
  quote = FALSE
)

# Alternate allele (AD2)
fwrite(
  ad2_all_chrom,
  file = "ad2_filt_lycpool_allchrom.txt",
  col.names = FALSE,
  row.names = FALSE,
  sep = "\t",
  quote = FALSE
)
