# NABA Dataset clean
# Clean, summarize, and diagnose site coordinates
#          and sampling dates in NABA dataset.

# Data
naba <- read.csv("fourthData.csv", header = TRUE)
head(naba)

# Unique site identifier combining site name and coordinates
naba$site_lat_long <- paste(naba$site, naba$lat, naba$long, sep = "-")

# Quick counts
cat("Number of unique sites:", length(unique(naba$site)), "\n")
cat("Number of unique site_lat_long combinations:", length(unique(naba$site_lat_long)), "\n")

# Identify sites with multiple coordinates overall
site_loc_count <- tapply(
  naba$site_lat_long,
  naba$site,
  function(x) length(unique(x))
)

multi_loc_sites <- names(site_loc_count[site_loc_count > 1])
cat("Number of sites with multiple coordinates:", length(multi_loc_sites), "\n")

# Count unique coordinates per site per year
site_year_loc_count <- tapply(
  naba$site_lat_long,
  list(naba$site, naba$year),
  function(x) length(unique(x))
)

# Identify sites with multiple coordinates in the SAME year
same_year_multiple_idx <- which(site_year_loc_count > 1, arr.ind = TRUE)

same_year_multiple_df <- data.frame(
  site  = rownames(site_year_loc_count)[same_year_multiple_idx[,1]],
  year  = colnames(site_year_loc_count)[same_year_multiple_idx[,2]],
  n_locs = site_year_loc_count[same_year_multiple_idx],
  row.names = NULL
)

# List sites with multiple locations in the same year
multi_same_year_sites <- unique(same_year_multiple_df$site)

# Identify sites with GPS drift (1 coordinate per year but multiple overall)
one_loc_per_year <- apply(
  site_year_loc_count,
  1,
  function(x) all(x <= 1, na.rm = TRUE)
)

gps_drift_sites <- intersect(
  multi_loc_sites,
  names(one_loc_per_year[one_loc_per_year])
)

# Summary counts
n_sites_total            <- length(unique(naba$site))
n_sites_multi_loc         <- length(multi_loc_sites)
n_sites_multi_same_year   <- length(multi_same_year_sites)
n_sites_gps_drift         <- length(gps_drift_sites)

summary_table <- data.frame(
  total_sites = n_sites_total,
  multi_location_sites = n_sites_multi_loc,
  multi_location_same_year = n_sites_multi_same_year,
  gps_drift_sites = n_sites_gps_drift
)

cat("\nSummary Table:\n")
print(summary_table)

# Confirm sampling dates
# Convert fullDate to Date object (m/d/yy format)
naba$fullDate <- as.Date(naba$fullDate, format = "%m/%d/%y")

# Collapse to unique site-year-date combinations (ignoring species)
unique_site_year_dates <- unique(naba[, c("site", "year", "fullDate")])

# Count dates per site-year
site_year_counts <- table(unique_site_year_dates$site, unique_site_year_dates$year)

# Identify site-years with >1 date
multi_date_site_years <- which(site_year_counts > 1, arr.ind = TRUE)

if(nrow(multi_date_site_years) == 0) {
  cat("\nNo sites have multiple sampling dates in a year. All site-years have a single date.\n")
} else {
  multi_date_sites <- data.frame(
    site  = rownames(site_year_counts)[multi_date_site_years[,1]],
    year  = as.numeric(colnames(site_year_counts)[multi_date_site_years[,2]]),
    stringsAsFactors = FALSE
  )
  cat("\nSites with multiple sampling dates per year:\n")
  print(unique(multi_date_sites$site))
}

