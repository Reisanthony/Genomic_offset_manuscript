# Genomic Offset Mapping Across SNP Sets (GDM, RDA, RONA)
# This script visualizes genomic offset (GO) estimates derived from GDM, RDA and RONA models
# using different SNP sets, including full datasets, outlier SNPs identified
# by multiple methods, shared outliers, and random SNP subsets.

library(sf)            
library(rnaturalearth)   

# Climate data
load("../climate_data/Average_baseline_and_current_climatedt.RData")


# Spatial boundaries
# Western united states 
states <- ne_states(country = "United States of America", returnclass = "sf")
target_states <- c("Wyoming", "Washington", "Montana", "Oregon", "Idaho",
                   "California", "Utah", "Colorado", "Nevada", "Arizona", "New Mexico")
western_states <- states[states$name %in% target_states, ]


# All 10 SNP sets
snp_sets <- data.frame(
  suffix = c("full", "RDA", "pRDA", "big_random_subset", 
             "non_outlier_big_random_subset", "lfmm", "baypass", 
             "small_random_subset", "non_outlier_small_random_subset", "common"),
  title  = c("(a) Full SNPs", "(b) RDA SNPs", "(c) pRDA SNPs", "(d) LSFL SNPs",
             "(e) LSNO SNPs", "(f) LFMM SNPs", "(g) BayPass SNPs",  
             "(h) SSFL SNPs", "(i) SSNO SNPs", "(j) Common SNPs")
)



# Map Plotting Function
plot_go_map <- function(go_data, go_data_col, title_text, climate, add_legend = TRUE) {
  
  # Merge spatial coordinates and GO estimate
  go_data$ID <- climate$ID
  df <- merge(climate[, c("ID", "Longitude", "Latitude")],
              go_data[, c("ID", go_data_col)], by = "ID")
  
  # GO estimate
  go_vec <- df[[go_data_col]]
  
  # Color scaling
  cols <- colorRampPalette(c("#ffe5e5", "#b30000"))(100)
  zcol <- cols[cut(go_vec, breaks = 100, include.lowest = TRUE)]
  zlim <- range(go_vec, na.rm = TRUE)
  
  # Base map
  plot(st_geometry(western_states), col = gray(0.9), border = NA,
       main = title_text, cex.main = 1.6, axes = FALSE)
  # State borders
  plot(st_geometry(western_states), add = TRUE, col = NA, border = "black", lwd = 0.5)
  
  # Sampling sites colored by genomic offset
  points(df$Longitude, df$Latitude, pch = 21, bg = zcol, col = "black", cex = 1.6)
  
  # Add Legend
  if (add_legend) {
    par(xpd = NA)
    usr <- par("usr")
    legend_x <- usr[2] - diff(usr[1:2]) * 0.04
    legend_y <- seq(usr[3], usr[4], length = 100)
    
    # Color bar
    rect(xleft = legend_x, ybottom = legend_y[-length(legend_y)],
         xright = legend_x + diff(usr[1:2]) * 0.035, ytop = legend_y[-1],
         col = cols, border = NA)
    
    # Legend tick labels
    ticks <- pretty(zlim, 5)
    text(x = legend_x + diff(usr[1:2]) * 0.045,
         y = approx(zlim, usr[3:4], xout = ticks)$y,
         labels = round(ticks, 2), adj = 0, cex = 1.3)
    
    # Legend title
    text(x = legend_x, y = usr[4] + diff(usr[3:4]) * 0.02, 
         labels = "Genomic\noffset", adj = c(0, 0), cex = 1.3, font = 2)
    par(xpd = FALSE)
  }
}






# All Panel Generation Function
generate_go_panel <- function(pdf_name, base_dir, file_prefix, obj_name, go_data_col) {
  pdf(pdf_name, width = 6, height = 14, pointsize = 16)
  par(mfrow = c(5, 2), mar = c(0.2, 0.1, 2.5, 3), oma = c(1, 1, 1, 1), family = "Times")
  
  for (i in 1:nrow(snp_sets)) {
    # Construct path and load environment
    file_path <- file.path(base_dir, paste0(file_prefix, snp_sets$suffix[i], ".RData"))
    load(file_path)
    
    # Specific object name (gdm_go, rda_go, or rda_residual_current)
    go_obj <- get(obj_name)
    
    # Generate Panel Map
    plot_go_map(go_data    = go_obj, 
                go_data_col  = go_data_col, 
                title_text = snp_sets$title[i], 
                climate    = climatedt_1961_1990)
  }
  
  dev.off()
}

# Figure
# Panel A: GDM 
generate_go_panel(pdf_name    = "GO_panel_GDM.pdf", 
                  base_dir    = "../GO_GDM", 
                  file_prefix = "gdm_go_", 
                  obj_name    = "gdm_go", 
                  go_data_col   = "Euclidean_Change")

# Panel B: RDA 
generate_go_panel(pdf_name    = "GO_panel_RDA.pdf", 
                  base_dir    = "../GO_RDA", 
                  file_prefix = "rda_go_", 
                  obj_name    = "rda_go", 
                  go_data_col   = "Global_offset")

# Panel C:  RONA
generate_go_panel(pdf_name    = "GO_panel_RDA_residual.pdf", 
                  base_dir    = "../GO_RDA", 
                  file_prefix = "rda_go_", 
                  obj_name    = "rda_residual_current", 
                  go_data_col   = "Global_offset")
