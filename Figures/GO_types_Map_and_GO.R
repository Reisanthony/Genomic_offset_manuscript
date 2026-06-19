# Genomic Offset types, Map and GO 

# Packages 
library(RColorBrewer)
library(sf)            
library(rnaturalearth)   


# Function: label midpoint between two y-coords
midpoint <- function(y1, y2) (y1 + y2) / 2

# Load Data
# Climate data for sites sampled for genomic data 
load("../climate_data/Average_baseline_and_current_climatedt.RData")
geno <- climatedt_1961_1990[, c("ID", "Longitude", "Latitude")]

# Climate data for NABA sites
load("../climate_data/demographic_data_average_baseline_and_current_climatedt.RData")
naba <- climatedt_1961_1990[5:nrow(climatedt_1961_1990), c("ID", "Longitude", "Latitude")]

# WED estimates for each site sampled for genomic data based on the full SNP dataset
load("../GO_GDM/gdm_go_full.RData")
r1   <- gdm_go


# Schematic plot 
# Simulate Baseline Data (Training)
set.seed(42)
n.pop       <- 15
clim.base   <- seq(17, 31, length.out = n.pop) + rnorm(n.pop, 0, 0.40)  # jitter the x‑positions
allele.base <- 0.05 + 0.04 * (clim.base - 17) + rnorm(n.pop, 0, 0.035) # jitter the y‑positions
gea.mod     <- lm(allele.base ~ clim.base)

# Focal populations 
focal <- data.frame(
  pop    = c("P1", "P2", "P3", "P4"),
  T.base = c(23, 19, 27, 21),         # baseline climates
  T.new  = c(29, 25, 24, 18),         # future climates
  p.obs  = c(0.10, 0.70, 0.40, 0.30),  # observed allele freqs
  col    = brewer.pal(8, "Set2")[1:4]
)

# Pre-calculate expected frequencies for both panels
focal$p.exp.base <- predict(gea.mod, newdata = list(clim.base = focal$T.base))
focal$p.exp.new  <- predict(gea.mod, newdata = list(clim.base = focal$T.new))



# Map of Western U.S.
# Spatial Data
states <- ne_states(country = "United States of America", returnclass = "sf")
target_states <- c("Wyoming", "Washington", "Montana", "Oregon", "Idaho",
                   "California", "Utah", "Colorado", "Nevada", "Arizona", "New Mexico")
western_states <- states[states$name %in% target_states, ]

# State labels 
state_labels <- data.frame(
  name = c("Arizona", "California", "Colorado", "Idaho", "Montana", 
           "New Mexico", "Nevada", "Oregon", "Utah", "Washington", "Wyoming"),
  lon  = c(-112, -118, -106, -113.5, -109, -106, -116.5, -120, -111, -121, -107),
  lat  = c(35.5, 35, 38.5, 44, 47, 34.5, 40, 43, 39.5, 46.5, 43)
)




# Figure
pdf("GO_types_Map_and_GO.pdf", width = 10, height = 9)
par(mar = c(4.2, 4, 4, 6), las = 1, oma = c(1, 1, 1, 1),
    cex.lab = 1.2, cex.axis = 1.1, family = "Times")
layout(matrix(c(2, 2, 2, 3, 3, 3, 1, 1, 1, 4, 4, 4), 6, 2))

# RONA
plot(range(clim.base), c(0, 1), type = "n",
     xlab = "Climate variable", ylab = "Allele frequency",
     cex.axis = 1.5, cex.lab = 1.5)
abline(gea.mod, lty = 2, lwd = 2)
title("(b) C-RONA\nGO = |Observed - Expected (Current)|", cex.main = 1.5)

for (i in seq_len(nrow(focal))) {
  points(focal$T.base[i], focal$p.obs[i], pch = 21, bg = focal$col[i], cex = 1.5)
  points(focal$T.base[i], focal$p.exp.base[i], pch = 22, bg = focal$col[i], cex = 1.5)
  arrows(focal$T.base[i], focal$p.obs[i], focal$T.base[i], focal$p.exp.base[i],
         code = 3, angle = 90, length = 0.06, lwd = 1.5, col = focal$col[i])
  text(focal$T.base[i], midpoint(focal$p.obs[i], focal$p.exp.base[i]), "GO",
       pos = 4, col = focal$col[i], cex = 1.5)
}


legend("topright", inset = 0.01, legend = focal$pop, pch = 21, pt.bg = focal$col, 
       bty = "n", title = "Populations", pt.cex = 1.5, cex = 1.5)
legend("topleft", inset = 0.01, legend = c("Observed", "Expected (Current)"),
       pch = c(21, 22), pt.bg = "white", bty = "n", pt.cex = 1.5, cex = 1.5)


# WED
plot(range(c(clim.base, focal$T.new)), c(0, 1), type = "n",
     xlab = "Climate variable", ylab = "Allele frequency",
     cex.axis = 1.5, cex.lab = 1.5)
abline(gea.mod, lty = 2, lwd = 2)
title("(a) WED\nGO = |Expected (baseline) - Expected (new)|", cex.main = 1.5)

for (i in seq_len(nrow(focal))) {
  points(focal$T.base[i], focal$p.exp.base[i], pch = 22, bg = focal$col[i], cex = 1.5)
  points(focal$T.new[i], focal$p.exp.new[i], pch = 23, bg = focal$col[i], cex = 1.5)

  # right‑angle trace
  segments(focal$T.base[i], focal$p.exp.base[i], focal$T.new[i], focal$p.exp.base[i],
           lwd = 1.4, lty = 3, col = focal$col[i])

  arrows(focal$T.new[i], focal$p.exp.base[i], focal$T.new[i], focal$p.exp.new[i],
         code = 3, angle = 90, length = 0.06, lwd = 2, col = focal$col[i])

  text(focal$T.new[i], midpoint(focal$p.exp.base[i], focal$p.exp.new[i]), "GO",
       pos = 4, col = focal$col[i], cex = 1.5)
}

legend("topright", inset = 0.01, legend = focal$pop, pch = 22, pt.bg = focal$col, 
       bty = "n", title = "Populations", pt.cex = 1.5, cex = 1.5)
legend("topleft", inset = 0.01, legend = c("Expected (baseline)", "Expected (new climate)"),
       pch = c(22, 23), pt.bg = "white", bty = "n", pt.cex = 1.5, cex = 1.5)



# Map of Western U.S. showing both sites sampled for genomic data and NABA sites
# Base map
plot(st_geometry(western_states), col = gray(0.9), border = NA, cex.main = 1.2, axes = TRUE)
# State borders
plot(st_geometry(western_states), add = TRUE, col = NA, border = "black", lwd = 0.5)

# Add sites
# Sites sampled for genomic data
points(geno$Longitude, geno$Latitude, pch = 21, bg = "#0072B2", col = "black", cex = 1.5)
# NABA sites
points(naba$Longitude, naba$Latitude, pch = 21, bg = "#CC79A7", col = "black", cex = 1.5)
# State labels 
text(state_labels$lon, state_labels$lat, labels = state_labels$name, cex = 1.0)

legend("bottomleft", legend = c("NABA", "Genomic"), pt.bg = c("#CC79A7", "#0072B2"),
       pch = 21, pt.cex = 1.5, col = "black", bty = "n", cex = 1.5)
title("(c) Map", cex.main = 1.5)




# GDM-Based genomic offset map for full SNP dataset
plot_go_map <- function(gdmout, title_text, climate, add_legend = TRUE) {
  # Attached site IDs to genomic offset output
  gdmout$ID <- climate$ID
  # Merged coordinates with genomic offset values
  df <- merge(climate[, c("ID", "Longitude", "Latitude")],
              gdmout[, c("ID", "Euclidean_Change")], by = "ID")
  # Color palette and scaling
  cols <- colorRampPalette(c("#ffe5e5", "#b30000"))(100)
  zcol <- cols[cut(df$Euclidean_Change, breaks = 100, include.lowest = TRUE)]
  zlim <- range(df$Euclidean_Change, na.rm = TRUE)
  
  # Base map
  plot(st_geometry(western_states), col = gray(0.9), border = NA, main = title_text, cex.main = 1.5, axes = TRUE)
  
  # State borders
  plot(st_geometry(western_states), add = TRUE, col = NA, border = "black", lwd = 0.5)
  
  # Add sampling sites colored by genomic offset
  points(df$Longitude, df$Latitude, pch = 21, bg = zcol, col = "black", cex = 1.5)
  
  # Add legend
  if (add_legend) {
    par(xpd = NA)
    usr <- par("usr")
    legend_x <- usr[2] + diff(usr[1:2]) * 0.03
    legend_y <- seq(usr[3], usr[4], length = 100)
    
    # Color bar
    rect(xleft = legend_x, ybottom = legend_y[-length(legend_y)],
         xright = legend_x + diff(usr[1:2]) * 0.035, ytop = legend_y[-1],
         col = cols, border = NA)
    
    # Legend tick labels
    ticks <- pretty(zlim, 5)
    text(x = legend_x + diff(usr[1:2]) * 0.045, y = approx(zlim, usr[3:4], xout = ticks)$y,
         labels = round(ticks, 2), adj = 0, cex = 1.5)
    
    # Legend title
    text(x = legend_x, y = usr[4] + diff(usr[3:4]) * 0.01, labels = "Genomic\noffset",
         adj = c(0, 0), cex = 1.5, font = 2)
         
    par(xpd = FALSE)
  }
}

# WED estimates for each site sampled for genomic data based on the full SNP dataset
#load("../GO_GDM/gdm_go_full.RData")
#r1   <- gdm_go

#plot_go_map(r1, "(d) Full SNPs GO", climatedt_1961_1990)
plot_go_map(r1, "(d) Full SNPs GO", geno)

dev.off()
