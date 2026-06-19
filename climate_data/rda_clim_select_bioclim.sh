#!/bin/sh
#SBATCH --time=10-00:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=12
#SBATCH --account=gompert-kp
#SBATCH --partition=gompert-kp
#SBATCH --job-name=bioclim
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=gbolahanreis@gmail.com

## can load a specific version instead if you want
module load R/4.2.2

cd /uufs/chpc.utah.edu/common/home/gompert-group6/projects/MontaneButterfliesLTREB/Anthony_MontaneButterfliesLTREB/Genomic_offset/climate_data

## note, I replaced the spaces with _ in the R scripts, do the same for the actual script names
R CMD BATCH --no-save --no-restore  rda_clim_select_bioclim.R


