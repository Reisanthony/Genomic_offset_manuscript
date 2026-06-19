#!/bin/sh
#SBATCH --time=10:00:00
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --account=usubio-kp
#SBATCH --partition=usubio-kp
#SBATCH --job-name=GO_and_poptrend_clim_distance
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=gbolahanreis@gmail.com

module load R/4.2.2

cd /uufs/chpc.utah.edu/common/home/gompert-group6/projects/MontaneButterfliesLTREB/Anthony_MontaneButterfliesLTREB/Genomic_offset/Figures

R CMD BATCH --no-save --no-restore  GO_and_poptrend_clim_distance.R
