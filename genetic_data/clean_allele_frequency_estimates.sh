#!/bin/sh
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=12
#SBATCH --account=usubio-kp
#SBATCH --partition=usubio-kp
#SBATCH --job-name=clean_allele
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=gbolahanreis@gmail.com

## R version
module load R/4.2.2

cd /uufs/chpc.utah.edu/common/home/gompert-group6/projects/MontaneButterfliesLTREB/Anthony_MontaneButterfliesLTREB/Genomic_offset/genetic_data/

R CMD BATCH --no-save --no-restore  clean_allele_frequency_estimates.R
