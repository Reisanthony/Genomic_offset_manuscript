#!/bin/sh
#SBATCH --time=120:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=12
#SBATCH --account=usubio-kp
#SBATCH --partition=usubio-kp
#SBATCH --job-name=baypass_prep
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=gbolahanreis@gmail.com

## can load a specific version instead if you want
module load R/4.2.2

cd /uufs/chpc.utah.edu/common/home/gompert-group6/projects/MontaneButterfliesLTREB/Anthony_MontaneButterfliesLTREB/Genomic_offset/baypass

R CMD BATCH --no-save --no-restore  baypass_data_preparation.R




