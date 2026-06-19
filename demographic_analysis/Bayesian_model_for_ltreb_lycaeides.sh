#!/bin/sh 
#SBATCH --time=05:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=12
#SBATCH --account=gompert-np
#SBATCH --partition=gompert-np
#SBATCH --job-name=ltreb_bayes
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=gbolahanreis@gmail.com

## can load a specific version instead if you want
module load R/4.2.2

cd /uufs/chpc.utah.edu/common/home/gompert-group6/projects/MontaneButterfliesLTREB/Anthony_MontaneButterfliesLTREB/Genomic_offset/demographic_analysis


## note, I replaced the spaces with _ in the R scripts, do the same for the act$
R CMD BATCH --no-save --no-restore Bayesian_model_for_ltreb_lycaeides.R


