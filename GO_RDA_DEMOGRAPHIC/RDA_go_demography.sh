#!/bin/sh
#SBATCH --time=2:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=12
#SBATCH --account=gompert-kp
#SBATCH --partition=gompert-kp
#SBATCH --job-name=RDA_demographic
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=gbolahanreis@gmail.com

## can load a specific version instead if you want
module load R/4.2.2

cd /uufs/chpc.utah.edu/common/home/gompert-group6/projects/MontaneButterfliesLTREB/Anthony_MontaneButterfliesLTREB/Genomic_offset/GO_RDA_DEMOGRAPHIC

R CMD BATCH --no-save --no-restore  RDA_go_baypass.R
R CMD BATCH --no-save --no-restore  RDA_go_non_outlier_big_random_subset.R
R CMD BATCH --no-save --no-restore  RDA_go_big_random_subset.R
R CMD BATCH --no-save --no-restore  RDA_go_non_outlier_small_random_subset.R
R CMD BATCH --no-save --no-restore  RDA_go_common.R
R CMD BATCH --no-save --no-restore  RDA_go_pRDA.R
R CMD BATCH --no-save --no-restore  RDA_go_full.R
R CMD BATCH --no-save --no-restore  RDA_go_RDA.R
R CMD BATCH --no-save --no-restore  RDA_go_lfmm.R
R CMD BATCH --no-save --no-restore  RDA_go_small_random_subset.R



