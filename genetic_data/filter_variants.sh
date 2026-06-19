#!/bin/sh
#SBATCH --time=120:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=24
#SBATCH --account=gompert-kp
#SBATCH --partition=gompert-kp
#SBATCH --job-name=filt_var
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=gbolahanreis@gmail.com


module load htslib   #for bgzip to work in the perl script
## version 1.18

cd /scratch/general/nfs1/u6047801

perl /scratch/general/nfs1/u6047801/filter_variants.pl o_*.vcf

