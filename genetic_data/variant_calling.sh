#!/bin/sh
#SBATCH --time=120:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=24
#SBATCH --account=gompert-kp
#SBATCH --partition=gompert-kp
#SBATCH --job-name=bcf_call
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=gbolahanreis@gmail.com


module load samtools
## version 1.16
module load bcftools
## version 1.16

cd /scratch/general/nfs1/u6047801

perl /scratch/general/nfs1/u6047801/variant_calling.pl chrom*list

