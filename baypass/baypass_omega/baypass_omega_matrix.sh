#!/bin/sh
#SBATCH --time=100:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=24
#SBATCH --account=usubio-kp
#SBATCH --partition=usubio-kp
#SBATCH --job-name=omega_baypass
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=gbolahanreis@gmail.com

cd /uufs/chpc.utah.edu/common/home/gompert-group6/projects/MontaneButterfliesLTREB/Anthony_MontaneButterfliesLTREB/Genomic_offset/baypass/baypass_omega

# run Perl script
perl /uufs/chpc.utah.edu/common/home/gompert-group6/projects/MontaneButterfliesLTREB/Anthony_MontaneButterfliesLTREB/Genomic_offset/baypass/baypass_omega/baypass_omega_matrix.pl



