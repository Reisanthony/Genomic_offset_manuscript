#!/usr/bin/bash
#SBATCH --time=120:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=24
#SBATCH --account=usubio-kp
#SBATCH --partition=usubio-kp
#SBATCH --job-name=allele_depth
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=gbolahanreis@gmail.com

# Extract allele depth AD from biallelic SNPs that passed filtering 

cd /uufs/chpc.utah.edu/common/home/gompert-group6/projects/MontaneButterfliesLTREB/Anthony_MontaneButterfliesLTREB/Genomic_offset/genetic_data/allele_depth

# Added a block of code to pick snp position
for f in /uufs/chpc.utah.edu/common/home/gompert-group6/projects/MontaneButterfliesLTREB/Anthony_MontaneButterfliesLTREB/Genomic_offset/data_preparation/genetic_data/vcf_files/filt*vcf
do
  	echo "Processing $f"

#       out="$(echo $f | sed -e 's/vcf/txt/')"

#      i want to  save in current directory not vcf directory so i use the out below
        base=$(basename "$f")     
        out="${base/vcf/txt}"   

        echo "Output is ad1_$out"
#       grep ^Sc $f | grep PASS | grep -v [ATCG],[ATCG] | perl -p -i -e 's/^.+AD\s+//' | perl -p -i -e 's/\S+:(\d+),(\d+)/\1/g' > ad1_$out   
        grep ^Sc $f | grep PASS | grep -v [ATCG],[ATCG] | awk '{print $1"\t"$2"\t"$0}' | perl -p -i -e 's/^(\S+)\t(\S+)\t.*?AD[:\t]/$1\t$2\t/' | perl -p -i -e 's/\S+:(\d+),(\d+)/\1/g' > ad1_$out
 
#       grep ^Sc $f | grep PASS | grep -v [ATCG],[ATCG] | perl -p -i -e 's/^.+AD\s+//' | perl -p -i -e 's/\S+:(\d+),(\d+)/\2/g' > ad2_$out
        grep ^Sc $f | grep PASS | grep -v [ATCG],[ATCG] | awk '{print $1"\t"$2"\t"$0}' | perl -p -i -e 's/^(\S+)\t(\S+)\t.*?AD[:\t]/$1\t$2\t/' | perl -p -i -e 's/\S+:(\d+),(\d+)/\2/g' > ad2_$out
done


