#!/bin/bash
#SBATCH --job-name=rep5_w500_bayesian_changepoint
#SBATCH --time=2:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/sgnex/validation/illumina_bench/rep5_w500_bayesian_changepoint_%j.out
#SBATCH --error=/scratch/alpine/mame5141/sgnex/validation/illumina_bench/rep5_w500_bayesian_changepoint_%j.err

set -e
export PATH="/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"

Rscript /projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR/dogcatcher.R \
  --bam /scratch/alpine/mame5141/sgnex/aligned/HepG2_Illumina_rep5/HepG2_Illumina_rep5_Aligned.sortedByCoord.out.bam \
  --gtf /projects/mame5141/references/hg38/gencode_genes.gtf \
  --output_dir /scratch/alpine/mame5141/sgnex/validation/illumina_bench/rep5_w500_bayesian_changepoint \
  --sample_name rep5_w500_bayesian_changepoint \
  --detector bayesian_changepoint \
  --window_size 500 \
  --coverage_pct 0.10 \
  --min_dog_length 4000 \
  --threads 8
