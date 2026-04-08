#!/bin/bash
#SBATCH --job-name=test_bulk
#SBATCH --time=4:00:00
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/longbench/dogcatcher/test_bulk_%j.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/dogcatcher/test_bulk_%j.err
set -e
export PATH="/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"

echo "Test: min_exon_cov=3.0 on H146 bulk Illumina (4.7 GB)"
echo "Start: $(date)"

Rscript /projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR/dogcatcher.R \
  --bam /scratch/alpine/mame5141/longbench/aligned/H146/H146_Illumina_Aligned.sortedByCoord.out.bam \
  --gtf /projects/mame5141/references/hg38/gencode_genes.gtf \
  --output_dir /scratch/alpine/mame5141/longbench/dogcatcher/test_bulk_min_exon \
  --sample_name test_bulk_H146 \
  --detector bayesian_changepoint \
  --min_exon_cov 3.0 \
  --min_dog_length 4000 \
  --threads 8

echo "Done: $(date)"
