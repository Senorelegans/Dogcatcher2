#!/bin/bash
#SBATCH --job-name=test_exon
#SBATCH --time=1:00:00
#SBATCH --ntasks=4
#SBATCH --mem=16G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/longbench/dogcatcher/test_min_exon_%j.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/dogcatcher/test_min_exon_%j.err
set -e
export PATH="/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"

echo "Test: min_exon_cov=3.0 on H526 snRNA (65 MB BAM)"
echo "Start: $(date)"

Rscript /projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR/dogcatcher.R \
  --bam /scratch/alpine/mame5141/longbench/aligned/snRNA/H526_snRNA_illumina.bam \
  --gtf /projects/mame5141/references/hg38/gencode_genes.gtf \
  --output_dir /scratch/alpine/mame5141/longbench/dogcatcher/test_min_exon \
  --sample_name test_min_exon \
  --detector bayesian_changepoint \
  --min_exon_cov 3.0 \
  --min_dog_length 4000 \
  --threads 4

echo "Done: $(date)"
