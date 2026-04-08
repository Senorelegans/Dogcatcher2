#!/bin/bash
#SBATCH --job-name=truth_HepG2_ONT_dRNA
#SBATCH --time=1:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/sgnex/validation/truth_v2_HepG2_ONT_dRNA_%j.out
#SBATCH --error=/scratch/alpine/mame5141/sgnex/validation/truth_v2_HepG2_ONT_dRNA_%j.err

set -e
export PATH="/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"

echo "Truth generation: HepG2_ONT_dRNA (with 5-prime origin filter)"
echo "Start: $(date)"

Rscript /projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR/dogcatcher_longread_truth.R \
  --bam /scratch/alpine/mame5141/sgnex/aligned/HepG2_ONT_dRNA_aligned.bam \
  --gtf /projects/mame5141/references/hg38/gencode_genes.gtf \
  --output_dir /scratch/alpine/mame5141/sgnex/validation/truth_v2/HepG2_ONT_dRNA \
  --sample_name HepG2_ONT_dRNA \
  --threads 16

echo "Done: $(date)"
