#!/bin/bash
#SBATCH --job-name=lr_ont
#SBATCH --time=1:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/sgnex/validation/longread_mode/HepG2_ONT_dRNA_%j.out
#SBATCH --error=/scratch/alpine/mame5141/sgnex/validation/longread_mode/HepG2_ONT_dRNA_%j.err

set -e
export PATH="/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"

Rscript /projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR/dogcatcher.R \
  --bam /scratch/alpine/mame5141/sgnex/aligned/HepG2_ONT_dRNA_aligned.bam \
  --gtf /projects/mame5141/references/hg38/gencode_genes.gtf \
  --output_dir /scratch/alpine/mame5141/sgnex/validation/longread_mode/HepG2_ONT_dRNA \
  --sample_name HepG2_ONT_dRNA \
  --mode longread \
  --platform ont \
  --min_dog_length 4000 \
  --threads 8
