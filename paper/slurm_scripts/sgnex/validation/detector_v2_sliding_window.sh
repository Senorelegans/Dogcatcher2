#!/bin/bash
#SBATCH --job-name=v2_sliding_window
#SBATCH --time=1:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/sgnex/validation/detector_v2_sliding_window_%j.out
#SBATCH --error=/scratch/alpine/mame5141/sgnex/validation/detector_v2_sliding_window_%j.err

set -e
export PATH="/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"

echo "Detector: sliding_window | coverage_pct: 0.60"
echo "Start: $(date)"

Rscript /projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR/dogcatcher.R \
  --bam /scratch/alpine/mame5141/sgnex/aligned/HepG2_PacBio_aligned.bam \
  --gtf /projects/mame5141/references/hg38/gencode_genes.gtf \
  --output_dir /scratch/alpine/mame5141/sgnex/validation/detector_v2/sliding_window \
  --sample_name PacBio_sliding_window \
  --detector sliding_window \
  --coverage_pct 0.60 \
  --min_dog_length 200 \
  --threads 8

echo "Done: $(date)"
