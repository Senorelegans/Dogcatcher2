#!/bin/bash
#SBATCH --job-name=det_coverage_decay
#SBATCH --time=1:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/sgnex/validation/detector_test_coverage_decay_%j.out
#SBATCH --error=/scratch/alpine/mame5141/sgnex/validation/detector_test_coverage_decay_%j.err

set -e
export PATH="/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"

echo "Detector: coverage_decay | Threshold: 0.60"
echo "Start: $(date)"

Rscript /projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR/dogcatcher.R \
  --bam /scratch/alpine/mame5141/sgnex/aligned/HepG2_PacBio_aligned.bam \
  --gtf /projects/mame5141/references/hg38/gencode_genes.gtf \
  --output_dir /scratch/alpine/mame5141/sgnex/validation/detector_test/coverage_decay \
  --sample_name PacBio_coverage_decay \
  --detector coverage_decay \
  --coverage_pct 0.60 \
  --threads 8

echo "Done: $(date)"
