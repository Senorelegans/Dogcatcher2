#!/bin/bash
#SBATCH --job-name=ratio_HepG2_ONT_dRNA_100
#SBATCH --time=1:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/sgnex/validation/sweep/ratio_HepG2_ONT_dRNA_100_%j.out
#SBATCH --error=/scratch/alpine/mame5141/sgnex/validation/sweep/ratio_HepG2_ONT_dRNA_100_%j.err

set -e
export PATH="/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"

echo "── HepG2_ONT_dRNA — gene_body_ratio @ 100% ──"
echo "Start: $(date)"

mkdir -p "/scratch/alpine/mame5141/sgnex/validation/sweep/HepG2_ONT_dRNA_ratio_100pct"

Rscript "/projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR/dogcatcher.R" \
  --bam "/scratch/alpine/mame5141/sgnex/aligned/HepG2_ONT_dRNA_aligned.bam" \
  --gtf "/projects/mame5141/references/hg38/gencode_genes.gtf" \
  --output_dir "/scratch/alpine/mame5141/sgnex/validation/sweep/HepG2_ONT_dRNA_ratio_100pct" \
  --sample_name "HepG2_ONT_dRNA_ratio_100pct" \
  --detector gene_body_ratio \
  --coverage_pct 1.00 \
  --threads 8

# Append to summary
CSV="/scratch/alpine/mame5141/sgnex/validation/sweep/HepG2_ONT_dRNA_ratio_100pct/HepG2_ONT_dRNA_ratio_100pct_results.csv"
if [ -f "$CSV" ]; then
  DOGS=$(grep -c ',DOG,' "$CSV" 2>/dev/null || echo 0)
  POGS=$(grep -c ',POG,' "$CSV" 2>/dev/null || echo 0)
  ADOGS=$(grep -c ',ADOG,' "$CSV" 2>/dev/null || echo 0)
  APOGS=$(grep -c ',APOG,' "$CSV" 2>/dev/null || echo 0)
  echo -e "HepG2_ONT_dRNA\tgene_body_ratio\t1.00\t${DOGS}\t${POGS}\t${ADOGS}\t${APOGS}" >> "/scratch/alpine/mame5141/sgnex/validation/sweep/sweep_summary.tsv"
  echo "DoGs=$DOGS  PoGs=$POGS  ADoGs=$ADOGS  APoGs=$APOGS"
fi

echo "Done: $(date)"
