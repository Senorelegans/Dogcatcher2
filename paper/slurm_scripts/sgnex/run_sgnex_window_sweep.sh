#!/bin/bash
#SBATCH --job-name=dog_sweep
#SBATCH --time=8:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=dog_sweep_%j.out
#SBATCH --error=dog_sweep_%j.err

# ══════════════════════════════════════════════════════════════════════════════
# PARAMETER SWEEP — gene_body_ratio detector at coverage_pct 10-100%
#
# Runs dogcatcher on PacBio and ONT long-read BAMs with --detector gene_body_ratio
# at coverage_pct = 0.10, 0.20, 0.30, ..., 1.00
#
# Output: /scratch/alpine/mame5141/sgnex/validation/sweep/
# ══════════════════════════════════════════════════════════════════════════════
set -e

export PATH="/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"

WORK_DIR=/scratch/alpine/mame5141/sgnex
ALIGNED_DIR=$WORK_DIR/aligned
SWEEP_DIR=$WORK_DIR/validation/sweep
SCRIPT_DIR=/projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR
GTF=/projects/mame5141/references/hg38/gencode_genes.gtf

SUMMARY="$SWEEP_DIR/sweep_summary.tsv"
mkdir -p "$SWEEP_DIR"

echo "════════════════════════════════════════════════════════════════════════════"
echo "DOGCATCHER PARAMETER SWEEP — gene_body_ratio"
echo "════════════════════════════════════════════════════════════════════════════"
echo "Start: $(date)"
echo ""

# Header for summary
echo -e "sample\tdetector\tcoverage_pct\ttotal_dogs\ttotal_pogs\ttotal_adogs\ttotal_apogs" > "$SUMMARY"

for SAMPLE in HepG2_PacBio HepG2_ONT_dRNA; do

  if [ "$SAMPLE" = "HepG2_PacBio" ]; then
    BAM="$ALIGNED_DIR/HepG2_PacBio_aligned.bam"
  else
    BAM="$ALIGNED_DIR/HepG2_ONT_dRNA_aligned.bam"
  fi

  if [ ! -f "$BAM" ]; then
    echo "SKIP — BAM not found: $BAM"
    continue
  fi

  for PCT in 10 20 30 40 50 60 70 80 90 100; do
    COV=$(echo "scale=2; $PCT / 100" | bc)
    OUTDIR="$SWEEP_DIR/${SAMPLE}_ratio_${PCT}pct"

    echo "── $SAMPLE — gene_body_ratio @ ${PCT}% ──────────────────────────────"

    mkdir -p "$OUTDIR"

    Rscript "$SCRIPT_DIR/dogcatcher.R" \
      --bam "$BAM" \
      --gtf "$GTF" \
      --output_dir "$OUTDIR" \
      --sample_name "${SAMPLE}_ratio_${PCT}pct" \
      --detector gene_body_ratio \
      --coverage_pct "$COV" \
      --threads 8

    # Count results from CSV
    CSV="$OUTDIR/${SAMPLE}_ratio_${PCT}pct_results.csv"
    if [ -f "$CSV" ]; then
      DOGS=$(awk -F',' '$NF=="DOG" || $0 ~ /,"DOG",/' "$CSV" | wc -l)
      POGS=$(awk -F',' '$NF=="POG" || $0 ~ /,"POG",/' "$CSV" | wc -l)
      ADOGS=$(awk -F',' '$NF=="ADOG" || $0 ~ /,"ADOG",/' "$CSV" | wc -l)
      APOGS=$(awk -F',' '$NF=="APOG" || $0 ~ /,"APOG",/' "$CSV" | wc -l)
    else
      DOGS=0; POGS=0; ADOGS=0; APOGS=0
    fi

    echo -e "${SAMPLE}\tgene_body_ratio\t${COV}\t${DOGS}\t${POGS}\t${ADOGS}\t${APOGS}" >> "$SUMMARY"
    echo "  DoGs=$DOGS  PoGs=$POGS  ADoGs=$ADOGS  APoGs=$APOGS"
    echo ""
  done
done

echo "════════════════════════════════════════════════════════════════════════════"
echo "SWEEP COMPLETE — $(date)"
echo "════════════════════════════════════════════════════════════════════════════"
echo ""
echo "Summary:"
column -t "$SUMMARY"
