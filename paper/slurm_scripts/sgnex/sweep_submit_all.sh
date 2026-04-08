#!/bin/bash
# ══════════════════════════════════════════════════════════════════════════════
# SUBMIT ALL SWEEP JOBS — one per sample × detector × threshold
#
# Usage: bash sweep_submit_all.sh
# ══════════════════════════════════════════════════════════════════════════════

WORK_DIR=/scratch/alpine/mame5141/sgnex
SWEEP_DIR=$WORK_DIR/validation/sweep
SCRIPT_DIR=/projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR
GTF=/projects/mame5141/references/hg38/gencode_genes.gtf
ALIGNED_DIR=$WORK_DIR/aligned

mkdir -p "$SWEEP_DIR/scripts"

# Summary header
SUMMARY="$SWEEP_DIR/sweep_summary.tsv"
echo -e "sample\tdetector\tcoverage_pct\ttotal_dogs\ttotal_pogs\ttotal_adogs\ttotal_apogs" > "$SUMMARY"

NJOBS=0

# ── gene_body_ratio at 10-100% on both long-read samples ──────────────────
for SAMPLE in HepG2_PacBio HepG2_ONT_dRNA; do
  if [ "$SAMPLE" = "HepG2_PacBio" ]; then
    BAM="$ALIGNED_DIR/HepG2_PacBio_aligned.bam"
  else
    BAM="$ALIGNED_DIR/HepG2_ONT_dRNA_aligned.bam"
  fi

  for PCT in 10 20 30 40 50 60 70 80 90 100; do
    COV=$(echo "scale=2; $PCT / 100" | bc)
    JOB_NAME="ratio_${SAMPLE}_${PCT}"
    OUTDIR="$SWEEP_DIR/${SAMPLE}_ratio_${PCT}pct"
    SCRIPT="$SWEEP_DIR/scripts/${JOB_NAME}.sh"

    cat > "$SCRIPT" << HEREDOC
#!/bin/bash
#SBATCH --job-name=${JOB_NAME}
#SBATCH --time=1:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=${SWEEP_DIR}/${JOB_NAME}_%j.out
#SBATCH --error=${SWEEP_DIR}/${JOB_NAME}_%j.err

set -e
export PATH="/curc/sw/install/R/4.4.0/bin:\$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"

echo "── ${SAMPLE} — gene_body_ratio @ ${PCT}% ──"
echo "Start: \$(date)"

mkdir -p "$OUTDIR"

Rscript "$SCRIPT_DIR/dogcatcher.R" \\
  --bam "$BAM" \\
  --gtf "$GTF" \\
  --output_dir "$OUTDIR" \\
  --sample_name "${SAMPLE}_ratio_${PCT}pct" \\
  --detector gene_body_ratio \\
  --coverage_pct ${COV} \\
  --threads 8

# Append to summary
CSV="$OUTDIR/${SAMPLE}_ratio_${PCT}pct_results.csv"
if [ -f "\$CSV" ]; then
  DOGS=\$(grep -c ',DOG,' "\$CSV" 2>/dev/null || echo 0)
  POGS=\$(grep -c ',POG,' "\$CSV" 2>/dev/null || echo 0)
  ADOGS=\$(grep -c ',ADOG,' "\$CSV" 2>/dev/null || echo 0)
  APOGS=\$(grep -c ',APOG,' "\$CSV" 2>/dev/null || echo 0)
  echo -e "${SAMPLE}\tgene_body_ratio\t${COV}\t\${DOGS}\t\${POGS}\t\${ADOGS}\t\${APOGS}" >> "$SUMMARY"
  echo "DoGs=\$DOGS  PoGs=\$POGS  ADoGs=\$ADOGS  APoGs=\$APOGS"
fi

echo "Done: \$(date)"
HEREDOC

    sbatch "$SCRIPT"
    NJOBS=$((NJOBS + 1))
  done
done

# ── gene_body_changepoint on both long-read samples ───────────────────────
for SAMPLE in HepG2_PacBio HepG2_ONT_dRNA; do
  if [ "$SAMPLE" = "HepG2_PacBio" ]; then
    BAM="$ALIGNED_DIR/HepG2_PacBio_aligned.bam"
  else
    BAM="$ALIGNED_DIR/HepG2_ONT_dRNA_aligned.bam"
  fi

  JOB_NAME="chgpt_${SAMPLE}"
  OUTDIR="$SWEEP_DIR/${SAMPLE}_changepoint"
  SCRIPT="$SWEEP_DIR/scripts/${JOB_NAME}.sh"

  cat > "$SCRIPT" << HEREDOC
#!/bin/bash
#SBATCH --job-name=${JOB_NAME}
#SBATCH --time=1:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=${SWEEP_DIR}/${JOB_NAME}_%j.out
#SBATCH --error=${SWEEP_DIR}/${JOB_NAME}_%j.err

set -e
export PATH="/curc/sw/install/R/4.4.0/bin:\$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"

echo "── ${SAMPLE} — gene_body_changepoint ──"
echo "Start: \$(date)"

mkdir -p "$OUTDIR"

Rscript "$SCRIPT_DIR/dogcatcher.R" \\
  --bam "$BAM" \\
  --gtf "$GTF" \\
  --output_dir "$OUTDIR" \\
  --sample_name "${SAMPLE}_changepoint" \\
  --detector gene_body_changepoint \\
  --coverage_pct 0.05 \\
  --threads 8

# Append to summary
CSV="$OUTDIR/${SAMPLE}_changepoint_results.csv"
if [ -f "\$CSV" ]; then
  DOGS=\$(grep -c ',DOG,' "\$CSV" 2>/dev/null || echo 0)
  POGS=\$(grep -c ',POG,' "\$CSV" 2>/dev/null || echo 0)
  ADOGS=\$(grep -c ',ADOG,' "\$CSV" 2>/dev/null || echo 0)
  APOGS=\$(grep -c ',APOG,' "\$CSV" 2>/dev/null || echo 0)
  echo -e "${SAMPLE}\tgene_body_changepoint\t0.05\t\${DOGS}\t\${POGS}\t\${ADOGS}\t\${APOGS}" >> "$SUMMARY"
  echo "DoGs=\$DOGS  PoGs=\$POGS  ADoGs=\$ADOGS  APoGs=\$APOGS"
fi

echo "Done: \$(date)"
HEREDOC

  sbatch "$SCRIPT"
  NJOBS=$((NJOBS + 1))
done

echo ""
echo "════════════════════════════════════════════════════════════════════════════"
echo "Submitted $NJOBS jobs"
echo "Results: $SWEEP_DIR/"
echo "Summary: $SUMMARY"
echo "════════════════════════════════════════════════════════════════════════════"
