#!/bin/bash
#SBATCH --job-name=depth_sweep
#SBATCH --time=16:00:00
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/longbench/depth_sweep/depth_sweep_%j.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/depth_sweep/depth_sweep_%j.err

# ══════════════════════════════════════════════════════════════════════════════
# DEPTH SWEEP — Downsample real bulk Illumina at different fractions
#
# Takes H1975 bulk Illumina BAM and downsamples to:
#   75%, 50%, 25%, 10%, 5%, 1%
# Runs dogcatcher (bayesian_changepoint + segmented) + ARTDeco at each depth
# Compares against same long-read truth
#
# This tells us: at what sequencing depth can we detect DoGs?
# ══════════════════════════════════════════════════════════════════════════════
set -e

export PATH="/curc/sw/install/R/4.4.0/bin:/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"
export R_HOME=$(/curc/sw/install/R/4.4.0/bin/R RHOME)

SCRIPT=/projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR/dogcatcher.R
GTF=/projects/mame5141/references/hg38/gencode_genes.gtf
CHROM_SIZES=/projects/mame5141/references/hg38/hg38.chrom.sizes
FULL_BAM=/scratch/alpine/mame5141/longbench/aligned/H1975/H1975_Illumina_Aligned.sortedByCoord.out.bam
WORK_DIR=/scratch/alpine/mame5141/longbench/depth_sweep

mkdir -p $WORK_DIR

echo "════════════════════════════════════════════════════════════════════════════"
echo "DEPTH SWEEP — H1975 Bulk Illumina"
echo "════════════════════════════════════════════════════════════════════════════"
echo "Full BAM: $(samtools flagstat $FULL_BAM | head -1)"
echo "Start: $(date)"
echo ""

for FRAC in 0.75 0.50 0.25 0.10 0.05 0.01; do
  LABEL=$(echo $FRAC | sed 's/0\.//' | sed 's/^/pct/')
  DS_BAM=$WORK_DIR/H1975_${LABEL}.bam

  echo "── Depth: ${FRAC} (${LABEL}) ──"

  # Downsample
  if [ ! -f "$DS_BAM" ] || [ ! -f "${DS_BAM}.bai" ]; then
    echo "  Downsampling to ${FRAC}..."
    samtools view -bs ${FRAC} $FULL_BAM | samtools sort -o $DS_BAM
    samtools index $DS_BAM
    echo "  $(samtools flagstat $DS_BAM | head -1)"
  else
    echo "  Already downsampled"
  fi

  # Run dogcatcher — bayesian_changepoint
  OUTDIR=$WORK_DIR/results/${LABEL}_bayesian_changepoint
  if [ ! -f "$OUTDIR"/*_results.csv 2>/dev/null ]; then
    echo "  Running bayesian_changepoint..."
    mkdir -p $OUTDIR
    Rscript $SCRIPT \
      --bam $DS_BAM \
      --gtf $GTF \
      --output_dir $OUTDIR \
      --sample_name H1975_${LABEL}_bayesian \
      --detector bayesian_changepoint \
      --min_exon_cov 3.0 \
      --min_dog_length 4000 \
      --threads 8
  fi

  # Run dogcatcher — segmented
  OUTDIR=$WORK_DIR/results/${LABEL}_segmented
  if [ ! -f "$OUTDIR"/*_results.csv 2>/dev/null ]; then
    echo "  Running segmented..."
    mkdir -p $OUTDIR
    Rscript $SCRIPT \
      --bam $DS_BAM \
      --gtf $GTF \
      --output_dir $OUTDIR \
      --sample_name H1975_${LABEL}_segmented \
      --detector segmented \
      --min_exon_cov 3.0 \
      --min_dog_length 4000 \
      --threads 8
  fi

  # Run ARTDeco
  ARTDIR=$WORK_DIR/artdeco/${LABEL}
  if [ ! -d "$ARTDIR/dogs" ]; then
    echo "  Running ARTDeco..."
    mkdir -p $ARTDIR/bams
    ln -sf $DS_BAM $ARTDIR/bams/
    ln -sf ${DS_BAM}.bai $ARTDIR/bams/
    ARTDeco \
      -home-dir $ARTDIR \
      -bam-files-dir $ARTDIR/bams \
      -gtf-file $GTF \
      -chrom-sizes-file $CHROM_SIZES \
      -layout PE \
      -stranded True \
      -orientation Forward \
      -cpu 8 || echo "  ARTDeco failed at ${LABEL}"
  fi

  echo ""
done

# Also run on full BAM for comparison
echo "── Full depth (100%) ──"
OUTDIR=$WORK_DIR/results/full_bayesian_changepoint
if [ ! -f "$OUTDIR"/*_results.csv 2>/dev/null ]; then
  echo "  Running bayesian_changepoint on full BAM..."
  mkdir -p $OUTDIR
  Rscript $SCRIPT \
    --bam $FULL_BAM \
    --gtf $GTF \
    --output_dir $OUTDIR \
    --sample_name H1975_full_bayesian \
    --detector bayesian_changepoint \
    --min_exon_cov 3.0 \
    --min_dog_length 4000 \
    --threads 8
fi

echo ""
echo "════════════════════════════════════════════════════════════════════════════"
echo "DEPTH SWEEP COMPLETE — $(date)"
echo "════════════════════════════════════════════════════════════════════════════"
echo "Results: $WORK_DIR/results/"
echo "Downsample fractions: 0.75, 0.50, 0.25, 0.10, 0.05, 0.01, full"
