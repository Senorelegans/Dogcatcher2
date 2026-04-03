#!/bin/bash
#SBATCH --job-name=synth_dog
#SBATCH --time=4:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --mem=64G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/sgnex/synthetic/synth_%j.out
#SBATCH --error=/scratch/alpine/mame5141/sgnex/synthetic/synth_%j.err

# ══════════════════════════════════════════════════════════════════════════════
# SYNTHETIC DOG BENCHMARK PIPELINE
#
# Step 1: Generate synthetic transcriptome with known DoGs (R + polyester)
# Step 2: Align simulated short reads with STAR
# Step 3: Run dogcatcher with all 5 detectors
# Step 4: Compare against known truth
# ══════════════════════════════════════════════════════════════════════════════
set -e

export PATH="/curc/sw/install/R/4.4.0/bin:/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"

WORK_DIR=/scratch/alpine/mame5141/sgnex/synthetic
SCRIPT_DIR=/projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR
GTF=/projects/mame5141/references/hg38/gencode_genes.gtf
GENOME=/projects/mame5141/references/hg38/hg38.fa
STAR_INDEX=/projects/mame5141/references/hg38/star-genome-human
THREADS=16

mkdir -p $WORK_DIR

echo "════════════════════════════════════════════════════════════════════════════"
echo "SYNTHETIC DOG BENCHMARK"
echo "════════════════════════════════════════════════════════════════════════════"
echo "Start: $(date)"
echo ""

# ── Step 1: Generate synthetic data ──────────────────────────────────────
echo "── Step 1: Generating synthetic transcriptome + reads ──"

Rscript $SCRIPT_DIR/synthetic/generate_dog_transcriptome.R \
  --gtf $GTF \
  --genome $GENOME \
  --output_dir $WORK_DIR/generated \
  --n_dog_genes 100 \
  --n_negative_genes 100

echo ""

# ── Step 2: Align with STAR ─────────────────────────────────────────────
echo "── Step 2: Aligning simulated reads with STAR ──"

READS_DIR=$WORK_DIR/generated/simulated_reads
ALIGNED_DIR=$WORK_DIR/aligned

for REP in 01 02 03; do
  R1=$READS_DIR/sample_${REP}_1.fasta.gz
  R2=$READS_DIR/sample_${REP}_2.fasta.gz

  if [ ! -f "$R1" ]; then
    echo "  Skipping rep $REP — reads not found"
    continue
  fi

  SAMPLE="synth_rep${REP}"
  OUT=$ALIGNED_DIR/$SAMPLE
  mkdir -p $OUT

  echo "  Aligning $SAMPLE..."

  STAR --runMode alignReads \
    --runThreadN $THREADS \
    --readFilesCommand zcat \
    --genomeDir $STAR_INDEX \
    --sjdbGTFfile $GTF \
    --readFilesIn $R1 $R2 \
    --outSAMtype BAM SortedByCoordinate \
    --outSAMstrandField intronMotif \
    --outSAMunmapped Within \
    --outSAMattributes NH HI AS nM MD \
    --outFilterScoreMin 30 \
    --outFileNamePrefix ${OUT}/${SAMPLE}_ \
    --limitBAMsortRAM 30000000000

  samtools index ${OUT}/${SAMPLE}_Aligned.sortedByCoord.out.bam
  echo "  $SAMPLE done"
done

echo ""

# ── Step 3: Run dogcatcher with all detectors ────────────────────────────
echo "── Step 3: Running dogcatcher detectors ──"

for REP in 01 02 03; do
  BAM=$ALIGNED_DIR/synth_rep${REP}/synth_rep${REP}_Aligned.sortedByCoord.out.bam
  if [ ! -f "$BAM" ]; then continue; fi

  for DET in sliding_window changepoint hmm segmented bayesian_changepoint; do
    for WIN in 100 300 500; do
      OUTDIR=$WORK_DIR/results/rep${REP}_w${WIN}_${DET}
      SNAME=synth_rep${REP}_w${WIN}_${DET}

      echo "  $SNAME..."

      Rscript $SCRIPT_DIR/dogcatcher.R \
        --bam $BAM \
        --gtf $GTF \
        --output_dir $OUTDIR \
        --sample_name $SNAME \
        --detector $DET \
        --window_size $WIN \
        --coverage_pct 0.10 \
        --min_dog_length 4000 \
        --threads $THREADS
    done
  done
done

echo ""
echo "════════════════════════════════════════════════════════════════════════════"
echo "SYNTHETIC PIPELINE COMPLETE — $(date)"
echo "════════════════════════════════════════════════════════════════════════════"
echo ""
echo "Results: $WORK_DIR/results/"
echo "Truth:   $WORK_DIR/generated/synthetic_truth.tsv"
echo ""
echo "Next: download results and run benchmark_synthetic.py locally"
