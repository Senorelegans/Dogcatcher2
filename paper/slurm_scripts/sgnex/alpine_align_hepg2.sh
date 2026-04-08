#!/bin/bash
#SBATCH --job-name=hepg2_align
#SBATCH --time=6:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --mem=64G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=hepg2_align_%j.out
#SBATCH --error=hepg2_align_%j.err

# ══════════════════════════════════════════════════════════════════════════════
# ALIGN ALL HEPG2 SG-NEx DATA ON ALPINE
#
# Downloads (if needed) and aligns:
#   - 3x Illumina PE150 replicates (STAR) — for Dogcatcher short-read input
#   - 1x PacBio IsoSeq (minimap2)         — long-read ground truth
#   - 1x ONT direct RNA (minimap2)         — orthogonal long-read confirmation
#
# Prerequisites:
#   - STAR index at /projects/mame5141/references/hg38/star-genome-human/
#     (build with: sbatch alpine_build_star_index.sh)
#   - hg38.fa at /projects/mame5141/references/hg38/
#
# Usage:
#   sbatch alpine_align_hepg2.sh
#
# Output: /scratch/alpine/mame5141/sgnex/aligned/
#
# Pull results to local Mac:
#   rsync -av "dtn:/scratch/alpine/mame5141/sgnex/aligned/" ~/data/sgnex/aligned/
# ══════════════════════════════════════════════════════════════════════════════
set -euo pipefail

# ── Paths ─────────────────────────────────────────────────────────────────
WORK_DIR=/scratch/alpine/mame5141/sgnex
FASTQ_DIR=$WORK_DIR/fastq
ALIGNED_DIR=$WORK_DIR/aligned
REF_DIR=/projects/mame5141/references/hg38
GENOME_FA=$REF_DIR/hg38.fa
STAR_INDEX=$REF_DIR/star-genome-human
GTF=$REF_DIR/gencode_genes.gtf
MINIMAP2=/projects/mame5141/minimap2-2.30_x64-linux/minimap2
THREADS=16

S3="https://sg-nex-data.s3.ap-southeast-1.amazonaws.com/data"

# ── Setup ─────────────────────────────────────────────────────────────────
module purge
module load star
module load samtools

mkdir -p "$FASTQ_DIR" "$ALIGNED_DIR"
cd "$WORK_DIR"

# ── Reuse existing PacBio BAM from previous pipeline run ──────────────────
# The alpine_align_sgnex.sh run on 2026-03-18 already aligned PacBio to
# /scratch/alpine/mame5141/sgnex/hepg2_long_aligned.bam — symlink it
EXISTING_PACBIO="$WORK_DIR/hepg2_long_aligned.bam"
PACBIO_BAM="$ALIGNED_DIR/HepG2_PacBio_aligned.bam"
if [ -f "$EXISTING_PACBIO" ] && [ ! -f "$PACBIO_BAM" ]; then
  echo "Symlinking existing PacBio BAM..."
  ln -sf "$EXISTING_PACBIO" "$PACBIO_BAM"
  ln -sf "${EXISTING_PACBIO}.bai" "${PACBIO_BAM}.bai"
fi

# ── Reuse existing FASTQs from previous download ─────────────────────────
# Previous run downloaded to $WORK_DIR flat — symlink into fastq/ dir
for f in "$WORK_DIR"/SGNex_HepG2_*.fastq.gz; do
  [ -f "$f" ] || continue
  base=$(basename "$f")
  if [ ! -f "$FASTQ_DIR/$base" ]; then
    ln -sf "$f" "$FASTQ_DIR/$base"
  fi
done

echo "════════════════════════════════════════════════════════════════════════════"
echo "HEPG2 MULTI-PLATFORM ALIGNMENT — Alpine"
echo "════════════════════════════════════════════════════════════════════════════"
echo "Start: $(date)"
echo "Threads: $THREADS"
echo ""

# ── Verify STAR index ────────────────────────────────────────────────────
if [ ! -f "$STAR_INDEX/SA" ] || [ ! -f "$STAR_INDEX/Genome" ]; then
  echo "ERROR: STAR index not found at $STAR_INDEX"
  echo "Run: sbatch alpine_build_star_index.sh"
  exit 1
fi
echo "STAR index: $STAR_INDEX"

# ── Verify minimap2 ──────────────────────────────────────────────────────
if [ ! -x "$MINIMAP2" ]; then
  # Fall back to module or conda
  if command -v minimap2 &>/dev/null; then
    MINIMAP2=minimap2
  else
    echo "ERROR: minimap2 not found at $MINIMAP2 and not in PATH"
    exit 1
  fi
fi
echo "minimap2: $MINIMAP2"
echo ""

# ══════════════════════════════════════════════════════════════════════════════
# STEP 1: Download FASTQs from S3 (skips if already present)
# ══════════════════════════════════════════════════════════════════════════════
echo "── Step 1: Download FASTQs ───────────────────────────────────────────"

download() {
  local url="$1"
  local dest="$2"
  local label="$3"
  if [ -f "$dest" ]; then
    echo "  $label — exists, skipping"
  else
    echo "  $label — downloading..."
    curl -L -C - -o "$dest" "$url"
  fi
}

# Illumina PE150 — 3 replicates
for REP in 2 4 5; do
  SAMPLE="SGNex_HepG2_Illumina_replicate${REP}_run1"
  download \
    "${S3}/sequencing_data_illumina/fastq/${SAMPLE}/${SAMPLE}_R1.fastq.gz" \
    "$FASTQ_DIR/${SAMPLE}_R1.fastq.gz" \
    "Illumina rep${REP} R1"
  download \
    "${S3}/sequencing_data_illumina/fastq/${SAMPLE}/${SAMPLE}_R2.fastq.gz" \
    "$FASTQ_DIR/${SAMPLE}_R2.fastq.gz" \
    "Illumina rep${REP} R2"
done

# PacBio IsoSeq — check both possible filenames (flat from old run, or in fastq/)
download \
  "${S3}/sequencing_data_pacbio/fastq/SGNex_HepG2_PacBio-SMRTcell_replicate7_run1/SGNex_HepG2_PacBio-SMRTcell_replicate7_run1.fastq.gz" \
  "$FASTQ_DIR/SGNex_HepG2_PacBio.fastq.gz" \
  "PacBio IsoSeq"

# ONT direct RNA
download \
  "${S3}/sequencing_data_ont/fastq/SGNex_HepG2_directRNA_replicate5_run1/SGNex_HepG2_directRNA_replicate5_run1.fastq.gz" \
  "$FASTQ_DIR/SGNex_HepG2_directRNA_replicate5_run1.fastq.gz" \
  "ONT direct RNA"

echo ""
echo "FASTQs:"
ls -lh "$FASTQ_DIR"/SGNex_HepG2_*.fastq.gz
echo ""

# ══════════════════════════════════════════════════════════════════════════════
# STEP 2: PacBio long-read alignment (minimap2 splice:hq)
# ══════════════════════════════════════════════════════════════════════════════
echo "── Step 2: PacBio alignment (minimap2 splice:hq) ─────────────────────"

PACBIO_BAM="$ALIGNED_DIR/HepG2_PacBio_aligned.bam"
if [ -f "$PACBIO_BAM" ] && [ -f "${PACBIO_BAM}.bai" ]; then
  echo "  Already aligned: $PACBIO_BAM"
else
  echo "  Aligning PacBio... $(date)"
  $MINIMAP2 -ax splice:hq -uf --secondary=no -t $THREADS \
    "$GENOME_FA" "$FASTQ_DIR/SGNex_HepG2_PacBio.fastq.gz" \
    | samtools sort -@ $THREADS -o "$PACBIO_BAM"
  samtools index "$PACBIO_BAM"
  echo "  Done: $(date)"
fi
samtools flagstat "$PACBIO_BAM" | head -3
echo ""

# ══════════════════════════════════════════════════════════════════════════════
# STEP 3: ONT direct RNA alignment (minimap2 splice)
# ══════════════════════════════════════════════════════════════════════════════
echo "── Step 3: ONT direct RNA alignment (minimap2 splice) ────────────────"

ONT_BAM="$ALIGNED_DIR/HepG2_ONT_dRNA_aligned.bam"
if [ -f "$ONT_BAM" ] && [ -f "${ONT_BAM}.bai" ]; then
  echo "  Already aligned: $ONT_BAM"
else
  echo "  Aligning ONT dRNA... $(date)"
  $MINIMAP2 -ax splice -uf --secondary=no -t $THREADS \
    "$GENOME_FA" "$FASTQ_DIR/SGNex_HepG2_directRNA_replicate5_run1.fastq.gz" \
    | samtools sort -@ $THREADS -o "$ONT_BAM"
  samtools index "$ONT_BAM"
  echo "  Done: $(date)"
fi
samtools flagstat "$ONT_BAM" | head -3
echo ""

# ══════════════════════════════════════════════════════════════════════════════
# STEP 4: Illumina STAR alignments (3 replicates)
# ══════════════════════════════════════════════════════════════════════════════
echo "── Step 4: Illumina STAR alignments (3 replicates) ──────────────────"

for REP in 2 4 5; do
  SAMPLE="HepG2_Illumina_rep${REP}"
  SAMPLE_DIR="$ALIGNED_DIR/$SAMPLE"
  STAR_BAM="${SAMPLE_DIR}/${SAMPLE}_Aligned.sortedByCoord.out.bam"

  if [ -f "$STAR_BAM" ] && [ -f "${STAR_BAM}.bai" ]; then
    echo "  Rep $REP — already aligned"
    continue
  fi

  mkdir -p "$SAMPLE_DIR"
  R1="$FASTQ_DIR/SGNex_HepG2_Illumina_replicate${REP}_run1_R1.fastq.gz"
  R2="$FASTQ_DIR/SGNex_HepG2_Illumina_replicate${REP}_run1_R2.fastq.gz"

  echo "  Rep $REP — aligning with STAR... $(date)"
  STAR --runMode alignReads \
    --runThreadN $THREADS \
    --readFilesCommand zcat \
    --genomeDir "$STAR_INDEX" \
    --sjdbGTFfile "$GTF" \
    --readFilesIn "$R1" "$R2" \
    --outSAMtype BAM SortedByCoordinate \
    --outSAMstrandField intronMotif \
    --outSAMunmapped Within \
    --outSAMattributes NH HI AS nM MD \
    --outFilterScoreMin 30 \
    --outFileNamePrefix "${SAMPLE_DIR}/${SAMPLE}_" \
    --limitBAMsortRAM 30000000000

  samtools index "$STAR_BAM"
  echo "  Rep $REP done: $(date)"
  samtools flagstat "$STAR_BAM" | head -3
  echo ""
done

# ══════════════════════════════════════════════════════════════════════════════
# Summary
# ══════════════════════════════════════════════════════════════════════════════
echo ""
echo "════════════════════════════════════════════════════════════════════════════"
echo "ALIGNMENT COMPLETE — $(date)"
echo "════════════════════════════════════════════════════════════════════════════"
echo ""
echo "Outputs:"
echo "  Long reads:"
ls -lh "$ALIGNED_DIR"/HepG2_PacBio_aligned.bam "$ALIGNED_DIR"/HepG2_ONT_dRNA_aligned.bam 2>/dev/null
echo ""
echo "  Short reads:"
for REP in 2 4 5; do
  ls -lh "$ALIGNED_DIR/HepG2_Illumina_rep${REP}/HepG2_Illumina_rep${REP}_Aligned.sortedByCoord.out.bam" 2>/dev/null
done
echo ""
echo "════════════════════════════════════════════════════════════════════════════"
echo "Pull to local Mac:"
echo "  rsync -av 'dtn:/scratch/alpine/mame5141/sgnex/aligned/' ~/data/sgnex/aligned/"
echo ""
echo "Next steps (on local machine):"
echo "  # Generate ground truth from long reads:"
echo "  Rscript dogcatcher_longread_truth.R --bam ~/data/sgnex/aligned/HepG2_PacBio_aligned.bam \\"
echo "    --gtf ~/references/hg38/gencode_genes.gtf --output results/truth/HepG2_longread_truth.tsv"
echo ""
echo "  # Run dogcatcher on Illumina:"
echo "  Rscript dogcatcher.R --bam ~/data/sgnex/aligned/HepG2_Illumina_rep2/HepG2_Illumina_rep2_Aligned.sortedByCoord.out.bam \\"
echo "    --gtf ~/references/hg38/gencode_genes.gtf --export_windows --output results/HepG2_rep2"
echo ""
echo "  # Benchmark:"
echo "  Rscript dogcatcher_benchmark.R --truth results/truth/HepG2_longread_truth.tsv \\"
echo "    --windows results/HepG2_rep2_windows.tsv --output results/benchmark/HepG2_real"
echo "════════════════════════════════════════════════════════════════════════════"
