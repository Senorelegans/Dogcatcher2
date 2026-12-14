#!/bin/bash
#SBATCH --job-name=starsolo_lb
#SBATCH --time=12:00:00
#SBATCH --ntasks=16
#SBATCH --mem=64G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --array=0-1
#SBATCH --output=/scratch/alpine/mame5141/longbench/te_enrichment/logs/starsolo_%A_%a.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/te_enrichment/logs/starsolo_%A_%a.err
# ══════════════════════════════════════════════════════════════════════════════
# STARsolo Multi-mapped Alignment — LongBench scRNA + snRNA
#
# Realigns with outFilterMultimapNmax 200 for stellarscope.
# Based on TEMPLATE/scRNA/01_starsolo_multi.sh
#
# Array: 0=scRNA, 1=snRNA
# After alignment, splits BAM per cell line (H146, H1975, H526) using
# barcode lists from annotations.
# ══════════════════════════════════════════════════════════════════════════════
set -e

export PATH="/curc/sw/install/R/4.4.0/bin:/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"

GENOME_DIR=/projects/mame5141/references/hg38/star-genome-human
GTF=/projects/mame5141/references/hg38/gencode_genes.gtf
WHITELIST=/projects/mame5141/references/10x/3M-february-2018.txt
FASTQ_DIR=/scratch/alpine/mame5141/longbench/fastq
ANNOT_DIR=/scratch/alpine/mame5141/longbench/annotations
OUTPUT_DIR=/scratch/alpine/mame5141/longbench/te_enrichment/starsolo_multi
THREADS=${SLURM_NTASKS:-16}

datatypes=("scRNA" "snRNA")
dtype=${datatypes[$SLURM_ARRAY_TASK_ID]}

mkdir -p "$OUTPUT_DIR" /scratch/alpine/mame5141/longbench/te_enrichment/logs

echo "════════════════════════════════════════════════════════════════════"
echo "STARsolo Multi — $dtype (multimap 200)"
echo "Started: $(date)"
echo "════════════════════════════════════════════════════════════════════"

# ── Step 1: STARsolo alignment ───────────────────────────────────────────────
TAGGED_BAM=${OUTPUT_DIR}/${dtype}_tagged.bam
if [ -f "$TAGGED_BAM" ]; then
  echo "$dtype already aligned, skipping to split"
else
  if [ "$dtype" == "scRNA" ]; then
    R1="/scratch/alpine/mame5141/longbench/fastq/scRNA/SC_GEX_L001_R1.fastq.gz,/scratch/alpine/mame5141/longbench/fastq/scRNA/SC_GEX_L002_R1.fastq.gz"
    R2="/scratch/alpine/mame5141/longbench/fastq/scRNA/SC_GEX_L001_R2.fastq.gz,/scratch/alpine/mame5141/longbench/fastq/scRNA/SC_GEX_L002_R2.fastq.gz"
  else
    R1="/scratch/alpine/mame5141/longbench/fastq/snRNA/SN_GEX_L001_R1.fastq.gz,/scratch/alpine/mame5141/longbench/fastq/snRNA/SN_GEX_L002_R1.fastq.gz"
    R2="/scratch/alpine/mame5141/longbench/fastq/snRNA/SN_GEX_L001_R2.fastq.gz,/scratch/alpine/mame5141/longbench/fastq/snRNA/SN_GEX_L002_R2.fastq.gz"
  fi

  STAR --runMode alignReads \
      --runThreadN $THREADS \
      --readFilesCommand zcat \
      --genomeDir $GENOME_DIR \
      --sjdbGTFfile $GTF \
      --readFilesIn $R2 $R1 \
      --soloType CB_UMI_Simple \
      --soloCBstart 1 --soloCBlen 16 \
      --soloUMIstart 17 --soloUMIlen 12 \
      --soloBarcodeReadLength 28 \
      --soloCBwhitelist $WHITELIST \
      --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts \
      --soloUMIfiltering MultiGeneUMI_CR \
      --soloUMIdedup 1MM_CR \
      --clipAdapterType CellRanger4 \
      --outFilterScoreMin 30 \
      --soloFeatures GeneFull Velocyto \
      --outFilterMultimapNmax 200 \
      --outFilterMultimapScoreRange 5 \
      --winAnchorMultimapNmax 200 \
      --outSAMmultNmax -1 \
      --limitOutSJcollapsed 5000000 \
      --outSAMtype BAM Unsorted \
      --outStd BAM_Unsorted \
      --outSAMunmapped Within \
      --outSAMattributes NH HI AS nM MD CR CY UR UY CB UB GX GN sS sQ sM \
      --outFileNamePrefix ${OUTPUT_DIR}/${dtype}_ \
      | python -c "
import pysam, sys
infile = pysam.AlignmentFile('-', 'rb')
outfile = pysam.AlignmentFile('${TAGGED_BAM}', 'wb', template=infile)
for read in infile:
    cr = read.get_tag('CR') if read.has_tag('CR') else None
    ur = read.get_tag('UR') if read.has_tag('UR') else None
    if cr: read.set_tag('CB', cr + '-1')
    if ur: read.set_tag('UB', ur)
    outfile.write(read)
outfile.close()
infile.close()
"
  echo "Alignment done: $(date)"
fi

# ── Step 2: Sort by coordinate + index ───────────────────────────────────────
SORTED_BAM=${OUTPUT_DIR}/${dtype}_sorted.bam
if [ ! -f "$SORTED_BAM" ]; then
  echo "Coordinate-sorting..."
  samtools sort -@ $THREADS -o "$SORTED_BAM" "$TAGGED_BAM"
  samtools index "$SORTED_BAM"
fi

# ── Step 3: Split by cell line ───────────────────────────────────────────────
PREFIX=$(echo "$dtype" | tr '[:upper:]' '[:lower:]')
for CELL in H146 H1975 H526; do
  BC=${ANNOT_DIR}/${PREFIX}/${CELL}_BC_list.txt
  OUT=${OUTPUT_DIR}/${CELL}_${dtype}.bam
  if [ -f "$OUT" ] && [ -f "${OUT}.bai" ]; then
    echo "$CELL $dtype already split"
  else
    echo "Splitting $CELL..."
    samtools view -b -D CB:$BC -o "$OUT" "$SORTED_BAM"
    samtools index "$OUT"
  fi
done

echo "Done: $(date)"
