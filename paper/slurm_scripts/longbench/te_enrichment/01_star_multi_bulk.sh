#!/bin/bash
#SBATCH --job-name=star_lb_bulk
#SBATCH --time=6:00:00
#SBATCH --ntasks=16
#SBATCH --mem=48G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --array=0-2
#SBATCH --output=/scratch/alpine/mame5141/longbench/te_enrichment/logs/star_bulk_%A_%a.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/te_enrichment/logs/star_bulk_%A_%a.err
# ══════════════════════════════════════════════════════════════════════════════
# STAR Multi-mapped Alignment — LongBench bulk (H146, H1975, H526)
#
# Realigns with outFilterMultimapNmax 200 for telescope TE quantification.
# Based on TEMPLATE/BULK/01_star_multi.sh
# ══════════════════════════════════════════════════════════════════════════════
set -e

export PATH="/curc/sw/install/R/4.4.0/bin:/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"

GENOME_DIR=/projects/mame5141/references/hg38/star-genome-human
GTF=/projects/mame5141/references/hg38/gencode_genes.gtf
FASTQ_DIR=/scratch/alpine/mame5141/longbench/fastq
OUTPUT_DIR=/scratch/alpine/mame5141/longbench/te_enrichment/aligned_multi
THREADS=${SLURM_NTASKS:-16}

samples=("H146" "H1975" "H526")
sample=${samples[$SLURM_ARRAY_TASK_ID]}

mkdir -p "$OUTPUT_DIR" /scratch/alpine/mame5141/longbench/te_enrichment/logs

echo "════════════════════════════════════════════════════════════════════"
echo "STAR Multi — $sample (multimap 200)"
echo "Started: $(date)"
echo "════════════════════════════════════════════════════════════════════"

BAM=${OUTPUT_DIR}/${sample}_Aligned.sortedByCoord.out.bam
if [ -f "$BAM" ] && [ -f "${BAM}.bai" ]; then
  echo "$sample already aligned, skipping"
  exit 0
fi

R1=${FASTQ_DIR}/${sample}/${sample}_R1.fastq.gz
R2=${FASTQ_DIR}/${sample}/${sample}_R2.fastq.gz

STAR --runMode alignReads \
    --runThreadN $THREADS \
    --readFilesCommand zcat \
    --genomeDir $GENOME_DIR \
    --sjdbGTFfile $GTF \
    --readFilesIn $R1 $R2 \
    --outSAMtype BAM SortedByCoordinate \
    --outSAMstrandField intronMotif \
    --outSAMunmapped Within \
    --outSAMattributes NH HI AS nM MD \
    --outFilterScoreMin 30 \
    --outFilterMultimapNmax 200 \
    --outFilterMultimapScoreRange 5 \
    --winAnchorMultimapNmax 200 \
    --outSAMmultNmax -1 \
    --limitBAMsortRAM 30000000000 \
    --outFileNamePrefix ${OUTPUT_DIR}/${sample}_

samtools index ${OUTPUT_DIR}/${sample}_Aligned.sortedByCoord.out.bam

echo "Done: $(date)"
