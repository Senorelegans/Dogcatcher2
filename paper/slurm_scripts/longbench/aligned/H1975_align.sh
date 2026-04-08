#!/bin/bash
#SBATCH --job-name=lb_H1975
#SBATCH --time=6:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --mem=60G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/longbench/aligned/H1975/H1975_align_%j.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/aligned/H1975/H1975_align_%j.err

set -e
export PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:$PATH"

echo "════════════════════════════════════════════════════════════════════════════"
echo "LONGBENCH ALIGNMENT — H1975"
echo "════════════════════════════════════════════════════════════════════════════"
echo "Start: $(date)"

# ── Illumina STAR ──
STAR_BAM=/scratch/alpine/mame5141/longbench/aligned/H1975/H1975_Illumina_Aligned.sortedByCoord.out.bam
if [ -f "$STAR_BAM" ] && [ -f "${STAR_BAM}.bai" ]; then
  echo "Illumina already aligned"
else
  echo "── STAR Illumina ──"
  STAR --runMode alignReads \
    --runThreadN 16 \
    --readFilesCommand zcat \
    --genomeDir /projects/mame5141/references/hg38/star-genome-human \
    --sjdbGTFfile /projects/mame5141/references/hg38/gencode_genes.gtf \
    --readFilesIn /scratch/alpine/mame5141/longbench/fastq/H1975/H1975_R1.fastq.gz /scratch/alpine/mame5141/longbench/fastq/H1975/H1975_R2.fastq.gz \
    --outSAMtype BAM SortedByCoordinate \
    --outSAMstrandField intronMotif \
    --outSAMunmapped Within \
    --outSAMattributes NH HI AS nM MD \
    --outFilterScoreMin 30 \
    --outFileNamePrefix /scratch/alpine/mame5141/longbench/aligned/H1975/H1975_Illumina_ \
    --limitBAMsortRAM 30000000000
  samtools index $STAR_BAM
  echo "Illumina done: $(date)"
fi

# ── PacBio Kinnex minimap2 ──
PB_BAM=/scratch/alpine/mame5141/longbench/aligned/H1975/H1975_PacBio_aligned.bam
if [ -f "$PB_BAM" ] && [ -f "${PB_BAM}.bai" ]; then
  echo "PacBio already aligned"
else
  echo "── minimap2 PacBio ──"
  /projects/mame5141/minimap2-2.30_x64-linux/minimap2 -ax splice:hq -uf --secondary=no -t 16 \
    /projects/mame5141/references/hg38/hg38.fa /scratch/alpine/mame5141/longbench/fastq/H1975/H1975_PacBio.fastq.gz \
    | samtools sort -@ 16 -o $PB_BAM
  samtools index $PB_BAM
  echo "PacBio done: $(date)"
fi

# ── ONT dRNA minimap2 ──
ONT_BAM=/scratch/alpine/mame5141/longbench/aligned/H1975/H1975_ONT_dRNA_aligned.bam
if [ -f "$ONT_BAM" ] && [ -f "${ONT_BAM}.bai" ]; then
  echo "ONT already aligned"
else
  echo "── minimap2 ONT ──"
  /projects/mame5141/minimap2-2.30_x64-linux/minimap2 -ax splice -uf --secondary=no -t 16 \
    /projects/mame5141/references/hg38/hg38.fa /scratch/alpine/mame5141/longbench/fastq/H1975/H1975_ONT_dRNA.fastq.gz \
    | samtools sort -@ 16 -o $ONT_BAM
  samtools index $ONT_BAM
  echo "ONT done: $(date)"
fi

echo ""
echo "COMPLETE — H1975 — $(date)"
ls -lh /scratch/alpine/mame5141/longbench/aligned/H1975/*.bam
