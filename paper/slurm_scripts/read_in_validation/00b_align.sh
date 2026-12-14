#!/bin/bash
#SBATCH --job-name=readin_star
#SBATCH --time=6:00:00
#SBATCH --ntasks=8
#SBATCH --mem=48G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --array=0-5
#SBATCH --dependency=afterok:REPLACE_WITH_DOWNLOAD_JOBID
#SBATCH --output=/scratch/alpine/mame5141/read_in_validation/logs/align_%A_%a.out
#SBATCH --error=/scratch/alpine/mame5141/read_in_validation/logs/align_%A_%a.err

# ══════════════════════════════════════════════════════════════════════════════
# Read-in gene validation — Align FASTQs to hg38 with STAR
# Array job: one sample per task
# Depends on 00a_download.sh completing
#
# Usage:
#   DL_JOB=$(sbatch --parsable 00a_download.sh)
#   sbatch --dependency=afterok:$DL_JOB 00b_align.sh
# ══════════════════════════════════════════════════════════════════════════════
set -e
export PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:$PATH"

OUTDIR=/scratch/alpine/mame5141/read_in_validation
FASTQDIR=$OUTDIR/fastq
BAMDIR=$OUTDIR/aligned
GTF=/projects/mame5141/references/hg38/gencode_genes.gtf
GENOME=/projects/mame5141/references/hg38/star-genome-human

mkdir -p $BAMDIR

# Sample manifest
SRRS=(SRR7071094 SRR7071095 SRR7071096 SRR7071097 SRR7071098 SRR7071099)
NAMES=(MDM_Mock_r3 MDM_Mock_r4 MDM_H5N1_r3 MDM_H5N1_r4 MDM_dNS1_r1 MDM_dNS1_r2)

SRR=${SRRS[$SLURM_ARRAY_TASK_ID]}
SAMPLE=${NAMES[$SLURM_ARRAY_TASK_ID]}

echo "═══ Aligning $SAMPLE ($SRR) ═══"

# Skip if already aligned
if [ -f "$BAMDIR/${SAMPLE}_Aligned.sortedByCoord.out.bam.bai" ]; then
    echo "Already aligned: $SAMPLE"
    exit 0
fi

# Auto-detect SE vs PE
if [ -f "$FASTQDIR/${SRR}_1.fastq.gz" ] && [ -f "$FASTQDIR/${SRR}_2.fastq.gz" ]; then
    READS="$FASTQDIR/${SRR}_1.fastq.gz $FASTQDIR/${SRR}_2.fastq.gz"
    echo "Paired-end reads detected"
elif [ -f "$FASTQDIR/${SRR}_1.fastq.gz" ]; then
    READS="$FASTQDIR/${SRR}_1.fastq.gz"
    echo "Single-end reads detected (from --split-files)"
elif [ -f "$FASTQDIR/${SRR}.fastq.gz" ]; then
    READS="$FASTQDIR/${SRR}.fastq.gz"
    echo "Single-end reads detected"
else
    echo "ERROR: No fastq found for $SRR in $FASTQDIR"
    ls -lh $FASTQDIR/${SRR}* 2>/dev/null
    exit 1
fi

# Clean up any previous partial run
rm -rf $BAMDIR/${SAMPLE}__STARtmp $BAMDIR/${SAMPLE}__STARgenome

STAR --runThreadN 8 \
    --genomeDir $GENOME \
    --readFilesIn $READS \
    --readFilesCommand zcat \
    --outSAMtype BAM SortedByCoordinate \
    --outFileNamePrefix $BAMDIR/${SAMPLE}_ \
    --sjdbGTFfile $GTF \
    --outSAMstrandField intronMotif \
    --quantMode GeneCounts

samtools index $BAMDIR/${SAMPLE}_Aligned.sortedByCoord.out.bam

echo "═══ Done: $SAMPLE ═══"
ls -lh $BAMDIR/${SAMPLE}_Aligned.sortedByCoord.out.bam
