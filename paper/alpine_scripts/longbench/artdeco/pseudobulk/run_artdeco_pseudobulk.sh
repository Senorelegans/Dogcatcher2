#!/bin/bash
#SBATCH --job-name=art_pb
#SBATCH --time=4:00:00
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --array=0-5
#SBATCH --output=/scratch/alpine/mame5141/longbench/artdeco/pseudobulk/art_pb_%A_%a.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/artdeco/pseudobulk/art_pb_%A_%a.err

set -e
export PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"
export R_HOME=$(/curc/sw/install/R/4.4.0/bin/R RHOME)

# 6 jobs: 3 cell lines × 2 assays
CELLS=(H146 H1975 H526 H146 H1975 H526)
ASSAYS=(scRNA scRNA scRNA snRNA snRNA snRNA)

CELL=${CELLS[$SLURM_ARRAY_TASK_ID]}
ASSAY=${ASSAYS[$SLURM_ARRAY_TASK_ID]}

BAM=/scratch/alpine/mame5141/longbench/aligned/${ASSAY}/${CELL}_${ASSAY}_illumina.bam
OUTDIR=/scratch/alpine/mame5141/longbench/artdeco/pseudobulk/${CELL}_${ASSAY}
BAMDIR=$OUTDIR/bams

echo "ARTDeco pseudobulk — ${CELL} ${ASSAY}"
echo "Start: $(date)"
echo "BAM: $BAM"

if [ ! -f "$BAM" ]; then
  echo "ERROR: BAM not found: $BAM"
  exit 1
fi

mkdir -p $BAMDIR

# Symlink BAM
ln -sf $BAM $BAMDIR/${CELL}_${ASSAY}.bam
ln -sf ${BAM}.bai $BAMDIR/${CELL}_${ASSAY}.bam.bai 2>/dev/null

# Index if needed
if [ ! -f "${BAM}.bai" ] && [ ! -f "$(echo $BAM | sed 's/.bam$/.bai/')" ]; then
  echo "Indexing BAM..."
  samtools index $BAM
  ln -sf ${BAM}.bai $BAMDIR/${CELL}_${ASSAY}.bam.bai
fi

# scRNA/snRNA is 3' biased, unstranded from 10x
ARTDeco \
  -home-dir $OUTDIR \
  -bam-files-dir $BAMDIR \
  -gtf-file /projects/mame5141/references/hg38/gencode_genes.gtf \
  -chrom-sizes-file /projects/mame5141/references/hg38/hg38.chrom.sizes \
  -layout SE \
  -stranded False \
  -cpu 8

echo "Done: $(date)"
echo "DoGs:"
wc -l $OUTDIR/dogs/all_dogs.bed 2>/dev/null || echo "No results"
