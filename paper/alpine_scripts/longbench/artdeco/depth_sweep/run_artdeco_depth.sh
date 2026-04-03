#!/bin/bash
#SBATCH --job-name=art_ds
#SBATCH --time=4:00:00
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --array=0-3
#SBATCH --output=/scratch/alpine/mame5141/longbench/depth_sweep/artdeco/art_ds_%A_%a.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/depth_sweep/artdeco/art_ds_%A_%a.err

set -e
export PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"
export R_HOME=$(/curc/sw/install/R/4.4.0/bin/R RHOME)

DEPTHS=(pct01 pct05 pct10 full)
DEPTH=${DEPTHS[$SLURM_ARRAY_TASK_ID]}

DSDIR=/scratch/alpine/mame5141/longbench/depth_sweep
OUTDIR=$DSDIR/artdeco/$DEPTH
BAMDIR=$OUTDIR/bams

echo "ARTDeco depth sweep — H1975 $DEPTH"
echo "Start: $(date)"

mkdir -p $BAMDIR

# Link the appropriate BAM
if [ "$DEPTH" == "full" ]; then
    BAM=/scratch/alpine/mame5141/longbench/aligned/H1975/H1975_Illumina_Aligned.sortedByCoord.out.bam
    ln -sf $BAM $BAMDIR/H1975_full.bam
    ln -sf ${BAM}.bai $BAMDIR/H1975_full.bam.bai
else
    BAM=$DSDIR/H1975_${DEPTH}.bam
    ln -sf $BAM $BAMDIR/H1975_${DEPTH}.bam
    ln -sf ${BAM}.bai $BAMDIR/H1975_${DEPTH}.bam.bai
fi

echo "BAM: $BAM"
ls -lh $BAMDIR/

ARTDeco \
  -home-dir $OUTDIR \
  -bam-files-dir $BAMDIR \
  -gtf-file /projects/mame5141/references/hg38/gencode_genes.gtf \
  -chrom-sizes-file /projects/mame5141/references/hg38/hg38.chrom.sizes \
  -layout PE \
  -stranded True \
  -orientation Forward \
  -cpu 8

echo "Done: $(date)"
echo "DoGs:"
wc -l $OUTDIR/dogs/all_dogs.bed 2>/dev/null || echo "No results"
