#!/bin/bash
#SBATCH --job-name=art_synth
#SBATCH --time=4:00:00
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/sgnex/synthetic/artdeco/artdeco_%j.out
#SBATCH --error=/scratch/alpine/mame5141/sgnex/synthetic/artdeco/artdeco_%j.err

set -e
export PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"
export R_HOME=$(/curc/sw/install/R/4.4.0/bin/R RHOME)

OUTDIR=/scratch/alpine/mame5141/sgnex/synthetic/artdeco
BAMDIR=$OUTDIR/bams
SYNTH_ALIGNED=/scratch/alpine/mame5141/sgnex/synthetic/aligned

echo "ARTDeco — Synthetic bulk (rep01)"
echo "Start: $(date)"

# Setup directory structure
mkdir -p $BAMDIR

# Symlink BAM into ARTDeco bams directory
ln -sf $SYNTH_ALIGNED/synth_rep01/synth_rep01_Aligned.sortedByCoord.out.bam $BAMDIR/synth_rep01.bam
ln -sf $SYNTH_ALIGNED/synth_rep01/synth_rep01_Aligned.sortedByCoord.out.bam.bai $BAMDIR/synth_rep01.bam.bai

echo "BAM linked:"
ls -lh $BAMDIR/

# Run ARTDeco
# Polyester generates unstranded reads, so -stranded False
ARTDeco \
  -home-dir $OUTDIR \
  -bam-files-dir $BAMDIR \
  -gtf-file /projects/mame5141/references/hg38/gencode_genes.gtf \
  -chrom-sizes-file /projects/mame5141/references/hg38/hg38.chrom.sizes \
  -layout PE \
  -stranded False \
  -cpu 8

echo "Done: $(date)"
echo "DoGs output:"
ls -lh $OUTDIR/dogs/ 2>/dev/null || echo "No dogs directory"
cat $OUTDIR/dogs/dogs.bed 2>/dev/null | head -20 || echo "No dogs.bed"
