#!/bin/bash
#SBATCH --job-name=artdeco
#SBATCH --time=1:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/sgnex/validation/artdeco/artdeco_%j.out
#SBATCH --error=/scratch/alpine/mame5141/sgnex/validation/artdeco/artdeco_%j.err

set -e
export PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"
export R_HOME=$(/curc/sw/install/R/4.4.0/bin/R RHOME)

BASE=/scratch/alpine/mame5141/sgnex/validation/artdeco
GTF=/projects/mame5141/references/hg38/gencode_genes.gtf
CHROM_SIZES=/projects/mame5141/references/hg38/hg38.chrom.sizes

echo "ARTDeco on PacBio — default params, stranded forward"
echo "Start: $(date)"

# Step 1: Preprocess
ARTDeco \
  -mode preprocess \
  -home-dir $BASE \
  -bam-files-dir $BASE/bams \
  -gtf-file $GTF \
  -chrom-sizes-file $CHROM_SIZES \
  -layout SE \
  -stranded True \
  -orientation Forward \
  -cpu 8

# Step 2: Get DoGs
ARTDeco \
  -mode get_dogs \
  -home-dir $BASE \
  -bam-files-dir $BASE/bams \
  -gtf-file $GTF \
  -chrom-sizes-file $CHROM_SIZES \
  -layout SE \
  -stranded True \
  -orientation Forward \
  -cpu 8

echo "Done: $(date)"
ls -lhR $BASE/dogs/ 2>/dev/null
