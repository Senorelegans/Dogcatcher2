#!/bin/bash
#SBATCH --job-name=artdeco_ont
#SBATCH --time=2:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/sgnex/validation/artdeco_ont/artdeco_ont_%j.out
#SBATCH --error=/scratch/alpine/mame5141/sgnex/validation/artdeco_ont/artdeco_ont_%j.err

set -e
export PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"
export R_HOME=$(/curc/sw/install/R/4.4.0/bin/R RHOME)

BASE=/scratch/alpine/mame5141/sgnex/validation/artdeco_ont
GTF=/projects/mame5141/references/hg38/gencode_genes.gtf
CHROM_SIZES=/projects/mame5141/references/hg38/hg38.chrom.sizes

echo "ARTDeco on ONT dRNA — default params, stranded forward"
echo "Start: $(date)"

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
