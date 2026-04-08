#!/bin/bash
#SBATCH --job-name=art_H526
#SBATCH --time=4:00:00
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/longbench/artdeco/H526/artdeco_%j.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/artdeco/H526/artdeco_%j.err

set -e
export PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"
export R_HOME=$(/curc/sw/install/R/4.4.0/bin/R RHOME)

echo "ARTDeco — H526 bulk Illumina"
echo "Start: $(date)"

ARTDeco \
  -home-dir /scratch/alpine/mame5141/longbench/artdeco/H526 \
  -bam-files-dir /scratch/alpine/mame5141/longbench/artdeco/H526/bams \
  -gtf-file /projects/mame5141/references/hg38/gencode_genes.gtf \
  -chrom-sizes-file /projects/mame5141/references/hg38/hg38.chrom.sizes \
  -layout PE \
  -stranded True \
  -orientation Forward \
  -cpu 8

echo "Done: $(date)"
ls -lh /scratch/alpine/mame5141/longbench/artdeco/H526/dogs/ 2>/dev/null || echo "No dogs directory"
