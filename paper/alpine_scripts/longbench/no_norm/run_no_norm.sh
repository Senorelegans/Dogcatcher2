#!/bin/bash
#SBATCH --job-name=no_norm
#SBATCH --time=4:00:00
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --array=0-5
#SBATCH --output=/scratch/alpine/mame5141/longbench/no_norm/nn_%A_%a.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/no_norm/nn_%A_%a.err

set -e
export PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"
export R_HOME=$(/curc/sw/install/R/4.4.0/bin/R RHOME)
export GTF_FILE="/projects/mame5141/references/hg38/gencode_genes.gtf"

# 6 jobs: 3 cell lines × 2 detectors (bayesian_cp, segmented)
CELLS=(H146 H146 H1975 H1975 H526 H526)
DETS=(bayesian_changepoint segmented bayesian_changepoint segmented bayesian_changepoint segmented)

CELL=${CELLS[$SLURM_ARRAY_TASK_ID]}
DET=${DETS[$SLURM_ARRAY_TASK_ID]}

SCRIPTS=/projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR
BAM=/scratch/alpine/mame5141/longbench/aligned/${CELL}/${CELL}_Illumina_Aligned.sortedByCoord.out.bam
OUTDIR=/scratch/alpine/mame5141/longbench/no_norm/${CELL}_${DET}

echo "No-normalization ablation: ${CELL} ${DET}"
echo "Start: $(date)"

mkdir -p $OUTDIR
Rscript $SCRIPTS/dogcatcher.R \
  --bam $BAM \
  --gtf $GTF_FILE \
  --output $OUTDIR/${CELL}_${DET}_nonorm \
  --window_size 500 \
  --min_dog_length 4000 \
  --min_exon_cov 3.0 \
  --no_normalize \
  --detector $DET 2>&1 | tail -10

echo "Done: $(date)"
