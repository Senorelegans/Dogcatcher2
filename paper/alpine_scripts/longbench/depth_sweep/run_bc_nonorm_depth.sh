#!/bin/bash
#SBATCH --job-name=nn_ds
#SBATCH --time=4:00:00
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --array=0-6
#SBATCH --output=/scratch/alpine/mame5141/longbench/depth_sweep/nn_ds_%A_%a.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/depth_sweep/nn_ds_%A_%a.err

set -e
export PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"
export R_HOME=$(/curc/sw/install/R/4.4.0/bin/R RHOME)
export GTF_FILE="/projects/mame5141/references/hg38/gencode_genes.gtf"

DEPTHS=(pct01 pct05 pct10 pct25 pct50 pct75 full)
DEPTH=${DEPTHS[$SLURM_ARRAY_TASK_ID]}

SCRIPTS=/projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR
DSDIR=/scratch/alpine/mame5141/longbench/depth_sweep
DCOUT=$DSDIR/results

if [ "$DEPTH" == "full" ]; then
  BAM=/scratch/alpine/mame5141/longbench/aligned/H1975/H1975_Illumina_Aligned.sortedByCoord.out.bam
else
  BAM=$DSDIR/H1975_${DEPTH}.bam
fi

echo "Bayesian CP NO NORM depth sweep: H1975 $DEPTH"

mkdir -p $DCOUT/${DEPTH}_bayesian_changepoint_nonorm
Rscript $SCRIPTS/dogcatcher.R \
  --bam $BAM \
  --gtf $GTF_FILE \
  --output $DCOUT/${DEPTH}_bayesian_changepoint_nonorm/H1975_${DEPTH}_bc_nonorm \
  --window_size 500 \
  --min_dog_length 4000 \
  --min_exon_cov 3.0 \
  --no_normalize \
  --detector bayesian_changepoint 2>&1 | tail -5

echo "Done: $(date)"
