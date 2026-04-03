#!/bin/bash
#SBATCH --job-name=dc_expr
#SBATCH --time=4:00:00
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --array=0-6
#SBATCH --output=/scratch/alpine/mame5141/sgnex/synthetic/expr_sweep/dc_%A_%a.out
#SBATCH --error=/scratch/alpine/mame5141/sgnex/synthetic/expr_sweep/dc_%A_%a.err

set -e
export PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"
export R_HOME=$(/curc/sw/install/R/4.4.0/bin/R RHOME)
export GTF_FILE="/projects/mame5141/references/hg38/gencode_genes.gtf"

EXPR_LEVELS=(10 25 50 100 250 500 1000)
EXPR=${EXPR_LEVELS[$SLURM_ARRAY_TASK_ID]}

SCRIPTS=/projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR
OUTDIR=/scratch/alpine/mame5141/sgnex/synthetic/expr_sweep
BAM=$OUTDIR/aligned/expr_${EXPR}x/expr_${EXPR}x_Aligned.sortedByCoord.out.bam
DCOUT=$OUTDIR/results

echo "Dogcatcher on expr_${EXPR}x"
echo "BAM: $BAM"

if [ ! -f "$BAM" ]; then
  echo "ERROR: BAM not found"
  exit 1
fi

for DET in bayesian_changepoint segmented; do
  echo "  Running $DET..."
  mkdir -p $DCOUT/expr_${EXPR}x_${DET}
  Rscript $SCRIPTS/dogcatcher.R \
    --bam $BAM \
    --gtf $GTF_FILE \
    --output $DCOUT/expr_${EXPR}x_${DET}/expr_${EXPR}x_${DET} \
    --window_size 500 \
    --min_dog_length 4000 \
    --min_exon_cov 3.0 \
    --detector $DET 2>&1 | tail -5
done

echo "Done: $(date)"
