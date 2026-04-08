#!/bin/bash
#SBATCH --job-name=dc_ds
#SBATCH --time=4:00:00
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --array=0-11
#SBATCH --output=/scratch/alpine/mame5141/longbench/depth_sweep_all/dc_ds_%A_%a.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/depth_sweep_all/dc_ds_%A_%a.err

set -e
export PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"
export R_HOME=$(/curc/sw/install/R/4.4.0/bin/R RHOME)
export GTF_FILE="/projects/mame5141/references/hg38/gencode_genes.gtf"

CELLS=(H146 H146 H146 H146 H146 H146 H526 H526 H526 H526 H526 H526)
PCTS=(1 5 10 25 50 75 1 5 10 25 50 75)

CELL=${CELLS[$SLURM_ARRAY_TASK_ID]}
PCT=${PCTS[$SLURM_ARRAY_TASK_ID]}

SCRIPTS=/projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR
OUTDIR=/scratch/alpine/mame5141/longbench/depth_sweep_all
BAM=$OUTDIR/${CELL}_pct${PCT}.bam
DCOUT=$OUTDIR/results

echo "Dogcatcher depth sweep: ${CELL} ${PCT}%"
echo "BAM: $BAM"

if [ ! -f "$BAM" ]; then
  echo "ERROR: BAM not found"
  exit 1
fi

for DET in bayesian_changepoint segmented; do
  echo "  Running $DET..."
  mkdir -p $DCOUT/${CELL}_pct${PCT}_${DET}
  Rscript $SCRIPTS/dogcatcher.R \
    --bam $BAM \
    --gtf $GTF_FILE \
    --output $DCOUT/${CELL}_pct${PCT}_${DET}/${CELL}_pct${PCT}_${DET} \
    --window_size 500 \
    --min_dog_length 4000 \
    --min_exon_cov 3.0 \
    --detector $DET 2>&1 | tail -5
done

echo "Done: $(date)"
