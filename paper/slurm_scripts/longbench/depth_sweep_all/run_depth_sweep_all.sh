#!/bin/bash
#SBATCH --job-name=ds_all
#SBATCH --time=6:00:00
#SBATCH --ntasks=16
#SBATCH --mem=48G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --array=0-11
#SBATCH --output=/scratch/alpine/mame5141/longbench/depth_sweep_all/ds_%A_%a.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/depth_sweep_all/ds_%A_%a.err

set -e
export PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"
export R_HOME=$(/curc/sw/install/R/4.4.0/bin/R RHOME)
export GTF_FILE="/projects/mame5141/references/hg38/gencode_genes.gtf"

# 12 jobs: 2 cell lines × 6 depths (skip full — already have it)
CELLS=(H146 H146 H146 H146 H146 H146 H526 H526 H526 H526 H526 H526)
PCTS=(1 5 10 25 50 75 1 5 10 25 50 75)
SEEDS=(101 105 110 125 150 175 101 105 110 125 150 175)

CELL=${CELLS[$SLURM_ARRAY_TASK_ID]}
PCT=${PCTS[$SLURM_ARRAY_TASK_ID]}
SEED=${SEEDS[$SLURM_ARRAY_TASK_ID]}

SCRIPTS=/projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR
OUTDIR=/scratch/alpine/mame5141/longbench/depth_sweep_all
FULL_BAM=/scratch/alpine/mame5141/longbench/aligned/${CELL}/${CELL}_Illumina_Aligned.sortedByCoord.out.bam

echo "Depth sweep: ${CELL} ${PCT}%"
echo "Start: $(date)"

# Step 1: Downsample
# samtools -s SEED.FRAC where FRAC is the decimal part (e.g., 101.01 for 1%)
DS_BAM=$OUTDIR/${CELL}_pct${PCT}.bam

# Build proper samtools subsample fraction
if [ "$PCT" -eq 1 ]; then SFRAC="${SEED}.01"
elif [ "$PCT" -eq 5 ]; then SFRAC="${SEED}.05"
elif [ "$PCT" -eq 10 ]; then SFRAC="${SEED}.10"
elif [ "$PCT" -eq 25 ]; then SFRAC="${SEED}.25"
elif [ "$PCT" -eq 50 ]; then SFRAC="${SEED}.50"
elif [ "$PCT" -eq 75 ]; then SFRAC="${SEED}.75"
fi

if [ ! -f "$DS_BAM" ]; then
  echo "── Downsampling to ${PCT}% (samtools -s ${SFRAC}) ──"
  samtools view -bs ${SFRAC} $FULL_BAM | samtools sort -@ 8 -o $DS_BAM
  samtools index $DS_BAM
  echo "  Reads: $(samtools view -c $DS_BAM)"
else
  echo "  BAM exists: $DS_BAM"
fi

# Step 2: Run Dogcatcher (Bayesian CP + Segmented)
echo "── Dogcatcher ──"
for DET in bayesian_changepoint segmented; do
  DCOUT=$OUTDIR/results/${CELL}_pct${PCT}_${DET}
  if [ -f "$DCOUT/${CELL}_pct${PCT}_${DET}_results.csv" ]; then
    echo "  $DET already done"
    continue
  fi
  mkdir -p $DCOUT
  echo "  Running $DET..."
  Rscript $SCRIPTS/dogcatcher.R \
    --bam $DS_BAM \
    --gtf $GTF_FILE \
    --output $DCOUT/${CELL}_pct${PCT}_${DET} \
    --window 500 \
    --min_dog_length 4000 \
    --min_exon_cov 3.0 \
    --detector $DET 2>&1 | tail -3
done

# Step 3: Run ARTDeco
echo "── ARTDeco ──"
ARTDIR=$OUTDIR/artdeco/${CELL}_pct${PCT}
if [ -f "$ARTDIR/dogs/all_dogs.bed" ]; then
  echo "  ARTDeco already done"
else
  ARTBAM=$ARTDIR/bams
  mkdir -p $ARTBAM
  ln -sf $DS_BAM $ARTBAM/${CELL}_pct${PCT}.bam
  ln -sf ${DS_BAM}.bai $ARTBAM/${CELL}_pct${PCT}.bam.bai

  ARTDeco \
    -home-dir $ARTDIR \
    -bam-files-dir $ARTBAM \
    -gtf-file $GTF_FILE \
    -chrom-sizes-file /projects/mame5141/references/hg38/hg38.chrom.sizes \
    -layout PE \
    -stranded True \
    -orientation Forward \
    -cpu 8
fi

echo "Done: $(date)"
