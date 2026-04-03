#!/bin/bash
#SBATCH --job-name=expr_swp
#SBATCH --time=8:00:00
#SBATCH --ntasks=16
#SBATCH --mem=48G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --array=0-6
#SBATCH --output=/scratch/alpine/mame5141/sgnex/synthetic/expr_sweep/expr_%A_%a.out
#SBATCH --error=/scratch/alpine/mame5141/sgnex/synthetic/expr_sweep/expr_%A_%a.err

set -e
export PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:/curc/sw/install/R/4.4.0/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"
export R_HOME=$(/curc/sw/install/R/4.4.0/bin/R RHOME)
export GTF_FILE="/projects/mame5141/references/hg38/gencode_genes.gtf"

EXPR_LEVELS=(10 25 50 100 250 500 1000)
EXPR=${EXPR_LEVELS[$SLURM_ARRAY_TASK_ID]}

SCRIPTS=/projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR
TRUTH=/scratch/alpine/mame5141/sgnex/synthetic/generated/synthetic_truth.tsv
OUTDIR=/scratch/alpine/mame5141/sgnex/synthetic/expr_sweep
GENDIR=$OUTDIR/generated
ALIGNDIR=$OUTDIR/aligned

mkdir -p $GENDIR $ALIGNDIR

echo "Expression sweep: ${EXPR}x"
echo "Start: $(date)"

# Step 1: Generate synthetic reads at this expression level
echo "── Step 1: Generate reads ──"
Rscript $SCRIPTS/synthetic/generate_expression_sweep.R \
  $TRUTH $GENDIR $EXPR

# Step 2: Align with STAR
echo "── Step 2: STAR alignment ──"
READS_DIR=$GENDIR/reads_${EXPR}x
STAR_OUT=$ALIGNDIR/expr_${EXPR}x
mkdir -p $STAR_OUT

# Polyester outputs sample_01_1.fasta.gz and sample_01_2.fasta.gz
R1=$(ls $READS_DIR/sample_01_1.fasta* 2>/dev/null | head -1)
R2=$(ls $READS_DIR/sample_01_2.fasta* 2>/dev/null | head -1)

if [ -z "$R1" ]; then
  echo "ERROR: No reads found in $READS_DIR"
  exit 1
fi

# Compress if not already
if [[ "$R1" != *.gz ]]; then
  gzip $R1; R1="${R1}.gz"
  gzip $R2; R2="${R2}.gz"
fi

STAR --runMode alignReads \
  --runThreadN 16 \
  --readFilesCommand zcat \
  --genomeDir /projects/mame5141/references/hg38/star-genome-human \
  --sjdbGTFfile $GTF_FILE \
  --readFilesIn $R1 $R2 \
  --outSAMtype BAM SortedByCoordinate \
  --outSAMstrandField intronMotif \
  --outSAMunmapped Within \
  --outSAMattributes NH HI AS nM MD \
  --outFilterScoreMin 30 \
  --outFileNamePrefix ${STAR_OUT}/expr_${EXPR}x_ \
  --limitBAMsortRAM 30000000000

# Index
samtools index ${STAR_OUT}/expr_${EXPR}x_Aligned.sortedByCoord.out.bam

# Step 3: Run Dogcatcher detectors
echo "── Step 3: Dogcatcher detectors ──"
BAM=${STAR_OUT}/expr_${EXPR}x_Aligned.sortedByCoord.out.bam
DCOUT=$OUTDIR/results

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

# Step 4: Run ARTDeco
echo "── Step 4: ARTDeco ──"
ARTDIR=$OUTDIR/artdeco/expr_${EXPR}x
ARTBAM=$ARTDIR/bams
mkdir -p $ARTBAM
ln -sf $BAM $ARTBAM/expr_${EXPR}x.bam
ln -sf ${BAM}.bai $ARTBAM/expr_${EXPR}x.bam.bai

ARTDeco \
  -home-dir $ARTDIR \
  -bam-files-dir $ARTBAM \
  -gtf-file $GTF_FILE \
  -chrom-sizes-file /projects/mame5141/references/hg38/hg38.chrom.sizes \
  -layout PE \
  -stranded False \
  -cpu 8

echo "Done: $(date)"
echo "Results:"
ls $DCOUT/expr_${EXPR}x_*/*.csv 2>/dev/null | wc -l
wc -l $ARTDIR/dogs/all_dogs.bed 2>/dev/null || echo "No ARTDeco dogs"
