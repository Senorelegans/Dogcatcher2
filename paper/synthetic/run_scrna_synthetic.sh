#!/bin/bash
#SBATCH --job-name=synth_sc
#SBATCH --time=16:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/sgnex/synthetic_scrna/synth_sc_%j.out
#SBATCH --error=/scratch/alpine/mame5141/sgnex/synthetic_scrna/synth_sc_%j.err

# ══════════════════════════════════════════════════════════════════════════════
# SYNTHETIC scRNA DoG BENCHMARK
#
# 1. Generate synthetic 10x reads with scReadSim (known DoGs injected)
# 2. Align with STARsolo
# 3. Pseudobulk by cluster at different depths (50, 100, 200, 500, all cells)
# 4. Run dogcatcher on each pseudobulk
# 5. Benchmark against known truth
#
# Matches bulk synthetic parameters:
#   DoG lengths: 5/10/20/50/100 kb
#   RT fractions: 10%, 25%
#   Expression: high/medium/low
#   Decay: half-life 5kb
#   Cell-type-specific DoGs: 20 genes in one cluster only
# ══════════════════════════════════════════════════════════════════════════════
set -e

export PATH="/curc/sw/install/R/4.4.0/bin:/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:$PATH"
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"
export R_HOME=$(/curc/sw/install/R/4.4.0/bin/R RHOME)
export LD_LIBRARY_PATH="/curc/sw/install/R/4.4.0/lib64/R/lib:$LD_LIBRARY_PATH"
module load openblas 2>/dev/null || true

WORK_DIR=/scratch/alpine/mame5141/sgnex/synthetic_scrna
SCRIPT_DIR=/projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR
GTF=/projects/mame5141/references/hg38/gencode_genes.gtf
GENOME=/projects/mame5141/references/hg38/hg38.fa
STAR_INDEX=/projects/mame5141/references/hg38/star-genome-human
WHITELIST=/projects/mame5141/references/hg38/3M-february-2018.txt
# Use H1975 scRNA demuxed BAM (1.2 GB, 704 cells) — much smaller than full pooled BAM
TEMPLATE_BAM=/scratch/alpine/mame5141/longbench/aligned/scRNA/H1975_scRNA_illumina.bam
BARCODES=/scratch/alpine/mame5141/longbench/annotations/sc/H1975_BC_list.txt
CHROM_SIZES=/projects/mame5141/references/hg38/hg38.chrom.sizes
LONGREAD_TRUTH=/scratch/alpine/mame5141/longbench/dogcatcher/longread_truth/H1975_pacbio/H1975_pacbio_truth_all.tsv.gz

mkdir -p $WORK_DIR

# Check barcodes
if [ ! -f "$BARCODES" ]; then
  echo "ERROR: Barcodes file not found: $BARCODES"
  exit 1
fi
echo "Barcodes: $BARCODES ($(wc -l < $BARCODES) cells)"

echo "════════════════════════════════════════════════════════════════════════════"
echo "SYNTHETIC scRNA DoG BENCHMARK"
echo "════════════════════════════════════════════════════════════════════════════"
echo "Start: $(date)"

# ── Step 1: Generate synthetic scRNA data ────────────────────────────────
echo ""
echo "── Step 1: Generate synthetic reads with scReadSim ──"
python $SCRIPT_DIR/synthetic/generate_scrna_dogs.py \
  --bam $TEMPLATE_BAM \
  --gtf $GTF \
  --genome $GENOME \
  --genome_sizes $CHROM_SIZES \
  --barcodes $BARCODES \
  --longread_truth $LONGREAD_TRUTH \
  --output_dir $WORK_DIR/generated \
  --samtools $(which samtools) \
  --bedtools $(which bedtools) \
  --n_cores 8

# ── Step 2: Align with STARsolo ─────────────────────────────────────────
echo ""
echo "── Step 2: STARsolo alignment ──"

# Find the generated FASTQ files
R1=$(ls $WORK_DIR/generated/synth_scrna*R1*.fastq* 2>/dev/null | head -1)
R2=$(ls $WORK_DIR/generated/synth_scrna*R2*.fastq* 2>/dev/null | head -1)

if [ -z "$R1" ] || [ -z "$R2" ]; then
  echo "Looking for alternative FASTQ names..."
  ls $WORK_DIR/generated/*.fastq* 2>/dev/null
  R1=$(ls $WORK_DIR/generated/*_1.fastq* 2>/dev/null | head -1)
  R2=$(ls $WORK_DIR/generated/*_2.fastq* 2>/dev/null | head -1)
fi

if [ -z "$R1" ] || [ -z "$R2" ]; then
  echo "ERROR: No FASTQ files found in $WORK_DIR/generated/"
  exit 1
fi

echo "R1: $R1"
echo "R2: $R2"

ALIGNED_DIR=$WORK_DIR/aligned
mkdir -p $ALIGNED_DIR

STAR --runMode alignReads \
  --runThreadN 8 \
  --readFilesCommand zcat \
  --genomeDir $STAR_INDEX \
  --sjdbGTFfile $GTF \
  --readFilesIn $R2 $R1 \
  --soloType CB_UMI_Simple \
  --soloCBstart 1 --soloCBlen 16 \
  --soloUMIstart 17 --soloUMIlen 12 \
  --soloBarcodeReadLength 28 \
  --soloCBwhitelist $WHITELIST \
  --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts \
  --soloUMIfiltering MultiGeneUMI_CR \
  --soloUMIdedup 1MM_CR \
  --outFilterScoreMin 30 \
  --soloFeatures Gene GeneFull \
  --outSAMtype BAM SortedByCoordinate \
  --outSAMunmapped Within \
  --outSAMattributes NH HI AS nM MD CR CY UR UY CB UB GX GN \
  --outFileNamePrefix ${ALIGNED_DIR}/synth_scrna_ \
  --limitBAMsortRAM 15000000000

STAR_BAM=${ALIGNED_DIR}/synth_scrna_Aligned.sortedByCoord.out.bam
samtools index $STAR_BAM

echo "STARsolo done: $(date)"

# ── Step 3: Get cluster labels and split BAM ─────────────────────────────
echo ""
echo "── Step 3: Split BAM by cluster ──"

# Use the cluster labels from scReadSim
CLUSTER_FILE=$WORK_DIR/generated/*LouvainCluster*
if [ ! -f $CLUSTER_FILE ]; then
  # Fallback: use the synthetic cell labels
  CLUSTER_FILE=$(ls $WORK_DIR/generated/*CellTypeLabel* 2>/dev/null | head -1)
fi

BARCODE_FILE=$(ls $WORK_DIR/generated/synthetic_barcodes.txt 2>/dev/null | head -1)

if [ -f "$BARCODE_FILE" ] && [ -f "$CLUSTER_FILE" ]; then
  # Create per-cluster barcode lists
  paste $BARCODE_FILE $CLUSTER_FILE | sort -k2 > $WORK_DIR/barcode_cluster_map.tsv

  for CLUSTER in $(cut -f2 $WORK_DIR/barcode_cluster_map.tsv | sort -u); do
    BC_FILE=$WORK_DIR/cluster_${CLUSTER}_barcodes.txt
    grep -P "\t${CLUSTER}$" $WORK_DIR/barcode_cluster_map.tsv | cut -f1 > $BC_FILE
    N_CELLS=$(wc -l < $BC_FILE)
    echo "  Cluster $CLUSTER: $N_CELLS cells"

    # Split BAM for this cluster
    CLUSTER_BAM=$WORK_DIR/cluster_${CLUSTER}_all.bam
    samtools view -b -D CB:$BC_FILE -o $CLUSTER_BAM $STAR_BAM
    samtools index $CLUSTER_BAM
  done
else
  echo "WARNING: No cluster labels found, using full BAM"
fi

# ── Step 4: Run dogcatcher at different pseudobulk depths ────────────────
echo ""
echo "── Step 4: Dogcatcher at different depths ──"

RESULTS_DIR=$WORK_DIR/results
mkdir -p $RESULTS_DIR

for CLUSTER_BAM in $WORK_DIR/cluster_*_all.bam; do
  CLUSTER=$(basename $CLUSTER_BAM | sed 's/cluster_//' | sed 's/_all.bam//')
  BC_FILE=$WORK_DIR/cluster_${CLUSTER}_barcodes.txt
  TOTAL_CELLS=$(wc -l < $BC_FILE)

  echo "  Cluster $CLUSTER ($TOTAL_CELLS cells total)"

  # Test at different depths by subsampling barcodes
  for N_CELLS in 50 100 200 500 $TOTAL_CELLS; do
    if [ $N_CELLS -gt $TOTAL_CELLS ]; then continue; fi

    DEPTH_DIR=$RESULTS_DIR/cluster_${CLUSTER}_depth_${N_CELLS}
    mkdir -p $DEPTH_DIR

    if [ $N_CELLS -eq $TOTAL_CELLS ]; then
      # Use full BAM
      INPUT_BAM=$CLUSTER_BAM
    else
      # Subsample barcodes and create subset BAM
      SUBSET_BC=$DEPTH_DIR/barcodes_${N_CELLS}.txt
      shuf -n $N_CELLS $BC_FILE > $SUBSET_BC
      INPUT_BAM=$DEPTH_DIR/subset_${N_CELLS}.bam
      samtools view -b -D CB:$SUBSET_BC -o $INPUT_BAM $STAR_BAM
      samtools index $INPUT_BAM
    fi

    echo "    Depth $N_CELLS cells..."
    Rscript $SCRIPT_DIR/dogcatcher.R \
      --bam $INPUT_BAM \
      --gtf $GTF \
      --output_dir $DEPTH_DIR \
      --sample_name synth_c${CLUSTER}_d${N_CELLS} \
      --detector bayesian_changepoint \
      --min_exon_cov 3.0 \
      --min_dog_length 4000 \
      --threads 8
  done
done

echo ""
echo "════════════════════════════════════════════════════════════════════════════"
echo "SYNTHETIC scRNA COMPLETE — $(date)"
echo "════════════════════════════════════════════════════════════════════════════"
echo "Truth: $WORK_DIR/generated/scrna_dog_truth.tsv"
echo "Results: $RESULTS_DIR/"
echo ""
echo "Depths tested per cluster: 50, 100, 200, 500, all"
echo "Compare results against truth to get detection curve"
