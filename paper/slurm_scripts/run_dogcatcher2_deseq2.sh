#!/bin/bash
#SBATCH --job-name=dog_deseq2
#SBATCH --time=4:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=dogcatcher_deseq2_%j.out
#SBATCH --error=dogcatcher_deseq2_%j.err

# ══════════════════════════════════════════════════════════════════════════════
# DOGCATCHER DESEQ2 - Quantification and differential analysis
#
# Runs after: run_dogcatcher_filter.sh (needs consensus_sense.gtf + consensus_antisense.gtf)
# ══════════════════════════════════════════════════════════════════════════════
set -e

module purge
module load R/4.4.0
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"

SCRIPT="/projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR/dogcatcher_deseq2.R"
BAM_DIR="/scratch/alpine/mame5141/MAYO/scidentification"
BASE_DIR="/scratch/alpine/mame5141/MAYO/dogcatcher"
GENE_GTF="/projects/mame5141/references/hg38/gencode_genes.gtf"

# ── FAMILY-LEVEL DESEQ2 ─────────────────────────────────────────────────────
echo "════════════════════════════════════════════════════════════════════════════"
echo "FAMILY-LEVEL DESEQ2"
echo "════════════════════════════════════════════════════════════════════════════"

Rscript "$SCRIPT" \
  --bam_dir "$BAM_DIR" \
  --contigs_dir "$BASE_DIR/consensus/family" \
  --gtf "$GENE_GTF" \
  --output_dir "$BASE_DIR/deseq2/family" \
  --mode family \
  --threads 8

# ── CELLTYPE-LEVEL DESEQ2 ───────────────────────────────────────────────────
echo ""
echo "════════════════════════════════════════════════════════════════════════════"
echo "CELLTYPE-LEVEL DESEQ2"
echo "════════════════════════════════════════════════════════════════════════════"

Rscript "$SCRIPT" \
  --bam_dir "$BAM_DIR" \
  --contigs_dir "$BASE_DIR/consensus/celltype" \
  --gtf "$GENE_GTF" \
  --output_dir "$BASE_DIR/deseq2/celltype" \
  --mode celltype \
  --threads 8
