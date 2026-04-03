#!/bin/bash
#SBATCH --job-name=dog_filter
#SBATCH --time=1:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=dogcatcher_filter_%j.out
#SBATCH --error=dogcatcher_filter_%j.err

# ══════════════════════════════════════════════════════════════════════════════
# DOGCATCHER FILTER - Consensus contigs from family and celltype splits
# ══════════════════════════════════════════════════════════════════════════════
set -e

module purge
module load R/4.4.0
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"

SCRIPT="/projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR/dogcatcher_filter.R"
BASE_DIR="/scratch/alpine/mame5141/MAYO/dogcatcher"

# ── FAMILY-LEVEL CONSENSUS ───────────────────────────────────────────────────
echo "════════════════════════════════════════════════════════════════════════════"
echo "FAMILY-LEVEL CONSENSUS"
echo "════════════════════════════════════════════════════════════════════════════"

Rscript "$SCRIPT" \
  --input_dir "$BASE_DIR/family" \
  --output_dir "$BASE_DIR/consensus/family" \
  --organism hg38 \
  --filter longest \
  --min_samples 2

# ── CELLTYPE-LEVEL CONSENSUS ─────────────────────────────────────────────────
echo ""
echo "════════════════════════════════════════════════════════════════════════════"
echo "CELLTYPE-LEVEL CONSENSUS"
echo "════════════════════════════════════════════════════════════════════════════"

Rscript "$SCRIPT" \
  --input_dir "$BASE_DIR/celltype" \
  --output_dir "$BASE_DIR/consensus/celltype" \
  --organism hg38 \
  --filter longest \
  --min_samples 2
