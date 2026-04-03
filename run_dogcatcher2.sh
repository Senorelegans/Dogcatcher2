#!/bin/bash
#SBATCH --job-name=dogcatcher
#SBATCH --time=8:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --mem=32G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --array=1-24%4
#SBATCH --output=dogcatcher_%A_%a.out
#SBATCH --error=dogcatcher_%A_%a.err

# ══════════════════════════════════════════════════════════════════════════════
# DOGCATCHER R - BATCH RUNNER
#
# Runs Dogcatcher on all split BAMs (family and celltype) from mayomap
# ══════════════════════════════════════════════════════════════════════════════
set -e

# ── CONFIGURATION ────────────────────────────────────────────────────────────
BAM_DIR="/scratch/alpine/mame5141/MAYO/scidentification"
GTF="/projects/mame5141/references/hg38/gencode_genes.gtf"
OUTPUT_DIR="/scratch/alpine/mame5141/MAYO/dogcatcher"
DOGCATCHER_SCRIPT="/projects/mame5141/scripts/scriptsdogcatchermayo/Dogcatcher/DogcatcheR/dogcatcher2.R"

# ── SAMPLE LIST ──────────────────────────────────────────────────────────────
samples=(
    "LP00479_ADNOTD_F_63"
    "LP00481_ADTDPA_F_91"
    "LP00482_ADTDPB_F_79"
    "LP00483_FTTDPA_F_79"
    "LP00484_FTTDPB_F_66"
    "LP00485_CONTRL_F_93"
    "LP00487_ADNOTD_F_95"
    "LP00489_CONTRL_F_85"
    "LP00491_FTTDPA_F_84"
    "LP00492_FTTDPB_F_71"
    "LP00493_ADTDPA_F_90"
    "LP00494_ADTDPB_F_91"
    "LP00457_CONTRL_M_80"
    "LP00495_ADNOTD_M_63"
    "LP00497_ADTDPA_M_78"
    "LP00498_ADTDPB_F_87"
    "LP00499_FTTDPA_M_71"
    "LP00500_FTTDPB_M_72"
    "LP00502_ADNOTD_M_62"
    "LP00504_ADTDPA_M_84"
    "LP00505_ADTDPB_M_84"
    "LP00506_FTTDPA_M_77"
    "LP00507_FTTDPB_M_55"
    "LP00508_CONTRL_M_89"
)

sample=${samples[$SLURM_ARRAY_TASK_ID-1]}

# ── ENVIRONMENT ──────────────────────────────────────────────────────────────
module purge
module load R/4.4.0
export R_LIBS_USER="/projects/mame5141/software/R_libs/4.4.0"

# ── SETUP ────────────────────────────────────────────────────────────────────
mkdir -p "$OUTPUT_DIR"

echo "════════════════════════════════════════════════════════════════════════════"
echo "DOGCATCHER - $sample"
echo "════════════════════════════════════════════════════════════════════════════"
echo "Start: $(date)"
echo ""

# Find ALL BAMs for this sample (both family and celltype)
BAMS=($(ls ${BAM_DIR}/${sample}_family-*.bam ${BAM_DIR}/${sample}_celltype-*.bam 2>/dev/null || true))

if [ ${#BAMS[@]} -eq 0 ]; then
    echo "════════════════════════════════════════════════════════════════════════════"
    echo "WARNING: No BAMs found for $sample"
    echo "Pattern searched: ${BAM_DIR}/${sample}_family-*.bam"
    echo "                  ${BAM_DIR}/${sample}_celltype-*.bam"
    echo "Skipping this sample."
    echo "════════════════════════════════════════════════════════════════════════════"
    exit 0
fi

echo "Found ${#BAMS[@]} BAMs:"
for bam in "${BAMS[@]}"; do
    echo "  - $(basename $bam)"
done
echo ""

# ── RUN DOGCATCHER ON EACH BAM ───────────────────────────────────────────────
for bam in "${BAMS[@]}"; do
    bamname=$(basename "$bam" .bam)
    
    # Determine if family or celltype and extract the group name
    if [[ "$bamname" == *"_family-"* ]]; then
        group=$(echo "$bamname" | sed "s/${sample}_family-//")
        OUTDIR="$OUTPUT_DIR/family/$sample/$group"
    else
        group=$(echo "$bamname" | sed "s/${sample}_celltype-//")
        OUTDIR="$OUTPUT_DIR/celltype/$sample/$group"
    fi
    
    echo "────────────────────────────────────────────────────────────────────────────"
    echo "Processing: $bamname"
    echo "────────────────────────────────────────────────────────────────────────────"
    
    # Check if already done
    if [ -f "$OUTDIR/${bamname}_results.csv" ]; then
        echo "  Already processed, skipping..."
        continue
    fi
    
    mkdir -p "$OUTDIR"
    
    Rscript "$DOGCATCHER_SCRIPT" \
        --bam "$bam" \
        --gtf "$GTF" \
        --output_dir "$OUTDIR" \
        --sample_name "$bamname" \
        --threads 8
    
    echo ""
done

# ── SUMMARY ──────────────────────────────────────────────────────────────────
echo ""
echo "════════════════════════════════════════════════════════════════════════════"
echo "COMPLETE: $sample"
echo "════════════════════════════════════════════════════════════════════════════"
echo "End: $(date)"
echo ""
echo "Output:"
ls -d "$OUTPUT_DIR"/*/"$sample"/*/ 2>/dev/null || echo "  (none)"