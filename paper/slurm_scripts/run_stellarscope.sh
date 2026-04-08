#!/bin/bash
#SBATCH --job-name=stellarscope
#SBATCH --time=10:00:00
#SBATCH --ntasks=16
#SBATCH --mem=48G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --array=0-23%4
#SBATCH --output=logs/stellarscope_%A_%a.out
#SBATCH --error=logs/stellarscope_%A_%a.err
# ══════════════════════════════════════════════════════════════════════════════
# COPIED FROM TEMPLATE: scRNA/03_stellarscope.sh
# Changed: SAMPLE_LIST, BAM_DIR, BARCODE_DIR, OUTPUT_DIR, array range
#
# DO NOT EDIT tool flags — only paths and samples.
# REQUIRES: CB-sorted multi BAMs (run stellarscope cellsort first)
# REQUIRES: Family barcode file from scMayoMap (_families.tsv)
# ══════════════════════════════════════════════════════════════════════════════
set -e

export PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:$PATH"

# ── REFERENCES ───────────────────────────────────────────────────────────────
TE_GTF=/projects/mame5141/references/hg38/retro.hg38.v1.gtf

# ── PROJECT-SPECIFIC (agents change these) ───────────────────────────────────
BAM_DIR=/scratch/alpine/mame5141/MAYO/starsolo_multi
BARCODE_DIR=/scratch/alpine/mame5141/MAYO/scidentification
OUTPUT_DIR=/scratch/alpine/mame5141/MAYO/stellarscope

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

sample=${samples[$SLURM_ARRAY_TASK_ID]}
BAM=${BAM_DIR}/${sample}_sortedByCB.bam
BARCODES=${BARCODE_DIR}/${sample}_families.tsv

mkdir -p "$OUTPUT_DIR" logs

echo "════════════════════════════════════════════════════════════════════"
echo "Stellarscope — $sample"
echo "Started: $(date)"
echo "════════════════════════════════════════════════════════════════════"

stellarscope assign \
    "$BAM" \
    "$TE_GTF" \
    --barcodefile "$BARCODES" \
    --outdir "$OUTPUT_DIR" \
    --exp_tag "${sample}_stellarscope"

echo "Done: $(date)"
