#!/bin/bash
#SBATCH --job-name=dl_lbench
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --mem=8G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/longbench/download_%j.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/download_%j.err

set -e

S3="https://longbench-data.s3.amazonaws.com/raw/fastq"
BASE=/scratch/alpine/mame5141/longbench/fastq

echo "════════════════════════════════════════════════════════════════════════════"
echo "LONGBENCH DOWNLOAD — bulk (H146, H1975, H526) + snRNA"
echo "════════════════════════════════════════════════════════════════════════════"
echo "Start: $(date)"
echo ""

download() {
  local url="$1"
  local dest="$2"
  local label="$3"

  if [ -f "$dest" ] && [ $(stat -c%s "$dest" 2>/dev/null || echo 0) -gt 1000000 ]; then
    echo "  $label — exists ($(ls -lh "$dest" | awk {print })), skipping"
    return 0
  fi

  echo "  $label — downloading..."
  curl -L -o "$dest" "$url" 2>/dev/null
  echo "  $label — done ($(ls -lh "$dest" | awk {print }))"
}

# ── Bulk data: 3 cell lines ──────────────────────────────────────────────
# H146=S1, H1975=S6, H526=S3
declare -A SIDS
SIDS[H146]=S1
SIDS[H1975]=S6
SIDS[H526]=S3

for CELL in H146 H1975 H526; do
  SID=${SIDS[$CELL]}
  mkdir -p $BASE/$CELL
  echo "── $CELL (bulk) ──────────────────────────────────────────────"

  download "${S3}/${CELL}_${SID}_R1_001.fastq.gz" "$BASE/$CELL/${CELL}_R1.fastq.gz" "Illumina R1" &
  download "${S3}/${CELL}_${SID}_R2_001.fastq.gz" "$BASE/$CELL/${CELL}_R2.fastq.gz" "Illumina R2" &
  download "${S3}/${CELL}_bulk_PB.fastq.gz" "$BASE/$CELL/${CELL}_PacBio.fastq.gz" "PacBio Kinnex" &
  download "${S3}/${CELL}_dRNA_ONT.fastq.gz" "$BASE/$CELL/${CELL}_ONT_dRNA.fastq.gz" "ONT dRNA" &

  wait
  echo "  Done: $(date)"
  ls -lh $BASE/$CELL/
  echo ""
done

# ── snRNA data ───────────────────────────────────────────────────────────
mkdir -p $BASE/snRNA
echo "── snRNA (all cell lines pooled) ──────────────────────────────"

# 10x Chromium snRNA (Illumina) — 2 lanes
for LANE in L001 L002; do
  for READ in I1 I2 R1 R2; do
    download "${S3}/SN_GEX_S13_${LANE}_${READ}_001.fastq.gz" \
             "$BASE/snRNA/SN_GEX_${LANE}_${READ}.fastq.gz" \
             "snRNA Illumina ${LANE} ${READ}" &
  done
done
wait

# snRNA long reads
download "${S3}/SN_PB.fastq.gz" "$BASE/snRNA/SN_PacBio.fastq.gz" "snRNA PacBio Kinnex" &
download "${S3}/SN_ONT.fastq.gz" "$BASE/snRNA/SN_ONT.fastq.gz" "snRNA ONT" &

wait
echo "  Done: $(date)"
ls -lh $BASE/snRNA/
echo ""

echo "════════════════════════════════════════════════════════════════════════════"
echo "DOWNLOAD COMPLETE — $(date)"
echo "════════════════════════════════════════════════════════════════════════════"
du -sh $BASE/*/
