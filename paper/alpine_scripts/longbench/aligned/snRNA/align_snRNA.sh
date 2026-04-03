#!/bin/bash
#SBATCH --job-name=lb_snRNA
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --mem=60G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=/scratch/alpine/mame5141/longbench/aligned/snRNA/snRNA_%j.out
#SBATCH --error=/scratch/alpine/mame5141/longbench/aligned/snRNA/snRNA_%j.err

set -e
export PATH="/projects/mame5141/software/anaconda/envs/scdogcatcher/bin:$PATH"

echo "════════════════════════════════════════════════════════════════════════════"
echo "LONGBENCH snRNA — STARsolo + flexiplex + minimap2"
echo "════════════════════════════════════════════════════════════════════════════"
echo "Start: $(date)"

# ── Step 1: STARsolo (Illumina 10x) ──
STAR_BAM=/scratch/alpine/mame5141/longbench/aligned/snRNA/snRNA_Aligned.sortedByCoord.out.bam
if [ -f "$STAR_BAM" ] && [ -f "${STAR_BAM}.bai" ]; then
  echo "STARsolo already done"
else
  echo "── STARsolo ──"
  R1="/scratch/alpine/mame5141/longbench/fastq/snRNA/SN_GEX_L001_R1.fastq.gz,/scratch/alpine/mame5141/longbench/fastq/snRNA/SN_GEX_L002_R1.fastq.gz"
  R2="/scratch/alpine/mame5141/longbench/fastq/snRNA/SN_GEX_L001_R2.fastq.gz,/scratch/alpine/mame5141/longbench/fastq/snRNA/SN_GEX_L002_R2.fastq.gz"

  STAR --runMode alignReads \
    --runThreadN 16 \
    --readFilesCommand zcat \
    --genomeDir /projects/mame5141/references/hg38/star-genome-human \
    --sjdbGTFfile /projects/mame5141/references/hg38/gencode_genes.gtf \
    --readFilesIn $R2 $R1 \
    --soloType CB_UMI_Simple \
    --soloCBstart 1 --soloCBlen 16 \
    --soloUMIstart 17 --soloUMIlen 12 \
    --soloBarcodeReadLength 28 \
    --soloCBwhitelist /projects/mame5141/references/hg38/3M-february-2018.txt \
    --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts \
    --soloUMIfiltering MultiGeneUMI_CR \
    --soloUMIdedup 1MM_CR \
    --clipAdapterType CellRanger4 \
    --outFilterScoreMin 30 \
    --soloFeatures Gene GeneFull \
    --outSAMtype BAM SortedByCoordinate \
    --outSAMunmapped Within \
    --outSAMattributes NH HI AS nM MD CR CY UR UY CB UB GX GN \
    --outFileNamePrefix /scratch/alpine/mame5141/longbench/aligned/snRNA/snRNA_ \
    --limitBAMsortRAM 30000000000
  samtools index $STAR_BAM
  echo "STARsolo done: $(date)"
fi

# ── Step 2: Split Illumina BAM by cell line ──
echo ""
echo "── Splitting Illumina BAM by cell line ──"
for CELL in H146 H1975 H526; do
  BC=/scratch/alpine/mame5141/longbench/annotations/sn/${CELL}_BC_list.txt
  OUT=/scratch/alpine/mame5141/longbench/aligned/snRNA/${CELL}_snRNA_illumina.bam
  if [ -f "$OUT" ] && [ -f "${OUT}.bai" ]; then
    echo "$CELL Illumina already split"
  else
    echo "Splitting $CELL ($(wc -l < $BC) barcodes)..."
    samtools view -b -D CB:$BC -o $OUT $STAR_BAM
    samtools index $OUT
  fi
done

# ── Step 3: Flexiplex demux + minimap2 for long-read snRNA ──
echo ""
echo "── Flexiplex + minimap2 for snRNA long reads ──"

for PLAT in PacBio ONT; do
  if [ "$PLAT" = "PacBio" ]; then
    FQ=/scratch/alpine/mame5141/longbench/fastq/snRNA/SN_PacBio.fastq.gz
    PRESET="splice:hq"
  else
    FQ=/scratch/alpine/mame5141/longbench/fastq/snRNA/SN_ONT.fastq.gz
    PRESET="splice"
  fi

  if [ ! -f "$FQ" ]; then
    echo "Skipping snRNA $PLAT — file not found"
    continue
  fi

  # Align full pooled file first
  FULL_BAM=/scratch/alpine/mame5141/longbench/aligned/snRNA/snRNA_${PLAT}_aligned.bam
  if [ -f "$FULL_BAM" ] && [ -f "${FULL_BAM}.bai" ]; then
    echo "snRNA $PLAT already aligned"
  else
    echo "Aligning snRNA $PLAT with minimap2 ($PRESET)..."
    /projects/mame5141/minimap2-2.30_x64-linux/minimap2 -ax $PRESET -uf --secondary=no -t 16 \
      /projects/mame5141/references/hg38/hg38.fa $FQ \
      | samtools sort -@ 16 -o $FULL_BAM
    samtools index $FULL_BAM
    echo "snRNA $PLAT aligned: $(date)"
  fi

  # Flexiplex demux per cell line
  for CELL in H146 H1975 H526; do
    BC=/scratch/alpine/mame5141/longbench/annotations/sn/${CELL}_BC_list.txt
    DEMUX_FQ=/scratch/alpine/mame5141/longbench/aligned/snRNA/${CELL}_snRNA_${PLAT}.fastq.gz
    CELL_BAM=/scratch/alpine/mame5141/longbench/aligned/snRNA/${CELL}_snRNA_${PLAT}.bam

    if [ -f "$CELL_BAM" ] && [ -f "${CELL_BAM}.bai" ]; then
      echo "$CELL snRNA $PLAT already done"
    else
      echo "Flexiplex demux $CELL snRNA $PLAT..."
      zcat $FQ | /projects/mame5141/software/flexiplex/flexiplex -k $BC -s false -l true 2>/dev/null | gzip > $DEMUX_FQ

      echo "Aligning $CELL snRNA $PLAT..."
      zcat $DEMUX_FQ | /projects/mame5141/minimap2-2.30_x64-linux/minimap2 -ax $PRESET -uf --secondary=no -t 16 \
        /projects/mame5141/references/hg38/hg38.fa - \
        | samtools sort -@ 16 -o $CELL_BAM
      samtools index $CELL_BAM
      echo "$CELL snRNA $PLAT done: $(date)"
    fi
  done
done

echo ""
echo "════════════════════════════════════════════════════════════════════════════"
echo "snRNA COMPLETE — $(date)"
echo "════════════════════════════════════════════════════════════════════════════"
ls -lh /scratch/alpine/mame5141/longbench/aligned/snRNA/*.bam
