#!/bin/bash
#SBATCH --job-name=sgnex_pipe
#SBATCH --time=8:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --mem=64G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=sgnex_pipe_%j.out
#SBATCH --error=sgnex_pipe_%j.err

# ===========================================================================
# Full SG-NEx HepG2 pipeline: download → align → telescope → featurecounts
#   → ground truth → feature extraction → package for autoresearch
#
# Everything runs on Alpine. Pull results to M4 when done.
#
# Prerequisites:
#   - STAR index at /projects/mame5141/references/hg38/star-genome-human
#   - minimap2 at /projects/mame5141/minimap2-2.30_x64-linux/minimap2
#   - retro.hg38.v1.gtf at /projects/mame5141/references/retro.hg38.v1.gtf
#   - Telescope + LocusMasterTE installed (pip install from cloned repos)
#   - Python packages: pysam, numpy, pandas, scipy, torch
#
# Usage:
#   sbatch alpine_align_sgnex.sh
#
# Pull results to M4:
#   rsync -av "dtn:/scratch/alpine/mame5141/sgnex/results/" \
#     ~/Desktop/Science/scDogcatcher/scripts/AUTORESEARCH/ProcessRNAseq/sgnex_results/
#   rsync -av "dtn:/scratch/alpine/mame5141/sgnex/autoresearch_data/" \
#     ~/Desktop/Science/scDogcatcher/scripts/AUTORESEARCH/autoresearch-gat/data/
# ===========================================================================

set -euo pipefail

WORK_DIR=/scratch/alpine/mame5141/sgnex
REF_DIR=/projects/mame5141/references/hg38
GENOME=${REF_DIR}/hg38.fa
STAR_INDEX=${REF_DIR}/star-genome-human
MINIMAP2=/projects/mame5141/minimap2-2.30_x64-linux/minimap2
TE_GTF=/projects/mame5141/references/retro.hg38.v1.gtf
THREADS=16

S3="https://sg-nex-data.s3.ap-southeast-1.amazonaws.com/data"

mkdir -p $WORK_DIR/results
cd $WORK_DIR

module load anaconda
conda activate scdogcatcher
module load samtools
module load star

echo "============================================"
echo "SG-NEx HepG2 Full Pipeline"
echo "Start: $(date)"
echo "============================================"

# ===========================================================================
# Step 1: Download data from S3
# ===========================================================================
echo ""
echo "=== Step 1: Download ==="

if [ ! -f SGNex_HepG2_Illumina_R1.fastq.gz ]; then
    echo "Downloading Illumina PE R1 (~4.7GB)..."
    curl -L -C - -o SGNex_HepG2_Illumina_R1.fastq.gz \
        "${S3}/sequencing_data_illumina/fastq/SGNex_HepG2_Illumina_replicate2_run1/SGNex_HepG2_Illumina_replicate2_run1_R1.fastq.gz"
else
    echo "  R1 exists, skipping."
fi

if [ ! -f SGNex_HepG2_Illumina_R2.fastq.gz ]; then
    echo "Downloading Illumina PE R2 (~4.7GB)..."
    curl -L -C - -o SGNex_HepG2_Illumina_R2.fastq.gz \
        "${S3}/sequencing_data_illumina/fastq/SGNex_HepG2_Illumina_replicate2_run1/SGNex_HepG2_Illumina_replicate2_run1_R2.fastq.gz"
else
    echo "  R2 exists, skipping."
fi

if [ ! -f SGNex_HepG2_PacBio.fastq.gz ]; then
    echo "Downloading PacBio IsoSeq (~6.5GB)..."
    curl -L -C - -o SGNex_HepG2_PacBio.fastq.gz \
        "${S3}/sequencing_data_pacbio/fastq/SGNex_HepG2_PacBio-SMRTcell_replicate7_run1/SGNex_HepG2_PacBio-SMRTcell_replicate7_run1.fastq.gz"
else
    echo "  PacBio exists, skipping."
fi

echo "  Downloads complete."
ls -lh SGNex_HepG2_*.fastq.gz

# ===========================================================================
# Step 2: Align long reads with minimap2
# ===========================================================================
echo ""
echo "=== Step 2: Align long reads (minimap2) ==="

if [ ! -f hepg2_long_aligned.bam ]; then
    $MINIMAP2 -ax splice -t $THREADS \
        $GENOME SGNex_HepG2_PacBio.fastq.gz 2>hepg2_minimap2.log | \
        samtools sort -@ $THREADS -o hepg2_long_aligned.bam
    samtools index hepg2_long_aligned.bam
    echo "  Done."
else
    echo "  Exists, skipping."
fi
samtools flagstat hepg2_long_aligned.bam

# ===========================================================================
# Step 3: Align short reads with STAR (PE, TE multimapper settings)
# ===========================================================================
echo ""
echo "=== Step 3: Align short reads (STAR PE) ==="

STAR_OUT=hepg2_short_Aligned.sortedByCoord.out.bam
if [ ! -f $STAR_OUT ]; then
    STAR \
        --runMode alignReads \
        --genomeDir $STAR_INDEX \
        --readFilesIn SGNex_HepG2_Illumina_R1.fastq.gz SGNex_HepG2_Illumina_R2.fastq.gz \
        --readFilesCommand zcat \
        --runThreadN $THREADS \
        --outFilterMultimapNmax 200 \
        --winAnchorMultimapNmax 200 \
        --outFilterMultimapScoreRange 5 \
        --outSAMmultNmax -1 \
        --outSAMtype BAM SortedByCoordinate \
        --outSAMattributes NH HI AS NM MD \
        --outSAMunmapped Within \
        --outFileNamePrefix hepg2_short_ \
        --quantMode GeneCounts
    samtools index $STAR_OUT
    echo "  Done."
else
    echo "  Exists, skipping."
fi
samtools flagstat $STAR_OUT | head -10

# ===========================================================================
# Step 4: Ground truth — featureCounts on long reads
# ===========================================================================
echo ""
echo "=== Step 4: featureCounts on long reads (ground truth + TPM) ==="

if [ ! -f results/hepg2_long_featurecounts.txt ]; then
    # Match LocusMasterTE paper: -L -O -M (long reads, multi-overlap, multimapper)
    featureCounts \
        -L -O -M \
        -T $THREADS \
        -a $TE_GTF \
        -o results/hepg2_long_featurecounts.txt \
        hepg2_long_aligned.bam
    echo "  Done."
else
    echo "  Exists, skipping."
fi

# Build ground truth TSV and TPM for LocusMasterTE
python build_ground_truth_from_fc.py \
    --featurecounts results/hepg2_long_featurecounts.txt \
    --gtf $TE_GTF \
    --output results/hepg2_ground_truth.tsv

python build_tpm_from_fc.py \
    --featurecounts results/hepg2_long_featurecounts.txt \
    --output results/hepg2_longread_tpm.tsv

# ===========================================================================
# Step 5: Run Telescope on short reads
# ===========================================================================
echo ""
echo "=== Step 5: Telescope ==="

if [ ! -f results/hepg2_telescope-TE_counts.tsv ]; then
    telescope assign \
        --outdir results \
        --exp_tag hepg2_telescope \
        $STAR_OUT \
        $TE_GTF
    echo "  Done."
else
    echo "  Exists, skipping."
fi

# ===========================================================================
# Step 6: Run LocusMasterTE on short reads + long-read TPM
# ===========================================================================
echo ""
echo "=== Step 6: LocusMasterTE ==="

# Name-sort BAM (LocusMasterTE requires this)
NAMESORTED=results/hepg2_short_namesorted.bam
if [ ! -f $NAMESORTED ]; then
    echo "  Name-sorting BAM..."
    samtools sort -n -@ $THREADS -o $NAMESORTED $STAR_OUT
fi

if [ ! -f results/hepg2_locusmaster-TE_counts.tsv ]; then
    LocusMasterTE bulk assign \
        --outdir results \
        --exp_tag hepg2_locusmaster \
        --reassign_mode long_read \
        --long_read_weight 1 \
        --prior_change all \
        $NAMESORTED \
        $TE_GTF \
        results/hepg2_longread_tpm.tsv
    echo "  Done."
else
    echo "  Exists, skipping."
fi

# ===========================================================================
# Step 7: Feature extraction for GAT autoresearch
# ===========================================================================
echo ""
echo "=== Step 7: Feature extraction for GAT ==="

mkdir -p autoresearch_data

# Extract TE-overlapping reads with bedtools (fast)
if [ ! -f te_reads_only.bam ]; then
    echo "  Building TE BED..."
    python -c "
with open('$TE_GTF') as f:
    seen = set()
    with open('te_loci.bed', 'w') as out:
        for line in f:
            if line.startswith('#'): continue
            fields = line.strip().split('\t')
            if len(fields) < 9: continue
            chrom, start, end, strand = fields[0], int(fields[3])-1, int(fields[4]), fields[6]
            for attr in fields[8].split(';'):
                attr = attr.strip()
                if attr.startswith('locus '):
                    lid = attr.split('\"')[1]
                    if lid not in seen:
                        seen.add(lid)
                        out.write(f'{chrom}\t{start}\t{end}\t{lid}\t.\t{strand}\n')
                    break
"
    echo "  Extracting TE reads with bedtools..."
    module load bedtools 2>/dev/null || true
    bedtools intersect -abam $STAR_OUT -b te_loci.bed -wa -f 0.01 > te_reads_only.bam
    samtools index te_reads_only.bam
fi

echo "  Running feature extractor..."
python gat_extract_features.py \
    --bam te_reads_only.bam \
    --gtf $TE_GTF \
    --ground-truth results/hepg2_ground_truth.tsv \
    --output autoresearch_data/

# Add flanking counts from full BAM
echo "  Adding flanking counts..."
python gat_add_flanking.py \
    --bam $STAR_OUT \
    --loci autoresearch_data/loci.pkl

# ===========================================================================
# Step 8: Summary
# ===========================================================================
echo ""
echo "============================================"
echo "Pipeline complete: $(date)"
echo "============================================"
echo ""
echo "Results:"
ls -lh results/hepg2_*
echo ""
echo "Autoresearch data:"
ls -lh autoresearch_data/
echo ""
echo "Pull to M4:"
echo "  rsync -av \"dtn:${WORK_DIR}/results/\" ~/Desktop/Science/scDogcatcher/scripts/AUTORESEARCH/ProcessRNAseq/sgnex_results/"
echo "  rsync -av \"dtn:${WORK_DIR}/autoresearch_data/\" ~/Desktop/Science/scDogcatcher/scripts/AUTORESEARCH/autoresearch-gat/data/"
