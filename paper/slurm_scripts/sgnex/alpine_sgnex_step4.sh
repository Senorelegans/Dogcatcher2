#!/bin/bash
#SBATCH --job-name=sgnex_s4
#SBATCH --time=4:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --mem=64G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --output=sgnex_s4_%j.out
#SBATCH --error=sgnex_s4_%j.err

# ===========================================================================
# SG-NEx HepG2 Steps 4-7: featureCounts → ground truth → telescope →
#   locusmaster → feature extraction
#
# Steps 1-3 (download + align) already done.
# ===========================================================================

set -euo pipefail

WORK_DIR=/scratch/alpine/mame5141/sgnex
TE_GTF=/projects/mame5141/references/retro.hg38.v1.gtf
THREADS=16
STAR_OUT=hepg2_short_Aligned.sortedByCoord.out.bam

cd $WORK_DIR

module load anaconda
conda activate scdogcatcher
module load samtools

# Install subread (featureCounts) if not present
which featureCounts || conda install -c bioconda -y subread
# Install bedtools if not present
which bedtools || conda install -c bioconda -y bedtools
# Install pandas if not present
python -c "import pandas" 2>/dev/null || pip install pandas

echo "============================================"
echo "SG-NEx HepG2 Steps 4-7"
echo "Start: $(date)"
echo "============================================"

# ===========================================================================
# Step 4: Ground truth — featureCounts on long reads
# ===========================================================================
echo ""
echo "=== Step 4: featureCounts on long reads (ground truth + TPM) ==="

mkdir -p results

if [ ! -f results/hepg2_long_featurecounts.txt ]; then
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
    bedtools intersect -abam $STAR_OUT -b te_loci.bed -wa -f 0.01 > te_reads_only.bam
    samtools index te_reads_only.bam
    echo "  $(samtools view -c te_reads_only.bam) TE-overlapping alignments"
fi

echo "  Running feature extractor..."
python gat_extract_features.py \
    --bam te_reads_only.bam \
    --gtf $TE_GTF \
    --ground-truth results/hepg2_ground_truth.tsv \
    --output autoresearch_data/

echo "  Adding flanking counts..."
python gat_add_flanking.py \
    --bam $STAR_OUT \
    --loci autoresearch_data/loci.pkl

# ===========================================================================
# Step 8: Evaluate
# ===========================================================================
echo ""
echo "=== Step 8: Summary ==="

echo "Results:"
ls -lh results/hepg2_*
echo ""
echo "Autoresearch data:"
ls -lh autoresearch_data/

echo ""
echo "============================================"
echo "Done: $(date)"
echo "============================================"
echo ""
echo "Pull to M4:"
echo "  rsync -av \"dtn:/scratch/alpine/mame5141/sgnex/results/\" ~/Desktop/Science/scDogcatcher/scripts/AUTORESEARCH/ProcessRNAseq/sgnex_results/"
echo "  rsync -av \"dtn:/scratch/alpine/mame5141/sgnex/autoresearch_data/\" ~/Desktop/Science/scDogcatcher/scripts/AUTORESEARCH/autoresearch-gat/data/"
