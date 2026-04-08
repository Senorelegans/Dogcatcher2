# Dogcatcher2

Improved statistical detection of transcriptional readthrough and repetitive element analysis across sequencing platforms.

Dogcatcher2 detects Downstream-of-Gene (DoG) transcription by normalizing downstream coverage against the parent gene's expression level, making detection independent of sequencing depth and gene expression. It implements five statistical detectors and supports bulk RNA-seq, pseudobulk scRNA-seq/snRNA-seq, and long-read validation.

## Features

- **Gene body normalization** — expression-independent DoG detection
- **Five statistical detectors** — Bayesian changepoint (recommended), segmented regression, PELT, HMM, sliding window
- **Long-read validation mode** — ground truth from PacBio/ONT reads
- **Pseudobulk support** — works on scRNA-seq and snRNA-seq
- **Read-in gene detection** — identifies and corrects expression artifacts from upstream readthrough
- **DESeq2 integration** — differential DoG expression analysis
- **TE enrichment analysis** — transposable element overlap, dsRNA pair detection, and TE expression quantification in DoG regions

## Installation

Clone the repository:

```bash
git clone https://github.com/Senorelegans/Dogcatcher2.git
cd Dogcatcher2
```

Install R dependencies:

```r
# Bioconductor packages
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(c("GenomicRanges", "GenomicAlignments", "Rsamtools"))

# CRAN packages
install.packages(c("optparse", "data.table", "changepoint", "mcp", "segmented", "HiddenMarkov"))
```

### Requirements

- R >= 4.0
- A sorted, indexed BAM file (`.bam` + `.bam.bai`)
- A GTF gene annotation (e.g. GENCODE)

## Typical Workflow: DoG Detection and Differential Expression

Standard analysis for identifying readthrough transcription from short-read RNA-seq and testing for differential DoG expression between conditions.

### 1. Detect DoGs per sample

```bash
Rscript dogcatcher2.R \
  --bam sample.bam \
  --gtf gencode_genes.gtf \
  --output_dir results/ \
  --sample_name my_sample \
  --detector bayesian_changepoint \
  --min_dog_length 4000 \
  --threads 8
```

You can also provide pre-computed BigWig files instead of a BAM:

```bash
Rscript dogcatcher2.R \
  --bigwig_plus plus_strand.bw \
  --bigwig_minus minus_strand.bw \
  --gtf gencode_genes.gtf \
  --output_dir results/ \
  --sample_name my_sample
```

### 2. Merge calls across samples

```bash
Rscript dogcatcher2_filter.R \
  --input_dir results/ \
  --output_dir consensus/ \
  --min_samples 2 \
  --filter longest
```

PolyA site filtering can be applied during merging to remove false DoGs caused by downstream polyadenylation:

```bash
Rscript dogcatcher2_filter.R \
  --input_dir results/ \
  --output_dir consensus/ \
  --polya_mode remove \
  --organism hg38
```

PolyA modes: `annotate` (flag but keep, default), `remove` (discard DoGs overlapping polyA sites), `skip` (no filtering).

### 3. Differential expression with DESeq2

```bash
Rscript dogcatcher2_deseq2.R \
  --bam_dir bams/ \
  --contigs_dir consensus/ \
  --gtf gencode_genes.gtf \
  --output_dir deseq2_results/ \
  --threads 8
```

Includes read-in gene correction: genes downstream of global DoGs have their counts adjusted for upstream readthrough contamination before DESeq2 normalization.

### 4. Filter and visualize results

```bash
Rscript post_analysis/dogcatcher2_post_analysis.R \
  --input_dir deseq2_results/ \
  --padj 0.05 \
  --format png
```

## Typical Workflow: TE Enrichment in DoG Regions

Analyze transposable element content in DoG regions and test whether TEs are actively transcribed through readthrough. Requires consensus DoG calls from the workflow above plus a RepeatMasker TE annotation.

### 1. TE enrichment analysis

```bash
Rscript post_analysis/dogcatcher2_te_enrichment.R \
  --dogs consensus/consensus_results.csv \
  --gtf gencode_genes.gtf \
  --te_gtf hg38_rmsk_TE.gtf \
  --output_dir te_enrichment/
```

This compares TE density (per family: Alu, L1, HERV, SVA, DNA) in DoG regions vs matched-length control regions downstream of non-DoG genes.

### 2. Optional: inverted Alu dsRNA pair analysis

First generate the dsRNA pairs file (requires GENCODE GTF + Alu locus BED):

```bash
python post_analysis/find_alu_dsrna_pairs.py
```

Then include in the TE enrichment:

```bash
Rscript post_analysis/dogcatcher2_te_enrichment.R \
  --dogs consensus/consensus_results.csv \
  --gtf gencode_genes.gtf \
  --te_gtf hg38_rmsk_TE.gtf \
  --dsrna_pairs alu_dsrna_pairs.tsv \
  --output_dir te_enrichment/
```

### 3. Optional: TE expression with telescope/stellarscope

For locus-level TE expression quantification, run telescope (bulk) or stellarscope (single-cell) on multimap 200 BAMs, then integrate:

```bash
Rscript post_analysis/dogcatcher2_te_enrichment.R \
  --dogs consensus/consensus_results.csv \
  --gtf gencode_genes.gtf \
  --te_gtf hg38_rmsk_TE.gtf \
  --telescope telescope_counts/ \
  --te_gtf_locus retro.hg38.v1.gtf \
  --output_dir te_enrichment/
```

## Long-Read Ground Truth

Generate ground truth DoG calls from PacBio or ONT long-read alignments:

```bash
Rscript post_analysis/dogcatcher2_longread_truth.R \
  --bam pacbio_aligned.bam \
  --gtf gencode_genes.gtf \
  --output_dir truth/ \
  --sample_name my_truth \
  --mode longread \
  --platform pacbio \
  --min_dog_length 4000 \
  --min_reads 2 \
  --min_extension 200
```

Includes 5' origin filtering to prevent misattribution from overlapping genes. Outputs: `*_truth_all.tsv.gz` (per-gene truth with all read endpoints), `*_results.csv`, `*_dogs.bed`.

## Detectors

| Detector | Description | Best for |
|----------|-------------|----------|
| `bayesian_changepoint` | Bayesian changepoint detection (default) | Best boundary accuracy, recommended |
| `segmented` | Segmented regression | Best detection F1, close second overall |
| `changepoint` | PELT algorithm | Fast, moderate accuracy |
| `hmm` | Hidden Markov Model | High precision, lower recall |
| `sliding_window` | Coverage threshold in sliding windows | Simple baseline |

## Key Parameters

### dogcatcher2.R (detection)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--bam` | — | Input BAM file (sorted, indexed) |
| `--bigwig_plus/minus` | — | Alternative: strand-specific BigWig files |
| `--gtf` | — | Gene annotation (GENCODE GTF) |
| `--detector` | `bayesian_changepoint` | `bayesian_changepoint`, `segmented`, `changepoint`, `hmm`, or `sliding_window` |
| `--window_size` | `100` | Window size in bp for downstream coverage |
| `--coverage_pct` | `0.10` | Minimum normalized coverage to consider (10%) |
| `--min_exon_cov` | `3.0` | Minimum gene body exon coverage to analyze a gene |
| `--min_dog_length` | `4000` | Minimum DoG length in bp to report |
| `--max_intergenic` | `100000` | Maximum downstream distance to scan |
| `--no_normalize` | `false` | Skip gene body normalization (not recommended) |
| `--export_windows` | `false` | Export per-window coverage profiles |
| `--mode` | `shortread` | `shortread` or `longread` |
| `--platform` | `auto` | Long-read platform: `pacbio`, `ont`, or `auto` |
| `--min_reads` | `2` | Long-read mode: minimum readthrough reads |
| `--min_extension` | `200` | Long-read mode: minimum extension past TES (bp) |

### dogcatcher2_filter.R (merging)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--input_dir` | `.` | Directory containing dogcatcher2 output folders |
| `--min_samples` | `1` | Minimum samples a DoG must appear in |
| `--filter` | `longest` | Per-gene selection: `longest` or `shortest` |
| `--polya_mode` | `annotate` | `annotate`, `remove`, or `skip` |
| `--polya_db` | — | Custom polyA site BED (otherwise uses built-in for `--organism`) |
| `--organism` | `hg38` | Genome build for built-in polyA sites |

## Output

Each run produces:
- `*_results.csv` — per-gene DoG calls with coordinates, length, and statistics
- `*_dogs.bed` — BED file of DoG regions (for IGV/genome browser)
- `*_pogs.bed` — BED file of upstream read-in (PoG) regions

## Pipeline

```
dogcatcher2.R          Detect DoGs per sample
       |
dogcatcher2_filter.R   Merge across samples, consensus calls
       |
dogcatcher2_deseq2.R   Quantify DoG expression, DESeq2 analysis
       |
post_analysis/         Optional downstream analyses (see below)
```

## Post-Analysis

Optional scripts in the `post_analysis/` folder for downstream analysis after DoG detection.

| Script | Description |
|--------|-------------|
| `dogcatcher2_longread_truth.R` | Generate ground truth DoG calls from PacBio/ONT long-read alignments. Includes 5' origin filtering to prevent misattribution from overlapping genes. |
| `dogcatcher2_te_enrichment.R` | Test TE enrichment in DoG regions vs matched controls. Computes TE density per family, inverted Alu dsRNA pair enrichment, and integrates telescope/stellarscope TE expression. |
| `find_alu_dsrna_pairs.py` | Find inverted Alu pairs in the same intron/UTR that can form dsRNA structures. Generates input for the TE enrichment script. |
| `dogcatcher2_integrate_bulk.R` | Integrate DoGs with telescope (TE quantification), JACUSA2 (RNA editing), LeafCutter (splicing), IRFinder (intron retention), and CIRI2 (circular RNA). |
| `dogcatcher2_integrate_sc.R` | Single-cell version of integration. Organizes results by cell type using stellarscope and cell-type-specific tool outputs. |
| `dogcatcher2_post_analysis.R` | Filter significant DE results and generate summary plots from DESeq2 output. |
| `dogcatcher2_immune_post_analysis.R` | Cross-reference DoG-associated genes with immune pathway gene panels (MDA5/RIG-I, type I IFN, ISG effectors). |
| `dogcatcher2_benchmark.R` | Compare detector calls against long-read truth. Computes precision, recall, F1, boundary accuracy, and length ratios. |
| `dogcatcher2_precompute_features.R` | Precompute per-window genomic features (TE density, GC content, G-quadruplex, dsRNA potential) downstream of all genes for ML applications. |

## How it works

1. **Gene body normalization**: For each gene, Dogcatcher2 measures coverage in the last exon(s) (>= 500bp) as a reference. Downstream coverage in each window is divided by this reference, producing a normalized signal that is independent of expression level. Genes with < 3x exon coverage are excluded.

2. **Detection**: The chosen statistical detector operates on the normalized signal to identify where readthrough ends. Bayesian changepoint computes posterior probability of a transition at each window. Segmented regression fits an exponential decay model matching the biological decay of readthrough transcription.

3. **Read-in correction**: Genes downstream of detected DoGs are flagged as "read-in" genes (PoGs), and their expression can be corrected for upstream readthrough contamination.

## Benchmarking

Dogcatcher2 was benchmarked against PacBio Kinnex long-read ground truth from LongBench (H146, H1975, H526) and SG-NEx (HepG2). Compared to ARTDeco:

- **4x higher detection F1** (0.334 vs 0.080 on LongBench)
- **Best boundary accuracy** with Bayesian changepoint (length ratio 1.20 vs 0.70 for ARTDeco)
- **Replicates across datasets** (F1 0.312 on SG-NEx HepG2)
- **Robust to depth**: outperforms ARTDeco at full depth using only 5% of reads
- **Works on single-cell**: pseudobulk detection from ~500+ cells

DoG regions show 1.4x enrichment for Alu elements, with 44% containing inverted Alu pairs capable of forming dsRNA (vs 31% in controls). TEs within DoGs show 2-3x higher expression (LocusMasterTE/Stellarscope).

See the `paper/` directory for SLURM scripts, benchmark code, and figure generation.

## Citation

Melnick M, Link CD. Dogcatcher2: Improved statistical detection of transcriptional readthrough and repetitive element analysis across sequencing platforms. (2026)

## License

MIT
