# Dogcatcher2

Gene body-normalized detection of transcriptional readthrough (DoGs) from RNA-seq data.

Dogcatcher2 detects Downstream-of-Gene (DoG) transcription by normalizing downstream coverage against the parent gene's expression level, making detection independent of sequencing depth and gene expression. It implements five statistical detectors and supports bulk RNA-seq, pseudobulk scRNA-seq/snRNA-seq, and long-read validation.

## Features

- **Gene body normalization** — expression-independent DoG detection
- **Five statistical detectors** — segmented regression, Bayesian changepoint, PELT, HMM, sliding window
- **Long-read validation mode** — ground truth from PacBio/ONT reads
- **Pseudobulk support** — works on scRNA-seq and snRNA-seq
- **Read-in gene detection** — identifies and corrects expression artifacts from upstream readthrough
- **DESeq2 integration** — differential DoG expression analysis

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

## Quick Start

### 1. Detect DoGs

```bash
Rscript dogcatcher2.R \
  --bam sample.bam \
  --gtf gencode_genes.gtf \
  --output_dir results/ \
  --sample_name my_sample \
  --detector segmented \
  --window_size 100 \
  --coverage_pct 0.10 \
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
  --sample_name my_sample \
  --detector segmented
```

### 2. Merge calls across samples (optional)

```bash
Rscript dogcatcher2_filter.R \
  --input_dir results/ \
  --output_dir filtered/ \
  --min_samples 2 \
  --filter longest
```

PolyA site filtering can be applied during merging to remove false DoGs caused by downstream polyadenylation:

```bash
Rscript dogcatcher2_filter.R \
  --input_dir results/ \
  --output_dir filtered/ \
  --polya_mode remove \
  --organism hg38
```

PolyA modes: `annotate` (flag but keep), `remove` (discard DoGs overlapping polyA sites), `skip` (no filtering).

### 3. Quantify and test differential expression (optional)

```bash
Rscript dogcatcher2_deseq2.R \
  --bam_dir bams/ \
  --contigs_dir filtered/ \
  --gtf gencode_genes.gtf \
  --output_dir deseq2_results/ \
  --threads 8
```

### 4. Post-analysis (optional)

```bash
Rscript dogcatcher2_post_analysis.R \
  --input_dir deseq2_results/ \
  --padj 0.05 \
  --format png
```

### Long-read ground truth

Generate ground truth DoG calls from PacBio or ONT long-read alignments:

```bash
Rscript dogcatcher2_longread_truth.R \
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

Outputs: `*_truth_dogs.tsv.gz` (per-gene truth), `*_truth_windows.tsv.gz` (per-window labels), `*_truth_dogs.bed`.

## Detectors

| Detector | Description | Best for |
|----------|-------------|----------|
| `segmented` | Segmented regression (recommended) | Best overall F1 and boundary accuracy |
| `bayesian_changepoint` | Bayesian changepoint detection | Close second, good boundaries |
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
| `--detector` | `segmented` | `segmented`, `bayesian_changepoint`, `changepoint`, `hmm`, or `sliding_window` |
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
dogcatcher2_post_analysis.R   Filter significant hits, generate plots
```

## How it works

1. **Gene body normalization**: For each gene, Dogcatcher2 measures coverage in the last exon(s) (>= 500bp) as a reference. Downstream coverage in each window is divided by this reference, producing a normalized signal that is independent of expression level. Genes with < 3x exon coverage are excluded.

2. **Detection**: The chosen statistical detector operates on the normalized signal to identify where readthrough ends. Segmented regression fits an exponential decay model, matching the biological decay of readthrough transcription.

3. **Read-in correction**: Genes downstream of detected DoGs are flagged as "read-in" genes (PoGs), and their expression can be corrected for upstream readthrough contamination.

## Benchmarking

Dogcatcher2 was benchmarked against PacBio Kinnex long-read ground truth from three LongBench lung cancer cell lines (H146, H1975, H526). Compared to ARTDeco:

- **4x higher detection F1** (0.334 vs 0.080)
- **7x more validated DoGs recovered** (3,429 vs 468 in H1975)
- **Robust to depth**: outperforms ARTDeco at full depth using only 5% of reads
- **Works on single-cell**: pseudobulk detection from ~500+ cells

See the `paper/` directory for figure scripts and full benchmark reproducibility.

## Citation

Melnick M, Link C. Dogcatcher2: Improved statistical detection of transcriptional readthrough across sequencing platforms. (2026)

## License

MIT
