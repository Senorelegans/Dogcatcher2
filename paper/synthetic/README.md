# Synthetic DoG Benchmark

Generates synthetic RNA-seq data with known DoGs (Downstream-of-Gene transcripts) for benchmarking Dogcatcher detection algorithms with perfect ground truth.

## Why synthetic data?

Real long-read ground truth (SG-NEx PacBio/ONT) has confounders:
- **Alternative polyA sites** — reads ending at downstream polyA sites look like DoGs but are normal biology
- **Incomplete 3' UTR annotations** — some "readthrough" is actually normal transcription past a short annotation
- **Sparse long-read coverage** — median 2 readthrough reads per gene makes truth noisy
- **5' truncation** — some long reads lose their 5' end, making gene-of-origin ambiguous

Synthetic data has none of these issues. We know exactly which genes have DoGs, how long they are, and at what expression level.

## Biological basis

All parameters are derived from published DoG literature:

### DoG characteristics (Vilborg et al. 2015, 2017)
- ~10% of protein-coding genes produce DoGs under stress
- Average DoG length: 14kb
- Range: 5kb to >200kb
- DoGs are unspliced (continuous RNAPII transcription past TES)

### Coverage decay (measured from SG-NEx PacBio HepG2)
Real DoGs show exponential coverage decay downstream of the TES. We measured this from PacBio IsoSeq read endpoints:

```
Fraction of readthrough reads reaching each distance:
  >= 1kb:  100%
  >= 2kb:  100%
  >= 5kb:   99%
  >= 10kb:  96%
  >= 20kb:  79%
  >= 50kb:   0%

Fitted exponential decay:
  lambda = 0.000141 per bp
  Half-life = 4,919 bp (~5kb)

  coverage(distance) = initial * exp(-0.000141 * distance)
```

This means at 10kb past TES, ~25% of the initial readthrough signal remains. At 20kb, ~6%.

### Background noise
Real intergenic regions have ~1-2% of gene body signal from DNA contamination, mismapping, and pervasive transcription. We simulate this at 1.5% for all genes.

## Experimental design

| Parameter | Values | Justification |
|-----------|--------|---------------|
| DoG genes | 100 | ~10% of a typical experiment |
| Negative genes | 100 | False positive testing |
| DoG lengths | 5, 10, 20, 50, 100 kb | Covers literature range |
| Expression | 10x, 100x, 1000x coverage | Tests dynamic range |
| RT fraction | 10%, 25% | Realistic readthrough levels |
| Read length | 150 bp PE | Standard Illumina |
| Replicates | 3 | Statistical power |
| Decay half-life | 5 kb | From PacBio measurements |
| Background noise | 1.5% of gene body | From real intergenic signal |

## Pipeline

```
Step 1: generate_dog_transcriptome.R
  - Select 200 real genes from GENCODE GTF
  - Create transcript FASTA with DoG extensions at known lengths
  - Simulate decaying coverage via multiple sub-transcripts
  - Generate PE150 reads with polyester (3 replicates)
  - Output: FASTA, truth table, FASTQ files

Step 2: STAR alignment
  - Align simulated reads to hg38
  - Standard Dogcatcher alignment parameters

Step 3: Dogcatcher detection
  - Run all 5 detectors x 3 window sizes on aligned BAMs
  - Same pipeline as real data analysis

Step 4: Benchmark (local)
  - Compare detected DoGs against known truth
  - Metrics: recall vs DoG length, recall vs expression, boundary accuracy
  - No polyA filtering needed (ground truth is exact)
```

## How decay is simulated

Polyester generates uniform coverage per transcript. To create realistic exponential decay, we split each DoG into 1kb sub-transcripts with decreasing read counts:

```
Gene body coverage: 1000x (from expression level)
DoG at 0-1kb:   gene + 1kb extension, 130 reads (13% of RT reads end here)
DoG at 0-2kb:   gene + 2kb extension, 118 reads (decayed)
DoG at 0-3kb:   gene + 3kb extension, 107 reads
...
DoG at 0-10kb:  gene + 10kb extension, 37 reads
DoG at 0-20kb:  gene + 20kb extension, 5 reads
```

When aligned, these overlapping transcripts create a smooth decay from the TES outward, matching the real PacBio-measured decay profile.

## Files

- `generate_dog_transcriptome.R` — main generation script
- `run_synthetic_pipeline.sh` — SLURM script (generate + align + detect)
- `README.md` — this file

## References

- Vilborg et al. 2015 Mol Cell — DoG discovery, characteristics
- Vilborg et al. 2017 PNAS — Genomic features of readthrough
- SG-NEx (Chen et al. 2021) — Matched multi-platform RNA-seq benchmark
- Frazee et al. 2015 — Polyester RNA-seq simulator
