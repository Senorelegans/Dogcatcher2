#!/usr/bin/env python3
"""
Benchmark Dogcatcher detectors against polyA-filtered long-read truth.

Steps:
  1. Load PacBio long-read truth (with 5' origin filter)
  2. Download GENCODE polyA sites and remove truth DoGs overlapping known polyA
  3. Filter truth to min 4kb extension, min 2 readthrough reads
  4. Compare each detector's Illumina results against filtered truth
  5. Also compare ARTDeco results
  6. Output summary table + per-gene results

Usage:
  python benchmark_with_polya_filter.py

All paths are relative to ~/data/sgnex_results/
"""

import os
import gzip
import urllib.request
import tempfile
import pandas as pd
import numpy as np
from pathlib import Path
from scipy import stats

# ── Config ──────────────────────────────────────────────────────────────
DATA_DIR = os.path.expanduser("~/data/sgnex_results")
TRUTH_FILE = os.path.join(DATA_DIR, "truth_v2/HepG2_PacBio/HepG2_PacBio_truth_dogs.tsv.gz")
ILLUMINA_DIR = os.path.join(DATA_DIR, "illumina_bench")
ARTDECO_DIR = os.path.join(DATA_DIR, "artdeco")
OUTPUT_DIR = os.path.join(DATA_DIR, "benchmark_polya_filtered")

MIN_DOG_LENGTH = 4000
MIN_READS = 2
POLYA_URL = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.polyAs.gff3.gz"


def load_truth(truth_file, min_reads=2, min_length=4000):
    """Load PacBio long-read truth."""
    truth = pd.read_csv(truth_file, sep="\t")
    print(f"Raw truth genes: {len(truth)}")
    truth = truth[(truth["n_reads_readthrough"] >= min_reads) &
                  (truth["max_extension"] >= min_length)]
    print(f"After min_reads>={min_reads}, min_length>={min_length}: {len(truth)}")
    truth["gid"] = truth["gene_id"].str.replace(r"\.\d+$", "", regex=True)
    return truth


def download_polya_sites(url):
    """Download GENCODE polyA sites, return as DataFrame with chr, start, end, strand."""
    print(f"Downloading GENCODE polyA sites...")
    tmp = tempfile.NamedTemporaryFile(suffix=".gff3.gz", delete=False)
    urllib.request.urlretrieve(url, tmp.name)

    records = []
    with gzip.open(tmp.name, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 9:
                continue
            records.append({
                "chr": parts[0],
                "start": int(parts[3]),
                "end": int(parts[4]),
                "strand": parts[6]
            })

    os.unlink(tmp.name)
    polya = pd.DataFrame(records)
    print(f"  Loaded {len(polya)} polyA sites")
    return polya


def filter_truth_by_polya(truth, polya):
    """Remove truth DoGs that overlap known polyA sites."""
    # Build DoG regions
    dog_regions = []
    for _, row in truth.iterrows():
        if row["strand"] == "+":
            dog_start = row["tes"]
            dog_end = row["tes"] + row["max_extension"]
        else:
            dog_start = row["tes"] - row["max_extension"]
            dog_end = row["tes"]
        dog_regions.append({
            "gene_id": row["gene_id"],
            "gid": row["gid"],
            "chr": row["chr"],
            "start": dog_start,
            "end": dog_end,
            "strand": row["strand"]
        })
    dogs = pd.DataFrame(dog_regions)

    # Find overlaps with polyA sites (same chromosome and strand)
    genes_with_polya = set()
    for chrom in dogs["chr"].unique():
        chr_dogs = dogs[dogs["chr"] == chrom]
        chr_polya = polya[polya["chr"] == chrom]

        for _, dog in chr_dogs.iterrows():
            # Check same-strand polyA sites that fall within the DoG region
            overlaps = chr_polya[
                (chr_polya["strand"] == dog["strand"]) &
                (chr_polya["start"] < dog["end"]) &
                (chr_polya["end"] > dog["start"])
            ]
            if len(overlaps) > 0:
                genes_with_polya.add(dog["gene_id"])

    n_before = len(truth)
    truth_filtered = truth[~truth["gene_id"].isin(genes_with_polya)].copy()
    n_after = len(truth_filtered)
    print(f"PolyA filter: {n_before} → {n_after} ({n_before - n_after} removed, {(n_before-n_after)/n_before*100:.1f}%)")

    return truth_filtered


def compute_metrics(truth, det_genes):
    """Compute precision, recall, F1, and length accuracy."""
    truth_gids = set(truth["gid"])
    det_gids = set(det_genes["gid"]) if len(det_genes) > 0 else set()

    tp = len(truth_gids & det_gids)
    fp = len(det_gids - truth_gids)
    fn = len(truth_gids - det_gids)

    recall = tp / (tp + fn) if (tp + fn) > 0 else None
    precision = tp / (tp + fp) if (tp + fp) > 0 else None
    f1 = (2 * precision * recall / (precision + recall)) if (precision and recall and (precision + recall) > 0) else None

    # Length accuracy for TPs
    cor_med = None
    ratio_med = None
    mae_med = None

    if tp > 2:
        tp_det = det_genes[det_genes["gid"].isin(truth_gids)].copy()
        tp_truth = truth[truth["gid"].isin(det_gids)].copy()

        merged = tp_det.merge(tp_truth[["gid", "max_extension", "median_extension"]], on="gid")
        if len(merged) > 2:
            cor_med = merged["pred_length"].corr(merged["median_extension"])
            ratio_med = (merged["pred_length"] / merged["median_extension"]).median()
            mae_med = (merged["pred_length"] - merged["median_extension"]).abs().median()

    return {
        "TP": tp, "FP": fp, "FN": fn,
        "recall": round(recall, 4) if recall else None,
        "precision": round(precision, 4) if precision else None,
        "F1": round(f1, 4) if f1 else None,
        "cor_vs_median": round(cor_med, 4) if cor_med else None,
        "ratio_vs_median": round(ratio_med, 4) if ratio_med else None,
        "mae_vs_median_bp": round(mae_med) if mae_med else None
    }


def load_detector_results(results_csv, min_length=4000):
    """Load dogcatcher results CSV and filter to DoGs >= min_length."""
    det = pd.read_csv(results_csv, sep="\t")
    dogs = det[(det["type"] == "DOG") & (det["length"] >= min_length)].copy()
    dogs["gid"] = dogs["gene_id"].str.replace(r"\.\d+$", "", regex=True)
    det_genes = dogs.groupby("gid").agg(pred_length=("length", "max")).reset_index()
    return det_genes


def load_artdeco_results(bed_file):
    """Load ARTDeco BED output."""
    bed = pd.read_csv(bed_file, sep="\t", header=None,
                      names=["chr", "start", "end", "gene_id", "score", "strand"])
    bed["length"] = bed["end"] - bed["start"]
    bed["gid"] = bed["gene_id"].str.replace(r"\.\d+$", "", regex=True)
    det_genes = bed.groupby("gid").agg(pred_length=("length", "max")).reset_index()
    return det_genes


def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # ── Load and filter truth ───────────────────────────────────────────
    print("=" * 80)
    print("BENCHMARK — PolyA-filtered long-read truth")
    print("=" * 80)
    print()

    truth = load_truth(TRUTH_FILE, MIN_READS, MIN_DOG_LENGTH)
    polya = download_polya_sites(POLYA_URL)
    truth_filtered = filter_truth_by_polya(truth, polya)

    # Also save unfiltered for comparison
    truth_unfiltered = truth.copy()

    print(f"\nTruth genes (unfiltered): {len(truth_unfiltered)}")
    print(f"Truth genes (polyA filtered): {len(truth_filtered)}")
    print()

    # ── Benchmark all Illumina detector runs ────────────────────────────
    results = []

    # Dogcatcher detectors
    if os.path.isdir(ILLUMINA_DIR):
        for dirname in sorted(os.listdir(ILLUMINA_DIR)):
            dirpath = os.path.join(ILLUMINA_DIR, dirname)
            if not os.path.isdir(dirpath):
                continue
            csvs = [f for f in os.listdir(dirpath) if f.endswith("_results.csv")]
            if not csvs:
                continue

            # Parse name: rep2_w100_bayesian_changepoint
            parts = dirname.split("_w")
            if len(parts) != 2:
                continue
            rep = parts[0]
            rest = parts[1].split("_", 1)
            win = int(rest[0])
            det = rest[1] if len(rest) > 1 else "unknown"

            det_genes = load_detector_results(os.path.join(dirpath, csvs[0]), MIN_DOG_LENGTH)

            # Benchmark against both filtered and unfiltered
            m_filt = compute_metrics(truth_filtered, det_genes)
            m_unfilt = compute_metrics(truth_unfiltered, det_genes)

            results.append({
                "method": f"dogcatcher_{det}",
                "rep": rep, "window_size": win,
                "n_dogs": len(det_genes),
                **{f"{k}_filtered": v for k, v in m_filt.items()},
                **{f"{k}_unfiltered": v for k, v in m_unfilt.items()}
            })

    # ARTDeco
    if os.path.isdir(ARTDECO_DIR):
        for rep_dir in sorted(os.listdir(ARTDECO_DIR)):
            rep_path = os.path.join(ARTDECO_DIR, rep_dir)
            if not os.path.isdir(rep_path):
                continue
            beds = [f for f in os.listdir(rep_path) if f.endswith(".dogs.bed") and "all_dogs" not in f]
            if not beds:
                continue

            rep = rep_dir  # e.g., "rep2"
            det_genes = load_artdeco_results(os.path.join(rep_path, beds[0]))

            m_filt = compute_metrics(truth_filtered, det_genes)
            m_unfilt = compute_metrics(truth_unfiltered, det_genes)

            results.append({
                "method": "ARTDeco",
                "rep": rep, "window_size": 500,
                "n_dogs": len(det_genes),
                **{f"{k}_filtered": v for k, v in m_filt.items()},
                **{f"{k}_unfiltered": v for k, v in m_unfilt.items()}
            })

    # ── Build results table ─────────────────────────────────────────────
    df = pd.DataFrame(results)

    # Save full results
    df.to_csv(os.path.join(OUTPUT_DIR, "benchmark_full.tsv"), sep="\t", index=False)

    # ── Average across reps ─────────────────────────────────────────────
    numeric_cols = [c for c in df.columns if c not in ["method", "rep", "window_size"]]
    avg = df.groupby(["method", "window_size"])[numeric_cols].mean().round(4).reset_index()
    avg = avg.sort_values("F1_filtered", ascending=False)

    avg.to_csv(os.path.join(OUTPUT_DIR, "benchmark_averaged.tsv"), sep="\t", index=False)

    # ── Print results ───────────────────────────────────────────────────
    print("=" * 80)
    print("RESULTS — Averaged across reps (sorted by F1, polyA-filtered truth)")
    print("=" * 80)

    display_cols = ["method", "window_size", "n_dogs",
                    "recall_filtered", "precision_filtered", "F1_filtered",
                    "ratio_vs_median_filtered", "mae_vs_median_bp_filtered",
                    "recall_unfiltered", "F1_unfiltered"]

    print(avg[display_cols].to_string(index=False))

    print()
    print(f"\nTruth: {len(truth_filtered)} genes (polyA-filtered) / {len(truth_unfiltered)} genes (unfiltered)")
    print(f"\nSaved to: {OUTPUT_DIR}/")
    print("  benchmark_full.tsv — per-rep results")
    print("  benchmark_averaged.tsv — averaged across reps")


if __name__ == "__main__":
    main()
