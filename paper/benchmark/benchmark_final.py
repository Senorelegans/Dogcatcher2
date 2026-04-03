#!/usr/bin/env python3
"""
Final Dogcatcher Benchmark — polyA-filtered long-read truth

Compares all detectors and ARTDeco against:
  1. PacBio truth (polyA filtered)
  2. ONT truth (polyA filtered)
  3. Consensus truth (DoGs found in BOTH PacBio and ONT, polyA filtered)

All metrics are per-DoG (one DoG per gene max).
"""

import os
import gzip
import urllib.request
import tempfile
import pandas as pd
import numpy as np
from pathlib import Path

DATA_DIR = os.path.expanduser("~/data/sgnex_results")
ILLUMINA_DIR = os.path.join(DATA_DIR, "illumina_bench")
ARTDECO_DIR = os.path.join(DATA_DIR, "artdeco")
OUTPUT_DIR = os.path.join(DATA_DIR, "benchmark_final")
MIN_DOG_LENGTH = 4000
MIN_READS = 2
POLYA_URL = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.polyAs.gff3.gz"


def load_truth(path, min_reads, min_length):
    df = pd.read_csv(path, sep="\t")
    df = df[(df["n_reads_readthrough"] >= min_reads) & (df["max_extension"] >= min_length)]
    df["gid"] = df["gene_id"].str.replace(r"\.\d+$", "", regex=True)
    return df


def load_polya(url):
    tmp = tempfile.NamedTemporaryFile(suffix=".gff3.gz", delete=False)
    urllib.request.urlretrieve(url, tmp.name)
    records = []
    with gzip.open(tmp.name, "rt") as f:
        for line in f:
            if line.startswith("#"): continue
            p = line.strip().split("\t")
            if len(p) < 9: continue
            records.append({"chr": p[0], "start": int(p[3]), "end": int(p[4]), "strand": p[6]})
    os.unlink(tmp.name)
    return pd.DataFrame(records)


def filter_polya(truth, polya):
    genes_with_polya = set()
    for chrom in truth["chr"].unique():
        ct = truth[truth["chr"] == chrom]
        cp = polya[polya["chr"] == chrom]
        for _, row in ct.iterrows():
            if row["strand"] == "+":
                ds, de = row["tes"], row["tes"] + row["max_extension"]
            else:
                ds, de = row["tes"] - row["max_extension"], row["tes"]
            if len(cp[(cp["strand"] == row["strand"]) & (cp["start"] < de) & (cp["end"] > ds)]) > 0:
                genes_with_polya.add(row["gene_id"])
    return truth[~truth["gene_id"].isin(genes_with_polya)].copy()


def compute_metrics(truth_gids, det_genes, truth_df=None):
    det_gids = set(det_genes["gid"]) if len(det_genes) > 0 else set()
    tp = len(truth_gids & det_gids)
    fp = len(det_gids - truth_gids)
    fn = len(truth_gids - det_gids)

    rec = tp / (tp + fn) if (tp + fn) > 0 else None
    prec = tp / (tp + fp) if (tp + fp) > 0 else None
    f1 = (2 * prec * rec / (prec + rec)) if (prec and rec and (prec + rec) > 0) else None

    ratio_med = None
    mae_med = None
    if tp > 2 and truth_df is not None:
        tp_det = det_genes[det_genes["gid"].isin(truth_gids)]
        merged = tp_det.merge(truth_df[["gid", "median_extension"]], on="gid")
        if len(merged) > 2:
            ratio_med = float((merged["pred_length"] / merged["median_extension"]).median())
            mae_med = float((merged["pred_length"] - merged["median_extension"]).abs().median())

    return {
        "n_truth_dogs": len(truth_gids),
        "TP": tp, "FP": fp, "FN": fn,
        "recall": round(rec, 4) if rec else None,
        "precision": round(prec, 4) if prec else None,
        "F1": round(f1, 4) if f1 else None,
        "length_ratio_vs_median": round(ratio_med, 4) if ratio_med else None,
        "MAE_vs_median_bp": round(mae_med) if mae_med else None,
    }


def load_dogcatcher(csv_path, min_length):
    det = pd.read_csv(csv_path, sep="\t")
    dogs = det[(det["type"] == "DOG") & (det["length"] >= min_length)].copy()
    dogs["gid"] = dogs["gene_id"].str.replace(r"\.\d+$", "", regex=True)
    return dogs.groupby("gid").agg(pred_length=("length", "max")).reset_index()


def load_artdeco(bed_path):
    bed = pd.read_csv(bed_path, sep="\t", header=None,
                      names=["chr", "start", "end", "gene_id", "score", "strand"])
    bed["length"] = bed["end"] - bed["start"]
    bed["gid"] = bed["gene_id"].str.replace(r"\.\d+$", "", regex=True)
    return bed.groupby("gid").agg(pred_length=("length", "max")).reset_index()


def print_table(title, df, cols):
    print(f"\n{'='*100}")
    print(title)
    print("="*100)
    print(df[cols].to_string(index=False))


def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # ── Load truths ─────────────────────────────────────────────────────
    print("Loading truth sets...")
    pb_raw = load_truth(f"{DATA_DIR}/truth_v2/HepG2_PacBio/HepG2_PacBio_truth_dogs.tsv.gz", MIN_READS, MIN_DOG_LENGTH)
    ont_raw = load_truth(f"{DATA_DIR}/truth_v2/HepG2_ONT_dRNA/HepG2_ONT_dRNA_truth_dogs.tsv.gz", MIN_READS, MIN_DOG_LENGTH)

    print("Downloading polyA sites...")
    polya = load_polya(POLYA_URL)

    print("Filtering by polyA overlap...")
    pb_filt = filter_polya(pb_raw, polya)
    ont_filt = filter_polya(ont_raw, polya)

    pb_gids = set(pb_filt["gid"])
    ont_gids = set(ont_filt["gid"])
    consensus_gids = pb_gids & ont_gids

    # For length comparison, use PacBio truth (higher quality reads)
    consensus_truth_df = pb_filt[pb_filt["gid"].isin(consensus_gids)]

    print(f"\n  PacBio DoGs (polyA filtered):    {len(pb_gids)}")
    print(f"  ONT DoGs (polyA filtered):       {len(ont_gids)}")
    print(f"  Consensus DoGs (both platforms):  {len(consensus_gids)}")

    # ── Collect all detector results ────────────────────────────────────
    all_results = []

    # Dogcatcher detectors
    for dirname in sorted(os.listdir(ILLUMINA_DIR)):
        dirpath = os.path.join(ILLUMINA_DIR, dirname)
        if not os.path.isdir(dirpath): continue
        csvs = [f for f in os.listdir(dirpath) if f.endswith("_results.csv")]
        if not csvs: continue

        parts = dirname.split("_w")
        if len(parts) != 2: continue
        rep = parts[0]
        rest = parts[1].split("_", 1)
        win = int(rest[0])
        det = rest[1]

        det_genes = load_dogcatcher(os.path.join(dirpath, csvs[0]), MIN_DOG_LENGTH)

        for truth_name, truth_gids_set, truth_df in [
            ("PacBio", pb_gids, pb_filt),
            ("ONT", ont_gids, ont_filt),
            ("Consensus", consensus_gids, consensus_truth_df)
        ]:
            m = compute_metrics(truth_gids_set, det_genes, truth_df)
            all_results.append({
                "method": f"dogcatcher_{det}",
                "rep": rep, "window_bp": win,
                "truth_platform": truth_name,
                "n_dogs_called": len(det_genes),
                **m
            })

    # ARTDeco
    for rep_dir in sorted(os.listdir(ARTDECO_DIR)):
        rep_path = os.path.join(ARTDECO_DIR, rep_dir)
        if not os.path.isdir(rep_path): continue
        beds = [f for f in os.listdir(rep_path) if f.endswith(".dogs.bed") and "all_dogs" not in f]
        if not beds: continue

        det_genes = load_artdeco(os.path.join(rep_path, beds[0]))

        for truth_name, truth_gids_set, truth_df in [
            ("PacBio", pb_gids, pb_filt),
            ("ONT", ont_gids, ont_filt),
            ("Consensus", consensus_gids, consensus_truth_df)
        ]:
            m = compute_metrics(truth_gids_set, det_genes, truth_df)
            all_results.append({
                "method": "ARTDeco",
                "rep": rep_dir, "window_bp": 500,
                "truth_platform": truth_name,
                "n_dogs_called": len(det_genes),
                **m
            })

    df = pd.DataFrame(all_results)

    # ── Average across reps ─────────────────────────────────────────────
    num_cols = ["n_dogs_called", "n_truth_dogs", "TP", "FP", "FN",
                "recall", "precision", "F1",
                "length_ratio_vs_median", "MAE_vs_median_bp"]
    avg = df.groupby(["method", "window_bp", "truth_platform"])[num_cols].mean().round(4).reset_index()

    display = ["method", "window_bp", "n_dogs_called",
               "recall", "precision", "F1",
               "length_ratio_vs_median", "MAE_vs_median_bp"]

    # ── Print tables ────────────────────────────────────────────────────
    for platform in ["PacBio", "ONT", "Consensus"]:
        sub = avg[avg["truth_platform"] == platform].sort_values("F1", ascending=False)
        n_truth = int(sub["n_truth_dogs"].iloc[0]) if len(sub) > 0 else 0
        print_table(
            f"vs {platform} truth — {n_truth} DoGs (>=4kb, >=2 reads, polyA filtered)",
            sub, display
        )

    # ── Save ────────────────────────────────────────────────────────────
    df.to_csv(os.path.join(OUTPUT_DIR, "benchmark_per_rep.tsv"), sep="\t", index=False)
    avg.to_csv(os.path.join(OUTPUT_DIR, "benchmark_averaged.tsv"), sep="\t", index=False)

    # Also save a clean summary of just the best config per method
    best = avg[avg["truth_platform"] == "PacBio"].sort_values("F1", ascending=False).drop_duplicates("method")
    best.to_csv(os.path.join(OUTPUT_DIR, "benchmark_best_per_method.tsv"), sep="\t", index=False)

    print(f"\n\nSaved to {OUTPUT_DIR}/")
    print("  benchmark_per_rep.tsv — all results per replicate")
    print("  benchmark_averaged.tsv — averaged across reps")
    print("  benchmark_best_per_method.tsv — best window size per method (vs PacBio)")


if __name__ == "__main__":
    main()
