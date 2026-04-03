#!/usr/bin/env python3
"""
SYNTHETIC scRNA DoG BENCHMARK — scReadSim with realistic decay

Models DoGs based on actual PacBio long-read measurements:
  - Exponential decay with half-life ~5kb (from HepG2 PacBio IsoSeq)
  - 1kb bins downstream of each gene's TES
  - Different expression levels matching real DoG genes from long-read data
  - Cell-type-specific DoGs (signal in one cluster, not others)

Uses scReadSim to generate realistic 10x Chromium 3' reads with proper
barcodes, UMIs, error profiles, and 3' bias.

Workflow:
  1. Load real DoG genes from long-read truth (PacBio validated)
  2. Create custom 1kb-binned intergene BED downstream of each gene
  3. Build intergene count matrix with exponential decay
  4. Use scReadSim to generate gene counts (from real template)
  5. Generate synthetic 10x reads (gene + intergene with DoGs)

Usage:
  python generate_scrna_dogs.py \
    --bam template_starsolo.bam \
    --gtf genes.gtf \
    --genome hg38.fa \
    --genome_sizes hg38.chrom.sizes \
    --barcodes barcodes.tsv \
    --longread_truth H1975_pacbio_truth_all.tsv.gz \
    --output_dir synthetic_scrna
"""

import os
import sys
import gzip
import argparse
import numpy as np
import pandas as pd

# Decay parameters measured from PacBio IsoSeq HepG2
DECAY_LAMBDA = 0.000141  # per bp
DECAY_HALF_LIFE = 4919   # bp (~5kb)
BIN_SIZE = 1000          # 1kb bins
N_BINS_MAX = 100         # up to 100kb downstream (matches bulk synthetic)
NOISE_FRAC = 0.015       # 1.5% background noise
DOG_LENGTHS = [5000, 10000, 20000, 50000, 100000]  # match bulk synthetic
RT_FRACTIONS = [0.10, 0.25]  # match bulk synthetic


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bam", required=True, help="Template 10x BAM (STARsolo output)")
    parser.add_argument("--gtf", required=True, help="Gene annotation GTF")
    parser.add_argument("--genome", required=True, help="Reference genome FASTA")
    parser.add_argument("--genome_sizes", required=True, help="Chromosome sizes file")
    parser.add_argument("--barcodes", required=True, help="Cell barcodes file")
    parser.add_argument("--longread_truth", default=None,
                        help="Long-read truth TSV (from dogcatcher --mode longread) to pick real DoG genes")
    parser.add_argument("--output_dir", default="synthetic_scrna")
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--bedtools", default="bedtools")
    parser.add_argument("--n_dog_high", type=int, default=20, help="High-expression DoG genes")
    parser.add_argument("--n_dog_med", type=int, default=20, help="Medium-expression DoG genes")
    parser.add_argument("--n_dog_low", type=int, default=20, help="Low-expression DoG genes")
    parser.add_argument("--n_dog_celltype", type=int, default=20, help="Cell-type-specific DoG genes")
    parser.add_argument("--n_negative", type=int, default=40, help="Negative genes (no DoGs)")
    parser.add_argument("--n_cores", type=int, default=8)
    parser.add_argument("--read_len", type=int, default=90)
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


def load_gtf_genes(gtf_file):
    """Load protein-coding genes from GTF."""
    genes = []
    with open(gtf_file) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            chrom = parts[0]
            start = int(parts[3]) - 1
            end = int(parts[4])
            strand = parts[6]
            attrs = parts[8]
            gene_id = gene_name = gene_type = ""
            for attr in attrs.split(";"):
                attr = attr.strip()
                if attr.startswith("gene_id"):
                    gene_id = attr.split('"')[1]
                elif attr.startswith("gene_name"):
                    gene_name = attr.split('"')[1]
                elif attr.startswith("gene_type"):
                    gene_type = attr.split('"')[1]
            std_chr = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
            if chrom in std_chr and gene_type == "protein_coding":
                genes.append({
                    "chrom": chrom, "start": start, "end": end,
                    "gene_id": gene_id, "gene_name": gene_name, "strand": strand,
                    "width": end - start
                })
    return pd.DataFrame(genes)


def load_chrom_sizes(genome_sizes_file):
    """Load chromosome sizes."""
    sizes = {}
    with open(genome_sizes_file) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 2:
                sizes[parts[0]] = int(parts[1])
    return sizes


def compute_intergenic_distances(genes_df):
    """Compute downstream intergenic distance per gene."""
    genes_df = genes_df.sort_values(["chrom", "start"]).reset_index(drop=True)
    genes_df["intergenic_right"] = np.nan
    for chrom in genes_df["chrom"].unique():
        idx = genes_df[genes_df["chrom"] == chrom].index
        if len(idx) > 1:
            genes_df.loc[idx[:-1], "intergenic_right"] = \
                genes_df.loc[idx[1:], "start"].values - genes_df.loc[idx[:-1], "end"].values
    return genes_df


def make_dog_bins_bed(target_genes, truth_table, chrom_sizes, bin_size=BIN_SIZE):
    """Create 1kb bins downstream of each target gene's TES.
    Number of bins per gene depends on the assigned DoG length."""
    records = []
    # Build lookup: gene_name -> dog_length
    dog_lengths = dict(zip(truth_table["gene_name"], truth_table["dog_length"]))

    for _, gene in target_genes.iterrows():
        chrom = gene["chrom"]
        chr_len = chrom_sizes.get(chrom, 999999999)
        # Use assigned DoG length, or N_BINS_MAX * bin_size for negatives (need bins to measure noise)
        gene_dog_len = dog_lengths.get(gene["gene_name"], 15000)  # negatives get 15kb
        n_bins = max(1, gene_dog_len // bin_size)

        for b in range(n_bins):
            if gene["strand"] == "+":
                bin_start = gene["end"] + b * bin_size
                bin_end = gene["end"] + (b + 1) * bin_size
            else:
                bin_end = gene["start"] - b * bin_size
                bin_start = gene["start"] - (b + 1) * bin_size
            bin_start = max(0, bin_start)
            bin_end = min(chr_len, bin_end)
            if bin_start >= bin_end:
                continue
            records.append({
                "chrom": chrom,
                "start": bin_start,
                "end": bin_end,
                "name": f"{gene['gene_name']}_dog_bin{b+1}",
                "score": 0,
                "strand": gene["strand"],
                "gene_id": gene["gene_id"],
                "gene_name": gene["gene_name"],
                "bin_idx": b + 1,
                "distance_from_tes": (b + 0.5) * bin_size
            })
    return pd.DataFrame(records)


def build_dog_count_matrix(bins_df, truth_table, n_cells, cluster_labels):
    """
    Build count matrix for intergene bins with exponential decay.

    Matches bulk synthetic parameters:
      - DoG lengths: 5/10/20/50/100 kb
      - RT fractions: 10%, 25%
      - Expression: high (~50 reads × rt_frac), medium (~20), low (~5)
      - Exponential decay: half-life 5kb from PacBio
      - Cell-type-specific: signal only in one cluster
      - Background noise: Poisson(1) everywhere
    """
    n_features = len(bins_df)
    count_matrix = np.zeros((n_features, n_cells), dtype=int)

    unique_clusters = np.unique(cluster_labels)

    for _, row in truth_table.iterrows():
        gene_name = row["gene_name"]
        gene_bins = bins_df[bins_df["gene_name"] == gene_name]

        if len(gene_bins) == 0 or not row["is_dog"]:
            continue

        # Base gene expression level
        if row["expression"] == "high":
            gene_expr = 50
        elif row["expression"] == "medium":
            gene_expr = 20
        elif row["expression"] == "low":
            gene_expr = 5
        else:
            continue

        # RT fraction scales how much signal leaks into intergenic
        rt_frac = row["rt_fraction"]
        base_dog_count = gene_expr * rt_frac  # reads at TES in intergenic
        dog_length = row["dog_length"]

        for _, bin_row in gene_bins.iterrows():
            bin_idx_in_matrix = bins_df.index.get_loc(bin_row.name)
            distance = bin_row["distance_from_tes"]

            # Only inject up to the assigned DoG length
            if distance > dog_length:
                continue

            # Exponential decay
            decay = np.exp(-DECAY_LAMBDA * distance)
            expected_count = max(0, int(base_dog_count * decay))
            if expected_count == 0:
                continue

            if row["dog_type"] == "cell_type_specific":
                target_cluster = row["target_cluster"]
                for cell_idx in range(n_cells):
                    if cluster_labels[cell_idx] == target_cluster:
                        count_matrix[bin_idx_in_matrix, cell_idx] += np.random.poisson(expected_count)
                    # Other clusters get nothing (just background noise added later)
            else:
                # Ubiquitous — all cells get signal
                for cell_idx in range(n_cells):
                    count_matrix[bin_idx_in_matrix, cell_idx] += np.random.poisson(expected_count)

    # Add background noise to ALL bins (including negatives)
    noise = np.random.poisson(1, size=(n_features, n_cells))
    count_matrix = count_matrix + noise

    return count_matrix


def main():
    args = parse_args()
    np.random.seed(args.seed)
    os.makedirs(args.output_dir, exist_ok=True)

    print("=" * 80)
    print("SYNTHETIC scRNA DoG BENCHMARK — Realistic Decay Model")
    print("=" * 80)
    print(f"Decay half-life: {DECAY_HALF_LIFE} bp (from PacBio measurements)")
    print(f"Bins: up to {N_BINS_MAX} × {BIN_SIZE}bp = {N_BINS_MAX * BIN_SIZE / 1000}kb downstream")
    print()

    # ── Load genes and compute intergenic distances ──────────────────────
    print("[1/7] Loading genes...")
    genes_df = load_gtf_genes(args.gtf)
    genes_df = compute_intergenic_distances(genes_df)
    chrom_sizes = load_chrom_sizes(args.genome_sizes)

    # Filter: need enough intergenic space for largest DoG (100kb) + buffer
    candidates = genes_df[
        (genes_df["width"] >= 5000) &
        (genes_df["intergenic_right"] >= max(DOG_LENGTHS) + 5000)
    ].copy()
    print(f"  Candidate genes: {len(candidates)}")

    # ── Select DoG genes ─────────────────────────────────────────────────
    print("\n[2/7] Selecting DoG genes...")

    # If long-read truth provided, pick real DoG genes
    if args.longread_truth and os.path.exists(args.longread_truth):
        print(f"  Using long-read truth: {args.longread_truth}")
        if args.longread_truth.endswith(".gz"):
            truth_lr = pd.read_csv(args.longread_truth, sep="\t", compression="gzip")
        else:
            truth_lr = pd.read_csv(args.longread_truth, sep="\t")
        truth_lr["gid"] = truth_lr["gene_id"].str.replace(r"\.\d+$", "", regex=True)
        candidates["gid"] = candidates["gene_id"].str.replace(r"\.\d+$", "", regex=True)

        # Pick genes that are real DoGs in long reads
        real_dogs = candidates[candidates["gid"].isin(truth_lr["gid"])]
        print(f"  Real DoG genes in candidates: {len(real_dogs)}")
    else:
        real_dogs = candidates
        print("  No long-read truth provided — using random candidates")

    n_total_dogs = args.n_dog_high + args.n_dog_med + args.n_dog_low + args.n_dog_celltype
    n_total = n_total_dogs + args.n_negative

    if len(real_dogs) < n_total_dogs:
        print(f"  WARNING: only {len(real_dogs)} real DoG candidates, supplementing with random")
        real_dogs = candidates.head(n_total_dogs)

    selected_dogs = real_dogs.sample(n=min(n_total_dogs, len(real_dogs)), random_state=args.seed)
    negatives = candidates[~candidates.index.isin(selected_dogs.index)].sample(
        n=min(args.n_negative, len(candidates) - len(selected_dogs)), random_state=args.seed)

    # Assign expression levels, DoG lengths, RT fractions — matching bulk synthetic
    truth_records = []
    idx = 0
    for expr, n in [("high", args.n_dog_high), ("medium", args.n_dog_med), ("low", args.n_dog_low)]:
        for j, (_, gene) in enumerate(selected_dogs.iloc[idx:idx + n].iterrows()):
            dog_len = DOG_LENGTHS[j % len(DOG_LENGTHS)]
            rt_frac = RT_FRACTIONS[j % len(RT_FRACTIONS)]
            truth_records.append({
                "gene_id": gene["gene_id"], "gene_name": gene["gene_name"],
                "chrom": gene["chrom"], "start": gene["start"], "end": gene["end"],
                "strand": gene["strand"], "expression": expr,
                "dog_length": dog_len, "rt_fraction": rt_frac,
                "dog_type": "ubiquitous", "target_cluster": -1, "is_dog": True
            })
        idx += n

    # Cell-type-specific — also vary lengths and RT fractions
    for j, (_, gene) in enumerate(selected_dogs.iloc[idx:idx + args.n_dog_celltype].iterrows()):
        dog_len = DOG_LENGTHS[j % len(DOG_LENGTHS)]
        rt_frac = RT_FRACTIONS[j % len(RT_FRACTIONS)]
        truth_records.append({
            "gene_id": gene["gene_id"], "gene_name": gene["gene_name"],
            "chrom": gene["chrom"], "start": gene["start"], "end": gene["end"],
            "strand": gene["strand"], "expression": "medium",
            "dog_length": dog_len, "rt_fraction": rt_frac,
            "dog_type": "cell_type_specific",
            "target_cluster": np.random.randint(0, 4),
            "is_dog": True
        })

    # Negatives
    for _, gene in negatives.iterrows():
        truth_records.append({
            "gene_id": gene["gene_id"], "gene_name": gene["gene_name"],
            "chrom": gene["chrom"], "start": gene["start"], "end": gene["end"],
            "strand": gene["strand"], "expression": "none",
            "dog_length": 0, "rt_fraction": 0,
            "dog_type": "negative", "target_cluster": -1, "is_dog": False
        })

    truth_df = pd.DataFrame(truth_records)
    truth_file = os.path.join(args.output_dir, "scrna_dog_truth.tsv")
    truth_df.to_csv(truth_file, sep="\t", index=False)

    print(f"  High expression DoGs: {args.n_dog_high}")
    print(f"  Medium expression DoGs: {args.n_dog_med}")
    print(f"  Low expression DoGs: {args.n_dog_low}")
    print(f"  Cell-type-specific DoGs: {args.n_dog_celltype}")
    print(f"  Negative genes: {len(negatives)}")
    print(f"  Truth saved: {truth_file}")

    # ── Create 1kb bins downstream of all target genes ───────────────────
    print("\n[3/7] Creating 1kb bin BED file...")
    all_target_genes = pd.concat([selected_dogs, negatives])
    bins_df = make_dog_bins_bed(all_target_genes, truth_df, chrom_sizes)
    bins_bed_file = os.path.join(args.output_dir, "dog_intergene_bins.bed")
    bins_df[["chrom", "start", "end", "name", "score", "strand"]].to_csv(
        bins_bed_file, sep="\t", header=False, index=False)
    print(f"  Created {len(bins_df)} bins for {len(all_target_genes)} genes")
    print(f"  BED: {bins_bed_file}")

    # ── Create gene features BED using scReadSim ─────────────────────────
    print("\n[4/7] Creating gene features with scReadSim...")
    import scReadSim.Utility as Utility
    import scReadSim.GenerateSyntheticCount as GenerateSyntheticCount
    import scReadSim.scRNA_GenerateBAM as scRNA_GenerateBAM

    Utility.scRNA_CreateFeatureSets(
        INPUT_bamfile=args.bam,
        samtools_directory=os.path.dirname(args.samtools) or ".",
        bedtools_directory=os.path.dirname(args.bedtools) or ".",
        outdirectory=args.output_dir,
        genome_annotation=args.gtf,
        genome_size_file=args.genome_sizes
    )

    # Find gene BED
    gene_bed = None
    for f in os.listdir(args.output_dir):
        if "gene" in f.lower() and f.endswith(".bed") and "intergene" not in f.lower() and "dog" not in f.lower():
            gene_bed = os.path.join(args.output_dir, f)
            break
    print(f"  Gene BED: {gene_bed}")

    # ── Extract gene count matrix and generate synthetic counts ──────────
    print("\n[5/7] Extracting gene counts and generating synthetic counts...")

    gene_countmat = "scrna_gene.countmatrix"
    Utility.scRNA_bam2countmat_paral(
        cells_barcode_file=args.barcodes,
        bed_file=gene_bed,
        INPUT_bamfile=args.bam,
        outdirectory=args.output_dir,
        count_mat_filename=gene_countmat,
        UMI_modeling=True,
        UMI_tag="UB:Z",
        n_cores=args.n_cores
    )

    # Create cell labels file (4 clusters) so scDesign2 skips Louvain clustering
    # Format: one label per line, matching the number of cells in the count matrix
    # Read the count matrix to get actual number of cells
    countmat_file = os.path.join(args.output_dir, gene_countmat + ".txt")
    with open(countmat_file) as f:
        first_line = f.readline().strip().split("\t")
        n_cells_in_matrix = len(first_line) - 1  # subtract row name column

    cell_labels = np.array([str(i % 4) for i in range(n_cells_in_matrix)])
    cell_label_file = os.path.join(args.output_dir, "cell_labels_input.txt")
    # Write with quotes to match scReadSim format
    with open(cell_label_file, "w") as f:
        for label in cell_labels:
            f.write(f'"{label}"\n')

    unique, counts = np.unique(cell_labels, return_counts=True)
    print(f"  Pre-assigned {n_cells_in_matrix} cells to {len(unique)} clusters: {dict(zip(unique, counts))}")

    GenerateSyntheticCount.scRNA_GenerateSyntheticCount(
        count_mat_filename=gene_countmat,
        directory=args.output_dir,
        outdirectory=args.output_dir,
        celllabel_file=cell_label_file
    )

    # Get cluster labels from the synthetic output
    synth_label_file = os.path.join(args.output_dir,
        f"{gene_countmat}.scDesign2Simulated.CellTypeLabel.txt")
    if os.path.exists(synth_label_file):
        cluster_labels = pd.read_csv(synth_label_file, header=None).iloc[:, 0].values
        # Strip quotes if present
        cluster_labels = np.array([str(x).strip('"') for x in cluster_labels])
    else:
        # Fallback to our input labels
        cluster_labels = cell_labels

    n_cells = len(cluster_labels)
    print(f"  Cells: {n_cells}, Clusters: {len(np.unique(cluster_labels))}")

    # ── Build intergene count matrix with exponential decay ──────────────
    print("\n[6/7] Building DoG count matrix with exponential decay...")

    # Update target_cluster for cell-type-specific DoGs based on actual clusters
    unique_clusters = np.unique(cluster_labels)
    for i, row in truth_df.iterrows():
        if row["dog_type"] == "cell_type_specific":
            truth_df.at[i, "target_cluster"] = unique_clusters[row["target_cluster"] % len(unique_clusters)]

    intergene_counts = build_dog_count_matrix(bins_df, truth_df, n_cells, cluster_labels)

    # Save as count matrix file
    intergene_countmat_file = os.path.join(args.output_dir, "dog_intergene_countmat.txt")
    intergene_df = pd.DataFrame(intergene_counts, index=bins_df["name"].values)
    intergene_df.to_csv(intergene_countmat_file, sep="\t")
    print(f"  Intergene count matrix: {intergene_counts.shape}")
    print(f"  Non-zero entries: {np.count_nonzero(intergene_counts)}")

    # Also save the synthetic cell labels
    synth_cell_label = os.path.join(args.output_dir,
        f"synthetic_cell_label_file.scDesign2Simulated.CellTypeLabel.txt")
    if not os.path.exists(synth_cell_label):
        pd.DataFrame(cluster_labels).to_csv(synth_cell_label, sep="\t", header=False, index=False)

    # ── Generate synthetic reads ─────────────────────────────────────────
    print("\n[7/7] Generating synthetic reads...")

    synth_gene_file = os.path.join(args.output_dir,
        f"{gene_countmat}.scDesign2Simulated.txt")

    # Gene reads
    print("  Generating gene reads...")
    scRNA_GenerateBAM.scRNA_GenerateBAMCoord(
        bed_file=gene_bed,
        UMI_count_mat_file=synth_gene_file,
        synthetic_cell_label_file=synth_cell_label,
        read_bedfile_prename="synth_scrna.gene",
        INPUT_bamfile=args.bam,
        outdirectory=args.output_dir,
        OUTPUT_cells_barcode_file="synthetic_barcodes.txt",
        jitter_size=5,
        read_len=args.read_len
    )

    # Intergene reads (with DoG decay)
    print("  Generating intergene reads (with DoG decay)...")
    scRNA_GenerateBAM.scRNA_GenerateBAMCoord(
        bed_file=bins_bed_file,
        UMI_count_mat_file=intergene_countmat_file,
        synthetic_cell_label_file=synth_cell_label,
        read_bedfile_prename="synth_scrna.intergene",
        INPUT_bamfile=args.bam,
        outdirectory=args.output_dir,
        OUTPUT_cells_barcode_file="synthetic_barcodes.txt",
        jitter_size=5,
        read_len=args.read_len
    )

    # Combine
    print("  Combining gene + intergene reads...")
    scRNA_GenerateBAM.scRNA_CombineBED(
        outdirectory=args.output_dir,
        gene_read_bedfile_prename="synth_scrna.gene",
        intergene_read_bedfile_prename="synth_scrna.intergene",
        BED_filename_combined_pre="synth_scrna.combined"
    )

    # Convert to FASTQ
    print("  Converting to FASTQ...")
    scRNA_GenerateBAM.scRNA_BED2FASTQ(
        bedtools_directory=os.path.dirname(args.bedtools) or ".",
        seqtk_directory="",
        referenceGenome_file=args.genome,
        outdirectory=args.output_dir,
        BED_filename_combined="synth_scrna.combined",
        synthetic_fastq_prename="synth_scrna"
    )

    # ── Summary ──────────────────────────────────────────────────────────
    print()
    print("=" * 80)
    print("SYNTHETIC scRNA DoG GENERATION COMPLETE")
    print("=" * 80)
    print(f"Output: {args.output_dir}")
    print(f"Truth: {truth_file}")
    print(f"  High expression DoGs: {args.n_dog_high} (base ~50 reads/bin)")
    print(f"  Medium expression DoGs: {args.n_dog_med} (base ~20 reads/bin)")
    print(f"  Low expression DoGs: {args.n_dog_low} (base ~5 reads/bin)")
    print(f"  Cell-type-specific: {args.n_dog_celltype}")
    print(f"  Negatives: {len(negatives)}")
    print(f"  Decay: half-life {DECAY_HALF_LIFE}bp, {N_BINS}×{BIN_SIZE}bp bins")
    if args.longread_truth:
        print(f"  DoG genes selected from long-read validated set")
    print()
    print("Next: STARsolo align → pseudobulk → dogcatcher → benchmark")
    print("=" * 80)


if __name__ == "__main__":
    main()
