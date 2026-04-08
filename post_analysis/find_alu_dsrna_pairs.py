#!/usr/bin/env python3
"""
Find Alu pairs that can form dsRNA — intron/UTR-aware.

Two Alus form dsRNA when they are:
  1. In the same transcript (same intron or same UTR)
  2. On opposite strands
  3. Both Alu family (sequence similarity >70% guaranteed)

This is biologically accurate — intergenic Alus on opposite strands
do NOT form dsRNA because there's no RNA molecule connecting them.

Steps:
  1. Load GENCODE gene/transcript annotations → extract introns + UTRs
  2. Load Alu loci from BED
  3. For each intron/UTR, find all Alu pairs on opposite strands
  4. Output: alu_dsrna_pairs.tsv with pair coordinates

Then feed these pairs into precompute_alu_folds.py for ViennaRNA folding.

Usage:
    cd ProcessRNAseq/
    conda run -n rnaseq python find_alu_dsrna_pairs.py

    # Validate against REDIportal for specific genes:
    conda run -n rnaseq python find_alu_dsrna_pairs.py --validate CTSB,ADAR,APOBEC3A
"""

import os
import sys
import argparse
import bisect
from collections import defaultdict
from itertools import combinations

# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------
GENCODE_GTF = "gencode.v44.gtf"
ALU_BED = "alu_loci.bed"
OUTPUT = "../features/alu/alu_dsrna_pairs.tsv"
MAX_PAIR_DISTANCE = 100000  # max distance within same intron (most introns < 100kb)


# ---------------------------------------------------------------------------
# Step 1: Extract introns and UTRs from GENCODE
# ---------------------------------------------------------------------------
def load_gene_regions(gencode_path):
    """Extract introns and UTRs from GENCODE.

    For each transcript:
      - Introns = gaps between exons
      - UTRs = annotated UTR features

    Returns: list of (chrom, start, end, gene_name, region_type)
    """
    print("Step 1: Loading GENCODE gene regions...")

    # First pass: collect exons per transcript
    transcripts = defaultdict(lambda: {"chrom": "", "strand": "", "exons": [], "gene_name": ""})
    utrs = []

    with open(gencode_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.strip().split("\t")
            if len(fields) < 9:
                continue

            chrom = fields[0]
            if "_" in chrom:
                continue

            feature_type = fields[2]
            start = int(fields[3])
            end = int(fields[4])
            strand = fields[6]

            # Parse attributes
            attrs = {}
            for attr in fields[8].split(";"):
                attr = attr.strip()
                if not attr:
                    continue
                parts = attr.split(" ", 1)
                if len(parts) == 2:
                    attrs[parts[0]] = parts[1].strip('"')

            tid = attrs.get("transcript_id", "")
            gene_name = attrs.get("gene_name", attrs.get("gene_id", ""))

            if feature_type == "exon" and tid:
                t = transcripts[tid]
                t["chrom"] = chrom
                t["strand"] = strand
                t["gene_name"] = gene_name
                t["exons"].append((start, end))

            elif feature_type in ("UTR", "three_prime_UTR", "five_prime_UTR"):
                utrs.append((chrom, start, end, gene_name, "UTR"))

    # Compute introns (gaps between exons)
    regions = []
    for tid, t in transcripts.items():
        if len(t["exons"]) < 2:
            continue
        exons = sorted(t["exons"])
        for i in range(len(exons) - 1):
            intron_start = exons[i][1]
            intron_end = exons[i + 1][0]
            if intron_end > intron_start + 100:  # skip tiny introns
                regions.append((t["chrom"], intron_start, intron_end, t["gene_name"], "intron"))

    # Add UTRs
    regions.extend(utrs)

    # Deduplicate overlapping regions (many transcripts share introns)
    regions.sort()

    print(f"  {len(transcripts)} transcripts")
    print(f"  {sum(1 for r in regions if r[4] == 'intron')} intron regions")
    print(f"  {sum(1 for r in regions if r[4] == 'UTR')} UTR regions")

    return regions


# ---------------------------------------------------------------------------
# Step 2: Load Alu loci
# ---------------------------------------------------------------------------
def load_alu_loci(bed_path):
    """Load Alu loci from BED. Returns dict by chrom for fast lookup."""
    print("Step 2: Loading Alu loci...")
    by_chrom = defaultdict(list)  # chrom → [(start, end, locus_id, strand, subfamily)]

    with open(bed_path) as f:
        for line in f:
            fields = line.strip().split("\t")
            chrom = fields[0]
            start = int(fields[1])
            end = int(fields[2])
            lid = fields[3]
            strand = fields[5]
            subfam = fields[6] if len(fields) > 6 else ""
            by_chrom[chrom].append((start, end, lid, strand, subfam))

    for chrom in by_chrom:
        by_chrom[chrom].sort()

    total = sum(len(v) for v in by_chrom.values())
    print(f"  {total} Alu loci on {len(by_chrom)} chromosomes")
    return by_chrom


# ---------------------------------------------------------------------------
# Step 3: Find Alu pairs within each intron/UTR
# ---------------------------------------------------------------------------
def find_pairs_in_regions(regions, alu_by_chrom):
    """For each intron/UTR, find all opposite-strand Alu pairs."""
    print("Step 3: Finding Alu pairs within introns/UTRs...")

    pairs = []  # (lid_a, lid_b, distance, gene_name, region_type)
    n_regions_with_pairs = 0
    n_regions_checked = 0

    # Group regions by chromosome for efficiency
    regions_by_chrom = defaultdict(list)
    for chrom, start, end, gene_name, rtype in regions:
        regions_by_chrom[chrom].append((start, end, gene_name, rtype))

    for chrom, chrom_regions in regions_by_chrom.items():
        alus = alu_by_chrom.get(chrom, [])
        if not alus:
            continue

        alu_starts = [a[0] for a in alus]

        for reg_start, reg_end, gene_name, rtype in chrom_regions:
            n_regions_checked += 1
            if n_regions_checked % 100000 == 0:
                print(f"  {n_regions_checked} regions checked, {len(pairs)} pairs found...")

            # Binary search for Alus overlapping this region
            lo = bisect.bisect_left(alu_starts, reg_start)
            # Back up a bit in case Alu starts before region but overlaps
            lo = max(0, lo - 1)

            # Collect Alus within this region
            region_alus_plus = []
            region_alus_minus = []

            for i in range(lo, len(alus)):
                a_start, a_end, a_lid, a_strand, a_subfam = alus[i]
                if a_start >= reg_end:
                    break
                # Alu must be mostly within the region
                if a_start >= reg_start and a_end <= reg_end:
                    if a_strand == "+":
                        region_alus_plus.append(alus[i])
                    else:
                        region_alus_minus.append(alus[i])

            # Find all opposite-strand pairs
            if not region_alus_plus or not region_alus_minus:
                continue

            n_regions_with_pairs += 1

            # For each + Alu, find nearest - Alu (and vice versa)
            # Also record ALL pairs within max distance for completeness
            for a_plus in region_alus_plus:
                for a_minus in region_alus_minus:
                    # Distance between elements
                    if a_plus[1] <= a_minus[0]:
                        dist = a_minus[0] - a_plus[1]
                    elif a_minus[1] <= a_plus[0]:
                        dist = a_plus[0] - a_minus[1]
                    else:
                        dist = 0  # overlapping

                    if dist <= MAX_PAIR_DISTANCE:
                        pairs.append((
                            a_plus[2],   # lid_a (+ strand)
                            a_minus[2],  # lid_b (- strand)
                            dist,
                            gene_name,
                            rtype,
                            a_plus[4],   # subfamily_a
                            a_minus[4],  # subfamily_b
                        ))

    print(f"  {n_regions_checked} regions checked")
    print(f"  {n_regions_with_pairs} regions with opposite-strand Alu pairs")
    print(f"  {len(pairs)} total Alu dsRNA pairs found")

    return pairs


# ---------------------------------------------------------------------------
# Step 4: Deduplicate and rank pairs
# ---------------------------------------------------------------------------
def deduplicate_pairs(pairs):
    """Each Alu might appear in multiple pairs (multiple introns from different
    transcripts, or multiple partners). Keep unique pairs, preferring closest."""
    print("Step 4: Deduplicating pairs...")

    # Unique by (lid_a, lid_b), keep closest distance
    best = {}
    for lid_a, lid_b, dist, gene, rtype, sf_a, sf_b in pairs:
        key = tuple(sorted([lid_a, lid_b]))
        if key not in best or dist < best[key][2]:
            best[key] = (lid_a, lid_b, dist, gene, rtype, sf_a, sf_b)

    unique_pairs = list(best.values())
    unique_pairs.sort(key=lambda x: x[2])  # sort by distance

    # Also build per-locus best partner lookup
    locus_best_partner = {}
    for lid_a, lid_b, dist, gene, rtype, sf_a, sf_b in unique_pairs:
        if lid_a not in locus_best_partner or dist < locus_best_partner[lid_a][1]:
            locus_best_partner[lid_a] = (lid_b, dist, gene, rtype)
        if lid_b not in locus_best_partner or dist < locus_best_partner[lid_b][1]:
            locus_best_partner[lid_b] = (lid_a, dist, gene, rtype)

    print(f"  {len(unique_pairs)} unique pairs")
    print(f"  {len(locus_best_partner)} Alu loci with at least one partner")

    # Distance distribution
    dists = [p[2] for p in unique_pairs]
    import numpy as np
    print(f"  Distance: median={np.median(dists):.0f}bp, "
          f"mean={np.mean(dists):.0f}bp, "
          f"max={np.max(dists):.0f}bp")
    print(f"  <1kb: {sum(1 for d in dists if d < 1000)}, "
          f"1-5kb: {sum(1 for d in dists if 1000 <= d < 5000)}, "
          f"5-20kb: {sum(1 for d in dists if 5000 <= d < 20000)}, "
          f">20kb: {sum(1 for d in dists if d >= 20000)}")

    return unique_pairs, locus_best_partner


# ---------------------------------------------------------------------------
# Step 5: Save
# ---------------------------------------------------------------------------
def save_pairs(pairs, locus_best_partner, output_path):
    """Save pairs TSV and per-locus partner lookup."""
    print(f"Step 5: Saving to {output_path}...")

    os.makedirs(os.path.dirname(output_path), exist_ok=True)

    with open(output_path, "w") as f:
        f.write("lid_a\tlid_b\tdistance\tgene\tregion_type\tsubfamily_a\tsubfamily_b\n")
        for lid_a, lid_b, dist, gene, rtype, sf_a, sf_b in pairs:
            f.write(f"{lid_a}\t{lid_b}\t{dist}\t{gene}\t{rtype}\t{sf_a}\t{sf_b}\n")

    print(f"  Saved {len(pairs)} pairs")

    # Also save per-locus partner lookup as pickle
    import pickle
    partner_path = output_path.replace(".tsv", "_partners.pkl")
    with open(partner_path, "wb") as f:
        pickle.dump(locus_best_partner, f)
    print(f"  Saved {len(locus_best_partner)} locus→partner mappings to {partner_path}")


# ---------------------------------------------------------------------------
# Step 6: Validate against REDIportal (optional)
# ---------------------------------------------------------------------------
def validate_genes(pairs, gene_names):
    """Print pairs for specific genes so user can compare with REDIportal."""
    print(f"\n=== Validation: pairs for {gene_names} ===")
    for gene in gene_names:
        gene_pairs = [p for p in pairs if p[3] == gene]
        print(f"\n{gene}: {len(gene_pairs)} pairs")
        for lid_a, lid_b, dist, g, rtype, sf_a, sf_b in gene_pairs[:10]:
            # Extract coordinates from locus IDs (format: AluSp_chr1_26791)
            parts_a = lid_a.rsplit("_", 1)
            parts_b = lid_b.rsplit("_", 1)
            print(f"  {sf_a} ({lid_a}) ↔ {sf_b} ({lid_b})  dist={dist}bp  {rtype}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description="Find Alu dsRNA pairs within introns/UTRs")
    parser.add_argument("--validate", type=str, default=None,
                       help="Comma-separated gene names to validate against REDIportal")
    parser.add_argument("--gencode", type=str, default=GENCODE_GTF)
    parser.add_argument("--alu-bed", type=str, default=ALU_BED)
    parser.add_argument("--output", type=str, default=OUTPUT)
    args = parser.parse_args()

    # Step 1: Load gene regions
    regions = load_gene_regions(args.gencode)

    # Step 2: Load Alu loci
    alu_by_chrom = load_alu_loci(args.alu_bed)

    # Step 3: Find pairs
    pairs = find_pairs_in_regions(regions, alu_by_chrom)

    # Step 4: Deduplicate
    unique_pairs, locus_best_partner = deduplicate_pairs(pairs)

    # Step 5: Save
    save_pairs(unique_pairs, locus_best_partner, args.output)

    # Step 6: Validate (optional)
    if args.validate:
        gene_names = [g.strip() for g in args.validate.split(",")]
        validate_genes(unique_pairs, gene_names)

    print("\nDone!")
    print(f"Next: run precompute_alu_folds.py with these pairs instead of geometric pairs")


if __name__ == "__main__":
    main()
