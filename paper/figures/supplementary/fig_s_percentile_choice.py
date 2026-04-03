#!/usr/bin/env python3
"""
Supplementary Figure: Justification for p75 as truth reference
Shows median length ratio (called/truth) at different percentiles of long-read endpoints.
p75 gives ratio closest to 1.0, meaning detector boundaries align with where 75% of reads terminate.
"""

import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(__file__)))

import pandas as pd
import gzip
import numpy as np
import matplotlib.pyplot as plt
from style import setup_style, DOGCATCHER2_COLOR, DETECTOR_COLORS, ARTDECO_COLOR, panel_label

setup_style()
FIGDIR = os.path.dirname(__file__)

# Load truth and detector results for all 3 cell lines
percentiles = [25, 50, 75, 90, 100]
method_ratios = {
    'Bayesian CP': {p: [] for p in percentiles},
    'Segmented': {p: [] for p in percentiles},
    'ARTDeco': {p: [] for p in percentiles},
}

for cell in ['H146', 'H1975', 'H526']:
    truth_path = os.path.expanduser(
        f'~/data/longbench_results/dogcatcher/longread_truth/{cell}_pacbio/{cell}_pacbio_truth_all.tsv.gz')
    with gzip.open(truth_path, 'rt') as f:
        truth = pd.read_csv(f, sep='\t')
    dogs = truth[(truth['max_extension'] >= 4000) & (truth['n_reads_readthrough'] >= 2)]

    # Load detectors
    for det_name, det_key in [('Bayesian CP', 'bayesian_changepoint'), ('Segmented', 'segmented')]:
        path = os.path.expanduser(
            f'~/data/longbench_results/dogcatcher_v3/bulk/{cell}_{det_key}/{cell}_{det_key}_results.csv')
        if not os.path.exists(path):
            continue
        df = pd.read_csv(path, sep='\t')
        det_dogs = df[(df['type'] == 'DOG') & (df['length'] >= 4000)]
        det_len = dict(zip(det_dogs['gene_id'], det_dogs['length']))

        for _, row in dogs.iterrows():
            gid = row['gene_id']
            if gid not in det_len:
                continue
            exts = [int(x) for x in str(row['extensions_all']).split(',')]
            for p in percentiles:
                ref = max(exts) if p == 100 else np.percentile(exts, p)
                if ref > 0:
                    method_ratios[det_name][p].append(det_len[gid] / ref)

    # ARTDeco
    art_path = os.path.expanduser(f'~/data/longbench_results/artdeco/{cell}/dogs/all_dogs.bed')
    if os.path.exists(art_path):
        art = pd.read_csv(art_path, sep='\t', header=None,
                          names=['chr', 'start', 'end', 'gene_id', 'score', 'strand'])
        art['length'] = art['end'] - art['start']
        art_4k = art[art['length'] >= 4000]
        art_len = dict(zip(art_4k['gene_id'], art_4k['length']))

        for _, row in dogs.iterrows():
            gid = row['gene_id']
            if gid not in art_len:
                continue
            exts = [int(x) for x in str(row['extensions_all']).split(',')]
            for p in percentiles:
                ref = max(exts) if p == 100 else np.percentile(exts, p)
                if ref > 0:
                    method_ratios['ARTDeco'][p].append(art_len[gid] / ref)

# Plot
fig, ax = plt.subplots(figsize=(8, 5))

colors = {
    'Bayesian CP': DOGCATCHER2_COLOR,
    'Segmented': DETECTOR_COLORS['Segmented'],
    'ARTDeco': ARTDECO_COLOR,
}
markers = {'Bayesian CP': 'o', 'Segmented': 's', 'ARTDeco': 'D'}
labels = {25: 'p25', 50: 'p50 (median)', 75: 'p75', 90: 'p90', 100: 'max'}

for method in ['Bayesian CP', 'Segmented', 'ARTDeco']:
    medians = [np.median(method_ratios[method][p]) for p in percentiles]
    ax.plot(range(len(percentiles)), medians, marker=markers[method],
            color=colors[method], linewidth=2, markersize=10, label=method)

ax.axhline(y=1.0, color='black', linestyle='--', linewidth=1, alpha=0.7, label='Perfect (1.0)')
ax.set_xticks(range(len(percentiles)))
ax.set_xticklabels([labels[p] for p in percentiles])
ax.set_xlabel('Long-read Endpoint Percentile Used as Truth')
ax.set_ylabel('Median Length Ratio (Called / Truth)')
ax.set_title('Choice of Truth Reference Percentile', fontsize=14, fontweight='bold')
ax.legend(fontsize=10)
ax.set_ylim(0, 3.5)

# Annotate p75
ax.annotate('p75: closest to 1.0', xy=(2, 1.17), xytext=(3, 2.0),
            fontsize=10, fontweight='bold',
            arrowprops=dict(arrowstyle='->', color='black'),
            bbox=dict(boxstyle='round,pad=0.3', facecolor='lightyellow'))

outpath = os.path.join(FIGDIR, 'fig_s_percentile_choice.png')
plt.tight_layout()
plt.savefig(outpath, bbox_inches='tight', facecolor='white')
print(f"Saved: {outpath}")
plt.close()
