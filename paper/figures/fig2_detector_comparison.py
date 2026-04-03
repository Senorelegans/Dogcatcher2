#!/usr/bin/env python3
"""
Figure 2: Dogcatcher2 statistical detectors outperform existing methods
Uses LongBench v3 benchmark data (min_exon_cov=3, polyA filtered)
Panel C uses intersection of TPs for fair boundary comparison.
"""

import sys, os
sys.path.insert(0, os.path.dirname(__file__))

import pandas as pd
import numpy as np
import gzip
import seaborn as sns
import matplotlib.pyplot as plt
from style import setup_style, METHOD_COLORS, METHOD_ORDER, get_palette, panel_label, DOGCATCHER2_COLOR

setup_style()
FIGDIR = os.path.dirname(__file__)

# Load averaged benchmark for panels A and B
data = pd.read_csv(os.path.expanduser('~/data/longbench_results/benchmark_averaged.tsv'), sep='\t')
pb = data[data['truth'] == 'pacbio'].copy()

name_map = {
    'bulk_segmented': 'Segmented',
    'bulk_bayesian_changepoint': 'Bayesian CP',
    'bulk_changepoint': 'PELT',
    'bulk_hmm': 'HMM',
    'bulk_sliding_window': 'Sliding Window',
    'ARTDeco_bulk': 'ARTDeco',
}
pb['Method'] = pb['method'].map(name_map)
bulk = pb[pb['Method'].isin(METHOD_ORDER)].copy()
method_order = bulk.sort_values('F1', ascending=False)['Method'].tolist()

# ── Compute intersection-based length ratios for Panel C ──
def load_dogs(path):
    df = pd.read_csv(path, sep='\t')
    return df[(df['type'] == 'DOG') & (df['length'] >= 4000)]

det_keys = {
    'Segmented': 'segmented',
    'Bayesian CP': 'bayesian_changepoint',
    'PELT': 'changepoint',
    'HMM': 'hmm',
    'Sliding Window': 'sliding_window',
}

intersection_ratios = {det: [] for det in METHOD_ORDER}

for cell in ['H146', 'H1975', 'H526']:
    # Load truth
    truth_path = os.path.expanduser(
        f'~/data/longbench_results/dogcatcher/longread_truth/{cell}_pacbio/{cell}_pacbio_truth_all.tsv.gz')
    with gzip.open(truth_path, 'rt') as f:
        truth = pd.read_csv(f, sep='\t')
    truth = truth[(truth['max_extension'] >= 4000) & (truth['n_reads_readthrough'] >= 2)]
    truth_ids = set(truth['gene_id'])

    def get_p75(gene_id):
        row = truth[truth['gene_id'] == gene_id]
        if len(row) == 0: return None
        exts = [int(x) for x in str(row.iloc[0]['extensions_all']).split(',')]
        return np.percentile(exts, 75)

    # Load all detectors
    det_tps = {}
    det_lengths = {}
    for det_name, det_key in det_keys.items():
        path = os.path.expanduser(
            f'~/data/longbench_results/dogcatcher_v3/bulk/{cell}_{det_key}/{cell}_{det_key}_results.csv')
        if os.path.exists(path):
            dogs = load_dogs(path)
            det_tps[det_name] = set(dogs['gene_id']) & truth_ids
            det_lengths[det_name] = dict(zip(dogs['gene_id'], dogs['length']))

    # ARTDeco
    art_path = os.path.expanduser(f'~/data/longbench_results/artdeco/{cell}/dogs/all_dogs.bed')
    if os.path.exists(art_path):
        art = pd.read_csv(art_path, sep='\t', header=None,
                          names=['chr', 'start', 'end', 'gene_id', 'score', 'strand'])
        art['length'] = art['end'] - art['start']
        art = art[art['length'] >= 4000]
        det_tps['ARTDeco'] = set(art['gene_id']) & truth_ids
        det_lengths['ARTDeco'] = dict(zip(art['gene_id'], art['length']))

    # Intersection: genes found by Segmented, Bayesian CP, and ARTDeco
    key_methods = ['Segmented', 'Bayesian CP', 'ARTDeco']
    if all(m in det_tps for m in key_methods):
        common = set.intersection(*(det_tps[m] for m in key_methods))
        for det_name in METHOD_ORDER:
            for gid in common:
                p75 = get_p75(gid)
                if p75 and p75 > 0 and gid in det_lengths.get(det_name, {}):
                    intersection_ratios[det_name].append(det_lengths[det_name][gid] / p75)

# Build dataframe for panel C
ratio_rows = []
for det in method_order:
    r = intersection_ratios[det]
    if r:
        ratio_rows.append({'Method': det, 'ratio_p75': np.median(r), 'n': len(r)})
    else:
        ratio_rows.append({'Method': det, 'ratio_p75': 0, 'n': 0})
ratio_df = pd.DataFrame(ratio_rows)

n_common = ratio_df['n'].iloc[0] if len(ratio_df) > 0 else 0
print(f"Intersection TPs: {n_common} genes")
print(ratio_df[['Method', 'ratio_p75']].to_string(index=False))

# ── Compute normalization ablation F1 for Panel C ──
NONORM_DIR = os.path.join(FIGDIR, 'data', 'no_norm')
norm_ablation_keys = {
    'Bayesian CP': 'bayesian_changepoint',
    'Segmented': 'segmented',
}

def compute_f1(called_ids, truth_ids):
    tp = len(called_ids & truth_ids)
    fp = len(called_ids - truth_ids)
    fn = len(truth_ids - called_ids)
    prec = tp / (tp + fp) if (tp + fp) > 0 else 0
    rec = tp / (tp + fn) if (tp + fn) > 0 else 0
    return 2 * prec * rec / (prec + rec) if (prec + rec) > 0 else 0

norm_f1_rows = []
for det_name, det_key in norm_ablation_keys.items():
    f1_with, f1_without = [], []
    for cell in ['H146', 'H1975', 'H526']:
        # Load truth (same filtering as above)
        truth_path = os.path.expanduser(
            f'~/data/longbench_results/dogcatcher/longread_truth/{cell}_pacbio/{cell}_pacbio_truth_all.tsv.gz')
        with gzip.open(truth_path, 'rt') as f:
            tr = pd.read_csv(f, sep='\t')
        tr = tr[(tr['max_extension'] >= 4000) & (tr['n_reads_readthrough'] >= 2)]
        tr_ids = set(tr['gene_id'])

        # With normalization
        with_path = os.path.expanduser(
            f'~/data/longbench_results/dogcatcher_v3/bulk/{cell}_{det_key}/{cell}_{det_key}_results.csv')
        if os.path.exists(with_path):
            dogs_w = load_dogs(with_path)
            f1_with.append(compute_f1(set(dogs_w['gene_id']), tr_ids))

        # Without normalization
        nonorm_path = os.path.join(NONORM_DIR, f'{cell}_{det_key}_nonorm.tsv')
        if os.path.exists(nonorm_path):
            dogs_nn = load_dogs(nonorm_path)
            f1_without.append(compute_f1(set(dogs_nn['gene_id']), tr_ids))

    if f1_with and f1_without:
        norm_f1_rows.append({'Method': det_name, 'Normalization': 'With Normalization',
                             'F1': np.mean(f1_with)})
        norm_f1_rows.append({'Method': det_name, 'Normalization': 'Without Normalization',
                             'F1': np.mean(f1_without)})

norm_f1_df = pd.DataFrame(norm_f1_rows)
print("\n── Normalization Ablation F1 ──")
print(norm_f1_df.to_string(index=False))

# Lighter/muted version of DOGCATCHER2_COLOR for "without norm"
_dc2 = DOGCATCHER2_COLOR
NONORM_COLOR = tuple(min(1.0, c * 0.6 + 0.4) for c in _dc2)  # wash toward white
norm_palette = {'With Normalization': DOGCATCHER2_COLOR, 'Without Normalization': NONORM_COLOR}

# ── Plot ──
fig, axes = plt.subplots(1, 2, figsize=(12, 5))

# Panel A: Detection F1
ax = axes[0]
sns.barplot(data=bulk, x='Method', y='F1', hue='Method', order=method_order,
            palette=METHOD_COLORS, ax=ax, edgecolor='black', linewidth=0.8, legend=False)
panel_label(ax, 'A')
ax.set_title('Detection F1', fontsize=13)
ax.set_ylabel('F1 Score')
ax.set_xlabel('')
ax.tick_params(axis='x', rotation=35)
for label in ax.get_xticklabels():
    label.set_ha('right')
ax.set_ylim(0, 0.42)
for i, m in enumerate(method_order):
    val = bulk[bulk['Method'] == m]['F1'].values[0]
    ax.text(i, val + 0.008, f'{val:.3f}', ha='center', va='bottom', fontsize=9, fontweight='bold')

# Panel B: Length ratio on INTERSECTION of TPs (fair comparison)
ax = axes[1]
sns.barplot(data=ratio_df, x='Method', y='ratio_p75', hue='Method', order=method_order,
            palette=METHOD_COLORS, ax=ax, edgecolor='black', linewidth=0.8, legend=False)
ax.axhline(y=1.0, color='black', linestyle='--', linewidth=1, alpha=0.7, label='Perfect (1.0)')
panel_label(ax, 'B')
ax.set_title(f'Length Ratio — Common TPs (n={n_common})', fontsize=13)
ax.set_ylabel('Called / Truth (p75)')
ax.set_xlabel('')
ax.tick_params(axis='x', rotation=35)
for label in ax.get_xticklabels():
    label.set_ha('right')
ax.set_ylim(0, 2.0)
ax.legend(fontsize=9, loc='upper right')
for i, m in enumerate(method_order):
    val = ratio_df[ratio_df['Method'] == m]['ratio_p75'].values[0]
    ax.text(i, val + 0.03, f'{val:.2f}', ha='center', va='bottom', fontsize=9, fontweight='bold')

plt.suptitle('Dogcatcher2 vs ARTDeco — LongBench Bulk (PacBio Kinnex Truth, polyA Filtered)',
             fontsize=14, fontweight='bold', y=1.02)
plt.tight_layout()

outpath = os.path.join(FIGDIR, 'fig2_detector_comparison.png')
plt.savefig(outpath, bbox_inches='tight', facecolor='white')
print(f"Saved: {outpath}")
plt.close()
