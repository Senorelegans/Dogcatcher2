#!/usr/bin/env python3
"""
Figure 4: Sequencing depth sensitivity — 3 cell line average with error bars
Dogcatcher2 (Bayesian CP, Segmented) vs ARTDeco
Panels: A) Detection F1, B) Boundary F1, C) Precision, D) Recall

Usage:
  python fig4_depth_sweep.py              # Main figure (no ablation lines)
  python fig4_depth_sweep.py --no-norm    # Supplementary version with no-norm ablation
"""

import sys, os
import argparse
sys.path.insert(0, os.path.dirname(__file__))

_parser = argparse.ArgumentParser()
_parser.add_argument('--no-norm', action='store_true',
                     help='Include no-norm ablation lines (supplementary version)')
_args = _parser.parse_args()
SHOW_NONORM = _args.no_norm

import pandas as pd
import numpy as np
import gzip
import seaborn as sns
import matplotlib.pyplot as plt
from style import setup_style, DOGCATCHER2_COLOR, ARTDECO_COLOR, panel_label

setup_style()
FIGDIR = os.path.dirname(__file__)
DATADIR = os.path.join(FIGDIR, 'data')

# Depth config — approximate reads per cell line
depth_config = {
    'pct01': {'pct': 1},
    'pct05': {'pct': 5},
    'pct10': {'pct': 10},
    'pct25': {'pct': 25},
    'pct50': {'pct': 50},
    'pct75': {'pct': 75},
    'full':  {'pct': 100},
}

# Approx total reads per cell line (from STAR logs)
cell_reads = {'H1975': 50, 'H146': 55, 'H526': 40}  # millions

def load_truth(cell):
    path = os.path.expanduser(
        f'~/data/longbench_results/dogcatcher/longread_truth/{cell}_pacbio/{cell}_pacbio_truth_all.tsv.gz')
    with gzip.open(path, 'rt') as f:
        t = pd.read_csv(f, sep='\t')
    dogs = t[(t['max_extension'] >= 4000) & (t['n_reads_readthrough'] >= 2)]
    truth_ids = set(dogs['gene_id'])
    p75 = {}
    for _, row in dogs.iterrows():
        exts = [int(x) for x in str(row['extensions_all']).split(',')]
        p75[row['gene_id']] = np.percentile(exts, 75)
    return truth_ids, p75

def load_dc_dogs(path):
    df = pd.read_csv(path, sep='\t')
    dogs = df[(df['type'] == 'DOG') & (df['length'] >= 4000)]
    return set(dogs['gene_id']), dict(zip(dogs['gene_id'], dogs['length']))

def load_art_dogs(path):
    df = pd.read_csv(path, sep='\t', header=None,
                     names=['chr', 'start', 'end', 'gene_id', 'score', 'strand'])
    df['length'] = df['end'] - df['start']
    dogs = df[df['length'] >= 4000]
    return set(dogs['gene_id']), dict(zip(dogs['gene_id'], dogs['length']))

def compute_metrics(called_ids, called_lengths, truth_ids, truth_p75):
    tp_ids = called_ids & truth_ids
    fp = len(called_ids - truth_ids)
    fn = len(truth_ids - called_ids)
    tp = len(tp_ids)
    prec = tp / (tp + fp) if (tp + fp) > 0 else 0
    rec = tp / (tp + fn) if (tp + fn) > 0 else 0
    f1 = 2 * prec * rec / (prec + rec) if (prec + rec) > 0 else 0
    bweights = []
    for gid in tp_ids:
        if gid in truth_p75 and gid in called_lengths:
            ratio = called_lengths[gid] / truth_p75[gid]
            bweights.append(max(0, 1 - abs(np.log2(max(ratio, 0.01)))))
    avg_bw = np.mean(bweights) if bweights else 0
    bf1 = f1 * avg_bw
    return {'Precision': prec, 'Recall': rec, 'F1': f1, 'Boundary F1': bf1}

rows = []
for cell in ['H1975', 'H146', 'H526']:
    truth_ids, truth_p75 = load_truth(cell)
    total_reads = cell_reads[cell]

    for depth_key, info in depth_config.items():
        pct = info['pct']
        reads_m = total_reads * pct / 100

        # Dogcatcher2 (Bayesian CP)
        if cell == 'H1975':
            dc_path = os.path.join(DATADIR, 'depth_sweep', f'{depth_key}_bayesian_changepoint.tsv')
        else:
            if depth_key == 'full':
                dc_path = os.path.expanduser(
                    f'~/data/longbench_results/dogcatcher_v3/bulk/{cell}_bayesian_changepoint/{cell}_bayesian_changepoint_results.csv')
            else:
                dc_path = os.path.join(DATADIR, 'depth_sweep_all', f'{cell}_{depth_key.replace("pct0","pct").replace("pct","pct")}_bayesian_changepoint.tsv')
                # Fix naming: pct01->pct1, pct05->pct5, etc
                if not os.path.exists(dc_path):
                    pct_str = str(pct)
                    dc_path = os.path.join(DATADIR, 'depth_sweep_all', f'{cell}_pct{pct_str}_bayesian_changepoint.tsv')

        if os.path.exists(dc_path):
            ids, lens = load_dc_dogs(dc_path)
            m = compute_metrics(ids, lens, truth_ids, truth_p75)
            rows.append({'Cell Line': cell, 'Depth (%)': pct, 'Reads (M)': reads_m,
                         'Method': 'Dogcatcher2 (Bayesian CP)', **m})

        # Dogcatcher2 (Segmented)
        if cell == 'H1975':
            seg_path = os.path.join(DATADIR, 'depth_sweep', f'{depth_key}_segmented.tsv')
        else:
            if depth_key == 'full':
                seg_path = os.path.expanduser(
                    f'~/data/longbench_results/dogcatcher_v3/bulk/{cell}_segmented/{cell}_segmented_results.csv')
            else:
                pct_str = str(pct)
                seg_path = os.path.join(DATADIR, 'depth_sweep_all', f'{cell}_pct{pct_str}_segmented.tsv')

        if os.path.exists(seg_path):
            ids, lens = load_dc_dogs(seg_path)
            m = compute_metrics(ids, lens, truth_ids, truth_p75)
            rows.append({'Cell Line': cell, 'Depth (%)': pct, 'Reads (M)': reads_m,
                         'Method': 'Dogcatcher2 (Segmented)', **m})

        # ARTDeco
        if cell == 'H1975':
            art_path = os.path.join(DATADIR, 'depth_sweep', f'artdeco_{depth_key}.bed')
            if depth_key == 'full':
                art_path = os.path.expanduser(f'~/data/longbench_results/artdeco/{cell}/dogs/all_dogs.bed')
        else:
            if depth_key == 'full':
                art_path = os.path.expanduser(f'~/data/longbench_results/artdeco/{cell}/dogs/all_dogs.bed')
            else:
                pct_str = str(pct)
                art_path = os.path.join(DATADIR, 'depth_sweep_all', f'artdeco_{cell}_pct{pct_str}.bed')

        if os.path.exists(art_path):
            ids, lens = load_art_dogs(art_path)
            m = compute_metrics(ids, lens, truth_ids, truth_p75)
            rows.append({'Cell Line': cell, 'Depth (%)': pct, 'Reads (M)': reads_m,
                         'Method': 'ARTDeco', **m})

# ── No-norm ablation (H1975 only, supplementary — use --no-norm flag) ──
if SHOW_NONORM:
    NONORM_DIR = os.path.join(DATADIR, 'depth_sweep_nonorm')
    truth_ids_h1975, truth_p75_h1975 = load_truth('H1975')
    for depth_key, info in depth_config.items():
        pct = info['pct']
        reads_m = cell_reads['H1975'] * pct / 100

        # BC no-norm
        nn_path = os.path.join(NONORM_DIR, f'{depth_key}_bc_nonorm.tsv')
        if os.path.exists(nn_path):
            ids, lens = load_dc_dogs(nn_path)
            m = compute_metrics(ids, lens, truth_ids_h1975, truth_p75_h1975)
            rows.append({'Cell Line': 'H1975', 'Depth (%)': pct, 'Reads (M)': reads_m,
                         'Method': 'Dogcatcher2 (Bayesian CP no norm)', **m})

        # Seg no-norm
        sn_path = os.path.join(NONORM_DIR, f'{depth_key}_seg_nonorm.tsv')
        if os.path.exists(sn_path):
            ids, lens = load_dc_dogs(sn_path)
            m = compute_metrics(ids, lens, truth_ids_h1975, truth_p75_h1975)
            rows.append({'Cell Line': 'H1975', 'Depth (%)': pct, 'Reads (M)': reads_m,
                         'Method': 'Dogcatcher2 (Segmented no norm)', **m})

bench = pd.DataFrame(rows)

# Average across cell lines
avg = bench.groupby(['Depth (%)', 'Method']).agg(
    F1_mean=('F1', 'mean'), F1_sem=('F1', 'sem'),
    BF1_mean=('Boundary F1', 'mean'), BF1_sem=('Boundary F1', 'sem'),
    Prec_mean=('Precision', 'mean'), Prec_sem=('Precision', 'sem'),
    Rec_mean=('Recall', 'mean'), Rec_sem=('Recall', 'sem'),
    Reads=('Reads (M)', 'mean'),
).reset_index()

print(avg[['Depth (%)', 'Method', 'F1_mean', 'F1_sem', 'BF1_mean', 'Reads']].to_string(index=False))

# Plot
fig, axes = plt.subplots(2, 2, figsize=(12, 10))

from style import DETECTOR_COLORS
_dc2 = DOGCATCHER2_COLOR
_seg = DETECTOR_COLORS['Segmented']
NONORM_BC_COLOR = tuple(min(1.0, c * 0.5 + 0.5) for c in _dc2)
NONORM_SEG_COLOR = tuple(min(1.0, c * 0.5 + 0.5) for c in _seg)

colors = {
    'Dogcatcher2 (Bayesian CP)': DOGCATCHER2_COLOR,
    'Dogcatcher2 (Segmented)': _seg,
    'ARTDeco': ARTDECO_COLOR,
}
markers = {
    'Dogcatcher2 (Bayesian CP)': 'o',
    'Dogcatcher2 (Segmented)': 's',
    'ARTDeco': 'D',
}
methods = ['Dogcatcher2 (Bayesian CP)', 'Dogcatcher2 (Segmented)', 'ARTDeco']

if SHOW_NONORM:
    colors['Dogcatcher2 (Bayesian CP no norm)'] = NONORM_BC_COLOR
    colors['Dogcatcher2 (Segmented no norm)'] = NONORM_SEG_COLOR
    markers['Dogcatcher2 (Bayesian CP no norm)'] = '^'
    markers['Dogcatcher2 (Segmented no norm)'] = 'v'
    methods = ['Dogcatcher2 (Bayesian CP)', 'Dogcatcher2 (Segmented)',
               'Dogcatcher2 (Bayesian CP no norm)', 'Dogcatcher2 (Segmented no norm)',
               'ARTDeco']

panels = [
    (axes[0, 0], 'F1_mean', 'F1_sem', 'Detection F1 vs Depth', 'A', (-0.02, 0.55)),
    (axes[0, 1], 'BF1_mean', 'BF1_sem', 'Boundary F1 vs Depth', 'B', (-0.01, 0.12)),
    (axes[1, 0], 'Prec_mean', 'Prec_sem', 'Precision vs Depth', 'C', (-0.02, 0.75)),
    (axes[1, 1], 'Rec_mean', 'Rec_sem', 'Recall vs Depth', 'D', (-0.02, 0.50)),
]

for ax, mean_col, sem_col, title, letter, ylim in panels:
    for method in methods:
        d = avg[avg['Method'] == method].sort_values('Depth (%)')
        if len(d) == 0:
            continue
        ax.errorbar(d['Depth (%)'], d[mean_col], yerr=d[sem_col],
                    marker=markers[method], color=colors[method],
                    linewidth=2, markersize=8, capsize=4, label=method)
    ax.set_xlabel('Sequencing Depth (%)')
    ax.set_ylabel(mean_col.replace('_mean', '').replace('_', ' '))
    panel_label(ax, letter)
    ax.set_title(title, fontsize=13)
    ax.legend(fontsize=9)
    ax.set_xlim(-2, 105)
    ax.set_ylim(ylim)

title = 'Sequencing Depth Sensitivity — 3 Cell Lines Mean ± SEM (PacBio Kinnex Truth)'
if SHOW_NONORM:
    title += '\n(with normalization ablation)'
plt.suptitle(title, fontsize=13, fontweight='bold', y=1.01)
plt.tight_layout()

if SHOW_NONORM:
    outpath = os.path.join(FIGDIR, 'supplementary', 'sfig_depth_sweep_nonorm_ablation.png')
else:
    outpath = os.path.join(FIGDIR, 'fig4_depth_sweep.png')
plt.savefig(outpath, bbox_inches='tight', facecolor='white')
print(f"\nSaved: {outpath}")
plt.close()
