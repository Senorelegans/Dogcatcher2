#!/usr/bin/env python3
"""
Figure 3: Synthetic expression sweep
A) Detection F1 vs simulated expression (line plot)
B) Boundary F1 vs simulated expression (line plot)
Same 100 DoG genes + 100 negatives at 7 expression levels.

TODO: Update text numbers once finalized
"""

import sys, os
sys.path.insert(0, os.path.dirname(__file__))

import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from style import setup_style, DETECTOR_COLORS, ARTDECO_COLOR, DOGCATCHER2_COLOR, panel_label

setup_style()
FIGDIR = os.path.dirname(__file__)
DATADIR = os.path.join(FIGDIR, 'data', 'expr_sweep')

# Load truth
truth = pd.read_csv(os.path.join(DATADIR, 'truth.tsv'), sep='\t')
dog_truth = truth[truth['is_dog'] == True]
neg_truth = truth[truth['is_dog'] == False]
dog_genes = set(dog_truth['gene_name'])
neg_genes = set(neg_truth['gene_name'])
truth_len = dict(zip(dog_truth['gene_name'], dog_truth['dog_length'].astype(int)))
id_to_name = dict(zip(truth['gene_id'], truth['gene_name']))

expr_levels = [10, 25, 50, 100, 250, 500, 1000]

def load_dc_dogs(path):
    df = pd.read_csv(path, sep='\t')
    dogs = df[(df['type'] == 'DOG') & (df['length'] >= 4000)]
    return set(dogs['gene_name']), dict(zip(dogs['gene_name'], dogs['length']))

def load_art_dogs(path):
    df = pd.read_csv(path, sep='\t', header=None,
                     names=['chr', 'start', 'end', 'gene_id', 'score', 'strand'])
    df['length'] = df['end'] - df['start']
    df['gene_name'] = df['gene_id'].map(id_to_name)
    dogs = df[df['length'] >= 4000]
    return set(dogs['gene_name'].dropna()), dict(zip(dogs['gene_name'].dropna(), dogs['length']))

rows = []
for expr in expr_levels:
    for det_label, det_key in [('Dogcatcher2 (Bayesian CP)', 'bayesian_changepoint'),
                                ('Dogcatcher2 (Segmented)', 'segmented')]:
        path = os.path.join(DATADIR, f'expr_{expr}x_{det_key}.tsv')
        if not os.path.exists(path):
            continue
        called, called_len = load_dc_dogs(path)
        tp_genes = called & dog_genes
        fp = len(called & neg_genes)
        fn = len(dog_genes - called)
        tp = len(tp_genes)
        prec = tp / (tp + fp) if (tp + fp) > 0 else 0
        rec = tp / (tp + fn) if (tp + fn) > 0 else 0
        f1 = 2 * prec * rec / (prec + rec) if (prec + rec) > 0 else 0

        # Boundary F1
        bweights = []
        for g in tp_genes:
            tl = truth_len.get(g, 0)
            if tl > 0 and g in called_len:
                ratio = called_len[g] / tl
                bweights.append(max(0, 1 - abs(np.log2(max(ratio, 0.01)))))
        avg_bw = np.mean(bweights) if bweights else 0
        bf1 = f1 * avg_bw

        rows.append({'Expression': expr, 'Method': det_label, 'F1': f1, 'Boundary F1': bf1,
                     'Precision': prec, 'Recall': rec})

    # ARTDeco
    art_path = os.path.join(DATADIR, f'artdeco_{expr}x.bed')
    if os.path.exists(art_path):
        called, called_len = load_art_dogs(art_path)
        tp_genes = called & dog_genes
        fp = len(called & neg_genes)
        fn = len(dog_genes - called)
        tp = len(tp_genes)
        prec = tp / (tp + fp) if (tp + fp) > 0 else 0
        rec = tp / (tp + fn) if (tp + fn) > 0 else 0
        f1 = 2 * prec * rec / (prec + rec) if (prec + rec) > 0 else 0

        bweights = []
        for g in tp_genes:
            tl = truth_len.get(g, 0)
            if tl > 0 and g in called_len:
                ratio = called_len[g] / tl
                bweights.append(max(0, 1 - abs(np.log2(max(ratio, 0.01)))))
        avg_bw = np.mean(bweights) if bweights else 0
        bf1 = f1 * avg_bw

        rows.append({'Expression': expr, 'Method': 'ARTDeco', 'F1': f1, 'Boundary F1': bf1,
                     'Precision': prec, 'Recall': rec})

bench = pd.DataFrame(rows)
print(bench[['Expression', 'Method', 'F1', 'Boundary F1']].to_string(index=False))

# Plot
fig, axes = plt.subplots(1, 2, figsize=(12, 5))

colors = {
    'Dogcatcher2 (Bayesian CP)': DOGCATCHER2_COLOR,
    'Dogcatcher2 (Segmented)': DETECTOR_COLORS['Segmented'],
    'ARTDeco': ARTDECO_COLOR,
}
markers = {
    'Dogcatcher2 (Bayesian CP)': 'o',
    'Dogcatcher2 (Segmented)': 's',
    'ARTDeco': 'D',
}

method_order = ['Dogcatcher2 (Bayesian CP)', 'Dogcatcher2 (Segmented)', 'ARTDeco']

# Panel A: Detection F1
ax = axes[0]
for method in method_order:
    d = bench[bench['Method'] == method].sort_values('Expression')
    ax.plot(d['Expression'], d['F1'], marker=markers[method], color=colors[method],
            linewidth=2, markersize=8, label=method)
ax.set_xscale('log')
ax.set_xticks(expr_levels)
ax.set_xticklabels([str(x) for x in expr_levels])
panel_label(ax, 'A')
ax.set_title('Detection F1', fontsize=13)
ax.set_xlabel('Simulated Expression (x)')
ax.set_ylabel('F1 Score')
ax.set_ylim(-0.02, 0.95)
ax.legend(fontsize=9)

# Panel B: Boundary F1
ax = axes[1]
for method in method_order:
    d = bench[bench['Method'] == method].sort_values('Expression')
    ax.plot(d['Expression'], d['Boundary F1'], marker=markers[method], color=colors[method],
            linewidth=2, markersize=8, label=method)
ax.set_xscale('log')
ax.set_xticks(expr_levels)
ax.set_xticklabels([str(x) for x in expr_levels])
panel_label(ax, 'B')
ax.set_title('Boundary F1', fontsize=13)
ax.set_xlabel('Simulated Expression (x)')
ax.set_ylabel('Boundary F1 Score')
ax.set_ylim(-0.01, 0.35)
ax.legend(fontsize=9)

plt.suptitle('Synthetic Expression Sweep with Decay Model — Polyester (100 DoG genes, 100 negatives)',
             fontsize=14, fontweight='bold', y=1.01)
plt.tight_layout()

outpath = os.path.join(FIGDIR, 'fig3_synthetic_benchmark.png')
plt.savefig(outpath, bbox_inches='tight', facecolor='white')
print(f"\nSaved: {outpath}")
plt.close()
