#!/usr/bin/env python3
"""
Figure 5: scRNA/snRNA pseudobulk DoG detection
A) Detection F1 by data type — Dogcatcher2 (Bayesian CP) vs ARTDeco
B) Boundary F1 by data type
C) scRNA F1 per cell line
D) snRNA F1 per cell line
"""

import sys, os
sys.path.insert(0, os.path.dirname(__file__))

import pandas as pd
import gzip
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from style import setup_style, DOGCATCHER2_COLOR, ARTDECO_COLOR, panel_label

setup_style()
FIGDIR = os.path.dirname(__file__)
DATADIR = os.path.join(FIGDIR, 'data')

cell_counts = {
    ('scRNA', 'H146'): 521, ('scRNA', 'H1975'): 704, ('scRNA', 'H526'): 463,
    ('snRNA', 'H146'): 297, ('snRNA', 'H1975'): 1689, ('snRNA', 'H526'): 234,
}

def load_truth(cell):
    path = os.path.expanduser(
        f'~/data/longbench_results/dogcatcher/longread_truth/{cell}_pacbio/{cell}_pacbio_truth_all.tsv.gz')
    with gzip.open(path, 'rt') as f:
        t = pd.read_csv(f, sep='\t')
    dogs = t[(t['max_extension'] >= 4000) & (t['n_reads_readthrough'] >= 2)]
    truth_ids = set(dogs['gene_id'])
    # Build p75 lookup
    p75 = {}
    for _, row in dogs.iterrows():
        exts = [int(x) for x in str(row['extensions_all']).split(',')]
        p75[row['gene_id']] = np.percentile(exts, 75)
    return truth_ids, p75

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
    return f1, bf1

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

rows = []
for cell in ['H146', 'H1975', 'H526']:
    truth_ids, truth_p75 = load_truth(cell)

    # Bulk Dogcatcher2 (Bayesian CP)
    dc_path = os.path.expanduser(
        f'~/data/longbench_results/dogcatcher_v3/bulk/{cell}_bayesian_changepoint/{cell}_bayesian_changepoint_results.csv')
    if os.path.exists(dc_path):
        ids, lens = load_dc_dogs(dc_path)
        f1, bf1 = compute_metrics(ids, lens, truth_ids, truth_p75)
        rows.append({'Cell Line': cell, 'Assay': 'Bulk', 'Tool': 'Dogcatcher2 (Bayesian CP)',
                     'F1': f1, 'Boundary F1': bf1, 'Cells': 0})

    # Bulk Dogcatcher2 (Segmented)
    seg_path = os.path.expanduser(
        f'~/data/longbench_results/dogcatcher_v3/bulk/{cell}_segmented/{cell}_segmented_results.csv')
    if os.path.exists(seg_path):
        ids, lens = load_dc_dogs(seg_path)
        f1, bf1 = compute_metrics(ids, lens, truth_ids, truth_p75)
        rows.append({'Cell Line': cell, 'Assay': 'Bulk', 'Tool': 'Dogcatcher2 (Segmented)',
                     'F1': f1, 'Boundary F1': bf1, 'Cells': 0})

    # Bulk ARTDeco
    art_path = os.path.expanduser(f'~/data/longbench_results/artdeco/{cell}/dogs/all_dogs.bed')
    if os.path.exists(art_path):
        ids, lens = load_art_dogs(art_path)
        f1, bf1 = compute_metrics(ids, lens, truth_ids, truth_p75)
        rows.append({'Cell Line': cell, 'Assay': 'Bulk', 'Tool': 'ARTDeco',
                     'F1': f1, 'Boundary F1': bf1, 'Cells': 0})

    for assay in ['scRNA', 'snRNA']:
        n_cells = cell_counts.get((assay, cell), 0)

        # Dogcatcher2 (Bayesian CP)
        dc_path = os.path.expanduser(
            f'~/data/longbench_results/dogcatcher_v3/{assay}/{cell}/{cell}_{assay}_results.csv')
        if os.path.exists(dc_path):
            ids, lens = load_dc_dogs(dc_path)
            f1, bf1 = compute_metrics(ids, lens, truth_ids, truth_p75)
            rows.append({'Cell Line': cell, 'Assay': assay, 'Tool': 'Dogcatcher2 (Bayesian CP)',
                         'F1': f1, 'Boundary F1': bf1, 'Cells': n_cells})

        # Dogcatcher2 (Segmented)
        seg_path = os.path.join(DATADIR, f'sc_segmented/{cell}_{assay}_segmented.tsv')
        if os.path.exists(seg_path):
            ids, lens = load_dc_dogs(seg_path)
            f1, bf1 = compute_metrics(ids, lens, truth_ids, truth_p75)
            rows.append({'Cell Line': cell, 'Assay': assay, 'Tool': 'Dogcatcher2 (Segmented)',
                         'F1': f1, 'Boundary F1': bf1, 'Cells': n_cells})

        # ARTDeco
        art_path = os.path.join(DATADIR, f'artdeco_pseudobulk/{cell}_{assay}_artdeco.bed')
        if os.path.exists(art_path):
            ids, lens = load_art_dogs(art_path)
            f1, bf1 = compute_metrics(ids, lens, truth_ids, truth_p75)
            rows.append({'Cell Line': cell, 'Assay': assay, 'Tool': 'ARTDeco',
                         'F1': f1, 'Boundary F1': bf1, 'Cells': n_cells})

bench = pd.DataFrame(rows)
print(bench[['Cell Line', 'Assay', 'Tool', 'F1', 'Boundary F1']].to_string(index=False))

avg = bench.groupby(['Assay', 'Tool'])[['F1', 'Boundary F1']].mean().reset_index()

# Plot
fig, axes = plt.subplots(2, 2, figsize=(13, 10))
from style import DETECTOR_COLORS
tool_colors = {'Dogcatcher2 (Bayesian CP)': DOGCATCHER2_COLOR, 'Dogcatcher2 (Segmented)': DETECTOR_COLORS['Segmented'], 'ARTDeco': ARTDECO_COLOR}
tool_order = ['Dogcatcher2 (Bayesian CP)', 'Dogcatcher2 (Segmented)', 'ARTDeco']
assay_order = ['Bulk', 'scRNA', 'snRNA']

# Panel A: Detection F1 by data type
ax = axes[0, 0]
sns.barplot(data=avg, x='Assay', y='F1', hue='Tool', order=assay_order, hue_order=tool_order,
            palette=tool_colors, ax=ax, edgecolor='black', linewidth=0.8)
panel_label(ax, 'A')
ax.set_title('Detection F1 by Data Type', fontsize=13)
ax.set_ylabel('F1 Score')
ax.set_xlabel('')
ax.set_ylim(0, 0.50)
ax.legend(fontsize=9)

# Panel B: Boundary F1 by data type
ax = axes[0, 1]
sns.barplot(data=avg, x='Assay', y='Boundary F1', hue='Tool', order=assay_order, hue_order=tool_order,
            palette=tool_colors, ax=ax, edgecolor='black', linewidth=0.8)
panel_label(ax, 'B')
ax.set_title('Boundary F1 by Data Type', fontsize=13)
ax.set_ylabel('Boundary F1 Score')
ax.set_xlabel('')
ax.set_ylim(0, 0.10)
ax.legend(fontsize=9)

# Panel C: scRNA F1 per cell line
ax = axes[1, 0]
scrna = bench[bench['Assay'] == 'scRNA']
sns.barplot(data=scrna, x='Cell Line', y='F1', hue='Tool', hue_order=tool_order,
            palette=tool_colors, ax=ax, edgecolor='black', linewidth=0.5)
panel_label(ax, 'C')
ax.set_title('scRNA Pseudobulk F1 per Cell Line', fontsize=13)
ax.set_ylabel('F1 Score')
ax.set_xlabel('')
ax.set_ylim(0, 0.50)
ax.legend(fontsize=7, loc='upper right')
# Cell counts above bars
for i, cell in enumerate(['H146', 'H1975', 'H526']):
    n = cell_counts.get(('scRNA', cell), 0)
    max_f1 = scrna[scrna['Cell Line'] == cell]['F1'].max()
    ax.text(i, max_f1 + 0.02, f'{n} cells', ha='center', va='bottom', fontsize=8, style='italic')

# Panel D: snRNA F1 per cell line
ax = axes[1, 1]
snrna = bench[bench['Assay'] == 'snRNA']
sns.barplot(data=snrna, x='Cell Line', y='F1', hue='Tool', hue_order=tool_order,
            palette=tool_colors, ax=ax, edgecolor='black', linewidth=0.5)
panel_label(ax, 'D')
ax.set_title('snRNA Pseudobulk F1 per Cell Line', fontsize=13)
ax.set_ylabel('F1 Score')
ax.set_xlabel('')
ax.set_ylim(0, 0.24)
ax.legend(fontsize=7, loc='upper right')
# Nuclei counts above bars
for i, cell in enumerate(['H146', 'H1975', 'H526']):
    n = cell_counts.get(('snRNA', cell), 0)
    max_f1 = snrna[snrna['Cell Line'] == cell]['F1'].max()
    ax.text(i, max_f1 + 0.008, f'{n} nuclei', ha='center', va='bottom', fontsize=8, style='italic')

plt.suptitle('scRNA/snRNA Pseudobulk DoG Detection — LongBench (PacBio Kinnex Truth)',
             fontsize=14, fontweight='bold', y=1.01)
plt.tight_layout()

outpath = os.path.join(FIGDIR, 'fig5_scrna_snrna.png')
plt.savefig(outpath, bbox_inches='tight', facecolor='white')
print(f"\nSaved: {outpath}")
plt.close()
