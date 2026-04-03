#!/usr/bin/env python3
"""
Figure 1: Dogcatcher2 overview
Panel A: Genome browser tracks showing a DoG at LINC02697 (H1975)
Panel B: 3-way Venn — Truth (PacBio) vs Segmented vs ARTDeco

Generates:
  - fig1_overview.png             (H1975 only — main figure)
  - supplementary/sfig_venn_all_celllines.png  (pooled 3 cell lines)
  - supplementary/venn_data.tsv   (gene-level table)
"""

import sys, os
sys.path.insert(0, os.path.dirname(__file__))

import csv
import gzip
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib_venn import venn3
from style import setup_style, DETECTOR_COLORS, ARTDECO_COLOR, DOGCATCHER2_COLOR, panel_label

setup_style()
FIGDIR = os.path.dirname(__file__)
SUPDIR = os.path.join(FIGDIR, 'supplementary')
DATA_DIR = os.path.expanduser('/Users/m/Desktop/GenePics_data')
GENEPICS_DIR = os.path.expanduser(
    '~/Library/CloudStorage/GoogleDrive-markomelnick@gmail.com/'
    'My Drive/scripts/scriptsdogcatchermayo/GenePics')

csv.field_size_limit(sys.maxsize)


def strip_version(gene_id):
    return gene_id.split('.')[0]


def load_sets(cells):
    """Load truth, segmented, and ARTDeco gene ID sets for given cell lines."""
    truth_ids = set()
    seg_ids = set()
    art_ids = set()

    for cell in cells:
        truth_path = os.path.join(DATA_DIR, 'truth',
                                  f'{cell}_pacbio_truth_all.tsv.gz')
        with gzip.open(truth_path, 'rt') as f:
            for row in csv.DictReader(f, delimiter='\t'):
                if int(row['max_extension']) >= 4000 and int(row['n_reads_readthrough']) >= 2:
                    truth_ids.add(strip_version(row['gene_id']))

        seg_path = os.path.join(DATA_DIR, 'results',
                                f'{cell}_segmented_results.csv')
        with open(seg_path) as f:
            for row in csv.DictReader(f, delimiter='\t'):
                if row['type'] == 'DOG' and int(row['length']) >= 4000:
                    seg_ids.add(strip_version(row['gene_id']))

        art_path = os.path.join(DATA_DIR, 'artdeco',
                                f'{cell}_artdeco_dogs.bed')
        with open(art_path) as f:
            for line in f:
                p = line.strip().split('\t')
                if int(p[2]) - int(p[1]) >= 4000:
                    art_ids.add(strip_version(p[3]))

    return truth_ids, seg_ids, art_ids


def make_venn(ax, truth_ids, seg_ids, art_ids, title):
    """Draw a 3-way Venn on the given axis."""
    seg_color = DETECTOR_COLORS['Segmented']
    art_color = ARTDECO_COLOR

    v = venn3(
        subsets=[truth_ids, seg_ids, art_ids],
        set_labels=('PacBio Kinnex\nTruth', 'Dogcatcher\n(Segmented)', 'ARTDeco'),
        set_colors=('#d0d0d0', seg_color, art_color),
        alpha=0.65,
        ax=ax,
    )

    for pid in ['100', '010', '001', '110', '101', '011', '111']:
        patch = v.get_patch_by_id(pid)
        if patch:
            patch.set_edgecolor('black')
            patch.set_linewidth(1.5)

    for label in v.set_labels:
        if label:
            label.set_fontsize(13)
            label.set_fontweight('bold')

    for label in v.subset_labels:
        if label:
            label.set_fontsize(11)

    ax.set_title(title, fontsize=13, fontweight='bold', pad=15)
    return v


def save_table(truth_ids, seg_ids, art_ids, cells_label, outpath):
    """Save gene-level membership table."""
    all_genes = sorted(truth_ids | seg_ids | art_ids)
    rows = []
    for g in all_genes:
        rows.append({
            'gene_id': g,
            'in_truth': g in truth_ids,
            'in_segmented': g in seg_ids,
            'in_artdeco': g in art_ids,
        })
    df = pd.DataFrame(rows)
    df.to_csv(outpath, sep='\t', index=False)
    print(f"Table saved: {outpath} ({len(df)} genes)")


# ── Load panel A image ──
track_img_path = os.path.join(GENEPICS_DIR, 'candidates', 'LINC02697_tracks.png')
track_img = mpimg.imread(track_img_path)

# ══════════════════════════════════════════════
# MAIN FIGURE: H1975 only
# ══════════════════════════════════════════════
truth_h, seg_h, art_h = load_sets(['H1975'])
print(f"\nH1975: Truth={len(truth_h)}, Seg={len(seg_h)}, Art={len(art_h)}")
print(f"  Truth∩Seg={len(truth_h & seg_h)}, Truth∩Art={len(truth_h & art_h)}, All3={len(truth_h & seg_h & art_h)}")

fig = plt.figure(figsize=(20, 8))
ax_a = fig.add_axes([0.01, 0.05, 0.60, 0.85])
ax_a.imshow(track_img)
ax_a.axis('off')
panel_label(ax_a, 'A', x=-0.01, y=1.04)

ax_b = fig.add_axes([0.63, 0.05, 0.35, 0.78])
make_venn(ax_b, truth_h, seg_h, art_h, '')
panel_label(ax_b, 'B', x=-0.08, y=1.02)

plt.suptitle('Dogcatcher2 detects readthrough transcription from short-read RNA-seq (H1975)',
             fontsize=15, fontweight='bold', y=0.99)

outpath = os.path.join(FIGDIR, 'fig1_overview.png')
plt.savefig(outpath, dpi=300, bbox_inches='tight', facecolor='white')
print(f"Saved: {outpath}")
plt.close()

# Save H1975 table
save_table(truth_h, seg_h, art_h, 'H1975',
           os.path.join(SUPDIR, 'venn_data_H1975.tsv'))

# ══════════════════════════════════════════════
# SUPPLEMENTAL: All 3 cell lines pooled
# ══════════════════════════════════════════════
truth_all, seg_all, art_all = load_sets(['H146', 'H1975', 'H526'])
print(f"\nPooled: Truth={len(truth_all)}, Seg={len(seg_all)}, Art={len(art_all)}")
print(f"  Truth∩Seg={len(truth_all & seg_all)}, Truth∩Art={len(truth_all & art_all)}, All3={len(truth_all & seg_all & art_all)}")

fig2, ax2 = plt.subplots(figsize=(8, 7))
make_venn(ax2, truth_all, seg_all, art_all,
          'DoG Detection — LongBench Bulk\n(H146 + H1975 + H526, PacBio Kinnex truth)')

outpath2 = os.path.join(SUPDIR, 'sfig_venn_all_celllines.png')
plt.savefig(outpath2, dpi=300, bbox_inches='tight', facecolor='white')
print(f"Saved: {outpath2}")
plt.close()

# Save pooled table
save_table(truth_all, seg_all, art_all, 'all',
           os.path.join(SUPDIR, 'venn_data_all_celllines.tsv'))
