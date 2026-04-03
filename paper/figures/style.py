"""
Dogcatcher2 paper — shared color scheme and style settings.
Import this in all figure scripts for consistency.

Uses sns.color_palette("hls", 8) for vibrant, evenly-spaced colors.
"""

import seaborn as sns
import matplotlib as mpl

# === HLS palette (8 colors) ===
_hls8 = sns.color_palette("hls", 8)

# Dogcatcher2 detectors
DETECTOR_COLORS = {
    'Segmented':      _hls8[0],   # red
    'Bayesian CP':    _hls8[1],   # orange/yellow
    'PELT':           _hls8[2],   # green-yellow
    'HMM':            _hls8[3],   # green
    'Sliding Window': _hls8[4],   # cyan
}

# Dogcatcher2 as a tool (uses Bayesian CP color = gold/orange)
DOGCATCHER2_COLOR = _hls8[1]

# ARTDeco: use a later HLS color to keep it distinct
ARTDECO_COLOR = _hls8[6]  # purple

# Data types
DATATYPE_COLORS = {
    'Bulk':    _hls8[0],
    'scRNA':   _hls8[1],
    'snRNA':   _hls8[2],
}

# Depth sweep gradient
DEPTH_CMAP = 'viridis'

# All methods combined
METHOD_COLORS = {
    **DETECTOR_COLORS,
    'ARTDeco': ARTDECO_COLOR,
    'scRNA Pseudobulk':  _hls8[5],  # blue
    'snRNA Pseudobulk':  _hls8[7],  # pink
}

# Method display order (by performance)
METHOD_ORDER = ['Segmented', 'Bayesian CP', 'PELT', 'HMM', 'Sliding Window', 'ARTDeco']

# Cell line colors
CELLLINE_COLORS = {
    'H146':  _hls8[0],
    'H1975': _hls8[1],
    'H526':  _hls8[2],
    'HepG2': _hls8[3],
}

def get_palette(methods):
    """Return color list for a given list of method names."""
    return [METHOD_COLORS.get(m, '#999999') for m in methods]


def panel_label(ax, letter, x=-0.15, y=1.08):
    """Add a bold panel label (A, B, C...) to the top-left of an axis."""
    ax.text(x, y, letter, transform=ax.transAxes,
            fontsize=20, fontweight='bold', va='top', ha='left')


def setup_style():
    """Apply consistent publication style to all figures."""
    sns.set_theme(style="whitegrid", font_scale=1.2)
    mpl.rcParams['figure.dpi'] = 300
    mpl.rcParams['savefig.dpi'] = 300
    mpl.rcParams['font.family'] = 'sans-serif'
    mpl.rcParams['font.sans-serif'] = ['Arial', 'Helvetica', 'DejaVu Sans']
    mpl.rcParams['axes.edgecolor'] = '#333333'
    mpl.rcParams['axes.linewidth'] = 0.8
