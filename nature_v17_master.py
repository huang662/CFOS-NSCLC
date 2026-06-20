#!/usr/bin/env python3
"""
Nature-style master rcParams + save helpers for CFOS-NSCLC v17.

Implements Nature Communications (and related Nature Portfolio journals) figure
specifications:

  - Font family       : Arial / Helvetica (Nature sans-serif default; Times
                        New Roman only for text body of the manuscript).
  - Base font size    : 8 pt (Nature double-column figure standard; 6-8 pt).
  - Axes / ticks      : 7-8 pt for axis labels, 6-7 pt for tick labels.
  - Line widths       : 0.8 pt (axes), 1.0-1.6 pt (data).
  - Grid              : light horizontal only, no top/right spines.
  - Background        : white, NO transparency (savefig.transparent=False).
  - PDF fonts         : Type 0 (TrueType/OpenType) via pdf.fonttype=42; no
                        Type 1/3 bitmap fonts; editable vector text.
  - Figure size       : single-panel default 3.5 x 3.2 in (~8.9 x 8.1 cm),
                        suitable for Nature double-column or single-column
                        layout. Each panel saved as a separate file (no
                        combined multi-panel output).
  - DPI               : 600 dpi raster (PNG) companion for editable PDF.
  - Panel label       : bold lowercase letter, top-left, 10 pt.
  - Color palette     : muted, color-blind safe (Wong/Okabe-Ito inspired,
                        adapted for Nature print).
"""

import textwrap
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle, FancyBboxPatch
import matplotlib.patches as mpatches
from scipy import stats

# ====== Paths ======
BASE = Path('/Users/huangjianhuang/Desktop/非小细胞肺癌/cfos-nsclc')
TABLE_DIR = BASE / 'results' / 'tables'
PDF_DIR = BASE / 'results' / 'manuscript' / 'natcomm_v17_pdf'
PNG_DIR = BASE / 'results' / 'manuscript' / 'natcomm_v17_png'
TABLE_OUT = BASE / 'results' / 'manuscript' / 'natcomm_v17_tables'

PDF_DIR.mkdir(parents=True, exist_ok=True)
PNG_DIR.mkdir(parents=True, exist_ok=True)
TABLE_OUT.mkdir(parents=True, exist_ok=True)


# ====== Nature-style rcParams ======
# These are the AUTHORITATIVE baseline. Per-panel figsize is set explicitly in
# each figure script; this dict only governs fonts, colors, lines, grid, etc.
mpl.rcParams.update({
    # ---- Font handling (Nature requires editable, non-Type-3 PDF) ----
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans', 'Liberation Sans'],
    'pdf.fonttype': 42,           # TrueType composite (Type 0), NOT Type 3
    'ps.fonttype': 42,
    'svg.fonttype': 'none',       # editable SVG text
    'text.usetex': False,
    'text.latex.preamble': '',

    # ---- Background (transparency OFF, white) ----
    'savefig.transparent': False,
    'savefig.facecolor': 'white',
    'savefig.edgecolor': 'white',
    'figure.facecolor': 'white',
    'figure.edgecolor': 'white',
    'axes.facecolor': 'white',

    # ---- Font sizes (Nature double-column convention) ----
    'font.size': 8,               # base
    'axes.titlesize': 8,
    'axes.labelsize': 8,          # axis label = 8 pt
    'xtick.labelsize': 7,         # tick = 7 pt
    'ytick.labelsize': 7,
    'legend.fontsize': 7,
    'axes.titleweight': 'bold',

    # ---- Colors for text (Nature uses near-black, not pure black) ----
    'axes.labelcolor': '#222222',
    'xtick.color': '#333333',
    'ytick.color': '#333333',
    'text.color': '#222222',

    # ---- Spines: hide top/right, keep left/bottom thin ----
    'axes.spines.right': False,
    'axes.spines.top': False,
    'axes.linewidth': 0.8,

    # ---- Legend: no frame, small font ----
    'legend.frameon': False,
    'legend.fontsize': 7,

    # ---- Lines / patches ----
    'lines.linewidth': 1.2,
    'lines.solid_capstyle': 'butt',
    'patch.linewidth': 0.8,
    'hatch.linewidth': 0.5,

    # ---- Tick marks ----
    'xtick.major.width': 0.8,
    'ytick.major.width': 0.8,
    'xtick.major.size': 3.5,
    'ytick.major.size': 3.5,
    'xtick.direction': 'out',
    'ytick.direction': 'out',

    # ---- Grid (light horizontal only by default; figures toggle as needed) ----
    'grid.color': '#E8E8E8',
    'grid.linewidth': 0.5,
    'grid.linestyle': '-',
})


# ====== Nature-style palette (muted, color-blind safe) ======
PALETTE = {
    'blue_main':   '#1F3A5F',  # deep navy (architecture / primary)
    'blue_secondary': '#5B7DA8',
    'blue_light':  '#A3B8D4',
    'green_2':     '#5D8C5D',
    'green_light': '#A8C4A2',
    'red_strong':  '#B45C4A',  # vermilion (gating / key results)
    'red_2':       '#D49086',
    'red_light':   '#E8C4BD',
    'neutral_light': '#E0E0E0',
    'neutral_mid':   '#8A8A8A',
    'neutral_dark':  '#404040',
    'gold':        '#D9B36C',
    'teal':        '#4A8A8A',
    'violet':      '#7A5C8C',
}

FAM_COLORS = {
    'Dimerization-driven kinase fusion':                '#1F3A5F',
    'Domain-truncation/in-frame non-kinase fusion':     '#4A8A8A',
    'Promoter/kinase-activating fusion':                '#7A5C8C',
    'Ligand-retaining secreted fusion':                 '#5D8C5D',
    'Likely passenger/read-through fusion':             '#BFBFBF',
}


# ====== Default per-panel size (Nature single-/double-column) ======
# 3.5 x 3.2 inches ≈ 8.9 x 8.1 cm: fits one Nature double-column or two
# Nature single-column widths when assembled into a multi-panel figure.
DEFAULT_PANEL_SIZE = (3.5, 3.2)
# Workflow / overview figures can be wider.
WORKFLOW_SIZE = (7.0, 4.5)


# ====== Utility functions ======
def soft_grid(ax, axis='y', color='#E8E8E8', lw=0.5):
    """Light horizontal grid only (Nature convention)."""
    ax.grid(axis=axis, color=color, linewidth=lw, zorder=0,
            linestyle='-', alpha=0.7)


def add_panel_label(ax, label, x=-0.12, y=1.08, fontsize=10):
    """Bold lowercase letter, top-left, just outside axes."""
    ax.text(x, y, label, transform=ax.transAxes, fontsize=fontsize,
            fontweight='bold', va='bottom', ha='left', color='#222222')


def wrap_ticklabels(ax, axis='y', width=14):
    if axis == 'y':
        labels = [textwrap.fill(t.get_text(), width=width, break_long_words=False)
                  for t in ax.get_yticklabels()]
        ax.set_yticklabels(labels)
    else:
        labels = [textwrap.fill(t.get_text(), width=width, break_long_words=False)
                  for t in ax.get_xticklabels()]
        ax.set_xticklabels(labels)


def _rotate_xticks(ax, rotation=45, ha='right'):
    """Rotate x tick labels for readability; only if labels are non-empty."""
    labels = ax.get_xticklabels()
    if not labels or all(not t.get_text().strip() for t in labels):
        return
    plt.setp(labels, rotation=rotation, ha=ha)


def save_individual(fig, fig_stem, panel_label=None, bbox_extra=0.02,
                    rotate_xticks=False, xtick_rotation=45):
    """Save figure as both PDF and PNG with Nature conventions.

    - transparency OFF, white background
    - editable vector PDF (Type 0 fonts)
    - 600 dpi PNG companion
    - each panel as separate file (no combined output)
    """
    if panel_label is not None:
        for ax in fig.axes:
            labels = [t.get_text().strip().lower() for t in ax.texts
                      if t.get_text().strip().lower() == panel_label.lower()]
            if not labels:
                continue

    if rotate_xticks:
        for ax in fig.axes:
            _rotate_xticks(ax, rotation=xtick_rotation, ha='right')

    fig.tight_layout(pad=1.0)

    if panel_label is not None:
        for ax in fig.axes:
            labels = [t.get_text().strip().lower() for t in ax.texts
                      if t.get_text().strip().lower() == panel_label.lower()]
            if labels:
                bbox = ax.get_tightbbox(fig.canvas.get_renderer()).expanded(1.06, 1.10)
                stem = f"{fig_stem}_{panel_label.lower()}"
                fig.savefig(PDF_DIR / f"{stem}.pdf",
                            bbox_inches=bbox.transformed(fig.dpi_scale_trans.inverted()),
                            facecolor='white', edgecolor='white', transparent=False)
                fig.savefig(PNG_DIR / f"{stem}.png",
                            bbox_inches=bbox.transformed(fig.dpi_scale_trans.inverted()),
                            dpi=600, facecolor='white', edgecolor='white',
                            transparent=False)
                return

    fig.savefig(PDF_DIR / f"{fig_stem}.pdf",
                facecolor='white', edgecolor='white',
                transparent=False, bbox_inches='tight')
    fig.savefig(PNG_DIR / f"{fig_stem}.png", dpi=600,
                facecolor='white', edgecolor='white',
                transparent=False, bbox_inches='tight')
    plt.close(fig)


def save_all_panels(fig, fig_stem, panel_letters, rotate_xticks=False,
                    xtick_rotation=45):
    """Save each panel as separate PDF and PNG. NO combined output."""
    if rotate_xticks:
        for ax in fig.axes:
            _rotate_xticks(ax, rotation=xtick_rotation, ha='right')
    for letter in panel_letters:
        target_ax = None
        for ax in fig.axes:
            labels = [t.get_text().strip().lower() for t in ax.texts
                      if t.get_text().strip().lower() == letter.lower()]
            if labels:
                target_ax = ax
                break
        if target_ax is None:
            continue
        stem = f"{fig_stem}{letter}"
        fig.savefig(PDF_DIR / f"{stem}.pdf",
                    facecolor='white', edgecolor='white',
                    transparent=False, bbox_inches='tight')
        fig.savefig(PNG_DIR / f"{stem}.png", dpi=600,
                    facecolor='white', edgecolor='white',
                    transparent=False, bbox_inches='tight')
    plt.close(fig)


# ====== Load data ======
def load_table(name, required=True):
    path = TABLE_DIR / name
    try:
        if path.exists() and path.stat().st_size > 5:
            return pd.read_csv(path, sep='\t')
    except (pd.errors.EmptyDataError, Exception) as e:
        if required:
            raise FileNotFoundError(f"Required file empty: {name}: {e}")
    if required:
        raise FileNotFoundError(f"Required file not found or empty: {name}")
    return None


def load_json(name, required=True):
    path = TABLE_DIR / name
    try:
        if path.exists() and path.stat().st_size > 5:
            with open(path, 'r') as f:
                return json.load(f)
    except (json.JSONDecodeError, Exception) as e:
        if required:
            raise FileNotFoundError(f"Required JSON empty: {name}: {e}")
    if required:
        raise FileNotFoundError(f"Required JSON not found: {name}")
    return None


ranked = load_table('cfos_ranked_with_fam.tsv')
patient_overlap = load_table('patient_layer_overlap.tsv')
patient_base = load_table('patient_rnaseq_caller_baseline_comparison.tsv')
source_hold = load_table('source_holdout_validation.tsv')
fam_overlap = load_table('fam_patient_overlap_enrichment.tsv')
phase = load_table('recurrence_architecture_phase_summary.tsv')
program_proj = load_table('architecture_program_projection_gse40419.tsv')
program_depmap = load_table('fusion_positive_expression_programs_depmap_lung.tsv')
neg = load_table('negative_biological_controls.tsv')
boot = load_table('bootstrap_ranking_stability.tsv')
known = load_table('known_driver_enrichment.tsv')
case = load_table('patient_rnaseq_case_study_support.tsv')
ret = load_table('retained_domain_mapping_key_fusions.tsv')
chimer = load_table('independent_chimerkb_validation.tsv')
overlook = load_table('overlooked_architecture_supported_candidates.tsv')
ablation = load_table('architecture_ablation.tsv')
fam_sub = load_table('TableS_fam4_subclassification.tsv')
circ = load_table('rule_based_circularity_analysis.tsv')
weights = load_table('reviewer_layer_weight_sensitivity.tsv')
v17_phase = load_json('v17_architecture_constraint_principle.json')
v17_cosmic = load_json('v17_cosmic_validation.json')
v17_genie = load_json('v17_genie_validation.json')
v17_drug = load_table('v17_drug_target_coherence.tsv', required=False)
v17_path = load_table('v17_pathway_convergence.tsv', required=False)
v17_survival = load_table('v17_survival_enhanced.tsv', required=False)
prism_class = load_table('prism_drug_class_sensitivity_lung.tsv', required=False)
case_prism = load_table('case_fusion_prism_vulnerabilities.tsv', required=False)
cox = load_table('tcga_survival_cox.tsv', required=False)

print("All data loaded. Starting figure generation...")
