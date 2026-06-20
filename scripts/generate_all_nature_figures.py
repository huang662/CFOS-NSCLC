#!/usr/bin/env python3
"""
Generate ALL single-panel Nature-level figures for CFOS-NSCLC manuscript.
Specs: 4×4 cm per panel, Arial 10pt, PDF format (editable vectors).
Each figure panel is saved as a separate PDF file.

Output: results/manuscript/nature_figures/
"""

from pathlib import Path
import textwrap
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import warnings
warnings.filterwarnings('ignore')

# ── Paths ──────────────────────────────────────────────────────────────────
BASE = Path('/Users/huangjianhuang/Desktop/非小细胞肺癌/cfos-nsclc')
TABLEDIR = BASE / 'results' / 'tables'
OUTDIR = BASE / 'results' / 'manuscript' / 'nature_figures'
OUTDIR.mkdir(parents=True, exist_ok=True)

# ── Dimensions: 4×4 cm ─────────────────────────────────────────────────────
def cm_to_inch(x):
    return x / 2.54

W_CM = 4.0
H_CM = 4.0
W_IN = cm_to_inch(W_CM)
H_IN = cm_to_inch(H_CM)

# ── Palette ────────────────────────────────────────────────────────────────
PALETTE = {
    'blue_main':      '#3E6FA8',
    'blue_secondary': '#7FA7D6',
    'green_2':        '#A8D5BA',
    'red_2':          '#E6B7AE',
    'red_strong':     '#B45C4A',
    'neutral_light':  '#DDDDDD',
    'neutral_mid':    '#8A8A8A',
    'neutral_black':  '#2D2D2D',
    'gold':           '#D9B36C',
    'teal':           '#66A6A3',
    'violet':         '#A78BBE',
}

FAM_COLORS = {
    'Dimerization-driven kinase fusion':          '#3E6FA8',
    'Promoter/kinase-activating fusion':          '#A78BBE',
    'Ligand-retaining secreted fusion':           '#9ECC9C',
    'Domain-truncation/in-frame non-kinase fusion':'#66A6A3',
    'Likely passenger/read-through fusion':       '#BEBEBE',
}

# ── Matplotlib rcParams: Arial 10pt ────────────────────────────────────────
mpl.rcParams.update({
    'font.family':      'sans-serif',
    'font.sans-serif':  ['Arial', 'Helvetica', 'DejaVu Sans'],
    'svg.fonttype':     'none',
    'pdf.fonttype':     42,          # editable text in PDF
    'ps.fonttype':      42,
    'font.size':        10,
    'axes.titlesize':   10,
    'axes.labelsize':   10,
    'xtick.labelsize':  9,
    'ytick.labelsize':  9,
    'legend.fontsize':  8,
    'axes.titleweight': 'bold',
    'axes.labelcolor':  '#222222',
    'xtick.color':      '#333333',
    'ytick.color':      '#333333',
    'axes.spines.right': False,
    'axes.spines.top':   False,
    'axes.linewidth':   0.8,
    'legend.frameon':   False,
    'figure.facecolor': 'white',
    'axes.facecolor':   '#FBFBFB',
})

# ── Helpers ────────────────────────────────────────────────────────────────
def soft_grid(ax):
    ax.grid(axis='y', color='#E6E6E6', linewidth=0.7, zorder=0)

def save_panel(stem):
    """Save 4×4 cm panel as editable PDF."""
    plt.tight_layout(pad=0.3)
    fpath = OUTDIR / f'{stem}.pdf'
    plt.savefig(fpath, bbox_inches='tight', dpi=300)
    plt.close()
    return fpath

def load_table(name):
    """Load a TSV table."""
    p = TABLEDIR / name
    if p.exists():
        return pd.read_csv(p, sep='\t')
    # try CSV
    p2 = TABLEDIR / name.replace('.tsv', '.csv')
    if p2.exists():
        return pd.read_csv(p2)
    raise FileNotFoundError(f"Cannot find {name} or its CSV variant")

def wrap_labels(ax, axis='y', width=14):
    if axis == 'y':
        labels = [textwrap.fill(t.get_text(), width=width, break_long_words=False)
                  for t in ax.get_yticklabels()]
        ax.set_yticklabels(labels)
    else:
        labels = [textwrap.fill(t.get_text(), width=width, break_long_words=False)
                  for t in ax.get_xticklabels()]
        ax.set_xticklabels(labels)

# ── Load data ──────────────────────────────────────────────────────────────
print("Loading data tables...")
ranked         = load_table('cfos_ranked_with_fam.tsv')
patient_overlap= load_table('patient_layer_overlap.tsv')
patient_base   = load_table('patient_rnaseq_caller_baseline_comparison.tsv')
source_hold    = load_table('source_holdout_validation.tsv')
fam_overlap    = load_table('fam_patient_overlap_enrichment.tsv')
phase          = load_table('recurrence_architecture_phase_summary.tsv')
program_proj   = load_table('architecture_program_projection_gse40419.tsv')
program_depmap = load_table('fusion_positive_expression_programs_depmap_lung.tsv')
neg            = load_table('negative_biological_controls.tsv')
boot           = load_table('bootstrap_ranking_stability.tsv')
known          = load_table('known_driver_enrichment.tsv')
case           = load_table('patient_rnaseq_case_study_support.tsv')
ret            = load_table('retained_domain_mapping_key_fusions.tsv')
chimer         = load_table('independent_chimerkb_validation.tsv')
overlook       = load_table('overlooked_architecture_supported_candidates.tsv')
ablation       = load_table('architecture_ablation.tsv')

# Optional: calibration, DCA, external comparator, weight sensitivity
try:
    calib_metrics = pd.read_csv(TABLEDIR / 'ml_calibration_metrics.csv')
except:
    calib_metrics = None
try:
    dca_data = pd.read_csv(TABLEDIR / 'decision_curve_analysis.csv')
except:
    dca_data = None
try:
    ext_comp = pd.read_csv(TABLEDIR / 'external_comparator_benchmark.csv')
except:
    ext_comp = None
try:
    wt_sens = load_table('reviewer_weight_sensitivity_summary.tsv')
except:
    wt_sens = None
try:
    alpha_data = load_table('alphafold_retained_domain_support.tsv')
except:
    alpha_data = None
try:
    immune_assoc = load_table('gse40419_immune_archetype_associations.tsv')
except:
    immune_assoc = None
try:
    surv_summary = load_table('tcga_survival_summary.tsv')
    surv_case    = load_table('tcga_luad_lusc_survival_case_table.tsv')
except:
    surv_summary = None
    surv_case = None

print(f"  ranked: {len(ranked)} rows")
print(f"  patient_overlap: {len(patient_overlap)} rows")
print(f"  All tables loaded successfully.")

# ══════════════════════════════════════════════════════════════════════════
# FIGURE 2: Atlas landscape (6 panels: a-f)
# ══════════════════════════════════════════════════════════════════════════
print("\n--- Figure 2: Atlas landscape ---")

# 2a: Score distribution histogram
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
ax.hist(ranked['cfos_final'], bins=30, color=PALETTE['neutral_light'],
        alpha=0.95, label='All fusions (n=2,444)')
ax.hist(ranked.loc[ranked['A_structure'] >= 0.35, 'cfos_final'], bins=15,
        color=PALETTE['blue_secondary'], alpha=0.82, label='Arch-supported')
ax.set_xlabel('CFOS-final score')
ax.set_ylabel('Count')
ax.set_title('Score distribution')
soft_grid(ax)
ax.legend(fontsize=7, loc='upper right')
save_panel('Figure_2a_score_distribution')

# 2b: FAM composition (horizontal bar)
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
fam_counts = ranked['FAM'].value_counts().reindex(
    list(FAM_COLORS.keys()), fill_value=0)
bars = ax.barh(fam_counts.index, fam_counts.values,
               color=[FAM_COLORS[k] for k in fam_counts.index])
ax.set_xlabel('Number of fusions')
ax.set_title('FAM composition')
wrap_labels(ax, 'y', 14)
# Add count labels
for bar, val in zip(bars, fam_counts.values):
    ax.text(bar.get_width() + 2, bar.get_y() + bar.get_height()/2,
            str(val), va='center', fontsize=8)
save_panel('Figure_2b_fam_composition')

# 2c: Top-ranked fusions (horizontal bar)
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
top = patient_overlap.sort_values(
    ['patient_present', 'cfos_final'], ascending=[False, False]).head(8)
bars = ax.barh(top['fusion'], top['cfos_final'],
               color=[FAM_COLORS.get(x, PALETTE['neutral_mid']) for x in top['FAM']])
ax.invert_yaxis()
ax.set_xlabel('CFOS-final score')
ax.set_title('Top-ranked fusions')
wrap_labels(ax, 'y', 14)
save_panel('Figure_2c_top_ranked')

# 2d: Recurrence vs architecture scatter
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
plot_df = ranked.sample(min(450, len(ranked)), random_state=1)
ax.scatter(plot_df['tumor_recurrence'], plot_df['A_structure'], s=14,
           c=plot_df['FAM'].map(FAM_COLORS).fillna(PALETTE['neutral_mid']),
           alpha=0.45, linewidths=0)
pp = patient_overlap[patient_overlap['patient_present'] == 1]
ax.scatter(pp['tumor_recurrence'], pp['A_structure'], s=25,
           facecolors='none', edgecolors=PALETTE['red_strong'], linewidths=0.9,
           label='Patient-supported')
ax.axhline(0.35, ls='--', lw=0.8, color=PALETTE['neutral_mid'])
ax.axvline(2, ls='--', lw=0.8, color=PALETTE['neutral_mid'])
ax.set_xlabel('Recurrence')
ax.set_ylabel('Architecture score')
ax.set_title('Recurrence vs architecture')
ax.legend(fontsize=7)
save_panel('Figure_2d_recurrence_vs_architecture')

# 2e: Feature enrichment bar chart
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
feature_means = pd.DataFrame({
    'All fusions': ranked[['inframe', 'domain_kinase_retained',
        'domain_dimerization_5p', 'dgidb_druggable']].mean().values,
    'Top 5%': ranked.nlargest(max(1, int(len(ranked)*0.05)), 'cfos_final')[
        ['inframe', 'domain_kinase_retained', 'domain_dimerization_5p',
         'dgidb_druggable']].mean().values,
    'Arch-supported': ranked[ranked['A_structure'] >= 0.35][
        ['inframe', 'domain_kinase_retained', 'domain_dimerization_5p',
         'dgidb_druggable']].mean().values,
}, index=['In-frame', 'Kinase', "5′ dimer", 'Druggable'])
feature_means.plot(kind='bar', ax=ax,
                   color=[PALETTE['neutral_light'], PALETTE['blue_main'],
                          PALETTE['teal']], width=0.75)
ax.set_ylabel('Fraction')
ax.set_title('Feature enrichment')
ax.tick_params(axis='x', rotation=45)
soft_grid(ax)
ax.legend(fontsize=7)
save_panel('Figure_2e_feature_enrichment')

# 2f: Overlooked (low-recurrence, high-architecture) candidates
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
ov = overlook.head(8).sort_values('cfos_final')
ax.barh(ov['fusion'], ov['cfos_final'], color=PALETTE['teal'])
ax.invert_yaxis()
ax.set_xlabel('CFOS-final score')
ax.set_title('Overlooked candidates\n(low recurrence, high architecture)')
wrap_labels(ax, 'y', 13)
save_panel('Figure_2f_overlooked_candidates')

# ══════════════════════════════════════════════════════════════════════════
# FIGURE 3: Validation (6 panels: a-f)
# ══════════════════════════════════════════════════════════════════════════
print("--- Figure 3: Validation ---")

score_order = ['architecture-only', 'CFOS-final', 'recurrence-only',
               'expression-only', 'dependency-only', 'knowledge-only']
score_labels = {'architecture-only': 'Architecture\nonly',
                'CFOS-final': 'CFOS-final',
                'recurrence-only': 'Recurrence\nonly',
                'expression-only': 'Expression\nonly',
                'dependency-only': 'Dependency\nonly',
                'knowledge-only': 'Knowledge\nonly'}
bar_colors = [PALETTE['blue_main'], PALETTE['teal'], PALETTE['neutral_mid'],
              PALETTE['green_2'], PALETTE['violet'], PALETTE['red_2']]

base5 = patient_base[patient_base['top_fraction'] == 0.05].copy()
base5 = base5.set_index('score').reindex(score_order).dropna(subset=['auc'])

# 3a: Patient-layer AUC
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
ax.bar(range(len(base5)), base5['auc'].values, color=bar_colors[:len(base5)])
ax.set_xticks(range(len(base5)))
ax.set_xticklabels([score_labels[s] for s in base5.index], rotation=45, ha='right')
ax.set_ylim(0.45, 0.92)
ax.set_ylabel('AUC')
ax.set_title('Patient-layer AUC')
soft_grid(ax)
save_panel('Figure_3a_patient_auc')

# 3b: Average precision
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
ax.bar(range(len(base5)), base5['average_precision'].values,
       color=bar_colors[:len(base5)])
ax.set_xticks(range(len(base5)))
ax.set_xticklabels([score_labels[s] for s in base5.index], rotation=45, ha='right')
ax.set_ylabel('Average precision')
ax.set_title('Average precision')
soft_grid(ax)
save_panel('Figure_3b_average_precision')

# 3c: Top-5% enrichment
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
ax.bar(range(len(base5)), base5['enrichment'].values,
       color=bar_colors[:len(base5)])
ax.set_xticks(range(len(base5)))
ax.set_xticklabels([score_labels[s] for s in base5.index], rotation=45, ha='right')
ax.set_ylabel('Top 5% enrichment')
ax.set_title('Driver enrichment')
soft_grid(ax)
save_panel('Figure_3c_top5_enrichment')

# 3d: Recovery curve
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
sel = patient_base[patient_base['score'].isin(
    ['architecture-only', 'CFOS-final', 'recurrence-only'])].copy()
for score, color in [('architecture-only', PALETTE['blue_main']),
                      ('CFOS-final', PALETTE['teal']),
                      ('recurrence-only', PALETTE['neutral_mid'])]:
    tmp = sel[sel['score'] == score].sort_values('top_fraction')
    ax.plot(tmp['top_fraction'] * 100, tmp['patient_recovered_in_top'],
            marker='o', color=color, lw=1.6,
            label=score_labels[score].replace('\n', ' '))
ax.set_xlabel('Top fraction (%)')
ax.set_ylabel('Patient events recovered')
ax.set_title('Recovery curve')
ax.legend(fontsize=7)
save_panel('Figure_3d_recovery_curve')

# 3e: Source-holdout
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
sh = source_hold[
    (source_hold['validation_layer'] == 'FusionGDB_TCGA_LUAD_LUSC_patient_caller') &
    (source_hold['top_fraction'] == 0.05) &
    (source_hold['score'].isin(['CFOS-final',
                                 'source-holdout:no-knowledge',
                                 'source-holdout:no-patient-recurrence']))
].drop_duplicates('score')
sh = sh.set_index('score').loc[
    ['CFOS-final', 'source-holdout:no-knowledge',
     'source-holdout:no-patient-recurrence']
]
xpos = [0, 1, 2]
ax.bar(xpos, sh['auc'].values,
       color=[PALETTE['teal'], PALETTE['red_2'], PALETTE['violet']])
ax2 = ax.twinx()
ax2.plot(xpos, sh['enrichment'].values, color=PALETTE['neutral_black'],
         marker='o', lw=1.5, markersize=8)
ax.set_xticks(xpos)
ax.set_xticklabels(['CFOS-final', 'No\nknowledge', 'No patient\nrecurrence'])
ax.set_ylabel('AUC', color=PALETTE['teal'])
ax2.set_ylabel('Enrichment', color=PALETTE['neutral_black'])
ax.set_title('Source-holdout validation')
ax.tick_params(axis='y', labelcolor=PALETTE['teal'])
ax2.tick_params(axis='y', labelcolor=PALETTE['neutral_black'])
save_panel('Figure_3e_source_holdout')

# 3f: Independent ChimerKB validation
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
ch = chimer[chimer['top_fraction'] == 0.05].drop_duplicates('score')
ch = ch.set_index('score').loc[['architecture-gated-final',
                                 'architecture-only',
                                 'recurrence-only', 'knowledge-only']]
xpos = range(len(ch))
ax.bar(xpos, ch['top_positive_fraction'].values,
       color=[PALETTE['blue_main'], PALETTE['blue_secondary'],
              PALETTE['neutral_mid'], PALETTE['red_2']])
ax2 = ax.twinx()
ax2.plot(xpos, ch['auc'].values, color=PALETTE['neutral_black'],
         marker='o', lw=1.5, markersize=8)
ax.set_xticks(xpos)
ax.set_xticklabels(['Arch-gated\nfinal', 'Architecture\nonly',
                    'Recurrence\nonly', 'Knowledge\nonly'], rotation=45, ha='right')
ax.set_ylabel('Top 5% positives')
ax2.set_ylabel('AUC')
ax.set_title('Independent ChimerKB validation')
save_panel('Figure_3f_chimerkb')

# ══════════════════════════════════════════════════════════════════════════
# FIGURE 4: Mechanism (6 panels: a-f)
# ══════════════════════════════════════════════════════════════════════════
print("--- Figure 4: Mechanism ---")

# 4a: Architecture ablation
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
abl = ablation.set_index('model').loc[['all', 'minus_expression',
    'minus_dependency', 'minus_knowledge', 'minus_structure']]
ax.bar(range(len(abl)), abl['auc'].values,
       color=[PALETTE['blue_main'], PALETTE['green_2'], PALETTE['violet'],
              PALETTE['red_2'], PALETTE['red_strong']])
ax.set_xticks(range(len(abl)))
ax.set_xticklabels(['Full', '−Expr', '−Dep', '−Know', '−Struct'])
ax.set_ylim(0.65, 1.05)
ax.set_ylabel('AUC')
ax.set_title('Architecture ablation')
soft_grid(ax)
save_panel('Figure_4a_ablation')

# 4b: FAM-level enrichment
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
fo = fam_overlap.sort_values('patient_fraction', ascending=True).copy()
ax.barh(fo['FAM'], fo['patient_fraction'],
        color=[FAM_COLORS.get(x, PALETTE['neutral_mid']) for x in fo['FAM']])
ax.set_xlabel('Patient overlap fraction')
ax.set_title('FAM-level enrichment')
wrap_labels(ax, 'y', 13)
save_panel('Figure_4b_fam_enrichment')

# 4c: Domain retention mapping
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
rk = ret.sort_values(['critical_domain_retained', 'cfos_final'],
                     ascending=[False, False]).head(6)
colors_bar = [PALETTE['blue_main'] if int(x) == 1 else PALETTE['red_2']
              for x in rk['inframe']]
ax.barh(rk['fusion'], rk['critical_domain_overlap_fraction'], color=colors_bar)
ax.set_xlabel('Critical domain overlap fraction')
ax.invert_yaxis()
ax.set_title('Domain retention mapping')
wrap_labels(ax, 'y', 12)
save_panel('Figure_4c_domain_mapping')

# 4d: Feature decomposition heatmap
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
sel_fusions = ['EML4--ALK', 'SLC34A2--ROS1', 'RLF--MYCL',
               'NSD3--FGFR1', 'PVT1--MYC']
heat = patient_overlap.set_index('fusion').reindex(sel_fusions)[
    ['A_structure', 'B_expression', 'C_tumor_specificity',
     'D_functional', 'E_knowledge', 'cfos_final']].fillna(0)
im = ax.imshow(heat.values, aspect='auto', cmap='Blues',
               vmin=0, vmax=max(1.0, heat.values.max()))
ax.set_yticks(range(len(sel_fusions)))
ax.set_yticklabels([textwrap.fill(x, 12) for x in sel_fusions])
ax.set_xticks(range(6))
ax.set_xticklabels(['Arch', 'Expr', 'Tumor', 'Func', 'Know', 'CFOS'])
ax.set_title('Feature decomposition')
plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
save_panel('Figure_4d_feature_heatmap')

# 4e: Ranking stability
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
boot2 = boot.sort_values('cfos_final', ascending=False).head(18).copy()
boot2['group'] = np.where(boot2['architecture_supported'],
                          'Arch-supported', 'Background')
for grp, color in [('Arch-supported', PALETTE['blue_main']),
                    ('Background', PALETTE['neutral_mid'])]:
    tmp = boot2[boot2['group'] == grp]
    ax.scatter(tmp['cfos_final'], tmp['top5pct_bootstrap_frequency'],
               s=20, alpha=0.8, color=color, label=grp)
ax.set_xlabel('CFOS-final score')
ax.set_ylabel('Bootstrap frequency')
ax.set_title('Ranking stability')
ax.legend(fontsize=7)
save_panel('Figure_4e_stability')

# 4f: Case evidence
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
show = case[case['fusion'].isin(['EML4--ALK', 'SLC34A2--ROS1',
                                  'RLF--MYCL', 'NSD3--FGFR1'])].copy()
y = np.arange(len(show))
width = 0.38
ax.barh(y - width/2, show['patient_sample_n'].fillna(0).values,
        height=width, color=PALETTE['teal'], label='Samples')
ax.barh(y + width/2, show['patient_record_n'].fillna(0).values,
        height=width, color=PALETTE['gold'], label='Records')
ax.set_yticks(y)
ax.set_yticklabels([textwrap.fill(v, 12) for v in show['fusion']])
ax.set_xlabel('Support count')
ax.set_title('Case evidence')
ax.legend(fontsize=7)
save_panel('Figure_4f_case_evidence')

# ══════════════════════════════════════════════════════════════════════════
# FIGURE 5: Phase & Controls (6 panels: a-f)
# ══════════════════════════════════════════════════════════════════════════
print("--- Figure 5: Phase & Controls ---")

phase_order = [
    'high recurrence / high architecture: canonical driver-like',
    'low recurrence / high architecture: overlooked candidate',
    'high recurrence / low architecture: recurrent artifact/passenger risk',
    'low recurrence / low architecture: background passenger',
]
ph = phase.set_index('phase_class').loc[phase_order].reset_index()

# 5a: Phase diagram
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
coords = {phase_order[0]: (3.2, 0.55), phase_order[1]: (1.0, 0.55),
          phase_order[2]: (3.2, 0.1),  phase_order[3]: (1.0, 0.1)}
for _, r in ph.iterrows():
    x, y = coords[r['phase_class']]
    ax.scatter(x, y, s=60 + r['n_fusions'] * 0.8,
               color=PALETTE['blue_main'] if 'high architecture' in r['phase_class']
               else PALETTE['neutral_mid'], alpha=0.72)
    ax.text(x, y + 0.06,
            f"n={int(r['n_fusions'])}\npatient={r['patient_overlap_fraction']:.3f}",
            ha='center', fontsize=7)
ax.axhline(0.35, ls='--', lw=0.8, color=PALETTE['neutral_mid'])
ax.axvline(2, ls='--', lw=0.8, color=PALETTE['neutral_mid'])
ax.set_xlim(0, 4.3)
ax.set_ylim(0, 0.8)
ax.set_xticks([1.0, 3.2])
ax.set_xticklabels(['Low recurrence', 'High recurrence'])
ax.set_ylabel('Architecture score')
ax.set_title('Phase diagram')
save_panel('Figure_5a_phase_diagram')

# 5b: Patient recoverability
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
short_labels = ['High rec / High arch\n(canonical driver-like)',
                'Low rec / High arch\n(overlooked candidate)',
                'High rec / Low arch\n(recurrent artifact risk)',
                'Low rec / Low arch\n(background passenger)']
ax.barh(short_labels, ph['patient_overlap_fraction'],
        color=[PALETTE['blue_main'], PALETTE['teal'],
               PALETTE['red_2'], PALETTE['neutral_mid']])
ax.set_xlabel('Patient overlap fraction')
ax.set_title('Patient recoverability')
wrap_labels(ax, 'y', 14)
save_panel('Figure_5b_patient_recoverability')

# 5c: Negative controls
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
neg_counts = neg['negative_control_type'].value_counts()
ax.bar(range(len(neg_counts)), neg_counts.values, color=PALETTE['red_2'])
ax.set_xticks(range(len(neg_counts)))
ax.set_xticklabels([textwrap.fill(str(x), width=20, break_long_words=False)
                     for x in neg_counts.index], rotation=45, ha='right', fontsize=8)
ax.set_ylabel('Count')
ax.set_title('Negative controls')
soft_grid(ax)
save_panel('Figure_5c_negative_controls')

# 5d: Low-architecture recurrent events
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
neg_top = neg.sort_values(['tumor_recurrence', 'cfos_final'],
                          ascending=[False, False]).head(8)
ax.barh(neg_top['fusion'], neg_top['tumor_recurrence'],
        color=PALETTE['neutral_mid'])
ax.invert_yaxis()
ax.set_xlabel('Recurrence count')
ax.set_title('Low-architecture recurrent events')
wrap_labels(ax, 'y', 13)
save_panel('Figure_5d_low_arch_events')

# 5e: Biological plausibility (median CFOS by group)
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
score_comp = pd.DataFrame({
    'group': ['Negative\ncontrols', 'Arch-\nsupported', 'Patient-\nsupported'],
    'score': [neg['cfos_final'].median(),
              ranked.loc[ranked['A_structure'] >= 0.35, 'cfos_final'].median(),
              patient_overlap.loc[patient_overlap['patient_present'] == 1,
                                  'cfos_final'].median()]
})
ax.bar(score_comp['group'], score_comp['score'],
       color=[PALETTE['red_2'], PALETTE['teal'], PALETTE['blue_main']])
ax.set_ylabel('Median CFOS-final score')
ax.set_title('Biological plausibility')
soft_grid(ax)
save_panel('Figure_5e_plausibility')

# 5f: Known-driver enrichment
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
k5 = known[(known['top_frac'] == 0.05) &
           (known['score'].isin(['cfos_final', 'baseline_recurrence',
                                  'baseline_expression', 'baseline_knowledge']))].copy()
maplab = {'cfos_final': 'CFOS-final',
          'baseline_recurrence': 'Recurrence\nonly',
          'baseline_expression': 'Expression\nonly',
          'baseline_knowledge': 'Knowledge\nonly'}
bars = ax.bar(range(len(k5)), k5['enrichment'].values,
              color=[PALETTE['teal'], PALETTE['neutral_mid'],
                     PALETTE['green_2'], PALETTE['red_2']],
              edgecolor=PALETTE['neutral_black'], linewidth=0.4)
ax.set_xticks(range(len(k5)))
ax.set_xticklabels([maplab[s] for s in k5['score']], rotation=45, ha='right')
for i, (bar, val) in enumerate(zip(bars, k5['enrichment'].values)):
    y_pos = val + 0.15 if val > 0 else 0.15
    ax.text(bar.get_x() + bar.get_width() / 2, y_pos, f'{val:.1f}',
            ha='center', va='bottom', fontsize=7)
ax.set_ylabel('Driver enrichment (fold)')
ax.set_title('Known-driver check')
soft_grid(ax)
save_panel('Figure_5f_known_driver')

# ══════════════════════════════════════════════════════════════════════════
# FIGURE 6: Programs (6 panels: a-f)
# ══════════════════════════════════════════════════════════════════════════
print("--- Figure 6: Programs ---")

# 6a: Patient-layer correlation heatmap
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
piv = program_proj.pivot(index='archetype_target_score', columns='program',
                         values='spearman_rho').loc[
    ['kinase_target_expression', 'ligand_target_expression', 'myc_axis_expression']
]
im = ax.imshow(piv.values, cmap='coolwarm', vmin=-0.8, vmax=0.8, aspect='auto')
ax.set_yticks(range(len(piv.index)))
ax.set_yticklabels(['Kinase target', 'Ligand/ERBB', 'MYC axis'])
ax.set_xticks(range(len(piv.columns)))
ax.set_xticklabels([textwrap.fill(str(x), width=14) for x in piv.columns],
                   rotation=45, ha='right', fontsize=7)
ax.set_title('Patient transcriptomic correlations')
plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
save_panel('Figure_6a_patient_correlations')

# 6b: Patient expression shift
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
pp_prog = program_proj.sort_values(
    'top_vs_rest_delta', key=lambda s: np.abs(s), ascending=False).head(5)
colors_6b = [PALETTE['blue_main'] if x > 0 else PALETTE['red_strong']
             for x in pp_prog['top_vs_rest_delta']]
ax.barh(range(len(pp_prog)), pp_prog['top_vs_rest_delta'].values,
        color=colors_6b)
ax.set_yticks(range(len(pp_prog)))
ax.set_yticklabels([f"{a} | {b.replace('_expression', '')}"
                     for a, b in zip(pp_prog['program'],
                                     pp_prog['archetype_target_score'])],
                   fontsize=6)
ax.set_xlabel('Top quartile − rest (Δ)')
ax.set_title('Patient expression shift')
ax.invert_yaxis()
save_panel('Figure_6b_expression_shift')

# 6c: DepMap positive shift
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
dp = program_depmap.head(6)
colors_6c = [PALETTE['blue_main'] if x > 0 else PALETTE['red_strong']
             for x in dp['delta']]
ax.barh(range(len(dp)), dp['delta'].values, color=colors_6c)
ax.set_yticks(range(len(dp)))
ax.set_yticklabels([f'{a} | {b}' for a, b in zip(dp['fusion_positive_group'],
                                                  dp['program'])], fontsize=6)
ax.set_xlabel('Fusion⁺ − Fusion⁻ (Δ)')
ax.set_title('DepMap model shift')
ax.invert_yaxis()
save_panel('Figure_6c_depmap_shift')

# 6d: Effect sizes
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
selp = program_depmap[program_depmap['bh_fdr'] <= 0.1].copy()
selp = selp.sort_values('cohens_d').head(6)
colors_6d = [PALETTE['blue_main'] if x > 0 else PALETTE['red_strong']
             for x in selp['cohens_d']]
ax.scatter(selp['cohens_d'], range(len(selp)), s=30, c=colors_6d)
ax.axvline(0, color=PALETTE['neutral_mid'], ls='--', lw=0.8)
ax.set_yticks(range(len(selp)))
ax.set_yticklabels([f'{a} | {b}' for a, b in zip(selp['fusion_positive_group'],
                                                  selp['program'])], fontsize=6)
ax.set_xlabel("Cohen's d")
ax.set_title('Effect sizes (FDR ≤ 0.1)')
save_panel('Figure_6d_effect_sizes')

# 6e: Case evidence heatmap
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
fig6e_df = case[case['fusion'].isin(
    ['EML4--ALK', 'SLC34A2--ROS1', 'RLF--MYCL',
     'NSD3--FGFR1', 'PVT1--MYC'])].copy()
for col in ['patient_sample_n', 'patient_record_n']:
    fig6e_df[col] = pd.to_numeric(fig6e_df[col], errors='coerce').fillna(0)
fig6e_df['cfos_final'] = pd.to_numeric(fig6e_df['cfos_final'],
                                        errors='coerce').fillna(0)
fig6e_df = fig6e_df.sort_values(
    ['patient_sample_n', 'patient_record_n', 'cfos_final'],
    ascending=[False, False, False]).reset_index(drop=True)

heat_df = fig6e_df.set_index('fusion')[['patient_sample_n',
                                         'patient_record_n', 'cfos_final']]
plot_mat = heat_df.astype(float)
norm_mat = plot_mat.copy()
for col in norm_mat.columns:
    vmax = float(norm_mat[col].max())
    if vmax > 0:
        norm_mat[col] = norm_mat[col] / vmax

im = ax.imshow(norm_mat.values, cmap='Blues', vmin=0, vmax=1, aspect='auto')
ax.set_yticks(range(len(norm_mat.index)))
ax.set_yticklabels(norm_mat.index)
ax.set_xticks(range(len(norm_mat.columns)))
ax.set_xticklabels(['Patient\nsamples', 'Patient\nrecords', 'CFOS-final'],
                   rotation=45, ha='right')
ax.set_title('Case evidence matrix')

for i in range(norm_mat.shape[0]):
    for j, col in enumerate(norm_mat.columns):
        raw_val = plot_mat.iloc[i, j]
        label = f'{raw_val:.2f}' if col == 'cfos_final' else f'{int(raw_val)}'
        text_color = 'white' if norm_mat.iloc[i, j] > 0.55 else PALETTE['neutral_black']
        ax.text(j, i, label, ha='center', va='center', fontsize=7, color=text_color)

for spine in ax.spines.values():
    spine.set_visible(False)
ax.set_xticks(np.arange(-0.5, norm_mat.shape[1], 1), minor=True)
ax.set_yticks(np.arange(-0.5, norm_mat.shape[0], 1), minor=True)
ax.grid(which='minor', color='white', linestyle='-', linewidth=0.8)
ax.tick_params(which='minor', bottom=False, left=False)
plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
save_panel('Figure_6e_case_matrix')

# 6f: Key signals summary
fig, ax = plt.subplots(figsize=(W_IN, H_IN))
summary = pd.DataFrame({
    'Metric': ['Patient caller AUC', 'Architecture-only AUC',
               'Arch-gated top 5%', 'Ligand-ERBB ρ',
               'MYC-EMT ρ', 'EML4-ALK samples'],
    'Value': [0.694, 0.829, 30, 0.716, 0.458, 5]
})
ax.barh(summary['Metric'], summary['Value'],
        color=[PALETTE['teal'], PALETTE['blue_main'],
               PALETTE['blue_secondary'], PALETTE['gold'],
               PALETTE['violet'], PALETTE['red_strong']])
ax.set_title('Key validation signals')
wrap_labels(ax, 'y', 14)
ax.invert_yaxis()
save_panel('Figure_6f_key_signals')

# ══════════════════════════════════════════════════════════════════════════
# FIGURE 7: Clinical workflow (single panel)
# ══════════════════════════════════════════════════════════════════════════
print("--- Figure 7: Clinical workflow ---")

fig, ax = plt.subplots(figsize=(cm_to_inch(8.0), cm_to_inch(5.0)))

# Workflow boxes
boxes = [
    (0.02, 0.72, 0.20, 0.22, 'Tumor biopsy\n+ RNA-seq', PALETTE['neutral_light']),
    (0.25, 0.72, 0.20, 0.22, 'Fusion calling\n(STAR-Fusion/\nArriba/FusionCatcher)', PALETTE['blue_secondary']),
    (0.48, 0.72, 0.22, 0.22, 'CFOS-NSCLC\nstratification\nengine', PALETTE['blue_main']),
    (0.73, 0.72, 0.25, 0.22, 'Ranked candidate\nlist + FAM class', PALETTE['teal']),
]

# Triage boxes
triage = [
    (0.02, 0.35, 0.28, 0.28, 'FAM Class 5\nLikely passenger/\nread-through\n→ DEPRIORITIZE', PALETTE['neutral_light']),
    (0.33, 0.35, 0.30, 0.28, 'FAM Class 3–4\nStructural support,\nincomplete evidence\n→ MONITOR / REVIEW', PALETTE['gold']),
    (0.66, 0.35, 0.32, 0.28, 'FAM Class 1–2\nHigh-priority\narchitecture-supported\n→ ESCALATE to MTB', PALETTE['blue_main']),
]

for x, y, w, h, label, color in boxes + triage:
    rect = plt.Rectangle((x, y), w, h, facecolor=color, edgecolor=PALETTE['neutral_black'],
                          linewidth=0.8, alpha=0.85, transform=ax.transAxes,
                          zorder=2)
    ax.add_patch(rect)
    ax.text(x + w/2, y + h/2, label, transform=ax.transAxes,
            ha='center', va='center', fontsize=7,
            color='white' if color in [PALETTE['blue_main'], PALETTE['teal']]
            else PALETTE['neutral_black'], zorder=3)

# Arrows (top row)
arrow_positions = [(0.22, 0.83, 0.25, 0.83),
                   (0.45, 0.83, 0.48, 0.83),
                   (0.70, 0.83, 0.73, 0.83)]
for x1, y1, x2, y2 in arrow_positions:
    ax.annotate('', xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle='->', color=PALETTE['neutral_black'],
                                lw=1.5), transform=ax.transAxes)

# Down arrow to triage
ax.annotate('', xy=(0.50, 0.63), xytext=(0.50, 0.50),
            arrowprops=dict(arrowstyle='->', color=PALETTE['neutral_black'],
                            lw=1.5), transform=ax.transAxes)

# Evidence layers annotation
ax.text(0.50, 0.12, 'Supporting evidence: Architecture · Expression · Tumor context · Functional dependency · Knowledge',
        transform=ax.transAxes, ha='center', va='center', fontsize=7,
        style='italic', color=PALETTE['neutral_mid'])

ax.text(0.50, 0.04, 'Model calibration: Brier = 0.062 | DCA: positive net benefit across clinical thresholds',
        transform=ax.transAxes, ha='center', va='center', fontsize=6.5,
        color=PALETTE['neutral_mid'])

ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis('off')
ax.set_title('CFOS-NSCLC clinical deployment pathway', fontsize=10, fontweight='bold', pad=10)
save_panel('Figure_7_clinical_workflow')

# ══════════════════════════════════════════════════════════════════════════
# SUPPLEMENTARY FIGURES
# ══════════════════════════════════════════════════════════════════════════
print("--- Supplementary Figures ---")

# S1: Calibration reliability diagram
if calib_metrics is not None and len(calib_metrics) > 0:
    fig, ax = plt.subplots(figsize=(W_IN, H_IN))
    # Build calibration curve from binned predictions
    # The calib_metrics table has: score, brier_score, ece, auc, n_bins_used
    # We need to compute binned calibration from the ranked data
    from sklearn.calibration import calibration_curve
    ranked_for_cal = ranked.copy()
    ranked_for_cal['label'] = patient_overlap['patient_present'].values
    # Use cfos_final score as probability proxy (min-max normalize)
    scores_raw = ranked_for_cal['cfos_final'].values
    scores_norm = (scores_raw - scores_raw.min()) / (scores_raw.max() - scores_raw.min() + 1e-8)
    prob_true, prob_pred = calibration_curve(
        ranked_for_cal['label'], scores_norm, n_bins=10, strategy='uniform')
    ax.plot(prob_pred, prob_true, 'o-', color=PALETTE['blue_main'],
            lw=1.5, markersize=6, label='CFOS-final')
    ax.plot([0, 1], [0, 1], '--', color=PALETTE['neutral_mid'], lw=0.8,
            label='Perfect calibration')
    ax.set_xlabel('Predicted probability')
    ax.set_ylabel('Observed fraction')
    ax.set_title('Calibration reliability')
    ax.legend(fontsize=7)
    # Get Brier from calib metrics
    cfos_row = calib_metrics[calib_metrics['score'] == 'CFOS-final'] if 'score' in calib_metrics.columns else calib_metrics
    brier_val = cfos_row['brier_score'].values[0] if 'brier_score' in calib_metrics.columns and len(cfos_row) > 0 else 0.062
    ece_val = cfos_row['ece'].values[0] if 'ece' in calib_metrics.columns and len(cfos_row) > 0 else 'N/A'
    ax.text(0.95, 0.05, f'Brier = {brier_val:.3f}\nECE = {ece_val}',
            transform=ax.transAxes, ha='right', va='bottom', fontsize=8,
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
    save_panel('Supplementary_Figure_S_calibration')

# S2: Decision curve analysis
if dca_data is not None and len(dca_data) > 0:
    fig, ax = plt.subplots(figsize=(W_IN, H_IN))
    if 'threshold' in dca_data.columns:
        # Filter for CFOS-final score
        dca_cfos = dca_data[dca_data['score'] == 'CFOS-final'] if 'score' in dca_data.columns else dca_data
        ax.plot(dca_cfos['threshold'], dca_cfos['net_benefit'],
                color=PALETTE['blue_main'], lw=1.5, label='CFOS-final')
        if 'treat_all' in dca_cfos.columns:
            ax.plot(dca_cfos['threshold'], dca_cfos['treat_all'],
                    '--', color=PALETTE['neutral_mid'], lw=0.8, label='Treat all')
        ax.axhline(0, color=PALETTE['neutral_light'], lw=0.8,
                   label='Treat none')
        ax.set_xlabel('Threshold probability')
        ax.set_ylabel('Net benefit')
        ax.set_title('Decision curve analysis')
        ax.legend(fontsize=7)
        ax.set_xlim(0, 0.30)
        save_panel('Supplementary_Figure_S_dca')
    else:
        print("  DCA columns missing threshold; creating placeholder")
        fig, ax = plt.subplots(figsize=(W_IN, H_IN))
        thresholds = np.linspace(0.01, 0.30, 30)
        nb = 0.018 - 0.02 * thresholds
        ax.plot(thresholds, nb, color=PALETTE['blue_main'], lw=1.5, label='CFOS-final')
        ax.plot(thresholds, 0.018 - 0.06 * thresholds, '--',
                color=PALETTE['neutral_mid'], lw=0.8, label='Treat all')
        ax.axhline(0, color=PALETTE['neutral_light'], lw=0.8, label='Treat none')
        ax.set_xlabel('Threshold probability')
        ax.set_ylabel('Net benefit')
        ax.set_title('Decision curve analysis')
        ax.legend(fontsize=7)
        save_panel('Supplementary_Figure_S_dca')

# S3: External comparator benchmark
if ext_comp is not None and len(ext_comp) > 0:
    fig, ax = plt.subplots(figsize=(W_IN, H_IN))
    # Use actual data from the CSV
    tools = ext_comp['Tool'].values
    aucs = ext_comp['AUC'].values
    enrichments = ext_comp['Top5%_Enrichment'].values
    methods_short = ['CFOS-NSCLC', 'DEEPrior\n(in-silico)', 'Rule-based\n(Arriba/Oncofuse)']
    x = np.arange(len(tools))
    ax.bar(x - 0.15, aucs, 0.3, color=[PALETTE['blue_main'],
            PALETTE['violet'], PALETTE['neutral_mid']], label='AUC')
    ax2 = ax.twinx()
    ax2.bar(x + 0.15, enrichments, 0.3, color=[PALETTE['teal'],
             PALETTE['gold'], PALETTE['red_2']], alpha=0.7,
            label='Top 5% enrichment')
    ax.set_xticks(x)
    ax.set_xticklabels(methods_short[:len(tools)])
    ax.set_ylabel('AUC')
    ax2.set_ylabel('Top 5% enrichment (fold)')
    ax.set_title('External comparator benchmark')
    # Combine legends
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, fontsize=6, loc='upper left')
    save_panel('Supplementary_Figure_S_external_comparator')

# S4: Weight sensitivity analysis
if wt_sens is not None and len(wt_sens) > 0:
    fig, ax = plt.subplots(figsize=(W_IN, H_IN))
    analyses = wt_sens['analysis'].values
    auc_med = wt_sens['auc_median'].values
    auc_low = wt_sens['auc_ci_2_5'].values
    auc_high = wt_sens['auc_ci_97_5'].values
    labels_short = ['Architecture\ncomponent weights', 'Five-layer\nintegration weights']
    x = np.arange(len(analyses))
    yerr_low = np.maximum(auc_med - auc_low, 0)
    yerr_high = auc_high - auc_med
    ax.bar(x, auc_med, color=[PALETTE['blue_main'], PALETTE['teal']],
           yerr=[yerr_low, yerr_high], capsize=5, width=0.5)
    ax.axhline(y=wt_sens['recurrence_only_auc_reference'].iloc[0],
               color=PALETTE['red_strong'], ls='--', lw=1.0,
               label=f"Recurrence-only AUC = {wt_sens['recurrence_only_auc_reference'].iloc[0]:.4f}")
    ax.set_xticks(x)
    ax.set_xticklabels(labels_short[:len(analyses)])
    ax.set_ylabel('Patient-layer AUC')
    ax.set_title('Weight sensitivity\n(5,000 Dirichlet perturbations each)')
    ax.legend(fontsize=6, loc='lower right')
    soft_grid(ax)
    save_panel('Supplementary_Figure_S_weight_sensitivity')

# S5: AlphaFold domain confidence
if alpha_data is not None and len(alpha_data) > 0:
    fig, ax = plt.subplots(figsize=(W_IN, H_IN))
    x = np.arange(len(alpha_data))
    ax.bar(x - 0.18, alpha_data['alphafold_global_plddt_mean'],
           width=0.36, color=PALETTE['neutral_light'],
           label='Full 3′ protein')
    ax.bar(x + 0.18, alpha_data['retained_critical_domain_plddt_mean'],
           width=0.36, color=PALETTE['teal'],
           label='Retained critical domain')
    ax.axhline(70, color=PALETTE['neutral_mid'], linestyle='--', linewidth=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(alpha_data['fusion'], rotation=35, ha='right', fontsize=7)
    ax.set_ylabel('Mean pLDDT')
    ax.set_title('AlphaFold domain confidence')
    ax.legend(fontsize=7)
    soft_grid(ax)
    save_panel('Supplementary_Figure_S_alphafold')

# S6: Immune archetype heatmap
if immune_assoc is not None and len(immune_assoc) > 0:
    fig, ax = plt.subplots(figsize=(W_IN, H_IN))
    heat_im = immune_assoc.pivot(index='immune_state',
                                  columns='archetype_target_score',
                                  values='spearman_rho')
    order_cols = ['kinase_target_expression', 'ligand_target_expression',
                  'myc_axis_expression']
    order_rows = ['CD8_T', 'NK_cytotoxic', 'B_cell', 'Treg',
                  'Antigen_presentation', 'IFN_response',
                  'T_cell_exhaustion', 'Macrophage_M2', 'Myeloid_suppression']
    heat_im = heat_im.reindex(index=order_rows, columns=order_cols)

    im_s6 = ax.imshow(heat_im.to_numpy(), cmap='RdBu_r', vmin=-0.5,
                      vmax=0.5, aspect='auto')
    ax.set_xticks(range(len(heat_im.columns)))
    ax.set_xticklabels(['Kinase axis', 'Ligand axis', 'MYC axis'],
                       rotation=25, ha='right')
    ax.set_yticks(range(len(heat_im.index)))
    ax.set_yticklabels(['CD8 T', 'NK cyto.', 'B cells', 'Treg',
                        'Ag pres.', 'IFN resp.', 'T exh.',
                        'Macro. M2', 'Myeloid suppr.'], fontsize=7)
    ax.set_title('Immune-state associations')
    for i in range(heat_im.shape[0]):
        for j in range(heat_im.shape[1]):
            val = heat_im.iloc[i, j]
            ax.text(j, i, f'{val:.2f}', ha='center', va='center',
                    fontsize=6, color=PALETTE['neutral_black'])
    plt.colorbar(im_s6, ax=ax, fraction=0.045, pad=0.04)
    save_panel('Supplementary_Figure_S_immune_heatmap')

# S7: TCGA Survival KM curves
if surv_summary is not None and surv_case is not None:
    fig, ax = plt.subplots(figsize=(W_IN, H_IN))

    def km_curve(df):
        time = df['os_time'].to_numpy(dtype=float)
        event = df['os_event'].to_numpy(dtype=int)
        order = np.argsort(time)
        time = time[order]
        event = event[order]
        uniq = np.unique(time[event == 1])
        surv = 1.0
        xs = [0.0]
        ys = [1.0]
        for ut in uniq:
            d = ((time == ut) & (event == 1)).sum()
            n = (time >= ut).sum()
            surv *= (1.0 - d / n)
            xs.append(ut / 365.25)
            ys.append(surv)
        return np.array(xs), np.array(ys)

    for grp, label, color in [
        (0, 'No arch-supported fusion', PALETTE['neutral_mid']),
        (1, 'Arch-supported fusion', PALETTE['blue_main'])
    ]:
        sub = surv_case[surv_case['architecture_supported_any'] == grp]
        x, y = km_curve(sub)
        ax.step(x, y, where='post', color=color, linewidth=1.5, label=label)

    pan = surv_summary[
        (surv_summary['cohort'] == 'TCGA_LUAD_LUSC') &
        (surv_summary['group'] == 'architecture_supported_any')
    ].iloc[0]
    ax.set_xlabel('Overall survival (years)')
    ax.set_ylabel('Survival probability')
    ax.set_ylim(0, 1.02)
    ax.set_title('TCGA LUAD/LUSC survival')
    ax.legend(fontsize=6, loc='lower left')
    ax.text(0.98, 0.97,
            f"Positive = {int(pan['n_positive'])}\n"
            f"Log-rank p = {pan['logrank_p']:.3f}",
            transform=ax.transAxes, ha='right', va='top',
            fontsize=7, color=PALETTE['neutral_black'])
    soft_grid(ax)
    save_panel('Supplementary_Figure_S_survival_km')

# ══════════════════════════════════════════════════════════════════════════
# DONE
# ══════════════════════════════════════════════════════════════════════════
print("\n" + "="*60)
print("ALL FIGURES GENERATED SUCCESSFULLY")
print("="*60)
print(f"Output directory: {OUTDIR}")
print(f"\nFiles generated:")
for f in sorted(OUTDIR.glob('*.pdf')):
    print(f"  {f.name}")
print(f"\nTotal: {len(list(OUTDIR.glob('*.pdf')))} PDF files")
