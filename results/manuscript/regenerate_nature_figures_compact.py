from pathlib import Path
import textwrap
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt

BASE = Path('/Users/huangjianhuang/Desktop/非小细胞肺癌/cfos-nsclc')
OUTDIR = BASE / 'results' / 'manuscript' / 'nature_ordered_assets'
FIGDIR = OUTDIR / 'figures'
PANEL_PDF_DIR = FIGDIR / 'panel_pdfs'

PALETTE = {
    'blue_main': '#3E6FA8',
    'blue_secondary': '#7FA7D6',
    'green_2': '#A8D5BA',
    'red_2': '#E6B7AE',
    'red_strong': '#B45C4A',
    'neutral_light': '#DDDDDD',
    'neutral_mid': '#8A8A8A',
    'neutral_black': '#2D2D2D',
    'gold': '#D9B36C',
    'teal': '#66A6A3',
    'violet': '#A78BBE',
}

FAM_COLORS = {
    'Dimerization-driven kinase fusion': '#3E6FA8',
    'Domain-truncation/in-frame non-kinase fusion': '#66A6A3',
    'Promoter/kinase-activating fusion': '#A78BBE',
    'Ligand-retaining secreted fusion': '#9ECC9C',
    'Likely passenger/read-through fusion': '#BEBEBE',
}

PANEL_CM = 3.0
N_COLS = 3
N_ROWS = 2
LEFT_CM = 1.5
RIGHT_CM = 0.6
TOP_CM = 0.8
BOTTOM_CM = 1.0
WSPACE_CM = 0.8
HSPACE_CM = 0.8

FIG_W = LEFT_CM + RIGHT_CM + (N_COLS * PANEL_CM) + ((N_COLS - 1) * WSPACE_CM)
FIG_H = TOP_CM + BOTTOM_CM + (N_ROWS * PANEL_CM) + ((N_ROWS - 1) * HSPACE_CM)


def cm_to_inch(x):
    return x / 2.54


mpl.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'DejaVu Sans', 'Liberation Sans'],
    'svg.fonttype': 'none',
    'pdf.fonttype': 42,
    'font.size': 9,
    'axes.titlesize': 8,
    'axes.labelsize': 9,
    'xtick.labelsize': 7,
    'ytick.labelsize': 7,
    'legend.fontsize': 7,
    'axes.titleweight': 'bold',
    'axes.labelcolor': '#222222',
    'xtick.color': '#333333',
    'ytick.color': '#333333',
    'axes.spines.right': False,
    'axes.spines.top': False,
    'axes.linewidth': 0.8,
    'legend.frameon': False,
    'figure.facecolor': 'white',
    'axes.facecolor': '#FBFBFB',
})


def add_panel(ax, label):
    ax.text(-0.18, 1.08, label, transform=ax.transAxes, fontsize=10, fontweight='bold', va='bottom', ha='left')


def soft_grid(ax):
    ax.grid(axis='y', color='#E6E6E6', linewidth=0.7, zorder=0)


def wrap_ticklabels(ax, axis='y', width=16):
    if axis == 'y':
        labels = [textwrap.fill(t.get_text(), width=width, break_long_words=False) for t in ax.get_yticklabels()]
        ax.set_yticklabels(labels)
    else:
        labels = [textwrap.fill(t.get_text(), width=width, break_long_words=False) for t in ax.get_xticklabels()]
        ax.set_xticklabels(labels)


def compact_layout(fig):
    fig.subplots_adjust(
        left=LEFT_CM / FIG_W,
        right=1 - RIGHT_CM / FIG_W,
        top=1 - TOP_CM / FIG_H,
        bottom=BOTTOM_CM / FIG_H,
        wspace=WSPACE_CM / PANEL_CM,
        hspace=HSPACE_CM / PANEL_CM,
    )


def save(fig, stem):
    compact_layout(fig)
    FIGDIR.mkdir(parents=True, exist_ok=True)
    PANEL_PDF_DIR.mkdir(parents=True, exist_ok=True)

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for ax in fig.axes:
        labels = [t.get_text().strip().lower() for t in ax.texts if t.get_text().strip().lower() in {'a','b','c','d','e','f'}]
        if not labels:
            continue
        bbox = ax.get_tightbbox(renderer).expanded(1.04, 1.06)
        fig.savefig(PANEL_PDF_DIR / f'{stem}_{labels[0]}.pdf', bbox_inches=bbox.transformed(fig.dpi_scale_trans.inverted()))

    fig.savefig(FIGDIR / f'{stem}.png', dpi=600, bbox_inches='tight')
    fig.savefig(FIGDIR / f'{stem}.svg', bbox_inches='tight')
    fig.savefig(FIGDIR / f'{stem}.pdf', bbox_inches='tight')
    fig.savefig(FIGDIR / f'{stem}.tiff', dpi=600, bbox_inches='tight')
    plt.close(fig)


def load_table(name):
    return pd.read_csv(BASE / 'results' / 'tables' / name, sep='\t')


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

# Figure 2
fig, axes = plt.subplots(2, 3, figsize=(cm_to_inch(FIG_W), cm_to_inch(FIG_H)))
ax = axes[0, 0]
ax.hist(ranked['cfos_final'], bins=30, color=PALETTE['neutral_light'], alpha=0.95, label='All')
ax.hist(ranked.loc[ranked['A_structure'] >= 0.35, 'cfos_final'], bins=15, color=PALETTE['blue_secondary'], alpha=0.82, label='Arch-supported')
ax.set_xlabel('CFOS-final'); ax.set_ylabel('Count'); ax.set_title('Distribution'); soft_grid(ax); ax.legend(); add_panel(ax, 'a')

ax = axes[0, 1]
fam_counts = ranked['FAM'].value_counts().reindex(list(FAM_COLORS.keys()), fill_value=0)
ax.barh(fam_counts.index, fam_counts.values, color=[FAM_COLORS[k] for k in fam_counts.index])
ax.set_xlabel('Count'); ax.set_title('FAM composition'); wrap_ticklabels(ax, 'y', 14); add_panel(ax, 'b')

ax = axes[0, 2]
top = patient_overlap.sort_values(['patient_present', 'cfos_final'], ascending=[False, False]).head(8)
ax.barh(top['fusion'], top['cfos_final'], color=[FAM_COLORS.get(x, PALETTE['neutral_mid']) for x in top['FAM']])
ax.invert_yaxis(); ax.set_xlabel('CFOS-final'); ax.set_title('Top-ranked fusions'); wrap_ticklabels(ax, 'y', 14); add_panel(ax, 'c')

ax = axes[1, 0]
plot_df = ranked.sample(min(450, len(ranked)), random_state=1)
ax.scatter(plot_df['tumor_recurrence'], plot_df['A_structure'], s=14, c=plot_df['FAM'].map(FAM_COLORS).fillna(PALETTE['neutral_mid']), alpha=0.45, linewidths=0)
pp = patient_overlap[patient_overlap['patient_present'] == 1]
ax.scatter(pp['tumor_recurrence'], pp['A_structure'], s=20, facecolors='none', edgecolors=PALETTE['red_strong'], linewidths=0.9)
ax.axhline(0.35, ls='--', lw=0.8, color=PALETTE['neutral_mid']); ax.axvline(2, ls='--', lw=0.8, color=PALETTE['neutral_mid'])
ax.set_xlabel('Recurrence'); ax.set_ylabel('Architecture'); ax.set_title('Recurrence vs architecture'); add_panel(ax, 'd')

ax = axes[1, 1]
feature_means = pd.DataFrame({
    'All': ranked[['inframe', 'domain_kinase_retained', 'domain_dimerization_5p', 'dgidb_druggable']].mean().values,
    'Top 5%': ranked.nlargest(max(1, int(len(ranked) * 0.05)), 'cfos_final')[['inframe', 'domain_kinase_retained', 'domain_dimerization_5p', 'dgidb_druggable']].mean().values,
    'Arch-supported': ranked[ranked['A_structure'] >= 0.35][['inframe', 'domain_kinase_retained', 'domain_dimerization_5p', 'dgidb_druggable']].mean().values,
}, index=['In-frame', 'Kinase', "5' dimer", 'Druggable'])
feature_means.plot(kind='bar', ax=ax, color=[PALETTE['neutral_light'], PALETTE['blue_main'], PALETTE['teal']], width=0.8)
ax.set_ylabel('Fraction'); ax.set_title('Feature enrichment'); ax.tick_params(axis='x', rotation=45); soft_grid(ax); add_panel(ax, 'e')

ax = axes[1, 2]
ov = overlook.head(8).sort_values('cfos_final')
ax.barh(ov['fusion'], ov['cfos_final'], color=PALETTE['teal'])
ax.invert_yaxis(); ax.set_xlabel('CFOS-final'); ax.set_title('Overlooked candidates'); wrap_ticklabels(ax, 'y', 13); add_panel(ax, 'f')
save(fig, 'Figure2_atlas_landscape')

# Figure 3
fig, axes = plt.subplots(2, 3, figsize=(cm_to_inch(FIG_W), cm_to_inch(FIG_H)))
score_order = ['architecture-only', 'CFOS-final', 'recurrence-only', 'expression-only', 'dependency-only', 'knowledge-only']
labels = {'architecture-only':'Architecture only','CFOS-final':'CFOS-final','recurrence-only':'Recurrence only','expression-only':'Expression only','dependency-only':'Dependency only','knowledge-only':'Knowledge only'}
base5 = patient_base[patient_base['top_fraction'] == 0.05].copy().set_index('score').reindex(score_order).dropna(subset=['auc'])
bar_colors = [PALETTE['blue_main'], PALETTE['teal'], PALETTE['neutral_mid'], PALETTE['green_2'], PALETTE['violet'], PALETTE['red_2']][:len(base5)]

ax = axes[0, 0]
ax.bar(range(len(base5)), base5['auc'].values, color=bar_colors)
ax.set_xticks(range(len(base5))); ax.set_xticklabels([textwrap.fill(labels[s], 10) for s in base5.index], rotation=45, ha='right')
ax.set_ylim(0.45, 0.9); ax.set_ylabel('AUC'); ax.set_title('Patient-layer AUC'); soft_grid(ax); add_panel(ax, 'a')

ax = axes[0, 1]
ax.bar(range(len(base5)), base5['average_precision'].values, color=bar_colors)
ax.set_xticks(range(len(base5))); ax.set_xticklabels([textwrap.fill(labels[s], 10) for s in base5.index], rotation=45, ha='right')
ax.set_ylabel('Average precision'); ax.set_title('Average precision'); soft_grid(ax); add_panel(ax, 'b')

ax = axes[0, 2]
ax.bar(range(len(base5)), base5['enrichment'].values, color=bar_colors)
ax.set_xticks(range(len(base5))); ax.set_xticklabels([textwrap.fill(labels[s], 10) for s in base5.index], rotation=45, ha='right')
ax.set_ylabel('Top 5% enrichment'); ax.set_title('Driver enrichment'); soft_grid(ax); add_panel(ax, 'c')

ax = axes[1, 0]
sel = patient_base[patient_base['score'].isin(['architecture-only', 'CFOS-final', 'recurrence-only'])].copy()
for score, color in [('architecture-only', PALETTE['blue_main']), ('CFOS-final', PALETTE['teal']), ('recurrence-only', PALETTE['neutral_mid'])]:
    tmp = sel[sel['score'] == score].sort_values('top_fraction')
    ax.plot(tmp['top_fraction'] * 100, tmp['patient_recovered_in_top'], marker='o', color=color, lw=1.6, label=labels[score])
ax.set_xlabel('Top fraction (%)'); ax.set_ylabel('Recovered'); ax.set_title('Recovery curve'); ax.legend(); add_panel(ax, 'd')

ax = axes[1, 1]
sh = source_hold[(source_hold['validation_layer'] == 'FusionGDB_TCGA_LUAD_LUSC_patient_caller') & (source_hold['top_fraction'] == 0.05) & (source_hold['score'].isin(['CFOS-final', 'source-holdout:no-knowledge', 'source-holdout:no-patient-recurrence']))].drop_duplicates('score')
sh = sh.set_index('score').loc[['CFOS-final', 'source-holdout:no-knowledge', 'source-holdout:no-patient-recurrence']]
ax.bar([0, 1, 2], sh['auc'].values, color=[PALETTE['teal'], PALETTE['red_2'], PALETTE['violet']])
ax2 = ax.twinx(); ax2.plot([0, 1, 2], sh['enrichment'].values, color=PALETTE['neutral_black'], marker='o', lw=1.2)
ax.set_xticks([0, 1, 2]); ax.set_xticklabels(['CFOS-final', 'No\nknowledge', 'No patient\nrecurrence'])
ax.set_ylabel('AUC'); ax2.set_ylabel('Enrichment'); ax.set_title('Strict source-holdout'); add_panel(ax, 'e')

ax = axes[1, 2]
ch = chimer[chimer['top_fraction'] == 0.05].drop_duplicates('score').set_index('score').loc[['architecture-gated-final', 'architecture-only', 'recurrence-only', 'knowledge-only']]
ax.bar(range(len(ch)), ch['top_positive_fraction'].values, color=[PALETTE['blue_main'], PALETTE['blue_secondary'], PALETTE['neutral_mid'], PALETTE['red_2']])
ax2 = ax.twinx(); ax2.plot(range(len(ch)), ch['auc'].values, color=PALETTE['neutral_black'], marker='o', lw=1.2)
ax.set_xticks(range(len(ch))); ax.set_xticklabels(['Arch-gated\nfinal', 'Architecture\nonly', 'Recurrence\nonly', 'Knowledge\nonly'], rotation=45, ha='right')
ax.set_ylabel('Top 5% positives'); ax2.set_ylabel('AUC'); ax.set_title('Independent ChimerKB'); add_panel(ax, 'f')
save(fig, 'Figure3_validation')

# Figure 4
fig, axes = plt.subplots(2, 3, figsize=(cm_to_inch(FIG_W), cm_to_inch(FIG_H)))
ax = axes[0, 0]
abl = ablation.set_index('model').loc[['all', 'minus_expression', 'minus_dependency', 'minus_knowledge', 'minus_structure']]
ax.bar(range(len(abl)), abl['auc'].values, color=[PALETTE['blue_main'], PALETTE['green_2'], PALETTE['violet'], PALETTE['red_2'], PALETTE['red_strong']])
ax.set_xticks(range(len(abl))); ax.set_xticklabels(['Full', '-Expr', '-Dep', '-Know', '-Struct'])
ax.set_ylim(0.65, 1.05); ax.set_ylabel('AUC'); ax.set_title('Architecture ablation'); soft_grid(ax); add_panel(ax, 'a')

ax = axes[0, 1]
fo = fam_overlap.sort_values('patient_fraction', ascending=True).copy()
ax.barh(fo['FAM'], fo['patient_fraction'], color=[FAM_COLORS.get(x, PALETTE['neutral_mid']) for x in fo['FAM']])
ax.set_xlabel('Patient fraction'); ax.set_title('FAM-level enrichment'); wrap_ticklabels(ax, 'y', 13); add_panel(ax, 'b')

ax = axes[0, 2]
rk = ret.sort_values(['critical_domain_retained', 'cfos_final'], ascending=[False, False]).head(6)
ax.barh(rk['fusion'], rk['critical_domain_overlap_fraction'], color=[PALETTE['blue_main'] if int(x) == 1 else PALETTE['red_2'] for x in rk['inframe']])
ax.set_xlabel('Domain overlap'); ax.invert_yaxis(); ax.set_title('Domain retention mapping'); wrap_ticklabels(ax, 'y', 12); add_panel(ax, 'c')

ax = axes[1, 0]
sel_fusions = ['EML4--ALK', 'SLC34A2--ROS1', 'RLF--MYCL', 'NSD3--FGFR1', 'PVT1--MYC']
heat = patient_overlap.set_index('fusion').reindex(sel_fusions)[['A_structure', 'B_expression', 'C_tumor_specificity', 'D_functional', 'E_knowledge', 'cfos_final']].fillna(0)
im = ax.imshow(heat.values, aspect='auto', cmap='Blues', vmin=0, vmax=max(1.0, heat.values.max()))
ax.set_yticks(range(len(sel_fusions))); ax.set_yticklabels([textwrap.fill(x, 12) for x in sel_fusions])
ax.set_xticks(range(6)); ax.set_xticklabels(['A', 'B', 'C', 'D', 'E', 'CFOS']); ax.set_title('Feature decomposition')
plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04); add_panel(ax, 'd')

ax = axes[1, 1]
boot2 = boot.head(18).copy(); boot2['group'] = np.where(boot2['architecture_supported'], 'Arch-supported', 'Background')
for grp, color in [('Arch-supported', PALETTE['blue_main']), ('Background', PALETTE['neutral_mid'])]:
    tmp = boot2[boot2['group'] == grp]
    ax.scatter(tmp['cfos_final'], tmp['top5pct_bootstrap_frequency'], s=20, alpha=0.8, color=color, label=grp)
ax.set_xlabel('CFOS-final'); ax.set_ylabel('Bootstrap freq.'); ax.set_title('Ranking stability'); ax.legend(); add_panel(ax, 'e')

ax = axes[1, 2]
show = case[case['fusion'].isin(['EML4--ALK', 'SLC34A2--ROS1', 'RLF--MYCL', 'NSD3--FGFR1'])].copy()
y = np.arange(len(show)); width = 0.38
ax.barh(y - width / 2, show['patient_sample_n'].fillna(0).values, height=width, color=PALETTE['teal'], label='Samples')
ax.barh(y + width / 2, show['patient_record_n'].fillna(0).values, height=width, color=PALETTE['gold'], label='Records')
ax.set_yticks(y); ax.set_yticklabels([textwrap.fill(v, 12) for v in show['fusion']])
ax.set_xlabel('Support count'); ax.set_title('Case evidence'); ax.legend(); add_panel(ax, 'f')
save(fig, 'Figure4_mechanism')

# Figure 5
fig, axes = plt.subplots(2, 3, figsize=(cm_to_inch(FIG_W), cm_to_inch(FIG_H)))
phase_order = [
    'high recurrence / high architecture: canonical driver-like',
    'low recurrence / high architecture: overlooked candidate',
    'high recurrence / low architecture: recurrent artifact/passenger risk',
    'low recurrence / low architecture: background passenger',
]
ph = phase.set_index('phase_class').loc[phase_order].reset_index()

ax = axes[0, 0]
coords = {phase_order[0]: (3.2, 0.55), phase_order[1]: (1.0, 0.55), phase_order[2]: (3.2, 0.1), phase_order[3]: (1.0, 0.1)}
for _, r in ph.iterrows():
    x, y = coords[r['phase_class']]
    ax.scatter(x, y, s=60 + r['n_fusions'] * 0.8, color=PALETTE['blue_main'] if 'high architecture' in r['phase_class'] else PALETTE['neutral_mid'], alpha=0.72)
    ax.text(x, y + 0.06, f"n={int(r['n_fusions'])}\npatient={r['patient_overlap_fraction']:.3f}", ha='center', fontsize=7)
ax.axhline(0.35, ls='--', lw=0.8, color=PALETTE['neutral_mid']); ax.axvline(2, ls='--', lw=0.8, color=PALETTE['neutral_mid'])
ax.set_xlim(0, 4.3); ax.set_ylim(0, 0.8); ax.set_xticks([1.0, 3.2]); ax.set_xticklabels(['Low recurrence', 'High recurrence'])
ax.set_ylabel('Architecture'); ax.set_title('Phase diagram'); add_panel(ax, 'a')

ax = axes[0, 1]
ax.barh(ph['phase_class'], ph['patient_overlap_fraction'], color=[PALETTE['blue_main'], PALETTE['teal'], PALETTE['red_2'], PALETTE['neutral_mid']])
ax.set_xlabel('Patient fraction'); ax.set_title('Patient recoverability'); wrap_ticklabels(ax, 'y', 13); add_panel(ax, 'b')

ax = axes[0, 2]
neg_counts = neg['negative_control_type'].value_counts()
ax.bar(range(len(neg_counts)), neg_counts.values, color=PALETTE['red_2'])
ax.set_xticks(range(len(neg_counts))); ax.set_xticklabels([textwrap.fill(x, 12) for x in neg_counts.index], rotation=45, ha='right')
ax.set_ylabel('Count'); ax.set_title('Negative controls'); soft_grid(ax); add_panel(ax, 'c')

ax = axes[1, 0]
neg_top = neg.sort_values(['tumor_recurrence', 'cfos_final'], ascending=[False, False]).head(8)
ax.barh(neg_top['fusion'], neg_top['tumor_recurrence'], color=PALETTE['neutral_mid'])
ax.invert_yaxis(); ax.set_xlabel('Recurrence'); ax.set_title('Low-architecture events'); wrap_ticklabels(ax, 'y', 13); add_panel(ax, 'd')

ax = axes[1, 1]
score_comp = pd.DataFrame({'group': ['Negative\ncontrols', 'Arch-\nsupported', 'Patient-\nsupported'], 'score': [neg['cfos_final'].median(), ranked.loc[ranked['A_structure'] >= 0.35, 'cfos_final'].median(), patient_overlap.loc[patient_overlap['patient_present'] == 1, 'cfos_final'].median()]})
ax.bar(score_comp['group'], score_comp['score'], color=[PALETTE['red_2'], PALETTE['teal'], PALETTE['blue_main']])
ax.set_ylabel('Median CFOS'); ax.set_title('Biological plausibility'); soft_grid(ax); add_panel(ax, 'e')

ax = axes[1, 2]
k5 = known[(known['top_frac'] == 0.05) & (known['score'].isin(['cfos_final', 'baseline_recurrence', 'baseline_expression', 'baseline_knowledge']))].copy()
maplab = {'cfos_final': 'CFOS-final', 'baseline_recurrence': 'Recurrence only', 'baseline_expression': 'Expression only', 'baseline_knowledge': 'Knowledge only'}
ax.bar(range(len(k5)), k5['enrichment'].values, color=[PALETTE['teal'], PALETTE['neutral_mid'], PALETTE['green_2'], PALETTE['red_2']])
ax.set_xticks(range(len(k5))); ax.set_xticklabels([textwrap.fill(maplab[s], 10) for s in k5['score']], rotation=45, ha='right')
ax.set_ylabel('Driver enrichment'); ax.set_title('Known-driver check'); soft_grid(ax); add_panel(ax, 'f')
save(fig, 'Figure5_phase_controls')

# Figure 6
fig, axes = plt.subplots(2, 3, figsize=(cm_to_inch(FIG_W), cm_to_inch(FIG_H)))
ax = axes[0, 0]
piv = program_proj.pivot(index='archetype_target_score', columns='program', values='spearman_rho').loc[['kinase_target_expression', 'ligand_target_expression', 'myc_axis_expression']]
im = ax.imshow(piv.values, cmap='coolwarm', vmin=-0.8, vmax=0.8, aspect='auto')
ax.set_yticks(range(len(piv.index))); ax.set_yticklabels(['Kinase target', 'Ligand/ERBB', 'MYC axis'])
ax.set_xticks(range(len(piv.columns))); ax.set_xticklabels([textwrap.fill(x, 10) for x in piv.columns], rotation=45, ha='right')
ax.set_title('Patient-layer correlations'); plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04); add_panel(ax, 'a')

ax = axes[0, 1]
pp = program_proj.sort_values('top_vs_rest_delta', key=lambda s: np.abs(s), ascending=False).head(5)
ax.barh(range(len(pp)), pp['top_vs_rest_delta'].values, color=[PALETTE['blue_main'] if x > 0 else PALETTE['red_strong'] for x in pp['top_vs_rest_delta']])
ax.set_yticks(range(len(pp))); ax.set_yticklabels([textwrap.fill(f"{a} | {b.replace('_expression', '')}", 12) for a, b in zip(pp['program'], pp['archetype_target_score'])])
ax.set_xlabel('Top quartile - rest'); ax.set_title('Patient expression shift'); ax.invert_yaxis(); add_panel(ax, 'b')

ax = axes[0, 2]
dp = program_depmap.head(6)
ax.barh(range(len(dp)), dp['delta'].values, color=[PALETTE['blue_main'] if x > 0 else PALETTE['red_strong'] for x in dp['delta']])
ax.set_yticks(range(len(dp))); ax.set_yticklabels([textwrap.fill(f'{a} | {b}', 11) for a, b in zip(dp['fusion_positive_group'], dp['program'])])
ax.set_xlabel('Positive - negative'); ax.set_title('DepMap positive shift'); ax.invert_yaxis(); add_panel(ax, 'c')

ax = axes[1, 0]
selp = program_depmap[program_depmap['bh_fdr'] <= 0.1].copy().sort_values('cohens_d').head(6)
ax.scatter(selp['cohens_d'], range(len(selp)), s=24, c=[PALETTE['blue_main'] if x > 0 else PALETTE['red_strong'] for x in selp['cohens_d']])
ax.axvline(0, color=PALETTE['neutral_mid'], ls='--', lw=0.8)
ax.set_yticks(range(len(selp))); ax.set_yticklabels([textwrap.fill(f'{a} | {b}', 11) for a, b in zip(selp['fusion_positive_group'], selp['program'])])
ax.set_xlabel("Cohen's d"); ax.set_title('Effect sizes'); add_panel(ax, 'd')

ax = axes[1, 1]
case2 = case[case['fusion'].isin(['EML4--ALK', 'SLC34A2--ROS1', 'RLF--MYCL', 'NSD3--FGFR1', 'PVT1--MYC'])].copy()
ax.scatter(case2['patient_sample_n'].fillna(0), case2['patient_record_n'].fillna(0), s=np.maximum(case2['cfos_final'] * 90, 20), c=[FAM_COLORS.get(x, PALETTE['neutral_mid']) for x in case2['FAM']], edgecolors='white', linewidths=0.4)
for _, r in case2.iterrows():
    ax.text(float(r['patient_sample_n']) + 0.04, float(r['patient_record_n']) + 0.35, textwrap.fill(r['fusion'], 11), fontsize=7)
ax.set_xlabel('Patient samples'); ax.set_ylabel('Patient records'); ax.set_title('Case map'); ax.tick_params(axis='x', rotation=45); add_panel(ax, 'e')

ax = axes[1, 2]
summary = pd.DataFrame({'Metric': ['Patient caller AUC', 'Architecture-only AUC', 'Arch-gated top5 positives', 'Ligand-ERBB rho', 'MYC-EMT rho', 'EML4--ALK patient samples'], 'Value': [0.694, 0.829, 30, 0.716, 0.458, 5]})
ax.barh(summary['Metric'], summary['Value'], color=[PALETTE['teal'], PALETTE['blue_main'], PALETTE['blue_secondary'], PALETTE['gold'], PALETTE['violet'], PALETTE['red_strong']])
ax.set_title('Key signals'); wrap_ticklabels(ax, 'y', 14); ax.invert_yaxis(); add_panel(ax, 'f')
save(fig, 'Figure6_programs')

print('Done: regenerated Figure2-6 in PNG/SVG/PDF/TIFF + panel PDFs')
