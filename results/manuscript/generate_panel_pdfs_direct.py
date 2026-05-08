from pathlib import Path
import textwrap
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt

BASE = Path('/Users/huangjianhuang/Desktop/非小细胞肺癌/cfos-nsclc')
OUT = BASE / 'results' / 'manuscript' / 'nature_ordered_assets' / 'figures' / 'panel_pdfs_direct'
OUT.mkdir(parents=True, exist_ok=True)

def cm_to_inch(x):
    return x / 2.54

W_CM = 4.0
H_CM = 4.0

PALETTE = {
    'blue_main': '#3E6FA8','blue_secondary': '#7FA7D6','green_2': '#A8D5BA','red_2': '#E6B7AE',
    'red_strong': '#B45C4A','neutral_light': '#DDDDDD','neutral_mid': '#8A8A8A','neutral_black': '#2D2D2D',
    'gold': '#D9B36C','teal': '#66A6A3','violet': '#A78BBE',
}
FAM_COLORS = {
    'Dimerization-driven kinase fusion': '#3E6FA8',
    'Domain-truncation/in-frame non-kinase fusion': '#66A6A3',
    'Promoter/kinase-activating fusion': '#A78BBE',
    'Ligand-retaining secreted fusion': '#9ECC9C',
    'Likely passenger/read-through fusion': '#BEBEBE',
}

mpl.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'DejaVu Sans', 'Liberation Sans'],
    'svg.fonttype': 'none',
    'pdf.fonttype': 42,
    'font.size': 8,
    'axes.titlesize': 7,
    'axes.labelsize': 8,
    'xtick.labelsize': 6,
    'ytick.labelsize': 6,
    'legend.fontsize': 6,
    'axes.spines.right': False,
    'axes.spines.top': False,
    'axes.linewidth': 0.8,
    'legend.frameon': False,
    'figure.facecolor': 'white',
    'axes.facecolor': '#FBFBFB',
})

def soft_grid(ax):
    ax.grid(axis='y', color='#E6E6E6', linewidth=0.7, zorder=0)

def wrap_y(ax, width=14):
    return

def save_panel(stem):
    plt.tight_layout(pad=0.5)
    plt.savefig(OUT / f'{stem}.pdf', bbox_inches='tight')
    plt.close()

def load(name):
    return pd.read_csv(BASE / 'results' / 'tables' / name, sep='\t')

ranked = load('cfos_ranked_with_fam.tsv')
patient_overlap = load('patient_layer_overlap.tsv')
patient_base = load('patient_rnaseq_caller_baseline_comparison.tsv')
source_hold = load('source_holdout_validation.tsv')
fam_overlap = load('fam_patient_overlap_enrichment.tsv')
phase = load('recurrence_architecture_phase_summary.tsv')
program_proj = load('architecture_program_projection_gse40419.tsv')
program_depmap = load('fusion_positive_expression_programs_depmap_lung.tsv')
neg = load('negative_biological_controls.tsv')
boot = load('bootstrap_ranking_stability.tsv')
known = load('known_driver_enrichment.tsv')
case = load('patient_rnaseq_case_study_support.tsv')
ret = load('retained_domain_mapping_key_fusions.tsv')
chimer = load('independent_chimerkb_validation.tsv')
overlook = load('overlooked_architecture_supported_candidates.tsv')
ablation = load('architecture_ablation.tsv')

# Figure 2 panels
fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
ax.hist(ranked['cfos_final'], bins=30, color='#D5DADF', alpha=0.95, label='All')
ax.hist(ranked.loc[ranked['A_structure'] >= 0.35, 'cfos_final'], bins=15, color='#5B8E7D', alpha=0.88, label='Arch-supported')
ax.set_xlabel('CFOS-final'); ax.set_ylabel('Count'); ax.set_title('Distribution'); soft_grid(ax); ax.legend()
save_panel('Figure2a')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
fam_counts = ranked['FAM'].value_counts().reindex(list(FAM_COLORS.keys()), fill_value=0)
ax.barh(fam_counts.index, fam_counts.values, color=[FAM_COLORS[k] for k in fam_counts.index])
ax.set_xlabel('Count'); ax.set_title('FAM composition'); wrap_y(ax, 14)
save_panel('Figure2b')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
top = patient_overlap.sort_values(['patient_present', 'cfos_final'], ascending=[False, False]).head(8)
ax.barh(top['fusion'], top['cfos_final'], color=[FAM_COLORS.get(x, PALETTE['neutral_mid']) for x in top['FAM']])
ax.invert_yaxis(); ax.set_xlabel('CFOS-final'); ax.set_title('Top-ranked fusions'); wrap_y(ax, 14)
save_panel('Figure2c')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
plot_df = ranked.sample(min(450, len(ranked)), random_state=1)
ax.scatter(plot_df['tumor_recurrence'], plot_df['A_structure'], s=14, c=plot_df['FAM'].map(FAM_COLORS).fillna(PALETTE['neutral_mid']), alpha=0.45, linewidths=0)
pp = patient_overlap[patient_overlap['patient_present'] == 1]
ax.scatter(pp['tumor_recurrence'], pp['A_structure'], s=20, facecolors='none', edgecolors=PALETTE['red_strong'], linewidths=0.9)
ax.axhline(0.35, ls='--', lw=0.8, color=PALETTE['neutral_mid']); ax.axvline(2, ls='--', lw=0.8, color=PALETTE['neutral_mid'])
ax.set_xlabel('Recurrence'); ax.set_ylabel('Architecture'); ax.set_title('Recurrence vs architecture')
save_panel('Figure2d')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
feature_means = pd.DataFrame({'All': ranked[['inframe','domain_kinase_retained','domain_dimerization_5p','dgidb_druggable']].mean().values,'Top 5%': ranked.nlargest(max(1,int(len(ranked)*0.05)), 'cfos_final')[['inframe','domain_kinase_retained','domain_dimerization_5p','dgidb_druggable']].mean().values,'Arch-supported': ranked[ranked['A_structure']>=0.35][['inframe','domain_kinase_retained','domain_dimerization_5p','dgidb_druggable']].mean().values}, index=['In-frame','Kinase',"5' dimer",'Druggable'])
feature_means.plot(kind='bar', ax=ax, color=[PALETTE['neutral_light'], PALETTE['blue_main'], PALETTE['teal']], width=0.8)
ax.set_ylabel('Fraction'); ax.set_title('Feature enrichment'); ax.tick_params(axis='x', rotation=45); soft_grid(ax)
save_panel('Figure2e')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
ov = overlook.head(8).sort_values('cfos_final')
ax.barh(ov['fusion'], ov['cfos_final'], color=PALETTE['teal'])
ax.invert_yaxis(); ax.set_xlabel('CFOS-final'); ax.set_title('Overlooked candidates'); wrap_y(ax, 13)
save_panel('Figure2f')

# Figure3
score_order = ['architecture-only', 'CFOS-final', 'recurrence-only', 'expression-only', 'dependency-only', 'knowledge-only']
labels = {'architecture-only':'Architecture only','CFOS-final':'CFOS-final','recurrence-only':'Recurrence only','expression-only':'Expression only','dependency-only':'Dependency only','knowledge-only':'Knowledge only'}
base5 = patient_base[patient_base['top_fraction'] == 0.05].copy().set_index('score').reindex(score_order).dropna(subset=['auc'])
bar_colors = [PALETTE['blue_main'], PALETTE['teal'], PALETTE['neutral_mid'], PALETTE['green_2'], PALETTE['violet'], PALETTE['red_2']][:len(base5)]

for metric, stem, ylab, ttl in [
    ('auc','Figure3a','AUC','Patient-layer AUC'),
    ('average_precision','Figure3b','Average precision','Average precision'),
    ('enrichment','Figure3c','Top 5% enrichment','Driver enrichment'),
]:
    fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
    ax.bar(range(len(base5)), base5[metric].values, color=bar_colors)
    ax.set_xticks(range(len(base5))); ax.set_xticklabels([labels[s] for s in base5.index], rotation=45, ha='right')
    ax.set_ylabel(ylab); ax.set_title(ttl); soft_grid(ax)
    if metric == 'auc': ax.set_ylim(0.45, 0.9)
    save_panel(stem)

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
sel = patient_base[patient_base['score'].isin(['architecture-only', 'CFOS-final', 'recurrence-only'])].copy()
for score, color in [('architecture-only', PALETTE['blue_main']), ('CFOS-final', PALETTE['teal']), ('recurrence-only', PALETTE['neutral_mid'])]:
    tmp = sel[sel['score'] == score].sort_values('top_fraction')
    ax.plot(tmp['top_fraction'] * 100, tmp['patient_recovered_in_top'], marker='o', color=color, lw=1.6, label=labels[score])
ax.set_xlabel('Top fraction (%)'); ax.set_ylabel('Recovered'); ax.set_title('Recovery curve'); ax.legend()
save_panel('Figure3d')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
sh = source_hold[(source_hold['validation_layer']=='FusionGDB_TCGA_LUAD_LUSC_patient_caller') & (source_hold['top_fraction']==0.05) & (source_hold['score'].isin(['CFOS-final','source-holdout:no-knowledge','source-holdout:no-patient-recurrence']))].drop_duplicates('score')
sh = sh.set_index('score').loc[['CFOS-final','source-holdout:no-knowledge','source-holdout:no-patient-recurrence']]
ax.bar([0,1,2], sh['auc'].values, color=[PALETTE['teal'],PALETTE['red_2'],PALETTE['violet']])
ax2 = ax.twinx(); ax2.plot([0,1,2], sh['enrichment'].values, color=PALETTE['neutral_black'], marker='o', lw=1.2)
ax.set_xticks([0,1,2]); ax.set_xticklabels(['CFOS-final','No knowledge','No patient recurrence'])
ax.set_ylabel('AUC'); ax2.set_ylabel('Enrichment'); ax.set_title('Strict source-holdout')
save_panel('Figure3e')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
ch = chimer[chimer['top_fraction']==0.05].drop_duplicates('score').set_index('score').loc[['architecture-gated-final','architecture-only','recurrence-only','knowledge-only']]
ax.bar(range(len(ch)), ch['top_positive_fraction'].values, color=[PALETTE['blue_main'],PALETTE['blue_secondary'],PALETTE['neutral_mid'],PALETTE['red_2']])
ax2 = ax.twinx(); ax2.plot(range(len(ch)), ch['auc'].values, color=PALETTE['neutral_black'], marker='o', lw=1.2)
ax.set_xticks(range(len(ch))); ax.set_xticklabels(['Arch-gated final','Architecture only','Recurrence only','Knowledge only'], rotation=45, ha='right')
ax.set_ylabel('Top 5% positives'); ax2.set_ylabel('AUC'); ax.set_title('Independent ChimerKB')
save_panel('Figure3f')

# Figure4
fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
abl = ablation.set_index('model').loc[['all','minus_expression','minus_dependency','minus_knowledge','minus_structure']]
ax.bar(range(len(abl)), abl['auc'].values, color=[PALETTE['blue_main'],PALETTE['green_2'],PALETTE['violet'],PALETTE['red_2'],PALETTE['red_strong']])
ax.set_xticks(range(len(abl))); ax.set_xticklabels(['Full','-Expr','-Dep','-Know','-Struct'], rotation=45, ha='right')
ax.set_ylim(0.65,1.05); ax.set_ylabel('AUC'); ax.set_title('Architecture ablation'); soft_grid(ax)
save_panel('Figure4a')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
fo = fam_overlap.sort_values('patient_fraction', ascending=True).copy()
ax.barh(fo['FAM'], fo['patient_fraction'], color=[FAM_COLORS.get(x, PALETTE['neutral_mid']) for x in fo['FAM']])
ax.set_xlabel('Patient fraction'); ax.set_title('FAM-level enrichment'); wrap_y(ax, 13)
save_panel('Figure4b')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
rk = ret.sort_values(['critical_domain_retained','cfos_final'], ascending=[False,False]).head(6)
ax.barh(rk['fusion'], rk['critical_domain_overlap_fraction'], color=[PALETTE['blue_main'] if int(x)==1 else PALETTE['red_2'] for x in rk['inframe']])
ax.set_xlabel('Domain overlap'); ax.invert_yaxis(); ax.set_title('Domain retention mapping'); wrap_y(ax, 12)
save_panel('Figure4c')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
sel_fusions = ['EML4--ALK','SLC34A2--ROS1','RLF--MYCL','NSD3--FGFR1','PVT1--MYC']
heat = patient_overlap.set_index('fusion').reindex(sel_fusions)[['A_structure','B_expression','C_tumor_specificity','D_functional','E_knowledge','cfos_final']].fillna(0)
im = ax.imshow(heat.values, aspect='auto', cmap='Blues', vmin=0, vmax=max(1.0, heat.values.max()))
ax.set_yticks(range(len(sel_fusions))); ax.set_yticklabels(sel_fusions)
ax.set_xticks(range(6)); ax.set_xticklabels(['A','B','C','D','E','CFOS'], rotation=45, ha='right')
ax.set_title('Feature decomposition'); plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
save_panel('Figure4d')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
# Use top-scoring fusions for stability display instead of file-order head rows.
boot2 = boot.sort_values('cfos_final', ascending=False).head(18).copy()
boot2['group'] = np.where(boot2['architecture_supported'], 'Arch-supported', 'Background')
for grp, color in [('Arch-supported', PALETTE['blue_main']), ('Background', PALETTE['neutral_mid'])]:
    tmp = boot2[boot2['group']==grp]
    ax.scatter(tmp['cfos_final'], tmp['top5pct_bootstrap_frequency'], s=20, alpha=0.8, color=color, label=grp)
ax.set_xlabel('CFOS-final'); ax.set_ylabel('Bootstrap freq.'); ax.set_title('Ranking stability'); ax.legend()
save_panel('Figure4e')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
show = case[case['fusion'].isin(['EML4--ALK','SLC34A2--ROS1','RLF--MYCL','NSD3--FGFR1'])].copy()
y = np.arange(len(show)); width = 0.38
ax.barh(y-width/2, show['patient_sample_n'].fillna(0).values, height=width, color=PALETTE['teal'], label='Samples')
ax.barh(y+width/2, show['patient_record_n'].fillna(0).values, height=width, color=PALETTE['gold'], label='Records')
ax.set_yticks(y); ax.set_yticklabels(show['fusion'])
ax.set_xlabel('Support count'); ax.set_title('Case evidence'); ax.legend()
save_panel('Figure4f')

# Figure5
phase_order = ['high recurrence / high architecture: canonical driver-like','low recurrence / high architecture: overlooked candidate','high recurrence / low architecture: recurrent artifact/passenger risk','low recurrence / low architecture: background passenger']
ph = phase.set_index('phase_class').loc[phase_order].reset_index()

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
coords = {phase_order[0]:(3.2,0.55), phase_order[1]:(1.0,0.55), phase_order[2]:(3.2,0.1), phase_order[3]:(1.0,0.1)}
for _, r in ph.iterrows():
    x, y = coords[r['phase_class']]
    ax.scatter(
        x,
        y,
        s=60+r['n_fusions']*0.8,
        color='#6A9FB5' if 'high architecture' in r['phase_class'] else '#C8B89D',
        alpha=0.82,
    )
    ax.text(x, y+0.06, f"n={int(r['n_fusions'])}\npatient={r['patient_overlap_fraction']:.3f}", ha='center', fontsize=7)
ax.axhline(0.35, ls='--', lw=0.8, color=PALETTE['neutral_mid']); ax.axvline(2, ls='--', lw=0.8, color=PALETTE['neutral_mid'])
ax.set_xlim(0,4.3); ax.set_ylim(0,0.8); ax.set_xticks([1.0,3.2]); ax.set_xticklabels(['Low recurrence','High recurrence'], rotation=45, ha='right')
ax.set_ylabel('Architecture'); ax.set_title('Phase diagram')
save_panel('Figure5a')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
ax.barh(ph['phase_class'], ph['patient_overlap_fraction'], color=['#6A9FB5','#7FB069','#D8A48F','#C8B89D'])
ax.set_xlabel('Patient fraction'); ax.set_title('Patient recoverability'); wrap_y(ax, 13)
save_panel('Figure5b')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
neg_counts = neg['negative_control_type'].value_counts()
ax.bar(range(len(neg_counts)), neg_counts.values, color=PALETTE['red_2'])
ax.set_xticks(range(len(neg_counts)))
ax.set_xticklabels([textwrap.fill(str(x), width=30, break_long_words=False) for x in neg_counts.index], rotation=45, ha='right')
ax.tick_params(axis='x', labelsize=5)
ax.set_ylabel('Count'); ax.set_title('Negative controls'); soft_grid(ax)
save_panel('Figure5c')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
neg_top = neg.sort_values(['tumor_recurrence','cfos_final'], ascending=[False,False]).head(8)
ax.barh(neg_top['fusion'], neg_top['tumor_recurrence'], color=PALETTE['neutral_mid'])
ax.invert_yaxis(); ax.set_xlabel('Recurrence'); ax.set_title('Low-architecture events'); wrap_y(ax, 13)
save_panel('Figure5d')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
score_comp = pd.DataFrame({'group':['Negative controls','Arch-supported','Patient-supported'],'score':[neg['cfos_final'].median(), ranked.loc[ranked['A_structure']>=0.35,'cfos_final'].median(), patient_overlap.loc[patient_overlap['patient_present']==1,'cfos_final'].median()]})
ax.bar(score_comp['group'], score_comp['score'], color=[PALETTE['red_2'],PALETTE['teal'],PALETTE['blue_main']])
ax.tick_params(axis='x', rotation=45)
ax.set_ylabel('Median CFOS'); ax.set_title('Biological plausibility'); soft_grid(ax)
save_panel('Figure5e')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
k5 = known[(known['top_frac']==0.05) & (known['score'].isin(['cfos_final','baseline_recurrence','baseline_expression','baseline_knowledge']))].copy()
maplab = {'cfos_final':'CFOS-final','baseline_recurrence':'Recurrence only','baseline_expression':'Expression only','baseline_knowledge':'Knowledge only'}
bars = ax.bar(range(len(k5)), k5['enrichment'].values, color=[PALETTE['teal'],PALETTE['neutral_mid'],PALETTE['green_2'],PALETTE['red_2']], edgecolor=PALETTE['neutral_black'], linewidth=0.4)
ax.set_xticks(range(len(k5))); ax.set_xticklabels([maplab[s] for s in k5['score']], rotation=45, ha='right')
for i, (bar, val) in enumerate(zip(bars, k5['enrichment'].values)):
    y = val + 0.15 if val > 0 else 0.15
    ax.text(bar.get_x() + bar.get_width() / 2, y, f'{val:.1f}', ha='center', va='bottom', fontsize=5)
ax.set_ylabel('Driver enrichment'); ax.set_title('Known-driver check'); soft_grid(ax)
save_panel('Figure5f')

# Figure6
fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
piv = program_proj.pivot(index='archetype_target_score', columns='program', values='spearman_rho').loc[['kinase_target_expression','ligand_target_expression','myc_axis_expression']]
im = ax.imshow(piv.values, cmap='coolwarm', vmin=-0.8, vmax=0.8, aspect='auto')
ax.set_yticks(range(len(piv.index))); ax.set_yticklabels(['Kinase target','Ligand/ERBB','MYC axis'])
ax.set_xticks(range(len(piv.columns)))
ax.set_xticklabels([textwrap.fill(str(x), width=30, break_long_words=False) for x in piv.columns], rotation=45, ha='right')
ax.tick_params(axis='x', labelsize=5)
ax.set_title('Patient-layer correlations'); plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
save_panel('Figure6a')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
pp = program_proj.sort_values('top_vs_rest_delta', key=lambda s: np.abs(s), ascending=False).head(5)
ax.barh(range(len(pp)), pp['top_vs_rest_delta'].values, color=[PALETTE['blue_main'] if x>0 else PALETTE['red_strong'] for x in pp['top_vs_rest_delta']])
ax.set_yticks(range(len(pp))); ax.set_yticklabels([f"{a} | {b.replace('_expression','')}" for a,b in zip(pp['program'], pp['archetype_target_score'])], fontsize=4.5)
ax.set_xlabel('Top quartile - rest'); ax.set_title('Patient expression shift'); ax.invert_yaxis()
save_panel('Figure6b')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
dp = program_depmap.head(6)
ax.barh(range(len(dp)), dp['delta'].values, color=[PALETTE['blue_main'] if x>0 else PALETTE['red_strong'] for x in dp['delta']])
ax.set_yticks(range(len(dp))); ax.set_yticklabels([f'{a} | {b}' for a,b in zip(dp['fusion_positive_group'], dp['program'])])
ax.set_xlabel('Positive - negative'); ax.set_title('DepMap positive shift'); ax.invert_yaxis()
save_panel('Figure6c')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
selp = program_depmap[program_depmap['bh_fdr'] <= 0.1].copy().sort_values('cohens_d').head(6)
ax.scatter(selp['cohens_d'], range(len(selp)), s=24, c=[PALETTE['blue_main'] if x>0 else PALETTE['red_strong'] for x in selp['cohens_d']])
ax.axvline(0, color=PALETTE['neutral_mid'], ls='--', lw=0.8)
ax.set_yticks(range(len(selp))); ax.set_yticklabels([f'{a} | {b}' for a,b in zip(selp['fusion_positive_group'], selp['program'])])
ax.set_xlabel("Cohen's d"); ax.set_title('Effect sizes')
save_panel('Figure6d')

# Figure6e is generated directly from source table rows as a compact evidence heatmap.
fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
fig6e_df = case[case['fusion'].isin(['EML4--ALK', 'SLC34A2--ROS1', 'RLF--MYCL', 'NSD3--FGFR1', 'PVT1--MYC'])].copy()
fig6e_df['patient_sample_n'] = pd.to_numeric(fig6e_df['patient_sample_n'], errors='coerce').fillna(0)
fig6e_df['patient_record_n'] = pd.to_numeric(fig6e_df['patient_record_n'], errors='coerce').fillna(0)
fig6e_df['cfos_final'] = pd.to_numeric(fig6e_df['cfos_final'], errors='coerce').fillna(0)
fig6e_df = fig6e_df.sort_values(['patient_sample_n', 'patient_record_n', 'cfos_final'], ascending=[False, False, False]).reset_index(drop=True)

heat_df = fig6e_df[['fusion', 'patient_sample_n', 'patient_record_n', 'cfos_final']].copy()
heat_df = heat_df.set_index('fusion')
plot_mat = heat_df[['patient_sample_n', 'patient_record_n', 'cfos_final']].astype(float)
norm_mat = plot_mat.copy()
for col in norm_mat.columns:
    vmax = float(norm_mat[col].max())
    if vmax > 0:
        norm_mat[col] = norm_mat[col] / vmax
im = ax.imshow(norm_mat.values, cmap='Blues', vmin=0, vmax=1, aspect='auto')
ax.set_yticks(range(len(norm_mat.index)))
ax.set_yticklabels(norm_mat.index)
ax.set_xticks(range(len(norm_mat.columns)))
ax.set_xticklabels(['Patient samples', 'Patient records', 'CFOS-final'], rotation=45, ha='right')
ax.set_title('Case evidence matrix')
for i in range(norm_mat.shape[0]):
    for j, col in enumerate(norm_mat.columns):
        raw_val = plot_mat.iloc[i, j]
        label = f'{raw_val:.2f}' if col == 'cfos_final' else f'{int(raw_val)}'
        text_color = 'white' if norm_mat.iloc[i, j] > 0.55 else PALETTE['neutral_black']
        ax.text(j, i, label, ha='center', va='center', fontsize=6, color=text_color)
for spine in ax.spines.values():
    spine.set_visible(False)
ax.set_xticks(np.arange(-0.5, norm_mat.shape[1], 1), minor=True)
ax.set_yticks(np.arange(-0.5, norm_mat.shape[0], 1), minor=True)
ax.grid(which='minor', color='white', linestyle='-', linewidth=0.8)
ax.tick_params(which='minor', bottom=False, left=False)
plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
save_panel('Figure6e')

fig, ax = plt.subplots(figsize=(cm_to_inch(W_CM), cm_to_inch(H_CM)))
summary = pd.DataFrame({'Metric':['Patient caller AUC','Architecture-only AUC','Arch-gated top5 positives','Ligand-ERBB rho','MYC-EMT rho','EML4--ALK patient samples'],'Value':[0.694,0.829,30,0.716,0.458,5]})
ax.barh(summary['Metric'], summary['Value'], color=[PALETTE['teal'],PALETTE['blue_main'],PALETTE['blue_secondary'],PALETTE['gold'],PALETTE['violet'],PALETTE['red_strong']])
ax.set_title('Key signals'); wrap_y(ax, 14); ax.invert_yaxis()
save_panel('Figure6f')

print('done')
