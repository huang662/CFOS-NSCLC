"""
Known-Driver Removal Sensitivity Analysis
==========================================
回答审稿人关切: CFOS 的 AUC 是否仅由恢复已知 driver (EML4-ALK, ROS1, RET等) 驱动?
如果移除所有 9 个已知实验验证 driver 后，CFOS 是否仍能区分 patient-supported vs non-patient fusions?

This is a critical robustness check for npj PO submission.
"""

import pandas as pd
import numpy as np
from sklearn.metrics import roc_auc_score, average_precision_score
import json
import os

print("=" * 70)
print("KNOWN-DRIVER REMOVAL SENSITIVITY ANALYSIS")
print("=" * 70)

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# ============================================================
# 1. Load data
# ============================================================
cfos = pd.read_csv(f'{BASE}/results/tables/cfos_ranked.tsv', sep='\t')
patient_raw = pd.read_csv(f'{BASE}/data/external/tumorfusions/manual/FusionGDB_ORF_analyzed_with_breakpoints.txt', 
                          sep='\t', header=None)

patient_raw.columns = [f'col{i}' for i in range(len(patient_raw.columns))]
tcga_mask = patient_raw['col4'] == 'TCGA'
lung_mask = patient_raw['col6'].isin(['LUAD', 'LUSC'])
patient_tcga_lung = patient_raw[tcga_mask & lung_mask]

def extract_pair(row):
    try:
        g5 = str(row['col8']).strip()
        g3 = str(row['col12']).strip()
        if g5 and g3 and g5 != '.' and g3 != '.':
            return tuple(sorted([g5, g3]))
    except:
        pass
    return None

patient_pairs = set(patient_tcga_lung.apply(extract_pair, axis=1).dropna())
print(f"\n[1] DATA LOADED")
print(f"    CFOS ranked: {len(cfos)}")
print(f"    Patient unique pairs: {len(patient_pairs)}")

# ============================================================
# 2. Define known drivers (independent experimental validation)
# ============================================================
KNOWN_DRIVERS = {
    ('EML4', 'ALK'): 'Ba/F3; xenograft; FDA-approved',
    ('SLC34A2', 'ROS1'): 'Ba/F3; xenograft; FDA-approved',
    ('CD74', 'ROS1'): 'Ba/F3; clinical',
    ('KIF5B', 'RET'): 'Ba/F3; FDA-approved',
    ('CCDC6', 'RET'): 'Ba/F3; FDA-approved',
    ('NCOA4', 'RET'): 'Ba/F3; clinical',
    ('FGFR3', 'TACC3'): 'Ba/F3; cell transformation',
    ('TPM3', 'NTRK1'): 'Ba/F3; FDA-approved',
    ('LMNA', 'NTRK1'): 'Ba/F3; FDA-approved',
    ('RLF', 'MYCL'): 'CRISPR GEMM (Ciampricotti et al. 2021)',
}

def fusion_to_pair(fusion_str):
    """Extract (gene5, gene3) from fusion string, sorted for canonical form."""
    try:
        parts = str(fusion_str).split('--')
        if len(parts) == 2:
            return tuple(sorted([p.strip().upper() for p in parts]))
    except:
        pass
    return None

# Use gene5/gene3 columns directly when available (more robust)
if 'gene5' in cfos.columns and 'gene3' in cfos.columns:
    cfos['pair'] = cfos.apply(
        lambda r: tuple(sorted([str(r['gene5']).strip().upper(), str(r['gene3']).strip().upper()])), 
        axis=1
    )
else:
    cfos['pair'] = cfos['fusion'].apply(fusion_to_pair)

# Normalize known driver keys to uppercase + sorted
KNOWN_DRIVERS_NORMALIZED = {
    tuple(sorted([g5.upper(), g3.upper()])): ref 
    for (g5, g3), ref in KNOWN_DRIVERS.items()
}

cfos['is_known_driver'] = cfos['pair'].isin(KNOWN_DRIVERS_NORMALIZED)
cfos['in_patient'] = cfos['pair'].apply(
    lambda p: p in patient_pairs or (p[1], p[0]) in patient_pairs if p else False
)

n_known = cfos['is_known_driver'].sum()
n_patient_total = cfos['in_patient'].sum()
n_known_in_patient = cfos[cfos['is_known_driver']]['in_patient'].sum()

print(f"\n[2] KNOWN DRIVERS IN CFOS ATLAS")
print(f"    Total known drivers: {n_known}")
print(f"    Known drivers also in patient layer: {n_known_in_patient}/{n_known}")
print(f"    All patient-matching fusions: {n_patient_total}")
print(f"    Non-driver patient matches: {n_patient_total - n_known_in_patient}")

# Score column detection
score_col = None
for c in cfos.columns:
    if 'cfos_final' in c.lower():
        score_col = c
        break
if not score_col:
    for c in cfos.columns:
        if 'final' in c.lower() and 'score' in c.lower():
            score_col = c
            break
if not score_col:
    score_col = cfos.columns[-1]
print(f"    Using score column: {score_col}")

# ============================================================
# 3. Metrics function
# ============================================================
def calc_metrics(df, label_col='in_patient', sc=score_col):
    y = df[label_col].astype(int)
    scores = df[sc]
    if y.sum() < 2 or y.sum() >= len(y) - 2:
        return {'auc': np.nan, 'ap': np.nan, 'n': len(df), 'pos': int(y.sum())}
    try:
        auc = roc_auc_score(y, scores)
        ap = average_precision_score(y, scores)
        return {'auc': auc, 'ap': ap, 'n': len(df), 'pos': int(y.sum())}
    except:
        return {'auc': np.nan, 'ap': np.nan, 'n': len(df), 'pos': int(y.sum())}

# ============================================================
# 4. Full model baseline
# ============================================================
full = calc_metrics(cfos)
print(f"\n[3] FULL MODEL BASELINE")
print(f"    AUC = {full['auc']:.4f} | AP = {full['ap']:.4f} | N = {full['n']} | Pos = {full['pos']}")

# ============================================================
# 5. Remove known drivers
# ============================================================
cfos_no_drivers = cfos[~cfos['is_known_driver']].copy()
no_driver = calc_metrics(cfos_no_drivers)

print(f"\n[4] KNOWN-DRIVER REMOVAL (all {n_known} removed)")
print(f"    AUC = {no_driver['auc']:.4f} | AP = {no_driver['ap']:.4f} | N = {no_driver['n']} | Pos = {no_driver['pos']}")
print(f"    ΔAUC = {abs(full['auc'] - no_driver['auc']):.4f} | Retention = {no_driver['auc']/full['auc']*100:.1f}%")

# Top-k enrichment after driver removal
k_list = [10, 25, 50, 100]
print(f"\n    Top-k enrichment (without known drivers):")
for k in k_list:
    if k <= len(cfos_no_drivers):
        top_k = cfos_no_drivers.nlargest(k, score_col)
        hits = top_k['in_patient'].sum()
        expected = no_driver['pos'] * k / no_driver['n']
        enrichment = hits / expected if expected > 0 else float('inf')
        print(f"      Top-{k:3d}: {int(hits):2d}/{k} found | exp={expected:.1f} | {enrichment:.2f}x")

# ============================================================
# 6. Jackknife per driver
# ============================================================
print(f"\n[5] JACKKNIFE-PER-DRIVER STABILITY")
driver_results = []
for (g5, g3), ref in sorted(KNOWN_DRIVERS.items()):
    pair = (g5, g3)
    cfos_excl_one = cfos[cfos['pair'] != pair].copy()
    m = calc_metrics(cfos_excl_one)
    delta_auc = full['auc'] - m['auc']
    driver_results.append({
        'fusion': f"{g5}--{g3}",
        'ref': ref[:35],
        'auc_excl': round(m['auc'], 4),
        'delta_auc': round(delta_auc, 4),
    })

driver_df = pd.DataFrame(driver_results).sort_values('delta_auc', ascending=False)
print(f"    {'Fusion':28s} {'ΔAUC':>8s} {'AUC(excl)':>9s}  Reference")
print(f"    {'-'*28} {'-'*8} {'-'*9}  {'-'*35}")
for _, r in driver_df.iterrows():
    print(f"    {r['fusion']:28s} {r['delta_auc']:>+8.4f} {r['auc_excl']:9.4f}  {r['ref']}")

max_impact = driver_df['delta_auc'].max()

# ============================================================
# 7. Architecture-only without known drivers
# ============================================================
arch_col = None
for c in cfos.columns:
    if 'arch' in c.lower() and 'score' in c.lower():
        arch_col = c
        break

if arch_col:
    arch_full = calc_metrics(cfos, score_col=arch_col)
    arch_no_drv = calc_metrics(cfos_no_drivers, score_col=arch_col)
    print(f"\n[6] ARCHITECTURE-ONLY COMPARISON")
    print(f"    Architecture-only (full):     AUC = {arch_full['auc']:.4f}")
    print(f"    Architecture-only (no drv):   AUC = {arch_no_drv['auc']:.4f}")
    print(f"    Architecture ΔAUC:             {arch_full['auc'] - arch_no_drv['auc']:.4f}")

# ============================================================
# 8. Summary and save
# ============================================================
auc_retention = no_driver['auc'] / full['auc'] * 100 if full['auc'] > 0 else 0

print("\n" + "=" * 70)
print("SUMMARY")
print("=" * 70)
print(f"    Full model AUC:          {full['auc']:.4f}")
print(f"    No-known-drivers AUC:    {no_driver['auc']:.4f}")
print(f"    AUC retention:           {auc_retention:.1f}%")
print(f"    Relative drop:           {(1-no_driver['auc']/full['auc'])*100:.1f}%")
print(f"    Max single-driver ΔAUC:  {max_impact:+.4f}")

interpretation = (
    "SIGNAL_NOT_DRIVER_DOMINATED" if auc_retention > 85 
    else "PARTIAL_DRIVER_DEPENDENCE" if auc_retention > 60 
    else "SIGNAL_COLLAPSED"
)
print(f"    Interpretation:          {interpretation}")

summary = {
    'full_model_auc': round(full['auc'], 4),
    'full_model_ap': round(full['ap'], 4),
    'full_model_n': int(full['n']),
    'full_model_pos': int(full['pos']),
    'no_driver_auc': round(no_driver['auc'], 4),
    'no_driver_ap': round(no_driver['ap'], 4),
    'no_driver_n': int(no_driver['n']),
    'no_driver_pos': int(no_driver['pos']),
    'auc_retention_pct': round(auc_retention, 1),
    'relative_drop_pct': round((1 - no_driver['auc']/full['auc'])*100, 1),
    'n_known_drivers_removed': int(n_known),
    'n_known_drivers_in_patient': int(n_known_in_patient),
    'max_single_driver_impact': round(max_impact, 4),
    'per_driver_jackknife': driver_df.to_dict(orient='records'),
    'topk_enrichment_no_drivers': {},
    'interpretation': interpretation,
}

for k in k_list:
    if k <= len(cfos_no_drivers):
        top_k = cfos_no_drivers.nlargest(k, score_col)
        hits = top_k['in_patient'].sum()
        expected = no_driver['pos'] * k / no_driver['n']
        summary['topk_enrichment_no_drivers'][f'top_{k}'] = {
            'found': int(hits),
            'total': k,
            'expected': round(expected, 2),
            'enrichment': round(hits/expected, 2) if expected > 0 else None,
        }

out_path = f'{BASE}/results/tables/known_driver_removal_sensitivity.json'
with open(out_path, 'w') as f:
    json.dump(summary, f, indent=2)

print(f"\nResults saved to: {out_path}")
