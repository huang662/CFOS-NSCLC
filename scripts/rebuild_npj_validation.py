#!/usr/bin/env python3
from __future__ import annotations
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / 'results' / 'tables'
PATIENT = ROOT / 'data' / 'external' / 'tumorfusions' / 'manual' / 'FusionGDB_ORF_analyzed_with_breakpoints.txt'

FEATURES = ['A_structure', 'B_expression', 'C_tumor_specificity', 'D_functional', 'E_knowledge']
BASELINES = {
    'CFOS-final': 'cfos_final',
    'architecture-only': 'A_structure',
    'architecture-gated-final': 'score_architecture_gated',
    'recurrence-only': 'tumor_recurrence',
    'expression-only': 'B_expression',
    'dependency-only': 'D_functional',
    'knowledge-only': 'E_knowledge',
}


def load_rank() -> pd.DataFrame:
    rank = pd.read_csv(TAB / 'cfos_ranked_with_fam.tsv', sep='\t')
    # robust architecture-gated score, kept explicit for validation only
    fam_passenger = rank['FAM'].astype(str).str.contains('passenger', case=False, na=False)
    rank['score_architecture_gated'] = (
        rank['cfos_final'].astype(float) * (0.35 + 0.65 * (rank['A_structure'].fillna(0) > 0).astype(float))
        - 0.25 * ((rank['A_structure'].fillna(0) == 0) & fam_passenger).astype(float)
    )
    rank['gene3'] = rank['fusion'].astype(str).str.split('--').str[1]
    return rank


def load_patient() -> pd.DataFrame:
    df = pd.read_csv(PATIENT, sep='\t', header=None, dtype=str)
    df = df[(df[4] == 'TCGA') & (df[6].isin(['LUAD', 'LUSC']))].copy()
    df['fusion'] = df[8] + '--' + df[12]
    df['case_id'] = df[7].str.slice(0, 12)
    df = df.rename(columns={8: 'gene5', 12: 'gene3'})
    return df


def bootstrap_ci(y: np.ndarray, s: np.ndarray, metric: str, n_boot: int = 2000, seed: int = 42):
    rng = np.random.default_rng(seed)
    vals = []
    idx = np.arange(len(y))
    for _ in range(n_boot):
        b = rng.choice(idx, size=len(idx), replace=True)
        yb = y[b]
        if len(np.unique(yb)) < 2:
            continue
        sb = s[b]
        if metric == 'auc':
            vals.append(roc_auc_score(yb, sb))
        elif metric == 'ap':
            vals.append(average_precision_score(yb, sb))
    if not vals:
        return np.nan, np.nan, np.nan
    vals = np.array(vals)
    return float(np.mean(vals)), float(np.quantile(vals, 0.025)), float(np.quantile(vals, 0.975))


def enrich(df: pd.DataFrame, score_col: str, top_frac: float, label_col: str = 'patient_present_exact'):
    n = max(1, int(round(len(df) * top_frac)))
    top = df.nlargest(n, score_col)
    pos_total = int(df[label_col].sum())
    pos_top = int(top[label_col].sum())
    bg = float(df[label_col].mean())
    top_frac_pos = pos_top / n
    return {
        'score': score_col,
        'top_fraction': top_frac,
        'n_top': n,
        'positives_total': pos_total,
        'positives_in_top': pos_top,
        'top_positive_fraction': top_frac_pos,
        'background_positive_fraction': bg,
        'enrichment': (top_frac_pos / bg) if bg > 0 else np.nan,
    }


def main() -> None:
    rank = load_rank()
    patient = load_patient()

    pair = patient.groupby('fusion').agg(
        exact_pair_case_n=('case_id', 'nunique'),
        exact_pair_record_n=('fusion', 'size'),
        patient_cancer_types=(6, lambda x: ';'.join(sorted(set(x.dropna())))),
    ).reset_index()
    gene3 = patient[['gene3', 'case_id']].drop_duplicates().groupby('gene3').agg(gene3_case_n=('case_id', 'nunique')).reset_index()

    val = rank.merge(pair, on='fusion', how='left').merge(gene3, on='gene3', how='left')
    val['exact_pair_case_n'] = val['exact_pair_case_n'].fillna(0).astype(int)
    val['exact_pair_record_n'] = val['exact_pair_record_n'].fillna(0).astype(int)
    val['gene3_case_n'] = val['gene3_case_n'].fillna(0).astype(int)
    val['patient_present_exact'] = (val['exact_pair_case_n'] > 0).astype(int)
    val['patient_present_multicase'] = (val['exact_pair_case_n'] >= 2).astype(int)
    val['patient_gene3_context'] = (val['gene3_case_n'] > 0).astype(int)
    val.to_csv(TAB / 'patient_support_multilevel.tsv', sep='\t', index=False)

    pair_case = pair['exact_pair_case_n'] if 'exact_pair_case_n' in pair.columns else pair['case_id']
    summary = pd.DataFrame([
        {'metric': 'patient_records_total', 'value': int(len(patient))},
        {'metric': 'patient_unique_cases', 'value': int(patient['case_id'].nunique())},
        {'metric': 'patient_unique_exact_pairs', 'value': int(len(pair))},
        {'metric': 'single_case_exact_pairs', 'value': int((pair['exact_pair_case_n'] == 1).sum())},
        {'metric': 'single_case_exact_pair_fraction', 'value': float((pair['exact_pair_case_n'] == 1).mean())},
        {'metric': 'exact_pair_overlap_with_ranked_fusions', 'value': int((val['patient_present_exact'] == 1).sum())},
        {'metric': 'multicase_exact_pair_overlap_with_ranked_fusions', 'value': int((val['patient_present_multicase'] == 1).sum())},
        {'metric': 'gene3_context_supported_ranked_fusions', 'value': int((val['patient_gene3_context'] == 1).sum())},
        {'metric': 'max_cases_for_one_exact_pair', 'value': int(pair['exact_pair_case_n'].max())},
        {'metric': 'median_cases_per_exact_pair', 'value': float(pair['exact_pair_case_n'].median())},
    ])
    summary.to_csv(TAB / 'patient_exact_pair_support_summary.tsv', sep='\t', index=False)

    # bootstrap metrics for primary scores
    boot_rows = []
    y = val['patient_present_exact'].to_numpy()
    for label, col in BASELINES.items():
        s = val[col].fillna(0).to_numpy()
        if len(np.unique(y)) < 2:
            auc = ap = np.nan
            auc_mean = auc_lo = auc_hi = ap_mean = ap_lo = ap_hi = np.nan
        else:
            auc = roc_auc_score(y, s)
            ap = average_precision_score(y, s)
            auc_mean, auc_lo, auc_hi = bootstrap_ci(y, s, 'auc')
            ap_mean, ap_lo, ap_hi = bootstrap_ci(y, s, 'ap')
        boot_rows.append({
            'score': label,
            'auc': auc,
            'auc_boot_mean': auc_mean,
            'auc_ci_low': auc_lo,
            'auc_ci_high': auc_hi,
            'average_precision': ap,
            'ap_boot_mean': ap_mean,
            'ap_ci_low': ap_lo,
            'ap_ci_high': ap_hi,
        })
    pd.DataFrame(boot_rows).sort_values('auc', ascending=False).to_csv(TAB / 'patient_validation_bootstrap_ci.tsv', sep='\t', index=False)

    # external-label ablation without weak-label leakage
    rkf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    feat_sets = {
        'all_features': FEATURES,
        'minus_structure': ['B_expression', 'C_tumor_specificity', 'D_functional', 'E_knowledge'],
        'minus_expression': ['A_structure', 'C_tumor_specificity', 'D_functional', 'E_knowledge'],
        'minus_tumor_context': ['A_structure', 'B_expression', 'D_functional', 'E_knowledge'],
        'minus_functional': ['A_structure', 'B_expression', 'C_tumor_specificity', 'E_knowledge'],
        'minus_knowledge': ['A_structure', 'B_expression', 'C_tumor_specificity', 'D_functional'],
        'structure_only': ['A_structure'],
    }
    ab_rows = []
    for name, feats in feat_sets.items():
        X = val[feats].fillna(0)
        model = Pipeline([
            ('scaler', StandardScaler()),
            ('clf', LogisticRegression(max_iter=5000, class_weight='balanced', solver='liblinear', random_state=42))
        ])
        prob = cross_val_predict(model, X, y, cv=rkf, method='predict_proba', n_jobs=None)[:, 1]
        ab_rows.append({
            'model': name,
            'features': ';'.join(feats),
            'auc': roc_auc_score(y, prob),
            'average_precision': average_precision_score(y, prob),
        })
    pd.DataFrame(ab_rows).sort_values('auc', ascending=False).to_csv(TAB / 'architecture_ablation_external_patient.tsv', sep='\t', index=False)

    # convenient paired summary for manuscript
    ext_rows = []
    for label, col in BASELINES.items():
        for frac in [0.01, 0.05, 0.10, 0.20]:
            r = enrich(val, col, frac)
            r['score_label'] = label
            ext_rows.append(r)
    pd.DataFrame(ext_rows).to_csv(TAB / 'patient_rnaseq_caller_baseline_comparison_strict.tsv', sep='\t', index=False)

    # high-priority exact-pair supported and gene3-context-only candidates
    exact_hits = val.loc[val['patient_present_exact'] == 1, ['fusion', 'FAM', 'cfos_final', 'score_architecture_gated', 'A_structure', 'exact_pair_case_n', 'exact_pair_record_n', 'gene3_case_n']].sort_values(['exact_pair_case_n','score_architecture_gated'], ascending=False)
    exact_hits.to_csv(TAB / 'patient_exact_pair_supported_ranked_fusions.tsv', sep='\t', index=False)
    context_hits = val.loc[(val['patient_present_exact'] == 0) & (val['patient_gene3_context'] == 1), ['fusion', 'gene3', 'FAM', 'cfos_final', 'score_architecture_gated', 'A_structure', 'gene3_case_n']].sort_values(['gene3_case_n','score_architecture_gated'], ascending=False)
    context_hits.to_csv(TAB / 'patient_gene3_context_supported_ranked_fusions.tsv', sep='\t', index=False)

    print('Wrote strict patient validation tables.')


if __name__ == '__main__':
    main()
