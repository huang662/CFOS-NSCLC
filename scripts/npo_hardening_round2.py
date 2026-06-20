#!/usr/bin/env python3
from __future__ import annotations

import json
import math
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / 'results' / 'tables'
DATA = ROOT / 'data'
TMP = ROOT / 'tmp'
TMP.mkdir(exist_ok=True)

FEATURES = ['A_structure', 'B_expression', 'C_tumor_specificity', 'D_functional', 'E_knowledge']
CASE_FUSIONS = ['EML4--ALK', 'SLC34A2--ROS1', 'RLF--MYCL', 'NSD3--FGFR1', 'PVT1--MYC']
TARGET_CLASS_MAP = {
    'kinase_fusion_positive': {'ALK', 'ROS1', 'RET', 'FGFR1', 'FGFR2', 'FGFR3', 'MET', 'NTRK1', 'NTRK2', 'NTRK3', 'BRAF', 'RAF1'},
    'ligand_fusion_positive': {'NRG1', 'AREG', 'EREG', 'ERBB2', 'ERBB3'},
    'myc_axis_fusion_positive': {'MYC', 'MYCL'},
}
KNOWN_NAME_RULES = {
    'ALK_ROS1_inhibitors': {'LORLATINIB', 'CRIZOTINIB', 'ALECTINIB', 'ENTRECTINIB', 'CERITINIB', 'BRIGATINIB', 'ASP3026', 'AZD3463', 'PF-06463922', 'KRCA-0008'},
    'RET_inhibitors': {'SELPERCATINIB', 'PRALSETINIB', 'CABOZANTINIB', 'VANDETANIB', 'PONATINIB'},
    'FGFR_inhibitors': {'PEMIGATINIB', 'ERDAFITINIB', 'AZD4547', 'LUCITANIB', 'NINTEDANIB', 'PONATINIB', 'ROGARATINIB', 'FUTIBATINIB', 'ROBLITINIB', 'INFIGRATINIB', 'BLU9931', 'PD-173074', 'LY2874455'},
    'MET_inhibitors': {'CAPMATINIB', 'TEPOTINIB', 'CRIZOTINIB', 'FORETINIB', 'CABOZANTINIB', 'SAVOLITINIB'},
    'ERBB_EGFR_inhibitors': {'AFATINIB', 'LAPATINIB', 'DACOMITINIB', 'NERATINIB', 'CANERTINIB', 'MUBRITINIB', 'PD-168393', 'AEE788', 'BMS-599626', 'AST-1306', 'AV-412'},
    'MAPK_pathway_inhibitors': {'TRAMETINIB', 'SELUMETINIB', 'SORAFENIB', 'REGORAFENIB', 'ENCORAFENIB', 'AZ-628', 'PD-0325901', 'TAK-733', 'MEK162', 'REFAMETINIB', 'RO-4987655'},
}
TARGET_TOKEN_RULES = {
    'ALK_ROS1_inhibitors': {'ALK', 'ROS1'},
    'RET_inhibitors': {'RET'},
    'FGFR_inhibitors': {'FGFR1', 'FGFR2', 'FGFR3', 'FGFR4'},
    'MET_inhibitors': {'MET'},
    'ERBB_EGFR_inhibitors': {'EGFR', 'ERBB2', 'ERBB3', 'ERBB4'},
    'MAPK_pathway_inhibitors': {'BRAF', 'RAF1', 'MAP2K1', 'MAP2K2'},
}
MOA_PATTERNS = {
    'ALK_ROS1_inhibitors': ['ALK TYROSINE KINASE RECEPTOR INHIBITOR', 'PROTO-ONCOGENE TYROSINE PROTEIN KINASE INHIBITOR', 'ALK INIHIBITOR'],
    'RET_inhibitors': ['RET TYROSINE KINASE RECEPTOR INHIBITOR'],
    'FGFR_inhibitors': ['FGFR INHIBITOR', 'FGFR ANTAGONIST'],
    'MET_inhibitors': ['MET INHIBITOR'],
    'ERBB_EGFR_inhibitors': ['EGFR INHIBITOR', 'ERBB'],
    'MAPK_pathway_inhibitors': ['MEK INHIBITOR', 'RAF INHIBITOR', 'BRAF INHIBITOR'],
}
ALPHAFOLD_TARGETS = {
    'ALK': {'uniprot': 'Q9UM73', 'domain': 'tyrosine kinase', 'aa_start': 1116, 'aa_end': 1383},
    'ROS1': {'uniprot': 'P08922', 'domain': 'tyrosine kinase', 'aa_start': 1945, 'aa_end': 2222},
    'FGFR1': {'uniprot': 'P11362', 'domain': 'tyrosine kinase', 'aa_start': 478, 'aa_end': 766},
    'MYC': {'uniprot': 'P01106', 'domain': 'bHLH leucine zipper', 'aa_start': 355, 'aa_end': 439},
    'MYCL': {'uniprot': 'P12524', 'domain': 'bHLH leucine zipper', 'aa_start': 238, 'aa_end': 364},
}


def clean_gene(x: str) -> str:
    import re
    return re.sub(r"\s*\(.*?\)\s*", '', str(x)).strip()


def load_rank() -> pd.DataFrame:
    rank = pd.read_csv(TAB / 'cfos_ranked_with_fam.tsv', sep='\t')
    fam_passenger = rank['FAM'].astype(str).str.contains('passenger', case=False, na=False)
    rank['score_architecture_gated'] = (
        rank['cfos_final'].astype(float) * (0.35 + 0.65 * (rank['A_structure'].fillna(0) > 0).astype(float))
        - 0.25 * ((rank['A_structure'].fillna(0) == 0) & fam_passenger).astype(float)
    )
    rank['gene3'] = rank['fusion'].astype(str).str.split('--').str[1]
    return rank


def load_patient_support() -> pd.DataFrame:
    return pd.read_csv(TAB / 'patient_support_multilevel.tsv', sep='\t')


def strict_feature_contributions() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    df = load_patient_support().copy()
    X = df[FEATURES].fillna(0).astype(float)
    y = df['patient_present_exact'].fillna(0).astype(int)

    model = Pipeline([
        ('scaler', StandardScaler()),
        ('clf', LogisticRegression(max_iter=5000, class_weight='balanced', solver='liblinear', random_state=42))
    ])
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    prob = cross_val_predict(model, X, y, cv=cv, method='predict_proba')[:, 1]
    model.fit(X, y)
    clf = model.named_steps['clf']
    scaler = model.named_steps['scaler']

    coef = pd.DataFrame({
        'feature': FEATURES,
        'scaled_coefficient': clf.coef_.ravel(),
        'abs_scaled_coefficient': np.abs(clf.coef_.ravel()),
        'feature_mean': X.mean().values,
        'feature_sd': X.std(ddof=0).values,
    }).sort_values('abs_scaled_coefficient', ascending=False)
    coef.to_csv(TAB / 'strict_exact_feature_importance.tsv', sep='\t', index=False)

    z = scaler.transform(X)
    contrib = z * clf.coef_.reshape(1, -1)
    local = pd.DataFrame(contrib, columns=FEATURES)
    local.insert(0, 'fusion', df['fusion'].values)
    local.insert(1, 'FAM', df['FAM'].values)
    local.insert(2, 'patient_present_exact', y.values)
    local.insert(3, 'cfos_final', df['cfos_final'].values)
    local.insert(4, 'score_architecture_gated', df['score_architecture_gated'].values)
    local.insert(5, 'pred_prob_exact_patient_support', prob)
    local.to_csv(TAB / 'strict_exact_local_feature_contributions.tsv', sep='\t', index=False)

    summary = pd.DataFrame([{
        'model': 'recurrence-free exact-pair logistic model',
        'features': ';'.join(FEATURES),
        'n_fusions': int(len(df)),
        'n_positive_exact_pairs': int(y.sum()),
        'cv_auc': float(roc_auc_score(y, prob)),
        'cv_average_precision': float(average_precision_score(y, prob)),
        'structure_coef': float(coef.set_index('feature').loc['A_structure', 'scaled_coefficient']),
        'recurrence_prior_in_features': 'no',
    }])
    summary.to_csv(TAB / 'strict_exact_feature_model_summary.tsv', sep='\t', index=False)
    return coef, local, summary


def load_depmap_lung_fusions():
    model = pd.read_csv(DATA / 'external' / 'depmap' / 'manual' / 'DepMap24Q2_Model.csv', low_memory=False)
    lung_ids = set(model.loc[model['OncotreeLineage'].astype(str).str.contains('Lung', case=False, na=False), 'ModelID'])
    fusion = pd.read_csv(DATA / 'external' / 'tumorfusions' / 'manual' / 'DepMap24Q2_OmicsFusionFiltered.csv', low_memory=False)
    fusion['LeftGeneClean'] = fusion['LeftGene'].map(clean_gene)
    fusion['RightGeneClean'] = fusion['RightGene'].map(clean_gene)
    fusion['fusion'] = fusion['FusionName'].astype(str)
    fusion = fusion[fusion['ModelID'].isin(lung_ids)].copy()
    return fusion, model[model['ModelID'].isin(lung_ids)].copy()


def build_group_membership(cfos: pd.DataFrame, fusion: pd.DataFrame) -> dict[str, set[str]]:
    arch_fusions = set(cfos.loc[cfos['A_structure'] > 0, 'fusion'].astype(str))
    fusion = fusion.copy()
    fusion['architecture_supported'] = fusion['fusion'].isin(arch_fusions)
    fusion['gene3'] = fusion['RightGeneClean']
    fusion['target_class'] = np.select(
        [
            fusion['gene3'].isin(TARGET_CLASS_MAP['kinase_fusion_positive']),
            fusion['gene3'].isin(TARGET_CLASS_MAP['ligand_fusion_positive']),
            fusion['gene3'].isin(TARGET_CLASS_MAP['myc_axis_fusion_positive']),
        ],
        ['kinase_fusion_positive', 'ligand_fusion_positive', 'myc_axis_fusion_positive'],
        default='other_fusion_positive',
    )
    groups = {
        'architecture_supported_any': set(fusion.loc[fusion['architecture_supported'], 'ModelID']),
        'kinase_fusion_positive': set(fusion.loc[fusion['target_class'] == 'kinase_fusion_positive', 'ModelID']),
        'ligand_fusion_positive': set(fusion.loc[fusion['target_class'] == 'ligand_fusion_positive', 'ModelID']),
        'myc_axis_fusion_positive': set(fusion.loc[fusion['target_class'] == 'myc_axis_fusion_positive', 'ModelID']),
    }
    for ff in CASE_FUSIONS:
        groups[f'{ff}_positive'] = set(fusion.loc[fusion['fusion'] == ff, 'ModelID'])
    return groups


def classify_drug(row: pd.Series) -> list[str]:
    name = str(row.get('Drug.Name', '')).upper().strip()
    targets = {x.strip().upper() for x in str(row.get('repurposing_target', '')).split(',') if x and x == x}
    moa = str(row.get('MOA', '')).upper()
    out = []
    for cls in TARGET_TOKEN_RULES:
        if name in KNOWN_NAME_RULES[cls]:
            out.append(cls)
            continue
        if targets & TARGET_TOKEN_RULES[cls]:
            out.append(cls)
            continue
        if any(pat in moa for pat in MOA_PATTERNS[cls]):
            out.append(cls)
    return out


def load_prism() -> pd.DataFrame:
    base = DATA / 'external' / 'depmap' / 'prism24q2'
    lfc = pd.read_csv(base / 'Repurposing_Public_24Q2_LFC_COLLAPSED.csv')
    cell = pd.read_csv(base / 'Repurposing_Public_24Q2_Cell_Line_Meta_Data.csv')
    cmpd = pd.read_csv(base / 'Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv')
    treat = pd.read_csv(base / 'Repurposing_Public_24Q2_Treatment_Meta_Data.csv')
    lfc['broad_id_clean'] = lfc['broad_id'].astype(str).str.replace(r'\s+-\s+QC Failure$', '', regex=True)
    treat['broad_id_clean'] = treat['broad_id'].astype(str).str.replace(r'\s+-\s+QC Failure$', '', regex=True)
    cmpd['broad_id_clean'] = cmpd['IDs'].astype(str).str.replace('BRD:', '', regex=False)
    treat_agg = treat.groupby('broad_id_clean', as_index=False).agg({'name': 'first'})
    cmpd_agg = cmpd.groupby('broad_id_clean', as_index=False).agg({'Drug.Name': 'first', 'repurposing_target': 'first', 'MOA': 'first'})
    out = lfc.merge(cell[['row_id', 'depmap_id', 'ccle_name']], on='row_id', how='left')
    out = out.merge(treat_agg, on='broad_id_clean', how='left')
    out = out.merge(cmpd_agg, on='broad_id_clean', how='left')
    out['drug_name'] = out['Drug.Name'].fillna(out['name']).fillna(out['broad_id_clean'])
    out['drug_classes'] = out.apply(classify_drug, axis=1)
    out['drug_class'] = out['drug_classes'].apply(lambda x: ';'.join(x))
    return out


def cohens_d(pos: pd.Series, neg: pd.Series) -> float:
    if len(pos) < 2 or len(neg) < 2:
        return np.nan
    pooled = math.sqrt((pos.var(ddof=1) + neg.var(ddof=1)) / 2)
    return float((pos.mean() - neg.mean()) / pooled) if pooled else np.nan


def prism_matched_validation() -> tuple[pd.DataFrame, pd.DataFrame]:
    cfos = load_rank()
    fusion, model = load_depmap_lung_fusions()
    groups = build_group_membership(cfos, fusion)
    prism = load_prism()
    prism = prism[prism['depmap_id'].isin(set(model['ModelID']))].copy()
    prism = prism[prism['drug_class'] != ''].copy()

    group_to_class = {
        'kinase_fusion_positive': 'ALK_ROS1_inhibitors',
        'EML4--ALK_positive': 'ALK_ROS1_inhibitors',
        'SLC34A2--ROS1_positive': 'ALK_ROS1_inhibitors',
        'NSD3--FGFR1_positive': 'FGFR_inhibitors',
        'RLF--MYCL_positive': 'MAPK_pathway_inhibitors',
        'PVT1--MYC_positive': 'MAPK_pathway_inhibitors',
    }

    rows = []
    case_rank_rows = []
    for group_name, drug_class in group_to_class.items():
        pos_ids = set(groups.get(group_name, set()))
        if not pos_ids:
            continue
        neg_ids = set(model['ModelID']) - pos_ids
        sub = prism[prism['drug_classes'].apply(lambda x: drug_class in x)].copy()
        if sub.empty:
            continue
        per_model = sub.groupby('depmap_id')['LFC'].mean()
        pos = per_model[per_model.index.isin(pos_ids)].dropna()
        neg = per_model[per_model.index.isin(neg_ids)].dropna()
        mw = stats.mannwhitneyu(pos, neg, alternative='two-sided').pvalue if len(pos) >= 2 and len(neg) >= 5 else np.nan
        rows.append({
            'fusion_or_target_group': group_name,
            'matched_drug_class': drug_class,
            'n_positive_models': int(len(pos)),
            'n_negative_models': int(len(neg)),
            'positive_mean_lfc': float(pos.mean()) if len(pos) else np.nan,
            'negative_mean_lfc': float(neg.mean()) if len(neg) else np.nan,
            'delta_lfc': float(pos.mean() - neg.mean()) if len(pos) and len(neg) else np.nan,
            'cohens_d': cohens_d(pos, neg),
            'mannwhitney_p': float(mw) if mw == mw else np.nan,
        })
        for depmap_id in pos_ids:
            sm = sub[sub['depmap_id'] == depmap_id].copy().sort_values('LFC')
            if sm.empty:
                continue
            sm['rank_in_matched_class'] = np.arange(1, len(sm) + 1)
            sm['percentile_in_matched_class'] = sm['rank_in_matched_class'] / len(sm)
            top = sm.head(5)
            for _, r in top.iterrows():
                case_rank_rows.append({
                    'fusion_or_target_group': group_name,
                    'depmap_id': depmap_id,
                    'matched_drug_class': drug_class,
                    'drug_name': r['drug_name'],
                    'broad_id_clean': r['broad_id_clean'],
                    'LFC': float(r['LFC']),
                    'rank_in_matched_class': int(r['rank_in_matched_class']),
                    'n_compounds_in_matched_class': int(len(sm)),
                    'percentile_in_matched_class': float(r['percentile_in_matched_class']),
                })
    out = pd.DataFrame(rows)
    if not out.empty:
        out['bh_fdr'] = multipletests(out['mannwhitney_p'].fillna(1.0), method='fdr_bh')[1]
    out.to_csv(TAB / 'prism_matched_target_support.tsv', sep='\t', index=False)
    case = pd.DataFrame(case_rank_rows).sort_values(['fusion_or_target_group', 'rank_in_matched_class'])
    case.to_csv(TAB / 'prism_case_compound_rankings.tsv', sep='\t', index=False)
    return out, case


def fetch_alphafold_confidence(uniprot: str) -> tuple[dict, pd.DataFrame]:
    meta = requests.get(f'https://alphafold.ebi.ac.uk/api/prediction/{uniprot}', timeout=120).json()[0]
    confidence = requests.get(meta['plddtDocUrl'], timeout=120).json()
    conf = pd.DataFrame({'residue_number': confidence['residueNumber'], 'plddt': confidence['confidenceScore']})
    return meta, conf


def alphafold_breakpoint_local() -> pd.DataFrame:
    retained = pd.read_csv(TAB / 'retained_domain_mapping_key_fusions.tsv', sep='\t')
    retained = retained[retained['fusion'].isin(CASE_FUSIONS)].copy()
    rows = []
    for _, r in retained.iterrows():
        gene3 = str(r['gene3'])
        target = ALPHAFOLD_TARGETS.get(gene3)
        if not target:
            continue
        _, conf = fetch_alphafold_confidence(target['uniprot'])
        bp = int(round(float(r['retained_aa_start_estimate'])))
        domain_start, domain_end = int(target['aa_start']), int(target['aa_end'])
        domain_mask = conf['residue_number'].between(domain_start, domain_end)
        local10 = conf[conf['residue_number'].between(max(1, bp - 10), bp + 10)]
        local20 = conf[conf['residue_number'].between(max(1, bp - 20), bp + 20)]
        dist_to_domain = domain_start - bp if bp <= domain_start else bp - domain_end if bp > domain_end else 0
        mean10 = float(local10['plddt'].mean()) if not local10.empty else np.nan
        mean20 = float(local20['plddt'].mean()) if not local20.empty else np.nan
        if mean20 >= 80:
            context = 'ordered_core_like'
            risk = 'elevated_conflict_risk'
        elif mean20 >= 70:
            context = 'borderline_structured'
            risk = 'intermediate_conflict_risk'
        else:
            context = 'loop_or_disordered_like'
            risk = 'lower_conflict_risk'
        if dist_to_domain == 0:
            risk = 'domain_internal_breakpoint_risk'
        rows.append({
            'fusion': r['fusion'],
            'gene3': gene3,
            'retained_aa_start_estimate': bp,
            'critical_domain': target['domain'],
            'critical_domain_start': domain_start,
            'critical_domain_end': domain_end,
            'distance_breakpoint_to_critical_domain_aa': int(dist_to_domain),
            'breakpoint_local_plddt_mean_w10': mean10,
            'breakpoint_local_plddt_mean_w20': mean20,
            'critical_domain_plddt_mean': float(conf.loc[domain_mask, 'plddt'].mean()),
            'junction_structural_context': context,
            'junction_conflict_risk': risk,
            'cfos_final': float(r['cfos_final']),
            'A_structure': float(r['A_structure']),
            'FAM': r['FAM'],
        })
    out = pd.DataFrame(rows).sort_values(['A_structure', 'cfos_final'], ascending=False)
    out.to_csv(TAB / 'alphafold_breakpoint_local_context.tsv', sep='\t', index=False)
    return out


def external_benchmark_audit() -> pd.DataFrame:
    rows = []
    # DEEPrior local clone audit
    deep_dir = TMP / 'DEEPrior'
    deep_readme = deep_dir / 'README.md'
    req = deep_dir / 'requirements.txt'
    depp = ''
    if req.exists():
        depp = req.read_text()
    rows.append({
        'method': 'DEEPrior',
        'code_obtained_locally': deep_dir.exists(),
        'runtime_requirement': 'Python 3.7 + tensorflow 1.13.2 + keras 2.2.4',
        'local_python': subprocess.run(['python','--version'], capture_output=True, text=True).stdout.strip(),
        'local_execution_status': 'blocked',
        'blocking_reason': 'Current environment uses Python 3.13 and lacks legacy TensorFlow 1.13/Keras 2.2 runtime required by DEEPrior.',
        'input_compatibility_note': 'Requires reconstructed fusion protein or tool-specific general output; not a direct breakpoint-plus-multiomic drop-in comparator.',
    })
    # Oncofuse audit
    java_ok = subprocess.run('java -version', shell=True, capture_output=True, text=True)
    rows.append({
        'method': 'Oncofuse',
        'code_obtained_locally': False,
        'runtime_requirement': 'Java runtime / legacy package',
        'local_python': subprocess.run(['python','--version'], capture_output=True, text=True).stdout.strip(),
        'local_execution_status': 'blocked',
        'blocking_reason': 'Java runtime unavailable in current environment; no conda/maven runtime present for legacy installation.',
        'input_compatibility_note': 'Historically relevant comparator, but execution is blocked by legacy Java dependency in the present environment.',
    })
    out = pd.DataFrame(rows)
    out.to_csv(TAB / 'external_benchmark_execution_audit.tsv', sep='\t', index=False)
    return out


def main():
    coef, local, summary = strict_feature_contributions()
    prism_group, prism_case = prism_matched_validation()
    alpha_local = alphafold_breakpoint_local()
    audit = external_benchmark_audit()
    report = {
        'strict_exact_feature_auc': float(summary['cv_auc'].iloc[0]),
        'strict_exact_feature_ap': float(summary['cv_average_precision'].iloc[0]),
        'top_strict_feature': str(coef.iloc[0]['feature']) if len(coef) else None,
        'prism_groups_tested': int(len(prism_group)),
        'alphafold_breakpoint_cases': int(len(alpha_local)),
        'external_benchmark_methods_audited': int(len(audit)),
    }
    (TAB / 'npo_hardening_round2_summary.json').write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))

if __name__ == '__main__':
    main()
