#!/usr/bin/env python3
from __future__ import annotations
from pathlib import Path
import json
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_predict

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "results/tables"
FIG = ROOT / "results/figures"


def rank_enrichment(df: pd.DataFrame, labels: pd.Series, score_col: str, top_frac: float) -> float:
    n = max(1, int(len(df) * top_frac))
    top = df.nlargest(n, score_col)
    p_top = labels.loc[top.index].mean()
    p_all = labels.mean()
    return float(p_top / p_all) if p_all > 0 else float("nan")


def permutation_pvalue(df: pd.DataFrame, labels: pd.Series, score_col: str, top_frac: float, n_perm: int = 1000) -> float:
    obs = rank_enrichment(df, labels, score_col, top_frac)
    cnt = 0
    arr = labels.to_numpy().copy()
    rng = np.random.default_rng(7)
    for _ in range(n_perm):
        rng.shuffle(arr)
        perm = pd.Series(arr, index=labels.index)
        val = rank_enrichment(df, perm, score_col, top_frac)
        if val >= obs:
            cnt += 1
    return (cnt + 1) / (n_perm + 1)


def main() -> None:
    df = pd.read_csv(TAB / "cfos_ranked.tsv", sep="\t")

    # weak known-driver proxy label for open-data setting
    labels = ((df["domain_kinase_retained"] == 1) & (df["inframe"] == 1)) | (df["civic_evidence_count"] > 0)
    labels = labels.astype(int)

    # percentile for known canonical fusions
    known = ["EML4--ALK", "SLC34A2--ROS1", "KIF5B--RET", "CD74--ROS1", "CCDC6--RET", "FGFR3--TACC3"]
    rank_map = {f: i + 1 for i, f in enumerate(df["fusion"].tolist())}
    known_df = pd.DataFrame({"fusion": known})
    known_df["rank"] = known_df["fusion"].map(rank_map)
    known_df["percentile"] = known_df["rank"].apply(lambda x: (x / len(df) * 100) if pd.notna(x) else np.nan)
    known_df.to_csv(TAB / "known_driver_percentiles.tsv", sep="\t", index=False)

    # baseline scores
    df["baseline_recurrence"] = np.log1p(df["tumor_recurrence"])
    df["baseline_expression"] = np.log1p(df["expr_gene3_tpm"].clip(lower=0))
    df["baseline_knowledge"] = np.log1p(df["civic_evidence_count"].clip(lower=0)) + df["dgidb_druggable"]

    enrich_rows = []
    for score_name in ["cfos_final", "baseline_recurrence", "baseline_expression", "baseline_knowledge"]:
        for frac in [0.01, 0.05, 0.10]:
            enr = rank_enrichment(df, labels, score_name, frac)
            p = permutation_pvalue(df, labels, score_name, frac, n_perm=300)
            enrich_rows.append({"score": score_name, "top_frac": frac, "enrichment": enr, "perm_p": p})
    enrich_df = pd.DataFrame(enrich_rows)
    enrich_df.to_csv(TAB / "known_driver_enrichment.tsv", sep="\t", index=False)

    # dependency consistency: high CFOS should have stronger dependency
    q_hi = df["cfos_final"].quantile(0.9)
    q_lo = df["cfos_final"].quantile(0.5)
    hi = df[df["cfos_final"] >= q_hi]["depmap_dependency"].dropna()
    lo = df[df["cfos_final"] <= q_lo]["depmap_dependency"].dropna()
    dep_summary = {
        "high_n": int(len(hi)),
        "low_n": int(len(lo)),
        "high_median_dependency": float(np.median(hi)) if len(hi) else np.nan,
        "low_median_dependency": float(np.median(lo)) if len(lo) else np.nan,
        "delta_median": float(np.median(hi) - np.median(lo)) if len(hi) and len(lo) else np.nan,
    }

    # ablation on weak labels
    feat_sets = {
        "all": ["A_structure", "B_expression", "C_tumor_specificity", "D_functional", "E_knowledge", "cfos_rule_score"],
        "minus_structure": ["B_expression", "C_tumor_specificity", "D_functional", "E_knowledge", "cfos_rule_score"],
        "minus_expression": ["A_structure", "C_tumor_specificity", "D_functional", "E_knowledge", "cfos_rule_score"],
        "minus_dependency": ["A_structure", "B_expression", "C_tumor_specificity", "E_knowledge", "cfos_rule_score"],
        "minus_knowledge": ["A_structure", "B_expression", "C_tumor_specificity", "D_functional", "cfos_rule_score"],
    }
    y = labels.values
    ab_rows = []
    for name, feats in feat_sets.items():
        X = df[feats].fillna(0).values
        if len(np.unique(y)) < 2:
            auc = np.nan
            ap = np.nan
        else:
            clf = RandomForestClassifier(n_estimators=300, random_state=7, class_weight="balanced_subsample")
            cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=7)
            prob = cross_val_predict(clf, X, y, cv=cv, method="predict_proba")[:, 1]
            auc = roc_auc_score(y, prob)
            ap = average_precision_score(y, prob)
        ab_rows.append({"model": name, "auc": auc, "ap": ap})
    ab_df = pd.DataFrame(ab_rows).sort_values("auc", ascending=False)
    ab_df.to_csv(TAB / "architecture_ablation.tsv", sep="\t", index=False)

    summary = {
        "n_fusions": int(len(df)),
        "weak_label_positive": int(labels.sum()),
        "weak_label_rate": float(labels.mean()),
        "dependency_consistency": dep_summary,
    }
    (TAB / "advanced_validation_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
