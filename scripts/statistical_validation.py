#!/usr/bin/env python3
"""
statistical_validation.py — Comprehensive statistical validation for CFOS-NSCLC.

Implements:
  a) DeLong test for paired AUC comparison
  b) Bootstrap 95% CI for AUC (1000 resamples, seed=42)
  c) Paired bootstrap AUC difference test
  d) Fisher exact test for top-N enrichment
  e) FDR correction (Benjamini-Hochberg)

Outputs: results/tables/TableS_statistical_tests.csv
"""

from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score, average_precision_score, roc_curve

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
SEED = 42
N_BOOTSTRAP = 1000

np.random.seed(SEED)


def benjamini_hochberg(p_values: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR correction."""
    p = np.asarray(p_values, dtype=float)
    n = len(p)
    if n == 0:
        return np.array([])
    order = np.argsort(p)
    sorted_p = p[order]
    bh = np.minimum(1.0, sorted_p * n / np.arange(1, n + 1))
    for i in range(n - 2, -1, -1):
        bh[i] = min(bh[i], bh[i + 1])
    result = np.empty(n, dtype=float)
    result[order] = bh
    return result


def delong_roc_test(y_true: np.ndarray, score_a: np.ndarray, score_b: np.ndarray) -> dict:
    """
    DeLong test for comparing two correlated ROC curves.
    DeLong et al. (1988) Biometrics 44(3):837-845.
    """
    y = np.asarray(y_true, dtype=int)
    n_pos = np.sum(y == 1)
    n_neg = np.sum(y == 0)
    if n_pos == 0 or n_neg == 0:
        return {"auc_a": np.nan, "auc_b": np.nan, "delta_auc": np.nan,
                "z_statistic": np.nan, "p_value": np.nan}

    # Compute structural components for each score
    def compute_v(y, score):
        pos = score[y == 1]
        neg = score[y == 0]
        n1, n0 = len(pos), len(neg)
        V10 = np.zeros(n1)
        V01 = np.zeros(n0)
        for i in range(n1):
            V10[i] = np.mean(pos[i] > neg)
        for j in range(n0):
            V01[j] = np.mean(pos > neg[j])
        return V10, V01

    V10_a, V01_a = compute_v(y, score_a)
    V10_b, V01_b = compute_v(y, score_b)

    auc_a = roc_auc_score(y, score_a)
    auc_b = roc_auc_score(y, score_b)

    # Covariance estimation
    S10_a = np.var(V10_a, ddof=1) / len(V10_a) if len(V10_a) > 1 else 0
    S01_a = np.var(V01_a, ddof=1) / len(V01_a) if len(V01_a) > 1 else 0
    S10_b = np.var(V10_b, ddof=1) / len(V10_b) if len(V10_b) > 1 else 0
    S01_b = np.var(V01_b, ddof=1) / len(V01_b) if len(V01_b) > 1 else 0

    cov_ab_10 = np.cov(V10_a, V10_b, ddof=1)[0, 1] / len(V10_a) if len(V10_a) > 1 else 0
    cov_ab_01 = np.cov(V01_a, V01_b, ddof=1)[0, 1] / len(V01_a) if len(V01_a) > 1 else 0

    var_delta = S10_a + S01_a + S10_b + S01_b - 2 * (cov_ab_10 + cov_ab_01)
    var_delta = max(var_delta, 1e-12)

    delta_auc = auc_a - auc_b
    z_stat = delta_auc / np.sqrt(var_delta)
    p_value = 2 * stats.norm.sf(abs(z_stat))

    return {
        "auc_a": auc_a, "auc_b": auc_b, "delta_auc": delta_auc,
        "z_statistic": z_stat, "p_value": p_value
    }


def bootstrap_auc_ci(y_true: np.ndarray, scores: np.ndarray, n_bootstrap: int = 1000) -> dict:
    """Bootstrap 95% CI for AUC."""
    aucs = []
    n = len(y_true)
    for _ in range(n_bootstrap):
        idx = np.random.choice(n, size=n, replace=True)
        try:
            auc = roc_auc_score(y_true[idx], scores[idx])
            aucs.append(auc)
        except ValueError:
            continue
    aucs = np.array(aucs)
    return {
        "auc_mean": np.mean(aucs),
        "auc_ci_low": np.percentile(aucs, 2.5),
        "auc_ci_high": np.percentile(aucs, 97.5),
        "n_valid": len(aucs)
    }


def paired_bootstrap_diff(y_true: np.ndarray, score_a: np.ndarray, score_b: np.ndarray,
                           n_bootstrap: int = 1000) -> dict:
    """Paired bootstrap AUC difference test."""
    diffs = []
    n = len(y_true)
    for _ in range(n_bootstrap):
        idx = np.random.choice(n, size=n, replace=True)
        try:
            auc_a = roc_auc_score(y_true[idx], score_a[idx])
            auc_b = roc_auc_score(y_true[idx], score_b[idx])
            diffs.append(auc_a - auc_b)
        except ValueError:
            continue
    diffs = np.array(diffs)
    p_value = np.mean(np.abs(diffs) <= 0) if np.any(diffs != 0) else 1.0
    p_value = 2 * min(np.mean(diffs <= 0), np.mean(diffs >= 0))
    return {
        "delta_auc_mean": np.mean(diffs),
        "delta_ci_low": np.percentile(diffs, 2.5),
        "delta_ci_high": np.percentile(diffs, 97.5),
        "p_value": p_value
    }


def fisher_enrichment_test(df: pd.DataFrame, label_col: str, score_col: str,
                            top_frac: float = 0.05) -> dict:
    """Fisher exact test for top-N enrichment."""
    n_total = len(df)
    n_top = max(1, int(np.ceil(n_total * top_frac)))
    cutoff = df[score_col].nlargest(n_top).min()
    df["_top"] = (df[score_col] >= cutoff).astype(int)
    table = pd.crosstab(df["_top"], df[label_col])
    if table.shape != (2, 2):
        return {"odds_ratio": np.nan, "p_value": np.nan, "n_top": n_top}
    odds_ratio, p_value = stats.fisher_exact(table)
    return {"odds_ratio": odds_ratio, "p_value": p_value, "n_top": n_top,
            "n_label_top": table.iloc[1, 1] if table.shape == (2, 2) else 0}


def main():
    print("=" * 70)
    print("CFOS-NSCLC Statistical Validation Suite")
    print("=" * 70)

    # Load data
    patient_path = TABLES / "patient_support_multilevel.tsv"
    features_path = TABLES / "cfos_features.tsv"

    results = []

    if patient_path.exists():
        df = pd.read_csv(patient_path, sep="\t")
        label_col = "patient_present_exact" if "patient_present_exact" in df.columns else None

        if label_col and label_col in df.columns:
            y = df[label_col].values.astype(int)
            print(f"\nLoaded patient layer: {len(df)} events, {y.sum()} positives")

            # Score columns to compare
            score_cols = {
                "architecture_only": "A_structure",
                "recurrence_only": "C_tumor_specificity",
                "cfos_final": "cfos_final",
                "architecture_gated_final": "architecture_gated_final",
            }

            available_cols = {k: v for k, v in score_cols.items() if v in df.columns}
            print(f"Available score columns: {list(available_cols.keys())}")

            # 1. Bootstrap AUC CIs
            print("\n--- Bootstrap AUC 95% CIs ---")
            for name, col in available_cols.items():
                scores = df[col].values
                valid = ~np.isnan(scores)
                if valid.sum() < 2:
                    continue
                ci = bootstrap_auc_ci(y[valid], scores[valid], N_BOOTSTRAP)
                results.append({
                    "comparison": f"{name}_auc_bootstrap",
                    "test_method": "bootstrap_95ci",
                    "statistic": ci["auc_mean"],
                    "p_value": np.nan,
                    "ci_lower": ci["auc_ci_low"],
                    "ci_upper": ci["auc_ci_high"],
                    "n_bootstrap": ci["n_valid"],
                    "notes": f"AUC bootstrap CI for {name}"
                })
                print(f"  {name}: AUC={ci['auc_mean']:.4f} [95% CI {ci['auc_ci_low']:.4f}-{ci['auc_ci_high']:.4f}]")

            # 2. DeLong tests
            print("\n--- DeLong Paired AUC Tests ---")
            comparisons = [
                ("architecture_only", "recurrence_only"),
                ("architecture_gated_final", "cfos_final"),
                ("architecture_gated_final", "architecture_only"),
                ("architecture_gated_final", "recurrence_only"),
                ("cfos_final", "recurrence_only"),
            ]
            for a_name, b_name in comparisons:
                if a_name not in available_cols or b_name not in available_cols:
                    continue
                sa = df[available_cols[a_name]].values
                sb = df[available_cols[b_name]].values
                valid = ~np.isnan(sa) & ~np.isnan(sb)
                if valid.sum() < 10:
                    continue
                dl = delong_roc_test(y[valid], sa[valid], sb[valid])
                results.append({
                    "comparison": f"{a_name}_vs_{b_name}",
                    "test_method": "DeLong",
                    "statistic": dl["z_statistic"],
                    "p_value": dl["p_value"],
                    "ci_lower": np.nan,
                    "ci_upper": np.nan,
                    "n_bootstrap": np.nan,
                    "notes": f"DeLong: auc_a={dl['auc_a']:.4f}, auc_b={dl['auc_b']:.4f}, delta={dl['delta_auc']:.4f}"
                })
                sig = "*" if dl["p_value"] < 0.05 else "ns"
                print(f"  {a_name} vs {b_name}: delta_AUC={dl['delta_auc']:.4f}, z={dl['z_statistic']:.2f}, p={dl['p_value']:.4f} {sig}")

            # 3. Paired bootstrap difference
            print("\n--- Paired Bootstrap AUC Differences ---")
            for a_name, b_name in comparisons[:3]:
                if a_name not in available_cols or b_name not in available_cols:
                    continue
                sa = df[available_cols[a_name]].values
                sb = df[available_cols[b_name]].values
                valid = ~np.isnan(sa) & ~np.isnan(sb)
                if valid.sum() < 10:
                    continue
                pb = paired_bootstrap_diff(y[valid], sa[valid], sb[valid], N_BOOTSTRAP)
                results.append({
                    "comparison": f"{a_name}_vs_{b_name}_bootstrap_diff",
                    "test_method": "paired_bootstrap_diff",
                    "statistic": pb["delta_auc_mean"],
                    "p_value": pb["p_value"],
                    "ci_lower": pb["delta_ci_low"],
                    "ci_upper": pb["delta_ci_high"],
                    "n_bootstrap": N_BOOTSTRAP,
                    "notes": "Paired bootstrap AUC difference test"
                })
                print(f"  {a_name} - {b_name}: delta={pb['delta_auc_mean']:.4f} [95% CI {pb['delta_ci_low']:.4f}-{pb['delta_ci_high']:.4f}], p={pb['p_value']:.4f}")

            # 4. Fisher enrichment tests
            print("\n--- Fisher Exact Top-N Enrichment ---")
            for name, col in available_cols.items():
                valid = ~df[col].isna() & ~df[label_col].isna()
                if valid.sum() < 20:
                    continue
                sub = df.loc[valid].copy()
                for top_frac in [0.01, 0.05, 0.10]:
                    fe = fisher_enrichment_test(sub, label_col, col, top_frac)
                    results.append({
                        "comparison": f"{name}_top{int(top_frac*100)}pct",
                        "test_method": "Fisher_exact",
                        "statistic": fe["odds_ratio"],
                        "p_value": fe["p_value"],
                        "ci_lower": np.nan,
                        "ci_upper": np.nan,
                        "n_bootstrap": fe["n_top"],
                        "notes": f"Top {top_frac*100:.0f}% enrichment, OR={fe['odds_ratio']:.2f}, positives_in_top={fe.get('n_label_top', 'NA')}"
                    })
                    sig = "*" if fe["p_value"] < 0.05 else "ns"
                    print(f"  {name} top {top_frac*100:.0f}%: OR={fe['odds_ratio']:.2f}, p={fe['p_value']:.4f} {sig}")

        else:
            print(f"Label column not found. Available columns: {list(df.columns[:20])}")

    # 5. FDR correction across all Fisher tests
    fisher_results = [r for r in results if r["test_method"] == "Fisher_exact"]
    if fisher_results:
        pvals = np.array([r["p_value"] for r in fisher_results])
        fdr_qvals = benjamini_hochberg(pvals)
        for i, r in enumerate(fisher_results):
            r["fdr_qvalue"] = fdr_qvals[i]
        print(f"\n--- FDR Correction (Benjamini-Hochberg) ---")
        print(f"  Applied to {len(fisher_results)} Fisher enrichment tests")

    # Save results
    out_df = pd.DataFrame(results)
    if "fdr_qvalue" in out_df.columns:
        out_df["fdr_qvalue"] = out_df["fdr_qvalue"].round(6)
    out_path = TABLES / "TableS_statistical_tests.csv"
    out_df.to_csv(out_path, index=False)
    print(f"\nResults saved to: {out_path}")
    print(f"Total tests: {len(results)}")
    print("=" * 70)


if __name__ == "__main__":
    main()
