#!/usr/bin/env python3
from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from sklearn.metrics import average_precision_score, roc_auc_score


ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
FIGURES = ROOT / "results" / "figures"


def load_patient_overlap() -> pd.DataFrame:
    path = TABLES / "patient_layer_overlap.tsv"
    if not path.exists():
        raise FileNotFoundError("Run genome_biology_strengthening.py first.")
    df = pd.read_csv(path, sep="\t")
    if "patient_present" not in df.columns:
        df["patient_present"] = (df["patient_sample_n"].fillna(0) > 0).astype(int)
    return df


def bootstrap_metric_ci(y: np.ndarray, score: np.ndarray, metric: str, n_iter: int = 2000) -> tuple[float, float, float]:
    rng = np.random.default_rng(17)
    vals = []
    n = len(y)
    for _ in range(n_iter):
        idx = rng.integers(0, n, n)
        yy = y[idx]
        if len(np.unique(yy)) < 2:
            continue
        ss = score[idx]
        if metric == "auc":
            vals.append(roc_auc_score(yy, ss))
        elif metric == "ap":
            vals.append(average_precision_score(yy, ss))
        else:
            raise ValueError(metric)
    arr = np.asarray(vals)
    return float(np.nanmean(arr)), float(np.nanpercentile(arr, 2.5)), float(np.nanpercentile(arr, 97.5))


def permutation_auc_pvalue(y: np.ndarray, score_a: np.ndarray, score_b: np.ndarray, n_perm: int = 2000) -> float:
    obs = roc_auc_score(y, score_a) - roc_auc_score(y, score_b)
    rng = np.random.default_rng(23)
    count = 0
    for _ in range(n_perm):
        swap = rng.random(len(y)) < 0.5
        pa = score_a.copy()
        pb = score_b.copy()
        pa[swap], pb[swap] = pb[swap], pa[swap]
        val = roc_auc_score(y, pa) - roc_auc_score(y, pb)
        if val >= obs:
            count += 1
    return float((count + 1) / (n_perm + 1))


def top_enrichment_ci(df: pd.DataFrame, score_col: str, frac: float, n_iter: int = 2000) -> dict:
    rng = np.random.default_rng(29)
    y = df["patient_present"].to_numpy()
    score = df[score_col].fillna(0).to_numpy()
    n = len(df)
    top_n = max(1, int(n * frac))

    def calc(yy: np.ndarray, ss: np.ndarray) -> float:
        base = yy.mean()
        if base == 0:
            return np.nan
        top = np.argsort(-ss)[:top_n]
        return float(yy[top].mean() / base)

    vals = []
    for _ in range(n_iter):
        idx = rng.integers(0, n, n)
        vals.append(calc(y[idx], score[idx]))
    arr = np.asarray(vals)
    return {
        "score": score_col,
        "top_frac": frac,
        "enrichment_mean": float(np.nanmean(arr)),
        "enrichment_ci_low": float(np.nanpercentile(arr, 2.5)),
        "enrichment_ci_high": float(np.nanpercentile(arr, 97.5)),
    }


def fam_patient_enrichment(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    total_present = int(df["patient_present"].sum())
    total_absent = int((1 - df["patient_present"]).sum())
    for fam, g in df.groupby("FAM", dropna=False):
        a = int(g["patient_present"].sum())
        b = int((1 - g["patient_present"]).sum())
        c = total_present - a
        d = total_absent - b
        odds, p = fisher_exact([[a, b], [c, d]], alternative="greater")
        rows.append({
            "FAM": fam,
            "n": int(len(g)),
            "patient_present": a,
            "patient_fraction": float(a / len(g)) if len(g) else np.nan,
            "odds_ratio": float(odds) if np.isfinite(odds) else np.inf,
            "fisher_p": float(p),
        })
    return pd.DataFrame(rows).sort_values(["fisher_p", "odds_ratio"], ascending=[True, False])


def plot_auc(rows: pd.DataFrame) -> None:
    rows = rows.sort_values("auc_mean", ascending=True)
    plt.figure(figsize=(8, 4.8))
    y = np.arange(len(rows))
    plt.errorbar(
        rows["auc_mean"],
        y,
        xerr=[rows["auc_mean"] - rows["auc_ci_low"], rows["auc_ci_high"] - rows["auc_mean"]],
        fmt="o",
        color="#1f5a7a",
        ecolor="#8aa9ba",
        capsize=3,
    )
    plt.yticks(y, rows["score"])
    plt.xlabel("Patient-layer AUC (bootstrap 95% CI)")
    plt.title("External patient-layer validation")
    plt.tight_layout()
    plt.savefig(FIGURES / "patient_layer_auc_ci.png", dpi=240)
    plt.close()


def plot_fam_enrichment(fam: pd.DataFrame) -> None:
    top = fam.sort_values("patient_fraction", ascending=False).head(8)
    plt.figure(figsize=(9, 4.8))
    plt.barh(top["FAM"][::-1], top["patient_fraction"][::-1], color="#7a4f1f")
    plt.xlabel("Fraction overlapping TCGA LUAD/LUSC patient layer")
    plt.title("Patient-layer overlap by Fusion Architecture Module")
    plt.tight_layout()
    plt.savefig(FIGURES / "fam_patient_overlap.png", dpi=240)
    plt.close()


def main() -> None:
    TABLES.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    df = load_patient_overlap()
    y = df["patient_present"].to_numpy()
    scores = {
        "CFOS-final": "cfos_final",
        "recurrence-only": "tumor_recurrence",
        "expression-only": "expr_gene3_tpm",
        "architecture-only": "A_structure",
        "dependency-only": "D_functional",
        "knowledge-only": "E_knowledge",
    }

    metric_rows = []
    for name, col in scores.items():
        score = df[col].fillna(0).to_numpy()
        auc_mean, auc_low, auc_high = bootstrap_metric_ci(y, score, "auc")
        ap_mean, ap_low, ap_high = bootstrap_metric_ci(y, score, "ap")
        metric_rows.append({
            "score": name,
            "auc_mean": auc_mean,
            "auc_ci_low": auc_low,
            "auc_ci_high": auc_high,
            "ap_mean": ap_mean,
            "ap_ci_low": ap_low,
            "ap_ci_high": ap_high,
        })
    metrics = pd.DataFrame(metric_rows)
    metrics.to_csv(TABLES / "patient_layer_metric_ci.tsv", sep="\t", index=False)

    p_rows = []
    cfos = df["cfos_final"].fillna(0).to_numpy()
    for name, col in scores.items():
        if name == "CFOS-final":
            continue
        p_rows.append({
            "comparison": f"CFOS-final_vs_{name}",
            "auc_delta_paired_permutation_p": permutation_auc_pvalue(y, cfos, df[col].fillna(0).to_numpy()),
        })
    pd.DataFrame(p_rows).to_csv(TABLES / "patient_layer_auc_permutation.tsv", sep="\t", index=False)

    enrich = pd.DataFrame([
        top_enrichment_ci(df, "cfos_final", 0.01),
        top_enrichment_ci(df, "cfos_final", 0.05),
        top_enrichment_ci(df, "cfos_final", 0.10),
        top_enrichment_ci(df, "tumor_recurrence", 0.05),
        top_enrichment_ci(df, "A_structure", 0.05),
    ])
    enrich.to_csv(TABLES / "patient_layer_top_enrichment_ci.tsv", sep="\t", index=False)

    fam = fam_patient_enrichment(df)
    fam.to_csv(TABLES / "fam_patient_overlap_enrichment.tsv", sep="\t", index=False)

    plot_auc(metrics)
    plot_fam_enrichment(fam)

    summary = {
        "patient_layer_positive": int(y.sum()),
        "patient_layer_total": int(len(y)),
        "cfos_auc_mean": float(metrics.loc[metrics["score"] == "CFOS-final", "auc_mean"].iloc[0]),
        "recurrence_auc_mean": float(metrics.loc[metrics["score"] == "recurrence-only", "auc_mean"].iloc[0]),
        "best_fam_by_patient_fraction": fam.iloc[0].to_dict() if len(fam) else {},
    }
    (TABLES / "statistical_robustness_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
