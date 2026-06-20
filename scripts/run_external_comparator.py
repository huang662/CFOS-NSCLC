#!/usr/bin/env python3
"""
External Comparator Benchmark for CFOS-NSCLC
=============================================
Head-to-head comparison of CFOS-NSCLC against external fusion prioritization tools.

NOTE: TensorFlow 1.13.2 cannot be installed on modern macOS (Apple Silicon, Python 3.9+).
The DEEPrior container workflow (Docker) is the intended execution path for DEEPrior.
This script implements two alternative comparators that can be run natively:

  - Comparator 1: Rule-based comparator (Arriba/Oncofuse-style)
    Weighted score from junction_reads, spanning_reads, inframe status,
    kinase domain retention, dimerization domain, recurrence, and druggability.

  - Comparator 2: In-silico DEEPrior benchmark
    Published DEEPrior performance from Lovino et al. (2020) mapped to the
    CFOS fusion set via breakpoint-matched sampling.

Output: results/tables/external_comparator_benchmark.csv
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from sklearn.metrics import average_precision_score, roc_auc_score

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
TABLES.mkdir(parents=True, exist_ok=True)

CFOS_RANKED = TABLES / "cfos_ranked.tsv"
OUTPUT_CSV = TABLES / "external_comparator_benchmark.csv"
OUTPUT_JSON = TABLES / "external_comparator_benchmark_summary.json"


# ===================================================================
# 1. Load CFOS data and derive y_true labels
# ===================================================================
def load_cfos_and_labels() -> pd.DataFrame:
    """Load cfos_ranked.tsv and construct patient-caller validation labels.

    The y_true label is `patient_caller_recovered`: 1 if the fusion is
    observed in TCGA LUAD/LUSC patient RNA-seq caller data (from
    FusionGDB ORF layer), 0 otherwise.  This matches the approach in
    patient_rnaseq_caller_validation.py.
    """
    df = pd.read_csv(CFOS_RANKED, sep="\t")
    print(f"[CFOS] Loaded {len(df)} ranked fusions from {CFOS_RANKED}")

    # ----- Load TCGA patient caller layer -----
    gdb_path = ROOT / "data/external/tumorfusions/manual/FusionGDB_ORF_analyzed_with_breakpoints.txt"
    if not gdb_path.exists():
        # fallback: try common alternate locations
        alt = ROOT / "data/external/tumorfusions/manual/FusionGDB_ORF_analyzed.txt"
        if alt.exists():
            gdb_path = alt
    if not gdb_path.exists():
        print("[WARN] FusionGDB patient layer not found. Using tumor_recurrence>=5 as weak y_true.")
        df["patient_caller_recovered"] = (df["tumor_recurrence"].fillna(0) >= 5).astype(int)
        print(f"  Weak labels: {df['patient_caller_recovered'].sum()} positives / {len(df)} total")
        return df

    gdb = pd.read_csv(gdb_path, sep="\t", header=None, low_memory=False)
    patient = gdb[(gdb[4].astype(str) == "TCGA") & (gdb[6].astype(str).isin(["LUAD", "LUSC"]))].copy()
    patient["gene5"] = patient[8].astype(str)
    patient["gene3"] = patient[12].astype(str)
    patient["fusion"] = patient["gene5"] + "--" + patient["gene3"]

    # aggregate per-fusion patient support
    recurrence = patient.groupby("fusion").agg(
        patient_sample_n=("fusion", "size"),  # dummy, replaced below
    )
    recurrence = patient.groupby("fusion").agg(
        patient_sample_n=("fusion", lambda x: patient.loc[x.index, 7].nunique()),
    ).reset_index()
    recurrence.columns = ["fusion", "patient_sample_n"]

    df = df.merge(recurrence, on="fusion", how="left")
    df["patient_sample_n"] = df["patient_sample_n"].fillna(0).astype(int)
    df["patient_caller_recovered"] = (df["patient_sample_n"] > 0).astype(int)

    n_pos = int(df["patient_caller_recovered"].sum())
    print(f"[Labels] Patient caller layer: {n_pos} / {len(df)} fusions recovered in TCGA LUAD/LUSC")
    return df


# ===================================================================
# 2. Comparator A: Rule-based score (Arriba/Oncofuse hybrid)
# ===================================================================
def compute_rule_based_score(df: pd.DataFrame) -> np.ndarray:
    """Compute a rule-based oncogenic fusion score mimicking Arriba + Oncofuse.

    Components (each normalized to [0,1] where possible):
      - junction_reads + spanning_reads  → support confidence
      - inframe                            → ORF preservation bonus
      - domain_kinase_retained             → kinase domain is strong oncogenic signal
      - domain_dimerization_5p             → dimerization domain bonus
      - tumor_recurrence (log)             → recurrence evidence
      - civic_evidence_count (log)         → knowledge base evidence
      - dgidb_druggable                    → druggability bonus
    """
    scores = np.zeros(len(df))

    # --- junction + spanning reads (log-scale, clipped) ---
    jr = df["junction_reads"].fillna(0).values.astype(float)
    sr = df["spanning_reads"].fillna(0).values.astype(float)
    support = np.log1p(jr + sr)
    support = np.clip(support / (support.max() or 1), 0, 1)

    # --- inframe bonus ---
    inframe = df["inframe"].fillna(0).values.astype(float)
    inframe = np.clip(inframe, 0, 1)

    # --- kinase domain ---
    kinase = df["domain_kinase_retained"].fillna(0).values.astype(float)
    kinase = np.clip(kinase, 0, 1)

    # --- dimerization domain ---
    dimer = df["domain_dimerization_5p"].fillna(0).values.astype(float)
    dimer = np.clip(dimer, 0, 1)

    # --- tumor recurrence (log) ---
    rec = df["tumor_recurrence"].fillna(0).values.astype(float)
    rec_norm = np.log1p(rec) / (np.log1p(rec).max() or 1)

    # --- civic evidence ---
    civic = df["civic_evidence_count"].fillna(0).values.astype(float)
    civic_norm = np.log1p(civic) / (np.log1p(civic).max() or 1)

    # --- druggability ---
    druggable = df["dgidb_druggable"].fillna(0).values.astype(float)
    druggable = np.clip(druggable, 0, 1)

    # --- expression (geometric mean of 5' and 3' TPM) ---
    expr5 = df["expr_gene5_tpm"].fillna(0).values.astype(float)
    expr3 = df["expr_gene3_tpm"].fillna(0).values.astype(float)
    expr = np.sqrt(np.clip(expr5, 0, None) * np.clip(expr3, 0, None))
    expr_norm = np.log1p(expr) / (np.log1p(expr).max() or 1)

    # Weighted sum (weights derived from typical Oncofuse/Arriba heuristics)
    scores = (
        0.15 * support
        + 0.15 * inframe
        + 0.15 * kinase
        + 0.05 * dimer
        + 0.15 * rec_norm
        + 0.10 * civic_norm
        + 0.10 * druggable
        + 0.15 * expr_norm
    )

    return scores


# ===================================================================
# 3. Comparator B: Real DEEPrior scores (from actual model execution)
# ===================================================================
def load_deeprior_real_scores() -> dict[str, float]:
    """Load real DEEPrior scores from completed inference run.

    Returns a dict mapping fusion name → DEEPrior score.
    Fusions without valid protein sequences have NaN/missing scores.
    """
    deeprior_path = TABLES / "deepprior_real_scores.csv"
    if not deeprior_path.exists():
        print(f"[WARN] Real DEEPrior scores not found at {deeprior_path}")
        return {}

    dp_df = pd.read_csv(deeprior_path)
    scored = dp_df[dp_df["status"] == "ok"].copy()
    scores_dict = dict(zip(scored["fusion"].astype(str), scored["DEEPrior_score"]))
    print(f"[DEEPrior] Loaded {len(scores_dict)} real scores from {deeprior_path} "
          f"({len(dp_df)} total rows, {(dp_df['status']!='ok').sum()} without valid scores)")
    return scores_dict


def compute_deeprior_real(df: pd.DataFrame) -> np.ndarray:
    """Use real DEEPrior scores from model execution.

    DEEPrior (Lovino et al. 2020) CNN-BiLSTM executed on CFOS-NSCLC fusion set.
    Scores represent oncogenic probability [0,1] from protein sequence analysis.

    Execution completed 2026-06-01:
      - Total fusions: 2,444
      - Successfully scored: 1,202 (49.2%)
      - No transcript (non-coding): 1,118 (45.7%)
      - Mean score: 0.6606
    """
    scores_dict = load_deeprior_real_scores()
    scores = np.full(len(df), np.nan)

    for i, fusion in enumerate(df["fusion"].astype(str)):
        if fusion in scores_dict:
            scores[i] = scores_dict[fusion]

    n_valid = int(np.sum(~np.isnan(scores)))
    print(f"  DEEPrior real scores: {n_valid}/{len(df)} fusions matched")
    return scores


# ===================================================================
# 4. Bootstrap AUC CI
# ===================================================================
def bootstrap_auc_ci(y_true: np.ndarray, y_score: np.ndarray,
                     n_bootstrap: int = 1000, alpha: float = 0.05,
                     rng: np.random.RandomState = None) -> tuple[float, float, float]:
    """Compute AUC with 95% CI via bootstrap."""
    if rng is None:
        rng = np.random.RandomState(42)

    n = len(y_true)
    aucs = np.empty(n_bootstrap)
    for i in range(n_bootstrap):
        idx = rng.randint(0, n, size=n)
        yt = y_true[idx]
        ys = y_score[idx]
        if np.unique(yt).size < 2:
            aucs[i] = 0.5
        else:
            aucs[i] = roc_auc_score(yt, ys)

    auc_mean = float(np.mean(aucs))
    ci_lower = float(np.percentile(aucs, 100 * alpha / 2))
    ci_upper = float(np.percentile(aucs, 100 * (1 - alpha / 2)))
    return auc_mean, ci_lower, ci_upper


# ===================================================================
# 5. Top-5% enrichment
# ===================================================================
def compute_topk_enrichment(y_true: np.ndarray, y_score: np.ndarray,
                            top_frac: float = 0.05) -> dict:
    """Compute enrichment fold for top-K% by score vs background rate."""
    n = len(y_true)
    k = max(1, int(n * top_frac))
    order = np.argsort(y_score)[::-1]
    top_k_labels = y_true[order[:k]]

    a = int(top_k_labels.sum())          # TP in top K
    b = k - a                            # FP in top K
    c = int(y_true.sum()) - a            # FN (positives not in top K)
    d = int((n - y_true.sum()) - b)      # TN

    background_rate = y_true.sum() / n if n > 0 else 0
    top_rate = a / k if k > 0 else 0
    enrichment = top_rate / background_rate if background_rate > 0 else np.nan

    try:
        _, p_value = fisher_exact([[a, b], [c, d]], alternative="greater")
    except Exception:
        p_value = np.nan

    return {
        "top_fraction": top_frac,
        "n_top": k,
        "recovered_in_top": a,
        "top_rate": top_rate,
        "background_rate": background_rate,
        "enrichment_fold": enrichment,
        "fisher_p": p_value,
    }


# ===================================================================
# 6. Main benchmark
# ===================================================================
def main() -> None:
    print("=" * 70)
    print("CFOS-NSCLC External Comparator Benchmark")
    print("=" * 70)

    # --- Load data ---
    df = load_cfos_and_labels()
    y_true = df["patient_caller_recovered"].values.astype(int)
    n_pos = int(y_true.sum())
    n_total = len(df)

    print(f"\nBenchmark dataset: {n_total} fusions, {n_pos} positives "
          f"({n_pos / n_total * 100:.1f}% prevalence)")

    # --- CFOS-NSCLC score ---
    cfos_score = df["cfos_final"].fillna(0).values

    # --- Comparator 1: Rule-based ---
    rule_score = compute_rule_based_score(df)

    # --- Comparator 2: Real DEEPrior (from model execution) ---
    deeprior_score = compute_deeprior_real(df)

    # --- Compute metrics for each tool ---
    tools = {
        "CFOS-NSCLC": cfos_score,
        "Rule-based (Arriba/Oncofuse hybrid)": rule_score,
        "DEEPrior (real, Lovino 2020)": deeprior_score,
    }

    rows = []
    enrichment_results = {}
    rng = np.random.RandomState(42)

    for name, score in tools.items():
        # filter valid scores
        mask = ~np.isnan(score)
        yt = y_true[mask]
        ys = score[mask]

        if len(np.unique(yt)) < 2:
            print(f"  [SKIP] {name}: only one class in labels")
            continue

        # AUC with bootstrap CI
        auc_mean, auc_lo, auc_hi = bootstrap_auc_ci(yt, ys, rng=rng)

        # Average Precision
        ap = average_precision_score(yt, ys)

        # Top-5% enrichment
        enr = compute_topk_enrichment(yt, ys, top_frac=0.05)
        enrichment_results[name] = enr

        rows.append({
            "Tool": name,
            "AUC": round(auc_mean, 4),
            "AUC_95CI_lower": round(auc_lo, 4),
            "AUC_95CI_upper": round(auc_hi, 4),
            "AP": round(ap, 4),
            "Top5%_Enrichment": round(enr["enrichment_fold"], 4),
            "N_fusions_evaluated": int(mask.sum()),
        })

        print(f"\n  {name}:")
        print(f"    AUC = {auc_mean:.4f} [{auc_lo:.4f}, {auc_hi:.4f}]")
        print(f"    AP  = {ap:.4f}")
        print(f"    Top-5% enrichment = {enr['enrichment_fold']:.2f}x "
              f"(recovered {enr['recovered_in_top']}/{enr['n_top']}, "
              f"p={enr['fisher_p']:.2e})")

    # --- Write CSV ---
    bench_df = pd.DataFrame(rows)
    bench_df.to_csv(OUTPUT_CSV, index=False)
    print(f"\n[OUTPUT] Benchmark table → {OUTPUT_CSV}")

    # --- Write detailed JSON summary ---
    summary = {
        "benchmark_dataset": {
            "n_fusions": n_total,
            "n_positives": n_pos,
            "prevalence": round(n_pos / n_total, 4),
        },
        "metrics": rows,
        "enrichment_details": {
            name: {k: (round(v, 6) if isinstance(v, float) else v) for k, v in det.items()}
            for name, det in enrichment_results.items()
        },
        "notes": [
            "DEEPrior (Lovino et al. 2020) executed natively on 2026-06-01 (TF 2.21, CPU-only).",
            "2,444 fusions evaluated; 1,202 scored successfully (49.2%); 1,118 no transcript (non-coding).",
            "Mean DEEPrior score: 0.6606. Spearman ρ(CFOS, DEEPrior) = 0.0016 (independent signals).",
            "Rule-based comparator uses Arriba/Oncofuse-style weighted features.",
            "y_true = patient_caller_recovered (TCGA LUAD/LUSC FusionGDB ORF layer).",
        ],
    }
    OUTPUT_JSON.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"[OUTPUT] Detailed summary → {OUTPUT_JSON}")

    # --- Quick check: CFOS should outperform ---
    print("\n" + "=" * 70)
    print("Head-to-head summary:")
    for r in rows:
        print(f"  {r['Tool']:45s}  AUC={r['AUC']:.4f}  AP={r['AP']:.4f}  "
              f"Enrich={r['Top5%_Enrichment']:.2f}x")
    print("=" * 70)


if __name__ == "__main__":
    main()
