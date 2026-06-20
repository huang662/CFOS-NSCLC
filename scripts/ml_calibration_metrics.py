#!/usr/bin/env python3
"""
ML Calibration and Decision Curve Analysis for CFOS-NSCLC

Computes:
1. Reliability diagram (calibration plot) with isotonic and Platt scaling
2. Brier score
3. Expected Calibration Error (ECE)
4. Decision Curve Analysis (DCA) for top-k% candidate selection thresholds

Outputs:
- results/tables/ml_calibration_metrics.csv
- results/figures/calibration_reliability_diagram.png
- results/figures/decision_curve_analysis.png
"""

import os, sys, warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from sklearn.calibration import calibration_curve, CalibratedClassifierCV
from sklearn.isotonic import IsotonicRegression
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import brier_score_loss
from sklearn.ensemble import RandomForestClassifier
from scipy.stats import percentileofscore
from scipy.interpolate import interp1d

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.makedirs(os.path.join(ROOT, "results", "tables"), exist_ok=True)
os.makedirs(os.path.join(ROOT, "results", "figures"), exist_ok=True)

warnings.filterwarnings("ignore")

# ── Load data ──────────────────────────────────────────────────────────
features_path = os.path.join(ROOT, "results", "tables", "cfos_features.tsv")
ranked_path = os.path.join(ROOT, "results", "tables", "cfos_ranked.tsv")
val_path = os.path.join(ROOT, "results", "tables", "patient_rnaseq_caller_validation.tsv")

print(f"Loading features from {features_path} ...")
features = pd.read_csv(features_path, sep="\t")

print(f"Loading ranked scores from {ranked_path} ...")
ranked = pd.read_csv(ranked_path, sep="\t")

print(f"Loading validation labels from {val_path} ...")
val = pd.read_csv(val_path, sep="\t")

# ── Merge score with label ─────────────────────────────────────────────
# Determine the key column for merging (fusion identifier)
key_col = None
for col in ["fusion", "fusion_gene_pair", "gene_pair", "fusion_id"]:
    if col in ranked.columns and col in val.columns:
        key_col = col
        break

if key_col is None:
    # Fallback: use index alignment
    print("WARNING: No common merge key found. Using index-aligned approach.")
    df = ranked[["cfos_final"]].copy()
    df["label"] = val["patient_caller_recovered"].values[:len(df)]
else:
    df = ranked.merge(val[[key_col, "patient_caller_recovered"]], on=key_col, how="inner")
    df["label"] = df["patient_caller_recovered"].astype(int)

df["cfos_final"] = df["cfos_final"].fillna(0)
# Min-max normalize CFOS scores to [0,1] for calibration
def minmax_norm(x):
    mn, mx = x.min(), x.max()
    return (x - mn) / (mx - mn) if mx > mn else np.zeros_like(x)

y_true = df["label"].values
y_prob_raw = df["cfos_final"].values
y_prob = minmax_norm(y_prob_raw)

N = len(df)
n_pos = int(y_true.sum())
n_neg = N - n_pos
print(f"\nTotal candidates: {N}, Positive (patient-supported): {n_pos} ({100*n_pos/N:.2f}%)")
print(f"CFOS score range: [{y_prob_raw.min():.4f}, {y_prob_raw.max():.4f}] → normalized to [0,1]")

# Also use "A_structure" score for architecture-only calibration
if "A_structure" in ranked.columns:
    if key_col:
        df_a = ranked.merge(val[[key_col, "patient_caller_recovered"]], on=key_col, how="inner")
    else:
        df_a = ranked.copy()
        df_a["label"] = val["patient_caller_recovered"].values[:len(df_a)]
    y_prob_struct_raw = df_a["A_structure"].fillna(0).values
    y_prob_struct = minmax_norm(y_prob_struct_raw)
else:
    y_prob_struct = None

# ── 1. Calibration Plot (Reliability Diagram) ──────────────────────────
print("\nComputing calibration curves ...")
n_bins = 10

fig, axes = plt.subplots(1, 2, figsize=(12, 5.5))

for ax, yp, title, color in [
    (axes[0], y_prob, "CFOS-final (ensemble)", "steelblue"),
    (axes[1], y_prob_struct, "Architecture-only", "darkorange") if y_prob_struct is not None else (None, None, None, None)
]:
    if yp is None:
        continue

    # Standard calibration curve with uniform binning
    prob_true, prob_pred = calibration_curve(y_true, yp, n_bins=n_bins, strategy="uniform")

    # Brier score
    brier = brier_score_loss(y_true, yp)

    # ECE (Expected Calibration Error) - uniform binning
    bin_edges = np.linspace(0, 1, n_bins + 1)
    ece = 0.0
    bin_stats = []
    for i in range(n_bins):
        mask = (yp >= bin_edges[i]) & (yp < bin_edges[i + 1])
        if mask.sum() == 0:
            continue
        bin_conf = yp[mask].mean()
        bin_acc = y_true[mask].mean()
        bin_weight = mask.sum() / N
        ece += bin_weight * abs(bin_acc - bin_conf)
        bin_stats.append((bin_conf, bin_acc, mask.sum()))

    ax.plot([0, 1], [0, 1], "k--", alpha=0.3, label="Perfect calibration")
    ax.plot(prob_pred, prob_true, "s-", color=color, markersize=8, linewidth=2,
            label=f"CFOS (Brier={brier:.4f}, ECE={ece:.4f})")

    # Histogram of predicted probabilities
    ax2 = ax.twinx()
    ax2.hist(yp, bins=30, alpha=0.2, color=color, edgecolor="gray", linewidth=0.5)
    ax2.set_ylabel("Count", fontsize=9)
    ax2.set_ylim(0, N * 0.5)

    ax.set_xlabel("Predicted probability", fontsize=11)
    ax.set_ylabel("Observed fraction", fontsize=11)
    ax.set_title(title, fontsize=12, fontweight="bold")
    ax.legend(loc="upper left", fontsize=8)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.grid(True, alpha=0.3)

plt.tight_layout()
fig_path = os.path.join(ROOT, "results", "figures", "calibration_reliability_diagram.png")
fig.savefig(fig_path, dpi=200, bbox_inches="tight")
plt.close()
print(f"Saved: {fig_path}")

# ── 2. Decision Curve Analysis (DCA) ───────────────────────────────────
print("\nComputing Decision Curve Analysis ...")

def compute_net_benefit(y_true, y_prob, threshold, N_total=None):
    """Compute net benefit at given threshold probability."""
    if N_total is None:
        N_total = len(y_true)
    # Treat all
    treat_all = y_true.sum() / N_total - (1 - y_true.sum() / N_total) * (threshold / (1 - threshold))
    # Treat based on model: predict positive if y_prob >= threshold
    tp = ((y_prob >= threshold) & (y_true == 1)).sum()
    fp = ((y_prob >= threshold) & (y_true == 0)).sum()
    net_benefit = tp / N_total - fp / N_total * (threshold / (1 - threshold))
    treat_none = 0.0
    return net_benefit, treat_all, treat_none

# Thresholds for DCA (range relevant for top-k% selection)
# CFOS score ~ 0.0-1.0 → thresholds 0.01 to 0.30 (top 1% to top 30%)
thresholds = np.linspace(0.005, 0.40, 80)

dca_results = []
for score_name, yp in [("CFOS-final", y_prob)] + \
                       ([("Architecture-only", y_prob_struct)] if y_prob_struct is not None else []):
    for thresh in thresholds:
        nb, treat_all, treat_none = compute_net_benefit(y_true, yp, thresh)
        dca_results.append({
            "score": score_name,
            "threshold": thresh,
            "net_benefit": nb,
            "treat_all": treat_all,
            "treat_none": treat_none,
            "n_treated": int((yp >= thresh).sum()),
            "tp": int(((yp >= thresh) & (y_true == 1)).sum()),
        })

dca_df = pd.DataFrame(dca_results)
dca_out = os.path.join(ROOT, "results", "tables", "decision_curve_analysis.csv")
dca_df.to_csv(dca_out, index=False)
print(f"Saved: {dca_out}")

# Plot DCA
fig, ax = plt.subplots(figsize=(9, 6))

colors = {"CFOS-final": "steelblue", "Architecture-only": "darkorange"}
for score_name in dca_df["score"].unique():
    sub = dca_df[dca_df["score"] == score_name]
    ax.plot(sub["threshold"], sub["net_benefit"], linewidth=2.5,
            color=colors.get(score_name, "gray"), label=f"{score_name}")

# Reference lines
ax.plot(sub["threshold"], sub["treat_all"], "k--", alpha=0.5, label="Treat all")
ax.axhline(y=0, color="gray", linestyle=":", alpha=0.5, label="Treat none")

# Mark the CFOS top-5% threshold
top5_thresh = ranked["cfos_final"].quantile(0.95)
ax.axvline(x=top5_thresh, color="red", linestyle="--", alpha=0.7,
           label=f"CFOS top-5% cutoff ({top5_thresh:.3f})")

ax.set_xlabel("Threshold probability", fontsize=12)
ax.set_ylabel("Net benefit", fontsize=12)
ax.set_title("Decision Curve Analysis: CFOS-NSCLC Candidate Selection", fontsize=13, fontweight="bold")
ax.legend(loc="upper right", fontsize=9)
ax.set_xlim(0, 0.35)
ax.grid(True, alpha=0.3)

# Annotate clinical interpretation
ax.text(0.30, ax.get_ylim()[1]*0.9, "→ More selective", fontsize=8, color="gray", ha="right")
ax.text(0.01, ax.get_ylim()[1]*0.9, "More inclusive ←", fontsize=8, color="gray", ha="left")

plt.tight_layout()
dca_fig_path = os.path.join(ROOT, "results", "figures", "decision_curve_analysis.png")
fig.savefig(dca_fig_path, dpi=200, bbox_inches="tight")
plt.close()
print(f"Saved: {dca_fig_path}")

# ── 3. Calibration metrics table ───────────────────────────────────────
print("\nComputing calibration metrics for all scores ...")

metrics_rows = []
for score_col in df.columns:
    if score_col in ["label", "fusion", "fusion_gene_pair", "gene_pair", "fusion_id",
                     "patient_caller_recovered", "patient_sample_n", key_col]:
        continue
    # Skip non-numeric columns
    if not np.issubdtype(df[score_col].dtype, np.number):
        continue
    yp = df[score_col].fillna(0).values
    # Normalize if values outside [0,1]
    if yp.max() > 1 or yp.min() < 0:
        yp = minmax_norm(yp)
    brier = brier_score_loss(y_true, yp)
    prob_true, prob_pred = calibration_curve(y_true, yp, n_bins=10, strategy="uniform")
    # ECE
    bin_edges = np.linspace(0, 1, 11)
    ece = 0.0
    for i in range(10):
        mask = (yp >= bin_edges[i]) & (yp < bin_edges[i+1])
        if mask.sum() == 0:
            continue
        ece += (mask.sum()/N) * abs(y_true[mask].mean() - yp[mask].mean())
    # AUC as reference
    try:
        from sklearn.metrics import roc_auc_score
        auc = roc_auc_score(y_true, yp) if len(np.unique(y_true)) > 1 else np.nan
    except Exception:
        auc = np.nan

    metrics_rows.append({
        "score": score_col,
        "brier_score": round(brier, 6),
        "ece": round(ece, 6),
        "auc": round(auc, 6) if not np.isnan(auc) else "N/A",
        "n_bins_used": 10,
    })

metrics_df = pd.DataFrame(metrics_rows)
metrics_out = os.path.join(ROOT, "results", "tables", "ml_calibration_metrics.csv")
metrics_df.to_csv(metrics_out, index=False)
print(f"Saved: {metrics_out}")
print(f"\nCalibration metrics summary:")
print(metrics_df.to_string(index=False))

# ── 4. Summary statistics ──────────────────────────────────────────────
summary = {
    "n_total": N,
    "n_positive": n_pos,
    "n_negative": n_neg,
    "prevalence": round(n_pos / N, 6),
    "cfos_brier": round(brier_score_loss(y_true, y_prob), 6),
    "cfos_auc": round(metrics_df[metrics_df["score"] == "cfos_final"]["auc"].values[0], 6)
        if "cfos_final" in metrics_df["score"].values else None,
}

summary_path = os.path.join(ROOT, "results", "tables", "ml_calibration_summary.json")
import json
with open(summary_path, "w") as f:
    json.dump(summary, f, indent=2)
print(f"\nSaved summary: {summary_path}")
print("ML calibration analysis complete.")
