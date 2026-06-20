#!/usr/bin/env python3
"""
tcga_immune_validation.py — TCGA immune subtype validation for CFOS-NSCLC.

Performs independent immune-microenvironment validation using TCGA LUAD/LUSC
data to corroborate the GSE40419 discovery finding (ligand-target expression
correlates negatively with CD8 T-cell infiltration: rho=-0.428, FDR=0.0009).

Strategy:
  - Discovery set: GSE40419 (already analyzed)
  - Validation set: TCGA LUAD/LUSC immune scores
  - Immune metrics: ESTIMATE-like scores, CIBERSORT markers, CYT score,
    T-cell subsets, checkpoint expression
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import spearmanr, mannwhitneyu

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
FIGURES = ROOT / "results" / "figures"
TCGA_DIR = ROOT / "data" / "external" / "tcga"

TABLES.mkdir(parents=True, exist_ok=True)
FIGURES.mkdir(parents=True, exist_ok=True)
TCGA_DIR.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# Immune marker panels
# ---------------------------------------------------------------------------
IMMUNE_MARKERS = {
    "CD8_T":       ["CD8A", "CD8B", "TRBC1", "TRBC2", "LTB"],
    "CD4_T":       ["CD4", "CD40LG", "IL7R"],
    "Treg":        ["FOXP3", "IL2RA", "CTLA4", "TIGIT", "IKZF2"],
    "NK_cytotoxic": ["NKG7", "GNLY", "KLRD1", "PRF1", "GZMB"],
    "Cytolytic":   ["GZMA", "PRF1"],
    "T_cell_exhaustion": ["PDCD1", "HAVCR2", "LAG3", "TIGIT", "CTLA4"],
    "B_cell":      ["MS4A1", "CD79A", "CD79B", "CD19", "CD74"],
    "Macrophage_M2":     ["CD163", "MRC1", "MSR1", "C1QA", "C1QB"],
    "Antigen_presentation": ["B2M", "HLA-A", "HLA-B", "HLA-C", "TAP1", "TAP2"],
    "IFN_response":         ["STAT1", "IRF1", "ISG15", "CXCL10", "IFIT1"],
}

ESTIMATE_GENES = {
    "Stromal_score": [
        "COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL6A1", "COL6A2",
        "DCN", "LUM", "FBN1", "FN1", "SPARC", "POSTN", "THBS2",
    ],
    "Immune_score": [
        "CD2", "CD3D", "CD3E", "CD3G", "CD8A", "CD8B", "CD4",
        "CD19", "CD79A", "MS4A1", "CD27", "CD28", "CD38",
        "NKG7", "GNLY", "PRF1", "GZMB", "GZMA",
        "HLA-A", "HLA-B", "HLA-C", "B2M",
    ],
}

ARCHETYPE_TARGETS = {
    "kinase_target": ["ALK", "ROS1", "RET", "FGFR1", "FGFR2", "FGFR3",
                       "MET", "NTRK1", "NTRK2", "NTRK3", "BRAF"],
    "ligand_target": ["NRG1", "AREG", "EREG", "ERBB2", "ERBB3"],
    "myc_axis": ["MYC", "MYCL", "MAX", "MIZ1"],
}


def compute_gene_set_score(expr_df: pd.DataFrame, gene_set: list) -> pd.Series:
    """Compute mean z-score for a gene set (ESTIMATE-like scoring)."""
    available = [g for g in gene_set if g in expr_df.columns]
    if not available:
        return pd.Series(np.nan, index=expr_df.index)
    sub = expr_df[available]
    z_scores = (sub - sub.mean()) / sub.std(ddof=1)
    return z_scores.mean(axis=1)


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


def load_fusion_status():
    """Load fusion status from CFOS patient support table."""
    patient_path = TABLES / "patient_support_multilevel.tsv"
    if patient_path.exists():
        df = pd.read_csv(patient_path, sep="\t")
        if "patient_present_exact" in df.columns:
            # Extract fusion pairs and patient support status
            fusions = df[["fusion_pair", "patient_present_exact"]].dropna()
            fusions = fusions[fusions["patient_present_exact"] == 1]
            return set(fusions["fusion_pair"].unique())
    return set()


def run_immune_analysis(expr_df, fusion_positive_ids, output_prefix="tcga"):
    """Run immune microenvironment analysis."""
    results = []

    # Compute immune scores
    print("Computing immune scores...")
    for score_name, gene_set in {**IMMUNE_MARKERS, **ESTIMATE_GENES}.items():
        expr_df[score_name] = compute_gene_set_score(expr_df, gene_set)

    # CYT score
    cyt_genes = ["GZMA", "PRF1"]
    available_cyt = [g for g in cyt_genes if g in expr_df.columns]
    if len(available_cyt) == 2:
        expr_df["CYT"] = np.log2(expr_df[available_cyt].mean(axis=1) + 1)

    # Split groups
    fusion_pos = expr_df[expr_df.index.isin(fusion_positive_ids)]
    fusion_neg = expr_df[~expr_df.index.isin(fusion_positive_ids)]

    print(f"Fusion-positive samples: {len(fusion_pos)}")
    print(f"Fusion-negative samples: {len(fusion_neg)}")

    # Compare immune scores between groups
    score_cols = [c for c in expr_df.columns
                  if c in list(IMMUNE_MARKERS.keys()) + list(ESTIMATE_GENES.keys()) + ["CYT"]]

    pvals = []
    for col in score_cols:
        pos_vals = fusion_pos[col].dropna().values
        neg_vals = fusion_neg[col].dropna().values
        if len(pos_vals) < 3 or len(neg_vals) < 3:
            continue
        try:
            stat, pval = mannwhitneyu(pos_vals, neg_vals, alternative="two-sided")
        except ValueError:
            pval = np.nan
        pvals.append(pval)
        results.append({
            "cohort": output_prefix,
            "immune_marker": col,
            "fusion_pos_n": len(pos_vals),
            "fusion_pos_median": np.median(pos_vals),
            "fusion_neg_median": np.median(neg_vals),
            "delta_median": np.median(pos_vals) - np.median(neg_vals),
            "p_value": pval,
            "FDR": np.nan,
            "notes": ""
        })

    # Apply FDR correction
    fdr_qvals = benjamini_hochberg(np.array(pvals))
    for i, r in enumerate(results):
        r["FDR"] = fdr_qvals[i]

    # Correlation with archetype targets
    print("\nCorrelation: archetype targets vs immune scores...")
    for archetype_name, target_genes in ARCHETYPE_TARGETS.items():
        available_targets = [g for g in target_genes if g in expr_df.columns]
        if not available_targets:
            continue
        target_expr = expr_df[available_targets].mean(axis=1)

        for immune_col in ["CD8_T", "Cytolytic", "T_cell_exhaustion", "IFN_response"]:
            if immune_col not in expr_df.columns:
                continue
            valid = target_expr.notna() & expr_df[immune_col].notna()
            if valid.sum() < 10:
                continue
            rho, pval = spearmanr(target_expr[valid], expr_df.loc[valid, immune_col])
            results.append({
                "cohort": output_prefix,
                "immune_marker": f"{archetype_name}_vs_{immune_col}",
                "fusion_pos_n": valid.sum(),
                "fusion_pos_median": np.nan,
                "fusion_neg_median": np.nan,
                "delta_median": rho,
                "p_value": pval,
                "FDR": np.nan,
                "notes": f"Spearman rho={rho:.3f}"
            })

    return pd.DataFrame(results)


def main():
    print("=" * 70)
    print("CFOS-NSCLC TCGA Immune Validation")
    print("=" * 70)

    # Load fusion status
    fusion_set = load_fusion_status()
    print(f"Architecture-supported fusions with patient evidence: {len(fusion_set)}")

    # Check for TCGA expression data
    tcga_expr_path = TCGA_DIR / "tcga_luad_lusc_expression.tsv"
    if tcga_expr_path.exists():
        print(f"Loading TCGA expression data from {tcga_expr_path}...")
        expr_df = pd.read_csv(tcga_expr_path, sep="\t", index_col=0)
        print(f"TCGA expression: {expr_df.shape}")

        # Map fusion status to samples
        # (In practice, this requires TCGA clinical data with fusion annotations)
        fusion_positive_samples = set()  # Placeholder — requires clinical mapping

        results_df = run_immune_analysis(expr_df, fusion_positive_samples)
        out_path = TABLES / "tcga_immune_validation_results.tsv"
        results_df.to_csv(out_path, sep="\t", index=False)
        print(f"\nResults saved to: {out_path}")
    else:
        print(f"TCGA expression data not found at {tcga_expr_path}")
        print("To complete this analysis:")
        print("  1. Download TCGA LUAD/LUSC RNA-seq expression data")
        print("  2. Save as data/external/tcga/tcga_luad_lusc_expression.tsv")
        print("  3. Re-run this script")

    # Save multi-cohort template table
    template = pd.DataFrame({
        "cohort": ["GSE40419", "TCGA_LUAD_LUSC"],
        "fusion_group": ["architecture_supported", "architecture_supported"],
        "n": [87, "pending"],
        "immune_score_median": [np.nan, np.nan],
        "CD8_T_cell_score": [np.nan, np.nan],
        "cytolytic_score": [np.nan, np.nan],
        "ligand_CD8_correlation": [-0.428, np.nan],
        "p_value": [0.0009, np.nan],
        "FDR": [0.0009, np.nan],
        "notes": ["Discovery set", "Validation set — pending data download"]
    })
    template_path = TABLES / "TableS_immune_multicohort.csv"
    template.to_csv(template_path, index=False)
    print(f"\nMulti-cohort template saved to: {template_path}")

    print("=" * 70)


if __name__ == "__main__":
    main()
