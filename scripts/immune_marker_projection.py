#!/usr/bin/env python3
"""
immune_marker_projection.py — Multi-cohort immune marker projection for CFOS-NSCLC.

Extends the GSE40419 immune analysis to support multiple independent datasets:
  - GSE40419 (discovery, n=87 NSCLC)
  - TCGA LUAD/LUSC (validation)
  - Optional: additional GEO datasets

Computes:
  - Immune/stromal scores (ESTIMATE-like)
  - T-cell infiltration markers
  - Cytolytic activity (CYT = GZMA + PRF1)
  - Immune checkpoint expression
  - Archetype target → immune score correlations
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, mannwhitneyu

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
FIGURES = ROOT / "results" / "figures"
DATA_EXT = ROOT / "data" / "external"

TABLES.mkdir(parents=True, exist_ok=True)
FIGURES.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# Immune marker panels (same as tcga_immune_validation.py)
# ---------------------------------------------------------------------------
IMMUNE_PANELS = {
    "CD8_T_cells": ["CD8A", "CD8B", "PRF1", "GZMB", "GZMA", "NKG7", "GNLY", "KLRD1"],
    "CD4_T_cells": ["CD4", "CD40LG", "IL7R", "ICOS"],
    "Treg": ["FOXP3", "IL2RA", "CTLA4", "TIGIT", "IKZF2", "TNFRSF18"],
    "B_cells": ["MS4A1", "CD79A", "CD79B", "CD19", "BLK", "FCRL5"],
    "NK_cells": ["NKG7", "GNLY", "KLRD1", "KLRF1", "NCR1"],
    "Macrophages_M2": ["CD163", "MRC1", "MSR1", "C1QA", "C1QB", "C1QC"],
    "Myeloid_DC": ["ITGAX", "CLEC10A", "CD1C", "FCER1A"],
    "Neutrophils": ["FCGR3B", "CSF3R", "CXCR2", "S100A8", "S100A9"],
    "IFN_gamma_response": ["STAT1", "IRF1", "ISG15", "CXCL10", "IFIT1", "IFIT3", "GBP1"],
    "Cytolytic_CYT": ["GZMA", "PRF1"],
    "Immune_checkpoint": ["PDCD1", "CD274", "PDCD1LG2", "CTLA4", "LAG3", "HAVCR2", "TIGIT"],
}

ESTIMATE_SCORES = {
    "Stromal_score": [
        "COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL6A1", "COL6A2",
        "DCN", "LUM", "FBN1", "FN1", "SPARC", "POSTN", "THBS2", "TNC",
    ],
    "Immune_score": [
        "CD2", "CD3D", "CD3E", "CD3G", "CD8A", "CD8B", "CD4",
        "CD19", "CD79A", "MS4A1", "CD27", "CD28", "CD38", "CD40",
        "NKG7", "GNLY", "PRF1", "GZMB", "GZMA", "GZMH",
        "HLA-A", "HLA-B", "HLA-C", "HLA-DRA", "B2M", "CIITA",
    ],
}

ARCHETYPE_TARGETS = {
    "kinase": ["ALK", "ROS1", "RET", "FGFR1", "FGFR2", "FGFR3",
               "MET", "NTRK1", "NTRK2", "NTRK3", "BRAF"],
    "ligand": ["NRG1", "AREG", "EREG", "ERBB2", "ERBB3"],
    "myc": ["MYC", "MYCL", "MAX", "MIZ1"],
}


def compute_panel_score(expr_df: pd.DataFrame, gene_set: list) -> pd.Series:
    """Compute mean expression z-score for a gene panel."""
    available = [g for g in gene_set if g in expr_df.columns]
    if not available:
        return pd.Series(np.nan, index=expr_df.index)
    sub = expr_df[available].copy()
    z_scores = (sub - sub.mean()) / (sub.std(ddof=1) + 1e-12)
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


def load_cohort_expression(cohort_name: str) -> pd.DataFrame | None:
    """Load expression data for a given cohort."""
    cohort_paths = {
        "GSE40419": DATA_EXT / "gse40419" / "GSE40419_expression.tsv",
        "TCGA_LUAD": DATA_EXT / "tcga" / "tcga_luad_expression.tsv",
        "TCGA_LUSC": DATA_EXT / "tcga" / "tcga_lusc_expression.tsv",
    }

    path = cohort_paths.get(cohort_name)
    if path is None or not path.exists():
        print(f"  {cohort_name}: data not found at {path}")
        return None

    try:
        df = pd.read_csv(path, sep="\t", index_col=0)
        print(f"  {cohort_name}: loaded {df.shape[0]} samples × {df.shape[1]} genes")
        return df
    except Exception as e:
        print(f"  {cohort_name}: load error — {e}")
        return None


def project_cohort(cohort_name: str, expr_df: pd.DataFrame,
                   fusion_status: dict | None = None) -> pd.DataFrame:
    """Project immune markers onto a single cohort."""
    print(f"\nProjecting immune markers for {cohort_name}...")

    # Compute all panel scores
    for panel_name, gene_set in {**IMMUNE_PANELS, **ESTIMATE_SCORES}.items():
        expr_df[panel_name] = compute_panel_score(expr_df, gene_set)

    # Compute CYT score
    cyt_available = [g for g in ["GZMA", "PRF1"] if g in expr_df.columns]
    if len(cyt_available) == 2:
        expr_df["CYT_log2"] = np.log2(expr_df[cyt_available].mean(axis=1) + 1)

    # Correlation analysis: archetype targets vs immune scores
    results = []
    pvals = []

    all_panels = list(IMMUNE_PANELS.keys()) + list(ESTIMATE_SCORES.keys()) + ["CYT_log2"]
    all_panels = [p for p in all_panels if p in expr_df.columns]

    for archetype_name, target_genes in ARCHETYPE_TARGETS.items():
        available_targets = [g for g in target_genes if g in expr_df.columns]
        if not available_targets:
            continue
        target_score = expr_df[available_targets].mean(axis=1)

        for panel in all_panels:
            valid = target_score.notna() & expr_df[panel].notna()
            if valid.sum() < 10:
                continue
            rho, pval = spearmanr(target_score[valid], expr_df.loc[valid, panel])
            pvals.append(pval)
            results.append({
                "cohort": cohort_name,
                "archetype": archetype_name,
                "immune_panel": panel,
                "n_samples": valid.sum(),
                "spearman_rho": rho,
                "p_value": pval,
                "FDR": np.nan,
            })

    # Apply FDR
    fdr_vals = benjamini_hochberg(np.array(pvals))
    for i, r in enumerate(results):
        r["FDR"] = fdr_vals[i]

    return pd.DataFrame(results)


def main():
    print("=" * 70)
    print("CFOS-NSCLC Multi-Cohort Immune Marker Projection")
    print("=" * 70)

    all_results = []

    for cohort in ["GSE40419", "TCGA_LUAD", "TCGA_LUSC"]:
        expr_df = load_cohort_expression(cohort)
        if expr_df is None:
            continue
        cohort_results = project_cohort(cohort, expr_df)
        all_results.append(cohort_results)

    if all_results:
        combined = pd.concat(all_results, ignore_index=True)

        # Summary: significant correlations (FDR < 0.05)
        sig = combined[combined["FDR"] < 0.05]
        print(f"\nSignificant archetype-immune correlations (FDR<0.05): {len(sig)}")
        for _, row in sig.iterrows():
            print(f"  {row['cohort']}: {row['archetype']} → {row['immune_panel']} "
                  f"rho={row['spearman_rho']:.3f}, FDR={row['FDR']:.4f}")

        out_path = TABLES / "immune_multicohort_correlations.tsv"
        combined.to_csv(out_path, sep="\t", index=False)
        print(f"\nFull results saved to: {out_path}")
    else:
        print("\nNo cohort data available. To complete this analysis:")
        print("  1. Download GSE40419 and TCGA expression data")
        print("  2. Place in data/external/gse40419/ and data/external/tcga/")
        print("  3. Re-run this script")

    print("=" * 70)


if __name__ == "__main__":
    main()
