#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd


def safe_read(path: Path) -> pd.DataFrame:
    if path.exists() and path.stat().st_size > 0:
        return pd.read_csv(path, sep="\t", low_memory=False)
    return pd.DataFrame()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="config/data_sources.yaml")
    parser.add_argument("--atlas", default="results/tables/nsclc_open_fusion_atlas.tsv")
    parser.add_argument("--out", default="results/tables/cfos_features.tsv")
    args = parser.parse_args()

    root = Path(__file__).resolve().parents[1]
    atlas = safe_read(root / args.atlas)
    ext_dir = root / "data" / "external"

    if atlas.empty:
        # template skeleton to keep the pipeline runnable
        atlas = pd.DataFrame(
            {
                "fusion": [], "gene5": [], "gene3": [], "inframe": [],
                "junction_reads": [], "spanning_reads": [], "callers": [],
                "domain_kinase_retained": [], "domain_dimerization_5p": [],
                "expr_gene3_tpm": [], "expr_gene5_tpm": [],
                "normal_bg_freq": [], "tumor_recurrence": [],
                "civic_evidence_count": [], "dgidb_druggable": [],
                "depmap_dependency": []
            }
        )

    for col, default in [
        ("inframe", 0), ("domain_kinase_retained", 0), ("domain_dimerization_5p", 0),
        ("dgidb_druggable", 0), ("junction_reads", 0), ("spanning_reads", 0),
        ("callers", 1), ("expr_gene3_tpm", 0.0), ("expr_gene5_tpm", 0.0),
        ("normal_bg_freq", 0.0), ("tumor_recurrence", 0),
        ("civic_evidence_count", 0), ("depmap_dependency", 0.0),
    ]:
        if col not in atlas.columns:
            atlas[col] = default

    # Optional enrichment from adopted external files (mirror or manual-drop).
    civic_file = root / "data/raw/civic/nightly-VariantSummaries.tsv"
    if civic_file.exists() and not atlas.empty and {"gene3"}.issubset(atlas.columns):
        try:
            cv = pd.read_csv(civic_file, sep="\t", low_memory=False)
            if "gene" in cv.columns:
                gcount = cv["gene"].value_counts()
                atlas["civic_evidence_count"] = atlas["gene3"].map(gcount).fillna(atlas["civic_evidence_count"]).fillna(0)
        except Exception:
            pass

    depmap_manual = list((ext_dir / "depmap").glob("**/*.csv")) + list((ext_dir / "depmap").glob("**/*.tsv"))
    if depmap_manual and not atlas.empty and "depmap_dependency" in atlas.columns:
        # Keep placeholder hook: if a gene effect matrix is provided, map average dependency by 3' gene.
        pass

    eps = 1e-6
    atlas["A_structure"] = (
        0.35 * atlas["inframe"].astype(float)
        + 0.4 * atlas["domain_kinase_retained"].astype(float)
        + 0.25 * atlas["domain_dimerization_5p"].astype(float)
    )
    atlas["B_expression"] = np.log1p(atlas["expr_gene3_tpm"].astype(float))
    atlas["C_tumor_specificity"] = (
        np.log1p(atlas["tumor_recurrence"].astype(float))
        - np.log1p(atlas["normal_bg_freq"].astype(float) + eps)
    )
    atlas["D_functional"] = atlas["depmap_dependency"].astype(float)
    atlas["E_knowledge"] = (
        np.log1p(atlas["civic_evidence_count"].astype(float))
        + atlas["dgidb_druggable"].astype(float)
    )

    # baseline CFOS score (rule-based)
    atlas["cfos_rule_score"] = (
        0.28 * atlas["A_structure"]
        + 0.18 * atlas["B_expression"]
        + 0.20 * atlas["C_tumor_specificity"]
        + 0.20 * atlas["D_functional"]
        + 0.14 * atlas["E_knowledge"]
    )

    out = root / args.out
    out.parent.mkdir(parents=True, exist_ok=True)
    atlas.to_csv(out, sep="\t", index=False)
    print(f"Wrote features: {out}")


if __name__ == "__main__":
    main()
