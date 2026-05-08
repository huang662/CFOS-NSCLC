#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd
import numpy as np


def strip_gene_symbol(x: str) -> str:
    if pd.isna(x):
        return ""
    s = str(x)
    if "(" in s:
        s = s.split("(")[0].strip()
    return s.strip()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/data_sources.yaml")
    ap.add_argument("--out", default="results/tables/nsclc_open_fusion_atlas.tsv")
    args = ap.parse_args()

    root = Path(__file__).resolve().parents[1]
    out = root / args.out
    out.parent.mkdir(parents=True, exist_ok=True)

    depmap_fusion_file = root / "data/external/tumorfusions/manual/DepMap24Q2_OmicsFusionFiltered.csv"
    depmap_model_file = root / "data/external/depmap/manual/DepMap24Q2_Model.csv"
    depmap_expr_file = root / "data/external/depmap/manual/DepMap24Q2_OmicsExpressionProteinCodingGenesTPMLogp1.csv"
    depmap_dep_file = root / "data/external/depmap/manual/DepMap24Q2_CRISPRGeneEffect.csv"
    chimerkb_file = root / "data/external/chimerdb/manual/ChimerKB4.xlsx"
    fusiongdb_inframe_file = root / "data/external/tumorfusions/manual/FusionGDB_inframe_num_samples.txt"
    civic_file = root / "data/raw/civic/nightly-VariantSummaries.tsv"
    dgidb_file = root / "data/raw/dgidb/interactions.tsv"

    if not depmap_fusion_file.exists() or not depmap_model_file.exists():
        raise FileNotFoundError("Required DepMap fusion/model files are missing.")

    fdf = pd.read_csv(depmap_fusion_file, low_memory=False)
    mdf = pd.read_csv(depmap_model_file, low_memory=False)

    # NSCLC-focused subset in DepMap lung lineage
    lung_ids = set(mdf.loc[mdf["OncotreeLineage"].fillna("").str.lower() == "lung", "ModelID"].astype(str))
    fdf = fdf[fdf["ModelID"].astype(str).isin(lung_ids)].copy()

    fdf["gene5"] = fdf["LeftGene"].map(strip_gene_symbol)
    fdf["gene3"] = fdf["RightGene"].map(strip_gene_symbol)
    fdf["fusion"] = fdf["gene5"] + "--" + fdf["gene3"]
    fdf["breakpoint5"] = fdf["LeftBreakpoint"].astype(str)
    fdf["breakpoint3"] = fdf["RightBreakpoint"].astype(str)

    agg = (
        fdf.groupby("fusion", as_index=False)
        .agg(
            sample_n=("ModelID", "nunique"),
            gene5=("gene5", "first"),
            gene3=("gene3", "first"),
            breakpoint5=("breakpoint5", "first"),
            breakpoint3=("breakpoint3", "first"),
            junction_reads=("JunctionReadCount", "median"),
            spanning_reads=("SpanningFragCount", "median"),
            ffpm=("FFPM", "median"),
        )
    )

    agg["sample_id"] = "DEPMap_Lung_aggregate"
    agg["callers"] = 1
    agg["normal_bg_freq"] = 0.0
    agg["tumor_recurrence"] = agg["sample_n"].astype(int)

    # Artifact filtering to approximate open-atlas QC rules.
    def is_artifact_gene(g: str) -> bool:
        g = str(g)
        return (
            g.startswith("MT-")
            or g.startswith("RPL")
            or g.startswith("RPS")
            or g.startswith("IGK")
            or g.startswith("IGH")
            or g.startswith("IGL")
        )

    artifact_mask = agg["gene5"].map(is_artifact_gene) | agg["gene3"].map(is_artifact_gene)
    agg = agg.loc[~artifact_mask].copy()

    # FusionGDB in-frame recurrence support
    if fusiongdb_inframe_file.exists():
        inf = pd.read_csv(fusiongdb_inframe_file, sep="\t", header=None, names=["gene5", "gene3", "n_inframe_gdb"])
        inf["fusion"] = inf["gene5"].astype(str) + "--" + inf["gene3"].astype(str)
        inf_map = inf.set_index("fusion")["n_inframe_gdb"].to_dict()
        agg["n_inframe_gdb"] = agg["fusion"].map(inf_map).fillna(0).astype(float)
    else:
        agg["n_inframe_gdb"] = 0.0

    agg["inframe"] = (agg["n_inframe_gdb"] > 0).astype(int)

    # ChimerKB support
    if chimerkb_file.exists():
        kb = pd.read_excel(chimerkb_file, usecols=["Fusion_pair", "Kinase", "Oncogene"], engine="openpyxl")
        kb["Fusion_pair"] = kb["Fusion_pair"].astype(str).str.replace("-", "--", regex=False)
        kb = kb.drop_duplicates("Fusion_pair")
        kb_map = kb.set_index("Fusion_pair")
        agg["kb_kinase"] = agg["fusion"].map(kb_map["Kinase"] if "Kinase" in kb_map else pd.Series(dtype=float)).fillna(0)
        agg["kb_oncogene"] = agg["fusion"].map(kb_map["Oncogene"] if "Oncogene" in kb_map else pd.Series(dtype=float)).fillna(0)
    else:
        agg["kb_kinase"] = 0
        agg["kb_oncogene"] = 0

    agg["domain_kinase_retained"] = ((agg["kb_kinase"].astype(float) > 0) | (agg["gene3"].isin(["ALK", "RET", "ROS1", "NTRK1", "NTRK2", "NTRK3", "MET", "FGFR1", "FGFR2", "FGFR3", "BRAF"]))).astype(int)
    agg["domain_dimerization_5p"] = agg["gene5"].isin(["EML4", "KIF5B", "CCDC6", "CD74", "SLC34A2", "TRIM24", "TPM3"]).astype(int)

    # DGIdb druggable 3' target
    if dgidb_file.exists():
        dg = pd.read_csv(dgidb_file, sep="\t", low_memory=False)
        cols = [c for c in dg.columns if "gene_name" in c.lower() or c.lower() in ["gene_name", "gene", "entrez_gene_symbol"]]
        gene_col = cols[0] if cols else dg.columns[0]
        druggable = set(dg[gene_col].astype(str))
        agg["dgidb_druggable"] = agg["gene3"].isin(druggable).astype(int)
    else:
        agg["dgidb_druggable"] = 0

    # CIViC evidence count by 3' gene
    if civic_file.exists():
        cv = pd.read_csv(civic_file, sep="\t", low_memory=False)
        if "gene" in cv.columns:
            gcount = cv["gene"].value_counts()
            agg["civic_evidence_count"] = agg["gene3"].map(gcount).fillna(0).astype(int)
        else:
            agg["civic_evidence_count"] = 0
    else:
        agg["civic_evidence_count"] = 0

    # DepMap dependency: median dependency score for 3' gene across lung lines
    agg["depmap_dependency"] = 0.0
    if depmap_dep_file.exists():
        ddf = pd.read_csv(depmap_dep_file, low_memory=False)
        if ddf.shape[1] > 1:
            lung_dep = ddf[ddf.iloc[:, 0].astype(str).isin(lung_ids)].copy()
            dep_cols = {c.split(" (")[0]: c for c in lung_dep.columns[1:]}
            vals = []
            for g in agg["gene3"]:
                c = dep_cols.get(g)
                if c is None:
                    vals.append(0.0)
                else:
                    s = pd.to_numeric(lung_dep[c], errors="coerce")
                    vals.append(float((-s).median(skipna=True)) if not s.dropna().empty else 0.0)
            agg["depmap_dependency"] = vals

    # DepMap expression: median log(TPM+1) of gene3 in lung lines
    agg["expr_gene3_tpm"] = 0.0
    agg["expr_gene5_tpm"] = 0.0
    if depmap_expr_file.exists():
        edf = pd.read_csv(depmap_expr_file, low_memory=False)
        lung_expr = edf[edf.iloc[:, 0].astype(str).isin(lung_ids)].copy()
        expr_cols = {c.split(" (")[0]: c for c in lung_expr.columns[1:]}
        g3_vals, g5_vals = [], []
        for g5, g3 in zip(agg["gene5"], agg["gene3"]):
            c3 = expr_cols.get(g3)
            c5 = expr_cols.get(g5)
            if c3 is None:
                g3_vals.append(0.0)
            else:
                g3_vals.append(float(pd.to_numeric(lung_expr[c3], errors="coerce").median(skipna=True)))
            if c5 is None:
                g5_vals.append(0.0)
            else:
                g5_vals.append(float(pd.to_numeric(lung_expr[c5], errors="coerce").median(skipna=True)))
        agg["expr_gene3_tpm"] = g3_vals
        agg["expr_gene5_tpm"] = g5_vals

    cols = [
        "sample_id", "fusion", "gene5", "gene3", "breakpoint5", "breakpoint3",
        "inframe", "junction_reads", "spanning_reads", "callers",
        "domain_kinase_retained", "domain_dimerization_5p",
        "expr_gene3_tpm", "expr_gene5_tpm", "normal_bg_freq", "tumor_recurrence",
        "civic_evidence_count", "dgidb_druggable", "depmap_dependency",
    ]
    out_df = agg[cols].copy()
    out_df = out_df.loc[(out_df["junction_reads"] >= 2) & (out_df["spanning_reads"] >= 2)].copy()
    out_df = out_df.sort_values(["tumor_recurrence", "junction_reads"], ascending=[False, False])
    out_df.to_csv(out, sep="\t", index=False)
    print(f"Created integrated atlas: {out} ({len(out_df)} fusions)")


if __name__ == "__main__":
    main()
