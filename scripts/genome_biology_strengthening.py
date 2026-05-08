#!/usr/bin/env python3
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score


ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
FIGURES = ROOT / "results" / "figures"


def read_ranked() -> pd.DataFrame:
    path = TABLES / "cfos_ranked_with_fam.tsv"
    if not path.exists():
        path = TABLES / "cfos_ranked.tsv"
    df = pd.read_csv(path, sep="\t")
    if "FAM" not in df.columns:
        df["FAM"] = "Unclassified"
    return df


def top_enrichment(df: pd.DataFrame, label: pd.Series, score: str, frac: float) -> float:
    n = max(1, int(len(df) * frac))
    top_idx = df.nlargest(n, score).index
    base = label.mean()
    return float(label.loc[top_idx].mean() / base) if base > 0 else float("nan")


def patient_layer_validation(df: pd.DataFrame) -> dict:
    path = ROOT / "data/external/tumorfusions/manual/FusionGDB_ORF_analyzed_with_breakpoints.txt"
    gdb = pd.read_csv(path, sep="\t", header=None, low_memory=False)

    # FusionGDB table layout from downloaded release:
    # col4 source, col6 cancer type, col7 sample, col8 5' gene, col12 3' gene.
    patient = gdb[(gdb[4].astype(str) == "TCGA") & (gdb[6].astype(str).isin(["LUAD", "LUSC"]))].copy()
    patient["fusion"] = patient[8].astype(str) + "--" + patient[12].astype(str)
    patient_recur = patient.groupby("fusion").agg(
        patient_sample_n=(7, "nunique"),
        patient_record_n=("fusion", "size"),
    ).reset_index()

    merged = df.merge(patient_recur, on="fusion", how="left")
    merged["patient_sample_n"] = merged["patient_sample_n"].fillna(0).astype(int)
    merged["patient_present"] = (merged["patient_sample_n"] > 0).astype(int)

    baseline_cols = {
        "CFOS-final": "cfos_final",
        "recurrence-only": "tumor_recurrence",
        "expression-only": "expr_gene3_tpm",
        "architecture-only": "A_structure",
        "dependency-only": "D_functional",
        "knowledge-only": "E_knowledge",
    }
    rows = []
    labels = merged["patient_present"]
    for name, col in baseline_cols.items():
        if labels.nunique() > 1:
            auc = roc_auc_score(labels, merged[col].fillna(0))
            ap = average_precision_score(labels, merged[col].fillna(0))
        else:
            auc = np.nan
            ap = np.nan
        for frac in [0.01, 0.05, 0.10]:
            rows.append({
                "score": name,
                "top_frac": frac,
                "patient_enrichment": top_enrichment(merged, labels, col, frac),
                "auc": auc,
                "average_precision": ap,
            })

    pd.DataFrame(rows).to_csv(TABLES / "patient_layer_baseline_comparison.tsv", sep="\t", index=False)
    merged.sort_values(["patient_sample_n", "cfos_final"], ascending=[False, False]).to_csv(
        TABLES / "patient_layer_overlap.tsv", sep="\t", index=False
    )

    return {
        "patient_layer_records": int(len(patient)),
        "patient_layer_unique_fusions": int(patient["fusion"].nunique()),
        "cfos_patient_overlap": int(merged["patient_present"].sum()),
    }


def lineage_specificity(df: pd.DataFrame) -> dict:
    fusion_path = ROOT / "data/external/tumorfusions/manual/DepMap24Q2_OmicsFusionFiltered.csv"
    model_path = ROOT / "data/external/depmap/manual/DepMap24Q2_Model.csv"
    fusions = pd.read_csv(fusion_path, low_memory=False)
    models = pd.read_csv(model_path, low_memory=False)
    fusions = fusions.merge(models[["ModelID", "OncotreeLineage"]], on="ModelID", how="left")
    fusions["gene5"] = fusions["LeftGene"].astype(str).str.split(" \\(").str[0].str.strip()
    fusions["gene3"] = fusions["RightGene"].astype(str).str.split(" \\(").str[0].str.strip()
    fusions["fusion"] = fusions["gene5"] + "--" + fusions["gene3"]

    pan = fusions.groupby("fusion")["ModelID"].nunique().rename("depmap_pan_n")
    lung = fusions[fusions["OncotreeLineage"].astype(str).str.lower() == "lung"].groupby("fusion")["ModelID"].nunique().rename("depmap_lung_n")
    spec = df[["fusion", "cfos_final", "FAM"]].merge(pan, on="fusion", how="left").merge(lung, on="fusion", how="left")
    spec[["depmap_pan_n", "depmap_lung_n"]] = spec[["depmap_pan_n", "depmap_lung_n"]].fillna(0).astype(int)
    spec["lung_fraction"] = spec["depmap_lung_n"] / spec["depmap_pan_n"].replace(0, np.nan)
    spec["lung_specificity_score"] = spec["lung_fraction"].fillna(0) * np.log1p(spec["depmap_lung_n"])
    spec.sort_values(["lung_specificity_score", "cfos_final"], ascending=[False, False]).to_csv(
        TABLES / "lineage_specificity.tsv", sep="\t", index=False
    )
    high = spec[spec["cfos_final"] >= spec["cfos_final"].quantile(0.95)]
    return {
        "high_cfos_median_lung_fraction": float(high["lung_fraction"].median(skipna=True)),
        "all_median_lung_fraction": float(spec["lung_fraction"].median(skipna=True)),
    }


def bootstrap_ranking_stability(df: pd.DataFrame, n_iter: int = 500) -> dict:
    feats = ["A_structure", "B_expression", "C_tumor_specificity", "D_functional", "E_knowledge"]
    x = df[feats].fillna(0).copy()
    x = (x - x.min()) / (x.max() - x.min()).replace(0, 1)
    base_w = np.array([0.28, 0.18, 0.20, 0.20, 0.14])
    rng = np.random.default_rng(13)
    top_n = max(1, int(0.05 * len(df)))
    counts = np.zeros(len(df), dtype=int)

    for _ in range(n_iter):
        w = rng.dirichlet(base_w * 80)
        score = x.to_numpy() @ w
        top = np.argsort(-score)[:top_n]
        counts[top] += 1

    stab = df[["fusion", "cfos_final", "FAM"]].copy()
    stab["top5pct_bootstrap_frequency"] = counts / n_iter
    stab["architecture_supported"] = (
        (df["domain_kinase_retained"] == 1)
        | (df["inframe"] == 1)
        | df["FAM"].astype(str).str.contains("kinase|Ligand|Domain", case=False, na=False)
    )
    stab.sort_values("top5pct_bootstrap_frequency", ascending=False).to_csv(
        TABLES / "bootstrap_ranking_stability.tsv", sep="\t", index=False
    )
    top_n = max(1, int(0.05 * len(df)))
    original_top = df.nlargest(top_n, "cfos_final").index
    arch_top = stab.loc[original_top]
    arch_top = arch_top[arch_top["architecture_supported"]]
    return {
        "median_top5pct_frequency_among_original_top5pct": float(
            stab.loc[original_top, "top5pct_bootstrap_frequency"].median()
        ),
        "median_top5pct_frequency_among_architecture_supported_original_top5pct": float(
            arch_top["top5pct_bootstrap_frequency"].median()
        ) if len(arch_top) else float("nan"),
        "n_architecture_supported_in_original_top5pct": int(len(arch_top)),
    }


def novel_candidate_table(df: pd.DataFrame) -> dict:
    known = {"EML4--ALK", "SLC34A2--ROS1", "CD74--ROS1", "KIF5B--RET", "CCDC6--RET", "FGFR3--TACC3"}
    interesting = df[
        (~df["fusion"].isin(known))
        & (
            (df["domain_kinase_retained"] == 1)
            | (df["FAM"].astype(str).str.contains("kinase|Ligand|Domain", case=False, na=False))
            | (df["fusion"].str.contains("FGFR|RET|ROS1|ALK|NRG1|MET|BRAF|NTRK|MYC", regex=True, na=False))
        )
    ].copy()

    def interpretation(row: pd.Series) -> str:
        fusion = str(row["fusion"])
        if fusion in {"PVT1--MYC", "RF02164--MYC", "SDF4--MYC"}:
            return "oncogene-amplification-associated candidate; prioritize CNV/expression confounding checks"
        if fusion == "SLC34A2--ROS1":
            return "promoter-enhanced kinase architecture with retained ROS1 signaling domain"
        if fusion == "RLF--MYCL":
            return "in-frame oncogene-axis fusion; candidate for expression and dependency follow-up"
        if row["domain_kinase_retained"] == 1 and row["domain_dimerization_5p"] == 1:
            return "dimerization-retained kinase architecture"
        if row["domain_kinase_retained"] == 1:
            return "kinase-retaining architecture with targetability signal"
        if "NRG1" in str(row["fusion"]):
            return "ligand/domain-retaining signaling candidate"
        return "architecture-supported candidate requiring orthogonal validation"

    interesting["mechanistic_interpretation"] = interesting.apply(interpretation, axis=1)
    interesting.sort_values("cfos_final", ascending=False).head(50).to_csv(
        TABLES / "overlooked_architecture_supported_candidates.tsv", sep="\t", index=False
    )

    case_fusions = [
        "NSD3--FGFR1",
        "PVT1--MYC",
        "RLF--MYCL",
        "SLC34A2--ROS1",
        "EML4--ALK",
    ]
    case = df[df["fusion"].isin(case_fusions)].copy()
    case["case_study_role"] = case["fusion"].map({
        "NSD3--FGFR1": "noncanonical kinase-retaining candidate",
        "PVT1--MYC": "amplification-associated oncogene fusion control",
        "RLF--MYCL": "in-frame non-kinase oncogene-axis candidate",
        "SLC34A2--ROS1": "promoter-enhanced kinase positive control",
        "EML4--ALK": "dimerization-retained kinase positive control",
    })
    case["mechanistic_interpretation"] = case.apply(interpretation, axis=1)
    case.to_csv(TABLES / "genome_biology_case_studies.tsv", sep="\t", index=False)

    return {
        "n_overlooked_candidates": int(len(interesting)),
        "n_case_studies_available": int(len(case)),
    }


def main() -> None:
    TABLES.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    df = read_ranked()
    summary = {
        "patient_layer": patient_layer_validation(df),
        "lineage_specificity": lineage_specificity(df),
        "bootstrap_stability": bootstrap_ranking_stability(df),
        "novel_candidate_layer": novel_candidate_table(df),
    }
    (TABLES / "genome_biology_strengthening_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
