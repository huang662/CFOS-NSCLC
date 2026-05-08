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


def load_cfos() -> pd.DataFrame:
    path = TABLES / "cfos_ranked_with_fam.tsv"
    if not path.exists():
        path = TABLES / "cfos_ranked.tsv"
    df = pd.read_csv(path, sep="\t")
    if "FAM" not in df.columns:
        df["FAM"] = "Unclassified"
    df["rank"] = np.arange(1, len(df) + 1)
    df["rank_percentile"] = df["rank"] / len(df) * 100
    return df


def load_tcga_patient_caller_layer() -> pd.DataFrame:
    path = ROOT / "data/external/tumorfusions/manual/FusionGDB_ORF_analyzed_with_breakpoints.txt"
    gdb = pd.read_csv(path, sep="\t", header=None, low_memory=False)
    patient = gdb[(gdb[4].astype(str) == "TCGA") & (gdb[6].astype(str).isin(["LUAD", "LUSC"]))].copy()
    patient["source"] = patient[4].astype(str)
    patient["cancer_type"] = patient[6].astype(str)
    patient["sample_id"] = patient[7].astype(str)
    patient["gene5"] = patient[8].astype(str)
    patient["gene3"] = patient[12].astype(str)
    patient["fusion"] = patient["gene5"] + "--" + patient["gene3"]
    patient["breakpoint5"] = patient[9].astype(str) + ":" + patient[10].astype(str) + ":" + patient[11].astype(str)
    patient["breakpoint3"] = patient[13].astype(str) + ":" + patient[14].astype(str) + ":" + patient[15].astype(str)
    patient["orf_context"] = patient[0].astype(str)
    return patient


def main() -> None:
    TABLES.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)

    cfos = load_cfos()
    patient = load_tcga_patient_caller_layer()
    recurrence = patient.groupby("fusion").agg(
        patient_sample_n=("sample_id", "nunique"),
        patient_record_n=("fusion", "size"),
        patient_cancer_types=("cancer_type", lambda x: ";".join(sorted(set(map(str, x))))),
        patient_orf_context=("orf_context", lambda x: ";".join(sorted(set(map(str, x)))[:6])),
        representative_patient_breakpoint5=("breakpoint5", "first"),
        representative_patient_breakpoint3=("breakpoint3", "first"),
    ).reset_index()

    val = cfos.merge(recurrence, on="fusion", how="left")
    val["patient_sample_n"] = val["patient_sample_n"].fillna(0).astype(int)
    val["patient_record_n"] = val["patient_record_n"].fillna(0).astype(int)
    val["patient_caller_recovered"] = (val["patient_sample_n"] > 0).astype(int)
    val.to_csv(TABLES / "patient_rnaseq_caller_validation.tsv", sep="\t", index=False)

    top_fracs = [0.01, 0.05, 0.10, 0.20]
    rows = []
    total_pos = val["patient_caller_recovered"].sum()
    total_neg = len(val) - total_pos
    for score_name, score_col in {
        "CFOS-final": "cfos_final",
        "architecture-only": "A_structure",
        "recurrence-only": "tumor_recurrence",
        "expression-only": "expr_gene3_tpm",
        "dependency-only": "D_functional",
        "knowledge-only": "E_knowledge",
    }.items():
        label = val["patient_caller_recovered"]
        score = val[score_col].fillna(0)
        auc = roc_auc_score(label, score) if label.nunique() > 1 else np.nan
        ap = average_precision_score(label, score) if label.nunique() > 1 else np.nan
        for frac in top_fracs:
            n = max(1, int(len(val) * frac))
            top = val.nlargest(n, score_col)
            a = int(top["patient_caller_recovered"].sum())
            b = n - a
            c = int(total_pos - a)
            d = int(total_neg - b)
            odds, p = fisher_exact([[a, b], [c, d]], alternative="greater")
            rows.append({
                "score": score_name,
                "top_fraction": frac,
                "n_top": n,
                "patient_recovered_in_top": a,
                "patient_recovered_fraction": a / n,
                "background_fraction": total_pos / len(val),
                "enrichment": (a / n) / (total_pos / len(val)) if total_pos else np.nan,
                "fisher_p": p,
                "auc": auc,
                "average_precision": ap,
            })
    perf = pd.DataFrame(rows)
    perf.to_csv(TABLES / "patient_rnaseq_caller_baseline_comparison.tsv", sep="\t", index=False)

    architecture_supported = (
        (val["domain_kinase_retained"] == 1)
        | (val["inframe"] == 1)
        | val["FAM"].astype(str).str.contains("kinase|Domain|Ligand", case=False, na=False)
    )
    arch = val[architecture_supported].copy()
    arch.to_csv(TABLES / "patient_rnaseq_architecture_supported_overlap.tsv", sep="\t", index=False)

    case = val[val["fusion"].isin(["EML4--ALK", "SLC34A2--ROS1", "NSD3--FGFR1", "PVT1--MYC", "RLF--MYCL"])].copy()
    case.to_csv(TABLES / "patient_rnaseq_case_study_support.tsv", sep="\t", index=False)

    plot_df = perf[perf["top_fraction"].isin([0.05])].copy().sort_values("auc")
    plt.figure(figsize=(8, 4.8))
    plt.barh(plot_df["score"], plot_df["auc"], color="#315f72")
    plt.xlabel("AUC against TCGA LUAD/LUSC caller-derived patient layer")
    plt.title("Patient RNA-seq caller validation")
    plt.tight_layout()
    plt.savefig(FIGURES / "patient_rnaseq_caller_auc.png", dpi=240)
    plt.close()

    top = val.nlargest(30, "cfos_final")[["fusion", "cfos_final", "patient_sample_n", "FAM"]].copy()
    plt.figure(figsize=(9, 6))
    colors = ["#8b3f2f" if x > 0 else "#b8b8b8" for x in top["patient_sample_n"]]
    plt.barh(top["fusion"][::-1], top["cfos_final"][::-1], color=colors[::-1])
    plt.xlabel("CFOS-final")
    plt.title("Top-ranked fusions with patient caller support highlighted")
    plt.tight_layout()
    plt.savefig(FIGURES / "top_cfos_patient_caller_support.png", dpi=240)
    plt.close()

    summary = {
        "tcga_luad_lusc_patient_records": int(len(patient)),
        "tcga_luad_lusc_unique_patient_fusions": int(patient["fusion"].nunique()),
        "cfos_ranked_fusions": int(len(val)),
        "cfos_overlap_with_patient_caller_layer": int(val["patient_caller_recovered"].sum()),
        "architecture_supported_fusions": int(len(arch)),
        "architecture_supported_patient_overlap": int(arch["patient_caller_recovered"].sum()),
        "case_studies_with_patient_support": int(case["patient_caller_recovered"].sum()),
    }
    (TABLES / "patient_rnaseq_caller_validation_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
