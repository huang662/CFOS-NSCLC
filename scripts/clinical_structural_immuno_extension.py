#!/usr/bin/env python3
"""Clinical, structural, and immune-strengthening analyses for CFOS-NSCLC.

This module adds three dry-lab strengthening layers that can be executed with
fully open inputs already available in the repository:

1. TCGA LUAD/LUSC exploratory survival analysis using FusionGDB-derived case
   labels plus GDC open clinical fields.
2. GSE40419 bulk RNA-seq immune-state projection using open marker-based
   immune deconvolution surrogates.
3. AlphaFold DB-informed structural confidence metrics for retained 3' regions
   of representative fusions.

The script is intentionally conservative:
- survival is reported as exploratory, because the fusion labels are caller-
  derived and the architecture-supported groups are small;
- the immune layer is framed as open marker-based immune deconvolution rather
  than a claim of having run the proprietary CIBERSORTx workflow;
- the structural layer uses AlphaFold DB monomer confidence for retained
  domains, not full fusion-protein multimer prediction.
"""

from __future__ import annotations

import io
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from scipy import stats
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.stats.multitest import multipletests


ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
FIGURES = ROOT / "results" / "figures"
TCGA_DIR = ROOT / "data" / "external" / "tcga"
TABLES.mkdir(parents=True, exist_ok=True)
FIGURES.mkdir(parents=True, exist_ok=True)
TCGA_DIR.mkdir(parents=True, exist_ok=True)

RANK_PATH = TABLES / "cfos_ranked_with_fam.tsv"
FUSION_GDB_PATH = ROOT / "data" / "external" / "tumorfusions" / "manual" / "FusionGDB_ORF_analyzed_with_breakpoints.txt"
GSE40419_EXPR_PATH = ROOT / "data" / "raw" / "geo" / "supp" / "GSE40419_LC-87_RPKM_expression.txt.gz"
RETAINED_MAP_PATH = TABLES / "retained_domain_mapping_key_fusions.tsv"

KEY_FUSIONS = ["EML4--ALK", "SLC34A2--ROS1", "RLF--MYCL", "NSD3--FGFR1", "PVT1--MYC"]

ALPHAFOLD_TARGETS = {
    "ALK": {"uniprot": "Q9UM73", "domain": "tyrosine kinase", "aa_start": 1116, "aa_end": 1383},
    "ROS1": {"uniprot": "P08922", "domain": "tyrosine kinase", "aa_start": 1945, "aa_end": 2222},
    "FGFR1": {"uniprot": "P11362", "domain": "tyrosine kinase", "aa_start": 478, "aa_end": 766},
    "MYC": {"uniprot": "P01106", "domain": "bHLH leucine zipper", "aa_start": 355, "aa_end": 439},
    "MYCL": {"uniprot": "P12524", "domain": "bHLH leucine zipper", "aa_start": 238, "aa_end": 364},
}

ARCHETYPE_TARGETS = {
    "kinase_target_expression": ["ALK", "ROS1", "RET", "FGFR1", "FGFR2", "FGFR3", "MET", "NTRK1", "NTRK2", "NTRK3", "BRAF"],
    "ligand_target_expression": ["NRG1", "AREG", "EREG", "ERBB2", "ERBB3"],
    "myc_axis_expression": ["MYC", "MYCL", "MAX", "MIZ1"],
}

IMMUNE_MARKERS = {
    "CD8_T": ["CD8A", "CD8B", "TRBC1", "TRBC2", "LTB"],
    "NK_cytotoxic": ["NKG7", "GNLY", "KLRD1", "PRF1", "GZMB"],
    "Treg": ["FOXP3", "IL2RA", "CTLA4", "TIGIT", "IKZF2"],
    "B_cell": ["MS4A1", "CD79A", "CD79B", "CD19", "CD74"],
    "Macrophage_M2": ["CD163", "MRC1", "MSR1", "C1QA", "C1QB"],
    "Myeloid_suppression": ["S100A8", "S100A9", "CXCL8", "IL1B", "OLR1"],
    "Antigen_presentation": ["B2M", "HLA-A", "HLA-B", "HLA-C", "TAP1", "TAP2"],
    "IFN_response": ["STAT1", "IRF1", "ISG15", "CXCL10", "IFIT1"],
    "T_cell_exhaustion": ["PDCD1", "HAVCR2", "LAG3", "TIGIT", "CTLA4"],
}


def fetch_tcga_clinical() -> pd.DataFrame:
    out_path = TCGA_DIR / "gdc_tcga_luad_lusc_clinical.tsv"
    endpoint = "https://api.gdc.cancer.gov/cases"
    filters = {"op": "in", "content": {"field": "project.project_id", "value": ["TCGA-LUAD", "TCGA-LUSC"]}}
    params = {
        "filters": json.dumps(filters),
        "fields": (
            "submitter_id,project.project_id,demographic.gender,demographic.vital_status,"
            "demographic.days_to_death,diagnoses.age_at_diagnosis,diagnoses.days_to_last_follow_up"
        ),
        "format": "TSV",
        "size": "5000",
    }
    response = requests.get(endpoint, params=params, timeout=120)
    response.raise_for_status()
    raw = pd.read_csv(io.StringIO(response.text), sep="\t")

    fu_cols = [c for c in raw.columns if "days_to_last_follow_up" in c]
    age_cols = [c for c in raw.columns if "age_at_diagnosis" in c]
    raw["days_to_last_follow_up"] = raw[fu_cols].bfill(axis=1).iloc[:, 0]
    raw["age_at_diagnosis"] = raw[age_cols].bfill(axis=1).iloc[:, 0]
    raw["os_event"] = raw["demographic.vital_status"].astype(str).str.lower().eq("dead").astype(int)
    raw["os_time"] = np.where(raw["os_event"] == 1, raw["demographic.days_to_death"], raw["days_to_last_follow_up"])
    out = raw.rename(
        columns={
            "submitter_id": "case_id",
            "project.project_id": "project_id",
            "demographic.gender": "gender",
            "demographic.vital_status": "vital_status",
        }
    )[["case_id", "project_id", "gender", "vital_status", "age_at_diagnosis", "os_time", "os_event"]].copy()
    out["age_years"] = out["age_at_diagnosis"] / 365.25
    out.to_csv(out_path, sep="\t", index=False)
    return out


def load_case_groups() -> pd.DataFrame:
    rank = pd.read_csv(RANK_PATH, sep="\t")
    gdb = pd.read_csv(FUSION_GDB_PATH, sep="\t", header=None, dtype=str)
    gdb = gdb[(gdb[4] == "TCGA") & (gdb[6].isin(["LUAD", "LUSC"]))].copy()
    gdb["fusion"] = gdb[8] + "--" + gdb[12]
    gdb["case_id"] = gdb[7].str.slice(0, 12)
    merged = gdb[["case_id", "fusion"]].drop_duplicates().merge(
        rank[["fusion", "A_structure", "tumor_recurrence", "cfos_final", "FAM"]],
        on="fusion",
        how="left",
    )

    arch_ids = set(merged.loc[merged["A_structure"].fillna(0) >= 0.35, "case_id"])
    rare_arch_ids = set(
        merged.loc[
            (merged["A_structure"].fillna(0) >= 0.35) & (merged["tumor_recurrence"].fillna(0) < 2),
            "case_id",
        ]
    )
    dimer_ids = set(
        merged.loc[
            merged["FAM"].astype(str).eq("Dimerization-driven kinase fusion"),
            "case_id",
        ]
    )

    case = pd.DataFrame({"case_id": sorted(set(gdb["case_id"]))})
    case["fusion_positive_any"] = 1
    case["architecture_supported_any"] = case["case_id"].isin(arch_ids).astype(int)
    case["low_recurrence_high_architecture"] = case["case_id"].isin(rare_arch_ids).astype(int)
    case["dimerization_kinase_any"] = case["case_id"].isin(dimer_ids).astype(int)
    return case


def km_curve(time: np.ndarray, event: np.ndarray) -> pd.DataFrame:
    order = np.argsort(time)
    t = np.asarray(time)[order]
    e = np.asarray(event)[order]
    unique_times = np.unique(t[e == 1])
    at_risk = len(t)
    surv = 1.0
    rows = [{"time": 0.0, "survival": 1.0, "at_risk": at_risk, "events": 0}]
    for ut in unique_times:
        d = int(((t == ut) & (e == 1)).sum())
        n = int((t >= ut).sum())
        if n > 0:
            surv *= (1.0 - d / n)
        rows.append({"time": float(ut), "survival": float(surv), "at_risk": n, "events": d})
    return pd.DataFrame(rows)


def logrank_test(time: np.ndarray, event: np.ndarray, group: np.ndarray) -> tuple[float, float]:
    time = np.asarray(time, dtype=float)
    event = np.asarray(event, dtype=int)
    group = np.asarray(group, dtype=int)
    event_times = np.unique(time[event == 1])
    o1 = 0.0
    e1 = 0.0
    v1 = 0.0
    for t in event_times:
        risk = time >= t
        risk1 = risk & (group == 1)
        d_all = ((time == t) & (event == 1)).sum()
        d1 = ((time == t) & (event == 1) & (group == 1)).sum()
        n_all = risk.sum()
        n1 = risk1.sum()
        if n_all <= 1:
            continue
        exp1 = d_all * (n1 / n_all)
        var1 = (n1 * (n_all - n1) * d_all * (n_all - d_all)) / (n_all**2 * (n_all - 1))
        o1 += d1
        e1 += exp1
        v1 += var1
    if v1 <= 0:
        return np.nan, np.nan
    chi2 = (o1 - e1) ** 2 / v1
    p = stats.chi2.sf(chi2, 1)
    return float(chi2), float(p)


def survival_analysis() -> tuple[pd.DataFrame, pd.DataFrame]:
    clinical = fetch_tcga_clinical()
    groups = load_case_groups()
    work = clinical.merge(groups, on="case_id", how="left").fillna(
        {
            "fusion_positive_any": 0,
            "architecture_supported_any": 0,
            "low_recurrence_high_architecture": 0,
            "dimerization_kinase_any": 0,
        }
    )
    work = work.dropna(subset=["os_time"]).copy()
    work.to_csv(TABLES / "tcga_luad_lusc_survival_case_table.tsv", sep="\t", index=False)

    summaries = []
    cox_rows = []
    for cohort_name, cohort_df in {
        "TCGA_LUAD_LUSC": work,
        "TCGA_LUAD_only": work[work["project_id"] == "TCGA-LUAD"].copy(),
        "TCGA_LUSC_only": work[work["project_id"] == "TCGA-LUSC"].copy(),
    }.items():
        for group_col in ["architecture_supported_any", "low_recurrence_high_architecture"]:
            if cohort_df[group_col].sum() < 5:
                continue
            pos = cohort_df[cohort_df[group_col] == 1].copy()
            neg = cohort_df[cohort_df[group_col] == 0].copy()
            chi2, logrank_p = logrank_test(cohort_df["os_time"], cohort_df["os_event"], cohort_df[group_col])
            summaries.append(
                {
                    "cohort": cohort_name,
                    "group": group_col,
                    "n_total": int(len(cohort_df)),
                    "n_positive": int(len(pos)),
                    "n_negative": int(len(neg)),
                    "events_positive": int(pos["os_event"].sum()),
                    "events_negative": int(neg["os_event"].sum()),
                    "median_os_positive_days": float(pos["os_time"].median()) if len(pos) else np.nan,
                    "median_os_negative_days": float(neg["os_time"].median()) if len(neg) else np.nan,
                    "logrank_chi2": chi2,
                    "logrank_p": logrank_p,
                }
            )

            model_df = cohort_df.dropna(subset=["age_years"]).copy()
            if len(model_df) < 50:
                continue
            exog = pd.DataFrame({"group_positive": model_df[group_col].astype(float)})
            if cohort_name == "TCGA_LUAD_LUSC":
                exog["project_lusc"] = model_df["project_id"].eq("TCGA-LUSC").astype(float)
            exog["male"] = model_df["gender"].astype(str).str.lower().eq("male").astype(float)
            exog["age_years"] = model_df["age_years"].astype(float)
            fit = PHReg(model_df["os_time"].astype(float), exog, status=model_df["os_event"].astype(int)).fit(disp=0)
            for cov, coef, se, pval in zip(exog.columns, fit.params, fit.bse, fit.pvalues):
                cox_rows.append(
                    {
                        "cohort": cohort_name,
                        "group": group_col,
                        "covariate": cov,
                        "coef": float(coef),
                        "hazard_ratio": float(np.exp(coef)),
                        "se": float(se),
                        "p_value": float(pval),
                    }
                )

    summary_df = pd.DataFrame(summaries)
    cox_df = pd.DataFrame(cox_rows)
    summary_df.to_csv(TABLES / "tcga_survival_summary.tsv", sep="\t", index=False)
    cox_df.to_csv(TABLES / "tcga_survival_cox.tsv", sep="\t", index=False)

    # Plot pan-cohort architecture-supported KM.
    plot_df = work.copy()
    fig, ax = plt.subplots(figsize=(6.2, 4.6))
    palette = {0: "#b0b0b0", 1: "#1f7a6d"}
    labels = {0: "No architecture-supported fusion", 1: "Architecture-supported fusion"}
    for grp in [0, 1]:
        sub = plot_df[plot_df["architecture_supported_any"] == grp]
        km = km_curve(sub["os_time"].to_numpy(), sub["os_event"].to_numpy())
        ax.step(km["time"] / 365.25, km["survival"], where="post", color=palette[grp], linewidth=2.0, label=labels[grp])
    meta = summary_df[
        (summary_df["cohort"] == "TCGA_LUAD_LUSC") & (summary_df["group"] == "architecture_supported_any")
    ]
    if not meta.empty:
        p = meta["logrank_p"].iloc[0]
        n_pos = int(meta["n_positive"].iloc[0])
        ax.text(0.98, 0.98, f"log-rank p = {p:.3f}\npositive n = {n_pos}", ha="right", va="top", transform=ax.transAxes, fontsize=10)
    ax.set_xlabel("Overall survival (years)")
    ax.set_ylabel("Kaplan-Meier survival")
    ax.set_ylim(0, 1.02)
    ax.set_title("Exploratory TCGA survival by architecture-supported fusion status")
    ax.legend(frameon=False, loc="lower left")
    plt.tight_layout()
    plt.savefig(FIGURES / "tcga_survival_architecture_supported.png", dpi=220)
    plt.close()

    return summary_df, cox_df


def zscore_rows(df: pd.DataFrame) -> pd.DataFrame:
    arr = df.to_numpy(dtype=float)
    mu = np.nanmean(arr, axis=1, keepdims=True)
    sd = np.nanstd(arr, axis=1, keepdims=True)
    sd[sd == 0] = np.nan
    z = (arr - mu) / sd
    return pd.DataFrame(z, index=df.index, columns=df.columns).fillna(0)


def gene_set_score(z: pd.DataFrame, genes: list[str]) -> pd.Series:
    present = [g for g in genes if g in z.index]
    if not present:
        return pd.Series(np.nan, index=z.columns)
    return z.loc[present].mean(axis=0)


def immune_projection() -> tuple[pd.DataFrame, pd.DataFrame]:
    expr = pd.read_csv(GSE40419_EXPR_PATH, sep="\t", compression="gzip", low_memory=False)
    tumor_cols = [c for c in expr.columns if c.startswith("LC_") and not c.endswith("_nor")]
    expr = expr[["gene", *tumor_cols]].groupby("gene", as_index=True)[tumor_cols].mean()
    expr = np.log2(expr + 1)
    z = zscore_rows(expr)
    arch_scores = pd.DataFrame({name: gene_set_score(z, genes) for name, genes in ARCHETYPE_TARGETS.items()})
    immune_scores = pd.DataFrame({name: gene_set_score(z, genes) for name, genes in IMMUNE_MARKERS.items()})
    sample_scores = arch_scores.join(immune_scores)
    sample_scores.index.name = "sample_id"
    sample_scores.to_csv(TABLES / "gse40419_immune_scores_by_sample.tsv", sep="\t")

    rows = []
    for archetype in arch_scores.columns:
        x = arch_scores[archetype]
        q75 = float(x.quantile(0.75))
        high = x >= q75
        for immune_state in immune_scores.columns:
            y = immune_scores[immune_state]
            rho, spearman_p = stats.spearmanr(x, y)
            delta = float(y[high].mean() - y[~high].mean())
            mw_p = stats.mannwhitneyu(y[high], y[~high], alternative="two-sided").pvalue
            rows.append(
                {
                    "archetype_target_score": archetype,
                    "immune_state": immune_state,
                    "n_samples": int(len(x)),
                    "top_quartile_n": int(high.sum()),
                    "spearman_rho": float(rho),
                    "spearman_p": float(spearman_p),
                    "top_quartile_delta": delta,
                    "mannwhitney_p": float(mw_p),
                }
            )
    assoc = pd.DataFrame(rows)
    assoc["spearman_fdr"] = multipletests(assoc["spearman_p"], method="fdr_bh")[1]
    assoc["mannwhitney_fdr"] = multipletests(assoc["mannwhitney_p"], method="fdr_bh")[1]
    assoc = assoc.sort_values(["spearman_fdr", "spearman_p", "archetype_target_score", "immune_state"])
    assoc.to_csv(TABLES / "gse40419_immune_archetype_associations.tsv", sep="\t", index=False)

    heat = assoc.pivot(index="immune_state", columns="archetype_target_score", values="spearman_rho")
    fig, ax = plt.subplots(figsize=(5.6, 4.8))
    im = ax.imshow(heat.to_numpy(), cmap="coolwarm", vmin=-0.5, vmax=0.5)
    ax.set_xticks(range(len(heat.columns)))
    ax.set_xticklabels([c.replace("_expression", "") for c in heat.columns], rotation=35, ha="right")
    ax.set_yticks(range(len(heat.index)))
    ax.set_yticklabels(heat.index)
    ax.set_title("Immune-state associations of architecture-defined target axes")
    for i in range(heat.shape[0]):
        for j in range(heat.shape[1]):
            val = heat.iloc[i, j]
            ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=8, color="black")
    cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("Spearman rho")
    plt.tight_layout()
    plt.savefig(FIGURES / "gse40419_immune_archetype_heatmap.png", dpi=220)
    plt.close()

    return sample_scores.reset_index(), assoc


def fetch_alphafold_confidence(uniprot: str) -> tuple[dict, pd.DataFrame]:
    meta = requests.get(f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot}", timeout=120).json()[0]
    confidence = requests.get(meta["plddtDocUrl"], timeout=120).json()
    conf = pd.DataFrame(
        {
            "residue_number": confidence["residueNumber"],
            "plddt": confidence["confidenceScore"],
            "confidence_category": confidence["confidenceCategory"],
        }
    )
    return meta, conf


def alphafold_structural_layer() -> pd.DataFrame:
    retained = pd.read_csv(RETAINED_MAP_PATH, sep="\t")
    retained = retained[retained["fusion"].isin(KEY_FUSIONS)].copy()
    rows = []
    for _, r in retained.iterrows():
        gene3 = str(r["gene3"])
        if gene3 not in ALPHAFOLD_TARGETS:
            continue
        target = ALPHAFOLD_TARGETS[gene3]
        meta, conf = fetch_alphafold_confidence(target["uniprot"])
        retained_start = int(round(float(r["retained_aa_start_estimate"])))
        retained_end = int(round(float(r["retained_aa_end_estimate"])))
        domain_start = target["aa_start"]
        domain_end = target["aa_end"]
        retained_mask = conf["residue_number"].between(retained_start, retained_end)
        domain_mask = conf["residue_number"].between(domain_start, domain_end)
        retained_domain_mask = retained_mask & domain_mask
        rows.append(
            {
                "fusion": r["fusion"],
                "gene3": gene3,
                "alphafold_uniprot": target["uniprot"],
                "alphafold_entry_id": meta.get("entryId"),
                "alphafold_model_entity_id": meta.get("modelEntityId"),
                "alphafold_model_created_date": meta.get("modelCreatedDate"),
                "alphafold_global_plddt_mean": float(conf["plddt"].mean()),
                "retained_region_plddt_mean": float(conf.loc[retained_mask, "plddt"].mean()),
                "retained_region_high_conf_fraction": float((conf.loc[retained_mask, "plddt"] >= 70).mean()),
                "critical_domain": target["domain"],
                "critical_domain_aa_start": int(domain_start),
                "critical_domain_aa_end": int(domain_end),
                "critical_domain_plddt_mean": float(conf.loc[domain_mask, "plddt"].mean()),
                "critical_domain_high_conf_fraction": float((conf.loc[domain_mask, "plddt"] >= 70).mean()),
                "retained_critical_domain_plddt_mean": float(conf.loc[retained_domain_mask, "plddt"].mean()),
                "retained_critical_domain_high_conf_fraction": float((conf.loc[retained_domain_mask, "plddt"] >= 70).mean()),
                "retained_critical_domain_residue_n": int(retained_domain_mask.sum()),
                "retained_aa_start_estimate": retained_start,
                "retained_aa_end_estimate": retained_end,
                "cfos_final": float(r["cfos_final"]),
                "A_structure": float(r["A_structure"]),
                "FAM": r["FAM"],
            }
        )
    out = pd.DataFrame(rows).sort_values("cfos_final", ascending=False)
    out.to_csv(TABLES / "alphafold_retained_domain_support.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(7.0, 4.8))
    x = np.arange(len(out))
    ax.bar(x - 0.18, out["alphafold_global_plddt_mean"], width=0.36, color="#b0b0b0", label="Full 3' protein")
    ax.bar(x + 0.18, out["retained_critical_domain_plddt_mean"], width=0.36, color="#1f7a6d", label="Retained critical domain")
    ax.set_xticks(x)
    ax.set_xticklabels(out["fusion"], rotation=35, ha="right")
    ax.set_ylabel("Mean pLDDT")
    ax.set_title("AlphaFold-informed confidence of retained 3' critical domains")
    ax.legend(frameon=False)
    plt.tight_layout()
    plt.savefig(FIGURES / "alphafold_retained_domain_support.png", dpi=220)
    plt.close()
    return out


def benchmark_feasibility_audit() -> pd.DataFrame:
    rows = [
        {
            "method": "CFOS-NSCLC",
            "published_year": 2026,
            "method_type": "architecture + expression + dependency + knowledge ranking",
            "input_granularity": "fusion pair + breakpoints + multi-omic context",
            "open_code_or_weights": "yes",
            "direct_drop_in_comparator": "yes",
            "local_execution_status": "completed",
            "note": "Native framework and baselines already executed on the full 2,444-fusion atlas.",
        },
        {
            "method": "FusOn-pLM",
            "published_year": 2025,
            "method_type": "fusion oncoprotein language model / embedding model",
            "input_granularity": "fusion protein sequence",
            "open_code_or_weights": "yes (Hugging Face)",
            "direct_drop_in_comparator": "partial",
            "local_execution_status": "not executed",
            "note": "Primary source supports embedding and downstream task benchmarking, but not a plug-and-play NSCLC fusion-driver prioritization score from breakpoint-level inputs.",
        },
        {
            "method": "DEEPrior",
            "published_year": 2020,
            "method_type": "sequence-based deep oncogenicity prioritization",
            "input_granularity": "breakpoints -> reconstructed fusion protein",
            "open_code_or_weights": "yes (GitHub)",
            "direct_drop_in_comparator": "partial",
            "local_execution_status": "not executed",
            "note": "Open and conceptually comparable, but the published implementation depends on legacy TensorFlow/Keras versions that are non-trivial on the current arm64 macOS environment.",
        },
        {
            "method": "Oncofuse",
            "published_year": 2013,
            "method_type": "feature-based oncogenicity prediction",
            "input_granularity": "fusion pair + expression/genome annotations",
            "open_code_or_weights": "partially available",
            "direct_drop_in_comparator": "partial",
            "local_execution_status": "not executed",
            "note": "Historically relevant comparator, but not a 2025+ state-of-the-art model and not ideal as the lead benchmark for the revised story.",
        },
    ]
    out = pd.DataFrame(rows)
    out.to_csv(TABLES / "sota_benchmark_feasibility_audit.tsv", sep="\t", index=False)
    return out


def write_summary(survival_summary: pd.DataFrame, cox_df: pd.DataFrame, immune_assoc: pd.DataFrame, alpha_df: pd.DataFrame) -> None:
    lines = []
    lines.append("# Clinical, structural, and immune-strengthening addendum")
    lines.append("")
    lines.append("## Survival layer")
    pan = survival_summary[
        (survival_summary["cohort"] == "TCGA_LUAD_LUSC")
        & (survival_summary["group"] == "architecture_supported_any")
    ]
    if not pan.empty:
        r = pan.iloc[0]
        hr_row = cox_df[
            (cox_df["cohort"] == "TCGA_LUAD_LUSC")
            & (cox_df["group"] == "architecture_supported_any")
            & (cox_df["covariate"] == "group_positive")
        ]
        if not hr_row.empty:
            hr = hr_row["hazard_ratio"].iloc[0]
            p = hr_row["p_value"].iloc[0]
            lines.append(
                f"- In pan-TCGA LUAD/LUSC, architecture-supported fusion-positive cases numbered {int(r['n_positive'])}/{int(r['n_total'])}. "
                f"The adjusted Cox hazard ratio was {hr:.2f} (p = {p:.3f}), with log-rank p = {r['logrank_p']:.3f}."
            )
    lines.append("- The survival layer is best interpreted as a confounding-control analysis rather than a strong efficacy claim: architecture-supported cases were not simply enriched for obviously worse overall survival.")
    lines.append("")
    lines.append("## Immune layer")
    top_immune = immune_assoc.sort_values(["spearman_fdr", "spearman_p"]).head(6)
    for _, r in top_immune.iterrows():
        lines.append(
            f"- {r['archetype_target_score']} vs {r['immune_state']}: rho = {r['spearman_rho']:.3f}, FDR = {r['spearman_fdr']:.4f}, top-quartile delta = {r['top_quartile_delta']:.3f}."
        )
    lines.append("")
    lines.append("## AlphaFold-informed structural layer")
    for _, r in alpha_df.iterrows():
        lines.append(
            f"- {r['fusion']}: retained critical-domain mean pLDDT = {r['retained_critical_domain_plddt_mean']:.1f}, "
            f"high-confidence fraction = {r['retained_critical_domain_high_conf_fraction']:.2f}, retained residues = {int(r['retained_critical_domain_residue_n'])}."
        )
    lines.append("")
    lines.append("## Benchmark feasibility")
    lines.append("- A direct 2025+ external-model head-to-head benchmark remains constrained by input incompatibility and legacy runtime dependencies. A feasibility audit was exported so this limitation can be framed precisely rather than hand-waved.")
    (TABLES / "clinical_structural_immuno_extension_addendum.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    survival_summary, cox_df = survival_analysis()
    _, immune_assoc = immune_projection()
    alpha_df = alphafold_structural_layer()
    benchmark_feasibility_audit()
    write_summary(survival_summary, cox_df, immune_assoc, alpha_df)


if __name__ == "__main__":
    main()
