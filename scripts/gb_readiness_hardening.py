#!/usr/bin/env python3
"""Hardening analyses requested before a Genome Biology submission.

Adds:
1. Strict source-holdout validation against independent patient/caller layers.
2. CDS-aware retained-domain mapping for recurrent candidates and controls.
3. Fusion-positive vs fusion-negative expression program analysis in lung models.
4. Independent caller/literature validation using ChimerKB/ChimerDB and FASTQ audit.
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import average_precision_score, roc_auc_score
from statsmodels.stats.multitest import multipletests


ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
FIGURES = ROOT / "results" / "figures"
TABLES.mkdir(exist_ok=True, parents=True)
FIGURES.mkdir(exist_ok=True, parents=True)


PROGRAMS = {
    "RTK_MAPK": ["DUSP6", "SPRY2", "SPRY4", "ETV4", "ETV5", "FOS", "JUN", "DUSP4"],
    "MYC_E2F": ["MYC", "E2F1", "E2F2", "MCM2", "MCM4", "MCM6", "PCNA", "TYMS"],
    "EMT": ["VIM", "ZEB1", "ZEB2", "SNAI1", "SNAI2", "FN1", "ITGA5", "CDH2"],
    "IFN_AP": ["STAT1", "IRF1", "CXCL10", "ISG15", "HLA-A", "HLA-B", "B2M", "TAP1"],
    "SECRETORY_ERBB": ["NRG1", "AREG", "EREG", "ERBB2", "ERBB3", "MUC1", "MUC5B", "SPP1"],
    "CELL_CYCLE": ["MKI67", "TOP2A", "AURKA", "BUB1", "CCNB1", "CDK1", "UBE2C", "CDC20"],
}

CRITICAL_DOMAINS_AA = {
    "ALK": [{"domain": "tyrosine kinase", "aa_start": 1116, "aa_end": 1383}],
    "ROS1": [{"domain": "tyrosine kinase", "aa_start": 1945, "aa_end": 2222}],
    "RET": [{"domain": "tyrosine kinase", "aa_start": 713, "aa_end": 1012}],
    "FGFR1": [{"domain": "tyrosine kinase", "aa_start": 478, "aa_end": 766}],
    "FGFR2": [{"domain": "tyrosine kinase", "aa_start": 482, "aa_end": 770}],
    "FGFR3": [{"domain": "tyrosine kinase", "aa_start": 455, "aa_end": 760}],
    "MET": [{"domain": "tyrosine kinase", "aa_start": 1078, "aa_end": 1345}],
    "NTRK1": [{"domain": "tyrosine kinase", "aa_start": 510, "aa_end": 781}],
    "NTRK2": [{"domain": "tyrosine kinase", "aa_start": 540, "aa_end": 810}],
    "NTRK3": [{"domain": "tyrosine kinase", "aa_start": 540, "aa_end": 840}],
    "BRAF": [{"domain": "protein kinase", "aa_start": 457, "aa_end": 717}],
    "RAF1": [{"domain": "protein kinase", "aa_start": 340, "aa_end": 609}],
    "NRG1": [{"domain": "EGF-like ligand", "aa_start": 177, "aa_end": 226}],
    "MYC": [{"domain": "bHLH leucine zipper", "aa_start": 355, "aa_end": 439}],
    "MYCL": [{"domain": "bHLH leucine zipper", "aa_start": 238, "aa_end": 364}],
    "PPARG": [{"domain": "ligand-binding domain", "aa_start": 314, "aa_end": 505}],
}

DIMERIZATION_DONORS = {"EML4", "KIF5B", "CCDC6", "CD74", "SLC34A2", "TFG", "TPM3", "ETV6", "SQSTM1", "LMNA"}


def clean_gene(x: str) -> str:
    return re.sub(r"\s*\(.*?\)\s*", "", str(x)).strip()


def parse_bp(bp: str) -> tuple[str | None, int | None, str | None]:
    try:
        chrom, pos, strand = str(bp).split(":")[:3]
        return chrom, int(pos), strand
    except Exception:
        return None, None, None


def bh(pvals: list[float]) -> list[float]:
    arr = np.array([1.0 if pd.isna(x) else float(x) for x in pvals])
    return list(multipletests(arr, method="fdr_bh")[1])


def safe_auc(y: pd.Series, score: pd.Series) -> tuple[float, float]:
    if y.nunique() < 2:
        return np.nan, np.nan
    return roc_auc_score(y, score), average_precision_score(y, score)


def load_chimerkb_pairs() -> pd.DataFrame:
    path = ROOT / "data" / "external" / "chimerdb" / "manual" / "ChimerKB4.xlsx"
    df = pd.read_excel(path)
    df["gene5"] = df["H_gene"].astype(str)
    df["gene3"] = df["T_gene"].astype(str)
    df["fusion"] = df["gene5"] + "--" + df["gene3"]
    df["is_lung_related"] = df["Disease"].astype(str).str.contains("lung|NSCLC|LUAD|LUSC", case=False, na=False)
    agg = df.groupby("fusion").agg(
        chimerkb_records=("fusion", "size"),
        chimerkb_sources=("Source", lambda x: ";".join(sorted(set(map(str, x)))[:8])),
        chimerkb_lung_records=("is_lung_related", "sum"),
        chimerkb_validation=("Validation", lambda x: ";".join(sorted(set(map(str, x.dropna())))[:6])),
        chimerkb_frame=("Frame", lambda x: ";".join(sorted(set(map(str, x.dropna())))[:6])),
    )
    agg["chimerkb_present"] = 1
    return agg.reset_index()


def strict_source_holdout(cfos: pd.DataFrame) -> pd.DataFrame:
    patient = pd.read_csv(TABLES / "patient_rnaseq_caller_validation.tsv", sep="\t")[
        ["fusion", "patient_caller_recovered"]
    ].copy()
    chimer = load_chimerkb_pairs()[["fusion", "chimerkb_present", "chimerkb_records", "chimerkb_lung_records"]]
    df = cfos.merge(patient, on="fusion", how="left").merge(chimer, on="fusion", how="left")
    df[["patient_caller_recovered", "chimerkb_present", "chimerkb_records", "chimerkb_lung_records"]] = df[
        ["patient_caller_recovered", "chimerkb_present", "chimerkb_records", "chimerkb_lung_records"]
    ].fillna(0)

    df["score_no_knowledge"] = (
        0.35 * df["A_structure"]
        + 0.22 * df["B_expression"]
        + 0.25 * df["C_tumor_specificity"]
        + 0.18 * df["D_functional"]
    )
    df["score_no_patient_recurrence"] = (
        0.42 * df["A_structure"] + 0.25 * df["B_expression"] + 0.20 * df["D_functional"] + 0.13 * df["E_knowledge"]
    )
    df["score_architecture_gate"] = (
        df["cfos_final"] * (0.35 + 0.65 * (df["A_structure"] > 0).astype(float))
        - 0.25 * ((df["A_structure"] == 0) & df["FAM"].astype(str).str.contains("passenger", case=False)).astype(float)
    )
    df["score_architecture_gate"] = df["score_architecture_gate"].clip(lower=0)
    df["score_architecture_only"] = df["A_structure"]

    rows = []
    scores = {
        "CFOS-final": "cfos_final",
        "source-holdout:no-knowledge": "score_no_knowledge",
        "source-holdout:no-patient-recurrence": "score_no_patient_recurrence",
        "architecture-gated-final": "score_architecture_gate",
        "architecture-only": "score_architecture_only",
        "recurrence-only": "tumor_recurrence",
        "expression-only": "B_expression",
    }
    labels = {
        "FusionGDB_TCGA_LUAD_LUSC_patient_caller": "patient_caller_recovered",
        "ChimerKB_independent_knowledge_caller": "chimerkb_present",
    }
    for label_name, label_col in labels.items():
        y = df[label_col].astype(int)
        for score_name, col in scores.items():
            auc, ap = safe_auc(y, df[col].fillna(0))
            for frac in [0.01, 0.05, 0.10]:
                n = max(1, int(len(df) * frac))
                top = df.nlargest(n, col)
                a = int(top[label_col].sum())
                rows.append(
                    {
                        "validation_layer": label_name,
                        "score": score_name,
                        "top_fraction": frac,
                        "top_n": n,
                        "positives_total": int(y.sum()),
                        "positives_in_top": a,
                        "top_positive_fraction": a / n,
                        "background_positive_fraction": float(y.mean()),
                        "enrichment": (a / n) / y.mean() if y.mean() else np.nan,
                        "auc": auc,
                        "average_precision": ap,
                    }
                )
    out = pd.DataFrame(rows)
    out["comparison_note"] = "Scores exclude the validation source named in score where indicated; ChimerKB is not used in CFOS training."
    out.to_csv(TABLES / "source_holdout_validation.tsv", sep="\t", index=False)
    df.sort_values("score_architecture_gate", ascending=False).to_csv(
        TABLES / "cfos_architecture_gated_scores.tsv", sep="\t", index=False
    )

    plot = out[(out["top_fraction"] == 0.05) & (out["validation_layer"].str.contains("patient"))].copy()
    plt.figure(figsize=(8.8, 4.8))
    plt.barh(plot["score"], plot["enrichment"], color="#315f72")
    plt.xlabel("Top 5% enrichment against patient caller layer")
    plt.title("Strict source-holdout and architecture-gated validation")
    plt.tight_layout()
    plt.savefig(FIGURES / "source_holdout_validation_top5.png", dpi=240)
    plt.close()
    return out


def parse_gtf_attrs(attr: str) -> dict[str, str]:
    out = {}
    for part in attr.strip().split(";"):
        part = part.strip()
        if not part or " " not in part:
            continue
        k, v = part.split(" ", 1)
        out[k] = v.strip().strip('"')
    return out


def load_cds_models(genes: set[str]) -> dict[str, dict]:
    gtf = ROOT / "data" / "raw" / "references" / "unpacked" / "gencode.v46.annotation.gtf"
    cds_by_tx: dict[tuple[str, str], dict] = {}
    with open(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            chrom, source, feature, start, end, score, strand, frame, attrs = line.rstrip("\n").split("\t")
            if feature != "CDS":
                continue
            a = parse_gtf_attrs(attrs)
            gene = a.get("gene_name")
            if gene not in genes:
                continue
            tx = a.get("transcript_id", "")
            key = (gene, tx)
            rec = cds_by_tx.setdefault(key, {"gene": gene, "tx": tx, "chrom": chrom, "strand": strand, "segments": []})
            rec["segments"].append((int(start), int(end)))
    models = {}
    for (gene, tx), rec in cds_by_tx.items():
        length = sum(e - s + 1 for s, e in rec["segments"])
        if gene not in models or length > models[gene]["cds_len_nt"]:
            rec["segments"] = sorted(rec["segments"])
            rec["cds_len_nt"] = length
            models[gene] = rec
    return models


def retained_aa_interval(model: dict, breakpoint_pos: int | None) -> tuple[float, int | None, int | None, int | None]:
    if not model or breakpoint_pos is None:
        return np.nan, None, None, None
    segs = model["segments"]
    total = model["cds_len_nt"]
    strand = model["strand"]
    if strand == "+":
        retained_nt = 0
        for s, e in segs:
            if e <= breakpoint_pos:
                continue
            retained_nt += e - max(s, breakpoint_pos + 1) + 1
        start_nt = total - retained_nt + 1 if retained_nt > 0 else None
        end_nt = total if retained_nt > 0 else None
    else:
        retained_nt = 0
        for s, e in segs:
            if s >= breakpoint_pos:
                continue
            retained_nt += min(e, breakpoint_pos - 1) - s + 1
        start_nt = total - retained_nt + 1 if retained_nt > 0 else None
        end_nt = total if retained_nt > 0 else None
    frac = retained_nt / total if total else np.nan
    aa_start = math.ceil(start_nt / 3) if start_nt else None
    aa_end = math.floor(end_nt / 3) if end_nt else None
    return frac, aa_start, aa_end, total // 3


def domain_retention_mapping(cfos: pd.DataFrame) -> pd.DataFrame:
    genes = set(cfos["gene3"].astype(str)) | set(CRITICAL_DOMAINS_AA)
    models = load_cds_models(genes)
    rows = []
    for _, r in cfos.iterrows():
        chrom, pos, bp_strand = parse_bp(r["breakpoint3"])
        gene = str(r["gene3"])
        model = models.get(gene, {})
        frac, aa_start, aa_end, protein_len = retained_aa_interval(model, pos)
        domains = CRITICAL_DOMAINS_AA.get(gene, [])
        best_domain = ""
        best_overlap = 0.0
        retained = 0
        for d in domains:
            if aa_start is None or aa_end is None:
                overlap = 0
            else:
                overlap = max(0, min(aa_end, d["aa_end"]) - max(aa_start, d["aa_start"]) + 1)
            domain_len = d["aa_end"] - d["aa_start"] + 1
            ov_frac = overlap / domain_len if domain_len else 0
            if ov_frac > best_overlap:
                best_overlap = ov_frac
                best_domain = d["domain"]
            retained = int(retained or ov_frac >= 0.5)
        rows.append(
            {
                "fusion": r["fusion"],
                "gene5": r["gene5"],
                "gene3": gene,
                "breakpoint3": r["breakpoint3"],
                "gencode_transcript_model": model.get("tx", ""),
                "gencode_cds_strand": model.get("strand", ""),
                "protein_length_aa_estimate": protein_len,
                "retained_3p_cds_fraction": frac,
                "retained_aa_start_estimate": aa_start,
                "retained_aa_end_estimate": aa_end,
                "critical_domain": best_domain,
                "critical_domain_overlap_fraction": best_overlap,
                "critical_domain_retained": retained,
                "inframe": r["inframe"],
                "A_structure": r["A_structure"],
                "cfos_final": r["cfos_final"],
                "FAM": r["FAM"],
            }
        )
    out = pd.DataFrame(rows)
    out["domain_retention_confidence"] = np.select(
        [
            (out["critical_domain_retained"] == 1) & (out["inframe"] == 1),
            (out["critical_domain_overlap_fraction"] > 0) & (out["inframe"] == 1),
            out["retained_3p_cds_fraction"].notna(),
        ],
        ["high", "partial", "cds-mapped-no-critical-domain"],
        default="unmapped",
    )
    out.sort_values(["critical_domain_retained", "critical_domain_overlap_fraction", "cfos_final"], ascending=False).to_csv(
        TABLES / "retained_domain_mapping.tsv", sep="\t", index=False
    )
    keep = out[
        out["gene3"].isin(CRITICAL_DOMAINS_AA)
        | out["fusion"].isin(["EML4--ALK", "SLC34A2--ROS1", "NSD3--FGFR1", "PVT1--MYC", "RLF--MYCL"])
    ].copy()
    keep.to_csv(TABLES / "retained_domain_mapping_key_fusions.tsv", sep="\t", index=False)
    return out


def load_lung_depmap_expression() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    model = pd.read_csv(ROOT / "data" / "external" / "depmap" / "manual" / "DepMap24Q2_Model.csv", low_memory=False)
    lung_ids = set(model.loc[model["OncotreeLineage"].astype(str).str.contains("Lung", case=False, na=False), "ModelID"])
    expr = pd.read_csv(
        ROOT / "data" / "external" / "depmap" / "manual" / "DepMap24Q2_OmicsExpressionProteinCodingGenesTPMLogp1.csv",
        low_memory=False,
    )
    expr = expr.rename(columns={"Unnamed: 0": "ModelID"})
    expr = expr[expr["ModelID"].isin(lung_ids)].set_index("ModelID")
    expr.columns = [clean_gene(c) for c in expr.columns]
    expr = expr.groupby(level=0, axis=1).mean()
    fusion = pd.read_csv(ROOT / "data" / "external" / "tumorfusions" / "manual" / "DepMap24Q2_OmicsFusionFiltered.csv")
    fusion["LeftGeneClean"] = fusion["LeftGene"].map(clean_gene)
    fusion["RightGeneClean"] = fusion["RightGene"].map(clean_gene)
    fusion["fusion"] = fusion["FusionName"].astype(str)
    fusion = fusion[fusion["ModelID"].isin(lung_ids)].copy()
    return expr, fusion, model


def zscore_columns(expr: pd.DataFrame) -> pd.DataFrame:
    mu = expr.mean(axis=0)
    sd = expr.std(axis=0).replace(0, np.nan)
    return ((expr - mu) / sd).fillna(0)


def depmap_fusion_positive_programs(cfos: pd.DataFrame) -> pd.DataFrame:
    expr, fusion, model = load_lung_depmap_expression()
    z = zscore_columns(expr)
    program_scores = pd.DataFrame(index=z.index)
    for name, genes in PROGRAMS.items():
        present = [g for g in genes if g in z.columns]
        program_scores[name] = z[present].mean(axis=1) if present else np.nan

    arch_fusions = set(cfos.loc[cfos["A_structure"] > 0, "fusion"].astype(str))
    fusion["architecture_supported"] = fusion["fusion"].isin(arch_fusions)
    fusion["gene3"] = fusion["RightGeneClean"]
    fusion["target_class"] = np.select(
        [
            fusion["gene3"].isin(["ALK", "ROS1", "RET", "FGFR1", "FGFR2", "FGFR3", "MET", "NTRK1", "NTRK2", "NTRK3", "BRAF", "RAF1"]),
            fusion["gene3"].isin(["NRG1", "AREG", "EREG", "ERBB2", "ERBB3"]),
            fusion["gene3"].isin(["MYC", "MYCL"]),
        ],
        ["kinase_fusion_positive", "ligand_fusion_positive", "myc_axis_fusion_positive"],
        default="other_fusion_positive",
    )
    tests = []
    groups = {
        "architecture_supported_any": set(fusion.loc[fusion["architecture_supported"], "ModelID"]),
        "kinase_fusion_positive": set(fusion.loc[fusion["target_class"] == "kinase_fusion_positive", "ModelID"]),
        "ligand_fusion_positive": set(fusion.loc[fusion["target_class"] == "ligand_fusion_positive", "ModelID"]),
        "myc_axis_fusion_positive": set(fusion.loc[fusion["target_class"] == "myc_axis_fusion_positive", "ModelID"]),
        "EML4--ALK_positive": set(fusion.loc[fusion["fusion"] == "EML4--ALK", "ModelID"]),
        "SLC34A2--ROS1_positive": set(fusion.loc[fusion["fusion"] == "SLC34A2--ROS1", "ModelID"]),
    }
    for group, pos_ids in groups.items():
        pos_ids = sorted(pos_ids & set(program_scores.index))
        neg_ids = sorted(set(program_scores.index) - set(pos_ids))
        for program in program_scores.columns:
            pos = program_scores.loc[pos_ids, program].dropna()
            neg = program_scores.loc[neg_ids, program].dropna()
            if len(pos) < 2 or len(neg) < 5:
                p = np.nan
                d = np.nan
            else:
                p = stats.mannwhitneyu(pos, neg, alternative="two-sided").pvalue
                pooled = math.sqrt((pos.var(ddof=1) + neg.var(ddof=1)) / 2)
                d = (pos.mean() - neg.mean()) / pooled if pooled else np.nan
            tests.append(
                {
                    "fusion_positive_group": group,
                    "program": program,
                    "n_positive_models": len(pos),
                    "n_negative_models": len(neg),
                    "positive_mean_score": pos.mean() if len(pos) else np.nan,
                    "negative_mean_score": neg.mean() if len(neg) else np.nan,
                    "delta": (pos.mean() - neg.mean()) if len(pos) and len(neg) else np.nan,
                    "cohens_d": d,
                    "mannwhitney_p": p,
                }
            )
    out = pd.DataFrame(tests)
    out["bh_fdr"] = bh(out["mannwhitney_p"].tolist())
    out.sort_values(["bh_fdr", "mannwhitney_p", "fusion_positive_group"]).to_csv(
        TABLES / "fusion_positive_expression_programs_depmap_lung.tsv", sep="\t", index=False
    )
    program_scores.to_csv(TABLES / "depmap_lung_program_scores_by_model.tsv", sep="\t")

    plot = out[(out["fusion_positive_group"].isin(["architecture_supported_any", "kinase_fusion_positive", "ligand_fusion_positive", "myc_axis_fusion_positive"]))].copy()
    plot = plot.sort_values("bh_fdr").head(18)
    plt.figure(figsize=(9.2, 5.4))
    labels = plot["fusion_positive_group"].str.replace("_positive", "", regex=False) + " / " + plot["program"]
    colors = ["#1f7a6d" if x >= 0 else "#b94b35" for x in plot["delta"]]
    plt.barh(range(len(plot)), plot["delta"], color=colors)
    plt.yticks(range(len(plot)), labels)
    plt.axvline(0, color="black", linewidth=0.8)
    plt.xlabel("Program score difference: fusion-positive minus fusion-negative lung models")
    plt.title("Fusion-positive expression programs in DepMap lung models")
    plt.gca().invert_yaxis()
    plt.tight_layout()
    plt.savefig(FIGURES / "fusion_positive_expression_programs_depmap_lung.png", dpi=240)
    plt.close()
    return out


def independent_caller_and_fastq_audit(cfos: pd.DataFrame) -> pd.DataFrame:
    chimer = load_chimerkb_pairs()
    df = cfos.merge(chimer, on="fusion", how="left")
    df["chimerkb_present"] = df["chimerkb_present"].fillna(0).astype(int)
    df["chimerkb_records"] = df["chimerkb_records"].fillna(0).astype(int)
    df["score_architecture_gate"] = (
        df["cfos_final"] * (0.35 + 0.65 * (df["A_structure"] > 0).astype(float))
        - 0.25 * ((df["A_structure"] == 0) & df["FAM"].astype(str).str.contains("passenger", case=False)).astype(float)
    ).clip(lower=0)
    rows = []
    for score_name, col in {
        "architecture-gated-final": "score_architecture_gate",
        "architecture-only": "A_structure",
        "recurrence-only": "tumor_recurrence",
        "knowledge-only": "E_knowledge",
    }.items():
        auc, ap = safe_auc(df["chimerkb_present"], df[col].fillna(0))
        for frac in [0.01, 0.05, 0.10]:
            n = max(1, int(len(df) * frac))
            top = df.nlargest(n, col)
            rows.append(
                {
                    "independent_layer": "ChimerKB",
                    "score": score_name,
                    "top_fraction": frac,
                    "top_n": n,
                    "positives_in_top": int(top["chimerkb_present"].sum()),
                    "background_positive_fraction": float(df["chimerkb_present"].mean()),
                    "top_positive_fraction": float(top["chimerkb_present"].mean()),
                    "auc": auc,
                    "average_precision": ap,
                }
            )
    out = pd.DataFrame(rows)
    out.to_csv(TABLES / "independent_chimerkb_validation.tsv", sep="\t", index=False)

    fastq_dir = ROOT / "data" / "raw" / "geo" / "fastq" / "GSE40419"
    fastqs = sorted(fastq_dir.glob("*.fastq.gz"))
    audit = pd.DataFrame(
        [
            {
                "file": str(p.relative_to(ROOT)),
                "size_gb": p.stat().st_size / 1e9,
                "status": "downloaded_single_end_or_partial_pair_requires_mate_check",
            }
            for p in fastqs
        ]
    )
    if audit.empty:
        audit = pd.DataFrame([{"file": "", "size_gb": 0, "status": "no_fastq_downloaded"}])
    audit.to_csv(TABLES / "fastq_mini_validation_audit.tsv", sep="\t", index=False)
    return out


def update_addendum(summary: dict) -> None:
    lines = [
        "# Genome Biology Submission Hardening Addendum",
        "",
        "## Strict Source-Holdout",
        "",
        "A strict source-holdout layer was added to separate discovery priors from validation labels. The analysis reports scores that remove knowledge evidence, remove patient-recurrence context, and apply an architecture gate before validating against FusionGDB TCGA LUAD/LUSC patient caller evidence and independent ChimerKB evidence.",
        "",
        "## Retained-Domain Mapping",
        "",
        "A CDS-aware retained-domain map was added using GENCODE CDS intervals and curated critical-domain amino-acid intervals for canonical fusion target classes. The output estimates retained 3' CDS fraction, retained amino-acid interval, critical-domain overlap fraction, and retention confidence for all CFOS fusions.",
        "",
        "## Fusion-Positive Expression Programs",
        "",
        "DepMap lung models were split into fusion-positive and fusion-negative groups using per-model fusion calls, then compared across RTK/MAPK, MYC/E2F, EMT, IFN/antigen-presentation, secretory/ERBB, and cell-cycle programs. This directly addresses whether fusion-positive models exhibit downstream transcriptional states.",
        "",
        "## Independent Caller/FASTQ Layer",
        "",
        "ChimerKB/ChimerDB was added as an independent caller/literature validation layer. FASTQ mini-validation remains audited separately because the local GSE40419 raw-read layer currently contains only downloaded/partial files and should not be overclaimed as completed STAR-Fusion/Arriba validation.",
        "",
        "## Output Files",
        "",
        "- `results/tables/source_holdout_validation.tsv`",
        "- `results/tables/cfos_architecture_gated_scores.tsv`",
        "- `results/tables/retained_domain_mapping.tsv`",
        "- `results/tables/retained_domain_mapping_key_fusions.tsv`",
        "- `results/tables/fusion_positive_expression_programs_depmap_lung.tsv`",
        "- `results/tables/depmap_lung_program_scores_by_model.tsv`",
        "- `results/tables/independent_chimerkb_validation.tsv`",
        "- `results/tables/fastq_mini_validation_audit.tsv`",
        "- `results/figures/source_holdout_validation_top5.png`",
        "- `results/figures/fusion_positive_expression_programs_depmap_lung.png`",
    ]
    (TABLES / "genome_biology_submission_hardening_addendum.md").write_text("\n".join(lines) + "\n")
    (TABLES / "gb_submission_hardening_summary.json").write_text(json.dumps(summary, indent=2))


def main() -> None:
    cfos = pd.read_csv(TABLES / "cfos_ranked_with_fam.tsv", sep="\t")
    holdout = strict_source_holdout(cfos)
    domain = domain_retention_mapping(cfos)
    expr = depmap_fusion_positive_programs(cfos)
    indep = independent_caller_and_fastq_audit(cfos)
    fastq_audit = pd.read_csv(TABLES / "fastq_mini_validation_audit.tsv", sep="\t")
    summary = {
        "source_holdout_rows": int(len(holdout)),
        "retained_domain_mapped_fusions": int(domain["retained_3p_cds_fraction"].notna().sum()),
        "critical_domain_retained_fusions": int(domain["critical_domain_retained"].sum()),
        "fusion_positive_program_tests": int(len(expr)),
        "significant_fusion_positive_program_tests_fdr_0_10": int((expr["bh_fdr"] <= 0.10).sum()),
        "independent_chimerkb_rows": int(len(indep)),
        "fastq_files_audited": int(len(fastq_audit)),
    }
    update_addendum(summary)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
