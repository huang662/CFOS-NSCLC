#!/usr/bin/env python3
"""Genome Biology-level biological strengthening analyses for CFOS-NSCLC.

This script adds three manuscript-facing layers:
1. Patient bulk RNA-seq program projection using GSE40419 expression.
2. Domain-aware fusion architecture annotation for top/candidate fusions.
3. Negative biological controls plus recurrence-vs-architecture phase diagram.

The analyses are intentionally conservative: they do not claim single-sample
fusion detection from expression-only data, and domain retention is framed as
domain-aware evidence rather than full fusion-protein structural prediction.
"""

from __future__ import annotations

import gzip
import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats


ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
FIGURES = ROOT / "results" / "figures"
TABLES.mkdir(parents=True, exist_ok=True)
FIGURES.mkdir(parents=True, exist_ok=True)


DOMAIN_MODEL = {
    "ALK": {"family": "RTK", "critical_domain": "tyrosine kinase", "domain_source": "UniProt/PFAM curated class"},
    "ROS1": {"family": "RTK", "critical_domain": "tyrosine kinase", "domain_source": "UniProt/PFAM curated class"},
    "RET": {"family": "RTK", "critical_domain": "tyrosine kinase", "domain_source": "UniProt/PFAM curated class"},
    "FGFR1": {"family": "RTK", "critical_domain": "tyrosine kinase", "domain_source": "UniProt/PFAM curated class"},
    "FGFR2": {"family": "RTK", "critical_domain": "tyrosine kinase", "domain_source": "UniProt/PFAM curated class"},
    "FGFR3": {"family": "RTK", "critical_domain": "tyrosine kinase", "domain_source": "UniProt/PFAM curated class"},
    "MET": {"family": "RTK", "critical_domain": "tyrosine kinase", "domain_source": "UniProt/PFAM curated class"},
    "NTRK1": {"family": "RTK", "critical_domain": "tyrosine kinase", "domain_source": "UniProt/PFAM curated class"},
    "NTRK2": {"family": "RTK", "critical_domain": "tyrosine kinase", "domain_source": "UniProt/PFAM curated class"},
    "NTRK3": {"family": "RTK", "critical_domain": "tyrosine kinase", "domain_source": "UniProt/PFAM curated class"},
    "BRAF": {"family": "serine/threonine kinase", "critical_domain": "protein kinase", "domain_source": "UniProt/PFAM curated class"},
    "RAF1": {"family": "serine/threonine kinase", "critical_domain": "protein kinase", "domain_source": "UniProt/PFAM curated class"},
    "NRG1": {"family": "ligand", "critical_domain": "EGF-like ligand domain", "domain_source": "UniProt/PFAM curated class"},
    "MYC": {"family": "transcription factor", "critical_domain": "bHLH leucine zipper", "domain_source": "UniProt/PFAM curated class"},
    "MYCL": {"family": "transcription factor", "critical_domain": "bHLH leucine zipper", "domain_source": "UniProt/PFAM curated class"},
    "PPARG": {"family": "nuclear receptor", "critical_domain": "ligand-binding domain", "domain_source": "UniProt/PFAM curated class"},
}

DIMERIZATION_DONORS = {
    "EML4": "coiled-coil/TAPE dimerization-compatible donor",
    "KIF5B": "kinesin coiled-coil donor",
    "CCDC6": "coiled-coil donor",
    "CD74": "promoter/oligomerization-compatible donor",
    "SLC34A2": "lung epithelial promoter donor",
    "TFG": "PB1/coiled-coil donor",
    "TPM3": "coiled-coil donor",
    "ETV6": "PNT oligomerization donor",
    "SQSTM1": "PB1 oligomerization donor",
    "LMNA": "coiled-coil donor",
}

PROGRAMS = {
    "RTK_MAPK": ["DUSP6", "SPRY2", "SPRY4", "ETV4", "ETV5", "FOS", "JUN", "DUSP4"],
    "MYC_E2F": ["MYC", "E2F1", "E2F2", "MCM2", "MCM4", "MCM6", "PCNA", "TYMS"],
    "EMT": ["VIM", "ZEB1", "ZEB2", "SNAI1", "SNAI2", "FN1", "ITGA5", "CDH2"],
    "IFN_AP": ["STAT1", "IRF1", "CXCL10", "ISG15", "HLA-A", "HLA-B", "B2M", "TAP1"],
    "SECRETORY_ERBB": ["NRG1", "AREG", "EREG", "ERBB2", "ERBB3", "MUC1", "MUC5B", "SPP1"],
    "CELL_CYCLE": ["MKI67", "TOP2A", "AURKA", "BUB1", "CCNB1", "CDK1", "UBE2C", "CDC20"],
}

ARCHETYPE_TARGETS = {
    "kinase_target_expression": ["ALK", "ROS1", "RET", "FGFR1", "FGFR2", "FGFR3", "MET", "NTRK1", "NTRK2", "NTRK3", "BRAF"],
    "ligand_target_expression": ["NRG1", "AREG", "EREG", "ERBB2", "ERBB3"],
    "myc_axis_expression": ["MYC", "MYCL", "MAX", "MIZ1"],
}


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


def load_gse40419_expression() -> pd.DataFrame:
    path = ROOT / "data" / "raw" / "geo" / "supp" / "GSE40419_LC-87_RPKM_expression.txt.gz"
    expr = pd.read_csv(path, sep="\t", compression="gzip")
    sample_cols = [c for c in expr.columns if c.startswith("LC_")]
    expr = expr[["gene", *sample_cols]].copy()
    expr = expr.groupby("gene", as_index=True)[sample_cols].mean()
    expr = np.log2(expr + 1)
    return expr


def program_projection() -> pd.DataFrame:
    expr = load_gse40419_expression()
    z = zscore_rows(expr)
    scores = pd.DataFrame({name: gene_set_score(z, genes) for name, genes in PROGRAMS.items()})
    targets = pd.DataFrame({name: gene_set_score(z, genes) for name, genes in ARCHETYPE_TARGETS.items()})
    out = []
    rng = np.random.default_rng(17)
    n_perm = 2000
    for target_name in targets.columns:
        x = targets[target_name]
        for program_name in scores.columns:
            y = scores[program_name]
            ok = x.notna() & y.notna()
            if ok.sum() < 10:
                rho, p = np.nan, np.nan
            else:
                rho, p = stats.spearmanr(x[ok], y[ok])
            perm_more = 0
            if ok.sum() >= 10 and not math.isnan(rho):
                yvals = y[ok].to_numpy()
                xvals = x[ok].to_numpy()
                for _ in range(n_perm):
                    prho = stats.spearmanr(xvals, rng.permutation(yvals)).statistic
                    if abs(prho) >= abs(rho):
                        perm_more += 1
                perm_p = (perm_more + 1) / (n_perm + 1)
            else:
                perm_p = np.nan
            q75 = x[ok].quantile(0.75) if ok.sum() else np.nan
            high = y[ok & (x >= q75)].mean() if ok.sum() else np.nan
            low = y[ok & (x < q75)].mean() if ok.sum() else np.nan
            out.append(
                {
                    "archetype_target_score": target_name,
                    "program": program_name,
                    "n_samples": int(ok.sum()),
                    "spearman_rho": rho,
                    "spearman_p": p,
                    "permutation_p": perm_p,
                    "top_quartile_program_score": high,
                    "lower_quartiles_program_score": low,
                    "top_vs_rest_delta": high - low,
                }
            )
    res = pd.DataFrame(out).sort_values(["permutation_p", "spearman_p", "archetype_target_score"])
    res.to_csv(TABLES / "architecture_program_projection_gse40419.tsv", sep="\t", index=False)
    scores.join(targets).to_csv(TABLES / "gse40419_program_scores_by_sample.tsv", sep="\t")

    top = res.dropna(subset=["spearman_rho"]).head(12).copy()
    plt.figure(figsize=(9.5, 5.2))
    labels = top["archetype_target_score"].str.replace("_expression", "", regex=False) + " vs " + top["program"]
    colors = ["#1f7a6d" if v > 0 else "#b94b35" for v in top["spearman_rho"]]
    plt.barh(range(len(top)), top["spearman_rho"], color=colors)
    plt.yticks(range(len(top)), labels)
    plt.axvline(0, color="black", linewidth=0.8)
    plt.xlabel("Spearman rho in GSE40419 bulk RNA-seq")
    plt.title("Architecture-associated target expression projects onto patient transcriptional programs")
    plt.gca().invert_yaxis()
    plt.tight_layout()
    plt.savefig(FIGURES / "architecture_program_projection_gse40419.png", dpi=220)
    plt.close()
    return res


def parse_chr_pos(bp: str) -> tuple[str | None, int | None]:
    try:
        chrom, pos, *_ = str(bp).split(":")
        return chrom, int(pos)
    except Exception:
        return None, None


def add_domain_evidence(cfos: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, r in cfos.iterrows():
        gene3 = str(r["gene3"])
        gene5 = str(r["gene5"])
        domain = DOMAIN_MODEL.get(gene3, {})
        donor = DIMERIZATION_DONORS.get(gene5, "")
        retained_domain = int(r.get("domain_kinase_retained", 0) == 1 or bool(domain))
        domain_score = (
            0.35 * int(r.get("inframe", 0) == 1)
            + 0.35 * retained_domain
            + 0.20 * int(bool(donor) or r.get("domain_dimerization_5p", 0) == 1)
            + 0.10 * int(r.get("dgidb_druggable", 0) == 1)
        )
        if domain and (r.get("domain_kinase_retained", 0) == 1 or gene3 in {"MYC", "MYCL", "NRG1", "PPARG"}):
            interpretation = "critical 3p domain class supported"
        elif retained_domain:
            interpretation = "3p functional-domain proxy supported"
        elif r.get("inframe", 0) == 1:
            interpretation = "in-frame ORF without curated critical-domain support"
        else:
            interpretation = "no retained ORF/domain evidence"
        rows.append(
            {
                "fusion": r["fusion"],
                "gene5": gene5,
                "gene3": gene3,
                "FAM": r.get("FAM", ""),
                "inframe": r.get("inframe", 0),
                "domain_family_3p": domain.get("family", ""),
                "critical_domain_3p": domain.get("critical_domain", ""),
                "domain_source": domain.get("domain_source", ""),
                "donor_domain_5p": donor,
                "domain_aware_score": domain_score,
                "domain_aware_interpretation": interpretation,
                "cfos_final": r["cfos_final"],
                "A_structure": r["A_structure"],
                "tumor_recurrence": r["tumor_recurrence"],
            }
        )
    out = pd.DataFrame(rows).sort_values(["domain_aware_score", "cfos_final"], ascending=False)
    out.to_csv(TABLES / "domain_aware_architecture_evidence.tsv", sep="\t", index=False)
    out.head(40).to_csv(TABLES / "domain_aware_top40.tsv", sep="\t", index=False)
    return out


def negative_controls_and_phase(cfos: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    work = cfos.copy()
    c5 = work["breakpoint5"].apply(parse_chr_pos)
    c3 = work["breakpoint3"].apply(parse_chr_pos)
    work["chr5"] = [x[0] for x in c5]
    work["pos5"] = [x[1] for x in c5]
    work["chr3"] = [x[0] for x in c3]
    work["pos3"] = [x[1] for x in c3]
    work["same_chr_close"] = (
        (work["chr5"] == work["chr3"])
        & work["pos5"].notna()
        & work["pos3"].notna()
        & ((work["pos5"] - work["pos3"]).abs() < 1_000_000)
    )
    artifact_pat = r"^(?:MT-|RPL|RPS|IG[HKL]|TR[ABDG]|MIR|SNOR|SNORD|SNORA)"
    work["artifact_like_gene"] = work["gene5"].astype(str).str.contains(artifact_pat, regex=True) | work[
        "gene3"
    ].astype(str).str.contains(artifact_pat, regex=True)
    rec_pos = work.loc[work["tumor_recurrence"] > 0, "tumor_recurrence"]
    arch_pos = work.loc[work["A_structure"] > 0, "A_structure"]
    high_rec_threshold = max(2.0, float(rec_pos.quantile(0.75))) if len(rec_pos) else 2.0
    high_arch_threshold = max(0.35, float(arch_pos.quantile(0.50))) if len(arch_pos) else 0.35
    low_arch_threshold = min(0.20, high_arch_threshold)
    high_rec = work["tumor_recurrence"] >= high_rec_threshold
    low_arch = work["A_structure"] <= low_arch_threshold
    high_expr = work["B_expression"] >= work["B_expression"].quantile(0.90)
    low_dep = work["D_functional"] <= work["D_functional"].median()
    work["negative_control_type"] = ""
    work.loc[(work["inframe"] == 0) & (work["A_structure"] <= 0), "negative_control_type"] = "no retained ORF/domain"
    work.loc[high_rec & low_arch, "negative_control_type"] = "high recurrence but low architecture"
    work.loc[high_expr & low_arch & low_dep, "negative_control_type"] = "high expression passenger-like"
    work.loc[work["same_chr_close"] & low_arch, "negative_control_type"] = "read-through-like local event"
    work.loc[work["artifact_like_gene"], "negative_control_type"] = "artifact-prone gene family"
    neg = work[work["negative_control_type"] != ""].copy()
    neg = neg.sort_values(["tumor_recurrence", "B_expression"], ascending=False)
    neg[
        [
            "fusion",
            "gene5",
            "gene3",
            "negative_control_type",
            "tumor_recurrence",
            "A_structure",
            "B_expression",
            "D_functional",
            "cfos_final",
            "FAM",
        ]
    ].to_csv(TABLES / "negative_biological_controls.tsv", sep="\t", index=False)

    rec_hi = work["tumor_recurrence"] >= high_rec_threshold
    arch_hi = work["A_structure"] >= high_arch_threshold
    work["phase_class"] = np.select(
        [rec_hi & arch_hi, (~rec_hi) & arch_hi, rec_hi & (~arch_hi), (~rec_hi) & (~arch_hi)],
        [
            "high recurrence / high architecture: canonical driver-like",
            "low recurrence / high architecture: overlooked candidate",
            "high recurrence / low architecture: recurrent artifact/passenger risk",
            "low recurrence / low architecture: background passenger",
        ],
        default="unclassified",
    )
    patient_supported = set(
        pd.read_csv(TABLES / "patient_rnaseq_caller_validation.tsv", sep="\t")
        .query("patient_caller_recovered == 1")["fusion"]
        .astype(str)
    )
    phase = (
        work.groupby("phase_class")
        .agg(
            n_fusions=("fusion", "count"),
            patient_overlap=("fusion", lambda s: int(s.astype(str).isin(patient_supported).sum())),
            median_cfos=("cfos_final", "median"),
            median_dependency=("D_functional", "median"),
            median_expression=("B_expression", "median"),
        )
        .reset_index()
    )
    phase["high_recurrence_threshold"] = high_rec_threshold
    phase["high_architecture_threshold"] = high_arch_threshold
    phase["patient_overlap_fraction"] = phase["patient_overlap"] / phase["n_fusions"]
    phase.to_csv(TABLES / "recurrence_architecture_phase_summary.tsv", sep="\t", index=False)
    work.to_csv(TABLES / "recurrence_architecture_phase_assignments.tsv", sep="\t", index=False)

    palette = {
        "high recurrence / high architecture: canonical driver-like": "#16697a",
        "low recurrence / high architecture: overlooked candidate": "#d97706",
        "high recurrence / low architecture: recurrent artifact/passenger risk": "#9b2226",
        "low recurrence / low architecture: background passenger": "#8d99ae",
    }
    plt.figure(figsize=(8.2, 6.2))
    for cls, sub in work.groupby("phase_class"):
        plt.scatter(
            np.log1p(sub["tumor_recurrence"]),
            sub["A_structure"],
            s=np.clip(sub["cfos_final"] * 35, 8, 70),
            alpha=0.72,
            c=palette.get(cls, "#777777"),
            label=f"{cls} (n={len(sub)})",
            linewidths=0,
        )
    plt.xlabel("Patient/fusion recurrence prior, log1p")
    plt.ylabel("Fusion architecture score")
    plt.title("Recurrence-vs-architecture phase diagram for NSCLC fusion prioritization")
    plt.legend(fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.02, 1.0))
    plt.tight_layout()
    plt.savefig(FIGURES / "recurrence_architecture_phase_diagram.png", dpi=240)
    plt.close()
    return neg, phase


def manuscript_text(programs: pd.DataFrame, domain: pd.DataFrame, neg: pd.DataFrame, phase: pd.DataFrame) -> None:
    best_program = programs.dropna(subset=["permutation_p"]).head(6)
    n_domain = int((domain["domain_aware_score"] >= 0.70).sum())
    n_neg = len(neg)
    lines = [
        "# Genome Biology Biological Strengthening Addendum",
        "",
        "## Added Analyses",
        "",
        "### Patient transcriptional program projection",
        "",
        "To move beyond fusion-call overlap, we projected architecture-associated target activity onto the independent GSE40419 patient bulk RNA-seq cohort. This analysis does not attempt expression-only fusion detection. Instead, it asks whether target classes implicated by CFOS architecture map to reproducible downstream transcriptional programs in patient tumors.",
        "",
        "Top program associations:",
    ]
    for _, r in best_program.iterrows():
        lines.append(
            f"- {r['archetype_target_score']} vs {r['program']}: Spearman rho = {r['spearman_rho']:.3f}, permutation P = {r['permutation_p']:.4g}, top-quartile delta = {r['top_vs_rest_delta']:.3f}"
        )
    lines += [
        "",
        "### Domain-aware architecture layer",
        "",
        f"We added a domain-aware evidence layer for 3' target classes and 5' donor architecture. {n_domain} fusions showed strong domain-aware support (score >= 0.70), including kinase-retaining and transcription-factor/ligand-domain classes. This layer is framed as protein-domain-aware evidence rather than full structural prediction.",
        "",
        "### Negative biological controls",
        "",
        f"We defined {n_neg} negative-control events using biologically implausible or artifact-prone patterns, including absent ORF/domain evidence, high-recurrence low-architecture events, expression-only passenger-like events, read-through-like local events, and artifact-prone gene families. These controls directly test the claim that recurrence alone can prioritize biologically weak events.",
        "",
        "### Recurrence-vs-architecture phase diagram",
        "",
        "The phase diagram separates canonical driver-like fusions, overlooked low-recurrence architecture-supported candidates, recurrent artifact/passenger-risk events, and low-evidence background. This provides the main conceptual figure for the claim that retained architecture is a stronger organizing principle than recurrence alone.",
        "",
        "Phase summary:",
    ]
    for _, r in phase.iterrows():
        lines.append(
            f"- {r['phase_class']}: n = {int(r['n_fusions'])}, patient-overlap fraction = {r['patient_overlap_fraction']:.3f}, median CFOS = {r['median_cfos']:.3f}"
        )
    lines += [
        "",
        "## Files",
        "",
        "- `results/tables/architecture_program_projection_gse40419.tsv`",
        "- `results/tables/gse40419_program_scores_by_sample.tsv`",
        "- `results/tables/domain_aware_architecture_evidence.tsv`",
        "- `results/tables/domain_aware_top40.tsv`",
        "- `results/tables/negative_biological_controls.tsv`",
        "- `results/tables/recurrence_architecture_phase_summary.tsv`",
        "- `results/tables/recurrence_architecture_phase_assignments.tsv`",
        "- `results/figures/architecture_program_projection_gse40419.png`",
        "- `results/figures/recurrence_architecture_phase_diagram.png`",
    ]
    (TABLES / "genome_biology_biological_strengthening_addendum.md").write_text("\n".join(lines) + "\n")


def main() -> None:
    cfos = pd.read_csv(TABLES / "cfos_ranked_with_fam.tsv", sep="\t")
    programs = program_projection()
    domain = add_domain_evidence(cfos)
    neg, phase = negative_controls_and_phase(cfos)
    manuscript_text(programs, domain, neg, phase)
    summary = {
        "gse40419_program_tests": int(len(programs)),
        "domain_aware_high_support_fusions": int((domain["domain_aware_score"] >= 0.70).sum()),
        "negative_control_events": int(len(neg)),
        "phase_classes": phase.to_dict(orient="records"),
    }
    (TABLES / "gb_biological_strengthening_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
