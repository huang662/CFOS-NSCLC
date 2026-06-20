#!/usr/bin/env python3
from __future__ import annotations

from pathlib import Path
import math
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler


ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
SUPP = ROOT / "results" / "manuscript" / "nature_ordered_assets" / "tables"

PRIMARY_FEATURES = ["A_structure", "B_expression", "C_tumor_specificity", "D_functional", "E_knowledge"]


def load_patient_layer() -> pd.DataFrame:
    df = pd.read_csv(TABLES / "patient_support_multilevel.tsv", sep="\t")
    if "patient_present_exact" not in df.columns:
        raise RuntimeError("patient_support_multilevel.tsv lacks patient_present_exact")
    return df


def cv_logistic(df: pd.DataFrame, features: list[str], label: str = "patient_present_exact") -> dict:
    y = df[label].astype(int).to_numpy()
    x = df[features].fillna(0).astype(float)
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    model = Pipeline(
        [
            ("scaler", StandardScaler()),
            ("clf", LogisticRegression(max_iter=5000, class_weight="balanced", solver="liblinear", random_state=42)),
        ]
    )
    prob = cross_val_predict(model, x, y, cv=cv, method="predict_proba")[:, 1]
    model.fit(x, y)
    coefs = model.named_steps["clf"].coef_.ravel()
    return {
        "features": ";".join(features),
        "n_features": len(features),
        "n_fusions": len(df),
        "n_exact_positive": int(y.sum()),
        "cv_auc": roc_auc_score(y, prob),
        "cv_average_precision": average_precision_score(y, prob),
        "max_abs_feature": features[int(np.argmax(np.abs(coefs)))],
        "max_abs_coefficient": float(coefs[int(np.argmax(np.abs(coefs)))]),
    }


def knowledge_recurrence_free_models(df: pd.DataFrame) -> pd.DataFrame:
    models = {
        "structure_only": ["A_structure"],
        "knowledge_free_recurrence_free_ABD": ["A_structure", "B_expression", "D_functional"],
        "knowledge_free_no_structure_BD": ["B_expression", "D_functional"],
        "no_knowledge_ABCD": ["A_structure", "B_expression", "C_tumor_specificity", "D_functional"],
        "all_five_reference": PRIMARY_FEATURES,
    }
    out = []
    for name, features in models.items():
        row = cv_logistic(df, features)
        row["model"] = name
        row["uses_knowledge_feature"] = "E_knowledge" in features
        row["uses_tumor_context_feature"] = "C_tumor_specificity" in features
        row["uses_explicit_recurrence_variable"] = False
        out.append(row)
    return pd.DataFrame(out)[
        [
            "model",
            "features",
            "uses_knowledge_feature",
            "uses_tumor_context_feature",
            "uses_explicit_recurrence_variable",
            "n_fusions",
            "n_exact_positive",
            "cv_auc",
            "cv_average_precision",
            "max_abs_feature",
            "max_abs_coefficient",
        ]
    ]


def bootstrap_metric_differences(df: pd.DataFrame, n_boot: int = 5000) -> pd.DataFrame:
    rng = np.random.default_rng(42)
    y = df["patient_present_exact"].astype(int).to_numpy()
    scores = {
        "architecture_gated_vs_architecture_only": (
            df["score_architecture_gated"].fillna(0).to_numpy(),
            df["A_structure"].fillna(0).to_numpy(),
        ),
        "architecture_only_vs_recurrence_only": (
            df["A_structure"].fillna(0).to_numpy(),
            df["tumor_recurrence"].fillna(0).to_numpy(),
        ),
        "knowledge_free_ABD_vs_all_five_reference": (None, None),
    }

    # Add model probabilities for the knowledge-free comparison.
    probs = {}
    for name, feats in {
        "knowledge_free_ABD": ["A_structure", "B_expression", "D_functional"],
        "all_five_reference": PRIMARY_FEATURES,
    }.items():
        x = df[feats].fillna(0).astype(float)
        model = Pipeline(
            [
                ("scaler", StandardScaler()),
                ("clf", LogisticRegression(max_iter=5000, class_weight="balanced", solver="liblinear", random_state=42)),
            ]
        )
        cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
        probs[name] = cross_val_predict(model, x, y, cv=cv, method="predict_proba")[:, 1]
    scores["knowledge_free_ABD_vs_all_five_reference"] = (probs["knowledge_free_ABD"], probs["all_five_reference"])

    rows = []
    idx = np.arange(len(df))
    for comparison, (a, b) in scores.items():
        auc_a = roc_auc_score(y, a)
        auc_b = roc_auc_score(y, b)
        deltas = []
        for _ in range(n_boot):
            sample = rng.choice(idx, size=len(idx), replace=True)
            yb = y[sample]
            if len(np.unique(yb)) < 2:
                continue
            deltas.append(roc_auc_score(yb, a[sample]) - roc_auc_score(yb, b[sample]))
        arr = np.array(deltas)
        rows.append(
            {
                "comparison": comparison,
                "auc_first": auc_a,
                "auc_second": auc_b,
                "auc_delta": auc_a - auc_b,
                "delta_ci_low": float(np.quantile(arr, 0.025)),
                "delta_ci_high": float(np.quantile(arr, 0.975)),
                "bootstrap_p_delta_le_0": float(np.mean(arr <= 0)),
                "interpretation": "exploratory; paired bootstrap over candidate fusions",
            }
        )
    return pd.DataFrame(rows)


def top_enrichment_uncertainty(df: pd.DataFrame, score_col: str, top_frac: float = 0.05, n_boot: int = 5000) -> pd.DataFrame:
    n_top = max(1, int(round(len(df) * top_frac)))
    work = df.sort_values(score_col, ascending=False).copy()
    work["in_top"] = 0
    work.iloc[:n_top, work.columns.get_loc("in_top")] = 1
    table = pd.crosstab(work["in_top"], work["patient_present_exact"])
    # Ensure complete 2x2 layout.
    for idx in [0, 1]:
        if idx not in table.index:
            table.loc[idx] = 0
    for col in [0, 1]:
        if col not in table.columns:
            table[col] = 0
    table = table.sort_index().sort_index(axis=1)
    odds_ratio, fisher_p = stats.fisher_exact(table.to_numpy())

    bg = work["patient_present_exact"].mean()
    top_rate = work.loc[work["in_top"] == 1, "patient_present_exact"].mean()
    observed = top_rate / bg if bg > 0 else np.nan

    rng = np.random.default_rng(42)
    enrichments = []
    idx = np.arange(len(work))
    for _ in range(n_boot):
        sample = rng.choice(idx, len(idx), replace=True)
        b = work.iloc[sample].copy()
        b = b.sort_values(score_col, ascending=False)
        top = b.iloc[:n_top]
        bg_b = b["patient_present_exact"].mean()
        top_b = top["patient_present_exact"].mean()
        if bg_b > 0:
            enrichments.append(top_b / bg_b)
    arr = np.array(enrichments)
    return pd.DataFrame(
        [
            {
                "score": score_col,
                "top_fraction": top_frac,
                "n_top": n_top,
                "positives_total": int(work["patient_present_exact"].sum()),
                "positives_in_top": int(work.loc[work["in_top"] == 1, "patient_present_exact"].sum()),
                "observed_enrichment": observed,
                "bootstrap_enrichment_ci_low": float(np.quantile(arr, 0.025)),
                "bootstrap_enrichment_ci_high": float(np.quantile(arr, 0.975)),
                "fisher_exact_p": fisher_p,
                "odds_ratio_top_vs_rest": odds_ratio,
            }
        ]
    )


def weight_sensitivity(df: pd.DataFrame, n_iter: int = 5000) -> tuple[pd.DataFrame, pd.DataFrame]:
    rng = np.random.default_rng(42)
    y = df["patient_present_exact"].astype(int).to_numpy()
    arch_components = ["inframe", "domain_kinase_retained", "domain_dimerization_5p"]
    rows = []
    x = df[arch_components].fillna(0).astype(float).to_numpy()
    for i in range(n_iter):
        weights = rng.dirichlet(np.ones(3))
        score = x @ weights
        rows.append(
            {
                "analysis": "architecture_component_weights",
                "iteration": i,
                "w_inframe": weights[0],
                "w_kinase_domain": weights[1],
                "w_dimerization_5p": weights[2],
                "auc": roc_auc_score(y, score),
                "average_precision": average_precision_score(y, score),
            }
        )
    arch_df = pd.DataFrame(rows)

    layer_rows = []
    z = df[PRIMARY_FEATURES].fillna(0).astype(float).to_numpy()
    for i in range(n_iter):
        weights = rng.dirichlet(np.ones(5))
        score = z @ weights
        layer_rows.append(
            {
                "analysis": "five_layer_random_weights",
                "iteration": i,
                **{f"w_{name}": weights[j] for j, name in enumerate(PRIMARY_FEATURES)},
                "auc": roc_auc_score(y, score),
                "average_precision": average_precision_score(y, score),
            }
        )
    layer_df = pd.DataFrame(layer_rows)
    return arch_df, layer_df


def summarize_weight_sensitivity(arch_df: pd.DataFrame, layer_df: pd.DataFrame, df: pd.DataFrame) -> pd.DataFrame:
    rec_auc = roc_auc_score(df["patient_present_exact"], df["tumor_recurrence"].fillna(0))
    rows = []
    for name, work in [("architecture_component_weights", arch_df), ("five_layer_random_weights", layer_df)]:
        rows.append(
            {
                "analysis": name,
                "n_iterations": len(work),
                "auc_median": work["auc"].median(),
                "auc_ci_2_5": work["auc"].quantile(0.025),
                "auc_ci_97_5": work["auc"].quantile(0.975),
                "ap_median": work["average_precision"].median(),
                "fraction_auc_above_recurrence_only": float((work["auc"] > rec_auc).mean()),
                "recurrence_only_auc_reference": rec_auc,
            }
        )
    return pd.DataFrame(rows)


def evidence_grading_tables() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    prism = pd.read_csv(TABLES / "prism_matched_target_support.tsv", sep="\t")
    prism["evidence_grade"] = np.select(
        [
            prism["n_positive_models"] >= 3,
            prism["n_positive_models"] == 2,
            prism["n_positive_models"] == 1,
        ],
        ["group-level exploratory", "underpowered group-level", "single-model case observation"],
        default="not assessable",
    )
    prism["statistical_claim_allowed"] = prism["n_positive_models"] >= 3
    prism["recommended_manuscript_language"] = np.where(
        prism["statistical_claim_allowed"],
        "directional pharmacogenomic support; not clinical response evidence",
        "case-level virtual support only; do not claim statistical sensitivity",
    )

    surv = pd.read_csv(TABLES / "tcga_survival_summary.tsv", sep="\t")
    surv["allowed_inference"] = np.where(
        surv["logrank_p"] < 0.05,
        "survival association detected",
        "no statistically significant survival association detected; not evidence of equivalence",
    )
    surv["recommended_manuscript_language"] = "use as a negative-control/context analysis, not as prognostic evidence"

    fam_rules = pd.DataFrame(
        [
            {
                "FAM_class": "Dimerization-driven kinase fusion",
                "operational_rule": "3' target is kinase/RTK class; kinase domain retained; in-frame; 5' donor has dimerization/coiled-coil-compatible evidence",
                "minimum_required_columns": "gene3 kinase class; domain_kinase_retained=1; inframe=1; domain_dimerization_5p=1 or curated donor evidence",
                "statistical_note": "small class size should be interpreted mechanistically, not as a powered enrichment stratum",
            },
            {
                "FAM_class": "Promoter/kinase-activating fusion",
                "operational_rule": "3' target is kinase/RTK class and retained; 5' donor provides promoter/high-expression context; dimerization evidence may be absent",
                "minimum_required_columns": "gene3 kinase class; retained domain evidence; donor expression or curated lung epithelial promoter evidence",
                "statistical_note": "requires expression/context support; not assigned from recurrence alone",
            },
            {
                "FAM_class": "Ligand-retaining secreted fusion",
                "operational_rule": "3' target belongs to ligand/secreted signaling class and retains ligand-like or secreted signaling domain",
                "minimum_required_columns": "gene3 ligand class; retained ligand domain or curated ligand evidence",
                "statistical_note": "mechanistic class; evaluate with expression-program or pathway context",
            },
            {
                "FAM_class": "Domain-truncation/in-frame non-kinase fusion",
                "operational_rule": "in-frame fusion preserving a non-kinase functional domain without canonical kinase/dimerization architecture",
                "minimum_required_columns": "inframe=1; non-kinase retained functional-domain evidence",
                "statistical_note": "largest powered structure-supported class in this analysis",
            },
            {
                "FAM_class": "Likely passenger/read-through fusion",
                "operational_rule": "lacks retained driver-like architecture, is out-of-frame, local/read-through-like, or dominated by artifact-prone expression/recurrence visibility",
                "minimum_required_columns": "A_structure=0 or read-through/artifact risk; no retained driver-like architecture",
                "statistical_note": "background/control class, not proof that every individual event is nonfunctional",
            },
        ]
    )

    af = pd.read_csv(TABLES / "alphafold_breakpoint_local_context.tsv", sep="\t")
    af["evidence_boundary"] = "monomer confidence and local context only; not full fusion-protein folding, dimerization, or complex stability"
    af["framework_role"] = np.where(
        af["fusion"].eq("PVT1--MYC"),
        "negative-control example: high domain confidence is not sufficient without 5' architecture",
        "supportive structural plausibility layer when aligned with FAM and retained-domain evidence",
    )

    validation_audit = pd.DataFrame(
        [
            {
                "issue": "discovery_vs_validation_source_overlap",
                "finding": "ranked candidate atlas is DEPMap_Lung_aggregate; exact-pair patient validation uses FusionGDB TCGA LUAD/LUSC records",
                "risk_level": "partial",
                "recommended_claim": "call this an open external patient layer, not a fully source-independent clinical cohort",
            },
            {
                "issue": "exact_pair_positive_count",
                "finding": "44 exact-pair overlaps among 2,444 candidates; 97.1% of external exact pairs are single-case events",
                "risk_level": "high for powered clinical claims",
                "recommended_claim": "use for stringent ranking validation and enrichment, not for clinical sensitivity estimation",
            },
            {
                "issue": "knowledge_feature_circularity",
                "finding": "knowledge support may encode known driver status; knowledge-free recurrence-free ABD model is therefore reported separately",
                "risk_level": "moderate",
                "recommended_claim": "primary principle should rely on architecture-only, architecture-gated, and knowledge-free sensitivity analyses",
            },
            {
                "issue": "head_to_head_benchmark",
                "finding": "external tools require runtime/input harmonization; execution audit is not a substitute for benchmark superiority",
                "risk_level": "moderate",
                "recommended_claim": "avoid claiming superiority over all existing tools",
            },
        ]
    )
    return prism, surv, fam_rules, af, validation_audit


def copy_to_supp(name: str, source: Path, table_number: int, title: str) -> None:
    df = pd.read_csv(source, sep="\t")
    out = SUPP / f"TableS{table_number}_{name}.csv"
    with out.open("w", encoding="utf-8", newline="") as fh:
        fh.write(f"Table S{table_number}. {title}\n")
        df.to_csv(fh, index=False)


def main() -> None:
    df = load_patient_layer()

    kg = knowledge_recurrence_free_models(df)
    kg.to_csv(TABLES / "reviewer_knowledge_recurrence_free_models.tsv", sep="\t", index=False)

    auc_delta = bootstrap_metric_differences(df)
    auc_delta.to_csv(TABLES / "reviewer_paired_auc_delta_bootstrap.tsv", sep="\t", index=False)

    enrich = top_enrichment_uncertainty(df, "score_architecture_gated")
    enrich.to_csv(TABLES / "reviewer_top5_enrichment_uncertainty.tsv", sep="\t", index=False)

    arch_w, layer_w = weight_sensitivity(df)
    arch_w.to_csv(TABLES / "reviewer_architecture_weight_sensitivity.tsv", sep="\t", index=False)
    layer_w.to_csv(TABLES / "reviewer_layer_weight_sensitivity.tsv", sep="\t", index=False)
    sens = summarize_weight_sensitivity(arch_w, layer_w, df)
    sens.to_csv(TABLES / "reviewer_weight_sensitivity_summary.tsv", sep="\t", index=False)

    prism, surv, fam_rules, af, validation_audit = evidence_grading_tables()
    prism.to_csv(TABLES / "reviewer_pharmacogenomic_evidence_grading.tsv", sep="\t", index=False)
    surv.to_csv(TABLES / "reviewer_survival_interpretation_audit.tsv", sep="\t", index=False)
    fam_rules.to_csv(TABLES / "reviewer_fam_operational_rules.tsv", sep="\t", index=False)
    af.to_csv(TABLES / "reviewer_alphafold_evidence_boundary.tsv", sep="\t", index=False)
    validation_audit.to_csv(TABLES / "reviewer_validation_independence_audit.tsv", sep="\t", index=False)

    # Export as later supplementary tables without disturbing the existing S1-S22 order.
    copy_to_supp("knowledge_recurrence_free_models", TABLES / "reviewer_knowledge_recurrence_free_models.tsv", 23, "Knowledge-free and recurrence-free exact-pair model sensitivity analysis")
    copy_to_supp("weight_sensitivity_summary", TABLES / "reviewer_weight_sensitivity_summary.tsv", 24, "Architecture and layer-weight sensitivity analysis")
    copy_to_supp("paired_auc_delta_bootstrap", TABLES / "reviewer_paired_auc_delta_bootstrap.tsv", 25, "Paired bootstrap AUC-difference analysis")
    copy_to_supp("top5_enrichment_uncertainty", TABLES / "reviewer_top5_enrichment_uncertainty.tsv", 26, "Top 5 percent enrichment uncertainty analysis")
    copy_to_supp("pharmacogenomic_evidence_grading", TABLES / "reviewer_pharmacogenomic_evidence_grading.tsv", 27, "Pharmacogenomic evidence grading")
    copy_to_supp("survival_interpretation_audit", TABLES / "reviewer_survival_interpretation_audit.tsv", 28, "Survival interpretation audit")
    copy_to_supp("fam_operational_rules", TABLES / "reviewer_fam_operational_rules.tsv", 29, "Operational FAM classification rules")
    copy_to_supp("alphafold_evidence_boundary", TABLES / "reviewer_alphafold_evidence_boundary.tsv", 30, "AlphaFold-informed evidence boundary analysis")
    copy_to_supp("validation_independence_audit", TABLES / "reviewer_validation_independence_audit.tsv", 31, "Validation-source independence audit")

    addendum = TABLES / "reviewer_hardening_addendum.md"
    addendum.write_text(
        "\n".join(
            [
                "# Reviewer hardening analysis",
                "",
                "This analysis addresses major reviewer-facing risks without relying on text-only reframing.",
                "",
                "## Main outputs",
                "",
                "- Knowledge-free and recurrence-free exact-pair model sensitivity analysis.",
                "- Architecture and five-layer weight sensitivity analyses.",
                "- Paired bootstrap AUC-difference analysis.",
                "- Top 5% enrichment uncertainty with bootstrap and Fisher exact testing.",
                "- Pharmacogenomic evidence grading to distinguish group-level from single-model observations.",
                "- Survival interpretation audit to avoid interpreting non-significance as equivalence.",
                "- Operational FAM rules for reproducibility.",
                "- AlphaFold evidence-boundary table clarifying monomer-confidence limitations.",
                "- Validation-source independence audit.",
                "",
                "## Interpretation guardrails",
                "",
                "The strongest defensible claim is that retained architecture provides the most robust open-data ranking signal under strict exact-pair validation. The manuscript should not claim definitive functional proof, treatment response prediction, broad prognostic value, or superiority over external methods that were not run head-to-head under harmonized inputs.",
            ]
        ),
        encoding="utf-8",
    )
    print("Reviewer hardening outputs written.")


if __name__ == "__main__":
    main()
