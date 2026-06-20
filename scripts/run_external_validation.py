#!/usr/bin/env python3
"""
Execute external independent cohort validation for CFOS-NSCLC.

Supports three real external cohorts:
  1. CPTAC LUAD (dbGaP phs000892) - ~110 NSCLC patients
  2. OncoSG (Singapore Oncology) - ~300 NSCLC patients
  3. GENIE BPC NSCLC (AACR) - ~2000 NSCLC patients

Also supports simulated cohort for pipeline testing.

Usage:
  # CPTAC (provide fusion call TSV)
  python scripts/run_external_validation.py \
    --cohort cptac \
    --fusions /path/to/cptac_fusions.tsv \
    --format chimeric

  # OncoSG (provide fusion call TSV)
  python scripts/run_external_validation.py \
    --cohort oncsg \
    --fusions /path/to/oncsg_fusions.tsv \
    --format standard

  # GENIE (provide fusion call TSV)
  python scripts/run_external_validation.py \
    --cohort genie \
    --fusions /path/to/genie_fusions.tsv \
    --format genie

  # Simulated test
  python scripts/run_external_validation.py --cohort simulated

Output:
  results/tables/external_validation_{cohort}_report.tsv
  results/tables/external_validation_{cohort}_summary.json
"""

import os
import sys
import json
import argparse
import warnings
from pathlib import Path

import pandas as pd
import numpy as np
from scipy import stats

warnings.filterwarnings("ignore")

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
CFOS_RANKINGS = "results/tables/cfos_ranked.tsv"
OUTPUT_DIR = "results/tables"
N_BOOTSTRAP = 1000
RANDOM_SEED = 42
TOP_K = [0.05, 0.10, 0.20]  # Top-k fractions to evaluate


def load_cfos_rankings(path: str) -> pd.DataFrame:
    """Load CFOS ranked fusions."""
    df = pd.read_csv(path, sep="\t")
    # Ensure fusion column exists
    if "fusion" not in df.columns:
        # Try to create from gene5/gene3
        if "gene5" in df.columns and "gene3" in df.columns:
            df["fusion"] = df["gene5"] + "--" + df["gene3"]
    return df


def harmonize_external_cohort(fusions_path: str, fmt: str) -> pd.DataFrame:
    """Harmonize external cohort fusion calls to CFOS gene-pair format."""
    df = pd.read_csv(fusions_path, sep="\t")

    if fmt == "chimeric":
        # CPTAC-style: columns like GeneA, GeneB, BreakpointA, BreakpointB
        gene5_col = next((c for c in df.columns if c.lower() in ("genea", "gene5", "left_gene")), None)
        gene3_col = next((c for c in df.columns if c.lower() in ("geneb", "gene3", "right_gene")), None)
    elif fmt == "genie":
        # GENIE-style: HGVSVariant column or separate gene columns
        gene5_col = next((c for c in df.columns if c.lower() in ("genea", "gene5", "left_gene", "fusion_partner")), None)
        gene3_col = next((c for c in df.columns if c.lower() in ("geneb", "gene3", "right_gene", "oncogene")), None)
    else:
        # Standard format: try common column names
        gene5_col = next((c for c in df.columns if c.lower() in ("gene5", "genea", "left_gene", "#gene1", "gene_5")), None)
        gene3_col = next((c for c in df.columns if c.lower() in ("gene3", "geneb", "right_gene", "gene2", "gene_3")), None)

    if gene5_col is None or gene3_col is None:
        print(f"ERROR: Cannot identify gene columns in {fusions_path}")
        print(f"Available columns: {list(df.columns)}")
        sys.exit(1)

    df["gene5"] = df[gene5_col].astype(str).str.upper().str.strip()
    df["gene3"] = df[gene3_col].astype(str).str.upper().str.strip()
    df["fusion"] = df["gene5"] + "--" + df["gene3"]

    # Remove artifacts
    artifact_prefixes = ("MT-", "RPL", "RPS", "IGK", "IGH", "IGL")
    df = df[~df["gene5"].startswith(artifact_prefixes)]
    df = df[~df["gene3"].startswith(artifact_prefixes)]

    return df


def generate_simulated_cohort(n_background: int = 200) -> pd.DataFrame:
    """Generate simulated external cohort for pipeline testing."""
    np.random.seed(RANDOM_SEED)

    # Known NSCLC driver fusions
    known_drivers = [
        ("EML4", "ALK"), ("KIF5B", "RET"), ("CCDC6", "RET"),
        ("CD74", "ROS1"), ("SLC34A2", "ROS1"), ("NCOA4", "RET"),
        ("TPM3", "NTRK1"), ("SDC4", "ROS1"), ("FGFR3", "TACC3"),
        ("ERG", "TMPRSS2"),  # cross-tissue positive control
    ]

    # Generate background fusions from random gene pairs
    common_genes = [
        "BRAF", "EGFR", "KRAS", "MET", "PIK3CA", "TP53", "RB1",
        "CDK4", "MDM2", "MYC", "CCND1", "FGFR1", "NOTCH1", "PTEN",
        "APC", "VHL", "SMAD4", "NF1", "NF2", "ATM",
    ]

    records = []
    for g5, g3 in known_drivers:
        records.append({"gene5": g5, "gene3": g3, "fusion": f"{g5}--{g3}",
                        "n_samples": np.random.randint(2, 15), "known_driver": 1})

    for _ in range(n_background):
        g5, g3 = np.random.choice(common_genes, 2, replace=False)
        records.append({"gene5": g5, "gene3": g3, "fusion": f"{g5}--{g3}",
                        "n_samples": 1, "known_driver": 0})

    return pd.DataFrame(records)


def compute_validation_metrics(
    cfos_df: pd.DataFrame,
    cohort_df: pd.DataFrame,
    cohort_name: str,
    top_k_fractions: list = TOP_K,
    n_bootstrap: int = N_BOOTSTRAP,
) -> dict:
    """Compute validation metrics for an external cohort against CFOS rankings."""
    # Create binary label: 1 if fusion appears in external cohort
    cfos_df = cfos_df.copy()
    cohort_fusions = set(cohort_df["fusion"].values)
    cfos_df["external_positive"] = cfos_df["fusion"].isin(cohort_fusions).astype(int)

    n_positive = cfos_df["external_positive"].sum()
    n_total = len(cfos_df)
    prevalence = n_positive / n_total

    if n_positive == 0:
        return {
            "cohort": cohort_name,
            "n_total": n_total,
            "n_positive": 0,
            "prevalence": 0.0,
            "auc": None,
            "auc_ci_low": None,
            "auc_ci_high": None,
            "ap": None,
            "top_k_metrics": {},
            "fisher_pvalue": None,
            "error": "No overlapping fusions between CFOS rankings and external cohort",
        }

    # Get CFOS score column
    score_col = "cfos_final"
    if score_col not in cfos_df.columns:
        score_col = next((c for c in cfos_df.columns if c.startswith("cfos")), None)
    if score_col is None:
        return {"cohort": cohort_name, "error": "No CFOS score column found"}

    scores = cfos_df[score_col].values
    labels = cfos_df["external_positive"].values

    # AUC with bootstrap CI
    from sklearn.metrics import roc_auc_score, average_precision_score
    auc = roc_auc_score(labels, scores)

    # Bootstrap CI for AUC
    rng = np.random.default_rng(RANDOM_SEED)
    boot_aucs = []
    for _ in range(n_bootstrap):
        idx = rng.choice(n_total, n_total, replace=True)
        if labels[idx].sum() > 0 and labels[idx].sum() < n_total:
            boot_aucs.append(roc_auc_score(labels[idx], scores[idx]))
    boot_aucs = np.array(boot_aucs)
    auc_ci_low = np.percentile(boot_aucs, 2.5)
    auc_ci_high = np.percentile(boot_aucs, 97.5)

    # Average Precision
    ap = average_precision_score(labels, scores)

    # Top-k enrichment
    top_k_metrics = {}
    for frac in top_k_fractions:
        threshold = np.percentile(scores, 100 * (1 - frac))
        top_mask = scores >= threshold
        n_top = top_mask.sum()
        n_positive_top = labels[top_mask].sum()

        # Expected positives under random
        expected = n_positive * frac

        # Fisher's exact test
        contingency = pd.crosstab(
            top_mask.astype(int),
            labels,
        )
        if contingency.shape == (2, 2):
            _, fisher_p = stats.fisher_exact(contingency)
        else:
            fisher_p = None

        enrichment = (n_positive_top / max(n_top, 1)) / max(prevalence, 1e-10)

        top_k_metrics[f"top_{int(frac*100)}pct"] = {
            "threshold": round(threshold, 4),
            "n_top": int(n_top),
            "n_positive_top": int(n_positive_top),
            "expected_random": round(expected, 1),
            "enrichment_fold": round(enrichment, 2),
            "fisher_pvalue": round(fisher_p, 6) if fisher_p else None,
        }

    return {
        "cohort": cohort_name,
        "n_total": n_total,
        "n_positive": int(n_positive),
        "prevalence": round(prevalence, 4),
        "auc": round(auc, 4),
        "auc_ci_low": round(auc_ci_low, 4),
        "auc_ci_high": round(auc_ci_high, 4),
        "ap": round(ap, 4),
        "top_k_metrics": top_k_metrics,
    }


def main():
    parser = argparse.ArgumentParser(description="External cohort validation for CFOS-NSCLC")
    parser.add_argument("--cohort", required=True,
                        choices=["cptac", "oncsg", "genie", "simulated"],
                        help="External cohort name")
    parser.add_argument("--fusions", default=None,
                        help="Path to external cohort fusion calls TSV")
    parser.add_argument("--format", default="standard",
                        choices=["standard", "chimeric", "genie"],
                        help="Format of external fusion file")
    parser.add_argument("--cfos-rankings", default=CFOS_RANKINGS)
    parser.add_argument("--output-dir", default=OUTPUT_DIR)
    parser.add_argument("--n-bootstrap", type=int, default=N_BOOTSTRAP)
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    # Load CFOS rankings
    print(f"Loading CFOS rankings from {args.cfos_rankings}...")
    cfos_df = load_cfos_rankings(args.cfos_rankings)
    print(f"  {len(cfos_df)} ranked fusions")

    # Load or generate external cohort
    if args.cohort == "simulated":
        print("Generating simulated external cohort...")
        cohort_df = generate_simulated_cohort()
        cohort_name = "Simulated_NSCLC"
    else:
        if args.fusions is None:
            print(f"ERROR: --fusions is required for {args.cohort} cohort")
            print(f"Provide the path to the {args.cohort.upper()} fusion calls TSV file.")
            sys.exit(1)

        if not os.path.exists(args.fusions):
            print(f"ERROR: Fusion file not found: {args.fusions}")
            sys.exit(1)

        print(f"Loading {args.cohort.upper()} cohort from {args.fusions}...")
        cohort_df = harmonize_external_cohort(args.fusions, args.format)
        cohort_name = args.cohort.upper()

    print(f"  {len(cohort_df)} fusions in {cohort_name}")

    # Compute validation metrics
    print(f"\nComputing validation metrics...")
    metrics = compute_validation_metrics(
        cfos_df, cohort_df, cohort_name,
        n_bootstrap=args.n_bootstrap,
    )

    # Print results
    print(f"\n{'='*60}")
    print(f"External Validation Report: {cohort_name}")
    print(f"{'='*60}")
    print(f"Total CFOS fusions:    {metrics['n_total']}")
    print(f"Overlapping fusions:   {metrics['n_positive']}")
    print(f"Prevalence:            {metrics['prevalence']:.2%}")
    if metrics.get("auc") is not None:
        print(f"AUC:                  {metrics['auc']:.4f} "
              f"[{metrics['auc_ci_low']:.4f}–{metrics['auc_ci_high']:.4f}]")
        print(f"Average Precision:     {metrics['ap']:.4f}")

    for tk, tm in metrics.get("top_k_metrics", {}).items():
        sig = "***" if (tm.get("fisher_pvalue") and tm["fisher_pvalue"] < 0.001) else \
              "**" if (tm.get("fisher_pvalue") and tm["fisher_pvalue"] < 0.01) else \
              "*" if (tm.get("fisher_pvalue") and tm["fisher_pvalue"] < 0.05) else "n.s."
        print(f"  {tk}: enrichment={tm['enrichment_fold']:.1f}x "
              f"({tm['n_positive_top']}/{tm['n_top']} positive) "
              f"p={tm.get('fisher_pvalue', 'N/A')} {sig}")

    if metrics.get("error"):
        print(f"\nWARNING: {metrics['error']}")

    # Save results
    report_path = os.path.join(args.output_dir, f"external_validation_{args.cohort}_report.tsv")
    summary_path = os.path.join(args.output_dir, f"external_validation_{args.cohort}_summary.json")

    # Save detailed report
    report_rows = []
    report_rows.append({"metric": "cohort", "value": cohort_name})
    report_rows.append({"metric": "n_total_cfos", "value": metrics["n_total"]})
    report_rows.append({"metric": "n_positive", "value": metrics["n_positive"]})
    report_rows.append({"metric": "prevalence", "value": metrics["prevalence"]})
    if metrics.get("auc") is not None:
        report_rows.append({"metric": "auc", "value": metrics["auc"]})
        report_rows.append({"metric": "auc_ci_low", "value": metrics["auc_ci_low"]})
        report_rows.append({"metric": "auc_ci_high", "value": metrics["auc_ci_high"]})
        report_rows.append({"metric": "average_precision", "value": metrics["ap"]})
    for tk, tm in metrics.get("top_k_metrics", {}).items():
        for k, v in tm.items():
            report_rows.append({"metric": f"{tk}_{k}", "value": v})

    pd.DataFrame(report_rows).to_csv(report_path, sep="\t", index=False)
    print(f"\nReport saved to: {report_path}")

    with open(summary_path, "w") as f:
        json.dump(metrics, f, indent=2)
    print(f"Summary saved to: {summary_path}")


if __name__ == "__main__":
    main()
