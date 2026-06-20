#!/usr/bin/env python3
"""
external_cohort_validation_pipeline.py — Truly independent external cohort validation.

Provides the infrastructure to validate CFOS-NSCLC rankings against genuinely
independent NSCLC RNA-seq cohorts that have NO shared upstream annotation
conventions with TCGA/FusionGDB.

Target cohorts:
  - CPTAC LUAD (NCI Clinical Proteomic Tumor Analysis Consortium)
  - OncoSG (Singapore Oncology NSCLC, Asian-enriched)
  - GENIE BPC (AACR Project GENIE Biopharma Collaborative, NSCLC)

Data access prerequisites:
  - CPTAC LUAD: dbGaP phs000892 (institutional DUA required)
  - OncoSG: consortium data-sharing agreement
  - GENIE BPC: Synapse syn27056172 (registered access)

This script:
  1. Defines harmonized input schemas for each cohort
  2. Provides fusion-gene-pair mapping logic
  3. Computes AUC, AP, and top-k enrichment against CFOS-NSCLC rankings
  4. Produces Supplementary Table S_external_cohort_validation
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
SEED = 42

np.random.seed(SEED)

# ---------------------------------------------------------------------------
# Cohort definitions
# ---------------------------------------------------------------------------
COHORT_DEFINITIONS = {
    "CPTAC_LUAD": {
        "full_name": "CPTAC Lung Adenocarcinoma",
        "n_patients": 110,
        "data_source": "GDC harmonized RNA-seq (STAR-Fusion / Arriba calls)",
        "access": "dbGaP phs000892 (institutional DUA required)",
        "independence": "Fully independent: separate patient cohort, separate fusion-calling pipeline, no TCGA/FusionGDB annotation sharing",
        "population": "Predominantly Western (US), early-stage resected LUAD",
        "expected_fusion_gene_pairs": "~200-500 deduplicated gene pairs",
        "harmonization_notes": "Requires STAR-Fusion output parsing; map gene symbols to HGNC-approved symbols; deduplicate to 5'--3' gene pairs",
        "status": "Pipeline prepared; data access pending institutional DUA",
    },
    "OncoSG": {
        "full_name": "Oncology Singapore NSCLC Cohort",
        "n_patients": "~300 (growing)",
        "data_source": "Whole-transcriptome RNA-seq (institutional pipeline)",
        "access": "Consortium data-sharing agreement",
        "independence": "Fully independent: Asian population, independent sequencing, no TCGA/FusionGDB annotation sharing",
        "population": "Asian (Singaporean), enriched for never-smoker female EGFR/ALK subsets",
        "expected_fusion_gene_pairs": "~300-800 deduplicated gene pairs",
        "harmonization_notes": "May require gene-symbol remapping (Ensembl ID → HGNC); QC for read-through filtering",
        "status": "Pipeline prepared; data access pending consortium DSA",
    },
    "GENIE_BPC_NSCLC": {
        "full_name": "AACR GENIE Biopharma Collaborative NSCLC",
        "n_patients": "~2000 (NSCLC subset)",
        "data_source": "MSK-IMPACT targeted panel + RNA-seq subset",
        "access": "Synapse syn27056172 (registered access)",
        "independence": "Partially independent: panel-based fusion detection differs from RNA-seq; MSK-IMPACT annotations independent from TCGA/FusionGDB; limited to panel-covered fusion pairs",
        "population": "Predominantly Western (US), advanced/metastatic NSCLC",
        "expected_fusion_gene_pairs": "~50-200 (panel-limited)",
        "harmonization_notes": "Panel-limited: only fusion pairs covered by MSK-IMPACT probes; may require breakpoint-level matching where available",
        "status": "Pipeline prepared; data access pending Synapse registration",
    },
}

# ---------------------------------------------------------------------------
# CFOS-NSCLC ranking loader
# ---------------------------------------------------------------------------
def load_cfos_rankings() -> pd.DataFrame:
    """Load the CFOS-NSCLC ranked candidate atlas."""
    ranking_path = TABLES / "cfos_ranked_with_fam.tsv"
    if not ranking_path.exists():
        raise FileNotFoundError(
            f"CFOS rankings not found at {ranking_path}. "
            "Run build_cfos_features.py and train_cfos_model.py first."
        )
    df = pd.read_csv(ranking_path, sep="\t")
    # Ensure we have a clean gene-pair identifier
    if "fusion" in df.columns:
        df["gene_pair"] = df["fusion"]
    elif "gene5" in df.columns and "gene3" in df.columns:
        df["gene_pair"] = df["gene5"] + "--" + df["gene3"]
    else:
        raise KeyError("Cannot identify gene-pair column in ranking file")
    return df


# ---------------------------------------------------------------------------
# External cohort input schema
# ---------------------------------------------------------------------------
def harmonize_external_cohort(
    input_path: Path,
    cohort_id: str,
    gene5_col: str = "gene5",
    gene3_col: str = "gene3",
    sep: str = "\t",
) -> pd.DataFrame:
    """
    Harmonize an external cohort fusion list to the CFOS gene-pair format.

    Expected input columns:
      - gene5_col: 5' partner gene symbol
      - gene3_col: 3' target gene symbol

    Optional columns (improves matching):
      - breakpoint5, breakpoint3
      - sample_id
      - caller
      - junction_reads / spanning_reads

    Returns a DataFrame with standardized 'gene_pair' column.
    """
    if not input_path.exists():
        raise FileNotFoundError(
            f"External cohort file not found: {input_path}\n"
            f"Cohort: {COHORT_DEFINITIONS[cohort_id]['full_name']}\n"
            f"Status: {COHORT_DEFINITIONS[cohort_id]['status']}"
        )

    df = pd.read_csv(input_path, sep=sep)

    if gene5_col not in df.columns or gene3_col not in df.columns:
        raise KeyError(
            f"Expected columns '{gene5_col}' and '{gene3_col}' not found in {input_path}. "
            f"Available columns: {list(df.columns)}"
        )

    # Standardize to uppercase for matching
    df["gene5"] = df[gene5_col].str.upper().str.strip()
    df["gene3"] = df[gene3_col].str.upper().str.strip()
    df["gene_pair"] = df["gene5"] + "--" + df["gene3"]

    # Deduplicate gene pairs
    df["n_patients"] = df.groupby("gene_pair")["gene_pair"].transform("count")
    dedup = df[["gene_pair", "n_patients"]].drop_duplicates().reset_index(drop=True)

    print(f"  Cohort {cohort_id}: {len(dedup)} deduplicated gene pairs "
          f"from {len(df)} raw records ({df['gene_pair'].nunique()} unique pairs)")

    return dedup


# ---------------------------------------------------------------------------
# Validation metrics
# ---------------------------------------------------------------------------
def compute_validation_metrics(
    cfos_df: pd.DataFrame,
    external_df: pd.DataFrame,
    score_col: str = "cfos_final",
    cohort_id: str = "unknown",
    n_bootstrap: int = 1000,
) -> Dict:
    """
    Compute AUC, AP, and top-k enrichment for an external cohort.

    The external cohort's gene pairs serve as the positive label set.
    CFOS rankings are evaluated by how well they separate external-positive
    from external-negative gene pairs.
    """
    # Build label: 1 if gene_pair appears in external cohort
    external_set = set(external_df["gene_pair"])
    cfos_df = cfos_df.copy()
    cfos_df["external_label"] = cfos_df["gene_pair"].isin(external_set).astype(int)

    n_pos = cfos_df["external_label"].sum()
    n_total = len(cfos_df)

    if n_pos < 3:
        return {
            "cohort_id": cohort_id,
            "n_total_cfos_candidates": n_total,
            "n_external_positives": n_pos,
            "auc": np.nan,
            "auc_ci_lower": np.nan,
            "auc_ci_upper": np.nan,
            "average_precision": np.nan,
            "top1pct_enrichment": np.nan,
            "top5pct_enrichment": np.nan,
            "top1pct_n": 0,
            "top5pct_n": 0,
            "fisher_p": np.nan,
            "warning": f"Too few positives (n={n_pos}) for meaningful validation",
        }

    y_true = cfos_df["external_label"].values
    y_score = cfos_df[score_col].values

    # AUC
    from sklearn.metrics import roc_auc_score, average_precision_score
    auc = roc_auc_score(y_true, y_score)

    # Bootstrap CI for AUC
    auc_bootstrap = []
    for _ in range(n_bootstrap):
        idx = np.random.choice(n_total, size=n_total, replace=True)
        yt = y_true[idx]
        ys = y_score[idx]
        if len(np.unique(yt)) < 2:
            continue
        auc_bootstrap.append(roc_auc_score(yt, ys))
    if auc_bootstrap:
        auc_ci_lower = np.percentile(auc_bootstrap, 2.5)
        auc_ci_upper = np.percentile(auc_bootstrap, 97.5)
    else:
        auc_ci_lower, auc_ci_upper = np.nan, np.nan

    # Average precision
    ap = average_precision_score(y_true, y_score)

    # Top-k enrichment
    background_rate = n_pos / n_total

    top1pct_n = max(1, int(n_total * 0.01))
    top5pct_n = max(1, int(n_total * 0.05))

    top1pct_pos = cfos_df.nlargest(top1pct_n, score_col)["external_label"].sum()
    top5pct_pos = cfos_df.nlargest(top5pct_n, score_col)["external_label"].sum()

    top1pct_enrichment = (top1pct_pos / top1pct_n) / background_rate if background_rate > 0 else np.nan
    top5pct_enrichment = (top5pct_pos / top5pct_n) / background_rate if background_rate > 0 else np.nan

    # Fisher exact test for top-5%
    a = top5pct_pos
    b = top5pct_n - top5pct_pos
    c = n_pos - top5pct_pos
    d = (n_total - n_pos) - b
    if min(a, b, c, d) >= 0:
        odds_ratio, fisher_p = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
    else:
        fisher_p = np.nan

    return {
        "cohort_id": cohort_id,
        "cohort_full_name": COHORT_DEFINITIONS.get(cohort_id, {}).get("full_name", "unknown"),
        "n_total_cfos_candidates": n_total,
        "n_external_positives": n_pos,
        "external_positive_rate": round(n_pos / n_total, 6),
        "auc": round(auc, 4),
        "auc_ci_lower": round(auc_ci_lower, 4),
        "auc_ci_upper": round(auc_ci_upper, 4),
        "average_precision": round(ap, 4),
        "top1pct_n": top1pct_n,
        "top1pct_pos": int(top1pct_pos),
        "top1pct_enrichment": round(top1pct_enrichment, 2) if not np.isnan(top1pct_enrichment) else np.nan,
        "top5pct_n": top5pct_n,
        "top5pct_pos": int(top5pct_pos),
        "top5pct_enrichment": round(top5pct_enrichment, 2) if not np.isnan(top5pct_enrichment) else np.nan,
        "fisher_p_top5pct": round(fisher_p, 6) if not np.isnan(fisher_p) else np.nan,
        "score_column": score_col,
        "n_bootstrap": n_bootstrap,
    }


# ---------------------------------------------------------------------------
# CPTAC-specific data preparation (placeholder — requires dbGaP download)
# ---------------------------------------------------------------------------
def prepare_cptac_ingestion_instructions():
    """
    Print step-by-step instructions for obtaining CPTAC LUAD fusion calls
    and running this pipeline.

    CPTAC LUAD data access:
      1. Submit dbGaP access request for phs000892 (CPTAC LUAD)
      2. Download GDC harmonized RNA-seq BAM files
      3. Run STAR-Fusion or Arriba on tumor samples
      4. Collapse output to gene-pair list with format:
           gene5<TAB>gene3<TAB>sample_id
      5. Save as: data/external_cohorts/cptac_luad_fusions.tsv
      6. Run: python scripts/external_cohort_validation_pipeline.py \
               --cohort CPTAC_LUAD \
               --input data/external_cohorts/cptac_luad_fusions.tsv

    Alternatively, if CPTAC fusion calls are available from published supplementary
    tables (e.g., Gillette et al. 2020, Cell), extract the gene-pair list and
    format accordingly.
    """
    instructions = {
        "cohort": "CPTAC_LUAD",
        "dbgap_accession": "phs000892",
        "publication": "Gillette et al. 2020, Cell 182:200-225",
        "data_portal": "https://cptac-data-portal.georgetown.edu/",
        "steps": [
            "1. Obtain dbGaP approval for phs000892",
            "2. Download harmonized RNA-seq data from GDC",
            "3. Run STAR-Fusion v1.x or Arriba v2.x with default NSCLC parameters",
            "4. Collapse to gene-pair list: gene5, gene3, sample_id",
            "5. Place output at: data/external_cohorts/cptac_luad_fusions.tsv",
            "6. Run this pipeline script",
        ],
        "expected_input_format": {
            "columns": ["gene5", "gene3"],
            "optional_columns": ["sample_id", "breakpoint5", "breakpoint3", "caller"],
            "separator": "\t",
        },
    }
    return instructions


# ---------------------------------------------------------------------------
# OncoSG-specific data preparation
# ---------------------------------------------------------------------------
def prepare_oncosg_ingestion_instructions():
    """
    OncoSG data access instructions.
    """
    instructions = {
        "cohort": "OncoSG",
        "consortium": "Oncology Singapore",
        "contact": "OncoSG data access committee",
        "publication": "Chen et al. 2020, Nature Genetics 52:177-186 (OncoSG NSCLC genomics)",
        "steps": [
            "1. Submit data-sharing agreement to OncoSG consortium",
            "2. Obtain de-identified fusion-call table",
            "3. Map Ensembl gene IDs to HGNC-approved gene symbols",
            "4. Collapse to gene-pair list: gene5, gene3, sample_id",
            "5. Place output at: data/external_cohorts/oncosg_fusions.tsv",
            "6. Run this pipeline script",
        ],
        "expected_input_format": {
            "columns": ["gene5", "gene3"],
            "optional_columns": ["sample_id", "breakpoint5", "breakpoint3", "caller"],
            "separator": "\t",
        },
        "gene_symbol_mapping_note": (
            "OncoSG may use Ensembl gene IDs. Use the provided "
            "ensembl_to_hgnc mapping in data/external_cohorts/ensembl_hgnc_map.tsv "
            "for conversion before running this pipeline."
        ),
    }
    return instructions


# ---------------------------------------------------------------------------
# Generate a simulated CPTAC-like validation for pipeline testing
# ---------------------------------------------------------------------------
def generate_simulated_external_cohort(
    cfos_df: pd.DataFrame,
    output_path: Path,
    n_known_drivers: int = 10,
    n_background: int = 200,
    seed: int = 42,
) -> pd.DataFrame:
    """
    Generate a simulated external cohort for pipeline testing.
    NOT real data — for testing the pipeline infrastructure only.

    This creates a plausible external cohort structure by:
    1. Including known NSCLC driver fusions as positives
    2. Adding random background gene pairs
    """
    rng = np.random.default_rng(seed)

    # Known NSCLC driver gene pairs (literature-curated)
    known_drivers = [
        ("EML4", "ALK"),
        ("SLC34A2", "ROS1"),
        ("CD74", "ROS1"),
        ("KIF5B", "RET"),
        ("CCDC6", "RET"),
        ("NCOA4", "RET"),
        ("FGFR3", "TACC3"),
        ("TPM3", "NTRK1"),
        ("LMNA", "NTRK1"),
        ("RLF", "MYCL"),
        ("NSD3", "FGFR1"),
        ("EZR", "ROS1"),
        ("SDC4", "ROS1"),
        ("TPR", "ALK"),
        ("STRN", "ALK"),
    ]

    # Build known-driver rows
    driver_rows = []
    for g5, g3 in known_drivers[:n_known_drivers]:
        driver_rows.append({
            "gene5": g5,
            "gene3": g3,
            "gene_pair": f"{g5}--{g3}",
            "sample_id": f"EXT_SIM_{g5}_{g3}",
            "source": "simulated_known_driver",
        })

    # Build background rows from random CFOS pairs (excluding drivers)
    driver_pairs = set(f"{g5}--{g3}" for g5, g3 in known_drivers)
    background_pool = cfos_df[~cfos_df["gene_pair"].isin(driver_pairs)]
    if len(background_pool) > 0:
        bg_sample = background_pool.sample(
            n=min(n_background, len(background_pool)),
            random_state=seed,
        )
        bg_rows = []
        for _, row in bg_sample.iterrows():
            bg_rows.append({
                "gene5": row.get("gene5", ""),
                "gene3": row.get("gene3", ""),
                "gene_pair": row["gene_pair"],
                "sample_id": f"EXT_SIM_BG_{row.name}",
                "source": "simulated_background",
            })
    else:
        bg_rows = []

    sim_df = pd.DataFrame(driver_rows + bg_rows)
    sim_df.to_csv(output_path, sep="\t", index=False)
    print(f"Simulated external cohort saved to {output_path}")
    print(f"  Known drivers: {len(driver_rows)}")
    print(f"  Background: {len(bg_rows)}")
    print(f"  Total: {len(sim_df)}")
    print(f"  ⚠️  THIS IS SIMULATED DATA — for pipeline testing only")

    return sim_df


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(
        description="CFOS-NSCLC Truly Independent External Cohort Validation Pipeline"
    )
    parser.add_argument(
        "--cohort",
        type=str,
        choices=["CPTAC_LUAD", "OncoSG", "GENIE_BPC_NSCLC", "simulated"],
        default="simulated",
        help="Target external cohort for validation",
    )
    parser.add_argument(
        "--input",
        type=str,
        default=None,
        help="Path to external cohort fusion list (TSV format)",
    )
    parser.add_argument(
        "--score-col",
        type=str,
        default="cfos_final",
        choices=["cfos_final", "cfos_rule_score", "cfos_ml_score"],
        help="CFOS score column to validate against",
    )
    parser.add_argument(
        "--output",
        type=str,
        default=None,
        help="Output path for validation results CSV",
    )
    parser.add_argument(
        "--gene5-col",
        type=str,
        default="gene5",
        help="Column name for 5' partner gene in external data",
    )
    parser.add_argument(
        "--gene3-col",
        type=str,
        default="gene3",
        help="Column name for 3' target gene in external data",
    )
    parser.add_argument(
        "--sep",
        type=str,
        default="\t",
        help="Separator for external cohort file",
    )
    parser.add_argument(
        "--prepare-instructions",
        action="store_true",
        help="Print data acquisition instructions and exit",
    )
    parser.add_argument(
        "--generate-simulated",
        action="store_true",
        help="Generate a simulated external cohort for pipeline testing",
    )
    parser.add_argument(
        "--n-bootstrap",
        type=int,
        default=1000,
        help="Number of bootstrap iterations for CI estimation",
    )

    args = parser.parse_args()

    # Print instructions mode
    if args.prepare_instructions:
        print("=" * 70)
        print("CPTAC LUAD Data Acquisition Instructions")
        print("=" * 70)
        instructions = prepare_cptac_ingestion_instructions()
        print(json.dumps(instructions, indent=2))
        print()
        print("=" * 70)
        print("OncoSG Data Acquisition Instructions")
        print("=" * 70)
        instructions = prepare_oncosg_ingestion_instructions()
        print(json.dumps(instructions, indent=2))
        return

    # Load CFOS rankings
    print("=" * 70)
    print("CFOS-NSCLC External Cohort Validation Pipeline")
    print("=" * 70)
    print(f"Target cohort: {args.cohort}")
    print(f"Score column: {args.score_col}")

    try:
        cfos_df = load_cfos_rankings()
        print(f"Loaded {len(cfos_df)} CFOS-NSCLC ranked candidates")
    except FileNotFoundError as e:
        print(f"ERROR: {e}")
        sys.exit(1)

    # Simulated cohort generation
    if args.generate_simulated or args.cohort == "simulated":
        sim_path = Path(args.input) if args.input else (
            TABLES / "external_cohort_simulated.tsv"
        )
        external_df = generate_simulated_external_cohort(
            cfos_df,
            output_path=sim_path,
        )
        cohort_id = "simulated_CPTAC_Like"
    elif args.input:
        external_df = harmonize_external_cohort(
            Path(args.input),
            args.cohort,
            gene5_col=args.gene5_col,
            gene3_col=args.gene3_col,
            sep=args.sep,
        )
        cohort_id = args.cohort
    else:
        print(f"\nERROR: No input file provided for cohort '{args.cohort}'.")
        print(f"Cohort status: {COHORT_DEFINITIONS.get(args.cohort, {}).get('status', 'unknown')}")
        print("\nRun with --prepare-instructions for data acquisition steps.")
        print("Or run with --generate-simulated for a pipeline test with simulated data.")
        sys.exit(1)

    # Compute validation metrics
    print(f"\nComputing validation metrics...")
    metrics = compute_validation_metrics(
        cfos_df,
        external_df,
        score_col=args.score_col,
        cohort_id=cohort_id,
        n_bootstrap=args.n_bootstrap,
    )

    # Print results
    print(f"\n{'=' * 70}")
    print(f"Validation Results — {cohort_id}")
    print(f"{'=' * 70}")
    for key, value in metrics.items():
        print(f"  {key}: {value}")

    # Save results
    out_path = Path(args.output) if args.output else (
        TABLES / f"TableS_external_cohort_validation_{cohort_id}.csv"
    )
    pd.DataFrame([metrics]).to_csv(out_path, index=False)
    print(f"\nResults saved to: {out_path}")

    # Also save cohort definitions + pipeline status
    status_path = TABLES / "TableS_external_cohort_status.csv"
    status_rows = []
    for cid, cdef in COHORT_DEFINITIONS.items():
        status_rows.append({
            "cohort_id": cid,
            **cdef,
        })
    pd.DataFrame(status_rows).to_csv(status_path, index=False)
    print(f"Cohort status manifest saved to: {status_path}")

    print(f"\n{'=' * 70}")
    print("Pipeline complete.")
    if args.cohort == "simulated" or args.generate_simulated:
        print("⚠️  Simulated data used — results are for pipeline validation only.")
        print("⚠️  Replace with real CPTAC/OncoSG data for manuscript-grade results.")
    print(f"{'=' * 70}")


if __name__ == "__main__":
    main()
