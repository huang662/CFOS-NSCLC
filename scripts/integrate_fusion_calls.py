#!/usr/bin/env python3
"""
Integrate GSE40419 fusion calling results (STAR-Fusion + Arriba) into the CFOS-NSCLC atlas.

Reads per-sample fusion calls from results/interim/fusion_calls/,
harmonizes to GENE_A--GENE_B format, computes multi-caller consensus,
and merges with the existing DepMap-based atlas.

Output: results/tables/gse40419_fusion_calls_harmonized.tsv
"""

import os
import sys
import json
import argparse
import re
from pathlib import Path
from collections import defaultdict

import pandas as pd
import numpy as np

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
FUSION_CALLS_DIR = "results/interim/fusion_calls"
EXISTING_ATLAS = "results/tables/nsclc_open_fusion_atlas.tsv"
OUTPUT_HARMONIZED = "results/tables/gse40419_fusion_calls_harmonized.tsv"
OUTPUT_MERGED_ATLAS = "results/tables/nsclc_open_fusion_atlas_merged.tsv"
OUTPUT_SUMMARY = "results/tables/gse40419_fusion_summary.json"

# Known kinase genes for domain annotation
KNOWN_KINASES = {
    "ALK", "RET", "ROS1", "NTRK1", "NTRK2", "NTRK3", "MET",
    "FGFR1", "FGFR2", "FGFR3", "BRAF", "MAP2K1", "EGFR",
    "ERBB2", "ERBB4", "PDGFRA", "PDGFRB", "KIT", "FLT3",
    "JAK2", "ABL1", "BCR", "RAF1", "ARAF",
}

# Known dimerization partners
KNOWN_DIMERIZATION = {
    "EML4", "KIF5B", "CCDC6", "CD74", "SLC34A2", "TRIM24",
    "TPM3", "TPM4", "SDC4", "NCOA4", "STRN", "BCL11A",
    "CLTC", "GOPC", "AHNAK2", "DCBLD1", "RANBP2",
}


def strip_gene_symbol(gene: str) -> str:
    """Clean gene symbol by removing annotations."""
    gene = gene.strip()
    # Remove parenthetical annotations like ALK(ENST00000...)
    gene = re.sub(r"\(.*?\)", "", gene)
    # Remove trailing symbols
    gene = gene.rstrip(".,;: ")
    return gene.upper()


def parse_star_fusion(sample_dir: str, sample_id: str) -> list:
    """Parse STAR-Fusion output (final.tsv)."""
    results = []
    final_tsv = os.path.join(sample_dir, "star_fusion", "final.tsv")
    if not os.path.exists(final_tsv):
        return results

    try:
        df = pd.read_csv(final_tsv, sep="\t", comment="#")
        for _, row in df.iterrows():
            gene5 = strip_gene_symbol(str(row.get("#FusionName", "")).split("--")[0])
            gene3 = strip_gene_symbol(str(row.get("#FusionName", "")).split("--")[1])
            junction = int(row.get("JunctionReadCount", 0) or 0)
            spanning = int(row.get("SpanningFragCount", 0) or 0)
            ffpm = float(row.get("FFPM", 0) or 0)

            if junction > 0 or spanning > 0:
                results.append({
                    "sample_id": sample_id,
                    "source": "GSE40419_STAR-Fusion",
                    "gene5": gene5,
                    "gene3": gene3,
                    "fusion": f"{gene5}--{gene3}",
                    "breakpoint5": str(row.get("LeftBreakpoint", "")),
                    "breakpoint3": str(row.get("RightBreakpoint", "")),
                    "junction_reads": junction,
                    "spanning_reads": spanning,
                    "ffpm": ffpm,
                    "callers": 1,
                    "inframe": _parse_frame(str(row.get("Frame", ""))),
                })
    except Exception as e:
        print(f"  WARN: Failed to parse STAR-Fusion for {sample_id}: {e}")

    return results


def parse_arriba(sample_dir: str, sample_id: str) -> list:
    """Parse Arriba output (fusions.tsv)."""
    results = []
    fusions_tsv = os.path.join(sample_dir, "arriba", "fusions.tsv")
    if not os.path.exists(fusions_tsv):
        return results

    try:
        df = pd.read_csv(fusions_tsv, sep="\t", comment="#")
        for _, row in df.iterrows():
            gene5 = strip_gene_symbol(str(row.get("#gene1", "")))
            gene3 = strip_gene_symbol(str(row.get("gene2", "")))
            # Arriba provides split_reads and discordant_mates
            junction = int(row.get("split_reads1", 0) or 0) + int(row.get("split_reads2", 0) or 0)
            spanning = int(row.get("discordant_mates", 0) or 0)

            if junction > 0 or spanning > 0:
                results.append({
                    "sample_id": sample_id,
                    "source": "GSE40419_Arriba",
                    "gene5": gene5,
                    "gene3": gene3,
                    "fusion": f"{gene5}--{gene3}",
                    "breakpoint5": str(row.get("breakpoint1", "")),
                    "breakpoint3": str(row.get("breakpoint2", "")),
                    "junction_reads": junction,
                    "spanning_reads": spanning,
                    "ffpm": 0.0,
                    "callers": 1,
                    "inframe": _parse_frame_arriba(str(row.get("reading_frame", ""))),
                })
    except Exception as e:
        print(f"  WARN: Failed to parse Arriba for {sample_id}: {e}")

    return results


def _parse_frame(frame_str: str) -> int:
    """Parse in-frame status from STAR-Fusion."""
    frame_str = frame_str.strip().upper()
    if frame_str in ("INFRAME", "1", "YES"):
        return 1
    return 0


def _parse_frame_arriba(frame_str: str) -> int:
    """Parse in-frame status from Arriba."""
    frame_str = frame_str.strip().upper()
    if "INFRAME" in frame_str:
        return 1
    return 0


def merge_caller_results(all_results: list) -> pd.DataFrame:
    """Merge results from both callers, compute consensus."""
    if not all_results:
        return pd.DataFrame()

    df = pd.DataFrame(all_results)

    # Group by sample + fusion to get multi-caller support
    consensus = df.groupby(["sample_id", "fusion"]).agg(
        gene5=("gene5", "first"),
        gene3=("gene3", "first"),
        breakpoint5=("breakpoint5", "first"),
        breakpoint3=("breakpoint3", "first"),
        junction_reads=("junction_reads", "max"),
        spanning_reads=("spanning_reads", "max"),
        ffpm=("ffpm", "max"),
        n_callers=("callers", "sum"),
        inframe=("inframe", "max"),
        sources=("source", lambda x: ";".join(sorted(set(x)))),
    ).reset_index()

    consensus["source"] = "GSE40419"
    consensus["callers"] = consensus["n_callers"]
    consensus = consensus.drop(columns=["n_callers"])

    return consensus


def annotate_domains(df: pd.DataFrame) -> pd.DataFrame:
    """Add domain retention annotations."""
    df["domain_kinase_retained"] = df["gene3"].isin(KNOWN_KINASES).astype(int)
    df["domain_dimerization_5p"] = df["gene5"].isin(KNOWN_DIMERIZATION).astype(int)
    return df


def main():
    parser = argparse.ArgumentParser(description="Integrate GSE40419 fusion calls into CFOS atlas")
    parser.add_argument("--calls-dir", default=FUSION_CALLS_DIR)
    parser.add_argument("--existing-atlas", default=EXISTING_ATLAS)
    parser.add_argument("--output", default=OUTPUT_HARMONIZED)
    parser.add_argument("--merged-output", default=OUTPUT_MERGED_ATLAS)
    args = parser.parse_args()

    os.makedirs(os.path.dirname(args.output), exist_ok=True)

    # Collect all fusion calls
    all_results = []
    calls_dir = Path(args.calls_dir)
    if not calls_dir.exists():
        print(f"ERROR: Fusion calls directory not found: {args.calls_dir}")
        print("Run the fusion pipeline first: bash scripts/run_fusion_pipeline.sh")
        sys.exit(1)

    sample_dirs = sorted([d for d in calls_dir.iterdir() if d.is_dir()])
    print(f"Found {len(sample_dirs)} sample directories")

    for sample_dir in sample_dirs:
        sample_id = sample_dir.name
        print(f"  Processing {sample_id}...")

        # Parse STAR-Fusion
        sf_results = parse_star_fusion(str(sample_dir), sample_id)
        all_results.extend(sf_results)

        # Parse Arriba
        ar_results = parse_arriba(str(sample_dir), sample_id)
        all_results.extend(ar_results)

    print(f"\nTotal raw fusion records: {len(all_results)}")

    # Merge and compute consensus
    consensus = merge_caller_results(all_results)
    print(f"After consensus merging: {len(consensus)} unique sample-fusion pairs")

    # Annotate domains
    consensus = annotate_domains(consensus)

    # Sort by junction_reads descending
    consensus = consensus.sort_values(
        ["junction_reads", "spanning_reads"], ascending=False
    )

    # Save harmonized results
    consensus.to_csv(args.output, sep="\t", index=False)
    print(f"Harmonized calls saved to: {args.output}")

    # Merge with existing atlas
    if os.path.exists(args.existing_atlas):
        existing = pd.read_csv(args.existing_atlas, sep="\t")
        print(f"\nExisting atlas: {len(existing)} fusions")

        # Add source column to existing atlas if not present
        if "source" not in existing.columns:
            existing["source"] = "DepMap_Lung"

        # Combine
        merged = pd.concat([existing, consensus], ignore_index=True, sort=False)

        # Re-aggregate across all sources
        merged_agg = merged.groupby("fusion").agg(
            gene5=("gene5", "first"),
            gene3=("gene3", "first"),
            tumor_recurrence=("sample_id", "nunique"),  # count unique samples
            junction_reads=("junction_reads", "max"),
            spanning_reads=("spanning_reads", "max"),
            ffpm=("ffpm", "max"),
            inframe=("inframe", "max"),
            domain_kinase_retained=("domain_kinase_retained", "max"),
            domain_dimerization_5p=("domain_dimerization_5p", "max"),
            n_samples=("sample_id", "nunique"),
            sources=("source", lambda x: ";".join(sorted(set(x)))),
            n_callers=("callers", "max"),
        ).reset_index()

        # Re-sort
        merged_agg = merged_agg.sort_values(
            ["tumor_recurrence", "junction_reads"], ascending=False
        )

        merged_agg.to_csv(args.merged_output, sep="\t", index=False)
        print(f"Merged atlas saved to: {args.merged_output}")
        print(f"Merged atlas: {len(merged_agg)} unique fusions")

        # Summary statistics
        n_gse_only = len(merged_agg[merged_agg["sources"].str.contains("GSE40419") &
                                    ~merged_agg["sources"].str.contains("DepMap")])
        n_overlap = len(merged_agg[merged_agg["sources"].str.contains("GSE40419") &
                                   merged_agg["sources"].str.contains("DepMap")])
        n_depm_only = len(merged_agg[merged_agg["sources"].str.contains("DepMap") &
                                    ~merged_agg["sources"].str.contains("GSE40419")])

        summary = {
            "total_fusions_merged": len(merged_agg),
            "gse40419_only": n_gse_only,
            "depmap_only": n_depm_only,
            "overlap": n_overlap,
            "gse40419_samples": len(sample_dirs),
            "gse40419_raw_records": len(all_results),
            "gse40419_consensus_pairs": len(consensus),
        }

        with open(OUTPUT_SUMMARY, "w") as f:
            json.dump(summary, f, indent=2)
        print(f"\nSummary: {json.dumps(summary, indent=2)}")
    else:
        print(f"WARNING: Existing atlas not found at {args.existing_atlas}")
        print("Only GSE40419 harmonized calls saved.")

    print("\nNext step: python scripts/build_cfos_features.py --atlas results/tables/nsclc_open_fusion_atlas_merged.tsv")


if __name__ == "__main__":
    main()
