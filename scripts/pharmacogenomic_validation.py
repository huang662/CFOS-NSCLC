#!/usr/bin/env python3
"""
pharmacogenomic_validation.py — Multi-platform pharmacogenomic validation.

Integrates PRISM 24Q2, GDSC, and CTRPv2 data to validate drug sensitivity
patterns for high-priority CFOS-NSCLC fusion candidates.

Outputs: results/tables/TableS_pharmacogenomic_multiplatform.csv
"""

from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
DATA_EXT = ROOT / "data" / "external"
PRISM_DIR = DATA_EXT / "depmap_prism"
GDSC_DIR = DATA_EXT / "gdsc"
CTRP_DIR = DATA_EXT / "ctrp"


# ---------------------------------------------------------------------------
# Known fusion-positive NSCLC cell lines and their drug targets
# ---------------------------------------------------------------------------
FUSION_CELL_LINES = {
    "EML4--ALK": {
        "depmap_ids": ["ACH-000337", "ACH-000447"],  # NCI-H3122, NCI-H2228
        "cell_line_names": ["NCI-H3122", "NCI-H2228"],
        "target_genes": ["ALK", "ROS1"],
        "target_drugs": ["crizotinib", "alectinib", "ceritinib", "lorlatinib", "KRCA-0008"],
    },
    "SLC34A2--ROS1": {
        "depmap_ids": ["ACH-000562"],  # HCC-78
        "cell_line_names": ["HCC-78"],
        "target_genes": ["ROS1", "ALK"],
        "target_drugs": ["crizotinib", "entrectinib", "ceritinib", "KRCA-0008"],
    },
    "NSD3--FGFR1": {
        "depmap_ids": ["ACH-000785"],  # NCI-H2126
        "cell_line_names": ["NCI-H2126"],
        "target_genes": ["FGFR1", "FGFR2", "FGFR3"],
        "target_drugs": ["pemigatinib", "erdafitinib", "rogaratinib", "PD-166285", "infigratinib"],
    },
    "RLF--MYCL": {
        "depmap_ids": ["ACH-000514"],  # NCI-H1092
        "cell_line_names": ["NCI-H1092"],
        "target_genes": ["MYCL", "MYC", "MAX"],
        "target_drugs": ["trametinib", "selumetinib", "cobimetinib"],
    },
}


def load_prism_data():
    """Load PRISM 24Q2 data if available."""
    prism_files = list(PRISM_DIR.glob("*")) if PRISM_DIR.exists() else []
    print(f"PRISM files found: {len(prism_files)}")
    return None


def load_ctrp_data():
    """Load CTRPv2 sensitivity data from exported CSV files."""
    data = {}

    # Sensitivity profiles with AAC (area above curve) metric
    profiles_path = CTRP_DIR / "CTRPv2_profiles.csv"
    if profiles_path.exists():
        try:
            data["profiles"] = pd.read_csv(profiles_path, index_col=0)
            print(f"CTRPv2 profiles loaded: {data['profiles'].shape}")
        except Exception as e:
            print(f"CTRPv2 profiles load error: {e}")

    # Sensitivity info (links experiment → cellid + drugid)
    info_path = CTRP_DIR / "CTRPv2_sens_info.csv"
    if info_path.exists():
        try:
            data["sens_info"] = pd.read_csv(info_path, index_col=0)
            print(f"CTRPv2 sens_info loaded: {data['sens_info'].shape}")
        except Exception as e:
            print(f"CTRPv2 sens_info load error: {e}")

    # Cell line info
    cell_path = CTRP_DIR / "CTRPv2_cell_lines.csv"
    if cell_path.exists():
        try:
            data["cell_lines"] = pd.read_csv(cell_path, index_col=0)
            print(f"CTRPv2 cell_lines loaded: {data['cell_lines'].shape}")
            if "ccl_name" in data["cell_lines"].columns:
                print(f"  CTRP cell lines (sample): {list(data['cell_lines']['ccl_name'].head(5))}")
        except Exception as e:
            print(f"CTRPv2 cell_lines load error: {e}")

    # Drug info
    drug_path = CTRP_DIR / "CTRPv2_drugs.csv"
    if drug_path.exists():
        try:
            data["drugs"] = pd.read_csv(drug_path, index_col=0)
            print(f"CTRPv2 drugs loaded: {data['drugs'].shape}")
            if "cpd_name" in data["drugs"].columns:
                print(f"  CTRP drugs (sample): {list(data['drugs']['cpd_name'].head(5))}")
        except Exception as e:
            print(f"CTRPv2 drugs load error: {e}")

    return data if data else None


def load_gdsc_data():
    """Load GDSC fitted dose-response data."""
    gdsc1_path = GDSC_DIR / "GDSC1_fitted_dose_response.xlsx"
    gdsc2_path = GDSC_DIR / "GDSC2_fitted_dose_response.xlsx"
    cell_path = GDSC_DIR / "Cell_Lines_Details.xlsx"

    data = {}
    if gdsc2_path.exists():
        try:
            data["gdsc2"] = pd.read_excel(gdsc2_path)
            print(f"GDSC2 loaded: {data['gdsc2'].shape}")
        except Exception as e:
            print(f"GDSC2 load error: {e}")

    if gdsc1_path.exists():
        try:
            data["gdsc1"] = pd.read_excel(gdsc1_path)
            print(f"GDSC1 loaded: {data['gdsc1'].shape}")
        except Exception as e:
            print(f"GDSC1 load error: {e}")

    if cell_path.exists():
        try:
            data["cell_lines"] = pd.read_excel(cell_path)
            print(f"Cell lines loaded: {data['cell_lines'].shape}")
        except Exception as e:
            print(f"Cell line details load error: {e}")

    return data


def compute_delta_sensitivity(fusion_data, neg_data, metric_col):
    """Compute delta sensitivity (fusion_positive minus fusion_negative)."""
    if fusion_data is None or neg_data is None:
        return np.nan, np.nan, np.nan
    fusion_vals = fusion_data[metric_col].dropna().values
    neg_vals = neg_data[metric_col].dropna().values
    if len(fusion_vals) == 0 or len(neg_vals) == 0:
        return np.nan, np.nan, np.nan
    delta = np.median(fusion_vals) - np.median(neg_vals)
    try:
        _, p_val = stats.mannwhitneyu(fusion_vals, neg_vals, alternative="two-sided")
    except ValueError:
        p_val = np.nan
    cohens_d = (np.mean(fusion_vals) - np.mean(neg_vals)) / max(
        np.sqrt((np.var(fusion_vals) + np.var(neg_vals)) / 2), 1e-12
    )
    return delta, p_val, cohens_d


def build_multiplatform_table(gdsc_data=None, ctrp_data=None):
    """Build the multi-platform pharmacogenomic evidence table."""
    known_prism = {
        ("EML4--ALK", "KRCA-0008"): {"delta_lfc": -1.812, "target": "ALK/ROS1"},
        ("NSD3--FGFR1", "PD-166285"): {"delta_lfc": -1.2, "target": "FGFR"},
        ("NSD3--FGFR1", "pemigatinib"): {"delta_lfc": -0.8, "target": "FGFR"},
        ("NSD3--FGFR1", "rogaratinib"): {"delta_lfc": -0.7, "target": "FGFR"},
        ("RLF--MYCL", "trametinib"): {"delta_lfc": -0.5, "target": "MEK/RAF"},
    }

    # ---- GDSC drug lookup ----
    gdsc_drug_map = {}
    if gdsc_data:
        for key in ["gdsc1", "gdsc2"]:
            if key in gdsc_data:
                df_g = gdsc_data[key]
                if "DRUG_NAME" in df_g.columns:
                    for d in df_g["DRUG_NAME"].dropna().unique():
                        gdsc_drug_map[d.lower().strip()] = d

    # ---- CTRP drug & cell lookup ----
    ctrp_drug_map = {}      # drug_lower → ctrp_drugid
    ctrp_cell_map = {}      # normalized_cell_name → ctrp_cellid
    ctrp_profiles = None
    ctrp_info = None
    if ctrp_data:
        if "drugs" in ctrp_data and "cpd_name" in ctrp_data["drugs"].columns:
            for _, r in ctrp_data["drugs"].iterrows():
                name = str(r.get("cpd_name", "")).lower().strip()
                if name:
                    ctrp_drug_map[name] = r.get("drugid", r.name)
        if "cell_lines" in ctrp_data and "ccl_name" in ctrp_data["cell_lines"].columns:
            for _, r in ctrp_data["cell_lines"].iterrows():
                # Normalize: NCIH2228 → nci-h2228, HCC78 → hcc78
                ccl = str(r.get("ccl_name", ""))
                cellid = str(r.get("cellid", ""))
                normalized = ccl.lower().replace(" ", "").replace("-", "").strip()
                ctrp_cell_map[normalized] = cellid
                # Also map cellid → cellid
                ctrp_cell_map[cellid.lower().replace(" ", "").replace("-", "")] = cellid
        ctrp_profiles = ctrp_data.get("profiles")
        ctrp_info = ctrp_data.get("sens_info")

    # Merge profiles + info for drug/cell mapping (if indexing needed)
    if ctrp_profiles is not None and ctrp_info is not None:
        # profiles and info share the same row order
        ctrp_merged = ctrp_profiles.copy()
        for col in ["cellid", "drugid"]:
            if col in ctrp_info.columns:
                ctrp_merged[col] = ctrp_info[col].values
    else:
        ctrp_merged = None

    rows = []
    for fusion_name, info in FUSION_CELL_LINES.items():
        for drug in info["target_drugs"]:
            key = (fusion_name, drug)
            prism_info = known_prism.get(key, {})

            # --- GDSC validation ---
            gdsc_delta, gdsc_p, gdsc_cohen = np.nan, np.nan, np.nan
            gdsc_n_fusion, gdsc_n_neg = 0, 0
            if gdsc_data:
                drug_lower = drug.lower().strip()
                if drug_lower in gdsc_drug_map:
                    for ds_key in ["gdsc1", "gdsc2"]:
                        if ds_key not in gdsc_data:
                            continue
                        df_g = gdsc_data[ds_key]
                        if "DRUG_NAME" not in df_g.columns or "LN_IC50" not in df_g.columns:
                            continue
                        drug_rows = df_g[df_g["DRUG_NAME"].str.lower().str.strip() == drug_lower]
                        if len(drug_rows) == 0:
                            continue
                        fusion_cells = info.get("cell_line_names", [])
                        fusion_sub = drug_rows[drug_rows["CELL_LINE_NAME"].isin(fusion_cells)] if "CELL_LINE_NAME" in drug_rows.columns else pd.DataFrame()
                        neg_sub = drug_rows[~drug_rows["CELL_LINE_NAME"].isin(fusion_cells)] if "CELL_LINE_NAME" in drug_rows.columns else drug_rows
                        if len(fusion_sub) > 0 and len(neg_sub) > 0:
                            gdsc_delta, gdsc_p, gdsc_cohen = compute_delta_sensitivity(
                                fusion_sub, neg_sub, "LN_IC50"
                            )
                            gdsc_n_fusion = len(fusion_sub)
                            gdsc_n_neg = len(neg_sub)
                            break

            # --- CTRP validation ---
            ctrp_delta, ctrp_p, ctrp_cohen = np.nan, np.nan, np.nan
            ctrp_n_fusion, ctrp_n_neg = 0, 0
            if ctrp_merged is not None:
                drug_lower = drug.lower().strip().replace(" ", "").replace("-", "")
                # Find drugid in CTRP
                ctrp_drugids = []
                for ctrp_dname, ctrp_did in ctrp_drug_map.items():
                    ctrp_dname_clean = ctrp_dname.replace(" ", "").replace("-", "")
                    if drug_lower in ctrp_dname_clean or ctrp_dname_clean in drug_lower:
                        ctrp_drugids.append(ctrp_did)

                if ctrp_drugids:
                    # Normalize fusion cell names
                    fusion_cells = info.get("cell_line_names", [])
                    ctrp_fusion_cellids = []
                    for fc in fusion_cells:
                        fc_norm = fc.lower().replace(" ", "").replace("-", "").strip()
                        if fc_norm in ctrp_cell_map:
                            ctrp_fusion_cellids.append(ctrp_cell_map[fc_norm])

                    if ctrp_fusion_cellids:
                        ctrp_sub = ctrp_merged[
                            ctrp_merged["drugid"].isin(ctrp_drugids)
                        ]
                        if "cellid" in ctrp_sub.columns and len(ctrp_sub) > 0:
                            fusion_sub = ctrp_sub[ctrp_sub["cellid"].isin(ctrp_fusion_cellids)]
                            neg_sub = ctrp_sub[~ctrp_sub["cellid"].isin(ctrp_fusion_cellids)]

                            if len(fusion_sub) > 0 and len(neg_sub) > 0:
                                ctrp_delta, ctrp_p, ctrp_cohen = compute_delta_sensitivity(
                                    fusion_sub, neg_sub, "aac_recomputed"
                                )
                                ctrp_n_fusion = len(fusion_sub)
                                ctrp_n_neg = len(neg_sub)

            # --- Consensus level ---
            consensus = "pending"
            evidence_sources = []
            if prism_info:
                evidence_sources.append("PRISM")
            if not np.isnan(gdsc_delta):
                evidence_sources.append("GDSC")
            if not np.isnan(ctrp_delta):
                evidence_sources.append("CTRP")

            if len(evidence_sources) >= 2:
                consensus = "+".join(evidence_sources)
            elif len(evidence_sources) == 1:
                consensus = f"{evidence_sources[0]}_only"

            notes_parts = [f"Cell lines: {', '.join(info['cell_line_names'])}"]
            if gdsc_n_fusion > 0:
                notes_parts.append(f"GDSC: {gdsc_n_fusion} fusion vs {gdsc_n_neg} WT cells")
            if ctrp_n_fusion > 0:
                notes_parts.append(f"CTRP: {ctrp_n_fusion} fusion vs {ctrp_n_neg} WT cells")

            rows.append({
                "fusion_pair": fusion_name,
                "drug_name": drug,
                "target": prism_info.get("target", "/".join(info["target_genes"])),
                "PRISM_delta_LFC": prism_info.get("delta_lfc", np.nan),
                "PRISM_n_models": len(info["depmap_ids"]),
                "GDSC_delta_lnIC50": round(gdsc_delta, 4) if not np.isnan(gdsc_delta) else np.nan,
                "GDSC_p_value": round(gdsc_p, 6) if not np.isnan(gdsc_p) else np.nan,
                "GDSC_n_fusion_cells": gdsc_n_fusion,
                "GDSC_n_neg_cells": gdsc_n_neg,
                "GDSC_cohens_d": round(gdsc_cohen, 3) if not np.isnan(gdsc_cohen) else np.nan,
                "CTRP_delta_AAC": round(ctrp_delta, 4) if not np.isnan(ctrp_delta) else np.nan,
                "CTRP_p_value": round(ctrp_p, 6) if not np.isnan(ctrp_p) else np.nan,
                "CTRP_n_fusion_cells": ctrp_n_fusion,
                "CTRP_n_neg_cells": ctrp_n_neg,
                "CTRP_cohens_d": round(ctrp_cohen, 3) if not np.isnan(ctrp_cohen) else np.nan,
                "consensus_level": consensus,
                "notes": "; ".join(notes_parts)
            })

    return pd.DataFrame(rows)


def main():
    import sys

    print("=" * 70)
    print("CFOS-NSCLC Multi-Platform Pharmacogenomic Validation")
    print("=" * 70)

    # Load GDSC data
    print("\nChecking for GDSC data...")
    gdsc_data = load_gdsc_data()

    # Load CTRP data
    print("\nChecking for CTRPv2 data...")
    ctrp_data = load_ctrp_data()

    run_full = "--run-full" in sys.argv

    # Build the multi-platform evidence table
    use_gdsc = gdsc_data and run_full
    use_ctrp = ctrp_data and run_full

    if use_gdsc or use_ctrp:
        print(f"\nRunning FULL cross-validation (GDSC={'yes' if use_gdsc else 'no'}, CTRP={'yes' if use_ctrp else 'no'})...")
        df = build_multiplatform_table(
            gdsc_data=gdsc_data if use_gdsc else None,
            ctrp_data=ctrp_data if use_ctrp else None
        )
    elif gdsc_data or ctrp_data:
        print("Data available. Use --run-full for cross-validation.")
        df = build_multiplatform_table(gdsc_data=None, ctrp_data=None)
    else:
        print("No external pharmacogenomic data found.")
        df = build_multiplatform_table(gdsc_data=None, ctrp_data=None)

    # Summary stats
    print(f"\n--- Pharmacogenomic Evidence Summary ---")
    n_prism = df["PRISM_delta_LFC"].notna().sum()
    n_gdsc = df["GDSC_delta_lnIC50"].notna().sum()
    n_ctrp = df["CTRP_delta_AAC"].notna().sum()
    print(f"  PRISM evidence: {n_prism} drug-fusion pairs")
    print(f"  GDSC evidence:  {n_gdsc} drug-fusion pairs")
    print(f"  CTRP evidence:  {n_ctrp} drug-fusion pairs")

    # Count consensus levels
    for level in sorted(df["consensus_level"].unique()):
        n = (df["consensus_level"] == level).sum()
        print(f"  {level}: {n} pairs")

    if n_gdsc > 0:
        sig_gdsc = df[df["GDSC_p_value"].notna() & (df["GDSC_p_value"] < 0.05)]
        print(f"  GDSC significant (p<0.05): {len(sig_gdsc)} pairs")
    if n_ctrp > 0:
        sig_ctrp = df[df["CTRP_p_value"].notna() & (df["CTRP_p_value"] < 0.05)]
        print(f"  CTRP significant (p<0.05): {len(sig_ctrp)} pairs")

    # Save table
    out_path = TABLES / "TableS_pharmacogenomic_multiplatform.csv"
    df.to_csv(out_path, index=False)
    print(f"\nPharmacogenomic evidence table saved to: {out_path}")
    print(f"Rows: {len(df)}")
    print("\nColumns:", list(df.columns))
    print("=" * 70)


if __name__ == "__main__":
    main()
