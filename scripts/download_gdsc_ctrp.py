#!/usr/bin/env python3
"""
download_gdsc_ctrp.py — Download GDSC1/GDSC2 and CTRPv2 pharmacogenomic datasets.

Purpose:
  Obtain independent pharmacogenomic sensitivity data for orthogonal validation
  of CFOS-NSCLC PRISM 24Q2 findings.

Data Sources:
  - GDSC (Genomics of Drug Sensitivity in Cancer): https://www.cancerrxgene.org/
    * GDSC1: ~987 cell lines × ~367 compounds
    * GDSC2: ~809 cell lines × ~198 compounds
  - CTRPv2 (Cancer Therapeutics Response Portal v2):
    * ~860 cell lines × ~481 compounds

Output:
  - data/external/gdsc/
  - data/external/ctrp/
"""

from __future__ import annotations

import hashlib
import os
import sys
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
DATA_EXT = ROOT / "data" / "external"
GDSC_DIR = DATA_EXT / "gdsc"
CTRP_DIR = DATA_EXT / "ctrp"

GDSC_DIR.mkdir(parents=True, exist_ok=True)
CTRP_DIR.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# GDSC download URLs (Sanger Institute — cancerrxgene.org)
# ---------------------------------------------------------------------------
GDSC_URLS = {
    "GDSC1_fitted_dose_response": (
        "https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/"
        "GDSC1_fitted_dose_response_27Oct23.xlsx"
    ),
    "GDSC2_fitted_dose_response": (
        "https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/"
        "GDSC2_fitted_dose_response_27Oct23.xlsx"
    ),
    "GDSC_cell_lines": (
        "https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/"
        "Cell_Lines_Details.xlsx"
    ),
}

# CTRPv2 download URLs (Broad Institute)
CTRP_URLS = {
    "CTRPv2_curves": (
        "https://ctrp.cancer.gov/ctrp/v20/data/"
        "v20.data.curves_post_qc.txt"
    ),
    "CTRPv2_compounds": (
        "https://ctrp.cancer.gov/ctrp/v20/meta/"
        "v20.meta.per_compound.txt"
    ),
    "CTRPv2_cell_lines": (
        "https://ctrp.cancer.gov/ctrp/v20/meta/"
        "v20.meta.per_cell_line.txt"
    ),
    "CTRPv2_experiments": (
        "https://ctrp.cancer.gov/ctrp/v20/meta/"
        "v20.meta.per_experiment.txt"
    ),
}


def download_file(url: str, dest: Path, desc: str = "") -> bool:
    """Download a file with progress indication."""
    print(f"  Downloading {desc}...")
    print(f"    URL: {url}")
    try:
        resp = requests.get(url, stream=True, timeout=120)
        resp.raise_for_status()
        total = int(resp.headers.get("content-length", 0))
        downloaded = 0
        with open(dest, "wb") as f:
            for chunk in resp.iter_content(chunk_size=8192):
                f.write(chunk)
                downloaded += len(chunk)
                if total > 0:
                    pct = downloaded / total * 100
                    print(f"\r    Progress: {pct:.0f}%", end="", flush=True)
        print(f"\r    Saved to: {dest} ({downloaded / 1024 / 1024:.1f} MB)")
        return True
    except requests.RequestException as e:
        print(f"\n    ERROR: {e}")
        return False


def download_gdsc():
    """Download all GDSC datasets."""
    print("\n" + "=" * 60)
    print("Downloading GDSC datasets...")
    print("=" * 60)

    for name, url in GDSC_URLS.items():
        ext = url.split(".")[-1]
        dest = GDSC_DIR / f"{name}.{ext}"
        if dest.exists():
            print(f"  {name}: already exists ({dest.stat().st_size / 1024:.0f} KB), skipping")
            continue
        success = download_file(url, dest, name)
        if not success:
            print(f"  WARNING: Failed to download {name}. Check URL or try manual download.")
            print(f"    Manual: https://www.cancerrxgene.org/downloads/bulk_download")

    print(f"\nGDSC files in {GDSC_DIR}:")
    for f in sorted(GDSC_DIR.iterdir()):
        if f.is_file():
            print(f"  {f.name} ({f.stat().st_size / 1024 / 1024:.1f} MB)")


def download_ctrp():
    """Download all CTRPv2 datasets."""
    print("\n" + "=" * 60)
    print("Downloading CTRPv2 datasets...")
    print("=" * 60)

    for name, url in CTRP_URLS.items():
        dest = CTRP_DIR / f"{name}.txt"
        if dest.exists():
            print(f"  {name}: already exists ({dest.stat().st_size / 1024:.0f} KB), skipping")
            continue
        success = download_file(url, dest, name)
        if not success:
            print(f"  WARNING: Failed to download {name}.")
            print(f"    Manual: https://portals.broadinstitute.org/ctrp/")

    print(f"\nCTRP files in {CTRP_DIR}:")
    for f in sorted(CTRP_DIR.iterdir()):
        if f.is_file():
            print(f"  {f.name} ({f.stat().st_size / 1024 / 1024:.1f} MB)")


def main():
    print("=" * 60)
    print("CFOS-NSCLC Pharmacogenomic Data Download")
    print("GDSC + CTRPv2")
    print("=" * 60)

    # Download GDSC
    try:
        download_gdsc()
    except Exception as e:
        print(f"GDSC download failed: {e}")

    # Download CTRP
    try:
        download_ctrp()
    except Exception as e:
        print(f"CTRP download failed: {e}")

    print("\n" + "=" * 60)
    print("Download complete.")
    print("Next step: run pharmacogenomic_validation.py")
    print("=" * 60)


if __name__ == "__main__":
    main()
