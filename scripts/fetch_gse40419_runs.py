#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd
import requests

ENA_FIELDS = [
    "run_accession","study_accession","sample_accession","experiment_accession",
    "instrument_platform","instrument_model","library_layout","library_strategy",
    "library_source","library_selection","read_count","base_count",
    "fastq_ftp","fastq_aspera","fastq_md5","submitted_ftp","submitted_md5"
]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--study", default="ERP001058")
    ap.add_argument("--out", default="data/raw/geo/GSE40419_ERP001058_runinfo.tsv")
    args = ap.parse_args()

    root = Path(__file__).resolve().parents[1]
    out = root / args.out
    out.parent.mkdir(parents=True, exist_ok=True)

    url = "https://www.ebi.ac.uk/ena/portal/api/filereport"
    params = {
        "accession": args.study,
        "result": "read_run",
        "fields": ",".join(ENA_FIELDS),
        "format": "tsv",
        "download": "true",
    }
    r = requests.get(url, params=params, timeout=120)
    r.raise_for_status()
    tsv = r.text
    out.write_text(tsv, encoding="utf-8")

    df = pd.read_csv(out, sep="\t")
    if "library_layout" in df.columns:
        df = df.sort_values(["library_layout", "run_accession"], na_position="last")
        df.to_csv(out, sep="\t", index=False)

    print(f"Saved run info: {out}")
    print(f"Runs: {len(df)}")
    print(df["library_layout"].value_counts(dropna=False).to_string())


if __name__ == "__main__":
    main()
