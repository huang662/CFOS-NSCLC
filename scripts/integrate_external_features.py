#!/usr/bin/env python3
from __future__ import annotations
import argparse
from pathlib import Path
import pandas as pd


def read_any(path: Path) -> pd.DataFrame:
    if path.suffix.lower() == ".tsv":
        return pd.read_csv(path, sep="\t", low_memory=False)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path, low_memory=False)
    return pd.DataFrame()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--external_dir", default="data/external")
    ap.add_argument("--out", default="results/tables/external_feature_hints.tsv")
    args = ap.parse_args()

    root = Path(__file__).resolve().parents[1]
    ext = root / args.external_dir
    out = root / args.out
    out.parent.mkdir(parents=True, exist_ok=True)

    rows = []
    for src in ["tumorfusions", "chimerdb", "depmap"]:
        for f in (ext / src).glob("**/*"):
            if not f.is_file():
                continue
            if f.suffix.lower() not in {".tsv", ".csv"}:
                continue
            try:
                df = read_any(f)
                rows.append({
                    "source": src,
                    "file": str(f),
                    "n_rows": len(df),
                    "n_cols": len(df.columns),
                    "columns": ";".join(map(str, df.columns[:40]))
                })
            except Exception:
                rows.append({
                    "source": src,
                    "file": str(f),
                    "n_rows": -1,
                    "n_cols": -1,
                    "columns": "PARSE_FAILED"
                })

    pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
    print(f"Wrote: {out}")


if __name__ == "__main__":
    main()
