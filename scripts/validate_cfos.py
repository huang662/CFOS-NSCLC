#!/usr/bin/env python3
from __future__ import annotations
from pathlib import Path
import json
import pandas as pd


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    rank_file = root / "results/tables/cfos_ranked.tsv"
    out_file = root / "results/tables/cfos_validation_summary.json"

    if not rank_file.exists() or rank_file.stat().st_size == 0:
        out_file.write_text(json.dumps({"status": "no_ranking_found"}, indent=2), encoding="utf-8")
        print("No ranking file yet.")
        return

    df = pd.read_csv(rank_file, sep="\t")
    summary = {
        "n_fusions": int(len(df)),
        "top5pct_threshold": float(df["cfos_final"].quantile(0.95)) if "cfos_final" in df else None,
        "n_top5pct": int(max(1, round(len(df) * 0.05))),
    }
    out_file.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Wrote validation summary: {out_file}")


if __name__ == "__main__":
    main()
