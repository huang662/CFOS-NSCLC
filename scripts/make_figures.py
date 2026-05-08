#!/usr/bin/env python3
from __future__ import annotations
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    rank_file = root / "results/tables/cfos_ranked.tsv"
    fig_dir = root / "results/figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    if not rank_file.exists() or rank_file.stat().st_size == 0:
        print("No ranking file to plot.")
        return

    df = pd.read_csv(rank_file, sep="\t")
    if "cfos_final" not in df.columns or len(df) == 0:
        print("No cfos_final score to plot.")
        return

    plt.figure(figsize=(7, 4))
    plt.hist(df["cfos_final"], bins=30)
    plt.title("CFOS score distribution")
    plt.xlabel("cfos_final")
    plt.ylabel("count")
    out = fig_dir / "cfos_score_distribution.png"
    plt.tight_layout()
    plt.savefig(out, dpi=200)
    print(f"Saved figure: {out}")


if __name__ == "__main__":
    main()
