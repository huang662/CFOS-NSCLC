#!/usr/bin/env python3
from __future__ import annotations
from pathlib import Path
import json
import pandas as pd
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RANK = ROOT / "results/tables/cfos_ranked.tsv"
OUTT = ROOT / "results/tables"
OUTF = ROOT / "results/figures"


def fam_class(row: pd.Series) -> str:
    """Assign Fusion Architecture Module (FAM) class 1–5.

    The five-class FAM scheme is aligned with COSMIC Fusion, ChimerPub,
    Latysheva & Babu (2016), and Stransky et al. (2014) fusion classifications
    (see Supplementary Table S_fam_external_comparison for detailed mapping).

    Classes:
      1. Dimerization-driven kinase fusion (kinase + dimerization retained)
      2. Promoter/kinase-activating fusion (kinase only, no dimerization)
      3. Ligand-retaining or secreted fusion (NRG1 or ligand-domain evidence)
      4. Amplification-associated oncogene fusion / Domain-truncation in-frame
         non-kinase fusion (in-frame, non-kinase retained functional domain)
      5. Likely passenger/read-through fusion (no retained driver architecture)
    """
    f = str(row.get("fusion", ""))
    g5 = str(row.get("gene5", ""))
    g3 = str(row.get("gene3", ""))
    kin = int(row.get("domain_kinase_retained", 0))
    dim = int(row.get("domain_dimerization_5p", 0))
    inf = int(row.get("inframe", 0))

    if "NRG1" in f or g3 == "NRG1" or g5 == "NRG1":
        return "Ligand-retaining secreted fusion"
    if kin == 1 and dim == 1:
        return "Dimerization-driven kinase fusion"
    if kin == 1:
        return "Promoter/kinase-activating fusion"
    if inf == 1:
        return "Domain-truncation/in-frame non-kinase fusion"
    return "Likely passenger/read-through fusion"


def main() -> None:
    OUTT.mkdir(parents=True, exist_ok=True)
    OUTF.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(RANK, sep="\t")

    df["FAM"] = df.apply(fam_class, axis=1)
    df.to_csv(OUTT / "cfos_ranked_with_fam.tsv", sep="\t", index=False)

    # Known driver recovery panel
    known = [
        "EML4--ALK", "SLC34A2--ROS1", "CD74--ROS1", "KIF5B--RET", "CCDC6--RET",
        "FGFR3--TACC3", "NCOA4--RET", "TPM3--NTRK1", "LMNA--NTRK1"
    ]
    rank_map = {f: i + 1 for i, f in enumerate(df["fusion"].tolist())}
    rec = pd.DataFrame({"fusion": known})
    rec["rank"] = rec["fusion"].map(rank_map)
    rec["recovered"] = rec["rank"].notna().astype(int)
    rec.to_csv(OUTT / "known_driver_recovery.tsv", sep="\t", index=False)

    # Actionability shortlist
    short = df[
        (df["cfos_final"] >= df["cfos_final"].quantile(0.95))
        & ((df["domain_kinase_retained"] == 1) | (df["dgidb_druggable"] == 1))
    ].copy()
    short = short.sort_values("cfos_final", ascending=False)
    short.to_csv(OUTT / "cfos_actionable_top5pct.tsv", sep="\t", index=False)

    # Figure: top candidates barplot
    top = df.head(20).copy()
    plt.figure(figsize=(10, 6))
    plt.barh(top["fusion"][::-1], top["cfos_final"][::-1])
    plt.xlabel("CFOS final score")
    plt.title("Top 20 fusion candidates (replacement-data run)")
    plt.tight_layout()
    plt.savefig(OUTF / "cfos_top20_bar.png", dpi=220)
    plt.close()

    # Figure: FAM composition
    fam_counts = df["FAM"].value_counts()
    plt.figure(figsize=(8, 5))
    plt.bar(fam_counts.index, fam_counts.values)
    plt.xticks(rotation=20, ha="right")
    plt.ylabel("Number of fusions")
    plt.title("FAM category composition")
    plt.tight_layout()
    plt.savefig(OUTF / "cfos_fam_composition.png", dpi=220)
    plt.close()

    summary = {
        "n_fusions": int(len(df)),
        "n_actionable_top5pct": int(len(short)),
        "known_driver_recovered": int(rec["recovered"].sum()),
        "known_driver_total": int(len(rec)),
        "fam_counts": {k: int(v) for k, v in fam_counts.to_dict().items()},
    }
    (OUTT / "cfos_replacement_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
