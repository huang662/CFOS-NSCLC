#!/usr/bin/env python3
from __future__ import annotations
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANUAL = ROOT / "data" / "manual_drop"
EXTERNAL = ROOT / "data" / "external"

RULES = {
    "tumorfusions": ["tumorfusions", "tcga_fusions", "fusion"],
    "chimerdb": ["chimerdb", "chimerkb", "chimera"],
    "depmap": ["depmap", "ccle", "crispr", "expression", "chronos"],
}


def pick_bucket(name: str) -> str | None:
    low = name.lower()
    for bucket, keys in RULES.items():
        if any(k in low for k in keys):
            return bucket
    return None


def main() -> None:
    MANUAL.mkdir(parents=True, exist_ok=True)
    EXTERNAL.mkdir(parents=True, exist_ok=True)

    moved = []
    for p in MANUAL.glob("**/*"):
        if not p.is_file():
            continue
        b = pick_bucket(p.name)
        if b is None:
            continue
        dst_dir = EXTERNAL / b / "manual"
        dst_dir.mkdir(parents=True, exist_ok=True)
        dst = dst_dir / p.name
        if dst.exists() and dst.stat().st_size == p.stat().st_size:
            continue
        shutil.copy2(p, dst)
        moved.append((str(p), str(dst)))

    manifest = EXTERNAL / "manual_adoption_manifest.tsv"
    with manifest.open("w", encoding="utf-8") as f:
        f.write("source\tdestination\n")
        for s, d in moved:
            f.write(f"{s}\t{d}\n")

    print(f"Adopted files: {len(moved)}")
    print(f"Manifest: {manifest}")


if __name__ == "__main__":
    main()
