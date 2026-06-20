"""Reorder Figure{N} files by manuscript citation order.

Old -> New mapping (by first appearance in Results text):
  Figure2 (architecture principle) -> Figure1
  Figure3 (COSMIC/GENIE)          -> Figure2
  Figure4 (directional)            -> Figure3
  Figure5 (gated ranking)          -> Figure4
  Figure6 (candidate landscape)    -> Figure5
  Figure1 (framework overview)     -> Figure6
"""
import os
import shutil
from pathlib import Path

PDF_DIR = Path('/Users/huangjianhuang/Desktop/非小细胞肺癌/cfos-nsclc/results/manuscript/natcomm_v17_pdf')
PNG_DIR = Path('/Users/huangjianhuang/Desktop/非小细胞肺癌/cfos-nsclc/results/manuscript/natcomm_v17_png')

MAPPING = {
    2: 1,  # Figure2 -> Figure1
    3: 2,  # Figure3 -> Figure2
    4: 3,  # Figure4 -> Figure3
    5: 4,  # Figure5 -> Figure4
    6: 5,  # Figure6 -> Figure5
    1: 6,  # Figure1 -> Figure6
}

for DIR in [PDF_DIR, PNG_DIR]:
    print(f"\nProcessing {DIR}...")
    tmp = DIR / '_tmp_reorder'
    tmp.mkdir(exist_ok=True)
    # Step 1: move all FigureN_*.pdf to _tmp
    for p in sorted(DIR.glob('Figure[1-6]_*.pdf')):
        # Figure1, Figure2, ... Figure6
        n = int(p.stem.split('_')[0][6:])
        suffix = p.stem.split('_', 1)[1]  # a, b, ..., f
        ext = p.suffix
        new_name = f"Figure{n}_{suffix}{ext}"
        target = tmp / new_name
        if target.exists():
            print(f"  WARN: {target} already exists, removing")
            target.unlink()
        shutil.move(str(p), str(target))
        print(f"  moved {p.name} -> _tmp/{target.name}")

    # Step 2: move back with new name
    for p in sorted(tmp.glob('*.pdf')) + sorted(tmp.glob('*.png')):
        n = int(p.stem.split('_')[0][6:])
        if n not in MAPPING:
            continue
        new_n = MAPPING[n]
        suffix = p.stem.split('_', 1)[1]
        ext = p.suffix
        new_name = f"Figure{new_n}_{suffix}{ext}"
        target = DIR / new_name
        if target.exists():
            print(f"  WARN: target {target.name} exists, removing")
            target.unlink()
        shutil.move(str(p), str(target))
        print(f"  _tmp/{p.name} -> {target.name}")

    tmp.rmdir()

print("\nDone.")
