"""Update figure script stems to match final numbering.

Final mapping:
  figure1.py (overview)     -> 'Figure1'
  figure2.py (architecture) -> 'Figure2'
  figure3.py (COSMIC/GENIE) -> 'Figure3'
  figure4.py (directional)  -> 'Figure4'
  figure5_6.py (gated)      -> 'Figure5'
  figure5_6.py (candidates) -> 'Figure6'

Current state after previous round:
  figure1.py -> 'Figure6'
  figure2.py -> 'Figure1'
  figure3.py -> 'Figure2'
  figure4.py -> 'Figure3'
  figure5_6.py -> 'Figure4' and 'Figure5'

So we need:
  figure1.py: 'Figure6' -> 'Figure1'
  figure2.py: 'Figure1' -> 'Figure2'
  figure3.py: 'Figure2' -> 'Figure3'
  figure4.py: 'Figure3' -> 'Figure4'
  figure5_6.py: 'Figure4' -> 'Figure5', 'Figure5' -> 'Figure6'
"""
import re
from pathlib import Path

WORK = Path('/Users/huangjianhuang/.trae-cn/work/6a357539df153c1744bc4326/natcomm_v17')

# figure1.py: 'Figure6' -> '@@F6@@' -> 'Figure1'
# figure2.py: 'Figure1' -> '@@F1@@' -> 'Figure2'
# etc.

scripts_updates = [
    ('nature_v17_figure1.py', {'Figure6': 'Figure1'}),
    ('nature_v17_figure2.py', {'Figure1': 'Figure2'}),
    ('nature_v17_figure3.py', {'Figure2': 'Figure3'}),
    ('nature_v17_figure4.py', {'Figure3': 'Figure4'}),
    ('nature_v17_figure5_6.py', {'Figure4': 'Figure5', 'Figure5': 'Figure6'}),
]

for script_name, mapping in scripts_updates:
    p = WORK / script_name
    text = p.read_text()
    
    # Use placeholders to avoid chain collisions
    # Reverse sort by key length to avoid partial matches
    for old_stem in sorted(mapping.keys(), key=len, reverse=True):
        placeholder = f'@@{old_stem}@@'
        text = text.replace(f"'{old_stem}'", f"'{placeholder}'")
    
    for old_stem, new_stem in mapping.items():
        placeholder = f'@@{old_stem}@@'
        text = text.replace(f"'{placeholder}'", f"'{new_stem}'")
    
    p.write_text(text)
    print(f"  Updated {script_name}")

# Verify
for script_name, _ in scripts_updates:
    p = WORK / script_name
    text = p.read_text()
    print(f"\n{script_name}:")
    for n in range(1, 7):
        c = text.count(f"'Figure{n}'")
        if c > 0:
            print(f"  'Figure{n}': {c} times")
