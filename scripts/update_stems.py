"""Update stem strings in figure scripts. Actual pattern is 'Figure2' (no underscore)."""
import re
from pathlib import Path

WORK = Path('/Users/huangjianhuang/.trae-cn/work/6a357539df153c1744bc4326/natcomm_v17')

# Step 1: placeholders
PLACEHOLDER_MAP = [
    (r"'Figure1'", r"'@@F1@@'"),
    (r"'Figure2'", r"'@@F2@@'"),
    (r"'Figure3'", r"'@@F3@@'"),
    (r"'Figure4'", r"'@@F4@@'"),
    (r"'Figure5'", r"'@@F5@@'"),
    (r"'Figure6'", r"'@@F6@@'"),
]
FINAL_MAP = [
    (r"'@@F1@@'", r"'Figure6'"),
    (r"'@@F2@@'", r"'Figure1'"),
    (r"'@@F3@@'", r"'Figure2'"),
    (r"'@@F4@@'", r"'Figure3'"),
    (r"'@@F5@@'", r"'Figure4'"),
    (r"'@@F6@@'", r"'Figure5'"),
]

scripts = [
    'nature_v17_figure1.py',
    'nature_v17_figure2.py',
    'nature_v17_figure3.py',
    'nature_v17_figure4.py',
    'nature_v17_figure5_6.py',
]

for s in scripts:
    p = WORK / s
    text = p.read_text()
    original = text
    for pat, repl in PLACEHOLDER_MAP:
        text = re.sub(pat, repl, text)
    for pat, repl in FINAL_MAP:
        text = re.sub(pat, repl, text)
    if text != original:
        p.write_text(text)
        print(f"  updated {s}")
    else:
        print(f"  no change: {s}")

# Print the new stem counts
for s in scripts:
    p = WORK / s
    text = p.read_text()
    counts = {}
    for n in range(1, 7):
        c = text.count(f"'Figure{n}'")
        counts[f"'Figure{n}'"] = c
    print(f"\n{s}: {counts}")
