"""Update manuscript Fig. references by reordering.

Reorder mapping (old -> new):
  Fig. 6 -> Fig. 5
  Fig. 5 -> Fig. 4
  Fig. 4 -> Fig. 3
  Fig. 3 -> Fig. 2
  Fig. 2 -> Fig. 1
  Fig. 1 -> Fig. 6

Use placeholders to avoid chain-replacement collisions.
"""
import re
from pathlib import Path

MD = Path('/Users/huangjianhuang/Desktop/非小细胞肺癌/cfos-nsclc/results/manuscript/natcomm_v17_supplementary/cfos_nsclc_v17_natcomm_en.md')

text = MD.read_text()

# Use placeholders to avoid chain conflicts
mapping = [
    (r'Fig\. 6([a-f]?)', r'@@FIG6@@\1'),
    (r'Fig\. 5([a-f]?)', r'@@FIG5@@\1'),
    (r'Fig\. 4([a-f]?)', r'@@FIG4@@\1'),
    (r'Fig\. 3([a-f]?)', r'@@FIG3@@\1'),
    (r'Fig\. 2([a-f]?)', r'@@FIG2@@\1'),
    (r'Fig\. 1([a-f]?)', r'@@FIG1@@\1'),
]
final_mapping = [
    (r'@@FIG6@@', r'Fig. 5'),
    (r'@@FIG5@@', r'Fig. 4'),
    (r'@@FIG4@@', r'Fig. 3'),
    (r'@@FIG3@@', r'Fig. 2'),
    (r'@@FIG2@@', r'Fig. 1'),
    (r'@@FIG1@@', r'Fig. 6'),
]

for pat, repl in mapping:
    text = re.sub(pat, repl, text)
for pat, repl in final_mapping:
    text = re.sub(pat, repl, text)

MD.write_text(text)

# Count occurrences after replacement
from collections import Counter
c = Counter(re.findall(r'Fig\. [0-9][a-f]?', text))
print("Fig. references after replacement:")
for k, v in sorted(c.items()):
    print(f"  {k}: {v}")
