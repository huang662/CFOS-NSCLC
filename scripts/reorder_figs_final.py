"""Final reorder: Remove Fig from Introduction, renumber all figures.

New order (strict 1-6 in Results):
  Fig. 1 = Framework overview (was Fig. 6) — moved to Results start
  Fig. 2 = Architecture constraint (was Fig. 1)
  Fig. 3 = COSMIC/GENIE validation (was Fig. 2)
  Fig. 4 = Directional biological (was Fig. 3)
  Fig. 5 = Gated ranking/robustness (was Fig. 4)
  Fig. 6 = Candidate landscape/FAM (was Fig. 5)

Mapping: 6->1, 1->2, 2->3, 3->4, 4->5, 5->6
"""
import re
from pathlib import Path

MD = Path('/Users/huangjianhuang/Desktop/非小细胞肺癌/cfos-nsclc/results/manuscript/natcomm_v17_supplementary/cfos_nsclc_v17_natcomm_en.md')
text = MD.read_text()

# Step 1: Remove Fig. 6 from Introduction (L28)
old_intro = "We test this hypothesis by developing CFOS-NSCLC, an open-data framework that decomposes candidate fusion events into structural architecture components and quantifies their discriminative power against independent validation endpoints (Fig. 6)."
new_intro = "We test this hypothesis by developing CFOS-NSCLC, an open-data framework that decomposes candidate fusion events into structural architecture components and quantifies their discriminative power against independent validation endpoints."
text = text.replace(old_intro, new_intro)

# Step 2: Replace all Fig. references with placeholders (reverse order to avoid chain collisions)
# Current: 1, 2, 3, 4, 5, 6
# Target:  2, 3, 4, 5, 6, 1
# So: 1->2, 2->3, 3->4, 4->5, 5->6, 6->1

# Use placeholders
replacements = [
    (r'\bFig\. 6([a-f]?)\b', r'@@FIG6@@\1'),
    (r'\bFig\. 5([a-f]?)\b', r'@@FIG5@@\1'),
    (r'\bFig\. 4([a-f]?)\b', r'@@FIG4@@\1'),
    (r'\bFig\. 3([a-f]?)\b', r'@@FIG3@@\1'),
    (r'\bFig\. 2([a-f]?)\b', r'@@FIG2@@\1'),
    (r'\bFig\. 1([a-f]?)\b', r'@@FIG1@@\1'),
]

for pat, repl in replacements:
    text = re.sub(pat, repl, text)

# Now replace placeholders with new numbers
final_replacements = [
    (r'@@FIG6@@', r'Fig. 1'),
    (r'@@FIG5@@', r'Fig. 6'),
    (r'@@FIG4@@', r'Fig. 5'),
    (r'@@FIG3@@', r'Fig. 4'),
    (r'@@FIG2@@', r'Fig. 3'),
    (r'@@FIG1@@', r'Fig. 2'),
]

for pat, repl in final_replacements:
    text = re.sub(pat, repl, text)

MD.write_text(text)

# Verify
lines = text.split('\n')
print("Fig. references in manuscript (in order):")
for i, line in enumerate(lines):
    if line.startswith('## Figure Legends'):
        break
    matches = re.findall(r'Fig\.\s*\d+[a-f]?', line)
    for m in matches:
        print(f'  L{i+1}: {m}')
