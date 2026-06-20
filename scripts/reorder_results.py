"""Reorder Results sections so Fig. 4 panels are cited in a-b-c-d-e-f order.

Current order:
  L62: Fig. 4a (top-k) - Architecture-gated ranking performance
  L68: Fig. 4c (circularity) - Robustness and circularity
  L70: Fig. 4d, 4e, 4f (robustness/sensitivity/ablation) - Robustness
  L74: Fig. 4b (atlas expansion) - Atlas expansion

Target order:
  L62: Fig. 4a (top-k)
  L64: Fig. 4b (atlas expansion) - move this section up
  L68: Fig. 4c (circularity)
  L70: Fig. 4d, 4e, 4f (robustness)
"""
from pathlib import Path

MD = Path('/Users/huangjianhuang/Desktop/非小细胞肺癌/cfos-nsclc/results/manuscript/natcomm_v17_supplementary/cfos_nsclc_v17_natcomm_en.md')
text = MD.read_text()

# Find the three sections
sections = text.split('\n### ')

# Find indices
for i, s in enumerate(sections):
    if s.startswith('Architecture-gated ranking performance'):
        idx_arch = i
    elif s.startswith('Robustness and circularity'):
        idx_rob = i
    elif s.startswith('Atlas expansion and external validation simulation'):
        idx_atlas = i

print(f"Found sections at indices: arch={idx_arch}, robust={idx_rob}, atlas={idx_atlas}")

# Reorder: arch, atlas, robust
new_sections = sections[:idx_arch+1]  # everything before and including arch
new_sections.append(sections[idx_atlas])  # atlas expansion
new_sections.append(sections[idx_rob])  # robustness

# Add remaining sections (FAM, Discussion, etc.)
for i in range(idx_arch+1, len(sections)):
    if i not in (idx_rob, idx_atlas):
        new_sections.append(sections[i])

new_text = '\n### '.join(new_sections)
MD.write_text(new_text)
print("Sections reordered: Architecture-gated -> Atlas expansion -> Robustness")
