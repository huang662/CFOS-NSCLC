"""Fix the mapping table - update 'main manuscript citation' column."""
import re
from pathlib import Path

MAP = Path('/Users/huangjianhuang/Desktop/非小细胞肺癌/cfos-nsclc/results/manuscript/natcomm_v17_supplementary/FIGURE_TABLE_MANUSCRIPT_MAPPING.md')
text = MAP.read_text()

# Table rows
replacements = [
    ('| **Fig. 1** | 架构约束原理 | 6 (a-f) | Results §1, Fig. 2a-f |',
     '| **Fig. 1** | 架构约束原理 | 6 (a-f) | Results §1, Fig. 1a-f |'),
    ('| **Fig. 2** | 独立验证 (COSMIC + GENIE BPC) | 6 (a-f) | Results §2, Fig. 3a-f |',
     '| **Fig. 2** | 独立验证 (COSMIC + GENIE BPC) | 6 (a-f) | Results §2, Fig. 2a-f |'),
    ('| **Fig. 3** | 方向性生物学验证 | 6 (a-f) | Results §3, Fig. 4a-f |',
     '| **Fig. 3** | 方向性生物学验证 | 6 (a-f) | Results §3, Fig. 3a-f |'),
    ('| **Fig. 4** | 架构门控排名表现与稳健性 | 6 (a-f) | Results §4-5, Fig. 5a-f |',
     '| **Fig. 4** | 架构门控排名表现与稳健性 | 6 (a-f) | Results §4-5, Fig. 4a-f |'),
    ('| **Fig. 5** | 候选景观与 FAM 注释 | 6 (a-f) | Results §6-7, Fig. 6a-f |',
     '| **Fig. 5** | 候选景观与 FAM 注释 | 6 (a-f) | Results §6-7, Fig. 5a-f |'),
    # Integrity check section
    ('- ✅ Fig. 2a-f (6 面板) ↔ Results §1 架构约束原理',
     '- ✅ Fig. 1a-f (6 面板) ↔ Results §1 架构约束原理'),
    ('- ✅ Fig. 3a-f (6 面板) ↔ Results §2 独立验证',
     '- ✅ Fig. 2a-f (6 面板) ↔ Results §2 独立验证'),
    ('- ✅ Fig. 4a-f (6 面板) ↔ Results §3 方向性生物学验证',
     '- ✅ Fig. 3a-f (6 面板) ↔ Results §3 方向性生物学验证'),
    ('- ✅ Fig. 5a-f (6 面板) ↔ Results §4-5 门控与稳健性',
     '- ✅ Fig. 4a-f (6 面板) ↔ Results §4-5 门控与稳健性'),
    ('- ✅ Fig. 6a-f (6 面板) ↔ Results §6-7 候选景观与 FAM',
     '- ✅ Fig. 5a-f (6 面板) ↔ Results §6-7 候选景观与 FAM'),
    ('- ✅ Fig. 6 (1 面板) ↔ Introduction 第 X 段',
     '- ✅ Fig. 6 (1 面板) ↔ Figure Legends 概览'),
]

for old, new in replacements:
    if old in text:
        text = text.replace(old, new)
    else:
        print(f"WARN: pattern not found: {old[:60]}")

# Reorder main figures table rows: 1, 2, 3, 4, 5, 6
# They are already in numeric order after replacement.

MAP.write_text(text)
print("Mapping table fixed.")
