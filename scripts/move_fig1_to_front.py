"""Move Fig. 1 legend to the front of Figure Legends section."""
from pathlib import Path

MD = Path('/Users/huangjianhuang/Desktop/非小细胞肺癌/cfos-nsclc/results/manuscript/natcomm_v17_supplementary/cfos_nsclc_v17_natcomm_en.md')
text = MD.read_text()

# Find the Fig. 1 legend line
fig1_line = "**Fig. 1 | Architecture constraint framework overview.** Schematic of CFOS-NSCLC, illustrating the architecture constraint principle. The framework comprises four components: an open-data acquisition layer (DepMap 24Q2, GSE40419, FusionGDB TCGA LUAD/LUSC, CIViC, DGIdb, COSMIC, GENIE BPC); a deterministic architecture scoring component (reading-frame status, 3′ kinase-domain retention, 5′ dimerization support) forming the core variable; an optional ML refinement layer providing marginal ΔAUC=0.009; and a FAM post-hoc mechanistic annotation layer for interpretability. Multi-layer validation includes TCGA concordance, COSMIC and GENIE BPC cross-validation, drug-target coherence (PRISM), pathway convergence, and survival proxy."

# Find the "## Figure Legends" line and the first Fig. 2 legend line
lines = text.split('\n')
fig1_idx = None
fig_legends_idx = None

for i, line in enumerate(lines):
    if line.strip() == '## Figure Legends':
        fig_legends_idx = i
    if fig1_line in line:
        fig1_idx = i

if fig1_idx is None or fig_legends_idx is None:
    print(f"ERROR: fig1_idx={fig1_idx}, fig_legends_idx={fig_legends_idx}")
    raise SystemExit(1)

print(f"Fig. 1 at line {fig1_idx+1}, Figure Legends at line {fig_legends_idx+1}")

# Remove Fig. 1 from current position
fig1_content = lines[fig1_idx]
del lines[fig1_idx]

# Also remove the blank line before it if present
if fig1_idx > 0 and lines[fig1_idx-1].strip() == '':
    del lines[fig1_idx-1]
    fig1_idx -= 1

# Insert Fig. 1 right after "## Figure Legends"
insert_pos = fig_legends_idx + 1
lines.insert(insert_pos, '')
lines.insert(insert_pos + 1, fig1_content)

MD.write_text('\n'.join(lines))
print("Fig. 1 moved to front of Figure Legends.")
