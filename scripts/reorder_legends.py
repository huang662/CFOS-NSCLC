"""Reorder Figure Legends section to be 1, 2, 3, 4, 5, 6 in order.

Currently: Fig. 6, Fig. 1, Fig. 2, Fig. 3, Fig. 4, Fig. 5
Target:    Fig. 1, Fig. 2, Fig. 3, Fig. 4, Fig. 5, Fig. 6
"""
import re
from pathlib import Path

MD = Path('/Users/huangjianhuang/Desktop/非小细胞肺癌/cfos-nsclc/results/manuscript/natcomm_v17_supplementary/cfos_nsclc_v17_natcomm_en.md')

text = MD.read_text()
lines = text.split('\n')

# Find the "## Figure Legends" section
start = None
for i, line in enumerate(lines):
    if line.strip() == '## Figure Legends':
        start = i + 1
        break

if start is None:
    print("Figure Legends section not found")
    raise SystemExit(1)

# Collect lines until next section (## or end)
end = start
while end < len(lines):
    if lines[end].startswith('## ') and not lines[end].startswith('## Figure'):
        break
    if lines[end].startswith('**Fig. ') and end > start:
        break  # next figure legend starts
    end += 1

# Simpler approach: find all "**Fig. N |" lines and gather until next ## or end
fig_lines = {}  # n -> list of lines for that figure
i = start
current_n = None
buffer = []
while i < len(lines):
    line = lines[i]
    # Section break?
    if line.startswith('## ') and i != start - 1 and current_n is None and not line.startswith('## Figure'):
        break
    m = re.match(r'\*\*Fig\. (\d+) \|', line)
    if m:
        # Save previous
        if current_n is not None:
            fig_lines[current_n] = buffer
        current_n = int(m.group(1))
        buffer = [line]
    elif current_n is not None:
        # next section break
        if line.startswith('## '):
            fig_lines[current_n] = buffer
            current_n = None
            break
        buffer.append(line)
    i += 1
if current_n is not None:
    fig_lines[current_n] = buffer

print(f"Found figure legends: {sorted(fig_lines.keys())}")

# Reorder 1..6
ordered = []
for n in sorted(fig_lines.keys()):
    ordered.append(fig_lines[n])

# Reconstruct: take everything before start, then ordered figures, then rest
new_lines = lines[:start] + []
for fig in ordered:
    new_lines.extend(fig)

# Find where to stop (the rest after legends)
# We already consumed up to current_n end
rest_idx = i  # where we stopped
new_lines.extend(lines[rest_idx:])

# Remove leading blank lines if any
while new_lines and new_lines[start].strip() == '':
    del new_lines[start]

MD.write_text('\n'.join(new_lines))
print("Reordered Figure Legends")
