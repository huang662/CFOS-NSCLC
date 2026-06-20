"""Reorder Figure Legends to: Fig. 1, 2, 3, 4, 5, 6, then Table 1, then Figs S1-S7, then Tables S1-S12."""
import re
from pathlib import Path

MD = Path('/Users/huangjianhuang/Desktop/非小细胞肺癌/cfos-nsclc/results/manuscript/natcomm_v17_supplementary/cfos_nsclc_v17_natcomm_en.md')
text = MD.read_text()
lines = text.split('\n')

# Find Figure Legends section
start = None
for i, line in enumerate(lines):
    if line.strip() == '## Figure Legends':
        start = i + 1
        break

if start is None:
    raise SystemExit("Figure Legends not found")

# Section ends at end of file (or next ## section)
# Collect every block that starts with **Fig. N | or **Table N |
blocks = {}  # key like '1', '2', '6', 'S1', 'T1' -> list of lines
order = []  # preserve discovery order

i = start
current_key = None
buffer = []
while i < len(lines):
    line = lines[i]
    m = re.match(r'\*\*(Fig|Table)\. (S?\d+) \|', line)
    if m:
        if current_key is not None:
            blocks[current_key] = buffer
        kind = m.group(1)
        num = m.group(2)
        current_key = (kind, num)
        buffer = [line]
        if current_key not in order:
            order.append(current_key)
    elif current_key is not None:
        # Section break?
        if line.startswith('## '):
            blocks[current_key] = buffer
            current_key = None
            break
        buffer.append(line)
    i += 1
if current_key is not None:
    blocks[current_key] = buffer

print(f"Found: {order}")

# Build new order
main_figs = [k for k in order if k[0] == 'Fig' and not k[1].startswith('S')]
main_tables = [k for k in order if k[0] == 'Table' and not k[1].startswith('S')]
supp_figs = [k for k in order if k[0] == 'Fig' and k[1].startswith('S')]
supp_tables = [k for k in order if k[0] == 'Table' and k[1].startswith('S')]

# Sort numerically
def sort_key(k):
    n = k[1]
    if n.startswith('S'):
        return int(n[1:])
    return int(n)

main_figs.sort(key=sort_key)
main_tables.sort(key=sort_key)
supp_figs.sort(key=sort_key)
supp_tables.sort(key=sort_key)

new_order = main_figs + main_tables + supp_figs + supp_tables

# Reconstruct
new_lines = lines[:start]
for k in new_order:
    new_lines.extend(blocks[k])

# Append any trailing content after the legends section
new_lines.extend(lines[i:])

MD.write_text('\n'.join(new_lines))
print("Done. New order:")
for k in new_order:
    print(f"  {k[0]}.{k[1]}")
