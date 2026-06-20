#!/usr/bin/env python3
"""
Generate Figure 7: Clinical deployment pathway for CFOS-NSCLC.
Illustrates: Patient sample → RNA-seq → Fusion calling → CFOS stratification →
Molecular Tumor Board (MTB) report prioritization → Functional validation / Therapy decision.

Outputs: results/figures/figure7_clinical_workflow.png (high-res, 300 dpi)
"""

import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.makedirs(os.path.join(ROOT, "results", "figures"), exist_ok=True)

# ── Color scheme ───────────────────────────────────────────────────────
COLORS = {
    "clinical": "#2E86AB",        # Blue — clinical workflow
    "bioinformatics": "#A23B72",  # Purple — bioinformatics
    "cfos": "#F18F01",            # Orange — CFOS core
    "decision": "#C73E1D",        # Red — decision/action
    "outcome": "#3B1F2B",        # Dark — outcome
    "background": "#F5F5F5",
    "arrow": "#555555",
    "text": "#222222",
    "white": "#FFFFFF",
}

# ── Set up figure ──────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(18, 10))
ax.set_xlim(0, 18)
ax.set_ylim(0, 10)
ax.axis("off")

# Title
ax.text(9, 9.5, "Figure 7. Clinical Deployment Pathway of CFOS-NSCLC in NSCLC Molecular Reporting",
        ha="center", va="center", fontsize=14, fontweight="bold", color=COLORS["text"])

# ── Helper: draw rounded box ───────────────────────────────────────────
def draw_box(ax, x, y, w, h, color, text, subtitle="", fontsize=10, text_color="white"):
    """Draw a rounded rectangle with text."""
    # Create darker edge color
    import matplotlib.colors as mcolors
    rgb = mcolors.to_rgb(color)
    dark_rgb = tuple(max(0, c - 0.2) for c in rgb)
    box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.15",
                         facecolor=color, edgecolor=dark_rgb, linewidth=1.5, alpha=0.9)
    ax.add_patch(box)
    if subtitle:
        ax.text(x + w/2, y + h*0.6, text, ha="center", va="center",
                fontsize=fontsize, fontweight="bold", color=text_color)
        ax.text(x + w/2, y + h*0.25, subtitle, ha="center", va="center",
                fontsize=fontsize-2, color=text_color, alpha=0.85)
    else:
        ax.text(x + w/2, y + h/2, text, ha="center", va="center",
                fontsize=fontsize, fontweight="bold", color=text_color)

def draw_arrow(ax, x1, y1, x2, y2, color=COLORS["arrow"], lw=2, style="simple"):
    """Draw arrow from (x1,y1) to (x2,y2)."""
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle="->", color=color, lw=lw,
                               connectionstyle="arc3,rad=0" if style=="curved" else None))

# ── Row 1: Clinical Sample ─────────────────────────────────────────────
box_h = 1.6
box_w = 2.8

# Step 1: Patient with NSCLC
x = 0.5
draw_box(ax, x, 7.5, box_w, box_h, COLORS["clinical"],
         "NSCLC Patient", "Tumor biopsy / Resection")
ax.text(x + box_w/2, 6.5, "Step 1", ha="center", fontsize=8, color=COLORS["clinical"], fontweight="bold")

# Arrow 1→2
draw_arrow(ax, x+box_w, 8.3, x+box_w+1.2, 8.3)

# Step 2: RNA-seq
x = 4.5
draw_box(ax, x, 7.5, box_w, box_h, COLORS["bioinformatics"],
         "RNA Sequencing", "Paired-end, polyA-enriched")
ax.text(x + box_w/2, 6.5, "Step 2", ha="center", fontsize=8, color=COLORS["bioinformatics"], fontweight="bold")

# Arrow 2→3
draw_arrow(ax, x+box_w, 8.3, x+box_w+1.2, 8.3)

# Step 3: Fusion Calling
x = 8.5
draw_box(ax, x, 7.5, box_w, box_h, COLORS["bioinformatics"],
         "Fusion Calling", "STAR-Fusion / Arriba / FusionCatcher")
ax.text(x + box_w/2, 6.5, "Step 3", ha="center", fontsize=8, color=COLORS["bioinformatics"], fontweight="bold")

# Arrow 3→4
draw_arrow(ax, x+box_w, 8.3, 14.2, 8.3)

# Step 4: CFOS Input
x = 12.2
draw_box(ax, x, 7.5, box_w, box_h, COLORS["cfos"],
         "CFOS-NSCLC Input", "Breakpoint + Fusion + Expression")
ax.text(x + box_w/2, 6.5, "Step 4", ha="center", fontsize=8, color=COLORS["cfos"], fontweight="bold")

# ── Row 2: CFOS Processing ─────────────────────────────────────────────
# Arrow down
draw_arrow(ax, 14.6, 7.5, 14.6, 5.8)

# CFOS Core box (large)
draw_box(ax, 5.5, 3.8, 7.2, 2.5, COLORS["cfos"],
         "CFOS-NSCLC Stratification Engine",
         "5-Layer Scoring → Architecture Gate → FAM Classification → Candidate Ranking")
ax.text(9.1, 3.0, "Core Processing", ha="center", fontsize=8, color=COLORS["cfos"], fontweight="bold")

# Output branches from CFOS (three arrows down)
# Left: Low priority
draw_arrow(ax, 7, 3.8, 2, 2.5, color="gray", lw=1.5)

# Center: Medium priority
draw_arrow(ax, 9.1, 3.8, 9.1, 2.5, color=COLORS["decision"], lw=1.5)

# Right: High priority
draw_arrow(ax, 11.5, 3.8, 15.5, 2.5, color=COLORS["decision"], lw=2.0)

# ── Row 3: Triage Output ───────────────────────────────────────────────
# Left: Deprioritize
draw_box(ax, 0.2, 1.5, 3.2, 1.3, "#888888",
         "FAM Class 5: Deprioritize",
         "Passenger / Read-through", fontsize=9)

# Center: Watch
draw_box(ax, 4.5, 1.5, 3.2, 1.3, COLORS["decision"],
         "FAM Class 3-4: Watch",
         "Structural support → review", fontsize=9)

# Right: Escalate
draw_box(ax, 9.0, 1.5, 3.2, 1.3, "darkred",
         "FAM Class 1-2: Escalate",
         "High-priority → MTB", fontsize=9, text_color=COLORS["white"])

# Rightmost: Action
draw_box(ax, 13.0, 1.5, 3.2, 1.3, "green",
         "Actionable Candidates",
         "Functional validation / Trial", fontsize=9, text_color=COLORS["white"])

# ── Bottom row: Parallel annotation ────────────────────────────────────
ax.text(9, 0.6, "↖ Deprioritized (likely passenger)   ← Monitor (structurally plausible, early-stage evidence)   → Escalate to MTB   → Functional validation / Clinical trial ↗",
        ha="center", va="center", fontsize=8.5, color=COLORS["text"], fontstyle="italic",
        bbox=dict(boxstyle="round,pad=0.3", facecolor=COLORS["background"], edgecolor="gray", alpha=0.7))

# ── Legend / annotation box ────────────────────────────────────────────
legend_x = 0.3
legend_y = 0.0
legends = [
    ("Clinical sample handling", COLORS["clinical"]),
    ("Bioinformatics processing", COLORS["bioinformatics"]),
    ("CFOS-NSCLC stratification", COLORS["cfos"]),
    ("Decision / triage", COLORS["decision"]),
]
for i, (label, color) in enumerate(legends):
    ax.add_patch(plt.Rectangle((legend_x + i*3.0, legend_y+0.15), 0.3, 0.2,
                 facecolor=color, edgecolor="gray", linewidth=0.5))
    ax.text(legend_x + i*3.0 + 0.4, legend_y+0.25, label, va="center",
            fontsize=7.5, color=COLORS["text"])

# ── Supporting evidence boxes (side panel) ─────────────────────────────
side_x = 16.2
side_w = 1.6
side_items = [
    ("Evidence\nLayers", ["Architecture", "Expression", "Tumor Context", "Dependency", "Knowledge"]),
]

for j, (title, items) in enumerate(side_items):
    y_top = 7.0 - j * 3.5
    ax.text(side_x + side_w/2, y_top + 1.0, title, ha="center", fontsize=8, fontweight="bold",
            color=COLORS["cfos"])
    for k, item in enumerate(items):
        yp = y_top + 0.5 - k * 1.0
        ax.add_patch(FancyBboxPatch((side_x, yp), side_w, 0.8, boxstyle="round,pad=0.05",
                     facecolor=COLORS["cfos"], alpha=0.15 + 0.1*k, edgecolor="gray", linewidth=0.5))
        ax.text(side_x + side_w/2, yp + 0.4, item, ha="center", va="center",
                fontsize=7, color=COLORS["text"])

# ── Save ────────────────────────────────────────────────────────────────
fig_path = os.path.join(ROOT, "results", "figures", "figure7_clinical_workflow.png")
fig.savefig(fig_path, dpi=300, bbox_inches="tight", facecolor="white")
plt.close()
print(f"Saved: {fig_path}")
print(f"Figure 7 clinical deployment workflow complete.")
