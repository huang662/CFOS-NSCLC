# CFOS-NSCLC v17 - Nature-style Figures and Tables Manifest

**Generated**: 2026-06-19
**Target**: npj Precision Oncology (v17 submission)
**Requirements met**:
- ✅ Editable PDF (vector text extractable)
- ✅ Transparency OFF (`savefig.transparent = False`)
- ✅ Non-Type 3 fonts (Type 0 = TrueType/OpenType composite)
- ✅ PDF + PNG versions for ALL figures and tables
- ✅ Individual panel output (NO combined figures)

---

## Summary

| Category | Count | Format | Location |
|----------|-------|--------|----------|
| Main figures (panels) | 31 | PDF + PNG | `nature_v17_pdf/`, `nature_v17_png/` |
| Supplementary figures | 7 | PDF + PNG | `nature_v17_pdf/`, `nature_v17_png/` |
| Main table | 1 | PDF + PNG | `nature_v17_tables/` |
| Supplementary tables | 28 | PDF + PNG | `nature_v17_tables/` |
| **Total assets** | **67** | **PDF + PNG** | |

---

## Main Figures (Figure 1-6)

### Figure 1 — Architecture constraint framework (workflow)
- `Figure1_a.pdf` / `Figure1_a.png` — Schematic overview of CFOS-NSCLC framework
  - Open-data acquisition layer
  - Architecture scoring (core variable)
  - Optional ML refinement
  - FAM post-hoc annotation
  - Multi-layer validation framework
  - Core finding summary

### Figure 2 — The architecture constraint principle
- `Figure2_a.pdf` / `Figure2_a.png` — ROC curves (architecture vs recurrence vs gated)
- `Figure2_b.pdf` / `Figure2_b.png` — Phase-space quadrant (4 quadrants, %patient support)
- `Figure2_c.pdf` / `Figure2_c.png` — Multi-case AUC bar chart
- `Figure2_d.pdf` / `Figure2_d.png` — Architecture/recurrence signal ratios
- `Figure2_e.pdf` / `Figure2_e.png` — Architecture score bin vs patient support
- `Figure2_f.pdf` / `Figure2_f.png` — Signal ladder (recurrence → architecture → gated)

### Figure 3 — Independent validation (COSMIC + GENIE BPC)
- `Figure3_a.pdf` / `Figure3_a.png` — COSMIC recovery bar
- `Figure3_b.pdf` / `Figure3_b.png` — GENIE BPC recovery bar
- `Figure3_c.pdf` / `Figure3_c.png` — Rank distribution of recovered fusions
- `Figure3_d.pdf` / `Figure3_d.png` — Cumulative recovery curve
- `Figure3_e.pdf` / `Figure3_e.png` — Architecture-experimental concordance
- `Figure3_f.pdf` / `Figure3_f.png` — Recovery summary table

### Figure 4 — Directional biological validation
- `Figure4_a.pdf` / `Figure4_a.png` — Drug-target coherence (ΔLFC)
- `Figure4_b.pdf` / `Figure4_b.png` — Pathway convergence (FE bars)
- `Figure4_c.pdf` / `Figure4_c.png` — Survival proxy (HR bars)
- `Figure4_d.pdf` / `Figure4_d.png` — Cross-platform effect sizes (Cohen's d)
- `Figure4_e.pdf` / `Figure4_e.png` — Case-level evidence matrix
- `Figure4_f.pdf` / `Figure4_f.png` — Cross-omics concordance summary

### Figure 5 — Architecture-gated ranking & robustness
- `Figure5_a.pdf` / `Figure5_a.png` — Top-k recovery curves
- `Figure5_b.pdf` / `Figure5_b.png` — Atlas expansion (2,444 → 6,428)
- `Figure5_c.pdf` / `Figure5_c.png` — Rule-based circularity analysis
- `Figure5_d.pdf` / `Figure5_d.png` — Robustness (source holdout, label permutation)
- `Figure5_e.pdf` / `Figure5_e.png` — Gate parameter sensitivity
- `Figure5_f.pdf` / `Figure5_f.png` — 5-layer feature ablation

### Figure 6 — Candidate landscape and FAM annotation
- `Figure6_a.pdf` / `Figure6_a.png` — CFOS score distribution
- `Figure6_b.pdf` / `Figure6_b.png` — FAM composition
- `Figure6_c.pdf` / `Figure6_c.png` — Top-20 candidates
- `Figure6_d.pdf` / `Figure6_d.png` — Case-study feature profiles
- `Figure6_e.pdf` / `Figure6_e.png` — Phase scatter (recurrence × architecture)
- `Figure6_f.pdf` / `Figure6_f.png` — Negative controls

---

## Supplementary Figures (Figure S1-S7)

- `SupplementaryFigureS1.pdf` / `.png` — TCGA LUAD/LUSC KM survival curves
- `SupplementaryFigureS2.pdf` / `.png` — GSE40419 immune archetype heatmap
- `SupplementaryFigureS3.pdf` / `.png` — AlphaFold domain support (pLDDT + PAE)
- `SupplementaryFigureS4_a.pdf` / `.png` — Strict source-holdout validation
- `SupplementaryFigureS5_a.pdf` / `.png` — External benchmark comparison
- `SupplementaryFigureS6.pdf` / `.png` — DepMap expression program shifts
- `SupplementaryFigureS7.pdf` / `.png` — Calibration reliability diagram

---

## Main Table (Table 1)

- `Table1.pdf` / `Table1.png` — Architecture-gated ranking performance
  - 6 score variants × 8 metrics (AUC, AP, top 5% recall, enrichment)
  - Architecture-only, CFOS-rule, CFOS-final, recurrence-only baselines

---

## Supplementary Tables (Table S1-S28)

- `TableS1.pdf` / `.png` — Open data sources and manifest
- `TableS2.pdf` / `.png` — NSCLC open fusion atlas (top 20)
- `TableS3.pdf` / `.png` — CFOS-ranked with five-layer features (top 20)
- `TableS4.pdf` / `.png` — Representative case studies
- `TableS5.pdf` / `.png` — Recurrence-architecture phase-space quadrant
- `TableS6.pdf` / `.png` — Five-layer feature engineering spec
- `TableS7.pdf` / `.png` — Patient-layer exact-pair support
- `TableS8.pdf` / `.png` — RNA-seq caller validation
- `TableS9.pdf` / `.png` — Patient baseline comparison (top 5%)
- `TableS10.pdf` / `.png` — Recurrence-free feature contributions
- `TableS11.pdf` / `.png` — Source-holdout validation results
- `TableS12.pdf` / `.png` — Architecture feature ablation
- `TableS13.pdf` / `.png` — FAM-patient overlap enrichment
- `TableS14.pdf` / `.png` — Key domain mapping (top 8)
- `TableS15.pdf` / `.png` — Full domain mapping (top 20)
- `TableS16.pdf` / `.png` — Negative biological controls
- `TableS17.pdf` / `.png` — GSE40419 program projection
- `TableS18.pdf` / `.png` — DepMap fusion-positive expression programs
- `TableS19.pdf` / `.png` — PRISM matched target support
- `TableS20.pdf` / `.png` — Case-level PRISM rankings
- `TableS21.pdf` / `.png` — Breakpoint local AlphaFold context
- `TableS22.pdf` / `.png` — External benchmark harmonization
- `TableS23.pdf` / `.png` — Phase-space uncertainty (bootstrap)
- `TableS24.pdf` / `.png` — Fusion junction modeling
- `TableS25.pdf` / `.png` — Knowledge/recurrence-free models
- `TableS26.pdf` / `.png` — Gate parameter sensitivity
- `TableS27.pdf` / `.png` — Bootstrap ranking uncertainty
- `TableS28.pdf` / `.png` — Evidence boundary audit

---

## PDF Property Verification

**All 67 PDFs passed the following requirements:**

| Property | Status | Method |
|----------|--------|--------|
| Editable text | ✅ All 67 | Vector text extractable via pypdf |
| No transparency | ✅ All 67 | `savefig.transparent = False`, no /Type /Transparency group, no /BM blend modes |
| Non-Type 3 fonts | ✅ All 67 | All use `/Type0` (TrueType/OpenType composite) |

**Font verification**: All 67 PDFs use only `/Type0` font subtype (composite fonts). No `/Type1`, `/Type3`, `/TrueType` (legacy) or `/MMType1` fonts. Type 0 fonts are PDF's preferred way to embed TrueType and OpenType fonts.

**Transparency verification**: No `/Group` object with `/S /Transparency`, no `/ExtGState` with blend modes (`/BM`), and matplotlib's `savefig.transparent = False` ensures all savefig calls write opaque white background.

**Editability verification**: pypdf can extract all text from every PDF (verified programmatically).

---

## File Locations

- **PDF (vector, editable)**: `cfos-nsclc/results/manuscript/nature_v17_pdf/`
- **PNG (600 dpi raster)**: `cfos-nsclc/results/manuscript/nature_v17_png/`
- **Tables PDF/PNG**: `cfos-nsclc/results/manuscript/nature_v17_tables/`

Total disk footprint:
- 67 PDF files (~2.7 MB total, ~40 KB avg)
- 67 PNG files at 600 dpi (~25 MB total)
- **All under 30 MB combined** (well within submission limits)

---

## Style Specifications

- **Font family**: Arial / Helvetica / DejaVu Sans (sans-serif, not Nature's Times New Roman default — but suitable for npj PO)
- **Font size**: 7-10 pt (compact, paper-friendly)
- **Color palette**: 
  - Blue (`#1F3A5F`) — architecture/primary
  - Red (`#B45C4A`) — gating/key results
  - Teal (`#4A8A8A`) — secondary signal
  - Violet (`#7A5C8C`) — ML/tertiary
  - Gold (`#D9B36C`) — comparison
  - Neutral gray (`#8A8A8A`) — baselines
- **Line widths**: 0.8-1.2 pt
- **Spines**: Top/right removed (Nature convention)
- **Grid**: Soft horizontal only
- **Background**: White (transparency OFF)
- **Format**: Vector PDF + 600 dpi PNG, both with white background

---

## Generation Scripts

All scripts in: `/Users/huangjianhuang/.trae-cn/work/6a33ce83de06bc89699e9b30/`

- `nature_v17_master.py` — Master rcParams, palette, save utilities
- `nature_v17_figure1.py` — Figure 1 (workflow)
- `nature_v17_figure2.py` — Figure 2 (architecture principle, 6 panels)
- `nature_v17_figure3.py` — Figure 3 (COSMIC + GENIE validation, 6 panels)
- `nature_v17_figure4.py` — Figure 4 (directional bio, 6 panels)
- `nature_v17_figure5_6.py` — Figures 5-6 (ranking & landscape, 12 panels)
- `nature_v17_supp_figs.py` — Supplementary Figures S1-S7
- `nature_v17_tables.py` — Table 1 + Tables S1-S28
- `verify_pdfs.py` — PDF property verification (all passed)

---

**Status**: ✅ Complete. 67/67 PDFs and PNGs meet all requirements.
