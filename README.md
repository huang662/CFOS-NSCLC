# CFOS-NSCLC

**Structural Architecture Constrains Oncogenic Fusion Selection in Non-Small Cell Lung Cancer**

Context-aware Fusion Oncogenicity Scoring for NSCLC (CFOS-NSCLC): a fully open, reproducible and interpretable framework for architecture-aware prioritization of oncogenic gene fusions in NSCLC.

## Overview

CFOS-NSCLC establishes the **architecture constraint principle**: most NSCLC fusion biology is not recurrence-driven but architecture-constrained. Using exclusively open data, the framework decomposes candidate fusion events into structural architecture components (reading-frame status, kinase-domain retention, 5' dimerization support) and quantifies their discriminative power against independent validation endpoints (TCGA, COSMIC, GENIE BPC).

### Key Findings

- Architecture alone achieves strong discriminative signal (AUC = 0.8285), whereas recurrence alone provides near-random signal (AUC = 0.5517)
- Architecture-to-recurrence signal ratio of 1.50x
- Multi-case architecture-driven discrimination approaches near-deterministic recovery (AUC = 0.941)
- Phase-space analysis: low-recurrence/high-architecture candidates carry 29.3% patient support vs 1.1% for high-recurrence/low-architecture (OR = 36.0, p = 1.52 x 10^-11)
- Validated across COSMIC (4/4 recovered, 100% architecture-positive) and GENIE BPC (3/3 recovered, 100% architecture-positive)
- Directional biological validation: drug-target coherence, pathway convergence, survival proxy

## Quick Start

### 1. Create environment

```bash
conda env create -f env/environment.yml
conda activate cfos-nsclc
```

### 2. Install dependencies

```bash
pip install -r requirements.txt
```

### 3. Download open datasets and metadata

```bash
bash scripts/download_all.sh config/data_sources.yaml
python scripts/fetch_gse40419_runs.py
MAX_RUNS=2 bash scripts/download_gse40419_fastq.sh
```

### 4. Optional manual export handoff for restricted endpoints

```bash
# Put downloaded TumorFusions/ChimerDB/DepMap files into data/manual_drop/
python scripts/adopt_manual_exports.py
python scripts/integrate_external_features.py
```

### 5. Build fusion atlas (requires RNA-seq FASTQ/BAM and tools installed)

```bash
python scripts/build_fusion_atlas.py --config config/data_sources.yaml
```

### 6. Build CFOS features and train model

```bash
python scripts/build_cfos_features.py --config config/data_sources.yaml
python scripts/train_cfos_model.py --features results/tables/cfos_features.tsv
```

### 7. Run validation and generate figures

```bash
python scripts/validate_cfos.py
python scripts/make_figures.py
```

## Project Layout

```
cfos-nsclc/
├── config/                  # Source URLs, thresholds, data source configuration
├── scripts/                 # Executable pipeline scripts
├── env/                     # Conda environment specification
├── docker/                  # Docker configuration for fusion calling tools
├── workflow/                 # External benchmark and structure modeling workflows
├── .github/workflows/       # CI/CD workflows
├── results/
│   ├── manuscript/          # Manuscript, figures, tables, supplementary materials
│   │   ├── natcomm_v17_pdf/     # Vector PDF figures (Nature Communications style)
│   │   ├── natcomm_v17_png/     # 600 dpi PNG figures
│   │   ├── natcomm_v17_tables/  # Main and supplementary tables (PDF + PNG + CSV)
│   │   └── natcomm_v17_supplementary/  # Supplementary materials package
│   ├── figures/             # Additional analysis figures
│   ├── tables/              # Analysis result tables
│   ├── models/              # Trained models (cfos_rf.joblib)
│   └── logs/                # Pipeline execution logs
├── data/
│   ├── external/            # Manual adoption manifest
│   └── manual_drop/         # Restricted-access data (not tracked in git)
├── nature_v17_master.py     # Master figure generation configuration
└── requirements.txt         # Python dependencies
```

## Manuscript and Figures

The repository includes the complete manuscript and all publication-ready figures:

- **Main Manuscript**: `results/manuscript/natcomm_v17_supplementary/cfos_nsclc_v17_natcomm_en.md`
- **Main Figures (Figure 1-6)**: `results/manuscript/natcomm_v17_pdf/` (vector PDF) and `natcomm_v17_png/` (600 dpi PNG)
- **Supplementary Figures (S1-S7)**: Same directories
- **Main Table (Table 1)**: `results/manuscript/natcomm_v17_tables/`
- **Supplementary Tables (S1-S12)**: `results/manuscript/natcomm_v17_tables/`
- **Supplementary Materials**: `results/manuscript/natcomm_v17_supplementary/`
- **Cover Letter**: `results/manuscript/natcomm_v17_supplementary/natcomm_cover_letter_v17.md`
- **References**: `results/manuscript/cfos_nsclc_references.bib`

All PDFs meet Nature Communications requirements: editable vector text, non-Type 3 fonts, no transparency.

## Notes

- All downloads use open resources (TCGA, FusionGDB, DepMap, ChimerDB, etc.)
- Some providers may change URLs; update `config/data_sources.yaml` if needed
- Fusion calling tools (STAR-Fusion/Arriba/FusionCatcher/JAFFA) should be pre-installed or containerized
- The framework is positioned as a research-use tool for post-calling candidate triage, not a clinical decision system

## Citation

If you use this framework, please cite:

```
[Author Names]. Structural Architecture Constrains Oncogenic Fusion Selection
in Non-Small Cell Lung Cancer. [Journal]. [Year].
```

## License

This project is released for academic and research use. See individual script headers for details.
