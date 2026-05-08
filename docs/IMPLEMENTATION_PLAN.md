# CFOS-NSCLC implementation notes

## What is implemented now

- Open-data download pipeline with retry/resume (`scripts/download_all.sh`)
- Variable-source metadata probing for TumorFusions/ChimerDB/DepMap (`scripts/fetch_variable_sources.py`)
- Fusion atlas table schema (`scripts/build_fusion_atlas.py`)
- CFOS feature engineering (`scripts/build_cfos_features.py`)
- CFOS model training and ranking (`scripts/train_cfos_model.py`)
- Validation summary + basic figures

## What still needs raw sequencing processing

To fully execute Step 1 (fusion calling), add FASTQ/BAM processing wrappers for:
- STAR-Fusion
- Arriba
- (optional) FusionCatcher and JAFFA

Expected per-sample outputs to ingest into atlas:
- Fusion name, breakpoints, in-frame status, junction/spanning counts
- Caller support count
- Domain-retention annotations (e.g., PFAM/InterPro mapping)

## Recommended next script additions

- `scripts/run_arriba.sh`
- `scripts/run_star_fusion.sh`
- `scripts/harmonize_callers.py`
- `scripts/annotate_domains.py`
- `scripts/build_fam_classes.py`

## FAM classes to output

1. Promoter hijacking fusion
2. Dimerization-driven kinase fusion
3. Domain-truncation fusion
4. Ligand-retaining secreted fusion
5. Likely passenger/read-through fusion
