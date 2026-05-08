# CFOS-NSCLC

Context-aware Fusion Oncogenicity Scoring for NSCLC (CFOS-NSCLC): a fully open, reproducible and interpretable framework for architecture-aware prioritization of oncogenic gene fusions in NSCLC.

## Quick start

1. Create environment
```bash
conda env create -f env/environment.yml
conda activate cfos-nsclc
```

2. Download open datasets and metadata
```bash
bash scripts/download_all.sh config/data_sources.yaml
python scripts/fetch_gse40419_runs.py
MAX_RUNS=2 bash scripts/download_gse40419_fastq.sh
```

3. Optional manual export handoff for restricted endpoints
```bash
# put downloaded TumorFusions/ChimerDB/DepMap files into data/manual_drop/
python scripts/adopt_manual_exports.py
python scripts/integrate_external_features.py
```

4. Build fusion atlas (requires RNA-seq FASTQ/BAM and tools installed)
```bash
python scripts/build_fusion_atlas.py --config config/data_sources.yaml
```

5. Build CFOS features and train model
```bash
python scripts/build_cfos_features.py --config config/data_sources.yaml
python scripts/train_cfos_model.py --features results/tables/cfos_features.tsv
```

6. Run validation and make figures
```bash
python scripts/validate_cfos.py
python scripts/make_figures.py
```

## Project layout

- `config/`: source URLs and thresholds
- `scripts/`: executable pipeline scripts
- `data/raw/`: downloaded datasets
- `data/processed/`: harmonized inputs
- `results/tables/`: atlas, features, rankings
- `results/models/`: trained models and SHAP outputs
- `results/figures/`: publication-ready plots

## Notes

- All downloads are open resources.
- Some providers can change URLs; update `config/data_sources.yaml` if needed.
- Fusion calling tools (STAR-Fusion/Arriba/FusionCatcher/JAFFA) should be pre-installed or containerized.
