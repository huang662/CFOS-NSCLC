# Repository Upload Scope

This repository upload is intentionally limited to the code and configuration
required to reproduce the CFOS-NSCLC analysis workflow and manuscript figures.

Included:
- `README.md`
- `config/`
- `env/`
- `docs/`
- `scripts/`
- manuscript-generation code under `results/manuscript/*.py`

Excluded:
- raw and intermediate datasets under `data/`
- large derived result tables
- rendered figures and panel assets
- local tool source trees under `tools/`

The exclusion is deliberate so the GitHub repository remains lightweight and
shareable at submission time.
