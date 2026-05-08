#!/usr/bin/env bash
set -euo pipefail

if command -v conda >/dev/null 2>&1; then
  conda create -y -n cfos-fusion -c conda-forge -c bioconda \
    sra-tools star samtools arriba jq pigz
  echo "Created conda env: cfos-fusion"
  echo "Next: conda activate cfos-fusion"
else
  echo "Conda not found. Please install Miniconda/Mambaforge first." >&2
  exit 1
fi
