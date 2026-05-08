#!/usr/bin/env bash
set -euo pipefail
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT_DIR"

FASTQ_DIR="${1:-data/raw/geo/fastq/GSE40419}"
GENOME_LIB_DIR="${2:-data/external/ctat_genome_lib_build_dir}"
OUT_DIR="${3:-results/interim/star_fusion}"
THREADS="${THREADS:-8}"
CONTAINER="${STAR_FUSION_CONTAINER:-trinityctat/starfusion:1.13.1}"

mkdir -p "$OUT_DIR" results/logs

for r1 in "$FASTQ_DIR"/*_1.fastq.gz; do
  [[ -e "$r1" ]] || continue
  base="$(basename "$r1" _1.fastq.gz)"
  r2="$FASTQ_DIR/${base}_2.fastq.gz"
  [[ -f "$r2" ]] || { echo "Missing R2 for $base"; continue; }

  sample_out="$OUT_DIR/$base"
  mkdir -p "$sample_out"

  echo "Running STAR-Fusion for $base"
  docker run --rm -u "$(id -u):$(id -g)" \
    -v "$ROOT_DIR":"/work" -w /work \
    "$CONTAINER" \
    STAR-Fusion --left_fq "/work/$r1" --right_fq "/work/$r2" \
      --genome_lib_dir "/work/$GENOME_LIB_DIR" \
      --output_dir "/work/$sample_out" \
      --CPU "$THREADS" | tee -a results/logs/star_fusion.log
done
