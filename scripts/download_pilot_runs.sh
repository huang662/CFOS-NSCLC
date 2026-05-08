#!/usr/bin/env bash
set -euo pipefail
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT_DIR"
IN="${1:-results/logs/pilot_runs.tsv}"
OUTDIR="${2:-data/raw/geo/fastq/GSE40419_pilot}"
mkdir -p "$OUTDIR"

tail -n +2 "$IN" | while IFS=$'\t' read -r run u1 u2; do
  for u in "$u1" "$u2"; do
    f=$(basename "$u")
    out="$OUTDIR/$f"
    echo "[$(date '+%F %T')] $run $f"
    if [[ -s "$out" ]]; then echo "  exists"; continue; fi
    if ! curl -L --retry 5 --retry-delay 8 --connect-timeout 20 --max-time 1800 -C - -o "$out" "$u"; then
      echo "  WARN: failed $f, continuing"
      rm -f "$out"
      continue
    fi
  done
done
