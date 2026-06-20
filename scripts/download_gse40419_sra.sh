#!/usr/bin/env bash
# =============================================================================
# GSE40419 FASTQ Download via SRA prefetch + fasterq-dump
#
# Alternative download method using NCBI SRA toolkit.
# Often more reliable than direct ENA FTP for large datasets.
#
# Usage:
#   bash scripts/download_gse40419_sra.sh [MAX_RUNS]
# =============================================================================
set -eo pipefail

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT_DIR"

MAX_RUNS="${1:-0}"  # 0 = all runs
OUT_DIR="data/raw/geo/fastq/GSE40419"
SRA_CACHE="data/raw/geo/fastq/GSE40419_sra"
LOG_FILE="results/logs/gse40419_sra_download.log"
REPORT_FILE="results/logs/gse40419_sra_report.tsv"

mkdir -p "$OUT_DIR" "$SRA_CACHE" results/logs

# Find sra-tools
PREFETCH="prefetch"
FASTERQ="fasterq-dump"
if command -v /opt/miniconda3/envs/cfos-fusion/bin/prefetch &>/dev/null; then
    PREFETCH="/opt/miniconda3/envs/cfos-fusion/bin/prefetch"
    FASTERQ="/opt/miniconda3/envs/cfos-fusion/bin/fasterq-dump"
fi

echo "Using: $PREFETCH, $FASTERQ"

# Get run list from URL file (extract unique run IDs)
RUNS_FILE="results/logs/gse40419_runs.txt"
cut -f1 results/logs/gse40419_fastq_urls.tsv | sort -u > "$RUNS_FILE"
TOTAL=$(wc -l < "$RUNS_FILE" | tr -d ' ')

if [[ $MAX_RUNS -gt 0 && $MAX_RUNS -lt $TOTAL ]]; then
    TOTAL=$MAX_RUNS
    head -n "$MAX_RUNS" "$RUNS_FILE" > "$RUNS_FILE.tmp"
    mv "$RUNS_FILE.tmp" "$RUNS_FILE"
fi

echo "============================================" | tee "$LOG_FILE"
echo " GSE40419 SRA Download (prefetch + fasterq-dump)" | tee -a "$LOG_FILE"
echo " Total runs: $TOTAL" | tee -a "$LOG_FILE"
echo " Started: $(date '+%F %T')" | tee -a "$LOG_FILE"
echo "============================================" | tee -a "$LOG_FILE"

n_done=0
n_fail=0
n_total=$TOTAL

while read -r run; do
    [[ -n "$run" ]] || continue
    n_done=$((n_done + 1))

    r1_out="$OUT_DIR/${run}_1.fastq.gz"
    r2_out="$OUT_DIR/${run}_2.fastq.gz"

    # Skip if already extracted
    if [[ -f "$r1_out" && -f "$r2_out" ]]; then
        echo "[$n_done/$n_total] SKIP $run (already extracted)" | tee -a "$LOG_FILE"
        continue
    fi

    echo "[$n_done/$n_total] Processing $run..." | tee -a "$LOG_FILE"

    # Step 1: Prefetch SRA file
    echo "  prefetch $run..." | tee -a "$LOG_FILE"
    if ! $PREFETCH -O "$SRA_CACHE" "$run" 2>&1 | tee -a "$LOG_FILE"; then
        echo "  FAIL: prefetch $run" | tee -a "$LOG_FILE"
        n_fail=$((n_fail + 1))
        continue
    fi

    sra_file="$SRA_CACHE/$run/$run.sra"
    if [[ ! -f "$sra_file" ]]; then
        echo "  FAIL: SRA file not found: $sra_file" | tee -a "$LOG_FILE"
        n_fail=$((n_fail + 1))
        continue
    fi

    # Step 2: Convert to FASTQ
    echo "  fasterq-dump $run..." | tee -a "$LOG_FILE"
    tmp_dir="$SRA_CACHE/$run/fastq_tmp"
    mkdir -p "$tmp_dir"

    if $FASTERQ --split-files --outdir "$tmp_dir" "$sra_file" 2>&1 | tee -a "$LOG_FILE"; then
        # Compress and move
        if [[ -f "$tmp_dir/${run}_1.fastq" ]]; then
            pigz -p 4 "$tmp_dir/${run}_1.fastq" 2>/dev/null || gzip "$tmp_dir/${run}_1.fastq"
            mv "$tmp_dir/${run}_1.fastq.gz" "$r1_out"
        fi
        if [[ -f "$tmp_dir/${run}_2.fastq" ]]; then
            pigz -p 4 "$tmp_dir/${run}_2.fastq" 2>/dev/null || gzip "$tmp_dir/${run}_2.fastq"
            mv "$tmp_dir/${run}_2.fastq.gz" "$r2_out"
        fi
        # Clean up SRA file to save space
        rm -f "$sra_file"
        echo "  OK $run" | tee -a "$LOG_FILE"
    else
        echo "  FAIL: fasterq-dump $run" | tee -a "$LOG_FILE"
        n_fail=$((n_fail + 1))
    fi

done < "$RUNS_FILE"

echo "" | tee -a "$LOG_FILE"
echo "============================================" | tee -a "$LOG_FILE"
echo " SRA Download Summary" | tee -a "$LOG_FILE"
echo " Total:   $n_total" | tee -a "$LOG_FILE"
echo " Done:    $n_done" | tee -a "$LOG_FILE"
echo " Failed:  $n_fail" | tee -a "$LOG_FILE"
echo " Completed: $(date '+%F %T')" | tee -a "$LOG_FILE"
echo "============================================" | tee -a "$LOG_FILE"

# Write report
echo -e "run\tstatus" > "$REPORT_FILE"
while read -r run; do
    [[ -n "$run" ]] || continue
    r1="$OUT_DIR/${run}_1.fastq.gz"
    if [[ -f "$r1" ]]; then
        echo -e "$run\tok" >> "$REPORT_FILE"
    else
        echo -e "$run\tfailed" >> "$REPORT_FILE"
    fi
done < "$RUNS_FILE"

if [[ $n_fail -gt 0 ]]; then
    echo "WARNING: $n_fail runs failed."
    exit 1
else
    echo "All runs downloaded successfully!"
    exit 0
fi
