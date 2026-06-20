#!/usr/bin/env bash
# =============================================================================
# GSE40419 FASTQ Robust Batch Downloader (POSIX-compatible, no associative arrays)
#
# Downloads all 168 samples (336 FASTQ files) from ENA for GSE40419 (ERP001058).
# Features:
#   - Resume support (skips existing files, verifies gzip integrity)
#   - Retry with exponential backoff (up to 5 attempts)
#   - Sequential download with progress tracking
#   - Progress logging and summary report
#
# Usage:
#   bash scripts/download_gse40419_bash.sh
# =============================================================================
set -eo pipefail

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT_DIR"

URL_LIST="results/logs/gse40419_fastq_urls.tsv"
OUT_DIR="data/raw/geo/fastq/GSE40419"
LOG_FILE="results/logs/gse40419_download_bash.log"
REPORT_FILE="results/logs/gse40419_download_report.tsv"
MAX_RETRIES=5
CONNECT_TIMEOUT=30
MAX_TIME=3600

mkdir -p "$OUT_DIR" results/logs

TOTAL_FILES=$(wc -l < "$URL_LIST" | tr -d ' ')
echo "============================================" | tee "$LOG_FILE"
echo " GSE40419 FASTQ Batch Downloader" | tee -a "$LOG_FILE"
echo " Total files: $TOTAL_FILES" | tee -a "$LOG_FILE"
echo " Started: $(date '+%F %T')" | tee -a "$LOG_FILE"
echo "============================================" | tee -a "$LOG_FILE"

n_verified=0
n_downloaded=0
n_failed=0
n_total=0

while IFS='	' read -r run url; do
    [[ -n "$url" ]] || continue
    n_total=$((n_total + 1))
    filename=$(basename "$url")
    dest="$OUT_DIR/$filename"
    tmp="$dest.tmp"

    # Progress indicator
    echo "[$n_total/$TOTAL_FILES] $filename"

    # Skip if file exists and passes gzip check
    if [[ -s "$dest" ]]; then
        if gzip -t "$dest" 2>/dev/null; then
            echo "  SKIP (verified)" | tee -a "$LOG_FILE"
            n_verified=$((n_verified + 1))
            continue
        else
            echo "  CORRUPT, re-downloading" | tee -a "$LOG_FILE"
            rm -f "$dest"
        fi
    fi

    # Download with retries
    success=0
    for attempt in 1 2 3 4 5; do
        if [[ $attempt -gt 1 ]]; then
            wait_sec=$((10 * 2**((attempt-1))))
            echo "  Retry $attempt/${MAX_RETRIES} (wait ${wait_sec}s)" | tee -a "$LOG_FILE"
            sleep $wait_sec
        fi

        # Download with resume (-C -)
        if curl -L --retry 0 --connect-timeout $CONNECT_TIMEOUT \
                --max-time $MAX_TIME -C - -o "$tmp" "$url" 2>/dev/null; then
            # Verify gzip integrity
            if gzip -t "$tmp" 2>/dev/null; then
                mv "$tmp" "$dest"
                size_mb=$(du -m "$dest" | cut -f1)
                echo "  OK (${size_mb}MB)" | tee -a "$LOG_FILE"
                n_downloaded=$((n_downloaded + 1))
                success=1
                break
            else
                echo "  GZIP verification failed" | tee -a "$LOG_FILE"
                rm -f "$tmp"
            fi
        else
            echo "  Download failed" | tee -a "$LOG_FILE"
            rm -f "$tmp"
        fi
    done

    if [[ $success -eq 0 ]]; then
        echo "  FAILED after ${MAX_RETRIES} attempts" | tee -a "$LOG_FILE"
        n_failed=$((n_failed + 1))
    fi

done < "$URL_LIST"

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
echo "" | tee -a "$LOG_FILE"
echo "============================================" | tee -a "$LOG_FILE"
echo " Download Summary" | tee -a "$LOG_FILE"
echo " Total:        $n_total" | tee -a "$LOG_FILE"
echo " Verified:     $n_verified" | tee -a "$LOG_FILE"
echo " Downloaded:   $n_downloaded" | tee -a "$LOG_FILE"
echo " Failed:       $n_failed" | tee -a "$LOG_FILE"
echo " Completed:    $(date '+%F %T')" | tee -a "$LOG_FILE"
echo "============================================" | tee -a "$LOG_FILE"

# Write report
echo -e "run\turl\tfilename\tstatus\tsize_mb" > "$REPORT_FILE"
while IFS='	' read -r run url; do
    [[ -n "$url" ]] || continue
    filename=$(basename "$url")
    dest="$OUT_DIR/$filename"
    if [[ -f "$dest" ]]; then
        size_mb=$(du -m "$dest" | cut -f1)
        echo -e "$run\t$url\t$filename\tok\t${size_mb}MB" >> "$REPORT_FILE"
    else
        echo -e "$run\t$url\t$filename\tfailed\t0MB" >> "$REPORT_FILE"
    fi
done < "$URL_LIST"

if [[ $n_failed -gt 0 ]]; then
    echo "WARNING: $n_failed files failed. Re-run to retry."
    exit 1
else
    echo "All files downloaded and verified successfully!"
    exit 0
fi
