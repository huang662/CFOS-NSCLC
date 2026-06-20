#!/usr/bin/env bash
# =============================================================================
# CFOS-NSCLC Fusion Calling Pipeline (No Docker - uses local conda tools)
#
# Attempts to run STAR-Fusion + Arriba using locally installed conda tools.
# NOTE: STAR on macOS ARM64 may have compatibility issues. If this fails,
# use the Docker version on a Linux machine.
#
# Prerequisites:
#   conda env: cfos-fusion (star, arriba, samtools)
#   Reference: GRCh38 FASTA + GENCODE GTF
#
# Usage:
#   conda activate cfos-fusion
#   bash scripts/run_fusion_pipeline_nodocker.sh [SAMPLE_ID|all] [THREADS]
# =============================================================================
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT_DIR"

TARGET="${1:-all}"
THREADS="${2:-8}"
FASTQ_DIR="data/raw/geo/fastq/GSE40419"
REF_DIR="data/raw/references"
STAR_INDEX_DIR="results/interim/star_index_full"
OUT_DIR="results/interim/fusion_calls"
LOG_DIR="results/logs"
GTF="${REF_DIR}/gencode.v46.annotation.gtf.gz"
FASTA="${REF_DIR}/GRCh38.primary_assembly.genome.fa.gz"
BLACKLIST="data/external/arriba/blacklist_hg38_GRCh38_v2.4.0.tsv.gz"

mkdir -p "$OUT_DIR" "$LOG_DIR"

# Check conda environment
if [[ -z "${CONDA_PREFIX:-}" ]]; then
    echo "WARNING: No conda environment active. Try: conda activate cfos-fusion"
fi

# Check tools
for tool in STAR arriba samtools; do
    if ! command -v "$tool" &>/dev/null; then
        echo "ERROR: $tool not found in PATH"
        echo "Install with: conda install -c bioconda $tool"
        exit 1
    fi
done

echo "Tools found:"
STAR --version 2>&1 | head -1
arriba --version 2>&1 | head -1

# ---------------------------------------------------------------------------
# Build STAR index (if needed)
# ---------------------------------------------------------------------------
build_star_index() {
    echo "[$(date '+%F %T')] Building full genome STAR index..."
    mkdir -p "$STAR_INDEX_DIR"
    STAR --runThreadN "$THREADS" \
        --runMode genomeGenerate \
        --genomeDir "$STAR_INDEX_DIR" \
        --genomeFastaFiles "$FASTA" \
        --sjdbGTFfile "$GTF" \
        --sjdbOverhang 149 \
        2>&1 | tee "$LOG_DIR/star_index_full.log"
    echo "[$(date '+%F %T')] STAR index built."
}

if [[ ! -f "$STAR_INDEX_DIR/Genome" ]]; then
    build_star_index
else
    echo "STAR index exists, skipping build."
fi

# ---------------------------------------------------------------------------
# Run fusion calling on a single sample
# ---------------------------------------------------------------------------
run_sample() {
    local sample_id="$1"
    local r1="$FASTQ_DIR/${sample_id}_1.fastq.gz"
    local r2="$FASTQ_DIR/${sample_id}_2.fastq.gz"
    local sample_out="$OUT_DIR/$sample_id"

    # Handle old-format samples (ERR062334-ERR062338)
    if [[ ! -f "$r1" ]]; then
        r1=$(ls "$FASTQ_DIR"/*${sample_id}*_R1* 2>/dev/null | head -1)
        r2=$(ls "$FASTQ_DIR"/*${sample_id}*_R2* 2>/dev/null | head -1)
        if [[ -z "$r1" || -z "$r2" ]]; then
            echo "  SKIP: No FASTQ found for $sample_id"
            return 1
        fi
    fi

    if [[ ! -f "$r2" ]]; then
        echo "  SKIP: Single-end sample $sample_id (no R2)"
        return 1
    fi

    # Skip if already completed
    if [[ -f "$sample_out/arriba/fusions.tsv" ]]; then
        echo "  SKIP: $sample_id already processed"
        return 0
    fi

    mkdir -p "$sample_out"/{star_align,arriba}

    echo "[$(date '+%F %T')] Processing $sample_id..."

    # Step 1: STAR alignment
    echo "  Running STAR alignment..."
    STAR --runThreadN "$THREADS" \
        --genomeDir "$STAR_INDEX_DIR" \
        --readFilesIn "$r1" "$r2" \
        --readFilesCommand zcat \
        --outFileNamePrefix "$sample_out/star_align/" \
        --outSAMtype BAM Unsorted \
        --outSAMunmapped Within \
        --chimSegmentMin 12 \
        --chimJunctionOverhangMin 12 \
        --chimOutType WithinBAM HardClip \
        --chimScoreDropMax 30 \
        --chimScoreJunctionNonGTAG 0 \
        --chimScoreSeparation 1 \
        --chimSegmentReadGapMax 3 \
        2>&1 | tee "$LOG_DIR/star_align_${sample_id}.log"

    # Check if STAR produced output
    if [[ ! -f "$sample_out/star_align/Aligned.out.bam" ]]; then
        echo "  ERROR: STAR produced no output for $sample_id"
        return 1
    fi

    # Step 2: Arriba
    echo "  Running Arriba..."
    arriba \
        -x "$sample_out/star_align/Aligned.out.bam" \
        -o "$sample_out/arriba/fusions.tsv" \
        -O "$sample_out/arriba/fusions.discarded.tsv" \
        -a "$FASTA" \
        -g "$GTF" \
        -b "$BLACKLIST" \
        2>&1 | tee "$LOG_DIR/arriba_${sample_id}.log"

    echo "[$(date '+%F %T')] Completed $sample_id"
    return 0
}

# ---------------------------------------------------------------------------
# Main: process samples
# ---------------------------------------------------------------------------
if [[ "$TARGET" == "all" ]]; then
    # Collect all unique sample IDs
    declare -a SAMPLES=()
    for f in "$FASTQ_DIR"/*.fastq.gz; do
        [[ -f "$f" ]] || continue
        base=$(basename "$f")
        if [[ "$base" =~ ^(ERR[0-9]+)_ ]]; then
            sid="${BASH_REMATCH[1]}"
            # Check if already in array
            found=0
            for s in "${SAMPLES[@]}"; do
                [[ "$s" == "$sid" ]] && { found=1; break; }
            done
            [[ $found -eq 0 ]] && SAMPLES+=("$sid")
        fi
    done

    echo "Found ${#SAMPLES[@]} samples to process"
    echo "========================================"

    n_done=0
    n_fail=0
    n_total=${#SAMPLES[@]}

    for sample in "${SAMPLES[@]}"; do
        if run_sample "$sample"; then
            n_done=$((n_done + 1))
        else
            n_fail=$((n_fail + 1))
        fi
        echo "Progress: $((n_done + n_fail))/$n_total done"
    done

    echo ""
    echo "=== Pipeline Summary ==="
    echo "Total samples: $n_total"
    echo "Completed: $n_done"
    echo "Failed/Skipped: $n_fail"

else
    run_sample "$TARGET"
fi

echo ""
echo "Fusion calling complete. Results in: $OUT_DIR/"
echo "Next step: python scripts/integrate_fusion_calls.py"
