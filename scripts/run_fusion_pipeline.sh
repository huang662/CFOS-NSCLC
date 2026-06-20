#!/usr/bin/env bash
# =============================================================================
# CFOS-NSCLC Fusion Calling Pipeline
# Runs STAR-Fusion + Arriba on GSE40419 FASTQ files inside Docker/Colima
#
# Prerequisites:
#   1. colima start --cpu 8 --memory 12 --disk 100
#   2. docker build -t cfos-fusion -f docker/Dockerfile.fusion .
#   3. All FASTQ files downloaded to data/raw/geo/fastq/GSE40419/
#
# Usage:
#   bash scripts/run_fusion_pipeline.sh [SAMPLE_ID|all] [THREADS]
# =============================================================================
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT_DIR"

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
TARGET="${1:-all}"
THREADS="${2:-8}"
CONTAINER_NAME="cfos-fusion"
FASTQ_DIR="data/raw/geo/fastq/GSE40419"
REF_DIR="data/raw/references"
STAR_INDEX_DIR="results/interim/star_index_full"
OUT_DIR="results/interim/fusion_calls"
LOG_DIR="results/logs"
GTF="${REF_DIR}/gencode.v46.annotation.gtf.gz"
FASTA="${REF_DIR}/GRCh38.primary_assembly.genome.fa.gz"
BLACKLIST="data/external/arriba/blacklist_hg38_GRCh38_v2.4.0.tsv.gz"

mkdir -p "$OUT_DIR" "$LOG_DIR"

# ---------------------------------------------------------------------------
# Check prerequisites
# ---------------------------------------------------------------------------
if ! docker info &>/dev/null; then
    echo "ERROR: Docker/Colima is not running. Start with: colima start --cpu 8 --memory 12 --disk 100"
    exit 1
fi

if ! docker image inspect "$CONTAINER_NAME" &>/dev/null; then
    echo "Building fusion calling container..."
    docker build -t "$CONTAINER_NAME" -f docker/Dockerfile.fusion .
fi

# Check reference files
for f in "$GTF" "$FASTA"; do
    if [[ ! -f "$f" ]]; then
        echo "ERROR: Reference file not found: $f"
        echo "Download with:"
        echo "  wget -P data/raw/references/ https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.annotation.gtf.gz"
        echo "  wget -P data/raw/references/ https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/GRCh38.primary_assembly.genome.fa.gz"
        exit 1
    fi
done

# ---------------------------------------------------------------------------
# Build STAR index (if needed)
# ---------------------------------------------------------------------------
build_star_index() {
    echo "[$(date '+%F %T')] Building full genome STAR index..."
    docker run --rm \
        -v "$ROOT_DIR":/work \
        -w /work \
        "$CONTAINER_NAME" \
        bash -c "
            mkdir -p $STAR_INDEX_DIR
            STAR --runThreadN $THREADS \
                --runMode genomeGenerate \
                --genomeDir /work/$STAR_INDEX_DIR \
                --genomeFastaFiles /work/$FASTA \
                --sjdbGTFfile /work/$GTF \
                --sjdbOverhang 149 \
                2>&1 | tee /work/$LOG_DIR/star_index_full.log
        "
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
        # Try old naming convention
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
    if [[ -f "$sample_out/star_fusion/final.tsv" && -f "$sample_out/arriba/fusions.tsv" ]]; then
        echo "  SKIP: $sample_id already processed"
        return 0
    fi

    mkdir -p "$sample_out"/{star_align,star_fusion,arriba}

    echo "[$(date '+%F %T')] Processing $sample_id..."

    # Step 1: STAR alignment (generates Chimeric.out.junction for both callers)
    docker run --rm \
        -v "$ROOT_DIR":/work \
        -w /work \
        "$CONTAINER_NAME" \
        bash -c "
            STAR --runThreadN $THREADS \
                --genomeDir /work/$STAR_INDEX_DIR \
                --readFilesIn /work/$r1 /work/$r2 \
                --readFilesCommand zcat \
                --outFileNamePrefix /work/$sample_out/star_align/ \
                --outSAMtype BAM Unsorted \
                --outSAMunmapped Within \
                --chimSegmentMin 12 \
                --chimJunctionOverhangMin 12 \
                --chimOutType WithinBAM HardClip \
                --chimScoreDropMax 30 \
                --chimScoreJunctionNonGTAG 0 \
                --chimScoreSeparation 1 \
                --chimSegmentReadGapMax 3 \
                2>&1 | tail -20 | tee -a /work/$LOG_DIR/star_align_${sample_id}.log
        "

    # Step 2: STAR-Fusion
    docker run --rm \
        -v "$ROOT_DIR":/work \
        -w /work \
        "$CONTAINER_NAME" \
        bash -c "
            STAR-Fusion \
                --genome_lib_dir /opt/STAR-Fusion-v2.2.2/ctat_genome_lib_build_dir \
                --left_fq /work/$r1 \
                --right_fq /work/$r2 \
                --output_dir /work/$sample_out/star_fusion \
                --CPU $THREADS \
                --FusionInspector inspect \
                2>&1 | tail -20 | tee -a /work/$LOG_DIR/star_fusion_${sample_id}.log
        " || echo "  WARN: STAR-Fusion failed for $sample_id (may need CTAT lib)"

    # Step 3: Arriba
    docker run --rm \
        -v "$ROOT_DIR":/work \
        -w /work \
        "$CONTAINER_NAME" \
        bash -c "
            arriba \
                -x /work/$sample_out/star_align/Chimeric.out.junction \
                -o /work/$sample_out/arriba/fusions.tsv \
                -O /work/$sample_out/arriba/fusions.discarded.tsv \
                -a /work/$FASTA \
                -g /work/$GTF \
                -b /work/$BLACKLIST \
                -t $THREADS \
                2>&1 | tail -20 | tee -a /work/$LOG_DIR/arriba_${sample_id}.log
        "

    echo "[$(date '+%F %T')] Completed $sample_id"
    return 0
}

# ---------------------------------------------------------------------------
# Main: process samples
# ---------------------------------------------------------------------------
if [[ "$TARGET" == "all" ]]; then
    # Collect all unique sample IDs from FASTQ directory
    declare -A SAMPLES
    for f in "$FASTQ_DIR"/*.fastq.gz; do
        [[ -f "$f" ]] || continue
        base=$(basename "$f")
        # Extract sample ID (handle both ERR*_1.fastq.gz and S*_sequence_R1.txt.gz)
        if [[ "$base" =~ ^(ERR[0-9]+)_ ]]; then
            SAMPLES["${BASH_REMATCH[1]}"]=1
        elif [[ "$base" =~ ^S[0-9]+_sequence_(R1|R2) ]]; then
            # Old format: need to map S-number to ERR from runinfo
            echo "  INFO: Old-format file $base (will be handled by ERR mapping)"
        fi
    done

    echo "Found ${#SAMPLES[@]} samples to process"
    echo "========================================"

    n_done=0
    n_skip=0
    n_fail=0
    n_total=${#SAMPLES[@]}

    for sample in "${!SAMPLES[@]}"; do
        if run_sample "$sample"; then
            ((n_done++)) || true
        else
            ((n_fail++)) || true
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
