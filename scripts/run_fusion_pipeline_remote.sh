#!/usr/bin/env bash
# =============================================================================
# CFOS-NSCLC Fusion Calling Pipeline for Remote Linux Server
#
# This script is designed to be copied to and executed on a remote Linux
# server (HPC, cloud VM, or institutional cluster) where STAR runs natively.
#
# Prerequisites on remote server:
#   - Linux x86_64 or ARM64
#   - conda or mamba installed
#   - Sufficient disk space (~300GB for FASTQ + index + outputs)
#   - Sufficient RAM (~32GB recommended for STAR index)
#
# Setup on remote server:
#   1. Copy this project directory to remote:
#      rsync -avz --exclude='data/raw/geo/fastq' \
#        /path/to/cfos-nsclc/ user@remote:/path/to/cfos-nsclc/
#   2. On remote, install conda env:
#      conda env create -f env/environment.yml
#      conda activate cfos-nsclc
#   3. Download FASTQ files (or rsync from local):
#      bash scripts/download_gse40419_bash.sh
#   4. Run this script:
#      bash scripts/run_fusion_pipeline_remote.sh
#
# After completion, rsync results back:
#   rsync -avz user@remote:/path/to/cfos-nsclc/results/interim/fusion_calls/ \
#     ./results/interim/fusion_calls/
# =============================================================================
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT_DIR"

THREADS="${THREADS:-16}"
FASTQ_DIR="data/raw/geo/fastq/GSE40419"
REF_DIR="data/raw/references"
STAR_INDEX_DIR="results/interim/star_index_full"
OUT_DIR="results/interim/fusion_calls"
LOG_DIR="results/logs"
GTF="${REF_DIR}/gencode.v46.annotation.gtf.gz"
FASTA="${REF_DIR}/GRCh38.primary_assembly.genome.fa.gz"
BLACKLIST="data/external/arriba/blacklist_hg38_GRCh38_v2.4.0.tsv.gz"

mkdir -p "$OUT_DIR" "$LOG_DIR"

echo "============================================"
echo " CFOS-NSCLC Fusion Calling (Remote Linux)"
echo " Host: $(hostname)"
echo " CPUs: $(nproc)"
echo " Threads: $THREADS"
echo " Date: $(date '+%F %T')"
echo "============================================"

# ---------------------------------------------------------------------------
# Install tools if not present
# ---------------------------------------------------------------------------
install_tools() {
    echo "Installing fusion calling tools via conda..."
    conda install -c bioconda -c conda-forge \
        star=2.7.11b \
        arriba=2.5.1 \
        star-fusion=1.12.0 \
        samtools=1.19 \
        -y
    echo "Tools installed."
}

for tool in STAR arriba samtools; do
    if ! command -v "$tool" &>/dev/null; then
        echo "$tool not found."
        if command -v conda &>/dev/null; then
            install_tools
        else
            echo "ERROR: conda not found. Please install conda first."
            exit 1
        fi
        break
    fi
done

echo ""
echo "Tool versions:"
STAR --version 2>&1 | head -1
arriba --version 2>&1 | head -1
samtools --version 2>&1 | head -1

# ---------------------------------------------------------------------------
# Download reference files if missing
# ---------------------------------------------------------------------------
if [[ ! -f "$FASTA" ]]; then
    echo "Downloading GRCh38 reference..."
    mkdir -p "$REF_DIR"
    wget -P "$REF_DIR" https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/GRCh38.primary_assembly.genome.fa.gz
fi

if [[ ! -f "$GTF" ]]; then
    echo "Downloading GENCODE annotation..."
    mkdir -p "$REF_DIR"
    wget -P "$REF_DIR" https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.annotation.gtf.gz
fi

# ---------------------------------------------------------------------------
# Build STAR index
# ---------------------------------------------------------------------------
if [[ ! -f "$STAR_INDEX_DIR/Genome" ]]; then
    echo ""
    echo "[$(date '+%F %T')] Building STAR index..."
    mkdir -p "$STAR_INDEX_DIR"
    STAR --runThreadN "$THREADS" \
        --runMode genomeGenerate \
        --genomeDir "$STAR_INDEX_DIR" \
        --genomeFastaFiles "$FASTA" \
        --sjdbGTFfile "$GTF" \
        --sjdbOverhang 149 \
        --limitGenomeGenerateRAM 32000000000 \
        2>&1 | tee "$LOG_DIR/star_index_full.log"
    echo "[$(date '+%F %T')] STAR index complete."
else
    echo "STAR index exists."
fi

# ---------------------------------------------------------------------------
# Download FASTQ if not present
# ---------------------------------------------------------------------------
if [[ ! -d "$FASTQ_DIR" ]] || [[ -z "$(ls -A "$FASTQ_DIR" 2>/dev/null)" ]]; then
    echo ""
    echo "FASTQ files not found. Downloading..."
    bash scripts/download_gse40419_bash.sh
fi

# ---------------------------------------------------------------------------
# Process all samples
# ---------------------------------------------------------------------------
echo ""
echo "[$(date '+%F %T')] Starting fusion calling..."

# Collect sample IDs
SAMPLES=()
for f in "$FASTQ_DIR"/*.fastq.gz; do
    [[ -f "$f" ]] || continue
    base=$(basename "$f")
    if [[ "$base" =~ ^(ERR[0-9]+)_ ]]; then
        sid="${BASH_REMATCH[1]}"
        found=0
        for s in "${SAMPLES[@]}"; do
            [[ "$s" == "$sid" ]] && { found=1; break; }
        done
        [[ $found -eq 0 ]] && SAMPLES+=("$sid")
    fi
done

n_total=${#SAMPLES[@]}
echo "Samples to process: $n_total"
echo ""

n_done=0
n_fail=0

for sample_id in "${SAMPLES[@]}"; do
    r1="$FASTQ_DIR/${sample_id}_1.fastq.gz"
    r2="$FASTQ_DIR/${sample_id}_2.fastq.gz"
    sample_out="$OUT_DIR/$sample_id"

    # Handle old format
    if [[ ! -f "$r1" ]]; then
        r1=$(ls "$FASTQ_DIR"/*${sample_id}*_R1* 2>/dev/null | head -1)
        r2=$(ls "$FASTQ_DIR"/*${sample_id}*_R2* 2>/dev/null | head -1)
    fi

    if [[ ! -f "$r2" ]]; then
        echo "[$((n_done+n_fail+1))/$n_total] SKIP $sample_id (single-end or missing)"
        n_fail=$((n_fail + 1))
        continue
    fi

    # Skip if done
    if [[ -f "$sample_out/arriba/fusions.tsv" && -f "$sample_out/star_fusion/fusion_predictions.tsv" ]]; then
        echo "[$((n_done+n_fail+1))/$n_total] SKIP $sample_id (already done)"
        n_done=$((n_done + 1))
        continue
    fi

    echo "[$((n_done+n_fail+1))/$n_total] Processing $sample_id..."
    mkdir -p "$sample_out"/{star_align,star_fusion,arriba}

    # STAR alignment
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
        2>&1 | tail -5 | tee "$LOG_DIR/star_align_${sample_id}.log"

    # Arriba
    if [[ -f "$sample_out/star_align/Aligned.out.bam" ]]; then
        arriba \
            -x "$sample_out/star_align/Aligned.out.bam" \
            -o "$sample_out/arriba/fusions.tsv" \
            -O "$sample_out/arriba/fusions.discarded.tsv" \
            -a "$FASTA" \
            -g "$GTF" \
            -b "$BLACKLIST" \
            2>&1 | tail -5 | tee "$LOG_DIR/arriba_${sample_id}.log"
    fi

    # STAR-Fusion (optional - requires CTAT genome lib)
    if command -v STAR-Fusion &>/dev/null; then
        CTAT_DIR="${STAR_INDEX_DIR}_ctat"
        if [[ -d "$CTAT_DIR" ]]; then
            STAR-Fusion \
                --genome_lib_dir "$CTAT_DIR" \
                --left_fq "$r1" \
                --right_fq "$r2" \
                --output_dir "$sample_out/star_fusion" \
                --CPU "$THREADS" \
                2>&1 | tail -5 | tee "$LOG_DIR/star_fusion_${sample_id}.log" || true
        else
            echo "  NOTE: CTAT genome lib not found, skipping STAR-Fusion"
        fi
    fi

    n_done=$((n_done + 1))
    echo "  Done: $sample_id"
done

echo ""
echo "============================================"
echo " Pipeline Complete"
echo " Completed: $n_done / $n_total"
echo " Failed:    $n_fail"
echo " Date:      $(date '+%F %T')"
echo "============================================"
echo ""
echo "Results: $OUT_DIR/"
echo ""
echo "To copy results back to local machine:"
echo "  rsync -avz $(hostname):$ROOT_DIR/results/interim/fusion_calls/ \\"
echo "    /path/to/local/cfos-nsclc/results/interim/fusion_calls/"
