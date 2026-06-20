#!/usr/bin/env bash
# =============================================================================
# CFOS-NSCLC End-to-End Pipeline: GSE40419 Integration + External Validation
#
# This master script orchestrates the complete workflow:
#   Phase 1: Download GSE40419 FASTQ files
#   Phase 2: Build Docker container + STAR index
#   Phase 3: Run STAR-Fusion + Arriba on all samples
#   Phase 4: Integrate fusion calls into CFOS atlas
#   Phase 5: Re-run feature engineering + model training + validation
#   Phase 6: External cohort validation (CPTAC/OncoSG/GENIE)
#
# Usage:
#   bash scripts/master_pipeline.sh [phase] [options]
#
# Examples:
#   bash scripts/master_pipeline.sh download           # Phase 1 only
#   bash scripts/master_pipeline.sh fusion-calling      # Phase 2-3
#   bash scripts/master_pipeline.sh integrate           # Phase 4-5
#   bash scripts/master_pipeline.sh validate --cohort cptac --fusions /path/to/cptac.tsv
#   bash scripts/master_pipeline.sh all                 # All phases
# =============================================================================
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT_DIR"

PHASE="${1:-all}"
shift || true

echo "============================================"
echo " CFOS-NSCLC Master Pipeline"
echo " Phase: $PHASE"
echo " Date: $(date '+%F %T')"
echo "============================================"
echo ""

# ---------------------------------------------------------------------------
# Phase 1: Download GSE40419 FASTQ
# ---------------------------------------------------------------------------
phase_download() {
    echo ">>> Phase 1: Downloading GSE40419 FASTQ files..."
    echo ""

    # Check if URL list exists
    if [[ ! -f "results/logs/gse40419_fastq_urls.tsv" ]]; then
        echo "Generating URL list from runinfo..."
        bash scripts/download_gse40419_fastq.sh
    fi

    # Run robust downloader
    python3 scripts/download_gse40419_robust.py \
        --url-list results/logs/gse40419_fastq_urls.tsv \
        --outdir data/raw/geo/fastq/GSE40419 \
        --max-concurrent 4

    echo ""
    echo ">>> Phase 1 complete."
}

# ---------------------------------------------------------------------------
# Phase 2-3: Fusion Calling (Docker)
# ---------------------------------------------------------------------------
phase_fusion_calling() {
    echo ">>> Phase 2-3: Fusion calling with STAR-Fusion + Arriba..."
    echo ""

    # Check Docker/Colima
    if ! docker info &>/dev/null; then
        echo "Starting Colima..."
        colima start --cpu 8 --memory 12 --disk 100
    fi

    # Build container
    if ! docker image inspect cfos-fusion &>/dev/null; then
        echo "Building fusion calling container..."
        docker build -t cfos-fusion -f docker/Dockerfile.fusion .
    fi

    # Run pipeline
    bash scripts/run_fusion_pipeline.sh all 8

    echo ""
    echo ">>> Phase 2-3 complete."
}

# ---------------------------------------------------------------------------
# Phase 4-5: Integration + Re-training
# ---------------------------------------------------------------------------
phase_integrate() {
    echo ">>> Phase 4-5: Integrating fusion calls and re-training CFOS..."
    echo ""

    # Step 1: Integrate fusion calls
    python3 scripts/integrate_fusion_calls.py \
        --calls-dir results/interim/fusion_calls \
        --existing-atlas results/tables/nsclc_open_fusion_atlas.tsv \
        --output results/tables/gse40419_fusion_calls_harmonized.tsv \
        --merged-output results/tables/nsclc_open_fusion_atlas_merged.tsv

    # Step 2: Rebuild features with merged atlas
    python3 scripts/build_cfos_features.py \
        --atlas results/tables/nsclc_open_fusion_atlas_merged.tsv \
        --output results/tables/cfos_features_merged.tsv

    # Step 3: Re-train model
    python3 scripts/train_cfos_model.py \
        --features results/tables/cfos_features_merged.tsv \
        --output results/tables/cfos_ranked_merged.tsv

    # Step 4: Re-run validation
    python3 scripts/validate_cfos.py \
        --rankings results/tables/cfos_ranked_merged.tsv

    echo ""
    echo ">>> Phase 4-5 complete."
}

# ---------------------------------------------------------------------------
# Phase 6: External Validation
# ---------------------------------------------------------------------------
phase_validate() {
    echo ">>> Phase 6: External cohort validation..."
    echo ""

    python3 scripts/run_external_validation.py "$@"

    echo ""
    echo ">>> Phase 6 complete."
}

# ---------------------------------------------------------------------------
# Main dispatch
# ---------------------------------------------------------------------------
case "$PHASE" in
    download)
        phase_download
        ;;
    fusion-calling|fusion)
        phase_fusion_calling
        ;;
    integrate|retrain)
        phase_integrate
        ;;
    validate)
        phase_validate "$@"
        ;;
    all)
        phase_download
        phase_fusion_calling
        phase_integrate
        echo ""
        echo "============================================"
        echo " Pipeline phases 1-5 complete."
        echo " Run Phase 6 (validate) separately with:"
        echo "   bash scripts/master_pipeline.sh validate --cohort cptac --fusions /path/to/cptac.tsv"
        echo "============================================"
        ;;
    *)
        echo "Usage: $0 {download|fusion-calling|integrate|validate|all}"
        echo ""
        echo "Phases:"
        echo "  download       - Download GSE40419 FASTQ files"
        echo "  fusion-calling - Build container, STAR index, run callers"
        echo "  integrate      - Merge calls, retrain model, validate"
        echo "  validate       - External cohort validation (needs --cohort --fusions)"
        echo "  all            - Run phases 1-5 sequentially"
        exit 1
        ;;
esac
