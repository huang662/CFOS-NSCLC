#!/usr/bin/env bash
set -euo pipefail
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT_DIR"

FASTQ_DIR="${1:-data/raw/geo/fastq/GSE40419}"
STAR_INDEX="${2:-data/external/arriba/star_index}"
GTF="${3:-data/raw/references/gencode.v46.annotation.gtf.gz}"
FASTA="${4:-data/raw/references/GRCh38.primary_assembly.genome.fa.gz}"
BLACKLIST="${5:-data/external/arriba/blacklist_hg38_GRCh38_v2.4.0.tsv.gz}"
OUT_DIR="${6:-results/interim/arriba_local}"
THREADS="${THREADS:-8}"

mkdir -p "$OUT_DIR" results/logs

for r1 in "$FASTQ_DIR"/*_1.fastq.gz; do
  [[ -e "$r1" ]] || continue
  base="$(basename "$r1" _1.fastq.gz)"
  r2="$FASTQ_DIR/${base}_2.fastq.gz"
  [[ -f "$r2" ]] || continue

  sample_dir="$OUT_DIR/$base"
  mkdir -p "$sample_dir"

  STAR --runThreadN "$THREADS" --genomeDir "$STAR_INDEX" \
    --readFilesIn "$r1" "$r2" --readFilesCommand zcat \
    --outFileNamePrefix "$sample_dir/${base}." --outSAMtype BAM Unsorted --outSAMunmapped Within \
    --chimSegmentMin 10 --chimOutType WithinBAM HardClip --chimJunctionOverhangMin 10 \
    --chimScoreDropMax 30 --chimScoreJunctionNonGTAG 0 --chimScoreSeparation 1 --chimSegmentReadGapMax 3

  arriba -x "$sample_dir/${base}.Aligned.out.bam" -o "$sample_dir/fusions.tsv" \
    -O "$sample_dir/fusions.discarded.tsv" -a "$FASTA" -g "$GTF" -b "$BLACKLIST"
done
