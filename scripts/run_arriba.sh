#!/usr/bin/env bash
set -euo pipefail
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT_DIR"

FASTQ_DIR="${1:-data/raw/geo/fastq/GSE40419}"
STAR_INDEX="${2:-data/external/arriba/star_index}"
GTF="${3:-data/raw/references/gencode.v46.annotation.gtf.gz}"
FASTA="${4:-data/raw/references/GRCh38.primary_assembly.genome.fa.gz}"
BLACKLIST="${5:-data/external/arriba/blacklist_hg38_GRCh38_v2.4.0.tsv.gz}"
OUT_DIR="${6:-results/interim/arriba}"
THREADS="${THREADS:-8}"
CONTAINER="${ARRIBA_CONTAINER:-quay.io/biocontainers/arriba:2.4.0--hdfd78af_1}"

mkdir -p "$OUT_DIR" results/logs

for r1 in "$FASTQ_DIR"/*_1.fastq.gz; do
  [[ -e "$r1" ]] || continue
  base="$(basename "$r1" _1.fastq.gz)"
  r2="$FASTQ_DIR/${base}_2.fastq.gz"
  [[ -f "$r2" ]] || { echo "Missing R2 for $base"; continue; }

  sample_dir="$OUT_DIR/$base"
  mkdir -p "$sample_dir"

  docker run --rm -u "$(id -u):$(id -g)" -v "$ROOT_DIR":"/work" -w /work "$CONTAINER" bash -lc "
    STAR --runThreadN $THREADS --genomeDir /work/$STAR_INDEX \
      --readFilesIn /work/$r1 /work/$r2 --readFilesCommand zcat \
      --outFileNamePrefix /work/$sample_dir/${base}. --outSAMtype BAM Unsorted --outSAMunmapped Within \
      --chimSegmentMin 10 --chimOutType WithinBAM HardClip --chimJunctionOverhangMin 10 \
      --chimScoreDropMax 30 --chimScoreJunctionNonGTAG 0 --chimScoreSeparation 1 --chimSegmentReadGapMax 3;
    arriba -x /work/$sample_dir/${base}.Aligned.out.bam -o /work/$sample_dir/fusions.tsv \
      -O /work/$sample_dir/fusions.discarded.tsv -a /work/$FASTA -g /work/$GTF -b /work/$BLACKLIST
  " | tee -a results/logs/arriba.log
done
