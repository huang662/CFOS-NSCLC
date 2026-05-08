#!/usr/bin/env bash
set -euo pipefail

CONFIG_PATH="${1:-config/data_sources.yaml}"
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT_DIR"

mkdir -p data/raw/{geo,civic,dgidb,depmap,chimerdb,tumorfusions,references} results/logs

log(){ echo "[$(date '+%F %T')] $*" | tee -a results/logs/download.log; }
fetch(){
  local url="$1"; local out="$2";
  log "Downloading: $url"
  if command -v curl >/dev/null 2>&1; then
    curl -L --retry 5 --retry-delay 3 -C - -o "$out" "$url" || return 1
  else
    wget -c -O "$out" "$url" || return 1
  fi
}

log "Starting downloads"

# GEO
fetch "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE40nnn/GSE40419/matrix/GSE40419_series_matrix.txt.gz" \
      "data/raw/geo/GSE40419_series_matrix.txt.gz" || log "WARN: GSE40419 matrix download failed"
fetch "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE131nnn/GSE131907/soft/GSE131907_family.soft.gz" \
      "data/raw/geo/GSE131907_family.soft.gz" || log "WARN: GSE131907 soft download failed"
fetch "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE117nnn/GSE117570/soft/GSE117570_family.soft.gz" \
      "data/raw/geo/GSE117570_family.soft.gz" || log "WARN: GSE117570 soft download failed"

# CIViC
fetch "https://civicdb.org/downloads/nightly/nightly-VariantSummaries.tsv" \
      "data/raw/civic/nightly-VariantSummaries.tsv" || log "WARN: CIViC variant summaries failed"
fetch "https://civicdb.org/downloads/nightly/nightly-AssertionSummaries.tsv" \
      "data/raw/civic/nightly-AssertionSummaries.tsv" || log "WARN: CIViC assertion summaries failed"

# DGIdb
fetch "https://www.dgidb.org/data/latest/interactions.tsv" \
      "data/raw/dgidb/interactions.tsv" || log "WARN: DGIdb interactions failed"
fetch "https://www.dgidb.org/data/latest/genes.tsv" \
      "data/raw/dgidb/genes.tsv" || log "WARN: DGIdb genes failed"

# References
fetch "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.annotation.gtf.gz" \
      "data/raw/references/gencode.v46.annotation.gtf.gz" || log "WARN: GENCODE GTF failed"
fetch "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/GRCh38.primary_assembly.genome.fa.gz" \
      "data/raw/references/GRCh38.primary_assembly.genome.fa.gz" || log "WARN: GRCh38 FASTA failed"

# Metadata-only stubs for sources with variable release endpoints
cat > data/raw/tumorfusions/README.txt <<'EOT'
TumorFusions bulk endpoints can change.
Portal: https://tumorfusions.org/
Use scripts/fetch_variable_sources.py to attempt current exports and record resolved URLs.
EOT

cat > data/raw/chimerdb/README.txt <<'EOT'
ChimerDB download routes vary by version.
Portal: https://kobic.kr/chimerdb/
Use scripts/fetch_variable_sources.py to attempt current exports and record resolved URLs.
EOT

log "Primary downloads done. Running variable-source fetcher"
python scripts/fetch_variable_sources.py || log "WARN: variable-source fetcher encountered issues"
python scripts/fetch_external_mirrors.py || log "WARN: external mirrors fetch encountered issues"
python scripts/fetch_tumorfusions_alternatives.py || log "WARN: TumorFusions replacement fetch encountered issues"
python scripts/adopt_manual_exports.py || log "WARN: manual export adoption encountered issues"
python scripts/fetch_gse40419_runs.py || log "WARN: GSE40419 runinfo fetch encountered issues"

log "All download steps completed"
