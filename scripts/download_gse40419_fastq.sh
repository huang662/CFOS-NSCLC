#!/usr/bin/env bash
set -euo pipefail
ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT_DIR"

RUNINFO="${1:-data/raw/geo/GSE40419_ERP001058_runinfo.tsv}"
OUTDIR="${2:-data/raw/geo/fastq/GSE40419}"
MAX_RUNS="${MAX_RUNS:-0}"   # 0 means all runs

mkdir -p "$OUTDIR" results/logs
[[ -f "$RUNINFO" ]] || { echo "Runinfo not found: $RUNINFO" >&2; exit 1; }

OUTLIST="results/logs/gse40419_fastq_urls.tsv"
RUNINFO_PATH="$RUNINFO" OUTLIST_PATH="$OUTLIST" MAX_RUNS="$MAX_RUNS" python3 - <<'PY'
import os, pandas as pd
runinfo=os.environ['RUNINFO_PATH']; outlist=os.environ['OUTLIST_PATH']; max_runs=int(os.environ.get('MAX_RUNS','0'))
df=pd.read_csv(runinfo,sep='\t')
rows=[]
for _,r in df.iterrows():
    ftp=str(r.get('fastq_ftp','') or '')
    if (not ftp or ftp=='nan'):
        ftp=str(r.get('submitted_ftp','') or '')
    if not ftp or ftp=='nan':
        continue
    for link in ftp.split(';'):
        url='https://' + link if not link.startswith('http') else link
        rows.append((str(r.get('run_accession','NA')),url))
if max_runs>0:
    keep=[]; seen=[]
    for run,url in rows:
        if run not in seen:
            seen.append(run)
        if len(seen)>max_runs:
            break
        keep.append((run,url))
    rows=keep
with open(outlist,'w',encoding='utf-8') as f:
    for run,url in rows:
        f.write(f"{run}\t{url}\n")
print(f"Prepared {len(rows)} FASTQ URLs")
PY

while IFS=$'\t' read -r run url; do
  [[ -n "$url" ]] || continue
  file="$(basename "$url")"
  out="$OUTDIR/$file"
  echo "[$(date '+%F %T')] $run $file"
  if [[ -s "$out" ]]; then
    echo "  exists, skip"
    continue
  fi
  if ! curl -L --retry 6 --retry-delay 5 --connect-timeout 20 --max-time 1800 -C - -o "$out" "$url"; then
    echo "WARN: failed $file, continuing"
    rm -f "$out"
    continue
  fi
done < "$OUTLIST"

echo "Done: $OUTDIR"
