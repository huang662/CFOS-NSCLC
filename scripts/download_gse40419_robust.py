#!/usr/bin/env python3
"""
GSE40419 FASTQ robust batch downloader with resume, retry, and integrity verification.

Downloads all 168 samples (336 FASTQ files) from ENA for GSE40419 (ERP001058).
Features:
- Resume support: skips already downloaded and verified files
- Retry with exponential backoff (up to 5 attempts)
- Parallel downloads (configurable concurrency)
- Integrity verification via gzip CRC check
- Progress logging and summary report
"""

import os
import sys
import gzip
import time
import logging
import argparse
import hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from urllib.request import urlopen, Request
from urllib.error import URLError, HTTPError

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
URL_LIST = "results/logs/gse40419_fastq_urls.tsv"
OUT_DIR = "data/raw/geo/fastq/GSE40419"
LOG_FILE = "results/logs/gse40419_download_robust.log"
MAX_RETRIES = 5
RETRY_BACKOFF = 10  # seconds, doubled each retry
CONNECT_TIMEOUT = 30
DOWNLOAD_TIMEOUT = 3600  # 1 hour per file
CHUNK_SIZE = 8192
MAX_CONCURRENT = 4  # parallel downloads

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    handlers=[
        logging.FileHandler(LOG_FILE, mode="a"),
        logging.StreamHandler(sys.stdout),
    ],
)
log = logging.getLogger(__name__)


def load_urls(url_list_path: str) -> list:
    """Load run-URL pairs from TSV file."""
    pairs = []
    with open(url_list_path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) >= 2:
                pairs.append((parts[0], parts[1]))
    return pairs


def verify_gzip(filepath: str) -> bool:
    """Verify gzip file integrity by reading through the entire file."""
    try:
        with gzip.open(filepath, "rb") as f:
            while True:
                chunk = f.read(CHUNK_SIZE)
                if not chunk:
                    break
        return True
    except (gzip.BadGzipFile, EOFError, OSError) as e:
        log.warning(f"Gzip verification failed for {filepath}: {e}")
        return False


def download_file(url: str, dest: str, retry: int = 0) -> bool:
    """Download a single file with resume support."""
    tmp_dest = dest + ".tmp"
    mode = "ab" if os.path.exists(tmp_dest) else "wb"
    existing_size = os.path.getsize(tmp_dest) if os.path.exists(tmp_dest) else 0

    req = Request(url, headers={"User-Agent": "CFOS-NSCLC/1.0"})
    if existing_size > 0:
        req.add_header("Range", f"bytes={existing_size}-")

    try:
        with urlopen(req, timeout=DOWNLOAD_TIMEOUT) as resp:
            # Check if server supports range requests
            if existing_size > 0 and resp.status != 206:
                log.info(f"Server doesn't support resume for {url}, starting fresh")
                mode = "wb"
                existing_size = 0

            total = int(resp.headers.get("Content-Length", 0))
            if resp.status == 206:
                content_range = resp.headers.get("Content-Range", "")
                if content_range:
                    total = int(content_range.split("/")[-1])

            downloaded = existing_size
            with open(tmp_dest, mode) as f:
                while True:
                    chunk = resp.read(CHUNK_SIZE)
                    if not chunk:
                        break
                    f.write(chunk)
                    downloaded += len(chunk)

            # Verify download completeness
            if total > 0 and downloaded < total:
                log.warning(f"Incomplete download: {downloaded}/{total} bytes for {url}")
                return False

        # Atomic rename
        os.replace(tmp_dest, dest)
        return True

    except (URLError, HTTPError, OSError, ConnectionError) as e:
        log.warning(f"Download attempt {retry + 1} failed for {url}: {e}")
        return False


def download_with_retry(run_id: str, url: str, dest: str) -> dict:
    """Download with retry logic and integrity verification."""
    result = {"run": run_id, "url": url, "dest": dest, "status": "pending"}

    # Skip if file exists and passes verification
    if os.path.exists(dest):
        size_mb = os.path.getsize(dest) / (1024 * 1024)
        log.info(f"Skipping {run_id}: exists ({size_mb:.1f} MB)")
        if verify_gzip(dest):
            result["status"] = "verified"
            return result
        else:
            log.warning(f"Corrupt file detected: {dest}, re-downloading")
            os.remove(dest)

    # Download with retries
    for attempt in range(MAX_RETRIES):
        if attempt > 0:
            wait = RETRY_BACKOFF * (2 ** (attempt - 1))
            log.info(f"Retry {attempt + 1}/{MAX_RETRIES} for {run_id} after {wait}s wait")
            time.sleep(wait)

        if download_file(url, dest, attempt):
            if verify_gzip(dest):
                size_mb = os.path.getsize(dest) / (1024 * 1024)
                log.info(f"Downloaded and verified {run_id}: {size_mb:.1f} MB")
                result["status"] = "downloaded"
                return result
            else:
                log.warning(f"Gzip verification failed for {run_id}, retrying")
                os.remove(dest)

    result["status"] = "failed"
    log.error(f"All {MAX_RETRIES} attempts failed for {run_id}")
    return result


def main():
    parser = argparse.ArgumentParser(description="GSE40419 FASTQ batch downloader")
    parser.add_argument("--url-list", default=URL_LIST, help="URL list TSV file")
    parser.add_argument("--outdir", default=OUT_DIR, help="Output directory")
    parser.add_argument("--max-concurrent", type=int, default=MAX_CONCURRENT,
                        help="Max parallel downloads")
    parser.add_argument("--max-runs", type=int, default=0,
                        help="Max runs to download (0=all)")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    os.makedirs(os.path.dirname(LOG_FILE), exist_ok=True)

    pairs = load_urls(args.url_list)
    log.info(f"Loaded {len(pairs)} FASTQ URLs from {args.url_list}")

    if args.max_runs > 0:
        seen_runs = set()
        filtered = []
        for run, url in pairs:
            if run not in seen_runs:
                seen_runs.add(run)
                filtered.append((run, url))
            if len(seen_runs) > args.max_runs:
                break
        pairs = filtered
        log.info(f"Limited to {len(pairs)} URLs ({args.max_runs} runs)")

    results = []
    with ThreadPoolExecutor(max_workers=args.max_concurrent) as executor:
        futures = {}
        for run_id, url in pairs:
            filename = os.path.basename(url)
            dest = os.path.join(args.outdir, filename)
            future = executor.submit(download_with_retry, run_id, url, dest)
            futures[future] = (run_id, filename)

        for future in as_completed(futures):
            result = future.result()
            results.append(result)

    # Summary
    n_total = len(results)
    n_verified = sum(1 for r in results if r["status"] == "verified")
    n_downloaded = sum(1 for r in results if r["status"] == "downloaded")
    n_failed = sum(1 for r in results if r["status"] == "failed")

    log.info(f"=== Download Summary ===")
    log.info(f"Total: {n_total} | Verified (pre-existing): {n_verified} | "
             f"Newly downloaded: {n_downloaded} | Failed: {n_failed}")

    # Write summary report
    report_path = os.path.join(os.path.dirname(LOG_FILE), "gse40419_download_report.tsv")
    with open(report_path, "w") as f:
        f.write("run\turl\tdest\tstatus\tsize_mb\n")
        for r in results:
            size_mb = os.path.getsize(r["dest"]) / (1024 * 1024) if os.path.exists(r["dest"]) else 0
            f.write(f"{r['run']}\t{r['url']}\t{r['dest']}\t{r['status']}\t{size_mb:.1f}\n")

    if n_failed > 0:
        log.warning(f"{n_failed} files failed. Re-run to retry.")
        sys.exit(1)
    else:
        log.info("All files downloaded and verified successfully!")
        sys.exit(0)


if __name__ == "__main__":
    main()
