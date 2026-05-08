#!/usr/bin/env python3
from __future__ import annotations
import json
import re
from pathlib import Path
from urllib.parse import urljoin

import requests

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "raw"
LOG = ROOT / "results" / "logs" / "variable_sources.json"

CANDIDATES = {
    "tumorfusions": [
        "https://tumorfusions.org/",
        "https://tumorfusions.org/data",
        "https://tumorfusions.org/download",
    ],
    "chimerdb": [
        "https://kobic.kr/chimerdb/",
        "https://kobic.kr/chimerdb/download",
    ],
    "depmap": [
        "https://depmap.org/portal/download/",
    ],
}


def probe(url: str, timeout: int = 20) -> dict:
    r = requests.get(url, timeout=timeout, allow_redirects=True)
    return {
        "url": url,
        "status": r.status_code,
        "final_url": r.url,
        "content_type": r.headers.get("content-type", ""),
        "ok": r.ok,
        "len": len(r.text) if "text" in r.headers.get("content-type", "") else None,
    }


def extract_links(base: str, html: str) -> list[str]:
    hrefs = re.findall(r'href=["\']([^"\']+)["\']', html, flags=re.I)
    links = [urljoin(base, h) for h in hrefs]
    return [u for u in links if any(k in u.lower() for k in ["download", "tsv", "csv", "txt", "zip", "gz"])]


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (ROOT / "results" / "logs").mkdir(parents=True, exist_ok=True)
    report = {}

    for source, urls in CANDIDATES.items():
        report[source] = []
        source_dir = OUT / source
        source_dir.mkdir(parents=True, exist_ok=True)

        for u in urls:
            entry = {"probe": None, "candidate_links": [], "error": None}
            try:
                pr = requests.get(u, timeout=30)
                entry["probe"] = {
                    "status": pr.status_code,
                    "final_url": pr.url,
                    "ok": pr.ok,
                }
                if pr.ok and "text/html" in pr.headers.get("content-type", ""):
                    links = extract_links(pr.url, pr.text)
                    entry["candidate_links"] = links[:80]
            except Exception as e:  # noqa: BLE001
                entry["error"] = str(e)
            report[source].append({"url": u, **entry})

    LOG.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
