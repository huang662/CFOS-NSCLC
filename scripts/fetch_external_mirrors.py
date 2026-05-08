#!/usr/bin/env python3
from __future__ import annotations
import json
from pathlib import Path
import requests

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "external"
LOG = ROOT / "results" / "logs" / "mirror_fetch_log.json"

MIRRORS = {
    "tumorfusions": [
        "https://raw.githubusercontent.com/NCIP/tumorfusions/master/README.md",
    ],
    "chimerdb": [
        "https://kobic.kr/chimerdb/",
    ],
    "depmap": [
        "https://depmap.org/portal/download/",
        "https://ndownloader.figshare.com/files/"
    ],
}


def try_fetch(url: str):
    try:
        r = requests.get(url, timeout=30, allow_redirects=True)
        return {
            "url": url,
            "status": r.status_code,
            "ok": r.ok,
            "final_url": r.url,
            "content_type": r.headers.get("content-type", ""),
            "size": len(r.content),
        }
    except Exception as e:
        return {"url": url, "error": str(e), "ok": False}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (ROOT / "results" / "logs").mkdir(parents=True, exist_ok=True)
    report = {}

    for src, urls in MIRRORS.items():
        d = OUT / src
        d.mkdir(parents=True, exist_ok=True)
        report[src] = []
        for u in urls:
            info = try_fetch(u)
            report[src].append(info)
            if info.get("ok") and info.get("size", 0) > 0 and "text" in info.get("content_type", ""):
                safe_name = u.replace("https://", "").replace("/", "_")[:120] + ".txt"
                (d / safe_name).write_bytes(requests.get(u, timeout=30).content)

    LOG.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"Wrote mirror log: {LOG}")


if __name__ == "__main__":
    main()
