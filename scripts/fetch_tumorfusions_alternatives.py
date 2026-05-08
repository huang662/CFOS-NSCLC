#!/usr/bin/env python3
from __future__ import annotations
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
DROP = ROOT / "data" / "manual_drop"
DROP.mkdir(parents=True, exist_ok=True)

# Replacement sources for TumorFusions portal outages.
SOURCES = {
    "FusionGDB_TCGA_ChiTaRS_combined_fusions_hg19.txt": "https://ccsm.uth.edu/FusionGDB/tables/TCGA_ChiTaRS_combined_fusion_information_on_hg19.txt",
    "FusionGDB_ORF_analyzed_fgID.txt": "https://ccsm.uth.edu/FusionGDB/tables/TCGA_ChiTaRS_combined_fusion_ORF_analyzed_gencode_h19v19_fgID.txt",
    "FusionGDB_ORF_analyzed_with_breakpoints.txt": "https://ccsm.uth.edu/FusionGDB/tables/TCGA_ChiTaRS_combined_fusion_ORF_analyzed_gencode_h19v19.txt",
    "FusionGDB_inframe_num_samples.txt": "https://ccsm.uth.edu/FusionGDB/tables/In-frame_fgene_num_samples.txt",
    "FusionGDB_Tgene_domain_retention.txt": "https://ccsm.uth.edu/FusionGDB/tables/ORF_analyzed_fusions_with_ensembl_biomart_uniprot_FeatureRetained_tgene.txt",
    "FusionGDB_Hgene_domain_retention.txt": "https://ccsm.uth.edu/FusionGDB/tables/ORF_analyzed_fusions_with_ensembl_biomart_uniprot_FeatureRetained_hgene.txt",
}


def curl_download(url: str, out: Path) -> bool:
    cmd = [
        "curl", "-L", "--retry", "6", "--retry-delay", "5", "--connect-timeout", "20",
        "-C", "-", "-o", str(out), url
    ]
    p = subprocess.run(cmd, capture_output=True, text=True)
    ok = p.returncode == 0 and out.exists() and out.stat().st_size > 0
    if not ok and out.exists() and out.stat().st_size == 0:
        out.unlink(missing_ok=True)
    return ok


def main() -> None:
    success = 0
    fail = 0
    for name, url in SOURCES.items():
        out = DROP / name
        if out.exists() and out.stat().st_size > 0:
            print(f"skip existing: {name}")
            success += 1
            continue
        print(f"downloading: {name}")
        if curl_download(url, out):
            print(f"ok: {name} ({out.stat().st_size} bytes)")
            success += 1
        else:
            print(f"failed: {name}")
            fail += 1

    print(f"done success={success} fail={fail}")


if __name__ == "__main__":
    main()
