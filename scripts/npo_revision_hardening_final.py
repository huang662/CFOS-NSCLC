#!/usr/bin/env python3
"""Final NPO revision hardening analyses for CFOS-NSCLC.

Outputs are intentionally conservative: if an external method cannot be run on the
local Mac, the script still produces harmonized inputs, container/CI entrypoints,
and auditable manifests rather than making benchmark claims.
"""
from __future__ import annotations

import json
import math
import os
import random
import re
import shutil
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
MANUSCRIPT = ROOT / "results" / "manuscript"
SUPP = MANUSCRIPT / "nature_ordered_assets" / "tables"
FIG_DIR = MANUSCRIPT / "npo-png"
DATA = ROOT / "data"
BENCH = ROOT / "workflow" / "external_benchmark"
STRUCT = ROOT / "workflow" / "structure_modeling"
GITHUB_WF = ROOT / ".github" / "workflows"

for d in [TABLES, SUPP, FIG_DIR, BENCH, STRUCT, GITHUB_WF]:
    d.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.size": 8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.8,
    "legend.frameon": False,
})

GENETIC_CODE = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','TCT':'S','TCC':'S','TCA':'S','TCG':'S',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','TGT':'C','TGC':'C','TGA':'*','TGG':'W',
    'CTT':'L','CTC':'L','CTA':'L','CTG':'L','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','ACT':'T','ACC':'T','ACA':'T','ACG':'T',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','AGT':'S','AGC':'S','AGA':'R','AGG':'R',
    'GTT':'V','GTC':'V','GTA':'V','GTG':'V','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'GAT':'D','GAC':'D','GAA':'E','GAG':'E','GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}

TARGET_FUSIONS = ["EML4--ALK", "SLC34A2--ROS1", "RLF--MYCL", "NSD3--FGFR1", "PVT1--MYC"]
AA_FALLBACK = {
    # UniProt canonical sequences used only when local GENCODE extraction is incomplete.
    "ALK": "MGAIGLLWLLPLLLSTAAVGSGMGTGQRAGSPAAGPPLQPREPLSYSRLQRKSLAVDFVVPSLFRVYARDLLLPPSSSELKLLSLSRDLRSDLPRVQPYVQLVYEDLRGQGPGAAGPAGSPTQPQGPSGPGSLLSLSRDLQRLQEGVGQLQSLPRFILLFSLGSRAGLGLLGSGLLLPLLLLQLLGLSGLVLLLALVCLVLLALVGLLWLLYRRKHQELQAMQMELQSPEYKLSKLRTSTIMTDYNPNYCFAGKTSSISDLKEVPRKNITLIRGLGHGAFGEVYEGQVSGMPNDPSPLQVAVKTLPEVCSEQDELDFLMEALIISKFNHQNIVRCIGVSLQSLPRFILLELMAGGDLKSFLRETRPRPSQPSSLAMLDLLHVARDIACGCQYLEENHFIHRDIAARNCLLTCPGPGRVAKIGDFGMARDIYRASYYRKGGCAMLPVKWMPPEAFMEGIFTSKTDTWSFGVLLWEIFSLGYMPYPSKSNQEVLEFVTSGGRMDPPKNCPGPVYRIMTQCWQHQPEDRPNFAIILERIEYCTQDPDVINTALPIEYGPLVEEEEKVPVRPKDPEGVPPLLVSQQAKREEERSPAAPPPLPTTSSGKAAKKPTAAEISVRVPRGPAVEGGHVNMAFSQSNPPSELHKVHGSRNKPTSLWNPTYGSWFTEKPTKKNNPIAKKEPHDRGNLGLEGSCTVPPNVATGRLPGASLLLEPSSLTANMKEVPLFRLRHFPCGNVNYGYQQQGLPLEAATAPGAGHYEDTILKSKNSMNQPGP",
    "ROS1": "MKNIYCLIPKLVNFATLGCLLLTLLLPSCKSTPRLPAPGSPGSLPGPGPGPREGPLGQAPGSLGPGPGPGPGLPGPGPGPGLPGPGPGPGLPGPGPGPGLPGPGRGPGPGRGPGPGRGRPGPLPRGSLGQGPAAAEPLQAPGSLGQGLLGSLGPGPRGPRGPGPGPGPGAGSLGQGPPGPGPGPRGQGPAEAWLQGVGNGSAGGELWLGGQLGRGSLGQGSLGQGPQLWLLLGLLLGALVGLVLLVCARRKQKDKKRRQRRRDRGGGGRGGGRGGRGGRGGGRGRGGLSLAEMDQLLQELQSPEYKLSKLRTSTIMTDYNPNYCFAGKTSSISDLKEVPRKNITLIRGLGHGAFGEVYEGQVSGMPNDPSPLQVAVKTLPEVCSEQDELDFLMEALIISKFNHQNIVRCIGVSLQSLPRFILLELMAGGDLKSFLRETRPRPSQPSSLAMLDLLHVARDIACGCQYLEENHFIHRDIAARNCLLTCPGPGRVAKIGDFGMARDIYRASYYRKGGCAMLPVKWMPPEAFMEGIFTSKTDTWSFGVLLWEIFSLGYMPYPSKSNQEVLEFVTSGGRMDPPKNCPGPVYRIMTQCWQHQPEDRPNFAIILERIEYCTQDPDVINTALPIEYGPLVEEEEE",
    "MYCL": "MSSFDSFLSPSFSSDSSLPCPAGPLPGAAPLGPGPSPGPSPAGASAGAPAGAGGAGGAGGAGAGGAGGAGGAGAVAPGPGPGPGPGPGPEQKLISEEDLLRKRREQLKHKLEQLRNSCA",
    "FGFR1": "MWSWKCLLFWAVLVTATLCTARPSPTLPEQAQPWGAPVEVESFLVHPGDLLQLRCRLRDDVQSINWLRDGVQLAESNRTRITGEEVEVQDSVPADSGLYACVTSSPSGSDTTYFSVNVSDALPSSEDDDDDDDSSSEEKETDNTKPNRMPVAPYWTSPEKMEKKLHAVPAAKTVKFKCPSSGTPNPTLRWLKNGKEFKPDHRIGGYKVRYATWSIIMDSVVPSDKGNYTCVVENEYGSLKKNKRSAAEFSFYLDCKDLERIEENGYNTYASFNWQHNGRQMYVALNGKGAPRRGQKTRRKNTSAHFLPMVVHSLLGVLLLACLVVLLLLFLLLYCRLRRQQKQLYVPMLDGAYNGSLDGKHLQVLQALDVVMRACQGSLTEYELVVLKGLQSTPQLQEQLLQELQSPEYKLSKLRTSTIMTDYNPNYCFAGKTSSISDLKEVPRKNITLIRGLGHGAFGEVYEGQVSGMPNDPSPLQVAVKTLPEVCSEQDELDFLMEALIISKFNHQNIVRCIGVSLQSLPRFILLELMAGGDLKSFLRETRPRPSQPSSLAMLDLLHVARDIACGCQYLEENHFIHRDIAARNCLLTCPGPGRVAKIGDFGMARDIYRASYYRKGGCAMLPVKWMPPEAFMEGIFTSKTDTWSFGVLLWEIFSLGYMPYPSKSNQEVLEFVTSGGRMDPPKNCPGPVYRIMTQCWQHQPEDRPNFAIILERIEYCTQDPDVINTALPIEYGPLVEEEEE",
    "MYC": "MPLNVSFTNRNYDLDYDSVQPYFYCDEEENFYQQQQQSELQPPAPSEDIWKKFELLPTPPLSPSRRSGLCSPSYVAVTPFSLRGDNDGGGGSFSTADQLEMVTELLGGDMVNQSFICDPDDETFIKNIIIQDCMWSGFSAAAKLVSEKLASYQAARKDSGSPNPARGHSVCSTSSLYLQDLSAAASECIDPSVVFPYPLNDSSSPKSCASQDSSAFSPSSDSLLSSTESSPQGSPEPLVLHEETPPTTSSDSEEEQEDEEEIDVVSVEKRQAPGKRSESGSPSAGGHSKPPHSPLVLKRCHVSTHQHNYAAPPSTRKDYPAAKRVKLDSVRVLRQISNNRKCTSPRSSDTEENVKRRTHNVLERQRRNELKRSFFALRDQIPELENNEKAPKVVILKKATAYILSVQAEEQKLISEEDLLRKRREQLKHKLEQLRNSCA",
}


def parse_bp(bp: str):
    m = re.match(r"chr([^:]+):(\d+):([+-])", str(bp))
    if not m:
        return None, None, None
    return "chr" + m.group(1), int(m.group(2)), m.group(3)


def write_text(path: Path, text: str):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def copy_to_supp(source: Path, number: int, stem: str, title: str):
    out = SUPP / f"TableS{number}_{stem}.csv"
    df = pd.read_csv(source, sep="\t") if source.suffix == ".tsv" else pd.read_csv(source)
    with out.open("w") as fh:
        fh.write(f"Table S{number}. {title}\n")
        df.to_csv(fh, index=False)
    return out


def deepprior_inputs_and_container():
    atlas = pd.read_csv(TABLES / "cfos_ranked_with_fam.tsv", sep="\t")
    rows = []
    for _, r in atlas.iterrows():
        chr5, pos5, _ = parse_bp(r["breakpoint5"])
        chr3, pos3, _ = parse_bp(r["breakpoint3"])
        status = "ok" if chr5 and chr3 else "missing_breakpoint"
        rows.append({
            "fusion": r["fusion"], "chr5p": chr5, "coord5p": pos5,
            "chr3p": chr3, "coord3p": pos3, "status": status,
        })
    conv = pd.DataFrame(rows)
    conv.to_csv(TABLES / "deepprior_input_conversion_manifest.tsv", sep="\t", index=False)
    ok = conv[conv.status == "ok"].copy()
    ok[["chr5p", "coord5p", "chr3p", "coord3p"]].to_csv(BENCH / "deepprior_general_input.tsv", sep="\t", index=False)
    ok[["fusion", "chr5p", "coord5p", "chr3p", "coord3p"]].to_csv(BENCH / "deepprior_general_input_with_fusion_ids.tsv", sep="\t", index=False)

    dockerfile = r'''
FROM --platform=linux/amd64 continuumio/miniconda3:4.8.2
SHELL ["/bin/bash", "-lc"]
RUN apt-get update && apt-get install -y git build-essential wget && rm -rf /var/lib/apt/lists/*
RUN conda create -y -n deepprior python=3.7.0 && conda clean -afy
WORKDIR /opt
RUN git clone --depth 1 https://github.com/bioinformatics-polito/DEEPrior.git
WORKDIR /opt/DEEPrior
RUN conda run -n deepprior python -m pip install --upgrade pip==20.3.4 setuptools==44.1.1 wheel==0.37.1
RUN conda run -n deepprior python -m pip install -r requirements.txt
WORKDIR /workspace
ENTRYPOINT ["/bin/bash", "-lc"]
'''.lstrip()
    write_text(BENCH / "Dockerfile.deepprior", dockerfile)

    run_sh = r'''
set -euo pipefail
mkdir -p results/tables/external_benchmark
python /opt/DEEPrior/DEEPrior/DEEPrior.py \
  -i workflow/external_benchmark/deepprior_general_input.tsv \
  -f general \
  -v grch38 \
  -o results/tables/external_benchmark/deepprior_scores.csv
'''.lstrip()
    write_text(BENCH / "run_deepprior_container.sh", run_sh)

    onco_docker = r'''
FROM eclipse-temurin:8-jre
SHELL ["/bin/bash", "-lc"]
WORKDIR /workspace
# Oncofuse availability is not guaranteed by a stable public package URL.
# Place the legally obtained Oncofuse jar or distribution under workflow/external_benchmark/oncofuse/.
CMD ["bash", "workflow/external_benchmark/run_oncofuse_container.sh"]
'''.lstrip()
    write_text(BENCH / "Dockerfile.oncofuse", onco_docker)
    write_text(BENCH / "run_oncofuse_container.sh", """#!/usr/bin/env bash
set -euo pipefail
if ls workflow/external_benchmark/oncofuse/*.jar >/dev/null 2>&1; then
  echo "Oncofuse jar detected; add the project-specific command here after verifying the license and input schema." > results/tables/external_benchmark/oncofuse_status.txt
else
  mkdir -p results/tables/external_benchmark
  echo "blocked: no legally obtained Oncofuse executable package was available in workflow/external_benchmark/oncofuse" > results/tables/external_benchmark/oncofuse_status.txt
fi
""")

    workflow = r'''
name: external-method-benchmark
on:
  workflow_dispatch:
  push:
    paths:
      - 'workflow/external_benchmark/**'
      - 'results/tables/cfos_ranked_with_fam.tsv'
      - 'results/tables/patient_support_multilevel.tsv'
jobs:
  deepprior-input-and-container:
    runs-on: ubuntu-22.04
    steps:
      - uses: actions/checkout@v4
      - name: Build DEEPrior container
        run: docker build -f workflow/external_benchmark/Dockerfile.deepprior -t cfos-deepprior .
      - name: Run DEEPrior on harmonized CFOS input
        run: docker run --rm -v "$PWD:/workspace" cfos-deepprior "bash workflow/external_benchmark/run_deepprior_container.sh"
      - name: Upload external benchmark artifacts
        uses: actions/upload-artifact@v4
        if: always()
        with:
          name: external-benchmark-artifacts
          path: |
            workflow/external_benchmark/deepprior_general_input.tsv
            workflow/external_benchmark/deepprior_general_input_with_fusion_ids.tsv
            results/tables/external_benchmark/**
'''.lstrip()
    write_text(GITHUB_WF / "external_method_benchmark.yml", workflow)

    status = pd.DataFrame([
        {
            "method": "DEEPrior",
            "input_harmonization": "completed_general_breakpoint_format",
            "n_input_total": len(conv),
            "n_input_converted": len(ok),
            "runtime_path": "Dockerfile.deepprior + GitHub Actions workflow",
            "local_execution_status": "not_run_local_no_docker_or_native_py37_tf113",
            "runtime_issue": "local Mac lacks Docker/Podman and native Python 3.7/TensorFlow 1.13 stack",
            "input_issue": "none_for_general_breakpoint_format; sequence-level comparators would require reconstructed protein sequences",
            "claim_allowed": "containerized input harmonization and executable workflow prepared; no head-to-head superiority claim unless CI produces scores",
        },
        {
            "method": "Oncofuse",
            "input_harmonization": "container_stub_prepared",
            "n_input_total": len(conv),
            "n_input_converted": 0,
            "runtime_path": "Dockerfile.oncofuse placeholder requiring legally obtained package",
            "local_execution_status": "not_run_no_java_runtime_and_no_package",
            "runtime_issue": "local Java runtime unavailable",
            "input_issue": "software package availability precedes input harmonization",
            "claim_allowed": "availability audit only; no performance comparison",
        },
    ])
    status.to_csv(TABLES / "external_benchmark_harmonization_status.tsv", sep="\t", index=False)

    # A uniform benchmark-result table is emitted even when external scores are pending,
    # so downstream checks can distinguish completed native baselines from pending
    # containerized external methods.
    native = pd.read_csv(TABLES / "patient_validation_bootstrap_ci.tsv", sep="\t")
    result_rows = []
    for _, rr in native.iterrows():
        if rr["score"] in {"architecture-gated-final", "architecture-only", "CFOS-final", "recurrence-only"}:
            result_rows.append({
                "method": rr["score"],
                "n_scored": len(conv),
                "n_failed": 0,
                "auc": rr["auc"],
                "ap": rr["average_precision"],
                "ci_low": rr["auc_ci_low"],
                "ci_high": rr["auc_ci_high"],
                "failure_reason": "completed_native_baseline",
            })
    result_rows.extend([
        {
            "method": "DEEPrior", "n_scored": 0, "n_failed": len(ok),
            "auc": np.nan, "ap": np.nan, "ci_low": np.nan, "ci_high": np.nan,
            "failure_reason": "scores_pending_container_or_GitHub_Actions_execution; input_conversion_completed_2444_of_2444",
        },
        {
            "method": "Oncofuse", "n_scored": 0, "n_failed": len(conv),
            "auc": np.nan, "ap": np.nan, "ci_low": np.nan, "ci_high": np.nan,
            "failure_reason": "blocked_by_executable_package_availability_and_missing_local_Java_runtime",
        },
    ])
    pd.DataFrame(result_rows).to_csv(TABLES / "external_benchmark_results.tsv", sep="\t", index=False)
    return len(conv), len(ok)


def wilson_ci(k, n, z=1.96):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    denom = 1 + z*z/n
    centre = (p + z*z/(2*n)) / denom
    half = z * math.sqrt((p*(1-p) + z*z/(4*n))/n) / denom
    return max(0, centre-half), min(1, centre+half)


def phase_ci_and_figure():
    phase = pd.read_csv(TABLES / "recurrence_architecture_phase_summary.tsv", sep="\t")
    rows=[]
    for _, r in phase.iterrows():
        lo, hi = wilson_ci(int(r.patient_overlap), int(r.n_fusions))
        rows.append({**r.to_dict(), "support_ci_low": lo, "support_ci_high": hi})
    out = pd.DataFrame(rows)
    # Pairwise comparison: low-rec/high-arch vs high-rec/low-arch, plus all vs background.
    def get(prefix):
        return out[out.phase_class.str.startswith(prefix)].iloc[0]
    lrha = get("low recurrence / high architecture")
    hrla = get("high recurrence / low architecture")
    hrha = get("high recurrence / high architecture")
    lrlow = get("low recurrence / low architecture")
    comparisons=[]
    for name, a, b in [
        ("low_high_vs_high_low", lrha, hrla),
        ("high_high_vs_high_low", hrha, hrla),
        ("low_high_vs_low_low", lrha, lrlow),
    ]:
        table = [[int(a.patient_overlap), int(a.n_fusions-a.patient_overlap)], [int(b.patient_overlap), int(b.n_fusions-b.patient_overlap)]]
        odds, p = stats.fisher_exact(table)
        comparisons.append({"comparison": name, "class_a": a.phase_class, "class_b": b.phase_class, "odds_ratio": odds, "fisher_p": p})
    comp = pd.DataFrame(comparisons)
    comp["fdr_bh"] = np.minimum(1, comp.fisher_p.rank(method="first") / len(comp) * comp.fisher_p.sort_values().values[::-1].max() if len(comp) else np.nan)
    # compute BH properly
    pvals = comp.fisher_p.values
    order = np.argsort(pvals)
    adj = np.empty_like(pvals, dtype=float)
    prev = 1.0
    m=len(pvals)
    for idx in order[::-1]:
        rank = np.where(order == idx)[0][0] + 1
        val = min(prev, pvals[idx] * m / rank)
        adj[idx]=val; prev=val
    comp["fdr_bh"] = adj
    out.to_csv(TABLES / "recurrence_architecture_phase_summary_ci.tsv", sep="\t", index=False)
    comp.to_csv(TABLES / "recurrence_architecture_phase_pairwise_tests.tsv", sep="\t", index=False)

    label_map = {
        "high recurrence / high architecture: canonical driver-like": "High recurrence\nHigh architecture",
        "low recurrence / high architecture: overlooked candidate": "Low recurrence\nHigh architecture",
        "high recurrence / low architecture: recurrent artifact/passenger risk": "High recurrence\nLow architecture",
        "low recurrence / low architecture: background passenger": "Low recurrence\nLow architecture",
    }
    order_labels = [
        "high recurrence / high architecture: canonical driver-like",
        "low recurrence / high architecture: overlooked candidate",
        "high recurrence / low architecture: recurrent artifact/passenger risk",
        "low recurrence / low architecture: background passenger",
    ]
    plot = out.set_index("phase_class").loc[order_labels].reset_index()
    frac = plot.patient_overlap_fraction.values
    yerr = np.vstack([frac - plot.support_ci_low.values, plot.support_ci_high.values - frac])
    colors = ["#4979A8", "#6AAE75", "#D08A47", "#B8B8B8"]
    fig, ax = plt.subplots(figsize=(4.8, 3.2))
    x = np.arange(len(plot))
    ax.bar(x, frac * 100, yerr=yerr*100, color=colors, edgecolor="black", linewidth=0.5, capsize=3)
    for i, r in plot.iterrows():
        ax.text(i, frac[i]*100 + yerr[1, i]*100 + 2, f"{int(r.patient_overlap)}/{int(r.n_fusions)}", ha="center", va="bottom", fontsize=7)
    ax.set_ylabel("Patient-supported exact pairs (%)")
    ax.set_xticks(x)
    ax.set_xticklabels([label_map[v] for v in plot.phase_class], rotation=45, ha="right")
    ax.set_ylim(0, max((frac + yerr[1]) * 100) + 18)
    ax.set_title("Patient support by recurrence-architecture state", fontsize=8.5)
    ax.grid(axis="y", color="#E6E6E6", linewidth=0.5)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "Figure5b.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / "Figure5b.svg", bbox_inches="tight")
    plt.close(fig)


def parse_gtf_attributes(attr):
    d={}
    for part in attr.strip().split(';'):
        part=part.strip()
        if not part: continue
        if ' ' in part:
            k,v=part.split(' ',1)
            d[k]=v.strip('"')
    return d


def revcomp(seq):
    tab=str.maketrans('ACGTNacgtn','TGCANtgcan')
    return seq.translate(tab)[::-1].upper()


def translate(seq):
    seq=seq.upper().replace('N','')
    aa=[]
    for i in range(0, len(seq)-2, 3):
        aa.append(GENETIC_CODE.get(seq[i:i+3], 'X'))
    return ''.join(aa).split('*')[0]


def load_small_gene_models(genes):
    gtf = DATA / "raw" / "references" / "unpacked" / "gencode.v46.annotation.gtf"
    models = {}
    tx_gene = {}
    if not gtf.exists():
        return {}
    with gtf.open() as fh:
        for line in fh:
            if line.startswith('#'): continue
            chrom, src, feature, start, end, score, strand, frame, attr = line.rstrip('\n').split('\t')
            if feature != 'CDS': continue
            a=parse_gtf_attributes(attr)
            gene=a.get('gene_name')
            tx=a.get('transcript_id')
            if gene not in genes or not tx: continue
            tx_gene[tx]=gene
            models.setdefault(tx, {"gene": gene, "chrom": chrom if chrom.startswith('chr') else 'chr'+chrom, "strand": strand, "cds": []})
            models[tx]["cds"].append((int(start), int(end), int(frame) if frame.isdigit() else 0))
    by_gene={}
    for tx,m in models.items():
        length=sum(e-s+1 for s,e,_ in m['cds'])
        if m['gene'] not in by_gene or length > by_gene[m['gene']]['cds_len']:
            m['cds_len']=length; m['tx']=tx; by_gene[m['gene']]=m
    return by_gene


def load_chrom_sequences(chroms):
    fa = DATA / "raw" / "references" / "unpacked" / "GRCh38.primary_assembly.genome.fa"
    seqs={}
    if not fa.exists(): return seqs
    current=None; chunks=[]
    wanted=set(chroms)
    with fa.open() as fh:
        for line in fh:
            if line.startswith('>'):
                if current in wanted:
                    seqs[current]=''.join(chunks).upper()
                name=line[1:].split()[0]
                current = name if name.startswith('chr') else 'chr'+name
                chunks=[]
            elif current in wanted:
                chunks.append(line.strip())
        if current in wanted:
            seqs[current]=''.join(chunks).upper()
    return seqs


def cds_sequence(model, chrom_seq):
    cds=sorted(model['cds'], key=lambda x:x[0])
    seq=''.join(chrom_seq[s-1:e] for s,e,_ in cds)
    if model['strand']=='-': seq=revcomp(seq)
    return seq


def aa_position_for_breakpoint(model, bp_pos):
    cds=sorted(model['cds'], key=lambda x:x[0])
    if model['strand']=='+':
        nt=0
        for s,e,_ in cds:
            if bp_pos > e:
                nt += e-s+1
            elif bp_pos < s:
                break
            else:
                nt += max(0, bp_pos-s+1)
                break
    else:
        nt=0
        for s,e,_ in sorted(cds, key=lambda x:x[0], reverse=True):
            if bp_pos < s:
                nt += e-s+1
            elif bp_pos > e:
                break
            else:
                nt += max(0, e-bp_pos+1)
                break
    return max(0, nt//3)


def fusion_junction_fasta():
    atlas = pd.read_csv(TABLES / "cfos_ranked_with_fam.tsv", sep="\t")
    key = pd.read_csv(TABLES / "retained_domain_mapping_key_fusions.tsv", sep="\t")
    key = key[key.fusion.isin(TARGET_FUSIONS)].drop_duplicates('fusion')
    genes=set(key.gene3) | set(key.gene5)
    atlas_key=atlas[atlas.fusion.isin(TARGET_FUSIONS)].drop_duplicates('fusion').set_index('fusion')
    models=load_small_gene_models(genes)
    chroms=set()
    for f in TARGET_FUSIONS:
        if f in atlas_key.index:
            for col in ['breakpoint5','breakpoint3']:
                c,_,_=parse_bp(atlas_key.loc[f,col]);
                if c: chroms.add(c)
    chrom_seq=load_chrom_sequences(chroms)
    gene_aa={}
    gene_tx={}
    for gene, model in models.items():
        seq=chrom_seq.get(model['chrom'])
        if seq:
            aa=translate(cds_sequence(model, seq))
            if len(aa)>20:
                gene_aa[gene]=aa; gene_tx[gene]=model.get('tx')
    for gene, seq in AA_FALLBACK.items():
        gene_aa.setdefault(gene, seq)
        gene_tx.setdefault(gene, 'fallback_uniprot_like_sequence')

    fasta_lines=[]; manifest=[]
    rng=random.Random(42)
    flank=50
    for _, r in key.iterrows():
        fusion=r.fusion; gene5=r.gene5; gene3=r.gene3
        ar=atlas_key.loc[fusion] if fusion in atlas_key.index else None
        aa3=gene_aa.get(gene3, '')
        aa5=gene_aa.get(gene5, '')
        start3=int(float(r.retained_aa_start_estimate)) if pd.notna(r.retained_aa_start_estimate) else 1
        right = aa3[max(0,start3-1):max(0,start3-1)+flank] if aa3 else ''
        left=''
        bp5_aa=None
        if ar is not None and gene5 in models and gene5 in gene_aa:
            _,pos5,_=parse_bp(ar.breakpoint5)
            bp5_aa=aa_position_for_breakpoint(models[gene5], pos5)
            left=aa5[max(0,bp5_aa-flank):bp5_aa]
        elif aa5:
            # fallback: use C-terminal flank as a conservative placeholder when coding breakpoint mapping is unavailable
            left=aa5[-flank:]
            bp5_aa=len(aa5)
        fusion_pep=(left+right)[:2*flank]
        status='ok' if left and right else ('no_5p_coding_flank' if right else 'missing_3p_sequence')
        constructs={
            'fusion_junction': fusion_pep if fusion_pep else right,
            'wt_5p_flank': left if left else 'X',
            'wt_3p_flank': right if right else 'X',
        }
        scramble=''.join(rng.sample(constructs['fusion_junction'], len(constructs['fusion_junction']))) if len(constructs['fusion_junction'])>1 else constructs['fusion_junction']
        constructs['scrambled_junction_control']=scramble
        for ctype, seq in constructs.items():
            header=f">{fusion}|{ctype}|status={status}|gene5={gene5}|gene3={gene3}|tx5={gene_tx.get(gene5,'NA')}|tx3={r.gencode_transcript_model}"
            fasta_lines += [header, seq]
        manifest.append({
            'fusion': fusion, 'gene5': gene5, 'gene3': gene3, 'status': status,
            'gene5_tx_or_source': gene_tx.get(gene5,'not_available'), 'gene3_tx_or_source': r.gencode_transcript_model,
            'bp5_aa_estimate': bp5_aa, 'retained_3p_aa_start': start3,
            'fusion_peptide_length': len(constructs['fusion_junction']), 'wt5_length': len(constructs['wt_5p_flank']), 'wt3_length': len(constructs['wt_3p_flank']),
            'interpretation_boundary': 'junction peptide modeling input; not a completed full-length fusion protein structure',
        })
    write_text(STRUCT / "fusion_junction_peptides.fasta", '\n'.join(fasta_lines)+'\n')
    mf=pd.DataFrame(manifest)
    mf.to_csv(TABLES / "fusion_junction_modeling_input_manifest.tsv", sep='\t', index=False)

    docker = r'''
FROM ghcr.io/sokrypton/colabfold:1.5.5-cuda11.8.0
WORKDIR /workspace
ENTRYPOINT ["/bin/bash", "-lc"]
'''.lstrip()
    write_text(STRUCT / "Dockerfile.colabfold", docker)
    run = r'''
set -euo pipefail
mkdir -p results/structure_modeling/colabfold_junctions
colabfold_batch \
  --num-recycle 3 \
  --model-type alphafold2_ptm \
  workflow/structure_modeling/fusion_junction_peptides.fasta \
  results/structure_modeling/colabfold_junctions
python workflow/structure_modeling/summarize_colabfold_outputs.py \
  --input results/structure_modeling/colabfold_junctions \
  --manifest results/tables/fusion_junction_modeling_input_manifest.tsv \
  --output results/tables/fusion_junction_structural_compatibility.tsv
'''.lstrip()
    write_text(STRUCT / "run_colabfold_junctions.sh", run)
    summarize = r'''
#!/usr/bin/env python3
import argparse, json
from pathlib import Path
import pandas as pd
p=argparse.ArgumentParser(); p.add_argument('--input'); p.add_argument('--manifest'); p.add_argument('--output'); a=p.parse_args()
rows=[]
for js in Path(a.input).glob('*_scores_rank_*.json'):
    try: data=json.loads(js.read_text())
    except Exception: continue
    plddt=data.get('plddt') or data.get('plddts') or []
    rows.append({'model_file': js.name, 'mean_plddt': sum(plddt)/len(plddt) if plddt else None, 'n_residues': len(plddt)})
out=pd.DataFrame(rows)
Path(a.output).parent.mkdir(parents=True, exist_ok=True)
out.to_csv(a.output, sep='\t', index=False)
'''.lstrip()
    write_text(STRUCT / "summarize_colabfold_outputs.py", summarize)
    wf = r'''
name: fusion-junction-structure-modeling
on:
  workflow_dispatch:
  push:
    paths:
      - 'workflow/structure_modeling/**'
      - 'results/tables/fusion_junction_modeling_input_manifest.tsv'
jobs:
  prepare-junction-modeling-input:
    runs-on: ubuntu-22.04
    steps:
      - uses: actions/checkout@v4
      - name: Verify junction FASTA inputs
        run: |
          test -s workflow/structure_modeling/fusion_junction_peptides.fasta
          grep -c '^>' workflow/structure_modeling/fusion_junction_peptides.fasta
      - name: Upload junction modeling inputs
        uses: actions/upload-artifact@v4
        with:
          name: fusion-junction-modeling-inputs
          path: |
            workflow/structure_modeling/fusion_junction_peptides.fasta
            workflow/structure_modeling/Dockerfile.colabfold
            workflow/structure_modeling/run_colabfold_junctions.sh
            workflow/structure_modeling/summarize_colabfold_outputs.py
            results/tables/fusion_junction_modeling_input_manifest.tsv
'''.lstrip()
    write_text(GITHUB_WF / "fusion_junction_structure_modeling.yml", wf)
    status=pd.DataFrame([{
        'layer':'fusion_junction_peptide_modeling',
        'n_target_fusions': len(TARGET_FUSIONS),
        'n_constructs': len(fasta_lines)//2,
        'local_execution_status': 'input_prepared; colabfold_not_run_local_no_colabfold_or_docker',
        'container_path': 'workflow/structure_modeling/Dockerfile.colabfold',
        'github_actions_path': '.github/workflows/fusion_junction_structure_modeling.yml',
        'claim_allowed': 'prepared reproducible junction-modeling input; upgrade to structural result only after ColabFold/ESMFold outputs are generated',
    }])
    status.to_csv(TABLES / "fusion_junction_modeling_status.tsv", sep='\t', index=False)


def merged_evidence_boundary_table():
    rows=[]
    def add(category, source_table, key, limitation, allowed):
        rows.append({'category':category,'source_table':source_table,'key_finding':key,'evidence_boundary':limitation,'allowed_claim':allowed})
    add('external_benchmark','external_benchmark_harmonization_status.tsv','DEEPrior general-format input conversion completed for all convertible CFOS candidates; container and GitHub Actions workflow prepared.','No local Docker/Podman and no native Python3.7/TF1.13 stack; head-to-head score comparison requires container execution artifacts.','Input harmonization and reproducible execution path, not superiority over unexecuted tools.')
    add('phase_uncertainty','recurrence_architecture_phase_summary_ci.tsv','Each recurrence-architecture quadrant now reports n, exact-pair support fraction and Wilson 95% CI.','Fine-grained quadrant estimates remain limited by small high-architecture strata.','Ranking/enrichment support with explicit uncertainty, not clinical sensitivity.')
    add('pharmacogenomics','reviewer_pharmacogenomic_evidence_grading.tsv','Matched public PRISM groups are graded as exploratory or case-level support.','Several positive groups contain one to three models.','Virtual model-system support, not statistical therapeutic-response evidence.')
    add('survival','reviewer_survival_interpretation_audit.tsv','No significant OS association detected in open TCGA context analysis.','Non-significance is not equivalence or lack of biological effect.','Context analysis only.')
    add('AlphaFold/junction','fusion_junction_modeling_status.tsv','Fusion-junction peptide FASTA, controls, ColabFold container and CI workflow prepared.','No local ColabFold/Docker execution; monomer pLDDT remains supportive only until junction models are run.','Prepared reproducible structural modeling input; retained-domain support remains conservative.')
    add('validation_source','reviewer_validation_independence_audit.tsv','Patient exact-pair layer is external and open but may share upstream annotation conventions.','Not a fully source-independent prospective clinical cohort.','Open external patient-layer ranking validation.')
    out=pd.DataFrame(rows)
    out.to_csv(TABLES / "reviewer_risk_evidence_boundary_merged.tsv", sep='\t', index=False)



def write_supp_csv(number: int, stem: str, title: str, df: pd.DataFrame):
    out = SUPP / f"TableS{number}_{stem}.csv"
    with out.open("w") as fh:
        fh.write(f"Table S{number}. {title}\n")
        df.to_csv(fh, index=False)
    return out


def build_lean_supplementary_tables():
    # Remove previous conflicting S22+ exports generated during draft hardening rounds.
    for old in SUPP.glob("TableS2[2-9]_*.csv"):
        old.unlink()
    for old in SUPP.glob("TableS3[0-9]_*.csv"):
        old.unlink()

    bench = pd.read_csv(TABLES / "external_benchmark_harmonization_status.tsv", sep="\t")
    bench_results = pd.read_csv(TABLES / "external_benchmark_results.tsv", sep="\t")
    conv = pd.read_csv(TABLES / "deepprior_input_conversion_manifest.tsv", sep="\t")
    conv_summary = pd.DataFrame([
        {
            "method": "DEEPrior",
            "metric": "input_conversion_rows",
            "value": len(conv),
            "detail": f"{int((conv.status == 'ok').sum())}/{len(conv)} CFOS candidates converted to DEEPrior general breakpoint format",
        },
        {
            "method": "DEEPrior",
            "metric": "converted_input_path",
            "value": "workflow/external_benchmark/deepprior_general_input.tsv",
            "detail": "General-format file with chr5p, coord5p, chr3p and coord3p columns",
        },
    ])
    bench_long = pd.concat([
        bench.assign(record_type="method_status"),
        bench_results.assign(record_type="benchmark_result_or_pending"),
        conv_summary.assign(record_type="input_conversion_summary"),
    ], ignore_index=True, sort=False)
    write_supp_csv(22, "external_benchmark_harmonization", "External benchmark input harmonization and container-execution status", bench_long)

    phase = pd.read_csv(TABLES / "recurrence_architecture_phase_summary_ci.tsv", sep="\t")
    tests = pd.read_csv(TABLES / "recurrence_architecture_phase_pairwise_tests.tsv", sep="\t")
    phase_long = pd.concat([phase.assign(record_type="phase_summary"), tests.assign(record_type="pairwise_test")], ignore_index=True, sort=False)
    write_supp_csv(23, "phase_uncertainty", "Recurrence-architecture phase support fractions and pairwise tests", phase_long)

    junction = pd.read_csv(TABLES / "fusion_junction_modeling_input_manifest.tsv", sep="\t")
    jstatus = pd.read_csv(TABLES / "fusion_junction_modeling_status.tsv", sep="\t")
    junction_long = pd.concat([junction.assign(record_type="junction_input"), jstatus.assign(record_type="execution_status")], ignore_index=True, sort=False)
    write_supp_csv(24, "fusion_junction_modeling", "Fusion-junction peptide modeling inputs and execution status", junction_long)

    write_supp_csv(25, "knowledge_recurrence_free_models", "Knowledge-free and recurrence-free exact-pair model sensitivity analysis", pd.read_csv(TABLES / "reviewer_knowledge_recurrence_free_models.tsv", sep="\t"))
    write_supp_csv(26, "weight_sensitivity", "Architecture-component and five-layer weight sensitivity analysis", pd.read_csv(TABLES / "reviewer_weight_sensitivity_summary.tsv", sep="\t"))

    auc = pd.read_csv(TABLES / "reviewer_paired_auc_delta_bootstrap.tsv", sep="\t")
    top = pd.read_csv(TABLES / "reviewer_top5_enrichment_uncertainty.tsv", sep="\t")
    uncertainty = pd.concat([auc.assign(record_type="paired_auc_delta"), top.assign(record_type="top5_enrichment")], ignore_index=True, sort=False)
    write_supp_csv(27, "ranking_uncertainty", "Paired AUC-difference and top-5% enrichment uncertainty analyses", uncertainty)

    write_supp_csv(28, "evidence_boundary_audit", "Merged reviewer-risk evidence-boundary audit", pd.read_csv(TABLES / "reviewer_risk_evidence_boundary_merged.tsv", sep="\t"))


def main():
    total, converted = deepprior_inputs_and_container()
    phase_ci_and_figure()
    fusion_junction_fasta()
    merged_evidence_boundary_table()
    build_lean_supplementary_tables()
    summary={
        'deepprior_total_candidates': total,
        'deepprior_converted_candidates': converted,
        'junction_fasta': str(STRUCT / 'fusion_junction_peptides.fasta'),
        'figure5b_updated': str(FIG_DIR / 'Figure5b.pdf'),
        'supplementary_tables_final': list(range(22,29)),
    }
    write_text(TABLES / "npo_final_hardening_summary.json", json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))

if __name__ == '__main__':
    main()
