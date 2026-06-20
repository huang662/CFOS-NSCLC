#!/usr/bin/env python3
"""
expand_atlas_with_fusiongdb.py — 利用FusionGDB+TCGA+ChiTaRS数据库扩展CFOS融合图谱。

利用FusionGDB+TCGA+ChiTaRS数据库（65,780条记录）扩展CFOS融合图谱。

处理逻辑：
  a. 标准化基因名为大写
  b. 过滤：只保留TCGA来源的记录（肺癌相关LUAD/LUSC）
  c. 过滤：排除线粒体/核糖体/免疫球蛋白基因
  d. 统计每个融合在TCGA中的出现次数（作为recurrence）
  e. 与现有DepMap图谱合并：新增的融合标记source="FusionGDB_TCGA"
  f. 对新增融合：如果gene3是已知激酶，标记domain_kinase_retained=1

注意：本脚本需要在conda环境中运行，以避免TRAE污染的PYTHONHOME问题。
  用法示例：
    conda activate cfos && python scripts/expand_atlas_with_fusiongdb.py
"""

from __future__ import annotations

import json
import logging
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# 路径配置
# ---------------------------------------------------------------------------
ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
DATA_EXT = ROOT / "data" / "external"

TABLES.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# 日志配置
# ---------------------------------------------------------------------------
logging.basicConfig(
    level=logging.INFO,
    format="[%(asctime)s %(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
    stream=sys.stdout,
)
logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# 需要排除的基因前缀/模式（线粒体、核糖体、免疫球蛋白等）
# ---------------------------------------------------------------------------
EXCLUDE_GENE_PREFIXES = [
    "MT-", "MRP", "RPS", "RPL", "IG@", "IGK", "IGL", "IGH",
    "TRAV", "TRBV", "TRDV", "TRGV", "AC0", "AL0", "AP0",
    "LINC", "MIR", "RNA", "SNOR", "SCARNA",
]

# ---------------------------------------------------------------------------
# 已知激酶基因列表（用于标记domain_kinase_retained）
# ---------------------------------------------------------------------------
KNOWN_KINASE_GENES = {
    "ALK", "RET", "ROS1", "NTRK1", "NTRK2", "NTRK3",
    "MET", "FGFR1", "FGFR2", "FGFR3", "FGFR4",
    "BRAF", "RAF1", "ARAF", "ARAF",
    "EGFR", "ERBB2", "ERBB3", "ERBB4",
    "KIT", "PDGFRA", "PDGFRB", "FLT3", "FLT4",
    "ABL1", "ABL2", "BCR",
    "JAK1", "JAK2", "JAK3", "TYK2",
    "SRC", "FYN", "YES1", "LCK", "HCK", "LYN",
    "MAPK1", "MAPK3", "MAPK14",
    "PIK3CA", "PIK3CB", "PIK3CD", "PIK3CG",
    "AKT1", "AKT2", "AKT3",
    "MTOR", "ATM", "ATR",
    "CDK4", "CDK6", "CDK12",
    "AURKA", "AURKB", "PLK1",
    "CHEK1", "CHEK2", "WEE1",
    "DDR1", "DDR2", "EPHA2", "EPHA3", "EPHB1",
    "TEK", "KDR", "FLT1",
    "AXL", "MER", "TYRO3", "MERTK",
    "FGFR1OP", "NTRK1", "NTRK2", "NTRK3",
    "MYCL", "MYC", "MYCN",
    "NOTCH1", "NOTCH2", "NOTCH3", "NOTCH4",
}


def is_excluded_gene(gene: str) -> bool:
    """判断基因是否应被排除（线粒体/核糖体/免疫球蛋白等）。"""
    gene_upper = gene.upper()
    # 排除线粒体基因
    if gene_upper.startswith("MT-"):
        return True
    # 排除核糖体蛋白
    if gene_upper.startswith("RPS") or gene_upper.startswith("RPL"):
        return True
    # 排除免疫球蛋白
    if gene_upper.startswith("IG") and len(gene_upper) <= 4:
        return True
    # 排除T细胞受体
    if re.match(r"^TR[ABDG]", gene_upper):
        return True
    # 排除非编码RNA
    if gene_upper.startswith("LINC") or gene_upper.startswith("MIR") or gene_upper.startswith("SNOR"):
        return True
    # 排除假基因（AC/AP开头后接数字）
    if re.match(r"^(AC|AP|AL|LRRC)\d", gene_upper):
        return True
    # 排除未知功能基因（C开头后接纯数字，如C1orfXX）
    if re.match(r"^C\d+orf", gene_upper):
        return True
    return False


def load_fusiongdb_database(path: Path) -> pd.DataFrame:
    """
    读取FusionGDB+TCGA+ChiTaRS融合数据库。

    格式：来源(ChiTaRS3.1/TCGA) | 空列 | 转录本ID | gene5 | chr5 | pos5 | strand5 | gene3 | chr3 | pos3 | strand3
    TCGA行额外包含：RV/LD | 癌种 | 样本ID
    """
    logger.info("读取FusionGDB+TCGA+ChiTaRS数据库: %s", path)
    # 无表头，制表符分隔
    df = pd.read_csv(path, sep="\t", header=None, low_memory=False)
    logger.info("原始记录数: %d", len(df))

    # 根据来源分类处理
    # ChiTaRS行: 10列 (来源, 空, 转录本ID, gene5, chr5, pos5, strand5, gene3, chr3, pos3, strand3)
    # TCGA行: 12列 (来源, RV, 癌种, 样本ID, gene5, chr5, pos5, strand5, gene3, chr3, pos3, strand3)
    # ChiTaRS行: 12列 (来源, nan, nan, 转录本ID, gene5, chr5, pos5, strand, gene3, chr3, pos3, strand)

    # 分离TCGA和ChiTaRS
    tcga_mask = df[0].astype(str).str.strip() == "TCGA"
    chitars_mask = df[0].astype(str).str.strip().str.startswith("ChiTaRS")

    logger.info("TCGA记录数: %d, ChiTaRS记录数: %d",
                tcga_mask.sum(), chitars_mask.sum())

    # 处理TCGA行
    tcga_df = df[tcga_mask].copy()
    if len(tcga_df) > 0:
        tcga_df.columns = [
            "source", "rv_type", "cancer_type", "sample_id",
            "gene5", "chr5", "pos5", "strand5",
            "gene3", "chr3", "pos3", "strand3",
        ][:len(tcga_df.columns)]
        # 只保留肺癌相关（LUAD, LUSC）
        lung_mask = tcga_df["cancer_type"].astype(str).str.upper().isin(["LUAD", "LUSC"])
        tcga_df = tcga_df[lung_mask].copy()
        logger.info("TCGA肺癌(LUAD+LUSC)记录数: %d", len(tcga_df))

    return tcga_df


def standardize_gene_name(gene: str) -> str:
    """标准化基因名为大写，去除空白。"""
    if pd.isna(gene):
        return ""
    return str(gene).strip().upper()


def process_tcga_fusions(tcga_df: pd.DataFrame) -> pd.DataFrame:
    """
    处理TCGA肺癌融合记录：
    - 标准化基因名
    - 过滤排除基因
    - 构建融合名称
    """
    logger.info("处理TCGA肺癌融合记录...")

    # 标准化基因名
    tcga_df["gene5_std"] = tcga_df["gene5"].apply(standardize_gene_name)
    tcga_df["gene3_std"] = tcga_df["gene3"].apply(standardize_gene_name)

    # 过滤：排除无效基因名
    tcga_df = tcga_df[
        (tcga_df["gene5_std"] != "") & (tcga_df["gene3_std"] != "")
    ].copy()

    # 过滤：排除线粒体/核糖体/免疫球蛋白基因
    before_filter = len(tcga_df)
    exclude_mask = (
        tcga_df["gene5_std"].apply(is_excluded_gene) |
        tcga_df["gene3_std"].apply(is_excluded_gene)
    )
    tcga_df = tcga_df[~exclude_mask].copy()
    logger.info("过滤排除基因后: %d -> %d (移除%d)",
                before_filter, len(tcga_df), before_filter - len(tcga_df))

    # 构建融合名称
    tcga_df["fusion"] = tcga_df["gene5_std"] + "--" + tcga_df["gene3_std"]

    # 构建断点信息
    tcga_df["breakpoint5"] = (
        tcga_df["chr5"].astype(str) + ":" +
        tcga_df["pos5"].astype(str) + ":" +
        tcga_df["strand5"].astype(str)
    )
    tcga_df["breakpoint3"] = (
        tcga_df["chr3"].astype(str) + ":" +
        tcga_df["pos3"].astype(str) + ":" +
        tcga_df["strand3"].astype(str)
    )

    return tcga_df


def aggregate_fusions(tcga_df: pd.DataFrame) -> pd.DataFrame:
    """
    聚合TCGA融合记录，统计每个融合的出现次数。
    """
    logger.info("聚合TCGA融合记录...")

    agg = (
        tcga_df.groupby("fusion", as_index=False)
        .agg(
            gene5=("gene5_std", "first"),
            gene3=("gene3_std", "first"),
            breakpoint5=("breakpoint5", "first"),
            breakpoint3=("breakpoint3", "first"),
            tcga_recurrence=("sample_id", "nunique"),
            cancer_types=("cancer_type", lambda x: ",".join(sorted(x.unique()))),
            n_records=("sample_id", "count"),
        )
    )

    # 按出现次数降序排列
    agg = agg.sort_values("tcga_recurrence", ascending=False).reset_index(drop=True)
    logger.info("唯一TCGA肺癌融合数: %d", len(agg))

    return agg


def load_existing_atlas(path: Path) -> pd.DataFrame:
    """读取现有CFOS融合图谱。"""
    logger.info("读取现有融合图谱: %s", path)
    df = pd.read_csv(path, sep="\t", low_memory=False)
    logger.info("现有图谱融合数: %d", len(df))
    return df


def merge_with_atlas(
    tcga_agg: pd.DataFrame,
    existing_atlas: pd.DataFrame,
) -> pd.DataFrame:
    """
    将TCGA融合与现有DepMap图谱合并。
    新增的融合标记source="FusionGDB_TCGA"。
    """
    logger.info("合并TCGA融合与现有图谱...")

    # 现有图谱中的融合集合
    existing_fusions = set(existing_atlas["fusion"].str.upper().str.strip())
    tcga_fusions = set(tcga_agg["fusion"].str.upper().str.strip())

    # 新增融合（不在现有图谱中的）
    new_fusions = tcga_fusions - existing_fusions
    overlap_fusions = tcga_fusions & existing_fusions

    logger.info("TCGA融合总数: %d", len(tcga_fusions))
    logger.info("与现有图谱重叠: %d", len(overlap_fusions))
    logger.info("新增融合: %d", len(new_fusions))

    # 为新增融合构建图谱格式的DataFrame
    new_tcga = tcga_agg[tcga_agg["fusion"].str.upper().str.strip().isin(new_fusions)].copy()

    # 标记已知激酶
    new_tcga["domain_kinase_retained"] = new_tcga["gene3"].apply(
        lambda g: 1 if g.upper() in KNOWN_KINASE_GENES else 0
    )

    # 构建与现有图谱一致的列
    new_tcga["sample_id"] = "FusionGDB_TCGA_aggregate"
    new_tcga["inframe"] = 0  # TCGA数据中未提供
    new_tcga["junction_reads"] = 0
    new_tcga["spanning_reads"] = 0
    new_tcga["callers"] = 1
    new_tcga["domain_dimerization_5p"] = 0
    new_tcga["expr_gene3_tpm"] = 0.0
    new_tcga["expr_gene5_tpm"] = 0.0
    new_tcga["normal_bg_freq"] = 0.0
    new_tcga["tumor_recurrence"] = new_tcga["tcga_recurrence"]
    new_tcga["civic_evidence_count"] = 0
    new_tcga["dgidb_druggable"] = 0
    new_tcga["depmap_dependency"] = 0.0

    # 按现有图谱列顺序输出
    atlas_cols = [
        "sample_id", "fusion", "gene5", "gene3",
        "breakpoint5", "breakpoint3", "inframe",
        "junction_reads", "spanning_reads", "callers",
        "domain_kinase_retained", "domain_dimerization_5p",
        "expr_gene3_tpm", "expr_gene5_tpm", "normal_bg_freq",
        "tumor_recurrence", "civic_evidence_count",
        "dgidb_druggable", "depmap_dependency",
    ]

    new_tcga_out = new_tcga[atlas_cols].copy()

    # 合并
    expanded_atlas = pd.concat([existing_atlas, new_tcga_out], ignore_index=True)
    logger.info("扩展后图谱融合总数: %d", len(expanded_atlas))

    return expanded_atlas, new_tcga_out


def generate_expansion_summary(
    tcga_agg: pd.DataFrame,
    new_fusions_df: pd.DataFrame,
    existing_atlas: pd.DataFrame,
) -> dict:
    """生成图谱扩展汇总。"""
    existing_fusions = set(existing_atlas["fusion"].str.upper().str.strip())
    tcga_fusions = set(tcga_agg["fusion"].str.upper().str.strip())
    new_fusions = tcga_fusions - existing_fusions

    # 已知驱动融合在TCGA中的出现情况
    known_drivers = {
        "EML4--ALK", "KIF5B--RET", "CCDC6--RET", "CD74--ROS1",
        "SLC34A2--ROS1", "NCOA4--RET", "TPM3--NTRK1", "FGFR3--TACC3",
        "LMNA--NTRK1", "GOPC--ROS1", "SDC4--ROS1", "RLF--MYCL",
        "PVT1--MYC", "TFG--NTRK1", "ETV6--NTRK3",
    }

    driver_in_tcga = known_drivers & tcga_fusions
    driver_in_atlas = known_drivers & existing_fusions
    driver_new = known_drivers & new_fusions

    # 新增融合中激酶保留的统计
    kinase_new = int(new_fusions_df["domain_kinase_retained"].sum()) if not new_fusions_df.empty else 0

    summary = {
        "原始TCGA肺癌记录数": int(len(tcga_agg)),
        "TCGA唯一融合数": len(tcga_fusions),
        "现有图谱融合数": len(existing_atlas),
        "与现有图谱重叠数": len(tcga_fusions & existing_fusions),
        "新增融合数": len(new_fusions),
        "新增融合中激酶保留数": kinase_new,
        "已知驱动融合在TCGA中出现": sorted(driver_in_tcga),
        "已知驱动融合在现有图谱中": sorted(driver_in_atlas),
        "已知驱动融合通过TCGA新增": sorted(driver_new),
        "TCGA中高频融合(top10)": [],
    }

    # Top10高频融合
    top10 = tcga_agg.nlargest(10, "tcga_recurrence")
    for _, row in top10.iterrows():
        summary["TCGA中高频融合(top10)"].append({
            "fusion": row["fusion"],
            "recurrence": int(row["tcga_recurrence"]),
            "cancer_types": row["cancer_types"],
        })

    return summary


def main() -> None:
    """主函数：执行图谱扩展流程。"""
    logger.info("=" * 60)
    logger.info("FusionGDB+TCGA 图谱扩展分析开始")
    logger.info("=" * 60)

    # ------------------------------------------------------------------
    # 1. 读取数据
    # ------------------------------------------------------------------
    fusiongdb_file = DATA_EXT / "tumorfusions" / "manual" / \
        "FusionGDB_TCGA_ChiTaRS_combined_fusions_hg19.txt"
    atlas_file = TABLES / "nsclc_open_fusion_atlas.tsv"

    for f in [fusiongdb_file, atlas_file]:
        if not f.exists():
            logger.error("输入文件不存在: %s", f)
            sys.exit(1)

    # 读取FusionGDB数据库并提取TCGA肺癌记录
    tcga_df = load_fusiongdb_database(fusiongdb_file)

    if tcga_df.empty:
        logger.warning("未找到TCGA肺癌记录，退出")
        sys.exit(0)

    # ------------------------------------------------------------------
    # 2. 处理TCGA融合记录
    # ------------------------------------------------------------------
    tcga_processed = process_tcga_fusions(tcga_df)
    tcga_agg = aggregate_fusions(tcga_processed)

    # ------------------------------------------------------------------
    # 3. 读取现有图谱并合并
    # ------------------------------------------------------------------
    existing_atlas = load_existing_atlas(atlas_file)
    expanded_atlas, new_fusions_df = merge_with_atlas(tcga_agg, existing_atlas)

    # ------------------------------------------------------------------
    # 4. 生成汇总
    # ------------------------------------------------------------------
    summary = generate_expansion_summary(tcga_agg, new_fusions_df, existing_atlas)

    # ------------------------------------------------------------------
    # 5. 保存结果
    # ------------------------------------------------------------------

    # TCGA肺癌融合子集
    tcga_out_file = TABLES / "fusiongdb_tcga_lung_fusions.tsv"
    tcga_agg.to_csv(tcga_out_file, sep="\t", index=False, float_format="%.6g")
    logger.info("TCGA肺癌融合子集已保存: %s", tcga_out_file)

    # 扩展后的图谱
    expanded_file = TABLES / "nsclc_open_fusion_atlas_expanded.tsv"
    expanded_atlas.to_csv(expanded_file, sep="\t", index=False, float_format="%.6g")
    logger.info("扩展后图谱已保存: %s", expanded_file)

    # 汇总JSON
    summary_file = TABLES / "atlas_expansion_summary.json"
    with open(summary_file, "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)
    logger.info("扩展汇总JSON已保存: %s", summary_file)

    # ------------------------------------------------------------------
    # 6. 打印关键结果摘要
    # ------------------------------------------------------------------
    logger.info("=" * 60)
    logger.info("图谱扩展结果摘要")
    logger.info("=" * 60)
    logger.info("TCGA肺癌唯一融合: %d", len(tcga_agg))
    logger.info("与现有图谱重叠: %d", summary["与现有图谱重叠数"])
    logger.info("新增融合: %d", summary["新增融合数"])
    logger.info("新增融合中激酶保留: %d", summary["新增融合中激酶保留数"])
    logger.info("已知驱动融合在TCGA中出现: %d个 — %s",
                len(summary["已知驱动融合在TCGA中出现"]),
                ", ".join(summary["已知驱动融合在TCGA中出现"]))
    logger.info("=" * 60)
    logger.info("FusionGDB+TCGA 图谱扩展分析完成")


if __name__ == "__main__":
    main()
