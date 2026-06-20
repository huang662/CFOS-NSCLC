#!/usr/bin/env python3
"""
driver_recovery_analysis.py — 系统性分析已知NSCLC驱动融合在CFOS图谱中的恢复情况。

对15个已知NSCLC驱动融合，检查其在CFOS排名表和扩展图谱中的恢复情况，
分析缺失原因，并生成恢复率统计。

已知驱动融合列表：
  经典驱动（9个）：EML4-ALK, KIF5B-RET, CCDC6-RET, CD74-ROS1,
                   SLC34A2-ROS1, NCOA4-RET, TPM3-NTRK1, FGFR3-TACC3, LMNA-NTRK1
  扩展驱动（6个）：GOPC-ROS1, SDC4-ROS1, RLF-MYCL, PVT1-MYC, TFG-NTRK1, ETV6-NTRK3

注意：本脚本需要在conda环境中运行，以避免TRAE污染的PYTHONHOME问题。
  用法示例：
    conda activate cfos && python scripts/driver_recovery_analysis.py
"""

from __future__ import annotations

import json
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# 路径配置
# ---------------------------------------------------------------------------
ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"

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
# 已知NSCLC驱动融合定义
# ---------------------------------------------------------------------------
# 经典驱动融合（9个）
CLASSIC_DRIVERS = [
    {"fusion": "EML4--ALK", "category": "classic", "gene5": "EML4", "gene3": "ALK",
     "description": "最常见NSCLC驱动融合，ALK抑制剂靶点"},
    {"fusion": "KIF5B--RET", "category": "classic", "gene5": "KIF5B", "gene3": "RET",
     "description": "RET激酶融合，Selpercatinib/Pralsetinib靶点"},
    {"fusion": "CCDC6--RET", "category": "classic", "gene5": "CCDC6", "gene3": "RET",
     "description": "RET激酶融合，甲状腺癌和肺癌中均常见"},
    {"fusion": "CD74--ROS1", "category": "classic", "gene5": "CD74", "gene3": "ROS1",
     "description": "ROS1融合，Crizotinib靶点"},
    {"fusion": "SLC34A2--ROS1", "category": "classic", "gene5": "SLC34A2", "gene3": "ROS1",
     "description": "ROS1融合变体"},
    {"fusion": "NCOA4--RET", "category": "classic", "gene5": "NCOA4", "gene3": "RET",
     "description": "RET激酶融合，甲状腺癌经典"},
    {"fusion": "TPM3--NTRK1", "category": "classic", "gene5": "TPM3", "gene3": "NTRK1",
     "description": "NTRK1融合，Larotrectinib靶点"},
    {"fusion": "FGFR3--TACC3", "category": "classic", "gene5": "FGFR3", "gene3": "TACC3",
     "description": "FGFR3融合，FGFR抑制剂靶点"},
    {"fusion": "LMNA--NTRK1", "category": "classic", "gene5": "LMNA", "gene3": "NTRK1",
     "description": "NTRK1融合变体"},
]

# 扩展驱动融合（6个）
EXTENDED_DRIVERS = [
    {"fusion": "GOPC--ROS1", "category": "extended", "gene5": "GOPC", "gene3": "ROS1",
     "description": "ROS1融合变体，较少见"},
    {"fusion": "SDC4--ROS1", "category": "extended", "gene5": "SDC4", "gene3": "ROS1",
     "description": "ROS1融合变体"},
    {"fusion": "RLF--MYCL", "category": "extended", "gene5": "RLF", "gene3": "MYCL",
     "description": "MYCL融合，小细胞肺癌相关"},
    {"fusion": "PVT1--MYC", "category": "extended", "gene5": "PVT1", "gene3": "MYC",
     "description": "MYC融合，多种癌症中报道"},
    {"fusion": "TFG--NTRK1", "category": "extended", "gene5": "TFG", "gene3": "NTRK1",
     "description": "NTRK1融合变体"},
    {"fusion": "ETV6--NTRK3", "category": "extended", "gene5": "ETV6", "gene3": "NTRK3",
     "description": "NTRK3融合，婴儿型纤维肉瘤中经典"},
]

ALL_DRIVERS = CLASSIC_DRIVERS + EXTENDED_DRIVERS


def load_cfos_ranked(path: Path) -> pd.DataFrame:
    """读取CFOS排名表。"""
    logger.info("读取CFOS排名表: %s", path)
    df = pd.read_csv(path, sep="\t", low_memory=False)
    logger.info("CFOS排名表形状: %s", df.shape)
    return df


def load_expanded_atlas(path: Path) -> pd.DataFrame:
    """读取扩展后的融合图谱（如果存在），否则读取原始图谱。"""
    if path.exists():
        logger.info("读取扩展图谱: %s", path)
        df = pd.read_csv(path, sep="\t", low_memory=False)
    else:
        original = TABLES / "nsclc_open_fusion_atlas.tsv"
        logger.info("扩展图谱不存在，读取原始图谱: %s", original)
        df = pd.read_csv(original, sep="\t", low_memory=False)
    logger.info("图谱融合数: %d", len(df))
    return df


def check_fusion_in_ranked(
    fusion_name: str,
    gene5: str,
    gene3: str,
    cfos_ranked: pd.DataFrame,
) -> dict:
    """
    检查融合是否在CFOS排名表中（正向和反向）。

    返回包含排名、百分位、各维度分数的字典。
    """
    result = {
        "found_forward": False,
        "found_reverse": False,
        "rank": None,
        "percentile": None,
        "cfos_final": None,
        "A_structure": None,
        "B_expression": None,
        "C_tumor_specificity": None,
        "D_functional": None,
        "E_knowledge": None,
        "cfos_rule_score": None,
        "cfos_ml_score": None,
    }

    # 标准化融合名称
    fusion_upper = fusion_name.upper()
    reverse_fusion = f"{gene3}--{gene5}"

    # 检查正向
    forward_match = cfos_ranked[
        cfos_ranked["fusion"].str.upper().str.strip() == fusion_upper
    ]
    if not forward_match.empty:
        row = forward_match.iloc[0]
        result["found_forward"] = True
        result["rank"] = int(forward_match.index[0]) + 1
        result["percentile"] = round(
            (1 - (result["rank"] / len(cfos_ranked))) * 100, 2
        )
        _fill_scores(result, row)

    # 检查反向
    reverse_match = cfos_ranked[
        cfos_ranked["fusion"].str.upper().str.strip() == reverse_fusion.upper()
    ]
    if not reverse_match.empty:
        row = reverse_match.iloc[0]
        result["found_reverse"] = True
        if not result["found_forward"]:
            result["rank"] = int(reverse_match.index[0]) + 1
            result["percentile"] = round(
                (1 - (result["rank"] / len(cfos_ranked))) * 100, 2
            )
            _fill_scores(result, row)

    return result


def _fill_scores(result: dict, row: pd.Series) -> None:
    """从DataFrame行中填充分数信息。"""
    score_cols = [
        "cfos_final", "A_structure", "B_expression", "C_tumor_specificity",
        "D_functional", "E_knowledge", "cfos_rule_score", "cfos_ml_score",
    ]
    for col in score_cols:
        if col in row.index:
            val = row[col]
            if pd.notna(val):
                result[col] = float(val)


def check_fusion_in_atlas(
    fusion_name: str,
    gene5: str,
    gene3: str,
    atlas: pd.DataFrame,
) -> dict:
    """
    检查融合是否在扩展图谱中。
    """
    result = {
        "in_atlas": False,
        "source": None,
        "tumor_recurrence": None,
    }

    fusion_upper = fusion_name.upper()
    reverse_fusion = f"{gene3}--{gene5}"

    # 检查正向
    forward_match = atlas[
        atlas["fusion"].str.upper().str.strip() == fusion_upper
    ]
    if not forward_match.empty:
        row = forward_match.iloc[0]
        result["in_atlas"] = True
        result["source"] = str(row.get("sample_id", "unknown"))
        if "tumor_recurrence" in row.index and pd.notna(row["tumor_recurrence"]):
            result["tumor_recurrence"] = float(row["tumor_recurrence"])
        return result

    # 检查反向
    reverse_match = atlas[
        atlas["fusion"].str.upper().str.strip() == reverse_fusion.upper()
    ]
    if not reverse_match.empty:
        row = reverse_match.iloc[0]
        result["in_atlas"] = True
        result["source"] = str(row.get("sample_id", "unknown"))
        if "tumor_recurrence" in row.index and pd.notna(row["tumor_recurrence"]):
            result["tumor_recurrence"] = float(row["tumor_recurrence"])

    return result


def analyze_missing_reasons(
    driver: dict,
    ranked_result: dict,
    atlas_result: dict,
    cfos_ranked: pd.DataFrame,
) -> str:
    """
    分析驱动融合未被恢复的原因。
    """
    # 如果已恢复，无需分析
    if ranked_result["found_forward"] or ranked_result["found_reverse"]:
        return "已恢复"

    # 如果在图谱中但不在排名中
    if atlas_result["in_atlas"]:
        return "在图谱中但排名较低或未进入CFOS排名"

    # 检查基因是否在排名表中出现
    gene5_in_ranked = cfos_ranked[
        cfos_ranked["gene5"].str.upper().str.strip() == driver["gene5"].upper()
    ]
    gene3_in_ranked = cfos_ranked[
        cfos_ranked["gene3"].str.upper().str.strip() == driver["gene3"].upper()
    ]

    gene5_present = len(gene5_in_ranked) > 0
    gene3_present = len(gene3_in_ranked) > 0

    if not gene5_present and not gene3_present:
        return "5'和3'基因均不在DepMap肺癌细胞系融合数据中（可能因该融合在体外细胞系中不表达）"
    elif not gene5_present:
        return f"5'基因({driver['gene5']})不在DepMap肺癌融合数据中"
    elif not gene3_present:
        return f"3'基因({driver['gene3']})不在DepMap肺癌融合数据中"
    else:
        return "两个伙伴基因均在数据中，但该特定融合配对未被检测到（可能因断点位置或读数不足）"


def run_recovery_analysis(
    cfos_ranked: pd.DataFrame,
    atlas: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    执行驱动融合恢复分析。
    """
    logger.info("=" * 60)
    logger.info("已知NSCLC驱动融合恢复分析")
    logger.info("=" * 60)

    results = []
    total_fusions = len(cfos_ranked)

    for driver in ALL_DRIVERS:
        fusion_name = driver["fusion"]
        gene5 = driver["gene5"]
        gene3 = driver["gene3"]
        category = driver["category"]

        logger.info("检查驱动融合: %s (%s)", fusion_name, category)

        # 在CFOS排名表中检查
        ranked_result = check_fusion_in_ranked(fusion_name, gene5, gene3, cfos_ranked)

        # 在扩展图谱中检查
        atlas_result = check_fusion_in_atlas(fusion_name, gene5, gene3, atlas)

        # 分析缺失原因
        missing_reason = analyze_missing_reasons(driver, ranked_result, atlas_result, cfos_ranked)

        recovered = ranked_result["found_forward"] or ranked_result["found_reverse"]

        row = {
            "fusion": fusion_name,
            "category": category,
            "description": driver["description"],
            "gene5": gene5,
            "gene3": gene3,
            "recovered": int(recovered),
            "found_direction": (
                "forward" if ranked_result["found_forward"]
                else "reverse" if ranked_result["found_reverse"]
                else "none"
            ),
            "rank": ranked_result["rank"],
            "percentile_top": ranked_result["percentile"],
            "cfos_final": ranked_result["cfos_final"],
            "A_structure": ranked_result["A_structure"],
            "B_expression": ranked_result["B_expression"],
            "C_tumor_specificity": ranked_result["C_tumor_specificity"],
            "D_functional": ranked_result["D_functional"],
            "E_knowledge": ranked_result["E_knowledge"],
            "cfos_rule_score": ranked_result["cfos_rule_score"],
            "cfos_ml_score": ranked_result["cfos_ml_score"],
            "in_atlas": int(atlas_result["in_atlas"]),
            "atlas_source": atlas_result["source"],
            "atlas_recurrence": atlas_result["tumor_recurrence"],
            "missing_reason": missing_reason,
        }
        results.append(row)

    result_df = pd.DataFrame(results)

    # 生成缺失原因表
    missing_df = result_df[result_df["recovered"] == 0][
        ["fusion", "category", "gene5", "gene3", "missing_reason"]
    ].copy()

    return result_df, missing_df


def generate_recovery_summary(result_df: pd.DataFrame) -> dict:
    """生成恢复率统计汇总。"""
    total = len(result_df)
    recovered = result_df["recovered"].sum()
    classic = result_df[result_df["category"] == "classic"]
    extended = result_df[result_df["category"] == "extended"]

    summary = {
        "总驱动融合数": total,
        "恢复总数": int(recovered),
        "恢复率": round(recovered / total * 100, 1) if total > 0 else 0,
        "经典驱动": {
            "总数": len(classic),
            "恢复数": int(classic["recovered"].sum()),
            "恢复率": round(
                classic["recovered"].sum() / len(classic) * 100, 1
            ) if len(classic) > 0 else 0,
        },
        "扩展驱动": {
            "总数": len(extended),
            "恢复数": int(extended["recovered"].sum()),
            "恢复率": round(
                extended["recovered"].sum() / len(extended) * 100, 1
            ) if len(extended) > 0 else 0,
        },
        "已恢复融合详情": [],
        "未恢复融合列表": [],
    }

    # 已恢复融合详情
    recovered_df = result_df[result_df["recovered"] == 1]
    for _, row in recovered_df.iterrows():
        summary["已恢复融合详情"].append({
            "fusion": row["fusion"],
            "category": row["category"],
            "rank": int(row["rank"]) if pd.notna(row["rank"]) else None,
            "percentile": row["percentile_top"],
            "cfos_final": round(float(row["cfos_final"]), 4) if pd.notna(row["cfos_final"]) else None,
        })

    # 未恢复融合列表
    missing_df = result_df[result_df["recovered"] == 0]
    for _, row in missing_df.iterrows():
        summary["未恢复融合列表"].append({
            "fusion": row["fusion"],
            "category": row["category"],
            "missing_reason": row["missing_reason"],
        })

    return summary


def main() -> None:
    """主函数：执行驱动融合恢复分析。"""
    logger.info("=" * 60)
    logger.info("NSCLC驱动融合恢复分析开始")
    logger.info("=" * 60)

    # ------------------------------------------------------------------
    # 1. 读取数据
    # ------------------------------------------------------------------
    cfos_file = TABLES / "cfos_ranked.tsv"
    expanded_atlas_file = TABLES / "nsclc_open_fusion_atlas_expanded.tsv"

    for f in [cfos_file]:
        if not f.exists():
            logger.error("输入文件不存在: %s", f)
            sys.exit(1)

    cfos_ranked = load_cfos_ranked(cfos_file)
    atlas = load_expanded_atlas(expanded_atlas_file)

    # ------------------------------------------------------------------
    # 2. 执行恢复分析
    # ------------------------------------------------------------------
    result_df, missing_df = run_recovery_analysis(cfos_ranked, atlas)

    # ------------------------------------------------------------------
    # 3. 生成汇总
    # ------------------------------------------------------------------
    summary = generate_recovery_summary(result_df)

    # ------------------------------------------------------------------
    # 4. 保存结果
    # ------------------------------------------------------------------

    # 详细恢复报告
    detail_file = TABLES / "driver_recovery_detailed.tsv"
    result_df.to_csv(detail_file, sep="\t", index=False, float_format="%.6g")
    logger.info("详细恢复报告已保存: %s", detail_file)

    # 汇总JSON
    summary_file = TABLES / "driver_recovery_summary.json"
    with open(summary_file, "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)
    logger.info("恢复汇总JSON已保存: %s", summary_file)

    # 缺失原因表
    missing_file = TABLES / "driver_missing_reasons.tsv"
    missing_df.to_csv(missing_file, sep="\t", index=False)
    logger.info("缺失原因表已保存: %s", missing_file)

    # ------------------------------------------------------------------
    # 5. 打印关键结果摘要
    # ------------------------------------------------------------------
    logger.info("=" * 60)
    logger.info("驱动融合恢复结果摘要")
    logger.info("=" * 60)
    logger.info("总驱动融合: %d", summary["总驱动融合数"])
    logger.info("恢复总数: %d / %d (%.1f%%)",
                summary["恢复总数"], summary["总驱动融合数"], summary["恢复率"])
    logger.info("经典驱动: %d / %d (%.1f%%)",
                summary["经典驱动"]["恢复数"],
                summary["经典驱动"]["总数"],
                summary["经典驱动"]["恢复率"])
    logger.info("扩展驱动: %d / %d (%.1f%%)",
                summary["扩展驱动"]["恢复数"],
                summary["扩展驱动"]["总数"],
                summary["扩展驱动"]["恢复率"])

    if summary["已恢复融合详情"]:
        logger.info("已恢复融合:")
        for item in summary["已恢复融合详情"]:
            logger.info("  %s — 排名#%d, 百分位Top-%.1f%%, CFOS=%.4f",
                        item["fusion"], item["rank"],
                        100 - item["percentile"] if item["percentile"] else 0,
                        item["cfos_final"] if item["cfos_final"] else 0)

    if summary["未恢复融合列表"]:
        logger.info("未恢复融合:")
        for item in summary["未恢复融合列表"]:
            logger.info("  %s — 原因: %s", item["fusion"], item["missing_reason"])

    logger.info("=" * 60)
    logger.info("NSCLC驱动融合恢复分析完成")


if __name__ == "__main__":
    main()
