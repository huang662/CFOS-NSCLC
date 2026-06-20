#!/usr/bin/env python3
"""
gse40419_expression_validation.py — 基于GSE40419表达矩阵的患者级验证脚本。

基于GSE40419表达矩阵（164个NSCLC样本）进行患者级验证，无需fusion calling。

验证策略：
  a. 表达程序关联验证：CFOS Top-5%融合的3'基因在肿瘤vs正常中的表达差异
  b. 程序评分富集验证：CFOS高分融合的3'基因与致癌程序的关联
  c. 患者分层验证：按3'靶基因表达中位数分层，比较程序评分差异
  d. 已知驱动基因表达验证：ALK, RET, ROS1等在肿瘤vs正常中的表达

注意：本脚本需要在conda环境中运行，以避免TRAE污染的PYTHONHOME问题。
  用法示例：
    conda activate cfos && python scripts/gse40419_expression_validation.py
"""

from __future__ import annotations

import json
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

# ---------------------------------------------------------------------------
# 路径配置
# ---------------------------------------------------------------------------
ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
DATA_RAW = ROOT / "data" / "raw"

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
# 已知NSCLC驱动基因列表
# ---------------------------------------------------------------------------
KNOWN_DRIVER_GENES = [
    "ALK", "RET", "ROS1", "NTRK1", "MET",
    "FGFR1", "FGFR2", "FGFR3", "BRAF",
]

# ---------------------------------------------------------------------------
# 致癌程序维度名称
# ---------------------------------------------------------------------------
PROGRAM_DIMENSIONS = [
    "RTK_MAPK", "MYC_E2F", "EMT", "IFN_AP",
    "SECRETORY_ERBB", "CELL_CYCLE",
    "kinase_target_expression", "ligand_target_expression", "myc_axis_expression",
]


def load_expression_matrix(path: Path) -> pd.DataFrame:
    """
    读取GSE40419 RPKM表达矩阵。

    格式：前6列是基因注释（第1列是基因符号），之后164列是样本RPKM值。
    样本分3类：LC_C（肿瘤63个）、LC_S（癌旁101个）、_nor（配对正常76个）。
    """
    logger.info("读取GSE40419表达矩阵: %s", path)
    df = pd.read_csv(path, sep="\t", compression="gzip", low_memory=False)
    logger.info("原始矩阵形状: %s (基因 x 样本)", df.shape)

    # 第1列是基因符号
    gene_col = df.columns[0]
    annotation_cols = df.columns[:6]
    sample_cols = df.columns[6:]

    # 设置基因符号为索引
    df = df.copy()
    df["gene_symbol"] = df[gene_col].astype(str).str.strip()
    df = df.set_index("gene_symbol")

    # 只保留样本列
    expr = df[sample_cols].copy()
    expr = expr.apply(pd.to_numeric, errors="coerce")

    # 分类样本
    tumor_samples = [c for c in sample_cols if c.startswith("LC_C")]
    adjacent_samples = [c for c in sample_cols if c.startswith("LC_S")]
    normal_samples = [c for c in sample_cols if "_nor" in c.lower()]

    logger.info("样本分类 — 肿瘤(LC_C): %d, 癌旁(LC_S): %d, 配对正常(_nor): %d",
                len(tumor_samples), len(adjacent_samples), len(normal_samples))

    return expr, tumor_samples, adjacent_samples, normal_samples


def load_cfos_ranked(path: Path) -> pd.DataFrame:
    """读取CFOS排名表。"""
    logger.info("读取CFOS排名表: %s", path)
    df = pd.read_csv(path, sep="\t", low_memory=False)
    logger.info("CFOS排名表形状: %s", df.shape)
    return df


def load_program_scores(path: Path) -> pd.DataFrame:
    """读取已有的GSE40419程序评分表。"""
    logger.info("读取GSE40419程序评分: %s", path)
    df = pd.read_csv(path, sep="\t", low_memory=False)
    # 第一列是sample_id
    if df.columns[0].strip() == "" or df.columns[0].strip().startswith("Unnamed"):
        df = df.rename(columns={df.columns[0]: "sample_id"})
    df.columns = df.columns.str.strip()
    logger.info("程序评分表形状: %s", df.shape)
    return df


def cohens_d(group1: np.ndarray, group2: np.ndarray) -> float:
    """计算Cohen's d效应量。"""
    n1, n2 = len(group1), len(group2)
    if n1 < 2 or n2 < 2:
        return 0.0
    var1 = np.var(group1, ddof=1)
    var2 = np.var(group2, ddof=1)
    pooled_sd = np.sqrt(((n1 - 1) * var1 + (n2 - 1) * var2) / (n1 + n2 - 2))
    if pooled_sd == 0:
        return 0.0
    return (np.mean(group1) - np.mean(group2)) / pooled_sd


def validate_expression_program_association(
    expr: pd.DataFrame,
    cfos_ranked: pd.DataFrame,
    tumor_samples: list,
    normal_samples: list,
) -> pd.DataFrame:
    """
    验证a：表达程序关联验证。
    对CFOS排名中Top-5%融合的3'基因，检查其在GSE40419肿瘤vs正常中的表达差异。
    """
    logger.info("=" * 60)
    logger.info("验证a: 表达程序关联验证 — Top-5%%融合3'基因表达差异")
    logger.info("=" * 60)

    # 确定Top-5%阈值
    total_fusions = len(cfos_ranked)
    top5_threshold = int(np.ceil(total_fusions * 0.05))
    top5_fusions = cfos_ranked.nsmallest(top5_threshold, "cfos_final")

    # 收集Top-5%融合的3'基因
    top5_genes = set(top5_fusions["gene3"].dropna().astype(str).str.upper().str.strip())
    # 过滤掉非标准基因名（含点号、数字开头的）
    top5_genes = {g for g in top5_genes if g and g[0].isalpha() and "." not in g}
    logger.info("Top-5%%融合数量: %d, 唯一3'基因数: %d", top5_threshold, len(top5_genes))

    # 在表达矩阵中查找这些基因
    expr_genes = set(expr.index.str.upper().str.strip())
    found_genes = top5_genes & expr_genes
    logger.info("在表达矩阵中找到的基因数: %d / %d", len(found_genes), len(top5_genes))

    # 对每个基因进行t检验
    results = []
    for gene in sorted(found_genes):
        # 查找匹配的基因行（大小写不敏感）
        matched_rows = expr[expr.index.str.upper().str.strip() == gene]
        if matched_rows.empty:
            continue
        gene_expr = matched_rows.iloc[0]

        tumor_vals = gene_expr[tumor_samples].dropna().values.astype(float)
        normal_vals = gene_expr[normal_samples].dropna().values.astype(float)

        if len(tumor_vals) < 3 or len(normal_vals) < 3:
            continue

        t_stat, p_value = stats.ttest_ind(tumor_vals, normal_vals, equal_var=False)
        effect_size = cohens_d(tumor_vals, normal_vals)
        log2fc = np.log2((np.mean(tumor_vals) + 1) / (np.mean(normal_vals) + 1))

        results.append({
            "gene": gene,
            "mean_tumor": np.mean(tumor_vals),
            "mean_normal": np.mean(normal_vals),
            "log2FC": log2fc,
            "t_statistic": t_stat,
            "p_value": p_value,
            "cohens_d": effect_size,
            "n_tumor": len(tumor_vals),
            "n_normal": len(normal_vals),
            "significant_p005": p_value < 0.05,
            "significant_p001": p_value < 0.01,
        })

    result_df = pd.DataFrame(results)
    if not result_df.empty:
        # 多重检验校正（Benjamini-Hochberg）
        from statsmodels.stats.multitest import multipletests
        valid_mask = result_df["p_value"].notna() & (result_df["p_value"] > 0) & (result_df["p_value"] < 1)
        p_adj = np.ones(len(result_df))
        if valid_mask.sum() > 0:
            p_adj[valid_mask] = multipletests(
                result_df.loc[valid_mask, "p_value"].values, method="fdr_bh"
            )[1]
        result_df["p_adj_bh"] = p_adj
        result_df = result_df.sort_values("p_value").reset_index(drop=True)
        sig_count = (result_df["p_value"] < 0.05).sum()
        logger.info("显著差异基因数 (p<0.05): %d / %d", sig_count, len(result_df))
    else:
        result_df["p_adj_bh"] = []

    return result_df


def validate_program_score_enrichment(
    expr: pd.DataFrame,
    cfos_ranked: pd.DataFrame,
    program_scores: pd.DataFrame,
    tumor_samples: list,
) -> pd.DataFrame:
    """
    验证b：程序评分富集验证。
    检查CFOS高分融合的3'基因是否与已知致癌程序（RTK_MAPK, MYC_E2F等）相关。
    """
    logger.info("=" * 60)
    logger.info("验证b: 程序评分富集验证 — 3'基因表达与程序评分相关性")
    logger.info("=" * 60)

    # 获取CFOS高分融合的3'基因
    total_fusions = len(cfos_ranked)
    top10_threshold = int(np.ceil(total_fusions * 0.10))
    top10_fusions = cfos_ranked.nsmallest(top10_threshold, "cfos_final")
    top10_genes = set(top10_fusions["gene3"].dropna().astype(str).str.upper().str.strip())
    top10_genes = {g for g in top10_genes if g and g[0].isalpha() and "." not in g}

    expr_genes = set(expr.index.str.upper().str.strip())
    found_genes = top10_genes & expr_genes

    # 只保留肿瘤样本
    prog_tumor = program_scores[
        program_scores["sample_id"].str.startswith("LC_C")
    ].copy()

    # 核心程序维度（排除3个target expression维度）
    core_programs = ["RTK_MAPK", "MYC_E2F", "EMT", "IFN_AP", "SECRETORY_ERBB", "CELL_CYCLE"]

    results = []
    for gene in sorted(found_genes):
        matched_rows = expr[expr.index.str.upper().str.strip() == gene]
        if matched_rows.empty:
            continue
        gene_expr = matched_rows.iloc[0]

        for prog in core_programs:
            if prog not in prog_tumor.columns:
                continue

            # 对齐样本
            common_samples = [s for s in tumor_samples if s in prog_tumor["sample_id"].values]
            if len(common_samples) < 5:
                continue

            gene_vals = gene_expr[common_samples].dropna().values.astype(float)
            prog_vals = prog_tumor.set_index("sample_id").loc[common_samples, prog].values.astype(float)

            # 移除NaN
            mask = ~(np.isnan(gene_vals) | np.isnan(prog_vals))
            gene_vals = gene_vals[mask]
            prog_vals = prog_vals[mask]

            if len(gene_vals) < 5:
                continue

            corr, p_val = stats.spearmanr(gene_vals, prog_vals)

            results.append({
                "gene": gene,
                "program": prog,
                "spearman_rho": corr,
                "p_value": p_val,
                "n_samples": len(gene_vals),
            })

    result_df = pd.DataFrame(results)
    if not result_df.empty:
        from statsmodels.stats.multitest import multipletests
        valid_mask = result_df["p_value"].notna() & (result_df["p_value"] > 0) & (result_df["p_value"] < 1)
        p_adj = np.ones(len(result_df))
        if valid_mask.sum() > 0:
            p_adj[valid_mask] = multipletests(
                result_df.loc[valid_mask, "p_value"].values, method="fdr_bh"
            )[1]
        result_df["p_adj_bh"] = p_adj
        result_df = result_df.sort_values("p_value").reset_index(drop=True)
        sig_count = (result_df["p_adj_bh"] < 0.05).sum()
        logger.info("显著相关基因-程序对数 (BH adj p<0.05): %d / %d",
                     sig_count, len(result_df))
    else:
        result_df["p_adj_bh"] = []

    return result_df


def validate_patient_stratification(
    expr: pd.DataFrame,
    cfos_ranked: pd.DataFrame,
    program_scores: pd.DataFrame,
    tumor_samples: list,
) -> pd.DataFrame:
    """
    验证c：患者分层验证。
    将GSE40419肿瘤样本按3'靶基因表达中位数分为高/低组，比较程序评分差异。
    """
    logger.info("=" * 60)
    logger.info("验证c: 患者分层验证 — 按基因表达中位数分层比较程序评分")
    logger.info("=" * 60)

    # 选取Top-5%融合的3'基因
    total_fusions = len(cfos_ranked)
    top5_threshold = int(np.ceil(total_fusions * 0.05))
    top5_fusions = cfos_ranked.nsmallest(top5_threshold, "cfos_final")
    top5_genes = set(top5_fusions["gene3"].dropna().astype(str).str.upper().str.strip())
    top5_genes = {g for g in top5_genes if g and g[0].isalpha() and "." not in g}

    expr_genes = set(expr.index.str.upper().str.strip())
    found_genes = top5_genes & expr_genes

    prog_tumor = program_scores[
        program_scores["sample_id"].str.startswith("LC_C")
    ].copy()

    core_programs = ["RTK_MAPK", "MYC_E2F", "EMT", "IFN_AP", "SECRETORY_ERBB", "CELL_CYCLE"]

    results = []
    for gene in sorted(found_genes):
        matched_rows = expr[expr.index.str.upper().str.strip() == gene]
        if matched_rows.empty:
            continue
        gene_expr = matched_rows.iloc[0]

        common_samples = [s for s in tumor_samples if s in prog_tumor["sample_id"].values]
        if len(common_samples) < 10:
            continue

        gene_vals = gene_expr[common_samples].dropna().values.astype(float)
        median_val = np.median(gene_vals)

        high_samples = [s for s in common_samples if gene_expr[s] > median_val]
        low_samples = [s for s in common_samples if gene_expr[s] <= median_val]

        if len(high_samples) < 5 or len(low_samples) < 5:
            continue

        for prog in core_programs:
            if prog not in prog_tumor.columns:
                continue

            prog_df = prog_tumor.set_index("sample_id")
            high_vals = prog_df.loc[high_samples, prog].dropna().values.astype(float)
            low_vals = prog_df.loc[low_samples, prog].dropna().values.astype(float)

            if len(high_vals) < 3 or len(low_vals) < 3:
                continue

            u_stat, p_val = stats.mannwhitneyu(high_vals, low_vals, alternative="two-sided")
            effect = cohens_d(high_vals, low_vals)

            results.append({
                "gene": gene,
                "program": prog,
                "n_high": len(high_vals),
                "n_low": len(low_vals),
                "mean_high": np.mean(high_vals),
                "mean_low": np.mean(low_vals),
                "mean_diff": np.mean(high_vals) - np.mean(low_vals),
                "mann_whitney_u": u_stat,
                "p_value": p_val,
                "cohens_d": effect,
            })

    result_df = pd.DataFrame(results)
    if not result_df.empty:
        from statsmodels.stats.multitest import multipletests
        valid_mask = result_df["p_value"].notna() & (result_df["p_value"] > 0) & (result_df["p_value"] < 1)
        p_adj = np.ones(len(result_df))
        if valid_mask.sum() > 0:
            p_adj[valid_mask] = multipletests(
                result_df.loc[valid_mask, "p_value"].values, method="fdr_bh"
            )[1]
        result_df["p_adj_bh"] = p_adj
        result_df = result_df.sort_values("p_value").reset_index(drop=True)
        sig_count = (result_df["p_adj_bh"] < 0.05).sum()
        logger.info("显著分层差异基因-程序对数 (BH adj p<0.05): %d / %d",
                     sig_count, len(result_df))
    else:
        result_df["p_adj_bh"] = []

    return result_df


def validate_driver_gene_expression(
    expr: pd.DataFrame,
    tumor_samples: list,
    normal_samples: list,
) -> pd.DataFrame:
    """
    验证d：已知驱动基因表达验证。
    检查ALK, RET, ROS1, NTRK1, MET, FGFR1/2/3, BRAF在肿瘤vs正常中的表达。
    """
    logger.info("=" * 60)
    logger.info("验证d: 已知驱动基因表达验证")
    logger.info("=" * 60)

    expr_genes = set(expr.index.str.upper().str.strip())
    results = []

    for gene in KNOWN_DRIVER_GENES:
        matched_rows = expr[expr.index.str.upper().str.strip() == gene]
        if matched_rows.empty:
            results.append({
                "gene": gene,
                "found_in_matrix": False,
                "mean_tumor": np.nan,
                "mean_normal": np.nan,
                "log2FC": np.nan,
                "t_statistic": np.nan,
                "p_value": np.nan,
                "cohens_d": np.nan,
                "n_tumor": 0,
                "n_normal": 0,
            })
            continue

        gene_expr = matched_rows.iloc[0]
        tumor_vals = gene_expr[tumor_samples].dropna().values.astype(float)
        normal_vals = gene_expr[normal_samples].dropna().values.astype(float)

        if len(tumor_vals) < 3 or len(normal_vals) < 3:
            results.append({
                "gene": gene,
                "found_in_matrix": True,
                "mean_tumor": np.mean(tumor_vals) if len(tumor_vals) > 0 else np.nan,
                "mean_normal": np.mean(normal_vals) if len(normal_vals) > 0 else np.nan,
                "log2FC": np.nan,
                "t_statistic": np.nan,
                "p_value": np.nan,
                "cohens_d": np.nan,
                "n_tumor": len(tumor_vals),
                "n_normal": len(normal_vals),
            })
            continue

        t_stat, p_value = stats.ttest_ind(tumor_vals, normal_vals, equal_var=False)
        effect_size = cohens_d(tumor_vals, normal_vals)
        log2fc = np.log2((np.mean(tumor_vals) + 1) / (np.mean(normal_vals) + 1))

        results.append({
            "gene": gene,
            "found_in_matrix": True,
            "mean_tumor": np.mean(tumor_vals),
            "mean_normal": np.mean(normal_vals),
            "log2FC": log2fc,
            "t_statistic": t_stat,
            "p_value": p_value,
            "cohens_d": effect_size,
            "n_tumor": len(tumor_vals),
            "n_normal": len(normal_vals),
        })

    result_df = pd.DataFrame(results)
    logger.info("驱动基因验证完成: %d 个基因", len(result_df))
    return result_df


def generate_summary(
    expr_assoc: pd.DataFrame,
    prog_enrich: pd.DataFrame,
    patient_strat: pd.DataFrame,
    driver_expr: pd.DataFrame,
) -> dict:
    """生成验证结果汇总JSON。"""
    summary = {
        "验证a_表达程序关联": {
            "top5pct_3prime_genes_tested": len(expr_assoc),
            "significant_p005": int((expr_assoc["p_value"] < 0.05).sum()) if not expr_assoc.empty else 0,
            "significant_p001": int((expr_assoc["p_value"] < 0.01).sum()) if not expr_assoc.empty else 0,
            "significant_bh_adj005": int((expr_assoc["p_adj_bh"] < 0.05).sum()) if not expr_assoc.empty and "p_adj_bh" in expr_assoc.columns else 0,
            "upregulated_in_tumor": int((expr_assoc["log2FC"] > 0).sum()) if not expr_assoc.empty else 0,
            "downregulated_in_tumor": int((expr_assoc["log2FC"] < 0).sum()) if not expr_assoc.empty else 0,
        },
        "验证b_程序评分富集": {
            "gene_program_pairs_tested": len(prog_enrich),
            "significant_bh_adj005": int((prog_enrich["p_adj_bh"] < 0.05).sum()) if not prog_enrich.empty and "p_adj_bh" in prog_enrich.columns else 0,
            "top_correlated_pairs": [],
        },
        "验证c_患者分层": {
            "gene_program_pairs_tested": len(patient_strat),
            "significant_bh_adj005": int((patient_strat["p_adj_bh"] < 0.05).sum()) if not patient_strat.empty and "p_adj_bh" in patient_strat.columns else 0,
        },
        "验证d_驱动基因表达": {
            "genes_found": int(driver_expr["found_in_matrix"].sum()),
            "genes_total": len(driver_expr),
            "genes_overexpressed_p005": int(
                ((driver_expr["p_value"] < 0.05) & (driver_expr["log2FC"] > 0)).sum()
            ) if not driver_expr.empty else 0,
        },
    }

    # 添加Top关联对
    if not prog_enrich.empty and "p_adj_bh" in prog_enrich.columns:
        top_pairs = prog_enrich.nsmallest(5, "p_value")
        for _, row in top_pairs.iterrows():
            summary["验证b_程序评分富集"]["top_correlated_pairs"].append({
                "gene": row["gene"],
                "program": row["program"],
                "rho": round(float(row["spearman_rho"]), 4),
                "p": round(float(row["p_value"]), 6),
            })

    return summary


def main() -> None:
    """主函数：执行所有验证步骤并输出结果。"""
    logger.info("=" * 60)
    logger.info("GSE40419 表达验证分析开始")
    logger.info("=" * 60)

    # ------------------------------------------------------------------
    # 1. 读取数据
    # ------------------------------------------------------------------
    expr_file = DATA_RAW / "geo" / "supp" / "GSE40419_LC-87_RPKM_expression.txt.gz"
    cfos_file = TABLES / "cfos_ranked.tsv"
    prog_file = TABLES / "gse40419_program_scores_by_sample.tsv"

    # 检查输入文件是否存在
    for f in [expr_file, cfos_file, prog_file]:
        if not f.exists():
            logger.error("输入文件不存在: %s", f)
            sys.exit(1)

    expr, tumor_samples, adjacent_samples, normal_samples = load_expression_matrix(expr_file)
    cfos_ranked = load_cfos_ranked(cfos_file)
    program_scores = load_program_scores(prog_file)

    # ------------------------------------------------------------------
    # 2. 执行验证
    # ------------------------------------------------------------------

    # 验证a：表达程序关联验证
    expr_assoc = validate_expression_program_association(
        expr, cfos_ranked, tumor_samples, normal_samples
    )

    # 验证b：程序评分富集验证
    prog_enrich = validate_program_score_enrichment(
        expr, cfos_ranked, program_scores, tumor_samples
    )

    # 验证c：患者分层验证
    patient_strat = validate_patient_stratification(
        expr, cfos_ranked, program_scores, tumor_samples
    )

    # 验证d：已知驱动基因表达验证
    driver_expr = validate_driver_gene_expression(
        expr, tumor_samples, normal_samples
    )

    # ------------------------------------------------------------------
    # 3. 生成汇总报告
    # ------------------------------------------------------------------
    summary = generate_summary(expr_assoc, prog_enrich, patient_strat, driver_expr)

    # ------------------------------------------------------------------
    # 4. 保存结果
    # ------------------------------------------------------------------

    # 综合验证报告
    report_file = TABLES / "gse40419_expression_validation_report.tsv"
    # 将所有验证结果合并到一个报告中
    with open(report_file, "w", encoding="utf-8") as f:
        f.write("# GSE40419 表达验证综合报告\n")
        f.write("# 生成时间: 自动化分析\n\n")

        f.write("## 验证a: Top-5%%融合3'基因表达差异 (肿瘤 vs 正常)\n")
        expr_assoc.to_csv(f, sep="\t", index=False, float_format="%.6g")
        f.write("\n\n")

        f.write("## 验证b: 3'基因表达与致癌程序评分相关性\n")
        prog_enrich.to_csv(f, sep="\t", index=False, float_format="%.6g")
        f.write("\n\n")

        f.write("## 验证c: 患者分层验证 (按基因表达中位数)\n")
        patient_strat.to_csv(f, sep="\t", index=False, float_format="%.6g")
    logger.info("综合验证报告已保存: %s", report_file)

    # 汇总JSON
    summary_file = TABLES / "gse40419_expression_validation_summary.json"
    with open(summary_file, "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)
    logger.info("汇总JSON已保存: %s", summary_file)

    # 驱动基因表达表
    driver_file = TABLES / "gse40419_driver_gene_expression.tsv"
    driver_expr.to_csv(driver_file, sep="\t", index=False, float_format="%.6g")
    logger.info("驱动基因表达表已保存: %s", driver_file)

    # ------------------------------------------------------------------
    # 5. 打印关键结果摘要
    # ------------------------------------------------------------------
    logger.info("=" * 60)
    logger.info("验证结果摘要")
    logger.info("=" * 60)
    logger.info("验证a: Top-5%% 3'基因 — 测试%d个, p<0.05显著%d个",
                len(expr_assoc), summary["验证a_表达程序关联"]["significant_p005"])
    logger.info("验证b: 程序评分富集 — 测试%d对, BH adj p<0.05显著%d对",
                len(prog_enrich), summary["验证b_程序评分富集"]["significant_bh_adj005"])
    logger.info("验证c: 患者分层 — 测试%d对, BH adj p<0.05显著%d对",
                len(patient_strat), summary["验证c_患者分层"]["significant_bh_adj005"])
    logger.info("验证d: 驱动基因 — 找到%d/%d个, 肿瘤高表达(p<0.05)%d个",
                summary["验证d_驱动基因表达"]["genes_found"],
                summary["验证d_驱动基因表达"]["genes_total"],
                summary["验证d_驱动基因表达"]["genes_overexpressed_p005"])
    logger.info("=" * 60)
    logger.info("GSE40419 表达验证分析完成")


if __name__ == "__main__":
    main()
