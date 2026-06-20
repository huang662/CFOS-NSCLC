# Nature Communications 提交 - 图/表/手稿对应关系表

**目标期刊**: Nature Communications (IF 14.7, 综合性 1区 TOP)
**策略**: 图片、补充表格和手稿完全对应,精简补充表数量

---

## 一、主手稿中引用的图表(图片+表格)

### 主图 (6个,必须与手稿完全对应)

| 主图编号 | 标题 | 面板数 | 主手稿引用章节 |
|---------|------|--------|--------------|
| **Fig. 6** | 架构约束框架概览 | 1 | Introduction, Fig. 6 |
| **Fig. 1** | 架构约束原理 | 6 (a-f) | Results §1, Fig. 1a-f |
| **Fig. 2** | 独立验证 (COSMIC + GENIE BPC) | 6 (a-f) | Results §2, Fig. 2a-f |
| **Fig. 3** | 方向性生物学验证 | 6 (a-f) | Results §3, Fig. 3a-f |
| **Fig. 4** | 架构门控排名表现与稳健性 | 6 (a-f) | Results §4-5, Fig. 4a-f |
| **Fig. 5** | 候选景观与 FAM 注释 | 6 (a-f) | Results §6-7, Fig. 5a-f |

### 主表 (1个,Table 1 - 核心排名表现)

| 表编号 | 标题 | 主手稿引用章节 |
|--------|------|--------------|
| **Table 1** | 架构门控排名表现 vs TCGA LUAD/LUSC 一致性终点 | Results §4, Table 1 |

---

## 二、补充材料(精简后)

### 补充图 (7个, S1-S7)

| 补充图编号 | 标题 | 主手稿引用 |
|----------|------|----------|
| **Fig. S1** | TCGA LUAD/LUSC Kaplan-Meier 生存曲线 | Methods §Survival, Fig. S1 |
| **Fig. S2** | GSE40419 免疫原型热图 | Methods §Expression programs, Fig. S2 |
| **Fig. S3** | AlphaFold 域结构支持 (pLDDT + PAE) | Methods §Structural validation, Fig. S3 |
| **Fig. S4** | 严格源留出验证 | Methods §Validation, Fig. S4 |
| **Fig. S5** | 外部 benchmark 对比 | Discussion §Comparison, Fig. S5 |
| **Fig. S6** | DepMap 融合阳性表达程序 | Methods §DepMap, Fig. S6 |
| **Fig. S7** | 校准可靠性图 | Methods §Calibration, Fig. S7 |

### 补充表 (12个, S1-S12, 精简自原 S1-S28)

**精简原则**:
- ✅ 保留:核心数据集、特征、稳健性、案例研究、药物靶标
- ❌ 移除/合并:重复的负控制、多余的权重分析

| 补充表编号 | 标题 | 来源(原编号) | 保留理由 |
|----------|------|------------|---------|
| **Table S1** | 开放数据源清单 | (原 S1) | 数据集核心清单 |
| **Table S2** | NSCLCOpenFusionAtlas Top-50 | (原 S2 + S3 合并) | 完整融合目录 |
| **Table S3** | 案例研究特征分解 | (原 S4) | 重要代表案例 |
| **Table S4** | 复发-架构相空间统计 | (原 S5) | 相空间核心证据 |
| **Table S5** | 5层特征工程规范 | (原 S6) | 方法核心 |
| **Table S6** | RNA-seq 呼叫器基准 | (原 S7 + S8 + S9 合并) | 验证基准合并 |
| **Table S7** | 源留出 + 特征消融 | (原 S11 + S12 + S25 合并) | 稳健性合并 |
| **Table S8** | 药物-靶标一致性 (PRISM) | (原 S19 + S20 合并) | 药理学核心 |
| **Table S9** | FAM 域映射 | (原 S13 + S14 + S15 合并) | 机制注释合并 |
| **Table S10** | 通路与生存证据 | (新合并 S17 + S18 + S23 + S28) | 生物学证据综合 |
| **Table S11** | 参数敏感性与权重 | (原 S10 + S26 合并) | 稳健性补充 |
| **Table S12** | 校准与基准 | (新合并 S22 + S24 + S27) | 评估指标综合 |

**精简统计**:
- 原:28 个补充表 (S1-S28)
- 现:12 个补充表 (S1-S12)
- 减少:**16 个 (-57%)**

---

## 三、图片-表格-手稿完整性核对

### 主图-手稿对应(6个主图)

- ✅ Fig. 6 (1 面板) ↔ Figure Legends 概览
- ✅ Fig. 1a-f (6 面板) ↔ Results §1 架构约束原理
- ✅ Fig. 2a-f (6 面板) ↔ Results §2 独立验证
- ✅ Fig. 3a-f (6 面板) ↔ Results §3 方向性生物学验证
- ✅ Fig. 4a-f (6 面板) ↔ Results §4-5 门控与稳健性
- ✅ Fig. 5a-f (6 面板) ↔ Results §6-7 候选景观与 FAM

### 主表-手稿对应(1个主表)

- ✅ Table 1 ↔ Results §4 架构门控排名

### 补充图-手稿对应(7个补充图)

- ✅ Fig. S1-S7 ↔ Methods + Discussion

### 补充表-手稿对应(12个补充表)

- ✅ Table S1 (Data sources) ↔ Methods §Data sources
- ✅ Table S2 (Atlas Top-50) ↔ Results §6 候选景观
- ✅ Table S3 (Case studies) ↔ Results §3 案例
- ✅ Table S4 (Phase space) ↔ Results §1 相空间
- ✅ Table S5 (Features) ↔ Methods §Feature engineering
- ✅ Table S6 (RNA-seq callers) ↔ Methods §Caller validation
- ✅ Table S7 (Robustness) ↔ Results §5 稳健性
- ✅ Table S8 (PRISM) ↔ Results §3 药物-靶标
- ✅ Table S9 (FAM) ↔ Results §7 FAM
- ✅ Table S10 (Pathways+Survival) ↔ Results §3 通路+生存
- ✅ Table S11 (Sensitivity) ↔ Methods §Architecture gate
- ✅ Table S12 (Calibration) ↔ Methods §Evaluation

**完整性: 100% 一一对应**

---

## 四、Nature Communications 格式要求

- **主文字数**: ≤ 5,000 词 (本手稿目标 ~4,800 词)
- **参考文献**: 无硬性上限 (建议 30-50)
- **主图数**: 最多 8-10 个 (本手稿 6 个)
- **主表数**: 1-2 个 (本手稿 1 个)
- **补充材料**: 独立 PDF,无硬性上限
- **格式要求**: Nature 系列(双栏、Times New Roman 12pt)
- **影响因子**: 14.7 (2024)
- **APC**: 6,990 USD (2025)
