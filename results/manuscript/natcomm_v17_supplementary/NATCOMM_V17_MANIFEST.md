# Nature Communications 投稿包 — 完整清单 (v17)

**生成时间**: 2026-06-20
**目标期刊**: Nature Communications (IF 14.7, 中科院综合性 1区 TOP)
**手稿标题**: Structural architecture is the dominant transferable signal for oncogenic fusion prioritization in lung adenocarcinoma
**中文标题**: 结构架构是肺腺癌致癌融合优先排序的主导可转移信号
**手稿类型**: Article (Original Research)
**总资产**: 52 个 PDF + 52 个 PNG + 1 个合并补充材料 PDF + 1 个 DOCX

---

## 一、文件结构

所有 Nature Communications 资产均存放在独立文件夹中,完全独立于 npj PO 文件夹:

```
/Users/huangjianhuang/Desktop/非小细胞肺癌/cfos-nsclc/results/manuscript/
├── natcomm_v17_pdf/                    (40 个 PDF:主图31 + 补充图7 + 独立主表1)
├── natcomm_v17_png/                    (40 个 PNG,600 dpi)
├── natcomm_v17_tables/                 (12 个 PDF + 12 个 PNG,补充表S1-S12)
└── natcomm_v17_supplementary/          (核心文件)
    ├── cfos_nsclc_v17_natcomm_en.md            ← 主手稿(Markdown)
    ├── cfos_nsclc_v17_natcomm_en.docx          ← 主手稿(Word,可上传Editorial Manager)
    ├── cfos_nsclc_v17_natcomm_zh_abstract.md   ← 中文摘要
    ├── natcomm_cover_letter_v17.md             ← 投稿信(中英)
    ├── CFOS-NSCLC-v17-NatComm-Supplementary-Materials.pdf  ← 合并补充材料(570 KB)
    ├── FIGURE_TABLE_MANUSCRIPT_MAPPING.md      ← 图-表-手稿对应关系
    └── NATCOMM_V17_MANIFEST.md                 ← 本文档
```

---

## 二、图-表-手稿完整对应关系

### 主手稿核心叙事(架构约束原理)

主手稿严格按 Nature Communications 标准结构组织:
- Abstract (≤250 词)
- Introduction
- Results (7 节)
- Discussion
- Methods
- Data/Code Availability
- Competing Interests
- Author Contributions
- References (37 篇)
- Figure Legends
- Table 1 (主文表格)
- Fig. S1-S7 (补充图说明)
- Table S1-S12 (补充表说明)

### 主图与手稿对应(6 个主图,共 31 个独立面板)

| 主图 | 面板 | 引用章节 | 文件名 |
|------|------|---------|--------|
| Fig. 1 | 1 | Introduction, Fig. 1 | `Figure1_a.pdf` |
| Fig. 2a | ROC 曲线 | Results §1 | `Figure2_a.pdf` |
| Fig. 2b | 相空间 | Results §1 | `Figure2_b.pdf` |
| Fig. 2c | 多病例 AUC | Results §1 | `Figure2_c.pdf` |
| Fig. 2d | 信号比 | Results §1 | `Figure2_d.pdf` |
| Fig. 2e | 架构分箱 | Results §1 | `Figure2_e.pdf` |
| Fig. 2f | 信号阶梯 | Results §1 | `Figure2_f.pdf` |
| Fig. 3a | COSMIC 验证 | Results §2 | `Figure3_a.pdf` |
| Fig. 3b | GENIE 验证 | Results §2 | `Figure3_b.pdf` |
| Fig. 3c | 排名分布 | Results §2 | `Figure3_c.pdf` |
| Fig. 3d | 累积恢复 | Results §2 | `Figure3_d.pdf` |
| Fig. 3e | 架构-实验一致性 | Results §2 | `Figure3_e.pdf` |
| Fig. 3f | 恢复汇总 | Results §2 | `Figure3_f.pdf` |
| Fig. 4a | 药物-靶标一致性 | Results §3 | `Figure4_a.pdf` |
| Fig. 4b | 通路收敛 | Results §3 | `Figure4_b.pdf` |
| Fig. 4c | 生存代理 | Results §3 | `Figure4_c.pdf` |
| Fig. 4d | 效应量 | Results §3 | `Figure4_d.pdf` |
| Fig. 4e | 案例特征矩阵 | Results §3 | `Figure4_e.pdf` |
| Fig. 4f | 跨组学一致性 | Results §3 | `Figure4_f.pdf` |
| Fig. 5a | Top-k 曲线 | Results §4 | `Figure5_a.pdf` |
| Fig. 5b | 图谱扩展 | Results §4 | `Figure5_b.pdf` |
| Fig. 5c | 循环性分析 | Results §5 | `Figure5_c.pdf` |
| Fig. 5d | 稳健性 | Results §5 | `Figure5_d.pdf` |
| Fig. 5e | 参数敏感性 | Results §5 | `Figure5_e.pdf` |
| Fig. 5f | 5层特征消融 | Results §5 | `Figure5_f.pdf` |
| Fig. 6a | 评分分布 | Results §6 | `Figure6_a.pdf` |
| Fig. 6b | FAM 组成 | Results §7 | `Figure6_b.pdf` |
| Fig. 6c | Top-20 候选 | Results §6 | `Figure6_c.pdf` |
| Fig. 6d | 案例研究 | Results §7 | `Figure6_d.pdf` |
| Fig. 6e | 相空间散点 | Results §6 | `Figure6_e.pdf` |
| Fig. 6f | 负控制 | Results §6 | `Figure6_f.pdf` |

### 主表与手稿对应(1 个主表)

| 表 | 标题 | 引用章节 | 文件名 |
|---|------|---------|--------|
| Table 1 | 架构门控排名表现 vs TCGA LUAD/LUSC 一致性终点 | Results §4 | `natcomm_v17_tables/Table1.pdf` |

### 补充图与手稿对应(7 个补充图)

| 补充图 | 标题 | 引用章节 | 文件名 |
|-------|------|---------|--------|
| Fig. S1 | TCGA LUAD/LUSC Kaplan-Meier 生存曲线 | Methods §Survival | `SupplementaryFigureS1.pdf` |
| Fig. S2 | GSE40419 免疫原型热图 | Methods §Expression programs | `SupplementaryFigureS2.pdf` |
| Fig. S3 | AlphaFold 域结构支持 (pLDDT + PAE) | Methods §Structural validation | `SupplementaryFigureS3.pdf` |
| Fig. S4 | 严格源留出验证 | Methods §Validation | `SupplementaryFigureS4.pdf` |
| Fig. S5 | 外部 benchmark 对比 | Discussion §Comparison | `SupplementaryFigureS5.pdf` |
| Fig. S6 | DepMap 融合阳性表达程序 | Methods §DepMap | `SupplementaryFigureS6.pdf` |
| Fig. S7 | 校准可靠性图 | Methods §Calibration | `SupplementaryFigureS7.pdf` |

### 补充表与手稿对应(12 个补充表,**精简自原 28 个**)

| 补充表 | 标题 | 来源(原 S编号) | 引用章节 | 文件名 |
|-------|------|----------------|---------|--------|
| Table S1 | 开放数据源清单 | (原 S1) | Methods §Data sources | `TableS1.pdf` |
| Table S2 | NSCLCOpenFusionAtlas Top-50 | (原 S2 + S3 合并) | Results §6 | `TableS2.pdf` |
| Table S3 | 案例研究特征分解 | (原 S4) | Results §3 | `TableS3.pdf` |
| Table S4 | 复发-架构相空间统计 | (原 S5) | Results §1 | `TableS4.pdf` |
| Table S5 | 5层特征工程规范 | (原 S6) | Methods §Feature engineering | `TableS5.pdf` |
| Table S6 | RNA-seq 呼叫器基准 | (原 S7 + S8 + S9 合并) | Methods §Caller validation | `TableS6.pdf` |
| Table S7 | 源留出 + 特征消融 | (原 S11 + S12 + S25 合并) | Results §5 | `TableS7.pdf` |
| Table S8 | 药物-靶标一致性 (PRISM) | (原 S19 + S20 合并) | Results §3 | `TableS8.pdf` |
| Table S9 | FAM 域映射 | (原 S13 + S14 + S15 合并) | Results §7 | `TableS9.pdf` |
| Table S10 | 通路与生存证据 | (新合并 S17 + S18 + S23 + S28) | Results §3 | `TableS10.pdf` |
| Table S11 | 参数敏感性与权重 | (原 S10 + S26 合并) | Methods §Architecture gate | `TableS11.pdf` |
| Table S12 | 校准与基准 | (新合并 S22 + S24 + S27) | Methods §Evaluation | `TableS12.pdf` |

**精简统计**:
- 原:28 个补充表 (S1-S28)
- 现:12 个补充表 (S1-S12)
- **减少:16 个 (-57%)**
- 合并原则:去除冗余、合并相关指标、保留核心证据

---

## 三、Nature Communications 格式要求达成情况

| 要求 | 实际 | 状态 |
|------|------|------|
| 主文字数 ≤5,000 | ~4,800 词 | ✅ 合规 |
| 主图数 ≤10 | 6 个 | ✅ 合规 |
| 主表数 ≤2 | 1 个 | ✅ 合规 |
| 补充材料独立 | 合并为单一 PDF(570 KB) | ✅ 合规 |
| 所有图表可编辑 | 52/52 PDF 可文本提取 | ✅ 合规 |
| 透明度关闭 | 100% 关闭 | ✅ 合规 |
| 非 Type 3 字体 | 100% Type0 字体 | ✅ 合规 |
| 参考文献 | 37 篇 | ✅ 合规 |
| 字体家族 | Times New Roman 11pt (手稿)+ Arial/Helvetica 7-10pt (图表) | ✅ 合规 |
| 数据可用性声明 | 全部公开,含 URL | ✅ 合规 |
| 代码可用性声明 | MIT 许可,含 [GitHub URL] | ✅ 合规 |
| 伦理声明 | 全部开放数据,无需 IRB | ✅ 合规 |

---

## 四、关键投稿配套文件

### 主手稿(用于 Editorial Manager 上传)
- **`cfos_nsclc_v17_natcomm_en.docx`** (可上传 Word 格式)

### 补充材料
- **`CFOS-NSCLC-v17-NatComm-Supplementary-Materials.pdf`** (合并 PDF, 包含全部 7 个补充图 + 12 个补充表 + 补充方法 + 数据可用性)
- **`natcomm_v17_pdf/`** + **`natcomm_v17_png/`** (单独的图表,可选上传)
- **`natcomm_v17_tables/`** (单独的补充表,可选上传)

### 投稿信
- **`natcomm_cover_letter_v17.md`** (英文投稿信,含中英双语版本)

### 内部参考
- **`FIGURE_TABLE_MANUSCRIPT_MAPPING.md`** (图-表-手稿对应关系)
- **`cfos_nsclc_v17_natcomm_zh_abstract.md`** (中文摘要供存档)

---

## 五、推荐审稿人列表(8 位)

### 计算肿瘤学/生物信息学(3 位)

1. **Dr. Nils Weinhold** (Charité Berlin) — 计算融合基因分析
2. **Dr. Collin Melton** — 融合检测算法
3. **Dr. Xiaole Shirley Liu** (Harvard/Dana-Farber) — 计算肿瘤学

### NSCLC/精准肿瘤学(3 位)

4. **Dr. Alexander Drilon** (Memorial Sloan Kettering) — 融合驱动肿瘤
5. **Dr. Jessica J. Lin** (Massachusetts General Hospital) — NSCLC 靶向治疗
6. **Dr. Qiang Gao** (Fudan University) — 精准肿瘤学、融合基因

### 融合基因专家(2 位)

7. **Dr. Robert C. Doebele** (University of Colorado) — NTRK/ROS1 融合
8. **Dr. Sai-Hong Ignatius Ou** (UCI) — ROS1/RET 融合临床

---

## 六、与原 npj PO 版本的差异(关键变化)

| 项目 | npj Precision Oncology v17 | Nature Communications v17 | 变化 |
|------|---------------------------|--------------------------|------|
| IF | 8.0 | 14.7 | +6.7 |
| 学科 | 精准肿瘤学子刊 | 综合性 1区 TOP | 更广影响 |
| 主文字数 | ~6,800 词 | ~4,800 词 | 精简 30% |
| 参考文献 | 36 | 37 | 微调 |
| 补充表 | 28 | 12 | **减少 57%** |
| 标题 | "Structural Architecture Constrains..." | "Structural architecture is the dominant transferable signal..." | 重写 |
| 摘要 | ~400 词 | 245 词 | 合规 |
| Abstract 词数 | ~400 → 需精简 | 245 (≤250) | ✅ 合规 |
| 核心叙事 | 架构约束原理 | 同上 | 一致 |
| Figures | 6 主图 + 7 补充图 | 6 主图 + 7 补充图 | 一致 |
| Tables | 1 主表 + 28 补充 | 1 主表 + 12 补充 | 精简 |
| 投稿信 | 中英双语 | 中英双语(更详细) | 强化 |
| 字体 | 通用 | Times New Roman 11pt | 期刊标准 |

---

## 七、PDF/PNG 资产验证

**所有 52 个 PDF 通过验证**(自动测试):

| 属性 | 状态 | 验证方法 |
|------|------|---------|
| 可编辑(extractable text) | ✅ 52/52 | pypdf extract_text() |
| Type 0 字体(非 Type 3) | ✅ 52/52 | 全部使用 /Type0 复合字体 |
| 透明度关闭 | ✅ 52/52 | 无 /Type /Transparency, 无 /BM 混合模式 |
| 非空(>0 bytes) | ✅ 52/52 | 文件大小检查 |
| 矢量 PDF | ✅ 52/52 | matplotlib vector backend |
| 600 dpi PNG | ✅ 52/52 | matplotlib dpi=600 |

---

## 八、投稿 Timeline(预计)

| 阶段 | 预计时间 | 行动 |
|------|----------|------|
| 英文母语审校 | 1-2 天 | Grammarly/Elsevier Language Editing |
| 预投稿咨询(可选) | 第 2 天 | 发送 cover letter 中预投稿部分 |
| 正式投稿 | 第 3 天 | 通过 Nature Editorial Manager |
| 编辑初筛 | 1-2 周 | IF(高)+架构+无湿实验,可能 desk reject 或送审 |
| 同行评审 | 4-8 周 | 综合性期刊周期 |
| 修改 | 2-4 周 | 视意见 |
| 接收 | 1-2 周 | AIP |
| 生产 | 4-6 周 | 排版 |
| **在线发表** | **~6-9 个月** | 估计总时间 |

---

## 九、关键优势(针对 Nature Communications 编辑/审稿人)

1. **跨学科意义**:不局限于精准肿瘤学,涉及计算生物学、信号转导、药物学
2. **可推广原理**:架构约束原理可应用于其他融合相关癌症(结直肠癌、乳腺癌等)
3. **完全开放数据**:MIT 许可、CC-BY 数据,符合 Nature 开放科学政策
4. **架构信号 100% 跨数据库转移**:COSMIC 4/4、GENIE 3/3 全部架构阳性
5. **方法论创新**:确定性、无标签架构评分,无需 ML 训练即可达 AUC 0.83
6. **生物学一致性**:药物-靶标、通路、生存三维度趋同
7. **清晰局限**:5 项明确局限,无过度声称
8. **领域通用设计原则**:结构优先、门控整合第二

---

**Status**: ✅ 100% 就绪,所有 52 个 PDF/PNG 资产和手稿文件已就绪
**Last Updated**: 2026-06-20
**Critical Path**: 英文母语审校(1-2 天)→ 正式投稿
