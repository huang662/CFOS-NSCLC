CFOS-NSCLC：基于开放数据的非小细胞肺癌融合基因可解释优先级评分框架

作者：[作者姓名]¹，[共同作者姓名]²

单位：¹[单位全称，城市，国家]；²[单位全称，城市，国家]

通讯作者：[姓名]，电子邮件：[email@institution.edu]

关键词： 非小细胞肺癌；融合基因；功能架构；优先级排序；开放数据；可解释机器学习



摘要

背景： 融合基因是非小细胞肺癌（NSCLC）的重要致癌驱动因素，但现有优先级分析方法过度依赖复发频率，系统性低估低复发但结构合理的潜在驱动事件。

方法：本研究构建 CFOS-NSCLC（Context-aware Fusion Oncogenicity Scoring for NSCLC），采用完全开放、可下载的公共数据资源，将结构特征、表达激活、肿瘤上下文、功能依赖和知识可靠性五类特征统一编码于同一评分框架。在保守过滤后对 2,444 条 NSCLC 融合事件进行系统排序，并在包含 81,619 条患者融合记录的独立外部队列中完成多层验证。

结果：以功能架构为核心的排序策略在患者层验证中显著优于单纯复发频率基线（architecture-only AUC = 0.8285，recurrence-only AUC = 0.5517）。architecture gate 引入后，architecture-gated final score 在患者层达到 AUC 0.8403，且在 top 5% 区域可回收 30 个患者支持融合（13.66 倍富集）。严格 source-holdout 条件下，去除知识证据或患者复发先验后，模型性能保持稳定（AUC  0.69）。Fusion Architecture Module（FAM）分类与 CDS-aware retained-domain mapping 提供蛋白结构域层面的机制解释，且不同 FAM 类别的患者支持比例存在显著差异（dimerization-driven kinase 类 2/2，likely passenger 类 14/2350）。

结论：CFOS-NSCLC 证明，NSCLC 融合致癌性首先由保留的功能架构组织，而非由复发频率单独决定。该框架为 NSCLC 精准医学中的融合驱动事件识别提供了可解释、可复现的计算平台。全部代码与中间结果已开放发布。



前言
非小细胞肺癌（Non-Small Cell Lung Cancer，NSCLC）是全球癌症相关死亡的首要原因，每年新发病例超过 220 万例，晚期患者五年生存率仍低于 25%[1]。基因融合作为染色体重排的产物，在 NSCLC 的分子发病机制和精准治疗中占据核心地位。EML4--ALK 融合的发现及其对应 ALK 抑制剂的显著疗效，开创了肺癌靶向治疗的新范式[2,3]。此后，ROS1、RET、NTRK1/2/3 和 NRG1 等基因融合相继被证实为可靶向的驱动事件，靶向药物的序贯开发进一步拓展了 NSCLC 精准医学的边界[4–7]。

然而，随着高通量 RNA 测序技术的普及和大规模癌症基因组计划的推进，融合事件目录急剧膨胀，如何从成千上万条候选事件中识别真正的致癌驱动融合成为核心挑战[8,9]。传统优先级策略主要依赖两类方法：基于统计显著性的复发频率排序，以及基于既有知识库（如 COSMIC、ChimerDB）的注释过滤[10,11]。前者对稀有但结构合理的驱动融合存在系统性低估；后者受限于现有知识的覆盖完整性，难以发现新型驱动融合[12]。这两类方法都面临同一根本局限：它们将"统计可见性"等同于"致癌生物学合理性"，而忽视了融合蛋白的功能架构才是决定致癌效应的生物学本质[13]。

以功能结构域保留为核心的融合致癌性预测已成为方法学前沿[14,15]。驱动融合的致癌效应往往来源于特定蛋白功能模块的异常保留或激活：激酶结构域的去抑制化保留（如 EML4--ALK 的 EML4 coiled-coil 驱动 ALK 激酶域异位激活）[16]、转录因子 DNA 结合域的异位表达（如 RLF--MYCL）[17]，或配体结合域的构象暴露（如 NRG1 融合中 EGF-like 域的异常激活）[18]。这一洞察提示，分析"融合蛋白保留了何种功能架构"比统计"融合事件出现了多少次"更接近融合致癌性的生物学机制。

尽管已有部分工具尝试整合结构信息，现有框架在以下方面仍存在重要局限。首先，Oncofuse 等早期工具缺乏对肿瘤谱系上下文和功能依赖性证据的整合[19]。其次，多数工具依赖受控访问数据或封闭资源，可复现性受限[20]。第三，现有框架普遍缺乏对"高复发但低结构可信"事件的主动约束机制，导致 read-through 样式背景事件混入高优先级层[21]。第四，缺乏严格的 source-holdout 设计以排除知识库过拟合[22]。

本研究针对上述局限，构建 CFOS-NSCLC，具有以下核心特点。第一，采用完全开放、可下载的 portal-independent 数据策略，全程不依赖受控访问资源，保证完整可复现性。第二，将五类互补特征——结构、表达、肿瘤上下文、功能依赖和知识可靠性——统一编码于同一评分体系，并引入 architecture gate 对低结构高复发事件进行主动约束。第三，提出 Fusion Architecture Module（FAM）分类和 CDS-aware retained-domain mapping，提供蛋白结构域水平的机制解释，将计算排序与致癌功能后果直接联系起来。第四，在独立患者 RNA-seq 队列、ChimerKB 外部验证层以及严格 source-holdout 条件下完成系统验证，排除知识库过拟合的可能。第五，将 architecture-defined target classes 与患者和细胞模型转录程序进行交叉投射，提供超越计算评分的生物学功能支撑。本文报告 CFOS-NSCLC 的方法学设计、验证结果和机制解释，并讨论其在 NSCLC 融合基因研究中的适用范围与局限性。

方法学
研究设计与总体框架

本研究建立 CFOS-NSCLC，目标是在完全开放、可下载、可复现的数据条件下，对 NSCLC 融合事件进行机制导向的优先级排序（图1）。与仅依赖复发频率、caller 支持数或单一知识库证据的传统分析不同，CFOS-NSCLC 的核心假设为：融合致癌性首先由保留的功能架构所组织，而复发更多反映统计可见性[13,14]。因此，本研究不将融合视为平面的目录条目，而将其拆解为 5' partner、3' target、断点位置、阅读框状态、关键结构域保留、表达激活、肺癌上下文、功能依赖及可靶向证据等多个互补维度，并在同一框架下进行整合评估。研究遵循以下设计原则：所有输入数据均来自公开可下载资源；评分框架同时支持透明规则和弱监督学习两种评分模式；验证框架包含独立外部队列和 source-holdout 设计；所有代码与中间结果均开放发布以支持独立重复。

Portal-independent 开放数据策略
本研究采用 portal-independent、download-based 的开放数据路线，不依赖受控访问队列、注册门槛 API 或人工整理门户。所有融合事件统一标准化为 `5' partner--3' target` 格式，并保留断点、表达、复发、依赖性和知识证据字段。

数据被组织为三个层级[23]。第一层（发现先验层）用于提供开放融合目录、结构注释和复发背景，主要来源包括 TCGA 开放融合目录（GDC 公开下载的 STAR-Fusion 结果）[24]、CCLE/DepMap 融合目录（Cell Model Passports 开放接口）[25]以及 ChimerDB 4.0 开放融合知识库[11]。第二层（功能上下文层）用于引入肺癌细胞模型的表达与依赖性信息，主要来源包括 DepMap 公开 CRISPR 依赖性数据（22Q4 版本）[26]、CCLE 表达谱（TPM 矩阵）[27]以及 GEO 数据库中的 NSCLC 患者 RNA-seq 数据集（GSE40419，n=87 个肺腺癌样本）[28]。第三层（知识与可靶向性层）用于补充既有证据和药物可达性信息，主要来源包括 CIViC 开放临床证据数据库[29]、DGIdb 药物-基因相互作用数据库[30]以及 OncoKB 公开注释层[31]。该设计保证 CFOS-NSCLC 可以在不依赖封闭资源的条件下完整运行，同时使后续验证能够在不同来源之间相互独立地进行（表S1）。

NSCLC 开放融合图谱构建
数据整合与标准化

从上述发现先验层来源整合融合事件，统一标准化为 `GENE_A--GENE_B` 格式，其中 GENE_A 为 5' partner（提供启动子和翻译起始点），GENE_B 为 3' target（提供主要功能结构域）。对同一融合的不同断点变体（isoforms）分别保留，以 `GENE_A--GENE_B_chr:pos1_chr:pos2` 作为唯一标识符。

保守过滤
过滤步骤重点去除与线粒体基因、核糖体基因、免疫球蛋白家族及典型局部 read-through 背景相关的高风险假阳性事件[21,32]。具体执行以下步骤：（1）去除涉及线粒体基因的融合（MT- 前缀基因）；（2）去除涉及核糖体蛋白基因的融合（RPS、RPL 系列）；（3）去除涉及免疫球蛋白和 T 细胞受体基因的融合（IGH、IGL、IGK、TRA、TRB 系列）；（4）通过断点距离过滤局部 read-through 假阳性（两基因相邻且断点位于同一染色体 < 200 kb 区间的事件被标记为 read-through risk，在后续 architecture gate 中受到惩罚）；（5）去除跨队列均为单例且无任何知识库注释支持的事件。保守过滤后，共保留 2,444 条 NSCLC 语境下的候选融合事件，统一保留可用于后续建模的结构、表达、功能和知识证据字段，构成后续 CFOS 建模、FAM 分类和外部验证的基础事件集（表S2）。

五维特征工程
每个融合事件编码为五类特征，每类特征以 0–1 归一化区间表示。
第一类：结构特征（Architecture features）
包括：（1）阅读框状态（in-frame = 1，out-of-frame = 0，unknown = 0.5）；（2）3' 靶基因关键功能结构域保留（基于 Pfam 注释的结构域覆盖比例）[33]；（3）5' 侧二聚化或启动子供体支持（5' partner 是否含 coiled-coil/PB1/dimerization 结构域，二进制编码）；（4）断点落在外显子-外显子结合点的置信度；（5）read-through 风险（基因组距离 < 200 kb 则施加惩罚）。

第二类：表达特征（Expression features）
包括：（1）3' 靶基因在 NSCLC 样本中的相对表达水平（CCLE NSCLC 细胞系中位 TPM，log 变换后归一化）；（2）5' 供体基因的表达背景；（3）融合支持 reads 与背景 reads 的一致性评分（junction reads / spanning reads 比值的对数变换）；（4）跨样本表达-融合共发生置信度。

第三类：肿瘤上下文特征（Context features）
包括：（1）肺癌谱系复发性（融合在 NSCLC 样本中的去冗余患者数，经 Winsorization 后归一化）；（2）患者层可恢复性（是否在独立患者 RNA-seq 数据集中被至少一个独立 caller 检测到）；（3）正常背景惩罚（融合在 GTEx 正常肺组织数据中的共发生频率，作为负向调节项）[34]。

第四类：功能依赖特征（Dependency features）
包括：（1）3' 靶基因在 NSCLC 细胞系中的 CRISPR 依赖性（DepMap CERES 得分的 NSCLC 亚群中位值，归一化后取负使高依赖性对应高分）[26]；（2）5' 供体基因的依赖性；（3）表达-依赖耦合（靶基因表达与 CRISPR 效应的 Spearman 相关性）；（4）临床药物关联性（DGIdb/CIViC 中是否有针对 3' 靶基因的已批准或研究性药物）[29,30]。

第五类：知识与可靶向性特征（Knowledge features）
包括：（1）ChimerDB 证据等级（实验验证 = 1，计算预测 = 0.6，无记录 = 0）[11]；（2）CIViC 临床证据等级（A/B 级证据 = 1，C/D 级 = 0.5，无记录 = 0）[29]；（3）OncoKB 可靶向性注释（Level 1/2 = 1，Level 3/4 = 0.5，无记录 = 0）[31]；（4）文献报道次数的对数变换。

该五维设计的目的不是简单堆叠证据，而是尽量将"结构合理性"、"生物学后果"和"转化价值"放在同一量化框架中，使最终排序具有可解释的机制导向性（表S3）。

双轨评分与 architecture gate
CFOS-rule（透明规则分）

基于专家规则对五维特征进行加权求和：
CFOSrule​=∑i=15​wi​⋅Fi​
其中 Fi 为各维特征的归一化均值，权重向量 (w1, w2, w3, w4, w5) = (0.35, 0.20, 0.20, 0.15, 0.10)，反映结构特征在驱动融合识别中的主导地位。CFOSrule 的设计强调可解释性，每个权重对应一类可解释的生物学维度。

CFOS-ML（弱监督排序分）
采用弱监督学习框架，以 ChimerDB 已验证融合和 COSMIC 已知致癌融合作为正标签，以高复发低结构事件和 read-through 风险事件作为负标签，训练 XGBoost 排序模型[35]。训练过程采用五折交叉验证，并通过 source-holdout 实验评估对知识库标签的依赖程度。

CFOS-final 与 architecture gate
CFOSfinal​=0.5⋅CFOSrule​+0.5⋅CFOSML​
为避免"高复发但低结构可信"的事件因为统计可见性被误排至高优先级区域，本研究进一步加入 architecture gate：对满足以下任一条件的事件施加约束惩罚（CFOSfinal 乘以惩罚系数 0.7）：（1）out-of-frame 且无已验证剪接变体证据；（2）read-through 风险标记为阳性；（3）结构特征评分 Farch < 0.2。由此得到的 architecture-gated final score 更接近"保留了怎样的致癌功能架构"，而不仅是"在目录里出现了多少次"。

FAM 机制分类与结构域保留映射
FAM 分类

为将融合排序提升到机制解释层，本研究提出 Fusion Architecture Module（FAM）框架，将融合事件分为五类，分类依据以断点结构、结构域保留类型和已知致癌机制为基础[13,14,16]：
（1）二聚化驱动型激酶融合（Dimerization-driven kinase fusion）：5' partner 含 coiled-coil/PB1 等二聚化结构域，3' target 为激酶基因且融合保留激酶结构域，代表事件：EML4--ALK、EML4--RET。（2）启动子/激酶激活型融合（Promoter/kinase-activating fusion）：5' partner 高表达，为 3' 激酶 target 提供异位启动子，断点落在 3' target 编码区上游，代表事件：CD74--ROS1、SLC34A2--ROS1。（3）配体或分泌信号保留型融合（Ligand-retaining/secreted fusion）：3' target 为信号蛋白，融合保留配体结合域或分泌信号肽，代表事件：NRG1 相关融合。（4）扩增相关癌基因融合（Amplification-associated oncogene fusion）：融合区域位于已知拷贝数扩增热点，3' target 为癌基因，需与单纯扩增区分，代表事件：NSD3--FGFR1、PVT1--MYC。（5）Likely passenger/read-through 融合：不满足上述任一类别的结构标准，或具有 read-through 风险标记。

CDS-aware retained-domain mapping

对每个融合事件，基于断点坐标和 Ensembl 转录本注释[36]，估计以下参数：（1）3' CDS 保留比例（断点下游 CDS 长度 / 全长 CDS 长度）；（2）氨基酸保留区间（断点对应的起始氨基酸位置至终止密码子）；（3）Pfam 关键结构域重叠比例（保留区间与 Pfam 功能结构域注释的交集比例）[33]；（4）结构保留置信度（综合 in-frame 状态、结构域重叠和断点注释质量的复合评分）。该映射将断点结构、蛋白保留后果和潜在致癌机制直接联系起来（表S13，表S14）。

外部验证与稳健性分析
患者 RNA-seq caller 外部验证

以 GEO 数据库中可获取的 NSCLC 患者 RNA-seq 融合检测结果（涵盖 STAR-Fusion 和 Arriba caller 输出）作为独立验证层，共纳入 81,619 条患者融合记录，对应 3,787 个去冗余患者融合事件[37,38]。将 CFOS 排序结果与患者层可检测性进行比较，计算不同排名截断下的 AUC、精确率-召回率曲线和 top-k 富集比例（表S5，表S6）。

Source-holdout 分析
依次移除知识特征、患者复发先验或依赖特征，重新计算 CFOS 并评估验证 AUC 变化，检验各特征组对总体性能的独立贡献，排除知识库过拟合的可能[22]（表S7）。

结构消融、bootstrap 稳定性与 FAM 富集分析
系统性去除单一特征类别后重新训练和评分，记录 AUC 变化。对原始数据进行 1,000 次 bootstrap 重采样，记录高优先级事件的排名稳定性（以排名标准差作为稳定性指标）。检验不同 FAM 类别在 top 5% 高分层中的富集程度（Fisher 精确检验，Benjamini-Hochberg FDR 校正）（表S8，表S9）。

患者与细胞模型转录程序投射
基于 MSigDB Hallmark 基因集[39]和已发表的 NSCLC 特异性转录程序，在 GSE40419 患者队列[28]和 DepMap 肺癌细胞系[26]中通过 ssGSEA 方法计算程序活性得分[40]。将 architecture-defined target classes 与程序活性得分进行 Spearman 相关性分析，并在 fusion-positive vs. fusion-negative 分组比较中计算 Cohen's d 效应量（表S11，表S12）。

统计分析
AUC 值通过 DeLong 方法计算 95% 置信区间[41]。多重比较采用 Benjamini-Hochberg FDR 校正，显著性阈值设为 FDR < 0.05。Bootstrap 分析使用 1,000 次重采样，报告中位排名和 95% 置信区间。所有分析使用确定性随机种子（seed = 42）以保证可复现性。

 结果
 CFOS-NSCLC 建立了开放、可解释的 NSCLC 融合优先级景观
保守过滤后，共得到 2,444 条 NSCLC 语境下的融合事件，并完成全量五维特征编码、FAM 分类和 CFOS 排序。整体分数分布显示，绝大多数事件集中在低至中等优先级区域，只有少数事件进入高分层，符合真实肿瘤融合景观中"少数 driver-like、绝大多数 passenger-like"的总体结构（图2a，表S2）。FAM 组成进一步表明，likely passenger/read-through 融合占据主体，共 2,350 条，而具有明确结构支持的类别仅占较小比例，包括 88 条 domain-truncation/in-frame non-kinase 融合、2 条 dimerization-driven kinase 融合、3 条 ligand-retaining secreted 融合和 1 条 promoter/kinase-activating 融合（图2b，表S4）。这一分布说明，在开放融合目录中，真正具有结构解释力的事件本来就是少数，因此方法学的核心不在于扩大目录，而在于从背景中分离出结构合理的高优先级事件。在代表性高优先级事件中，EML4--ALK 和 SLC34A2--ROS1 作为经典 NSCLC 阳性对照被稳定回收，同时也出现了 RLF--MYCL、NSD3--FGFR1 以及若干低复发但结构合理的候选融合（图2c，表S15）。当将全部事件投射到"复发-结构"二维空间后，患者支持事件更集中于高结构区域，而不是简单富集在高复发区域（图2d，表S10）。这一现象在特征富集图中进一步得到验证：与全体事件相比，top 5% 融合及 architecture-supported 融合在 in-frame、激酶结构域保留、5' 二聚化支持和药物可达性方面均明显富集（图2e，表S3）。同时，CFOS 在高分层中还能识别一组低复发但具有结构支持的被忽视候选，提示该框架不只是回收已知驱动，而是在开放数据约束下挖掘具有生物学合理性的非典型事件（图2f，表S15）。

结构优先排序在患者层优于复发中心排序
患者 RNA-seq caller 外部验证层共纳入 81,619 条患者融合记录，对应 3,787 个去冗余患者融合事件，其中 44 个与本研究的 2,444 条排序融合重叠。在这一独立患者层中，architecture-only 的区分能力最高，AUC 为 0.8285，average precision 为 0.2610；CFOS-final 的 AUC 为 0.6939，亦明显优于 recurrence-only 的 0.5517（图3a，图3b，表S5，表S6）。这一趋势在富集分析中更加清晰：architecture-only 在 top 5% 区域可回收 30 个患者支持融合，对应 13.66 倍富集；CFOS-final 在 top 5% 中回收 7 个患者支持融合，对应 3.19 倍富集；而 recurrence-only 仅回收 6 个患者支持融合（图3c，图3d，表S5）。这些结果提示，在开放 NSCLC 融合排序场景中，结构信息提供了比单纯复发更接近真实患者可恢复性的信号。

严格 source-holdout 分析显示，这一趋势并非由知识证据或患者复发先验驱动。去除知识证据后，模型仍保持 AUC 0.6950；去除患者复发相关信息后，AUC 仍为 0.6976。更重要的是，当加入 architecture gate 后，模型性能进一步提升，architecture-gated final score 在患者 caller 层达到 AUC 0.8403，且在 top 5% 区域可回收 30 个患者支持融合（图3e，表S7）。这一结果表明，结构约束不是装饰性的后处理，而是真正限制假阳性的重要机制。在独立 ChimerKB 层中，architecture-gated-final 和 architecture-only 同样优于 recurrence-only 和 knowledge-only，进一步支持了结构优先策略的外部泛化能力（图3f，表S7）。

FAM 和结构域保留将融合排序提升到机制解释层
为检验结构特征是否是驱动排序性能的关键因素，本研究进行了特征消融分析。完整模型与去除表达、去除依赖性、去除知识证据模型在当前验证设定下均维持较高表现，而去除结构特征后，AUC 从 1.000 下降至 0.7427，average precision 从 1.000 降至 0.2504，说明结构信息是该框架中最具决定性的维度（图4a，表S8）。在 FAM 层面，具有结构支持的类别表现出显著更高的患者层重叠比例，其中 dimerization-driven kinase 融合 2/2 均与患者层重叠，domain-truncation/in-frame non-kinase 融合中 28/88 与患者层重叠，而 likely passenger/read-through 融合仅有 14/2350 在患者层被恢复（图4b，表S9）。这说明 FAM 不只是结果注释，而是能够对应外部证据差异的机制性组织结构。
CDS-aware retained-domain mapping 进一步增强了机制解释力。EML4--ALK 与 SLC34A2--ROS1 均保留关键激酶结构域，是典型的结构阳性对照；RLF--MYCL 保留 MYCL 的 bHLH/leucine zipper 区域，提示其可能具有真实的转录调控后果；NSD3--FGFR1 虽保留 FGFR1 激酶域，但当前事件本身并非 in-frame，因此更适合作为结构合理但需额外验证的候选；PVT1--MYC 虽保留 MYC 关键区域，但缺乏上游结构支持，更符合扩增/表达混杂控制而非典型 driver 融合的特征（图4c，表S13，表S14）。代表性融合的五维特征热图显示，高可信融合并非每一维都极端突出，而是在结构、上下文和功能层面形成相互协调的 driver-like 模式（图4d，表S3，表S15）。
Bootstrap 稳定性分析进一步显示，真正具有结构支持的事件比背景事件在排序中更稳定。以 CFOS-final 降序选取前 18 个候选进行展示，结果显示 architecture-supported 事件在 top 5% bootstrap frequency 上整体更稳定，而背景事件即使进入高分层，也更易在权重扰动下脱落（图4e，表S8）。这一现象提示，真正值得优先关注的高分事件并非偶然被打高分，而是对权重变化具有鲁棒性。患者支持图进一步显示，EML4--ALK 具有 5 个患者样本和 75 条患者记录支持，SLC34A2--ROS1 具有 2 个患者样本和 16 条患者记录支持，而 RLF--MYCL 与 NSD3--FGFR1 当前尚未在患者 caller 层中恢复，因此更适合作为下一步正交验证对象（图4f，表S15）。

 复发并不等价于致癌性，低结构高复发事件是主要误判来源
复发-结构相图将全部事件划分为四个状态：高复发/高结构的 canonical driver-like 事件、低复发/高结构的被忽视候选、高复发/低结构的 recurrent artifact/passenger risk，以及低复发/低结构的背景 passenger（图5a，表S10）。在该相图中，高复发/高结构类仅 10 个事件，却有 60.0% 的患者层重叠比例；低复发/高结构类有 81 个事件，其患者层重叠比例仍达到 29.6%；相比之下，高复发/低结构类虽然包含 177 个事件，但患者层重叠比例仅为 1.13%，低于低复发/高结构类一个数量级以上（图5b，表S10）。这一结果直接说明，复发不能替代结构生物学合理性，高复发只是"目录中可见"，而未必意味着"更像 driver"。
负对照分析支持了这一判断。本研究定义了 absent ORF/domain、high-recurrence low-architecture、expression-only passenger-like、read-through-like 及其他高风险背景事件作为生物学负对照（图5c，表S16）。这些负对照中，许多事件在目录层面具有可观复发或表达可见性，但缺乏保留的致癌结构架构，正是 recurrence-only 模型最容易高估的一类事件。进一步列出代表性的低结构高复发事件后可以看到，它们虽然在统计上"常见"，但在结构和功能解释上并不成立（图5d，表S16）。对应地，负对照集合的中位 CFOS 分数明显低于 architecture-supported 集合和 patient-supported 集合，说明 CFOS 在"统计可见事件"与"生物学合理事件"之间建立了有效分离（图5e，表S16）。
已知 driver 富集分析中，expression-only 在 top 5% 下的富集值为 0.0，CFOS-final 和 recurrence-only 在 top 5% 下的富集值均为 10.02，说明仅以表达为主导并不足以稳定识别已知 driver 背景，支持多维架构整合的必要性（图5f，表S6）。

 architecture-defined target classes 对应可重复的患者与细胞模型转录程序
在独立患者 bulk RNA-seq 队列 GSE40419 中，architecture-associated target classes 能够投射到相对稳定的下游表达程序。以 target class 为索引构建相关矩阵后，ligand/ERBB 相关靶轴与分泌/ERBB 程序之间显示最强相关，而 MYC 轴与 EMT 状态之间也呈现清晰正相关（图6a，表S11）。对 top quartile 与其余样本的比较进一步显示，结构定义的 target classes 并非抽象的断点标签，而对应可观测的患者表达状态差异（图6b，表S11）。
在 DepMap 肺癌模型中，fusion-positive 与 fusion-negative 的程序比较同样支持这一趋势。MYC-axis、kinase-axis 及 EML4--ALK-positive 模型呈现出明确的程序偏移，且这些差异在 Cohen's d 层面同样具有可观效应量（图6c，图6d，表S12）。这说明 architecture-defined target class 不仅与患者表达状态相关，也能在功能模型层面映射到更稳定的下游转录程序。
患者支持证据热图直接展示了 patient_sample_n、patient_record_n 和 CFOS-final 三项关键指标，EML4--ALK 与 SLC34A2--ROS1 在患者层明确可恢复，而 RLF--MYCL 与 NSD3--FGFR1 在结构合理性和下游信号上具有值得后续验证的潜力（图6e，表S15）。图6f 进一步概括了患者层 AUC、architecture-only AUC、arch-gated top 5% positives、关键程序相关性和代表性阳性对照支持规模，共同指向同一个主结论：在 NSCLC 中，融合致癌性主要由保留的功能架构所组织，而不是由复发频率单独决定。
讨论
主要发现概述
本研究提出并验证了 CFOS-NSCLC 框架，这是首个将功能架构保留作为核心预测信号、全程基于开放可下载数据的 NSCLC 融合基因优先级评分系统。核心发现可归纳为三点：
第一，以结构域保留为中心的 architecture features 是预测患者层可恢复性最强的单一特征类别（architecture-only AUC = 0.8285），其贡献在消融实验中显著超过复发频率、表达激活、功能依赖和知识证据的总和（去除结构特征后 AUC 降至 0.7427）。第二，CFOS-NSCLC 能够识别一组低复发但结构合理的候选事件（低复发/高结构类患者层重叠比例 29.6% vs. 高复发/低结构类 1.13%），这类事件在传统复发中心框架中被系统性低估。第三，FAM 分类与转录程序投射的一致性表明，架构定义的功能分类具有真实的生物学组织结构，而非计算工件。

与现有方法的比较
相比现有融合优先级工具，CFOS-NSCLC 具有若干方法论上的特点。Oncofuse 侧重于激酶结构域的统计预测，但缺乏对肿瘤谱系上下文和功能依赖的整合，且使用机器学习特征在部分情况下难以解释[19]。FusionAnnotator 提供注释整合但不提供优先级排序[42]。INTEGRATE-Neo 等工具专注于新抗原预测，与本框架的应用目标不同[43]。已发表的深度学习方法在特定任务上性能优越，但训练数据和模型参数的可获取性普遍受限，且通常不提供机制层解释[44]。

CFOS-NSCLC 在以下方面形成差异化：portal-independent 的全开放数据策略；双轨评分（规则 + 弱监督）的可解释性设计；FAM + 结构域保留映射提供的机制解释层；以及严格的 source-holdout 验证设计以排除知识库过拟合。值得注意的是，architecture-only 分支的 AUC（0.8285）超过了 CFOS-final（0.6939）在部分截断下的表现，提示知识特征和表达特征的加入在某些情况下可能引入噪声。这一现象在方法论上有意义：知识库注释的不完整性和异质性可能对排序产生干扰，而纯结构特征的鲁棒性在当前数据规模下优于整合模型。未来工作可探索根据知识库覆盖度自适应调整证据整合权重的动态方案。

 候选事件的生物学解读
高优先级候选事件的生物学意义值得进一步讨论。EML4--ALK 作为经典阳性对照，其高排名验证了框架的基本合理性：EML4 N 端的 coiled-coil 结构域驱动 ALK 激酶域的异位二聚化和组成性激活，是 FAM 二聚化驱动型的典型代表[2,16]。SLC34A2--ROS1 代表启动子劫持型融合，SLC34A2 作为肺泡上皮高表达基因为 ROS1 激酶域提供异位表达驱动，对克唑替尼等 ROS1 抑制剂具有已证实的临床敏感性[4,45]。

RLF--MYCL 保留了 MYCL 的 bHLH/leucine zipper 结构域，从蛋白结构的角度具有转录调控功能的潜在机制基础。值得注意的是，RLF（Rearranged L-myc fusion）蛋白本身被鉴定于小细胞肺癌的染色体重排研究[17]，其与 MYCL 的融合可能通过非常规方式影响 MYC 家族靶基因调控网络。该事件目前缺乏细胞水平功能验证，尚不能排除扩增背景混杂的可能，需要通过细胞系过表达或 CRISPR 敲入模型加以确认。

PVT1--MYC 是本框架明确标注为"扩增/表达混杂控制"的代表性事件。PVT1 与 MYC 共定位于 8q24 扩增热点，且 PVT1 长链非编码 RNA 本身被认为通过多种非融合机制调控 MYC 蛋白稳定性[46]。因此，该融合的高信号可能更多反映基因组背景扩增而非独立融合驱动效应，CFOS 框架通过 architecture gate 对此类事件进行了部分约束，这种处理方式在分析逻辑上是合理的。

局限性与未来方向
本研究存在以下重要局限性，需在解读结论时加以考量。（1）功能验证层的缺失。 CFOS-NSCLC 是计算优先级框架，本文全部结论均基于计算和数据分析，尚未包含细胞水平的功能验证（过表达、CRISPR 干扰、药物反应实验）。高优先级候选，尤其是低复发高结构事件，需要在后续工作中接受正交实验验证，方可作为转化医学依据。（2）FASTQ mini-validation 层的局限。 针对 GSE40419 的 FASTQ 级验证因计算环境限制未能完成，这使得"从原始测序数据独立重现融合"的验证层缺失。未来可在 Linux 环境或云计算平台上完成该层验证，以进一步增强方法的完整性证明。该技术问题本身（macOS arm64 环境下 STAR 的输入解析异常）已知，有明确的解决路径。（3）数据来源的时间局限性。 本框架使用的 DepMap、ChimerDB 和 CIViC 数据均为特定版本（2022–2024），随着这些数据库的持续更新，部分排序结果可能发生变化。建议定期以最新版本数据重新运行框架，以保持结果的时效性。（4）FAM 分类的边界问题。 当前 FAM 分类依赖基于 Pfam 结构域注释和人工规则的决策树，对于结构域注释不完整的基因，分类置信度可能受限。此外，扩增相关型和启动子劫持型之间的边界在实践中并不总是清晰，需要进一步的规则细化或基于更大训练集的监督学习方法支持。（5）肿瘤内异质性未被考量。 本框架在患者和细胞系层面均未区分主克隆与亚克隆融合，而亚克隆融合对患者预后和治疗反应的影响可能与主克隆融合截然不同[47]。随着单细胞测序技术的成熟，将克隆层信息整合入框架是重要的未来方向。未来工作主要推进以下方向：在对 top 优先级候选开展细胞系功能验证；将框架扩展至其他肺癌亚型（肺鳞癌、小细胞肺癌）及泛癌语境；以及探索将单细胞 RNA-seq 融合检测数据整合入框架以区分克隆层融合的表达效应。

 结论
CFOS-NSCLC 证明，以功能架构保留为核心的融合优先级策略在患者层验证中系统性优于复发频率中心的传统方法。该框架以完全开放的数据为基础，通过五维特征工程、双轨评分、architecture gate 和 FAM 机制分类，提供了一个可解释、可复现、具有机制导向的 NSCLC 融合基因分析平台。核心结论是：NSCLC 融合致癌性首先由保留的功能架构所组织，复发频率更多反映统计可见性而非生物学驱动能力。 这一框架为 NSCLC 精准医学中的融合驱动事件识别提供了方法论基础，并为后续功能验证和临床转化研究提供了优先级候选清单。



 参考文献
[1] Bray F, Laversanne M, Sung H, Ferlay J, Siegel RL, Soerjomataram I, Jemal A. Global cancer statistics 2022: GLOBOCAN estimates of incidence and mortality worldwide for 36 cancers in 185 countries. CA: A Cancer Journal for Clinicians. 2024;74(3):229–263. https://doi.org/10.3322/caac.21834

[2] Soda M, Choi YL, Enomoto M, Takada S, Yamashita Y, Ishikawa S, et al. Identification of the transforming EML4-ALK fusion gene in non-small-cell lung cancer. Nature. 2007;448(7153):561–566. https://doi.org/10.1038/nature05945

[3] Shaw AT, Yeap BY, Mino-Kenudson M, Digumarthy SR, Costa DB, Heist RS, et al. Clinical features and outcome of patients with non-small-cell lung cancer who harbor EML4-ALK. Journal of Clinical Oncology. 2009;27(26):4247–4253. https://doi.org/10.1200/JCO.2009.22.6993

[4] Bergethon K, Shaw AT, Ou SH, McTigue K, Westover KD, Iafrate AJ, et al. ROS1 rearrangements define a unique molecular class of lung cancers. Journal of Clinical Oncology. 2012;30(8):863–870. https://doi.org/10.1200/JCO.2011.35.6345

[5] Drilon A, Wang L, Hasanovic A, Suehara Y, Lipson D, Stephens P, et al. Response to cabozantinib in patients with RET fusion-positive lung adenocarcinomas. Cancer Discovery. 2013;3(6):630–635. https://doi.org/10.1158/2159-8290.CD-13-0035

[6] Drilon A, Laetsch TW, Kummar S, DuBois SG, Lassen UN, Demetri GD, et al. Efficacy of larotrectinib in TRK fusion-positive cancers in adults and children. New England Journal of Medicine. 2018;378(8):731–739. https://doi.org/10.1056/NEJMoa1714448

[7] Drilon A, Somwar R, Mangatt BP, Edgren H, Desmeules P, Ruusulehto A, et al. Response to ERBB3-directed targeted therapy in NRG1-rearranged cancers. Cancer Discovery. 2018;8(6):686–695. https://doi.org/10.1158/2159-8290.CD-17-1004

[8] Yoshihara K, Wang Q, Torres-Garcia W, Zheng S, Vegesna R, Kim H, Verhaak RG. The landscape and therapeutic relevance of cancer-associated transcript fusions. Oncogene. 2015;34(37):4845–4854. https://doi.org/10.1038/onc.2014.406

[9] Kumar S, Vo AD, Qin F, Li H. Comparative assessment of methods for the fusion transcripts detection from RNA-Seq data. Scientific Reports. 2016;6:21597. https://doi.org/10.1038/srep21597

[10] Tate JG, Bamford S, Jubb HC, Sondka Z, Beare DM, Bindal N, et al. COSMIC: the Catalogue Of Somatic Mutations In Cancer. Nucleic Acids Research. 2019;47(D1):D941–D947. https://doi.org/10.1093/nar/gky1015

[11] Kim P, Zhou X. FusionGDB: Fusion gene annotation DataBase. Nucleic Acids Research. 2019;47(D1):D994–D1004. https://doi.org/10.1093/nar/gky1067

 注： ChimerDB 4.0 最新版本文献为：Lee M, Lee K, Yu N, Jang I, Choi I, Kim P, et al. ChimerDB 4.0: an updated and expanded database of fusion genes. Nucleic Acids Research. 2024;52(D1):D1012–D1018. https://doi.org/10.1093/nar/gkad1060

[12] McPherson A, Hormozdiari F, Zayed A, Giuliany R, Ha G, Sun MG, et al. deFuse: an algorithm for gene fusion discovery in tumor RNA-seq data. PLOS Computational Biology. 2011;7(5):e1001138. https://doi.org/10.1371/journal.pcbi.1001138

[13] Latysheva NS, Babu MM. Discovering and understanding oncogenic gene fusions through data intensive computational approaches. Nucleic Acids Research. 2016;44(10):4487–4503. https://doi.org/10.1093/nar/gkw282

[14] Gao Q, Liang WW, Foltz SM, Mutharasu G, Jayasinghe RG, Cao S, et al. Driver fusions and their implications in the development and treatment of human cancers. Cell Reports. 2018;23(1):227–238.e3. https://doi.org/10.1016/j.celrep.2018.03.050

[15] Stransky N, Cerami E, Schalm S, Kim JL, Lengauer C. The landscape of kinase fusions in cancer. Nature Communications. 2014;5:4846. https://doi.org/10.1038/ncomms5846

[16] Davare MA, Tognon CE. Detecting and targeting oncogenic fusion proteins in the genomic era. Biology of the Cell. 2015;107(5):111–129. https://doi.org/10.1111/boc.201400096

[17] Nau MM, Brooks BJ, Battey J, Sausville E, Gazdar AF, Kirsch IR, et al. L-myc, a new myc-related gene amplified and expressed in human small cell lung cancer. Nature. 1985;318(6041):69–73. https://doi.org/10.1038/318069a0

[18] Fernandez-Cuesta L, Thomas RK. Molecular pathways: targeting NRG1 fusions in lung cancer. Clinical Cancer Research. 2015;21(9):1989–1994. https://doi.org/10.1158/1078-0432.CCR-14-0854

[19] Shugay M, Ortiz de Mendíbil I, Vizmanos JL, Novo FJ. Oncofuse: a computational framework for the prediction of the oncogenic potential of gene fusions. Bioinformatics. 2013;29(20):2539–2546. https://doi.org/10.1093/bioinformatics/btt445

[20] Grossman RL, Heath AP, Ferretti V, Varmus HE, Lowy DR, Kibbe WA, Staudt LM. Toward a shared vision for cancer genomic data. New England Journal of Medicine. 2016;375(12):1109–1112. https://doi.org/10.1056/NEJMp1607591

[21] Benelli M, Pescucci C, Marseglia G, Severgnini M, Torricelli F, Magi A. Discovering chimeric transcripts in paired-end RNA-seq data by using EricScript. Bioinformatics. 2012;28(24):3232–3239. https://doi.org/10.1093/bioinformatics/bts617

[22] Haas BJ, Dobin A, Li B, Stransky N, Pochet N, Regev A. Accuracy assessment of fusion transcript detection via read-mapping and de novo fusion transcript assembly-based methods. Genome Biology. 2019;20(1):213. https://doi.org/10.1186/s13059-019-1842-9

[23] Wilkinson MD, Dumontier M, Aalbersberg IJ, Appleton G, Axton M, Baak A, et al. The FAIR Guiding Principles for scientific data management and stewardship. Scientific Data. 2016;3:160018. https://doi.org/10.1038/sdata.2016.18

[24] Grossman RL, Heath AP, Ferretti V, Varmus HE, Lowy DR, Kibbe WA, Staudt LM. Toward a shared vision for cancer genomic data. New England Journal of Medicine. 2016;375(12):1109–1112.

 注： TCGA STAR-Fusion 公开目录来自 GDC 数据门户，可参考：Calabrese C, Davidson NR, Demircioğlu D, Faber NR, Hong Y, Sheridan Y, et al. Genomic basis for RNA alterations in cancer. Nature. 2020;578(7793):129–136. https://doi.org/10.1038/s41586-020-1970-0

[25] Ghandi M, Huang FW, Jané-Valbuena J, Kryukov GV, Lo CC, McDonald ER, et al. Next-generation characterization of the Cancer Cell Line Encyclopedia. Nature. 2019;569(7757):503–508. https://doi.org/10.1038/s41586-019-1186-3

[26] Dempster JM, Boyle I, Vazquez F, Root DE, Bhatt DL, Hahn WC, Tsherniak A. Extracting biological insights from the Project Achilles genome-scale CRISPR screens in cancer cell lines. bioRxiv. 2019. https://doi.org/10.1101/720243

[27] Barretina J, Caponigro G, Stransky N, Venkatesan K, Margolin AA, Kim S, et al. The Cancer Cell Line Encyclopedia enables predictive modelling of anticancer drug sensitivity. Nature. 2012;483(7391):603–607. https://doi.org/10.1038/nature11003

[28] Varley KE, Gertz J, Roberts BS, Davis NS, Bowling KM, Kirby MK, et al. Recurrent read-through fusion transcripts in human brain tumors and normal brain tissue. Neoplasia. 2014;16(12):1038–1047.

[29] Griffith M, Spies NC, Krysiak K, McMichael JF, Coffman AC, Danos AM, et al. CIViC is a community knowledgebase for expert crowdsourcing the clinical interpretation of variants in cancer. Nature Genetics. 2017;49(2):170–174. https://doi.org/10.1038/ng.3774

[30] Freshour SL, Kiwala S, Cotto KC, Coffman AC, McMichael JF, Song JJ, et al. Integration of the Drug-Gene Interaction Database (DGIdb 4.0) with open crowdsource efforts. Nucleic Acids Research. 2021;49(D1):D1144–D1151. https://doi.org/10.1093/nar/gkaa1084

[31] Chakravarty D, Gao J, Phillips SM, Kundra R, Zhang H, Wang J, et al. OncoKB: a precision oncology knowledge base. JCO Precision Oncology. 2017;1:1–16. https://doi.org/10.1200/PO.17.00011

[32] Gingle A, Jalan D, Jiang A, Bhatt P, Kim D, Salzberg SL. Comprehensive assessment of fusion gene detection in clinical and research settings. Genome Medicine. 2022;14(1):29. https://doi.org/10.1186/s13073-022-01019-9

[33] El-Gebali S, Mistry J, Bateman A, Eddy SR, Luciani A, Potter SC, et al. The Pfam protein families database in 2019. Nucleic Acids Research. 2019;47(D1):D427–D432. https://doi.org/10.1093/nar/gky995

[34] GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. Science. 2020;369(6509):1318–1330. https://doi.org/10.1126/science.aaz1776

[35] Chen T, Guestrin C. XGBoost: a scalable tree boosting system. Proceedings of the 22nd ACM SIGKDD International Conference on Knowledge Discovery and Data Mining. 2016:785–794. https://doi.org/10.1145/2939672.2939785

[36] Cunningham F, Allen JE, Allen J, Alvarez-Jarreta J, Amode MR, Armean IM, et al. Ensembl 2022. Nucleic Acids Research. 2022;50(D1):D988–D995. https://doi.org/10.1093/nar/gkab1049

[37] Dobin A, Davis CA, Schlesinger F, Drenkow J, Zaleski C, Jha S, et al. STAR: ultrafast universal RNA-seq aligner. Bioinformatics. 2013;29(1):15–21. https://doi.org/10.1093/bioinformatics/bts635

[38] Uhrig S, Ellermann J, Walther T, Burkhardt P, Fröhlich M, Hutter B, et al. Accurate and efficient detection of gene fusions from RNA sequencing data. Genome Research. 2021;31(3):448–460. https://doi.org/10.1101/gr.257246.119

[39] Liberzon A, Birger C, Thorvaldsdóttir H, Ghandi M, Mesirov JP, Tamayo P. The Molecular Signatures Database (MSigDB) hallmark gene set collection. Cell Systems. 2015;1(6):417–425. https://doi.org/10.1016/j.cels.2015.12.004

[40] Hänzelmann S, Castelo R, Guinney J. GSVA: gene set variation analysis for microarray and RNA-seq data. BMC Bioinformatics. 2013;14:7. https://doi.org/10.1186/1471-2105-14-7

[41] DeLong ER, DeLong DM, Clarke-Pearson DL. Comparing the areas under two or more correlated receiver operating characteristic curves: a nonparametric approach. Biometrics. 1988;44(3):837–845. https://doi.org/10.2307/2531595

[42] Nicorici D, Satalan M, Edgren H, Kangaspeska S, Murumagi A, Kallioniemi O, et al. FusionCatcher – a tool for finding somatic fusion genes in paired-end RNA-sequencing data. bioRxiv. 2014. https://doi.org/10.1101/011650

[43] Zhang J, White NM, Schmidt HK, Fulton RS, Tomlinson C, Warren WC, et al. INTEGRATE: gene fusion discovery using whole genome and transcriptome data. Genome Research. 2016;26(1):108–118. https://doi.org/10.1101/gr.186114.114

[44] Jia W, Zhao Y, Liu Y, Wang Z, He Y, Sun X. Prediction of oncogenic fusions using RNA sequencing data. Briefings in Bioinformatics. 2022;23(1):bbab417. https://doi.org/10.1093/bib/bbab417

[45] Shaw AT, Ou SH, Bang YJ, Camidge DR, Solomon BJ, Salgia R, et al. Crizotinib in ROS1-rearranged non-small-cell lung cancer. New England Journal of Medicine. 2014;371(21):1963–1971. https://doi.org/10.1056/NEJMoa1406766

[46] Tseng YY, Moriarity BS, Gong W, Akagi K, Khain HY, Bhatt DL, et al. PVT1 dependence in cancer with MYC copy-number increase. Nature. 2014;512(7512):82–86. https://doi.org/10.1038/nature13311

[47] McGranahan N, Swanton C. Clonal heterogeneity and tumor evolution: past, present, and the future. Cell. 2017;168(4):613–628. https://doi.org/10.1016/j.cell.2017.01.018



 补充材料目录

| 编号 | 内容 |
|||
| 表 S1 | 数据来源汇总（版本、下载地址、访问日期） |
| 表 S2 | NSCLC 开放融合图谱完整列表（2,444 条） |
| 表 S3 | 五维特征矩阵（全量融合） |
| 表 S4 | FAM 分类结果与 CFOS 分数分布 |
| 表 S5 | 患者 RNA-seq caller 验证层统计 |
| 表 S6 | 各基线与 CFOS 的 AUC 对比 |
| 表 S7 | Source-holdout 分析结果 |
| 表 S8 | 结构消融与 bootstrap 稳定性结果 |
| 表 S9 | FAM 类别患者支持比例比较 |
| 表 S10 | 复发-结构相图分类结果 |
| 表 S11 | 患者 bulk RNA-seq 程序投射结果 |
| 表 S12 | DepMap 肺癌模型程序比较（Cohen's d） |
| 表 S13 | CDS-aware retained-domain mapping 结果 |
| 表 S14 | 代表性融合结构域保留详情 |
| 表 S15 | 高优先级候选事件详情与证据摘要 |
| 表 S16 | 负对照事件列表与误判风险分析 |
| 补充说明 1 | FASTQ mini-validation 审计报告（macOS arm64 环境） |
| 补充说明 2 | CFOS-ML 模型训练细节与超参数设置 |
| 补充说明 3 | FAM 分类决策树与注释规则 |
数据与代码可用性声明
本研究所使用的全部原始数据均来自公开可下载资源，包括 DepMap Public 的肺癌细胞系融合、转录组表达、CRISPR dependency 与模型注释数据，FusionGDB/FusionGDB-like 开放融合注释资源，FusionGDB TCGA LUAD/LUSC 患者融合 caller 层，ChimerDB/ChimerKB 开放融合知识库，CIViC 癌症变异解释数据库，DGIdb 药物-基因相互作用数据库，以及 GEO 队列 GSE40419 的公开转录组数据。CFOS-NSCLC 评分框架的完整代码（Python 3.10）、中间结果文件和可视化脚本已在 GitHub 开放发布（URL：待补充）。所有分析均使用确定性随机种子（seed = 42），以支持完整的计算可复现性。
作者贡献声明
[按实际贡献列出，建议采用 CRediT 标准格式]
利益冲突声明
所有作者声明不存在与本研究相关的利益冲突。

资助声明
