CFOS-NSCLC：面向非小细胞肺癌精准分层的可解释融合候选分层工具

作者：[作者姓名]¹，[共同作者姓名]²

单位：¹[单位全称，城市，国家]；²[单位全称，城市，国家]

通讯作者：[姓名]，电子邮件：[email@institution.edu]

关键词： 非小细胞肺癌；精准医学；融合基因；功能架构；候选分层；可解释机器学习



摘要

背景： 融合基因是非小细胞肺癌（NSCLC）的重要致癌驱动因素，但现有优先级分析策略仍主要依赖复发频率，因而倾向于低估低复发但具有明确功能架构支持的潜在驱动事件。

方法：本研究构建 CFOS-NSCLC（Context-aware Fusion Oncogenicity Scoring for NSCLC），旨在作为面向 NSCLC precision oncology 的可解释融合候选分层工具。基于完全开放、可下载的公共数据资源，本研究将结构特征、表达激活、肿瘤上下文、功能依赖及知识证据五类信息统一编码于同一框架。经保守过滤后，对 2,444 条 NSCLC 融合事件进行系统分层，并在包含 81,619 条患者融合记录的独立开放患者层中，采用严格 gene-pair exact matching、multicase exact-pair support 和 target-context support 开展多层验证。

结果：以功能架构为核心的排序策略在患者层验证中明显优于单纯复发频率基线（architecture-only AUC = 0.8285，recurrence-only AUC = 0.5517）。在此基础上，引入 architecture gate 后，architecture-gated final score 进一步提升至 AUC 0.8612（95% CI 0.7934–0.9299），并在 top 5% 区域回收 30 个患者支持融合（13.66 倍富集）。相比之下，未门控的 CFOS-final 在外部患者层中的区分能力明显较弱，提示多维证据整合只有在结构约束下才能转化为更稳健的临床分层表现。在严格 source-holdout 条件下，去除知识证据或患者复发先验后，模型性能保持稳定（AUC 约 0.69）。Fusion Architecture Module（FAM）分类与 CDS-aware retained-domain mapping 提供了蛋白结构域层面的机制解释，且不同 FAM 类别的患者支持比例存在显著差异（dimerization-driven kinase 类 2/2，likely passenger 类 14/2350）。

结论：CFOS-NSCLC 表明，NSCLC 融合事件的临床可优先级主要由保留的功能架构所组织，而非由复发频率单独决定。作为一个面向 NSCLC precision oncology 的可解释候选分层工具，CFOS-NSCLC 可用于在开放数据条件下识别更值得进一步验证、报告和干预评估的融合候选。全部代码与中间结果已开放发布。



前言
非小细胞肺癌（Non-Small Cell Lung Cancer，NSCLC）是全球癌症相关死亡的首要原因，每年新发病例超过 220 万例，晚期患者五年生存率仍低于 25%[1]。基因融合作为染色体重排的产物，在 NSCLC 的分子发病机制和精准治疗中占据核心地位。EML4--ALK 融合的发现及其对应 ALK 抑制剂的显著疗效，开创了肺癌靶向治疗的新范式[2,3]。此后，ROS1、RET、NTRK1/2/3 和 NRG1 等基因融合相继被证实为可靶向的驱动事件，靶向药物的序贯开发进一步拓展了 NSCLC 精准医学的边界[4–7]。

然而，随着高通量 RNA 测序技术的普及和大规模癌症基因组计划的推进，融合事件目录急剧膨胀，如何从成千上万条候选事件中识别真正的致癌驱动融合成为核心挑战[8,9]。传统优先级策略主要依赖两类方法：基于统计显著性的复发频率排序，以及基于既有开放注释资源（如 COSMIC、FusionGDB）的过滤[10,11]。前者对稀有但结构合理的驱动融合存在系统性低估；后者受限于现有知识的覆盖完整性，难以发现新型驱动融合[12]。这两类方法都面临同一根本局限：它们将"统计可见性"等同于"致癌生物学合理性"，而忽视了融合蛋白的功能架构才是决定致癌效应的生物学本质[13]。

以功能结构域保留为核心的融合致癌性预测已成为方法学前沿[14,15]。驱动融合的致癌效应往往来源于特定蛋白功能模块的异常保留或激活：激酶结构域的去抑制化保留（如 EML4--ALK 的 EML4 coiled-coil 驱动 ALK 激酶域异位激活）[16]、转录因子 DNA 结合域的异位表达（如 RLF--MYCL）[17]，或配体结合域的构象暴露（如 NRG1 融合中 EGF-like 域的异常激活）[18]。这一洞察提示，分析"融合蛋白保留了何种功能架构"比统计"融合事件出现了多少次"更接近融合致癌性的生物学机制。

尽管已有部分工具尝试整合结构信息，现有框架在以下方面仍存在重要局限。首先，Oncofuse 等早期工具缺乏对肿瘤谱系上下文和功能依赖性证据的整合[19]。其次，多数工具依赖受控访问数据或封闭资源，可复现性受限[20]。第三，现有框架普遍缺乏对"高复发但低结构可信"事件的主动约束机制，导致 read-through 样式背景事件混入高优先级层[21]。第四，缺乏严格的 source-holdout 设计以排除知识库过拟合[22]。

本研究针对上述局限构建 CFOS-NSCLC，目标不是形成单纯的生信评分器，而是建立一个服务于 NSCLC precision oncology 的可解释融合候选分层工具。其核心特征包括：第一，采用完全开放、可下载的 portal-independent 数据策略，全程不依赖受控访问资源，以保证分析流程的可复现性。第二，将结构、表达、肿瘤上下文、功能依赖和知识证据五类互补特征统一编码于同一分层体系，并引入 architecture gate 对低结构高复发事件进行约束。第三，提出 Fusion Architecture Module（FAM）分类和 CDS-aware retained-domain mapping，在蛋白结构域层面提供机制解释，从而将候选分层结果与潜在致癌后果直接联系起来。第四，在独立患者层、独立知识验证层及严格 source-holdout 条件下开展系统验证，以降低知识库过拟合的可能。第五，将 architecture-defined target classes 与患者及细胞模型的转录程序进行交叉投射，以为后续分子报告、功能验证和潜在干预评估提供更贴近转化场景的证据。本文报告 CFOS-NSCLC 的方法学设计、验证结果及其机制解释，并讨论其在 NSCLC 融合候选分层中的适用范围与局限性。

方法学
研究设计与总体框架

本研究建立 CFOS-NSCLC，目标是在完全开放、可下载、可复现的数据条件下，构建一个面向 NSCLC precision oncology 的、机制导向的融合候选分层工具。整体技术路线见图1。与仅依赖复发频率、caller 支持数或单一知识库证据的传统分析不同，CFOS-NSCLC 的核心假设为：融合致癌性首先由保留的功能架构所组织，而复发更多反映统计可见性[13,14]。因此，本研究不将融合视为平面的目录条目，而将其拆解为 5' partner、3' target、断点位置、阅读框状态、关键结构域保留、表达激活、肺癌上下文、功能依赖及可靶向证据等多个互补维度，并在同一框架下进行整合评估。研究遵循以下设计原则：所有输入数据均来自公开可下载资源；评分框架同时支持透明规则和弱监督学习两种评分模式；验证框架包含独立外部队列和 source-holdout 设计；所有代码与中间结果均开放发布以支持独立重复。

Portal-independent 开放数据策略
本研究采用 portal-independent、download-based 的开放数据路线，不依赖受控访问队列、注册门槛 API 或人工整理门户。所有融合事件统一标准化为 `5' partner--3' target` 格式，并保留断点、表达、复发、依赖性和知识证据字段。

数据被组织为三个层级[23]。第一层（发现先验层）用于提供开放融合目录、结构注释和复发背景，主要来源包括 FusionGDB 衍生的 TCGA 开放融合目录[11,24]以及 CCLE/DepMap 融合目录（Cell Model Passports 开放接口）[25]。第二层（功能上下文层）用于引入肺癌细胞模型的表达与依赖性信息，主要来源包括 DepMap 公开 CRISPR 依赖性数据[26]、CCLE 表达谱（TPM 矩阵）[27]以及 GEO 数据库中的 LUAD bulk RNA-seq 队列 GSE40419[28]，其中 GSE40419 仅用于患者表达程序投射而不作为融合发现层。第三层（知识与可靶向性层）用于补充既有证据和药物可达性信息，主要来源包括开放融合知识资源、CIViC 开放临床证据数据库[29]和 DGIdb 药物-基因相互作用数据库[30]。此外，独立患者验证层采用 FusionGDB 收录的 TCGA LUAD/LUSC 开放患者融合记录，用于构建严格 gene-pair exact matching 的患者层验证集，其底层为标准 RNA-seq fusion caller 派生的开放患者融合目录[37,38]。该设计保证 CFOS-NSCLC 可以在不依赖封闭资源的条件下完整运行，同时使后续验证能够在不同来源之间相互独立地进行（表S1）。

NSCLC 开放融合图谱构建
数据整合与标准化

从上述发现先验层来源整合融合事件，统一标准化为 `GENE_A--GENE_B` 格式，其中 GENE_A 为 5' partner（提供启动子和翻译起始点），GENE_B 为 3' target（提供主要功能结构域）。对同一融合的不同断点变体（isoforms）分别保留，以 `GENE_A--GENE_B_chr:pos1_chr:pos2` 作为唯一标识符。

保守过滤
过滤步骤重点去除与线粒体基因、核糖体基因、免疫球蛋白家族及典型局部 read-through 背景相关的高风险假阳性事件[21,32]。具体执行以下步骤：（1）去除涉及线粒体基因的融合（MT- 前缀基因）；（2）去除涉及核糖体蛋白基因的融合（RPS、RPL 系列）；（3）去除涉及免疫球蛋白和 T 细胞受体基因的融合（IGH、IGL、IGK、TRA、TRB 系列）；（4）通过断点距离过滤局部 read-through 假阳性（两基因相邻且断点位于同一染色体 < 200 kb 区间的事件被标记为 read-through risk，在后续 architecture gate 中受到惩罚）；（5）去除跨队列均为单例且无任何知识库注释支持的事件。保守过滤后，共保留 2,444 条 NSCLC 语境下的候选融合事件，统一保留可用于后续建模的结构、表达、功能和知识证据字段，构成后续 CFOS 建模、FAM 分类和外部验证的基础事件集。

五维特征工程
每个融合事件编码为五类特征。二元结构或知识项保留 0/1 编码，连续变量经对数变换、背景校正或直接沿用公开功能分数后进入统一加权框架，因此最终特征表现为量纲可比的连续得分，但不强制限定在 0–1 区间。
第一类：结构特征（Architecture features）
包括阅读框状态、3' 激酶结构域保留以及 5' 二聚化支持，并分别以 0.35、0.40 和 0.25 的权重加和形成结构得分。

第二类：表达特征（Expression features）
以 3' 靶基因在肺癌模型中的表达量为核心，采用 `log1p(expr_gene3_tpm)` 形成表达激活得分。

第三类：肿瘤上下文特征（Context features）
以肺癌语境下的肿瘤复发性减去正常背景频率的对数项形成，即 `log1p(tumor_recurrence) - log1p(normal_bg_freq + eps)`，用于刻画肿瘤特异性。

第四类：功能依赖特征（Dependency features）
直接采用公开 DepMap 肺癌模型中 3' 靶基因的依赖性得分，以反映候选融合与目标基因依赖之间的功能关联。

第五类：知识与可靶向性特征（Knowledge features）
以 CIViC 证据计数的对数变换与 DGIdb 可成药性标记加和形成知识得分，用于概括开放知识库支持强度和潜在转化可达性。

该五维设计的目的不是简单堆叠证据，而是尽量将“结构合理性”“生物学后果”和“转化价值”置于同一量化框架中，使最终输出能够服务于候选分层，而不仅是形成一个抽象分数。

双轨评分与 architecture gate
CFOS-rule（透明规则分）

基于专家规则对五维特征进行加权求和：
CFOSrule​=∑i=15​wi​⋅Fi​
其中 Fi 为五类特征组得分，权重向量 (w1, w2, w3, w4, w5) = (0.28, 0.18, 0.20, 0.20, 0.14)。CFOS-rule 的设计强调可解释性，并优先赋予结构与肿瘤特异性维度更高权重。

CFOS-ML（弱监督排序分）
采用弱监督正-未标记（positive-unlabeled approximation）框架，以具有 CIViC 证据或在开放目录中复发次数≥2 的事件作为正标签，其余事件视为未标记背景，训练随机森林排序模型[35]。模型输入为五类聚合特征及规则分摘要项，训练过程采用五折交叉验证，并通过 source-holdout 实验评估对知识先验的依赖程度。

CFOS-final 与 architecture gate
CFOSfinal​=0.4⋅CFOSrule​+0.6⋅CFOSML​
未门控的 CFOS-final 作为多维整合分数保留，用于评估结构外证据在不施加先验约束时的整体排序效果。为避免高复发但结构不成立的事件因统计可见性进入高优先级区域，本研究进一步构建 architecture-gated final score：对具有非零结构支持的事件按比例上调最终分数，同时对结构得分为零且 FAM 被归为 passenger/read-through 的事件施加额外惩罚。基于当前外部验证结果，architecture-gated final score 被视为面向临床前候选分层的主要输出，而未门控 CFOS-final 主要作为对照层，用于展示结构约束的必要性。

FAM 机制分类与结构域保留映射
FAM 分类

为将融合排序提升到机制解释层，本研究提出 Fusion Architecture Module（FAM）框架，将融合事件分为五类，分类依据以断点结构、结构域保留类型和已知致癌机制为基础[13,14,16]：
（1）二聚化驱动型激酶融合（Dimerization-driven kinase fusion）：5' partner 含 coiled-coil/PB1 等二聚化结构域，3' target 为激酶基因且融合保留激酶结构域，代表事件：EML4--ALK、EML4--RET。其推定致癌后果是通过 5' donor 提供的寡聚化界面促进 3' 激酶域常时性二聚化和磷酸化激活，从而形成配体非依赖性的持续信号输出。（2）启动子/激酶激活型融合（Promoter/kinase-activating fusion）：5' partner 高表达，为 3' 激酶 target 提供异位启动子，断点落在 3' target 编码区上游，代表事件：CD74--ROS1、SLC34A2--ROS1。该类融合的主要后果并非新的二聚化界面，而是肺谱系高活性启动子驱动的异常表达上调，进而放大保留激酶域的信号通量。（3）配体或分泌信号保留型融合（Ligand-retaining/secreted fusion）：3' target 为信号蛋白，融合保留配体结合域或分泌信号肽，代表事件：NRG1 相关融合。其潜在机制是保留可分泌或膜旁作用的功能模块，诱导旁分泌/自分泌信号回路和 ERBB 轴激活。（4）扩增相关癌基因融合（Amplification-associated oncogene fusion）：融合区域位于已知拷贝数扩增热点，3' target 为癌基因，需与单纯扩增区分，代表事件：NSD3--FGFR1、PVT1--MYC。该类事件的关键问题不是“是否保留结构域”，而是如何区分融合本身的功能贡献与同位点拷贝数扩增、转录增强之间的混杂。（5）Likely passenger/read-through 融合：不满足上述任一类别的结构标准，或具有 read-through 风险标记。这一类别主要对应局部转录串读、背景高表达或注释伪影，其共同特征是缺乏能够合理解释持续致癌信号输出的完整功能架构。

CDS-aware retained-domain mapping

对每个融合事件，基于断点坐标和 Ensembl 转录本注释[36]，估计以下参数：（1）3' CDS 保留比例（断点下游 CDS 长度 / 全长 CDS 长度）；（2）氨基酸保留区间（断点对应的起始氨基酸位置至终止密码子）；（3）Pfam 关键结构域重叠比例（保留区间与 Pfam 功能结构域注释的交集比例）[33]；（4）结构保留置信度（综合 in-frame 状态、结构域重叠和断点注释质量的复合评分）。该映射将断点结构、蛋白保留后果和潜在致癌机制直接联系起来。

外部验证与稳健性分析
患者 RNA-seq caller 外部验证

以 FusionGDB 收录的 TCGA LUAD/LUSC 开放患者融合记录作为独立验证层，共纳入 81,619 条患者融合记录，对应 3,787 个去冗余 gene-pair 事件。验证时首先采用严格 `5' gene--3' gene` exact matching 将 2,444 条候选融合映射至患者层，并额外汇总 multicase exact-pair support 与 3' target-level context support 作为补充信息。考虑到患者层呈高度长尾分布，本研究在 ROC 指标之外同步报告 PR 曲线、average precision 以及 bootstrap 置信区间，以避免类别极度不平衡时单纯 ROC 评价可能带来的乐观偏差。

Source-holdout 分析
依次移除知识特征、患者复发先验或依赖特征，重新计算 CFOS 并评估验证 AUC 变化，检验各特征组对总体性能的独立贡献，排除知识库过拟合的可能[22]。

结构消融、bootstrap 稳定性与 FAM 富集分析
结构消融分析在独立患者 exact-pair 标签上完成：以五类聚合特征为输入，采用分层五折交叉验证的逻辑回归模型分别评估全特征、去除单一特征组以及 structure-only 方案的外部 AUC 和 average precision。对主要患者层评分同时进行 bootstrap 重采样，以获得 AUC 和 average precision 的 95% 置信区间。不同 FAM 类别在患者支持层中的富集程度采用 Fisher 精确检验，并使用 Benjamini-Hochberg 方法校正多重比较。

患者与细胞模型转录程序投射
基于 MSigDB Hallmark 基因集[39]和已发表的 NSCLC 特异性转录程序，在 GSE40419 患者队列[28]和 DepMap 肺癌细胞系[26]中通过 ssGSEA 方法计算程序活性得分[40]。将 architecture-defined target classes 与程序活性得分进行 Spearman 相关性分析，并在 fusion-positive vs. fusion-negative 分组比较中计算 Cohen's d 效应量。

统计分析
AUC 值通过 DeLong 方法计算 95% 置信区间[41]。多重比较采用 Benjamini-Hochberg FDR 校正，显著性阈值设为 FDR < 0.05。Bootstrap 分析使用 1,000 次重采样，报告中位排名和 95% 置信区间。所有分析使用确定性随机种子（seed = 42）以保证可复现性。

 结果
 CFOS-NSCLC 建立了开放、可解释的 NSCLC 融合候选分层景观
保守过滤后，共得到 2,444 条 NSCLC 语境下的融合事件，并完成全量五维特征编码、FAM 分类和 CFOS 排序。整体分数分布显示，绝大多数事件集中在低至中等优先级区域，只有少数事件进入高分层，符合真实肿瘤融合景观中"少数 driver-like、绝大多数 passenger-like"的总体结构（图2a，表S2）。FAM 组成进一步表明，likely passenger/read-through 融合占据主体，共 2,350 条，而具有明确结构支持的类别仅占较小比例，包括 88 条 domain-truncation/in-frame non-kinase 融合、2 条 dimerization-driven kinase 融合、3 条 ligand-retaining secreted 融合和 1 条 promoter/kinase-activating 融合（图2b，表S3）。这一分布说明，在开放融合目录中，真正具有结构解释力的事件本来就是少数，因此方法学的核心不在于扩大目录，而在于从背景中分离出结构合理的高优先级事件。在代表性高优先级事件中，EML4--ALK 和 SLC34A2--ROS1 作为经典 NSCLC 阳性对照被稳定回收，同时也出现了 RLF--MYCL、NSD3--FGFR1 以及若干低复发但结构合理的候选融合（图2c，表S4）。当将全部事件投射到"复发-结构"二维空间后，患者支持事件更集中于高结构区域，而不是简单富集在高复发区域（图2d，表S5）。这一现象在特征富集图中进一步得到验证：与全体事件相比，top 5% 融合及 architecture-supported 融合在 in-frame、激酶结构域保留、5' 二聚化支持和药物可达性方面均明显富集（图2e，表S6）。同时，CFOS 在高优先级分层中还能识别一组低复发但具有结构支持的被忽视候选，提示该工具不只是回收已知驱动，而是在开放数据约束下为后续分子分层与功能随访提供更值得关注的非典型事件（图2f，表S4）。

结构优先排序在患者层优于复发中心排序
患者外部验证层共纳入 81,619 条患者融合记录，对应 3,787 个去冗余 gene-pair 事件；其中 97.1%（3679/3787）仅出现在单一病例中，显示出开放患者层典型的长尾稀疏性。在这一严格 exact-pair 设定下，共有 44 个事件与本研究的 2,444 条候选融合发生直接重叠，其中 11 个为 multicase exact-pair 事件（表S7）。即便在如此严格的验证框架中，architecture-only 仍显示出明显优于 recurrence-only 的区分能力（AUC = 0.8285，95% CI 0.7584–0.8971；average precision = 0.2610），而 architecture-gated final score 进一步提升至 AUC = 0.8612（95% CI 0.7934–0.9299；average precision = 0.2754）；相比之下，CFOS-final 的 AUC 为 0.6939，recurrence-only 的 AUC 为 0.5517（图3a，图3b，表S8，表S9）。这一趋势在富集分析中更加清晰：architecture-only 与 architecture-gated final score 在 top 5% 区域均可回收 30 个患者支持融合，对应 13.66 倍富集；CFOS-final 在 top 5% 中回收 7 个患者支持融合，而 recurrence-only 仅回收 6 个患者支持融合（图3c，图3d，表S8）。这些结果说明，即使采用对稀有融合极为苛刻的 pair-level 外部映射，结构信息仍提供了比单纯复发更接近真实患者可恢复性的信号。为进一步排除弱监督训练中复发先验可能造成的循环论证，本研究仅使用五类特征组、而不引入任何显式复发变量或复发衍生标签，对独立患者 exact-pair 标签拟合 recurrence-free 模型。结果显示，该模型仍可获得 AUC = 0.8494 和 average precision = 0.2631，其中 architecture 特征的标准化系数最大（0.944），其后依次为功能依赖和知识证据（表S10）。这一结果表明，结构优先信号并非由复发泄漏驱动，而是在去除复发先验后仍能稳定迁移到外部患者层。更重要的是，未门控 CFOS-final 的表现明显低于 architecture-only，而在加入 architecture gate 后性能反而超过后者，提示多维整合本身并不是问题，真正关键的是是否以结构成立性作为前置约束。换言之，当前数据支持的并非“integration-first”框架，而是一个更贴近精准分层实践的“structure-first, gated integration-second”框架。

严格 source-holdout 分析显示，这一趋势并非由知识证据或患者复发先验驱动。去除知识证据后，模型仍保持 AUC 0.6950；去除患者复发相关信息后，AUC 仍为 0.6976。更重要的是，当在外部患者层应用 architecture gate 后，模型性能进一步提升，architecture-gated final score 达到 AUC 0.8612，且在 top 5% 区域可回收 30 个患者支持融合（图3e，表S9，表S11）。这一结果表明，结构约束不是装饰性的后处理，而是真正限制假阳性的重要机制。在独立知识验证层中，architecture-gated-final 和 architecture-only 同样优于 recurrence-only 和 knowledge-only，进一步支持了结构优先策略的外部泛化能力（图3f，表S11）。

FAM 和结构域保留将融合排序提升到机制解释层
为检验结构特征是否是驱动排序性能的关键因素，本研究在独立患者 exact-pair 标签上进行了无泄漏外部消融分析。结果显示，全特征模型的 AUC 为 0.8494，去除表达、知识或功能依赖特征后性能仅发生轻度波动，而去除结构特征后 AUC 明显下降至 0.5666，average precision 同步下降至 0.0225；相反，仅使用结构特征即可获得 AUC 0.7868 和 average precision 0.2421（图4a，表S12）。这表明结构信息并非附属注释，而是该分层工具中最具决定性的外部可迁移信号；表达、知识和功能依赖等证据更适合作为结构成立后的候选细化层，而非在无门控条件下与结构信息平权混合。在 FAM 层面，具有结构支持的类别表现出显著更高的患者层重叠比例，其中 dimerization-driven kinase 融合 2/2 均与患者层重叠，domain-truncation/in-frame non-kinase 融合中 28/88 与患者层重叠，而 likely passenger/read-through 融合仅有 14/2350 在患者层被恢复（图4b，表S13）。这说明 FAM 不只是结果注释，而是能够对应外部证据差异的机制性组织结构。
CDS-aware retained-domain mapping 进一步增强了机制解释力。EML4--ALK 与 SLC34A2--ROS1 均保留关键激酶结构域，是典型的结构阳性对照；RLF--MYCL 保留 MYCL 的 bHLH/leucine zipper 区域，提示其可能具有真实的转录调控后果；NSD3--FGFR1 虽保留 FGFR1 激酶域，但当前事件本身并非 in-frame，因此更适合作为结构合理但需额外验证的候选；PVT1--MYC 虽保留 MYC 关键区域，但缺乏上游结构支持，更符合扩增/表达混杂控制而非典型 driver 融合的特征（图4c，表S14，表S15）。代表性融合的五维特征热图显示，高可信融合并非每一维都极端突出，而是在结构、上下文和功能层面形成相互协调的 driver-like 模式（图4d，表S6，表S4）。
Bootstrap 稳定性分析进一步显示，真正具有结构支持的事件比背景事件在排序中更稳定。以 CFOS-final 降序选取前 18 个候选进行展示，结果显示 architecture-supported 事件在 top 5% bootstrap frequency 上整体更稳定，而背景事件即使进入高分层，也更易在权重扰动下脱落（图4e，表S12）。这一现象提示，真正值得优先关注的高分事件并非偶然被打高分，而是对权重变化具有鲁棒性。患者支持图进一步显示，EML4--ALK 具有 5 个患者样本和 75 条患者记录支持，SLC34A2--ROS1 具有 2 个患者样本和 16 条患者记录支持，而 RLF--MYCL 与 NSD3--FGFR1 当前尚未在患者 caller 层中恢复，因此更适合作为下一步正交验证对象（图4f，表S4）。

 复发并不等价于致癌性，低结构高复发事件是主要误判来源
复发-结构相图将全部事件划分为四个状态：高复发/高结构的 canonical driver-like 事件、低复发/高结构的被忽视候选、高复发/低结构的 recurrent artifact/passenger risk，以及低复发/低结构的背景 passenger（图5a，表S5）。在该相图中，高复发/高结构类仅 10 个事件，却有 60.0% 的患者层重叠比例；低复发/高结构类有 81 个事件，其患者层重叠比例仍达到 29.6%；相比之下，高复发/低结构类虽然包含 177 个事件，但患者层重叠比例仅为 1.13%，低于低复发/高结构类一个数量级以上（图5b，表S5）。这一结果直接说明，复发不能替代结构生物学合理性，高复发只是"目录中可见"，而未必意味着"更像 driver"。
负对照分析支持了这一判断。本研究定义了 absent ORF/domain、high-recurrence low-architecture、expression-only passenger-like、read-through-like 及其他高风险背景事件作为生物学负对照（图5c，表S16）。这些负对照中，许多事件在目录层面具有可观复发或表达可见性，但缺乏保留的致癌结构架构，正是 recurrence-only 模型最容易高估的一类事件。进一步列出代表性的低结构高复发事件后可以看到，它们虽然在统计上"常见"，但在结构和功能解释上并不成立（图5d，表S16）。对应地，负对照集合的中位 CFOS 分数明显低于 architecture-supported 集合和 patient-supported 集合，说明 CFOS 在"统计可见事件"与"生物学合理事件"之间建立了有效分离（图5e，表S16）。
已知 driver 富集分析中，expression-only 在 top 5% 下的富集值为 0.0，CFOS-final 和 recurrence-only 在 top 5% 下的富集值均为 10.02，说明仅以表达为主导并不足以稳定识别已知 driver 背景，支持多维架构整合的必要性（图5f）。

architecture-defined target classes 对应可重复的患者与细胞模型转录程序
在独立患者 bulk RNA-seq 队列 GSE40419 中，architecture-associated target classes 能够投射到相对稳定的下游表达程序。以 target class 为索引构建相关矩阵后，ligand/ERBB 相关靶轴与分泌/ERBB 程序之间显示最强相关，而 MYC 轴与 EMT 状态之间也呈现清晰正相关（图6a，表S17）。对 top quartile 与其余样本的比较进一步显示，结构定义的 target classes 并非抽象的断点标签，而对应可观测的患者表达状态差异（图6b，表S17）。
在 DepMap 肺癌模型中，fusion-positive 与 fusion-negative 的程序比较同样支持这一趋势。MYC-axis、kinase-axis 及 EML4--ALK-positive 模型呈现出明确的程序偏移，且这些差异在 Cohen's d 层面同样具有可观效应量（图6c，图6d，表S18）。这说明 architecture-defined target class 不仅与患者表达状态相关，也能在功能模型层面映射到更稳定的下游转录程序。
患者支持证据热图直接展示了 patient_sample_n、patient_record_n 和 CFOS-final 三项关键指标，EML4--ALK 与 SLC34A2--ROS1 在患者层明确可恢复，而 RLF--MYCL 与 NSD3--FGFR1 在结构合理性和下游信号上具有值得后续验证的潜力（图6e，表S4）。图6f 进一步概括了患者层 AUC、architecture-only AUC、arch-gated top 5% positives、关键程序相关性和代表性阳性对照支持规模，共同指向同一个主结论：在 NSCLC 中，融合致癌性主要由保留的功能架构所组织，而不是由复发频率单独决定。

进一步的临床与免疫层分析表明，CFOS 所优先排序的 architecture-supported 融合并不对应一个简单的总体不良预后背景。在 TCGA LUAD/LUSC 开放临床队列中，architecture-supported 融合阳性病例共 40/1011 例，其中位总生存期为 776 天，对照组为 653 天；在校正组织学来源、性别和年龄后，architecture-supported 状态对应的 Cox 风险比为 0.77，log-rank 检验亦未见显著的总体生存差异（p = 0.252）。该结果提示，CFOS 高分并非仅仅反映肿瘤总体侵袭性的非特异性信号，而更可能指向具有独立结构合理性的融合事件。

在同一 GSE40419 患者 bulk RNA-seq 队列中，基于开放免疫标记集的免疫状态投射进一步显示，不同 architecture-defined target classes 对应不同的肿瘤免疫生态位。ligand-target 轴与 CD8 T 细胞浸润呈显著负相关（rho = -0.428，FDR = 0.0009），并同时与 NK cytotoxic 和 B 细胞标记呈负相关；相反，MYC 轴与 antigen presentation、T cell exhaustion 及 Treg 相关程序呈显著正相关。上述结果表明，融合功能架构不仅组织肿瘤内在转录程序，也可能与免疫微环境状态的分化相关，从而将 CFOS 的解释层扩展至患者层的结构-免疫耦合证据。

公开药物基因组学数据进一步为这种转化解释提供了一个正交功能层。在肺癌模型中，若按融合架构匹配相应抑制剂类别，若干结构支持候选显示出方向一致的药物脆弱性。EML4--ALK 阳性模型对匹配的 ALK/ROS1 抑制剂表现出最强脆弱性信号；NSD3--FGFR1 阳性模型在 FGFR 类药物中将 PD-166285、pemigatinib 和 rogaratinib 排列于更高优先级；RLF--MYCL 阳性模型则对 RAF/MAPK 通路抑制剂呈现候选性敏感趋势。这些药物基因组学结果应被理解为公共模型系统中的虚拟验证，而非直接的临床治疗响应证据，但它们为 fully open data 条件下的“候选融合—潜在脆弱性”关联提供了实践层面的支持（表S19，表S20）。

AlphaFold-informed 结构分析为 retained-domain 假说提供了三维层面的独立支持。对于代表性高优先级事件，EML4--ALK、SLC34A2--ROS1、RLF--MYCL 和 NSD3--FGFR1 的保留关键结构域均表现出较高的平均 pLDDT 置信度，其中 retained critical-domain mean pLDDT 分别为 85.5、83.8、82.7 和 84.2，提示这些 3' 功能核心不仅在线性注释层面被保留，而且位于 AlphaFold 预测中相对稳定的结构区段。值得注意的是，PVT1--MYC 同样显示出高置信的 MYC bHLH/leucine zipper 结构域保留（mean pLDDT = 92.6），但其 5' 侧缺乏相应的结构支持，且总体仍归入扩增/表达混杂风险较高的背景事件。这一对照表明，保留高置信功能核心是 driver-like 融合的重要必要条件，但不足以替代 5' partner、阅读框状态和肿瘤上下文等多维证据的联合判断（表S21）。
讨论
主要发现概述
本研究提出并验证了 CFOS-NSCLC 工具，这是一个以功能架构保留为核心预测信号、全程基于开放可下载数据构建的 NSCLC 融合候选分层平台。核心发现可概括为以下四点：
第一，以结构域保留为中心的 architecture features 是预测患者层可恢复性最强的单一特征类别之一（architecture-only AUC = 0.8285），并在无泄漏外部消融中显示出最大的独立贡献：全特征模型 AUC 为 0.8494，而去除结构特征后 AUC 下降至 0.5666。更进一步，未门控的多维整合分数并未优于 architecture-only，而只有在施加 architecture gate 后才提升至 AUC 0.8612，说明结构优先不是可选修饰，而是整合模型成立的前提。第二，CFOS-NSCLC 能够识别一组低复发但结构合理的候选事件（低复发/高结构类患者层重叠比例 29.6% vs. 高复发/低结构类 1.13%），这类事件在传统复发中心框架中被系统性低估。第三，FAM 分类与转录程序投射的一致性表明，架构定义的功能分类具有真实的生物学组织结构，而非计算工件。第四，新增的临床、免疫和 AlphaFold-informed 结构层补强表明，CFOS 所刻画的“architecture-aware oncogenicity”并不止于一个排序信号，而能够映射到患者层可重复的表达状态、免疫状态以及保留关键结构域的高置信三维支持。

与现有方法的比较
相比现有融合优先级工具，CFOS-NSCLC 具有若干方法论上的特点。Oncofuse 侧重于激酶结构域的统计预测，但缺乏对肿瘤谱系上下文和功能依赖的整合，且使用机器学习特征在部分情况下难以解释[19]。FusionAnnotator 提供注释整合但不提供优先级排序[42]。INTEGRATE-Neo 等工具专注于新抗原预测，与本框架的应用目标不同[43]。已发表的深度学习方法在特定任务上性能优越，但训练数据和模型参数的可获取性普遍受限，且通常不提供机制层解释[44]。

CFOS-NSCLC 在以下方面形成差异化：portal-independent 的全开放数据策略；双轨评分（规则 + 弱监督）的可解释性设计；FAM + 结构域保留映射提供的机制解释层；以及严格的 source-holdout 验证设计以排除知识库过拟合。尤为重要的是，architecture-only 分支的 AUC（0.8285）高于未门控的 CFOS-final（0.6939），而 architecture-gated final score 则进一步提升至 0.8612。这表明在当前开放数据规模下，结构特征本身已承载最稳定的判别信息，而未经约束地整合表达、知识和功能依赖证据可能将“统计可见性”重新引入排序前列；只有在显式施加 architecture gate 后，多维证据整合才会转化为更优的外部可迁移表现。因而，本研究最终支持的不是一个泛化的复杂整合模型，而是一种更符合精准分层逻辑的两阶段策略：首先以 retained architecture 识别 driver-likeness，其次在结构成立的候选中再整合表达、依赖性与可成药性信息。

新增的结果进一步表明，CFOS 的意义并不局限于排序本身，而在于它能够将结构合理性与更下游的生物学后果联系起来。首先，TCGA LUAD/LUSC 生存分析显示 architecture-supported 融合阳性病例并未表现出简单的不良预后富集，提示 CFOS 高分并非对总体肿瘤侵袭性的替代刻画。其次，GSE40419 中的开放免疫投射揭示，ligand-target 和 MYC-axis 融合相关靶轴分别对应不同的免疫状态组合，提示融合功能架构可能参与肿瘤细胞内在程序与免疫生态位之间的耦合。最后，AlphaFold-informed retained-domain 分析为 EML4--ALK、SLC34A2--ROS1、RLF--MYCL 和 NSD3--FGFR1 提供了高置信关键结构域保留的三维支持，使 retained architecture 从 Pfam 线性注释提升为具有结构稳定性证据的功能核心保留。与之相对，PVT1--MYC 虽保留高置信 MYC 结构核心，但仍因缺乏相应 5' 结构支持而不能被视为典型 driver，这一对照进一步体现了多维整合框架的必要性。

从精准医学角度看，CFOS 对低复发高结构候选的价值尤其体现在长尾可靶向人群的识别与临床前候选分层。RLF--MYCL 和 NSD3--FGFR1 等事件即便缺乏高复发性，也可能代表真实存在但规模较小的分子分层亚群；一旦其结构、表达、依赖性及药物脆弱性证据链进一步完善，即可能成为传统复发中心框架难以识别的潜在靶点。相反，PVT1--MYC 的保留构成了一个重要的反例，说明单纯依赖转录本存在或 3' 功能核心保留，仍不足以界定一个可干预的驱动事件，必须同时考虑拷贝数背景、5' partner 架构及肺癌语境中的功能后果。

 候选事件的生物学解读
高优先级候选事件的生物学意义值得进一步讨论。EML4--ALK 作为经典阳性对照，其高排名验证了框架的基本合理性：EML4 N 端的 coiled-coil 结构域驱动 ALK 激酶域的异位二聚化和组成性激活，是 FAM 二聚化驱动型的典型代表[2,16]。SLC34A2--ROS1 代表启动子劫持型融合，SLC34A2 作为肺泡上皮高表达基因为 ROS1 激酶域提供异位表达驱动，对克唑替尼等 ROS1 抑制剂具有已证实的临床敏感性[4,45]。

RLF--MYCL 保留了 MYCL 的 bHLH/leucine zipper 结构域，从蛋白结构的角度具有转录调控功能的潜在机制基础。值得注意的是，RLF（Rearranged L-myc fusion）蛋白本身被鉴定于小细胞肺癌的染色体重排研究[17]，其与 MYCL 的融合可能通过非常规方式影响 MYC 家族靶基因调控网络。该事件目前缺乏细胞水平功能验证，尚不能排除扩增背景混杂的可能，需要通过细胞系过表达或 CRISPR 敲入模型加以确认。

PVT1--MYC 是本框架明确标注为"扩增/表达混杂控制"的代表性事件。PVT1 与 MYC 共定位于 8q24 扩增热点，且 PVT1 长链非编码 RNA 本身被认为通过多种非融合机制调控 MYC 蛋白稳定性[46]。因此，该融合的高信号可能更多反映基因组背景扩增而非独立融合驱动效应，CFOS 框架通过 architecture gate 对此类事件进行了部分约束，这种处理方式在分析逻辑上是合理的。

从新增的结构层结果来看，RLF--MYCL 的 retained-domain mean pLDDT 达 82.7，且保留的 MYCL bHLH/leucine zipper 区域位于 AlphaFold 预测的高置信区间，这使其从“低复发但结构合理”的候选进一步上升为“低复发但具有三维结构支持的候选”。类似地，NSD3--FGFR1 虽然当前 reading frame 证据并不完美，但其 FGFR1 关键激酶域在 retained region 中保持较高结构置信度，提示该事件仍值得作为需要正交验证的结构阳性候选。相反，PVT1--MYC 的例子说明，即便 retained critical domain 的结构置信度极高，如果缺乏合适的 5' donor 架构和上下文支持，该事件仍更可能代表扩增/表达混杂而非独立融合驱动。这种“必要但不充分”的解释框架，正是 CFOS 相对于 recurrence-only 或 sequence-only 排序的关键方法学优势。

局限性与未来方向
本研究仍存在若干需要在结果解释中加以注意的局限性。（1）功能验证层缺失。 CFOS-NSCLC 属于计算优先级框架，本文结论主要建立在公开数据整合与统计分析之上，尚缺乏细胞层面的功能验证（如过表达、CRISPR 干扰及药物反应实验）。因此，高优先级候选，尤其是低复发高结构事件，仍需在后续研究中接受正交实验验证。（2）临床与免疫层的解释边界。 本研究新增的 TCGA 生存分析属于开放病例标签上的探索性分析，其主要作用在于排除 CFOS 仅仅反映总体不良预后背景的可能，而不应被解读为预后模型本身。类似地，GSE40419 中的免疫分析采用开放免疫标记集投射，而非原位实验测量，因此更适合作为融合架构与免疫状态相关性的支持证据，而非细胞成分的绝对定量。（3）数据来源的时间局限性。 本框架使用的 DepMap、ChimerDB 和 CIViC 数据均对应特定版本（2022–2024）；随着数据库持续更新，部分排序结果可能发生变化，因此有必要基于后续版本进行周期性重算。（4）FAM 分类的边界问题。 当前 FAM 分类依赖基于 Pfam 结构域注释和人工规则的决策树，对于结构域注释不完整的基因，其分类置信度可能受到限制；此外，扩增相关型与启动子劫持型之间的边界在实践中并不总是清晰，仍需进一步细化规则或引入更大规模训练集支持。（5）结构层与外部模型比较的局限。 AlphaFold-informed 分析目前仅针对 3' target 保留区域的单体结构置信度，尚未覆盖真实融合蛋白的全长构象、二聚化装配或复合物层稳定性；同样，2025+ 外部深度模型与 CFOS 的严格头对头 benchmark 仍受输入粒度和运行时兼容性限制，特别是当前 2,444 条融合中仅有少数可直接映射到公开 fusion-protein sequence 资源，因此现阶段不宜将不完整的 sequence-only 比较作为决定性证据（表S22）。（6）肿瘤内异质性尚未纳入。 本框架在患者和细胞系层面均未区分主克隆与亚克隆融合，而亚克隆融合对患者预后和治疗反应的影响可能不同于主克隆融合[47]。未来工作可在以下方向进一步推进：对 top 优先级候选开展细胞功能验证；进一步引入全长融合蛋白结构预测与药物-结构相容性分析；将框架扩展至其他高融合负荷癌种及泛癌语境，以系统评估 architecture-aware 评分在跨癌种中的稳健性；并探索将单细胞 RNA-seq 融合检测数据整合入框架，以解析克隆层融合的表达后果。

 结论
CFOS-NSCLC 证明，以功能架构保留为核心的分层策略在患者层验证中系统性优于复发频率中心的传统方法。该工具以完全开放的数据为基础，通过五维特征工程、双轨评分、architecture gate 和 FAM 机制分类，提供了一个可解释、可复现、具有机制导向的 NSCLC 融合候选分层平台。核心结论是：NSCLC 中融合事件的 driver-likeness 首先由保留的功能架构所组织，复发频率更多反映统计可见性而非生物学驱动能力；在此基础上，表达、依赖性和知识证据应作为结构成立后的细化层，而不是替代结构优先原则。该工具为 NSCLC precision oncology 中的候选融合筛查、报告优先级设定和后续功能验证排序提供了方法论基础。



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

[28] Seo JS, Ju YS, Lee WC, Shin JY, Lee JK, Bleazard T, et al. The transcriptional landscape and mutational profile of lung adenocarcinoma. Genome Research. 2012;22(11):2109–2119. https://doi.org/10.1101/gr.145144.112

[29] Griffith M, Spies NC, Krysiak K, McMichael JF, Coffman AC, Danos AM, et al. CIViC is a community knowledgebase for expert crowdsourcing the clinical interpretation of variants in cancer. Nature Genetics. 2017;49(2):170–174. https://doi.org/10.1038/ng.3774

[30] Freshour SL, Kiwala S, Cotto KC, Coffman AC, McMichael JF, Song JJ, et al. Integration of the Drug-Gene Interaction Database (DGIdb 4.0) with open crowdsource efforts. Nucleic Acids Research. 2021;49(D1):D1144–D1151. https://doi.org/10.1093/nar/gkaa1084

[31] Chakravarty D, Gao J, Phillips SM, Kundra R, Zhang H, Wang J, et al. OncoKB: a precision oncology knowledge base. JCO Precision Oncology. 2017;1:1–16. https://doi.org/10.1200/PO.17.00011
 注：OncoKB 未纳入本研究最终数据源、特征工程或验证流程，仅作为前期方案评估时的候选资源保留于参考文献列表中。

[32] Gingle A, Jalan D, Jiang A, Bhatt P, Kim D, Salzberg SL. Comprehensive assessment of fusion gene detection in clinical and research settings. Genome Medicine. 2022;14(1):29. https://doi.org/10.1186/s13073-022-01019-9

[33] El-Gebali S, Mistry J, Bateman A, Eddy SR, Luciani A, Potter SC, et al. The Pfam protein families database in 2019. Nucleic Acids Research. 2019;47(D1):D427–D432. https://doi.org/10.1093/nar/gky995

[34] GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. Science. 2020;369(6509):1318–1330. https://doi.org/10.1126/science.aaz1776

[35] Breiman L. Random forests. Machine Learning. 2001;45(1):5–32. https://doi.org/10.1023/A:1010933404324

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
| 表 S3 | FAM 分类结果与 CFOS 分数分布 |
| 表 S4 | 高优先级候选事件详情与证据摘要 |
| 表 S5 | 复发-结构相图分类结果 |
| 表 S6 | 五维特征矩阵（全量融合） |
| 表 S7 | 开放患者层 exact-pair 稀疏性与多层支持汇总 |
| 表 S8 | 严格患者 exact-pair 验证中各基线的富集统计 |
| 表 S9 | 严格患者层 AUC 与 average precision 的 bootstrap 结果 |
| 表 S10 | 去复发先验 exact-pair 模型特征贡献 |
| 表 S11 | Source-holdout 分析结果 |
| 表 S12 | 外部患者层结构消融与 bootstrap 稳定性结果 |
| 表 S13 | FAM 类别患者支持比例比较 |
| 表 S14 | 代表性融合的 CDS-aware retained-domain mapping 结果 |
| 表 S15 | 全量融合结构域保留详情 |
| 表 S16 | 负对照事件列表与误判风险分析 |
| 表 S17 | 患者 bulk RNA-seq 程序投射结果 |
| 表 S18 | DepMap 肺癌模型程序比较（Cohen's d） |
| 表 S19 | 匹配药物基因组学支持结果 |
| 表 S20 | 病例层 PRISM 药物排序结果 |
| 表 S21 | 断点局部 AlphaFold 结构背景 |
| 表 S22 | 外部 benchmark 执行审计 |
| 补充说明 1 | CFOS-ML 模型训练细节与超参数设置 |
| 补充说明 2 | FAM 分类决策树与注释规则 |
数据与代码可用性声明
本研究所使用的全部原始数据均来自公开可下载资源，包括 DepMap Public 的肺癌细胞系融合、转录组表达、CRISPR dependency、模型注释与 PRISM 药敏数据，FusionGDB 开放融合注释与 TCGA LUAD/LUSC 患者融合记录，开放融合知识资源，CIViC 癌症变异解释数据库，DGIdb 药物-基因相互作用数据库，以及 GEO 队列 GSE40419 的公开转录组数据。CFOS-NSCLC 候选分层工具的完整代码（Python 3.10）、中间结果文件和可视化脚本已在 GitHub 开放发布：[https://github.com/huang662/CFOS-NSCLC](https://github.com/huang662/CFOS-NSCLC)。所有分析均使用确定性随机种子（seed = 42），以支持完整的计算可复现性。
作者贡献声明
[按实际贡献列出，建议采用 CRediT 标准格式]
利益冲突声明
所有作者声明不存在与本研究相关的利益冲突。

资助声明
