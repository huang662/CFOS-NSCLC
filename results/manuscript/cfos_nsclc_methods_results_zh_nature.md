# CFOS-NSCLC 中文方法学与结果

## 方法学

### 研究设计与总体框架

本研究建立 CFOS-NSCLC（Context-aware Fusion Oncogenicity Scoring for NSCLC），目标是在完全开放、可下载、可复现的数据条件下，对非小细胞肺癌（NSCLC）融合事件进行机制导向的优先级排序。与仅依赖复发频率、caller 支持数或单一知识库证据的传统分析不同，CFOS-NSCLC 的核心假设为：**融合致癌性首先由保留的功能架构所组织，而复发更多反映统计可见性。** 因此，本研究不将融合视为平面的目录条目，而将其拆解为 5' partner、3' target、断点位置、阅读框状态、关键结构域保留、表达激活、肺癌上下文、功能依赖及可靶向证据等多个互补维度，并在同一框架下进行整合评估。

### Portal-independent 开放数据策略

本研究采用 portal-independent、download-based 的开放数据路线，不依赖受控访问队列、注册门槛 API 或人工整理门户。所有融合事件统一标准化为 `5' partner--3' target` 格式，并保留断点、表达、复发、依赖性和知识证据字段。数据被组织为三个层级。第一层为发现先验层，用于提供开放融合目录、结构注释和复发背景；第二层为功能上下文层，用于引入肺癌细胞模型中的表达与依赖性信息；第三层为知识与可靶向性层，用于补充开放知识库和药物可达性证据。该设计保证 CFOS-NSCLC 可以在不依赖封闭资源的条件下完整运行，同时使后续验证能够在不同来源之间相互独立地进行（表S1）。

### NSCLC 开放融合图谱构建

开放来源融合事件经过去冗余、命名标准化和保守过滤后构建 NSCLC 开放融合图谱。过滤步骤重点去除与线粒体基因、核糖体基因、免疫球蛋白家族及典型局部 read-through 背景相关的高风险假阳性事件，并统一保留可用于后续建模的结构、表达、功能和知识证据字段。最终，共得到 2,444 条 NSCLC 语境下的候选融合事件，构成后续 CFOS 建模、FAM 分类和外部验证的基础事件集（表S2）。

### 五维特征工程

每个融合事件均编码为五类特征。第一类为结构特征，包括阅读框状态、3' 靶基因关键功能结构域保留、5' 侧二聚化供体支持以及断点所对应的潜在功能模块。第二类为表达特征，包括 3' 靶基因表达、5' 供体表达背景以及表达与融合支持之间的一致性。第三类为肿瘤上下文特征，包括肿瘤复发性、患者层可恢复性及正常背景惩罚。第四类为功能依赖特征，整合 DepMap 表达、CRISPR dependency 及相关功能背景。第五类为知识与可靶向性特征，整合开放知识库中的癌症解释和药物作用信息。该五维设计的目的不是简单堆叠证据，而是尽量将“结构合理性”“生物学后果”和“转化价值”放在同一量化框架中（表S3）。

### 双轨评分与 architecture gate

CFOS-NSCLC 包含两个互补评分分支。`CFOS-rule` 为透明的规则分，强调可解释性；`CFOS-ML` 为弱监督排序分，用于在开放数据约束下实现更细粒度的排序。最终输出 `CFOS-final`，综合二者信息。为了避免“高复发但低结构可信”的事件因为统计可见性而被误排至高优先级区域，本研究进一步加入 architecture gate，对缺乏关键结构支持的事件进行约束。由此得到的 architecture-gated final score 更接近“保留了怎样的致癌功能架构”，而不仅是“在目录里出现了多少次”（表S3，补充说明2）。

### FAM 机制分类与结构域保留映射

为了将融合排序提升到机制解释层，本研究提出 Fusion Architecture Module（FAM）框架，将融合事件分为五类：二聚化驱动型激酶融合、启动子/激酶激活型融合、配体或分泌信号保留型融合、扩增相关癌基因融合，以及 likely passenger/read-through 融合。与此同时，本研究实施了 CDS-aware retained-domain mapping，以估计 3' CDS 保留比例、氨基酸保留区间、关键结构域重叠比例及结构保留置信度，从而将断点结构、蛋白保留后果和潜在致癌机制直接联系起来（表S4，表S13，表S14，补充说明3）。

### 外部验证与稳健性分析

验证框架包括四部分。第一，患者 RNA-seq caller 外部验证：将患者 caller 层作为已完成的独立患者层，用于评估高分融合是否可在独立患者数据中恢复。第二，严格 source-holdout 分析：分别去除知识证据或患者复发相关信息，评估模型是否依赖潜在信息泄漏。第三，结构消融、bootstrap 稳定性和 FAM 富集分析：评估结构特征在排序中的核心性以及高分候选的稳定性。第四，患者 bulk RNA-seq 表达程序投射与 fusion-positive/fusion-negative 细胞模型程序比较：检验 architecture-defined target classes 是否映射到可重复的下游转录状态（表S5-表S12）。

### FASTQ mini-validation 的处理原则

针对 GSE40419 的 STAR-Fusion/Arriba FASTQ mini-validation 路线已完成流程接通、下载审计和本地环境排查，但在当前 macOS arm64 本地环境下，STAR 对原始 FASTQ 输入返回 `Number of input reads = 0`，导致该层无法作为“已完成验证”纳入主证据链。基于避免过度声明的原则，正文中的外部验证以已完成的患者 RNA-seq caller 层为主体，FASTQ 层作为未来方向和可复现延伸路径保留于补充说明中（表S17，补充说明1）。

## 结果

### CFOS-NSCLC 建立了开放、可解释的 NSCLC 融合优先级景观

保守过滤后，共得到 2,444 条 NSCLC 语境下的融合事件，并完成全量五维特征编码、FAM 分类和 CFOS 排序。整体分数分布显示，绝大多数事件集中在低至中等优先级区域，只有少数事件进入高分层，符合真实肿瘤融合景观中“少数 driver-like、绝大多数 passenger-like”的总体结构（图2a，表S2）。FAM 组成进一步表明，likely passenger/read-through 融合占据主体，共 2,350 条，而具有明确结构支持的类别仅占较小比例，包括 88 条 domain-truncation/in-frame non-kinase 融合、2 条 dimerization-driven kinase 融合、3 条 ligand-retaining secreted 融合和 1 条 promoter/kinase-activating 融合（图2b，表S4）。这一分布说明，在开放融合目录中，真正具有结构解释力的事件本来就是少数，因此方法学的核心不在于扩大目录，而在于从背景中分离出结构合理的高优先级事件。

在代表性高优先级事件中，EML4--ALK 和 SLC34A2--ROS1 作为经典 NSCLC 阳性对照被稳定回收，同时也出现了 RLF--MYCL、NSD3--FGFR1 以及若干低复发但结构合理的候选融合（图2c，表S15）。当将全部事件投射到“复发-结构”二维空间后，可以看到患者支持事件更集中于高结构区域，而不是简单富集在高复发区域（图2d，表S10）。这一现象在特征富集图中进一步得到验证：与全体事件相比，top 5% 融合及 architecture-supported 融合在 in-frame、激酶结构域保留、5' 二聚化支持和药物可达性方面均明显富集（图2e，表S3）。同时，CFOS 在高分层中还能识别一组低复发但具有结构支持的被忽视候选，提示该框架不只是回收已知驱动，而是在开放数据约束下挖掘具生物学合理性的非典型事件（图2f，表S15）。

### 结构优先排序在患者层优于复发中心排序

患者 RNA-seq caller 外部验证层共纳入 81,619 条患者融合记录，对应 3,787 个去冗余患者融合事件，其中 44 个与本研究的 2,444 条排序融合重叠。在这一独立患者层中，architecture-only 的区分能力最高，AUC 为 0.8285，average precision 为 0.2610；CFOS-final 的 AUC 为 0.6939，亦明显优于 recurrence-only 的 0.5517（图3a，图3b，表S5，表S6）。这一趋势在富集分析中更加清晰：architecture-only 在 top 5% 区域可回收 30 个患者支持融合，对应 13.66 倍富集；CFOS-final 在 top 5% 中回收 7 个患者支持融合，对应 3.19 倍富集；而 recurrence-only 仅回收 6 个患者支持融合（图3c，图3d，表S5）。这些结果提示，在开放 NSCLC 融合排序场景中，结构信息提供了比单纯复发更接近真实患者可恢复性的信号。

严格 source-holdout 分析显示，这一趋势并非由知识证据或患者复发先验驱动。去除知识证据后，模型仍保持 AUC 0.6950；去除患者复发相关信息后，AUC 仍为 0.6976。更重要的是，当加入 architecture gate 后，模型性能进一步提升，architecture-gated final score 在患者 caller 层达到 AUC 0.8403，且在 top 5% 区域可回收 30 个患者支持融合（图3e，表S7）。这一结果表明，结构约束不是装饰性的后处理，而是真正限制假阳性的重要机制。在独立 ChimerKB 层中，architecture-gated-final 和 architecture-only 同样优于 recurrence-only 和 knowledge-only，进一步支持了结构优先策略的外部泛化能力（图3f，表S7）。

### FAM 和结构域保留将融合排序提升到机制解释层

为了检验结构特征是否是驱动排序性能的关键因素，本研究进行了特征消融分析。完整模型与去除表达、去除依赖性、去除知识证据模型在当前验证设定下均维持较高表现，而去除结构特征后，AUC 从 1.000 下降至 0.7427，average precision 从 1.000 降至 0.2504，说明结构信息是该框架中最具决定性的维度（图4a，表S8）。在 FAM 层面，具有结构支持的类别表现出显著更高的患者层重叠比例，其中 dimerization-driven kinase 融合 2/2 均与患者层重叠，domain-truncation/in-frame non-kinase 融合中 28/88 与患者层重叠，而 likely passenger/read-through 融合仅有 14/2350 在患者层被恢复（图4b，表S9）。这说明 FAM 不只是结果注释，而是能够对应外部证据差异的机制性组织结构。

CDS-aware retained-domain mapping 进一步增强了这种机制解释力。EML4--ALK 与 SLC34A2--ROS1 均保留关键激酶结构域，是典型的结构阳性对照；RLF--MYCL 保留 MYCL 的 bHLH/leucine zipper 区域，提示其可能具有真实的转录调控后果；NSD3--FGFR1 虽保留 FGFR1 激酶域，但当前事件本身并非 in-frame，因此更适合作为结构合理但需额外验证的候选；PVT1--MYC 虽保留 MYC 关键区域，但缺乏上游结构支持，更符合扩增/表达混杂控制而非典型 driver 融合的特征（图4c，表S13，表S14）。代表性融合的五维特征热图显示，高可信融合并非每一维都极端突出，而是在结构、上下文和功能层面形成相互协调的 driver-like 模式（图4d，表S3，表S15）。

bootstrap 稳定性分析进一步显示，排序前列中真正具有结构支持的事件比背景事件更稳定。为避免文件顺序带来的偏差，本研究以 `cfos_final` 降序选取前 18 个候选进行展示，结果显示 architecture-supported 事件在 top 5% bootstrap frequency 上整体更稳定，而背景事件即使进入高分层，也更易在权重扰动下脱落（图4e，表S8）。这一现象提示，真正值得优先关注的高分事件并非偶然被打高分，而是对权重变化具有鲁棒性。病例支持图进一步显示，EML4--ALK 具有 5 个患者样本和 75 条患者记录支持，SLC34A2--ROS1 具有 2 个患者样本和 16 条患者记录支持，而 RLF--MYCL 与 NSD3--FGFR1 当前尚未在患者 caller 层中恢复，因此更适合作为下一步正交验证对象而非直接临床结论（图4f，表S15）。

### 复发并不等价于致癌性，低结构高复发事件是主要误判来源

复发-结构相图将全部事件划分为四个状态：高复发/高结构的 canonical driver-like 事件、低复发/高结构的被忽视候选、高复发/低结构的 recurrent artifact/passenger risk，以及低复发/低结构的背景 passenger（图5a，表S10）。在该相图中，高复发/高结构类仅 10 个事件，却有 60.0% 的患者层重叠比例；低复发/高结构类有 81 个事件，其患者层重叠比例仍达到 29.6%；相比之下，高复发/低结构类虽然包含 177 个事件，但患者层重叠比例仅为 1.13%，低于低复发/高结构类一个数量级以上（图5b，表S10）。这一结果直接说明，复发不能替代结构生物学合理性，高复发只是“目录中可见”，而未必意味着“更像 driver”。

负对照分析支持了这一判断。本研究定义了 absent ORF/domain、high-recurrence low-architecture、expression-only passenger-like、read-through-like 及其他高风险背景事件作为生物学负对照（图5c，表S16）。这些负对照中，许多事件在目录层面具有可观复发或表达可见性，但缺乏保留的致癌结构架构，因此正是 recurrence-only 模型最容易高估的一类事件。进一步列出代表性的低结构高复发事件后可以看到，它们虽然在统计上“常见”，但在结构和功能解释上并不成立（图5d，表S16）。对应地，negative control 集合的中位 CFOS 分数明显低于 architecture-supported 集合和 patient-supported 集合，说明 CFOS 在“统计可见事件”与“生物学合理事件”之间建立了有效分离（图5e，表S16）。

已知 driver 富集图需要谨慎解释。在 `known_driver_enrichment.tsv` 中，`expression only` 在 top 5% 下的 enrichment 为 0.0，因此图5f 中该柱形高度为零，并非漏图或绘图错误。为避免读者误以为缺少一列，本研究在图中加入了数值标注，使零值显式可见（图5f，表S6）。在同一分析中，CFOS-final 和 recurrence-only 在 top 5% 下的 enrichment 均为 10.02，而 expression-only 为 0，这说明仅以表达为主导并不足以稳定识别已知 driver 背景，支持多维架构整合的必要性。

### architecture-defined target classes 对应可重复的患者与细胞模型转录程序

在独立患者 bulk RNA-seq 队列 GSE40419 中，architecture-associated target classes 能够投射到相对稳定的下游表达程序。以 target class 为索引构建相关矩阵后，ligand/ERBB 相关靶轴与分泌/ERBB 程序之间显示最强相关，而 MYC 轴与 EMT 状态之间也呈现清晰正相关（图6a，表S11）。对 top quartile 与其余样本的比较进一步显示，这些结构定义的 target classes 并非抽象的断点标签，而对应可观测的患者表达状态差异（图6b，表S11）。由于图6b 的 Y 轴标签较长，本研究在图形实现中进一步压缩了其字号，以增加右侧数据区域的可读性。

在 DepMap 肺癌模型中，fusion-positive 与 fusion-negative 的程序比较同样支持这一趋势。部分 MYC-axis、kinase-axis 及 EML4--ALK-positive 模型呈现出明确的程序偏移，且这些差异在 Cohen's d 层面同样具有可观效应量（图6c，图6d，表S12）。这说明 architecture-defined target class 不仅与患者表达状态相关，也能在功能模型层面映射到更稳定的下游转录程序。为了避免小样本病例支持图在标签布局上变得拥挤，本研究最终将图6e 重写为热图小矩阵，直接展示 `patient_sample_n`、`patient_record_n` 和 `cfos_final` 三项证据，并在格内写入原始数值。该表示方式更适合少数融合事件的紧凑比较，也与图6作为综合验证图的功能更加一致（图6e，表S15）。图6f 则进一步概括了患者层 AUC、architecture-only AUC、arch-gated top 5% positives、关键程序相关性和代表性阳性对照支持规模，共同指向同一个主结论：**在 NSCLC 中，融合致癌性主要由保留的功能架构所组织，而不是由复发频率单独决定。**

## 小结

综合开放融合图谱、患者 caller 外部验证、严格 source-holdout、FAM 机制分类、结构域保留映射、负对照建模以及患者/细胞模型表达程序投射等多层证据，CFOS-NSCLC 支持一个更高层次的生物学原则：**NSCLC 融合的致癌潜力和患者可恢复性首先取决于保留的功能架构，而复发更多反映事件在目录中的统计可见性。** 在这一意义上，CFOS-NSCLC 不只是一个融合排序工具，而是将开放目录、患者证据和机制生物学连接起来的可操作化框架（表S2-表S17）。
