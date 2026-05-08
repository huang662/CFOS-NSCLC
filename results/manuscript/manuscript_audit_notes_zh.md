# 手稿核对意见

## 需要优先修正的错误或不一致

1. `81,619` 条患者融合记录和 `3,787` 个去冗余患者融合事件这组数字，当前工作区结果表中没有直接可复核的对应文件支撑。现有主验证表是 `patient_rnaseq_caller_validation.tsv`，其行为 2,444 条融合事件，并带有患者支持注释。因此这组数字不建议继续作为主文结果数字使用，除非补回原始聚合脚本和中间汇总表。

2. 结果部分把 `CFOS-final` 直接描述成“回收经典 driver 且高分靠前”并不准确。当前 `cfos_ranked_with_fam.tsv` 的 raw top ranks 仍然被若干 passenger/read-through 风险事件占据，因此更稳妥的表述应当是：
   - `architecture-only` 和 `architecture-gated-final` 在患者层验证更优；
   - 结构支持候选在患者支持层和 FAM 富集层更合理；
   - 原始总分仍需 architecture gate 进行约束。

3. 方法中写入 `OncoKB`、`XGBoost 五折交叉验证`、`DeLong 95% CI`、`FDR < 0.05` 等内容，但当前工作区输出并未完整保留对应实现产物或统计结果文件。若继续保留，会造成“方法描述强于实际实现证据”的问题。

4. `Figure 5f` 中 `expression-only` 在 `top_frac = 0.05` 下 enrichment 为 `0.0`，不是漏图，而是零值。正文中不应写成“明显优于全部基线”；更准确的写法是 `CFOS-final` 明显优于 `expression-only`，且与 `recurrence-only` 在该保守 sanity check 中接近。

5. 参考文献存在错配和重复：
   - `Lee M, Lee K, Yu N, et al. ChimerDB 4.0` 被重复列出两次。
   - 文献 22 目前引用为 TCGA pan-cancer clinical data paper，但正文把它作为 `GSE40419` 数据来源，这一对应关系错误。
   - OncoKB 在你前面的方法路线里本来是建议弱化依赖的，但当前正文又把它写成核心知识层，前后不一致。

6. 结果部分若坚持“结构比复发更重要”的主结论，建议突出 `architecture-only AUC = 0.8285`、`recurrence-only AUC = 0.5517`、`architecture-gated-final AUC = 0.8403` 这一组真实数值，而不是泛化性更强但当前表里没有直接支持的更大叙事。

## 当前可保留的稳健结论

1. 保守过滤后保留 2,444 条融合事件。
2. FAM 层面：driver-like architecture classes 的患者支持比例显著高于 passenger/read-through 类。
3. 患者层验证中，`architecture-only` 和 `architecture-gated-final` 明显优于 `recurrence-only`。
4. 结构消融是影响最大的消融项。
5. GSE40419 和 DepMap 程序投射支持 architecture-defined target classes 与可重复表达程序相关。
6. FASTQ mini-validation 应继续保留为 future direction，而不是已完成验证。
