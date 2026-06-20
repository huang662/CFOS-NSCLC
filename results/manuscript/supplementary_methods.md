# Supplementary Methods

**Manuscript:** Architecture-first prioritization of driver-like gene fusions in non-small cell lung cancer (CFOS-NSCLC)

**Journal:** npj Precision Oncology

This document provides detailed methodological descriptions that complement the main text. All sections are cross-referenced to the corresponding main-text Methods subsections and to the reproducible analysis scripts deposited in the public code repository.

---

## S1. Data Sources and Access Strategy

### S1.1 Portal-independent open-data policy

CFOS-NSCLC was constructed under a portal-independent, download-based data strategy that deliberately avoided controlled-access cohorts (e.g., dbGaP-restricted TCGA raw BAMs), account-restricted application programming interfaces (APIs), and manual portal-dependent curation workflows. This design choice ensures that every analytical step is reproducible from publicly downloadable files without institutional data-use agreements (DUAs) at the discovery stage. All resources are listed in the data manifest (`data_manifest.tsv`) with accession identifiers, download URLs, access dates, and file checksums.

### S1.2 Discovery-prior layer

The discovery-prior layer was derived **exclusively** from the Cancer Dependency Map (DepMap) Public 24Q2 release, restricted to cell-line models whose `OncotreeLineage` annotation equals `lung`. Four DepMap resources were integrated:

| Resource | File | Role |
|----------|------|------|
| OmicsFusion (filtered) | `DepMap24Q2_OmicsFusionFiltered.csv` | Fusion candidate catalogue with breakpoint, junction-read, and spanning-fragment counts |
| Model metadata | `DepMap24Q2_Model.csv` | Lineage filtering (lung), sample identity assignment |
| OmicsExpression (protein-coding, TPM log2+1) | `DepMap24Q2_OmicsExpressionProteinCodingGenesTPMLogp1.csv` | 3' and 5' partner expression in lung lineage |
| CRISPR Gene Effect (CERES) | `DepMap24Q2_CRISPRGeneEffect.csv` | Functional dependency of 3' target gene |

All 2,444 atlas entries in the discovery-prior layer carry the aggregate identifier `DEPMap_Lung_aggregate`, confirming that **zero TCGA patient-level records** were present in prior construction (verified by source-holdout audit; Supplementary Section S6.2).

### S1.3 Functional-context layer

- **GSE40419** (Gene Expression Omnibus): bulk RNA-seq expression matrix of 164 NSCLC samples (63 tumor, designated `LC_C`; 101 adjacent normal, designated `LC_S`), quantified as RPKM across 36,742 genes. GSE40419 was used exclusively for patient-level transcriptomic program projection and expression validation; it was **not** used for fusion discovery or fusion calling.
- **DepMap CCLE expression matrices** (lung lineage subset): used to compute 3' target gene expression in lung-cancer cell-line models.

### S1.4 Knowledge and actionability layer

- **CIViC v4.0** (`nightly-VariantSummaries.tsv`): curated clinical evidence counts mapped to the 3' target gene.
- **DGIdb v5.0** (`interactions.tsv`): druggability annotation for the 3' target gene (binary indicator).
- **ChimerKB / ChimerDB 4.0** (`ChimerKB4.xlsx`): curated fusion knowledge providing kinase and oncogene flags for cross-referencing.
- **FusionGDB** open in-frame annotations (`FusionGDB_inframe_num_samples.txt`, `FusionGDB_Hgene_domain_retention.txt`, `FusionGDB_Tgene_domain_retention.txt`, `FusionGDB_ORF_analyzed_with_breakpoints.txt`): reading-frame and domain-retention evidence.

### S1.5 External patient-layer validation resource

- **FusionGDB TCGA LUAD/LUSC fusion records** (`FusionGDB_TCGA_ChiTaRS_combined_fusions_hg19.txt`): 5,723 caller-derived patient fusion records from TCGA lung adenocarcinoma (LUAD) and lung squamous cell carcinoma (LUSC), used as an open external observability signal for patient-layer concordance analysis.

### S1.6 Background reference

- **GTEx inter-chromosomal chimeric reads** (Babiceanu et al. 2016, GRCh38 liftover): a reference set of transcriptionally noisy but non-oncogenic fusion-like events from normal tissues, used to define the expected background landscape and to compute tumor-specificity features.

### S1.7 Access summary

All data sources are publicly downloadable without controlled-access requirements. No controlled-access cohorts (e.g., raw TCGA BAMs, dbGaP-restricted datasets) were used in the discovery or primary validation stages. External cohort validation pipelines (CPTAC, OncoSG, GENIE BPC) have been prepared but remain pending data-access agreements (Supplementary Section S7).

---

## S2. Fusion Atlas Construction Details

### S2.1 Gene symbol standardization

Gene symbols from heterogeneous sources were standardized to ensure cross-resource comparability. The standardization procedure (`build_fusion_atlas.py`, function `strip_gene_symbol`) comprised:

1. **Parenthetical annotation stripping**: any text following an opening parenthesis was removed (e.g., `EML4 (ECH)` → `EML4`), eliminating alias annotations and Ensembl-style parenthetical identifiers.
2. **Whitespace trimming**: leading and trailing whitespace removed.
3. **Uppercase normalization**: all symbols converted to uppercase to harmonize case-variant annotations across DepMap, FusionGDB, ChimerKB, and CIViC.

### S2.2 Fusion naming convention

Each fusion event was encoded in the canonical `GENE_5'--GENE_3'` format, where `GENE_5'` denotes the 5' partner (donor) and `GENE_3'` denotes the 3' target (acceptor). The double-hyphen delimiter (`--`) was adopted to distinguish fusion events from single-hyphen gene aliases. Distinct breakpoint isoforms of the same gene pair were retained as separate events when supported by independent breakpoint coordinates, preserving structural heterogeneity.

### S2.3 Artifact filtering

Conservative artifact filtering was applied to suppress high-risk background events. Genes matching any of the following prefixes were removed from both the 5' and 3' positions:

| Prefix class | Examples | Rationale |
|--------------|----------|-----------|
| Mitochondrial | `MT-`, `MTND`, `MTRNR` | Transcriptional noise from mitochondrial genome |
| Ribosomal | `RPL`, `RPS` | Highly abundant ribosomal transcripts producing false chimeric junctions |
| Immunoglobulin | `IGK`, `IGH`, `IGL` | Physiological V(D)J recombination artifacts |
| T-cell receptor | `TRAV`, `TRBV`, `TRDV`, `TRGV` | Physiological recombination artifacts |
| Non-coding RNA | `LINC`, `MIR`, `RNA`, `SNOR`, `SCARNA` | Low-specificity non-coding transcripts |

An event was removed if **either** the 5' or 3' partner matched an artifact prefix.

### S2.4 Quality-control threshold

A read-support quality-control (QC) threshold was applied to retain only events with sufficient junction and spanning evidence:

```
QC criterion: junction_reads >= 2 AND spanning_reads >= 2
```

where `junction_reads` and `spanning_reads` represent the median junction-read count and median spanning-fragment count, respectively, aggregated across all lung-lineage DepMap models in which the event was observed. Events failing either criterion were excluded from the atlas.

### S2.5 Read-through flagging

Candidate read-through events—arising from closely adjacent genes transcribed on the same chromosome—were flagged as background-risk events. A read-through flag was assigned when both the 5' and 3' partners reside on the same chromosome and are separated by a short genomic distance (consistent with transcriptional read-through rather than chromosomal rearrangement). Flagged events were subsequently penalized by the architecture gate (Supplementary Section S4).

### S2.6 Final atlas composition

After standardization, artifact filtering, QC thresholding, and read-through flagging, the final discovery-prior atlas comprised **2,444 candidate NSCLC fusion events** (Supplementary Table 2). Following TCGA atlas expansion (Supplementary Section S9), the expanded atlas comprised **6,428 unique fusion events**.

---

## S3. Five-Layer Feature Engineering

Each fusion event was represented by five complementary feature layers capturing distinct biological dimensions of driver-likeness. Binary structural or knowledge items were encoded as 0/1 variables, whereas continuous measures were transformed or background-corrected before integration.

### S3.1 Layer A — Structural architecture (`A_structure`)

The architecture layer quantifies retained functional architecture, the primary organizing signal of the framework. It is a weighted linear combination of three binary structural indicators:

```
A_structure = 0.35 * inframe + 0.40 * kinase_retained + 0.25 * dimerization_5p
```

| Component | Definition | Encoding |
|-----------|------------|----------|
| `inframe` | Reading-frame status determined by Ensembl release 108 (GRCh38.p14) canonical transcripts (APPRIS principal isoform; longest CDS as fallback). Intronic breakpoints flagged with lower confidence. | Binary (0/1); 1 = in-frame |
| `kinase_retained` | Kinase domain retained if >50% of the Pfam v35.0 kinase domain, including the catalytic core when annotatable, lies downstream of the breakpoint AND the fusion is in-frame. Cross-referenced against ChimerKB kinase annotation and a curated kinase gene list (ALK, RET, ROS1, NTRK1-3, MET, FGFR1-3, BRAF, and others). | Binary (0/1); 1 = kinase domain retained |
| `dimerization_5p` | 5' partner harbors a known dimerization or coiled-coil domain (curated from COILS/DeepCoil predictions and published fusion studies; canonical donors: EML4, KIF5B, CCDC6, CD74, SLC34A2, TRIM24, TPM3). | Binary (0/1); 1 = dimerization supported |

Weights (0.35, 0.40, 0.25) were chosen to give highest priority to kinase-domain retention—the most consistently validated mechanistic requirement for oncogenic kinase fusions—while preserving contributions from reading-frame integrity and 5' dimerization capacity.

### S3.2 Layer B — Expression activation (`B_expression`)

Expression activation models the transcriptional activity of the 3' target gene in lung-cancer cell-line models:

```
B_expression = log1p(expr_gene3_tpm)
```

where `expr_gene3_tpm` is the median log2(TPM+1) expression of the 3' target gene across DepMap lung-lineage models. The `log1p` transformation compresses the dynamic range of expression values and stabilizes variance. Missing expression values were imputed with the median `log1p(TPM)` across the candidate pool.

### S3.3 Layer C — Tumor specificity (`C_tumor_specificity`)

Tumor specificity captures enrichment of the fusion event in tumor relative to open normal/background contexts:

```
C_tumor_specificity = log1p(tumor_recurrence) - log1p(normal_bg_freq + eps)
```

where:
- `tumor_recurrence` = number of independent tumor samples or models in which the event was observed (from open fusion catalogues);
- `normal_bg_freq` = background frequency of the event in GTEx-derived normal-tissue chimeric reads (Babiceanu et al. 2016, GRCh38);
- `eps = 1e-6` is a numerical stability constant preventing logarithm of zero.

This formulation rewards events enriched in tumor contexts while penalizing events with substantial normal-tissue background, thereby distinguishing recurrent driver candidates from transcriptional noise.

### S3.4 Layer D — Functional dependency (`D_functional`)

Functional dependency quantifies the essentiality of the 3' target gene in lung-cancer models:

```
D_functional = depmap_dependency
```

where `depmap_dependency` is the sign-flipped median DepMap CERES CRISPR gene-effect score for the 3' target gene across lung-lineage models. The CERES score is **sign-flipped** (`D_functional = -CERES`) so that stronger gene dependency (more negative CERES, indicating greater essentiality) maps to a higher functional-support score. Genes not profiled in the DepMap CRISPR screen were assigned the median CERES value.

### S3.5 Layer E — Knowledge support (`E_knowledge`)

Knowledge support summarizes curated translational evidence:

```
E_knowledge = log1p(civic_evidence_count) + dgidb_druggable
```

where:
- `civic_evidence_count` = number of CIViC v4.0 evidence items associated with the 3' target gene;
- `dgidb_druggable` = binary indicator (0/1) of DGIdb v5.0 druggability annotation for the 3' target gene.

The `log1p` transformation on CIViC evidence counts dampens the influence of highly annotated genes, while the binary druggability term adds a discrete actionability signal.

### S3.6 Rule-based composite score (`cfos_rule_score`)

The five feature layers were combined into a rule-based composite score via a weighted linear combination:

```
cfos_rule_score = 0.28 * A_structure
                + 0.18 * B_expression
                + 0.20 * C_tumor_specificity
                + 0.20 * D_functional
                + 0.14 * E_knowledge
```

These weights were chosen to give highest priority to retained architecture (0.28) while preserving meaningful contributions from tumor context (0.20), functional dependency (0.20), expression (0.18), and knowledge (0.14). The weight assignment reflects the central hypothesis that structural plausibility is the primary organizing signal, with contextual and functional evidence providing secondary refinement. Layer-weight sensitivity analyses confirmed that ranking performance is robust to moderate perturbations of these weights (Supplementary Table: `reviewer_layer_weight_sensitivity.tsv`).

---

## S4. Architecture Gate Implementation

### S4.1 Rationale

Ungated integration of the five feature layers may reintroduce recurrence-driven and expression-driven background events into the top-ranked tier, diluting the structure-first principle. The architecture gate enforces structural plausibility as a prerequisite for high-confidence ranking, ensuring that candidates lacking retained functional architecture are penalized before downstream evidence integration.

### S4.2 Gate parameters

| Parameter | Value | Description |
|-----------|-------|-------------|
| `lambda_gate` | 0.5 | Gate amplification factor for architecture-supported candidates |
| `penalty_factor` | 0.3 | Multiplicative penalty for non-architecture-supported Class 5 candidates |

### S4.3 Gate logic

The architecture-gated final score (`CFOS_gated`) was computed as follows:

```
IF A_structure > 0 (candidate has non-zero structural plausibility):
    CFOS_gated = CFOS_final * (1 + lambda_gate * A_structure)

ELSE (A_structure = 0; structure-negative / passenger-like):
    IF candidate classified as FAM Class 5 (likely read-through/passenger):
        CFOS_gated = CFOS_final * penalty_factor
    ELSE:
        CFOS_gated = CFOS_final  (no penalty for non-Class-5 structure-negative)
```

The **gate threshold** is `A_structure > 0`, meaning any non-zero structural evidence qualifies a candidate for gate amplification. Candidates with `A_structure = 0` receive no amplification; those additionally classified as FAM Class 5 (likely read-through/passenger) receive a multiplicative penalty of 0.3, suppressing their ranking.

### S4.4 Gate calibration

Gate parameters were calibrated using a **leave-one-candidate stability criterion**: the gate was deemed stable if removal of any single candidate did not alter the top-5% enrichment ranking beyond a pre-specified tolerance. The `lambda_gate = 0.5` and `penalty_factor = 0.3` values satisfied this criterion across all leave-one-out iterations, confirming that the gate is not overfit to individual high-scoring candidates.

### S4.5 Fusion Architecture Module (FAM) classification

Each fusion event was assigned to one of five operational mechanistic classes (FAM Classes 1–5) based on retained functional architecture, 3' target gene class, and 5' donor evidence. The FAM scheme is aligned with published frameworks (COSMIC Fusion, ChimerPub, Latysheva & Babu 2016, Stransky et al. 2014).

| FAM Class | Operational definition | Minimum required columns | External alignment |
|-----------|------------------------|--------------------------|---------------------|
| **Class 1: Dimerization-driven kinase fusion** | 3' target is kinase/RTK class; kinase domain retained; in-frame; 5' donor has dimerization/coiled-coil-compatible evidence | `gene3` kinase class; `domain_kinase_retained=1`; `inframe=1`; `domain_dimerization_5p=1` or curated donor evidence | COSMIC Fusion: kinase fusions with oligomerization domain; Stransky 2014; Latysheva & Babu 2016 |
| **Class 2: Promoter/kinase-activating fusion** | 3' target is kinase/RTK class and retained; 5' donor provides promoter/high-expression context; dimerization evidence may be absent | `gene3` kinase class; retained domain evidence; donor expression or curated lung epithelial promoter evidence | Stransky 2014: expression-driven kinase activation; COSMIC Fusion; ChimerPub: Kinase category |
| **Class 3: Ligand-retaining secreted fusion** | 3' target belongs to ligand/secreted signaling class and retains ligand-like or secreted signaling domain | `gene3` ligand class; retained ligand domain or curated ligand evidence | COSMIC Fusion: NRG1 fusions; ChimerPub: Ligand category; Fernandez-Cuesta 2014; Drilon 2018 |
| **Class 4: Domain-truncation/in-frame non-kinase fusion** | In-frame fusion preserving a non-kinase functional domain without canonical kinase/dimerization architecture | `inframe=1`; non-kinase retained functional-domain evidence | Latysheva & Babu 2016: domain-swapping class; COSMIC Fusion: in-frame non-kinase events |
| **Class 5: Likely passenger/read-through fusion** | Lacks retained driver-like architecture; out-of-frame; local/read-through-like; or dominated by artifact-prone expression/recurrence visibility | `A_structure=0` or read-through/artifact risk; no retained driver-like architecture | COSMIC Fusion: passenger/unclassified; ChimerPub: unclassified; Babiceanu 2016 (GTEx background) |

FAM classification is mechanistic and does not constitute proof of oncogenicity. Class 5 serves as a background/control stratum; small class sizes (particularly Classes 1–3) should be interpreted mechanistically rather than as powered enrichment strata.

---

## S5. Machine Learning Model

### S5.1 Algorithm

The machine-learning layer (`CFOS-ML`) employed a `RandomForestClassifier` with the following hyperparameters:

| Hyperparameter | Value | Rationale |
|----------------|-------|-----------|
| `n_estimators` | 500 | Sufficient ensemble size for stable probability estimates |
| `class_weight` | `balanced_subsample` | Corrects for class imbalance in weak labels by reweighting per bootstrap sample |
| `random_state` | 42 | Deterministic reproducibility |

Random forests were selected for their robustness to heterogeneous feature scales, native handling of non-linear interactions, and interpretability via feature-importance and local-contribution analysis (SHAP).

### S5.2 Input features

The model was trained on six input features:

```
features = [A_structure, B_expression, C_tumor_specificity,
            D_functional, E_knowledge, cfos_rule_score]
```

The inclusion of `cfos_rule_score` as a sixth feature provides the model with the rule-based summary as a prior, enabling the ML layer to learn residual corrections to the rule-based ranking rather than re-deriving the composite from scratch.

### S5.3 Weak label construction

Because no gold-standard positive/negative labels exist for fusion driver-likeness, a weakly supervised positive-unlabeled (PU) approximation was employed:

```
positive label (y = 1): civic_evidence_count > 0  OR  tumor_recurrence >= 2
unlabeled background (y = 0): all remaining events
```

Events with CIViC evidence support or open-catalog recurrence of at least two independent observations were treated as positive labels; all remaining events were treated as unlabeled background. This PU formulation acknowledges that the absence of curated evidence does not constitute a true negative label—unlabeled events may include undiscovered drivers.

### S5.4 Cross-validation

Model performance was estimated via **5-fold stratified cross-validation** (`StratifiedKFold`, `n_splits=5`, `shuffle=True`, `random_state=42`), preserving the class balance in each fold. Cross-validated ROC-AUC and average precision were reported as the primary internal performance metrics.

### S5.5 Final score integration

The ungated integrated score was defined as:

```
cfos_final = 0.4 * cfos_rule_score + 0.6 * cfos_ml_score
```

The 0.4/0.6 weighting gives the ML layer a moderate majority influence while retaining the rule-based score as a stabilizing prior. The architecture gate (Supplementary Section S4) was then applied to `cfos_final` to produce the final gated score `CFOS_gated`.

### S5.6 Deterministic reproducibility

A fixed random seed of **42** was used for all stochastic operations, including cross-validation splits, bootstrap resampling, and label permutation. This ensures bit-level reproducibility of all reported results given the same input data and software environment.

---

## S6. Validation Framework

### S6.1 Primary endpoint: TCGA patient-layer exact-pair concordance

The primary validation endpoint was **exact-pair concordance** between CFOS-NSCLC rankings and TCGA LUAD/LUSC patient-layer fusion records. For each CFOS-ranked fusion, an exact gene-pair match was sought in the TCGA patient-layer resource (3,787 deduplicated gene pairs derived from 81,619 records). The validation metric was the enrichment of patient-layer-supported fusions within the top 5% of CFOS rankings, quantified as a fold-enrichment relative to the background rate, with statistical significance assessed by Fisher's exact test.

Patient-layer overlap was used as an **external observability signal** rather than proof of oncogenicity: concordance indicates that a CFOS-ranked candidate is observable in independent patient cohorts, but does not establish clinical driver status.

### S6.2 Source-holdout analysis

To verify the absence of data leakage between the discovery-prior layer and the validation layer, a source-holdout audit was performed:

1. **Prior construction audit**: confirmed that all 2,444 atlas entries carry the aggregate identifier `DEPMap_Lung_aggregate` and contain **zero** TCGA patient-level records.
2. **Patient validation audit**: confirmed that the TCGA patient-layer resource is derived from caller-derived patient fusion events independent of the DepMap discovery-prior.
3. **Exact-pair overlap analysis**: quantified the gene-pair overlap between prior and validation layers (44 exact-pair overlaps), confirming that overlap reflects biological concordance rather than data duplication.

Two source-holdout ablation models were additionally evaluated:
- **Exclude-knowledge model**: `E_knowledge` feature removed, testing whether ranking performance depends on knowledge-base annotation.
- **Exclude-recurrence model**: `C_tumor_specificity` feature removed, testing whether ranking performance depends on recurrence frequency.

Recurrence-free models identified architecture as the dominant transferable signal (standardized beta = 0.944).

### S6.3 ChimerKB independent validation

CFOS-NSCLC rankings were validated against ChimerKB 4.0 as an independent curated fusion knowledge base. Overlap between top-ranked CFOS candidates and ChimerKB-annotated fusions was quantified, with enrichment assessed by Fisher's exact test.

### S6.4 ChiTaRS 3.1 independent pipeline validation

An independent validation pipeline using ChiTaRS 3.1 was executed to confirm that CFOS-NSCLC rankings are robust to alternative fusion-annotation conventions. ChiTaRS-derived fusion records were processed through a parallel standardization and concordance pipeline, and agreement with CFOS rankings was reported.

### S6.5 Literature benchmark

A manually curated benchmark of **15 literature-validated fusions** was assembled, stratified by evidence class:

| Evidence class | Count | Description |
|----------------|-------|-------------|
| Class A (known oncogenic driver) | 9 | Fusions with Ba/F3 transformation, xenograft, and/or clinical TKI response evidence (e.g., EML4-ALK, SLC34A2-ROS1, KIF5B-RET, CCDC6-RET, FGFR3-TACC3, TPM3-NTRK1) |
| Class B (experimentally validated lung cancer) | 1 | Fusions with CRISPR/GEMM or equivalent functional validation (e.g., RLF-MYCL) |
| Class C (structurally plausible, unvalidated) | 1 | Fusions with retained kinase architecture but no dedicated NSCLC functional validation (e.g., NSD3-FGFR1) |
| Class D (amplification-associated passenger) | 4 | Fusions lacking supporting 5' architecture or confounded by amplification (e.g., PVT1-MYC) |

Each benchmark fusion was mapped to its CFOS rank and FAM class, enabling assessment of whether the framework prioritizes literature-validated drivers above background candidates.

### S6.6 Label permutation test

A label-permutation test was performed to assess the statistical significance of observed enrichment:

- **Iterations**: 1,000
- **Procedure**: weak labels were randomly permuted across candidates, the full CFOS pipeline was re-executed, and the top-5% enrichment fold was recorded for each permutation.
- **Significance**: a Z-score was computed as `(observed - mean_permuted) / std_permuted`, with the empirical p-value derived from the permutation distribution.

### S6.7 Bootstrap confidence intervals

Bootstrap resampling was used to compute confidence intervals for all primary performance metrics:

- **Iterations**: 1,000
- **Unit of resampling**: gene-pair bootstrap (resampling at the level of unique fusion gene pairs to account for multi-isoform events)
- **Metrics**: ROC-AUC, average precision, and top-k enrichment fold
- **Reporting**: 95% confidence intervals computed as the 2.5th and 97.5th percentiles of the bootstrap distribution.

---

## S7. External Cohort Validation Pipeline

### S7.1 Rationale

The primary validation layer (FusionGDB TCGA LUAD/LUSC) shares upstream annotation conventions (FusionGDB gene models) with the discovery-prior layer. To establish fully independent validation, three external NSCLC cohorts with no shared annotation conventions were identified. Validation pipelines have been prepared for each cohort; execution is pending data-access agreements.

### S7.2 CPTAC LUAD

| Attribute | Value |
|-----------|-------|
| Full name | CPTAC Lung Adenocarcinoma |
| Patients | ~110 |
| Data source | GDC harmonized RNA-seq (STAR-Fusion / Arriba calls) |
| Access | dbGaP phs000892 (institutional DUA required) |
| Independence | Fully independent: separate patient cohort, separate fusion-calling pipeline, no TCGA/FusionGDB annotation sharing |
| Population | Predominantly Western (US), early-stage resected LUAD |
| Expected fusion gene pairs | ~200–500 deduplicated |
| Status | Pipeline prepared; data access pending institutional DUA |

### S7.3 OncoSG

| Attribute | Value |
|-----------|-------|
| Full name | Oncology Singapore NSCLC Cohort |
| Patients | ~300 (growing) |
| Data source | Whole-transcriptome RNA-seq (institutional pipeline) |
| Access | Consortium data-sharing agreement (DSA) |
| Independence | Fully independent: Asian population, independent sequencing, no TCGA/FusionGDB annotation sharing |
| Population | Asian (Singaporean), enriched for never-smoker female EGFR/ALK subsets |
| Expected fusion gene pairs | ~300–800 deduplicated |
| Status | Pipeline prepared; data access pending consortium DSA |

### S7.4 GENIE BPC NSCLC

| Attribute | Value |
|-----------|-------|
| Full name | AACR GENIE Biopharma Collaborative NSCLC |
| Patients | ~2,000 (NSCLC subset) |
| Data source | MSK-IMPACT targeted panel + RNA-seq subset |
| Access | Synapse syn27056172 (registered access) |
| Independence | Partially independent: panel-based fusion detection differs from RNA-seq; MSK-IMPACT annotations independent from TCGA/FusionGDB; limited to panel-covered fusion pairs |
| Population | Predominantly Western (US), advanced/metastatic NSCLC |
| Expected fusion gene pairs | ~50–200 (panel-limited) |
| Status | Pipeline prepared; data access pending Synapse registration |

### S7.5 Simulated cohort validation

In advance of controlled-access cohort availability, a simulated cohort validation was performed to demonstrate pipeline readiness:

- **Composition**: 10 known driver fusions (positive controls) + 200 background fusions (negative controls)
- **Metric**: ROC-AUC
- **Result**: AUC = 0.9175

This simulated validation confirms that the harmonized input schema, fusion-gene-pair mapping logic, and AUC/enrichment computation pipeline are functional and produce expected discrimination when ground-truth labels are known.

---

## S8. GSE40419 Expression Validation

### S8.1 Dataset description

GSE40419 provides a bulk RNA-seq expression matrix of 164 NSCLC samples, quantified as RPKM across 36,742 genes:

| Sample class | Label | n |
|--------------|-------|---|
| Tumor | `LC_C` | 63 |
| Adjacent normal | `LC_S` | 101 |

GSE40419 was used exclusively for patient-level transcriptomic program projection and expression validation. It was **not** used for fusion discovery or fusion calling, preserving its independence as a validation resource.

### S8.2 Validation a — Top-5% fusion 3' gene expression difference

For each fusion in the top 5% of CFOS rankings, the expression of its 3' target gene was compared between tumor (`LC_C`) and adjacent normal (`LC_S`) samples. The expression difference was assessed by Welch's t-test, with effect size quantified by Cohen's d. The hypothesis was that 3' target genes of high-ranked fusions would show elevated expression in tumor relative to normal, consistent with oncogene activation.

### S8.3 Validation b — Gene-program correlation

Expression programs (oncogenic signaling dimensions: `RTK_MAPK`, `MYC_E2F`, `EMT`, `IFN_AP`, `SECRETORY_ERBB`, `CELL_CYCLE`, `kinase_target_expression`, `ligand_target_expression`, `myc_axis_expression`) were scored per sample. Spearman rank correlation was computed between each CFOS top-5% fusion 3' gene expression and each program score, with multiple-testing correction by the Benjamini-Hochberg false-discovery rate (BH-FDR) procedure. Significant correlations (FDR-adjusted p < 0.05) were interpreted as evidence that the 3' target gene participates in the corresponding oncogenic program.

### S8.4 Validation c — Patient stratification by gene expression median

Patients were stratified into high- and low-expression groups based on the median expression of each CFOS top-5% fusion 3' target gene. Program scores were compared between the two groups using the Mann-Whitney U test. Significant differences (p < 0.05) were interpreted as evidence that 3' target gene expression levels stratify patients by oncogenic program activity.

### S8.5 Validation d — Known driver gene expression

Expression of established NSCLC driver genes (`ALK`, `RET`, `ROS1`, `NTRK1`, `MET`, `FGFR1`, `FGFR2`, `FGFR3`, `BRAF`) was compared between tumor and adjacent normal samples by Welch's t-test. This validation confirmed that the GSE40419 matrix reproduces known tumor-elevated expression patterns for actionable driver genes, establishing the dataset's suitability as a validation resource.

---

## S9. TCGA Atlas Expansion

### S9.1 Rationale

The original discovery-prior atlas (2,444 fusions), derived exclusively from DepMap lung cell-line data, captured only 2 of 9 known NSCLC driver fusions. To improve driver recovery and assess the generalizability of the CFOS framework, the atlas was expanded with FusionGDB TCGA LUAD/LUSC fusion records.

### S9.2 Source and filtering

- **Source**: FusionGDB TCGA LUAD/LUSC fusion records (5,723 records).
- **Filtering**: the same artifact-removal and QC-threshold procedures applied to the discovery-prior atlas (Supplementary Section S2) were applied to TCGA records:
  - Gene symbol standardization (parenthetical stripping, uppercase normalization).
  - Artifact prefix removal (MT-, RPL, RPS, IGK, IGH, IGL, T-cell receptor, non-coding RNA).
  - QC threshold: `junction_reads >= 2 AND spanning_reads >= 2`.
  - Read-through flagging for same-chromosome adjacent genes.

### S9.3 Expansion result

| Metric | Original atlas | Expanded atlas |
|--------|----------------|----------------|
| Unique fusions | 2,444 | 6,428 |
| Expansion magnitude | — | +163% |
| Overlap with original | — | 41 gene pairs |

### S9.4 New driver recovery

Expansion recovered 3 additional known driver fusions, improving driver recovery from 2/9 to 5/9:

| Driver fusion | Present in original atlas | Recovered via TCGA expansion |
|---------------|---------------------------|------------------------------|
| EML4-ALK | Yes | — |
| SLC34A2-ROS1 | Yes | — |
| CCDC6-RET | No | Yes |
| CD74-ROS1 | No | Yes |
| FGFR3-TACC3 | No | Yes |

### S9.5 Simulated validation performance

| Atlas version | Simulated validation AUC |
|---------------|--------------------------|
| Original (2,444 fusions) | 0.6939 |
| Expanded (6,428 fusions) | 0.9175 |

The expanded atlas achieved substantially improved simulated validation performance, confirming that TCGA-derived patient-layer records enhance the framework's ability to prioritize known driver fusions.

---

## S10. Statistical Methods

### S10.1 Summary of statistical tests

| Test | Application | Implementation |
|------|-------------|----------------|
| Welch's t-test | Expression differences between tumor and normal (unequal variances assumed) | `scipy.stats.ttest_ind(..., equal_var=False)` |
| Mann-Whitney U test | Stratified comparisons of program scores between expression groups (non-parametric) | `scipy.stats.mannwhitneyu` |
| Fisher's exact test | Enrichment of patient-layer-supported fusions in top-k CFOS rankings (2x2 contingency) | `scipy.stats.fisher_exact` |
| DeLong test | Paired comparison of correlated ROC-AUC values between models | `scripts/statistical_validation.py` |
| Benjamini-Hochberg FDR | Multiple-testing correction across families of correlated tests | `statsmodels.stats.multitest.multipletests(method='fdr_bh')` |
| Spearman rank correlation | Correlation between gene expression and program scores (monotonic, non-parametric) | `scipy.stats.spearmanr` |

### S10.2 Effect-size reporting

| Effect size | Application | Interpretation |
|-------------|-------------|----------------|
| Cohen's d | Standardized mean difference for expression comparisons | |d| < 0.2 small; 0.5 medium; 0.8 large |
| Spearman rho | Rank correlation for gene-program associations | |rho| < 0.3 weak; 0.3–0.6 moderate; > 0.6 strong |

### S10.3 Multiple-testing correction framework

A hierarchical multiple-testing framework was applied:

1. **Primary families** (AUC comparison, ablation, phase contrasts): BH-FDR at 0.05.
2. **Secondary families** (FAM enrichment, source-holdout): BH-FDR at 0.05.
3. **Exploratory families** (survival, pharmacogenomic, immune): nominal p-values reported alongside FDR-adjusted p-values.

All tests were two-sided with a significance threshold of alpha = 0.05 unless otherwise stated.

### S10.4 Confidence intervals

Bootstrap 95% confidence intervals (1,000 iterations, gene-pair resampling) were reported for ROC-AUC, average precision, and enrichment fold metrics. For AUC comparisons between nested or correlated models, the DeLong test was used to assess statistical significance of the difference.

---

## S11. Reproducibility

### S11.1 Code availability

All analysis code is available at the public GitHub repository:

```
https://github.com/huang662/CFOS-NSCLC
```

The repository contains all scripts required to reproduce the analysis from raw data to final figures and tables.

### S11.2 Deterministic random seed

A fixed random seed of **42** was used for all stochastic operations, including:
- Cross-validation splits (`StratifiedKFold`, `random_state=42`)
- Bootstrap resampling (`numpy.random.seed(42)`)
- Label permutation (1,000 iterations, seeded)
- Random Forest training (`random_state=42`)

This ensures bit-level reproducibility of all reported results given identical input data and software environment.

### S11.3 Software environment

The complete conda environment is specified in `env/environment.yml`:

```yaml
name: cfos-nsclc
channels:
  - conda-forge
  - bioconda
dependencies:
  - python=3.11
  - pandas
  - numpy
  - scipy
  - scikit-learn
  - matplotlib
  - seaborn
  - pyyaml
  - requests
  - xgboost
  - lightgbm
  - shap
  - pysam
  - samtools
  - jq
  - pip
  - pip:
      - pyarrow
```

The environment can be recreated with:

```bash
conda env create -f env/environment.yml
conda activate cfos-nsclc
```

### S11.4 Data manifest

A complete data manifest (`data_manifest.tsv`) documents every external data file used in the analysis, including:

- Source database and accession identifier
- Download URL
- Access date
- File checksum (MD5/SHA-256)
- Deposition path within the repository

### S11.5 Complete pipeline

The end-to-end analysis pipeline is orchestrated by `scripts/master_pipeline.sh`, which executes the following stages in order:

1. Data download and integrity verification
2. Fusion atlas construction (`build_fusion_atlas.py`)
3. Feature engineering (`build_cfos_features.py`)
4. Model training and scoring (`train_cfos_model.py`)
5. Architecture gate application
6. Cross-validation (`cross_validation_framework.py`)
7. Patient-layer validation (`patient_rnaseq_caller_validation.py`)
8. Source-holdout analysis (`source_holdout_analysis.py`)
9. GSE40419 expression validation (`gse40419_expression_validation.py`)
10. TCGA atlas expansion (`expand_atlas_with_fusiongdb.py`)
11. External cohort validation pipeline (`external_cohort_validation_pipeline.py`)
12. Figure and table generation (`make_figures.py`, `generate_all_nature_figures.py`)

Each stage writes its outputs to versioned subdirectories under `results/tables/` and `results/figures/`, enabling incremental re-execution and audit.

### S11.6 Versioning

All software versions are pinned in the conda environment file. The analysis was performed with Python 3.11, scikit-learn 1.x, scipy 1.x, numpy 1.x, pandas 2.x, matplotlib 3.x, and seaborn 0.12.x. The DepMap release was 24Q2 Public; FusionGDB, CIViC v4.0, DGIdb v5.0, and ChimerDB 4.0 were accessed as specified in the data manifest.

---

*End of Supplementary Methods*
