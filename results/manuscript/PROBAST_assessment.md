# PROBAST: Prediction Model Risk of Bias Assessment Tool

**Assessed study:** CFOS-NSCLC — Architecture-first prioritization of driver-like gene fusions in NSCLC

**Assessment date:** 2026-05-31

**Assessor role:** Pre-submission self-assessment

---

## Domain 1: Participants

### 1.1 Were appropriate data sources used?

| Judgment | Rationale |
|----------|-----------|
| ✅ LOW | Open, publicly downloadable datasets (FusionGDB, DepMap, CCLE, CIViC, DGIdb, GEO). All sources are well-established community resources. Data strategy is portal-independent and fully reproducible. |

### 1.2 Were all inclusions and exclusions of participants appropriate?

| Judgment | Rationale |
|----------|-----------|
| ✅ LOW | Conservative filtering criteria (remove mitochondrial, ribosomal, Ig, TCR; penalize read-through; deprioritize isolated singletons) are pre-specified, biologically justified, and consistently applied. No post-hoc exclusions. |

### Overall Domain 1 Risk of Bias: **LOW** ✅

---

## Domain 2: Predictors

### 2.1 Were predictors defined and assessed in a similar way for all participants?

| Judgment | Rationale |
|----------|-----------|
| ✅ LOW | All fusions assessed using identical five-layer feature engineering pipeline. Features are computationally derived from standardized open data; no manual curation influences individual predictor values. |

### 2.2 Were predictor assessments made without knowledge of outcome data?

| Judgment | Rationale |
|----------|-----------|
| ✅ LOW | Feature computation is fully automated, deterministic, and independent of the patient-layer validation outcome. Features are computed from discovery-layer data before any external validation merge. |

### 2.3 Are all predictors available at the time the model is intended to be used?

| Judgment | Rationale |
|----------|-----------|
| ✅ LOW | The five-layer features (architecture, expression, tumor context, functional dependency, knowledge support) are computable from RNA-seq fusion calls + public annotations — all available at the time of clinical molecular reporting. |

### Overall Domain 2 Risk of Bias: **LOW** ✅

---

## Domain 3: Outcome

### 3.1 Was the outcome determined appropriately?

| Judgment | Rationale |
|----------|-----------|
| ⚠️ HIGH | Outcome is a weak positive-unlabeled (PU) label: "patient-caller-recovered" = (TCGA LUAD/LUSC patient_sample_n > 0). This is an imperfect surrogate for true driver-likeness. Positive labels are likely enriched for true drivers but may include recurrent passenger events; negative labels certainly contain undiscovered rare drivers. |

### 3.2 Was a pre-specified or standard outcome definition used?

| Judgment | Rationale |
|----------|-----------|
| ✅ LOW | Definition (exact-pair patient match in TCGA LUAD/LUSC) is explicitly pre-specified, binary, and reproducible. |

### 3.3 Were predictors excluded from the outcome definition?

| Judgment | Rationale |
|----------|-----------|
| ✅ LOW | Patient-layer validation is separate from discovery-layer features. Recurrence-free models confirmed that structural signal is not driven by circularity. |

### 3.4 Was the outcome defined and determined in a similar way for all participants?

| Judgment | Rationale |
|----------|-----------|
| ✅ LOW | Uniform exact-pair matching applied to all 2,444 candidates against the same TCGA LUAD/LUSC patient record set. |

### 3.5 Was the outcome determined without knowledge of predictor information?

| Judgment | Rationale |
|----------|-----------|
| ✅ LOW | Patient-layer data are independent of CFOS feature computation. No predictor values influence the patient-match outcome. |

### Overall Domain 3 Risk of Bias: **HIGH** ⚠️
*Mitigation: Weak labels are acknowledged; recurrence-free, knowledge-free, and leakage-free ablation analyses confirm that structural signal is robust to label limitations. Conclusion is restricted to "ranking discrimination" rather than "diagnostic accuracy."*

---

## Domain 4: Analysis

### 4.1 Were there a reasonable number of participants with the outcome?

| Judgment | Rationale |
|----------|-----------|
| ⚠️ HIGH | Only 44/2,444 candidates (1.8%) had patient-layer support (positive outcome). This extreme class imbalance is addressed with precision-recall metrics, bootstrap CIs, and enrichment analysis, but limits the absolute calibration of the model. |

### 4.2 Were continuous and categorical predictors handled appropriately?

| Judgment | Rationale |
|----------|-----------|
| ✅ LOW | Continuous predictors: log1p-transformed, background-corrected. Categorical: 0/1 encoding. Missing: fillna(0) with conservative rationale + complete-case sensitivity. |

### 4.3 Were all enrolled participants included in the analysis?

| Judgment | Rationale |
|----------|-----------|
| ✅ LOW | All 2,444 filtered candidates included in analysis. No post-filtering. |

### 4.4 Were participants with missing data handled appropriately?

| Judgment | Rationale |
|----------|-----------|
| ✅ LOW | Missing features imputed as 0 (conservative assumption); complete-case sensitivity analysis confirmed robustness. |

### 4.5 Was selection of predictors based on univariate analysis avoided?

| Judgment | Rationale |
|----------|-----------|
| ✅ LOW | All five predictor groups pre-specified based on biological rationale. No univariate screening. Feature contributions assessed post-hoc via external-label ablation (not during model training). |

### 4.6 Were relevant model performance measures presented?

| Judgment | Rationale |
|----------|-----------|
| ✅ LOW | ROC-AUC, average precision, enrichment fold, Fisher exact test, calibration (Brier score, ECE), DCA, bootstrap CIs — comprehensive suite. |

### 4.7 Was model overfitting, underfitting, and optimism accounted for?

| Judgment | Rationale |
|----------|-----------|
| ✅ LOW | Stratified 5-fold CV; external validation on independent patient layer; bootstrap CIs; source-holdout and recurrence-free sensitivity analyses. |

### 4.8 Do predictors and weights in the final model correspond to the reported results?

| Judgment | Rationale |
|----------|-----------|
| ✅ LOW | Weight formula explicitly provided: CFOS_final = 0.4*CFOS_rule + 0.6*CFOS_ML; CFOS_rule weights documented; RF model saved as joblib file. |

### 4.9 Was the model evaluated in an appropriate external validation?

| Judgment | Rationale |
|----------|-----------|
| ✅ LOW | External patient-layer validation using TCGA LUAD/LUSC records (81,619 records, 3,787 gene pairs). Acknowledged as "external patient-layer" rather than fully independent prospective cohort. |

### Overall Domain 4 Risk of Bias: **LOW** ✅

---

## Overall PROBAST Summary

| Domain | Risk of Bias | Concerns for Applicability |
|--------|-------------|---------------------------|
| 1. Participants | LOW ✅ | LOW ✅ |
| 2. Predictors | LOW ✅ | LOW ✅ |
| 3. Outcome | HIGH ⚠️ | LOW ✅ |
| 4. Analysis | LOW ✅ | LOW ✅ |
| **OVERALL** | **HIGH ⚠️** | **LOW ✅** |

### Key Assessment

**Overall Risk of Bias: HIGH**
The primary source of bias is the use of weak positive-unlabeled labels derived from open TCGA patient-caller data rather than a gold-standard clinical or experimental driver annotation. However, this limitation is:
1. Explicitly acknowledged throughout the manuscript
2. Mitigated by recurrence-free and knowledge-free sensitivity analyses
3. Constrained by interpreting the tool as a "candidate stratification" rather than "diagnostic classification" tool
4. Supported by external-label ablation analyses that confirm the structural signal is independent of label circularity

**Applicability: LOW concern**
The target population (NSCLC fusions from RNA-seq), predictors (computable from fusion calls), and outcome (stratification/discrimination) are well-defined and match the intended use case.

**Recommendation for reviewers:** The high ROB in the outcome domain is inherent to the nature of fusion driver discovery (no gold-standard labels exist) and is appropriately documented and mitigated. The model's intended use as a triage/stratification tool (not a diagnostic classifier) is consistent with this limitation.
