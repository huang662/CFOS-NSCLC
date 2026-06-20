# TRIPOD-AI Checklist: Artificial Intelligence–Based Prediction Model

**Study title:** Architecture-first prioritization of driver-like gene fusions in non-small cell lung cancer

**Type of prediction model study:** Type 2a (development + external validation using existing data; AI/ML-based)

**Date:** 2026-05-31

**TRIPOD-AI reference:** Collins GS, et al. TRIPOD+AI statement: updated reporting guidelines for clinical prediction models using regression or machine learning methods. BMJ 2024;385:e078378.

---

## Section A: Abstract

| # | Item | Page/Line | Response |
|---|------|-----------|----------|
| A1 | Title identifies model as AI/ML-based with target population and outcome | Title (L1) | ✅ "Architecture-first prioritization of driver-like gene fusions in non-small cell lung cancer" |
| A2 | Structured abstract: objectives, design, setting, data, AI methods, results | Abstract (L12–25) | ✅ Background/Methods/Results/Conclusions; reports 5-layer ML framework, AUC (0.8612), enrichment (13.66-fold) |

---

## Section B: Introduction

| # | Item | Page/Line | Response |
|---|------|-----------|----------|
| B1 | Medical context and rationale for AI/ML prediction model | Introduction (L26–36) | ✅ NSCLC fusion prioritization bottleneck; limitations of recurrence-based approaches |
| B2 | Study objectives including development and/or validation | Introduction (L36) | ✅ Explicit: development + external patient-layer validation |

---

## Section C: Methods — Data

| # | Item | Page/Line | Response |
|---|------|-----------|----------|
| C1 | Data sources, study design, and setting | Methods — Data strategy (L46–50) | ✅ FusionGDB, DepMap, CCLE, CIViC, DGIdb, GEO GSE40419; portal-independent download strategy |
| C2 | Eligibility criteria for participants (fusions) | Methods — Fusion atlas (L52–56) | ✅ Conservative filtering: removed mitochondrial/ribosomal/Ig/TCR; read-through penalized; isolated singletons deprioritized |
| C3 | Participant recruitment period | — | ⚠️ Open data; access dates in Supplementary Table 1 |
| C4 | Target population description | Introduction (L28–36) | ✅ NSCLC; LUAD and LUSC specifically for TCGA validation |

---

## Section D: Methods — Outcome

| # | Item | Page/Line | Response |
|---|------|-----------|----------|
| D1 | Outcome definition and measurement time | Methods — Patient-layer validation (L102–106) | ✅ Outcome: patient-caller-recovered (binary: exact-pair match in TCGA LUAD/LUSC patient fusion records) |
| D2 | Blinding of outcome assessment | — | ⚠️ Not applicable (retrospective open data); validation uses strict exact-pair matching to avoid information leakage |
| D3 | Outcome handling (censoring, competing risks) | — | N/A (binary classification outcome) |

---

## Section E: Methods — Predictors

| # | Item | Page/Line | Response |
|---|------|-----------|----------|
| E1 | Predictor definition and measurement timing | Methods — Feature engineering (L58–72) | ✅ Five-layer scheme: A_structure, B_expression, C_tumor_specificity, D_functional, E_knowledge; defined at candidate-fusion level |
| E2 | Missing predictor handling | Methods — Missing data (L146) | ✅ fillna(0) with conservative rationale; complete-case sensitivity analysis |
| E3 | Predictor selection (before modeling) | Methods — Feature engineering (L58–72) | ✅ Pre-defined 5-layer architecture; no automated feature selection |
| E4 | Predictor transformations | Methods — Feature engineering (L58–72) | ✅ log1p transformations, background correction, min-max normalization implicit |

---

## Section F: Methods — Sample size

| # | Item | Page/Line | Response |
|---|------|-----------|----------|
| F1 | Sample size rationale | Methods — Sample size (L120) | ✅ Discovery: 2,444 events; >99% power for enrichment detection; post-hoc power reported |
| F2 | Handling of class imbalance | Methods — Scoring (L80–82) | ✅ Balanced subsample in RF; class_weight="balanced_subsample"; precision-recall metrics reported |
| F3 | Handling of data complexity (clustering) | — | ✅ Stratified CV folds; bootstrap CI accounts for data structure |

---

## Section G: Methods — Model development

| # | Item | Page/Line | Response |
|---|------|-----------|----------|
| G1 | AI/ML method type and software | Methods — Scoring (L82) | ✅ Random Forest (scikit-learn RandomForestClassifier, n=500, random_state=7) + rule-based linear combination |
| G2 | Model-building procedures (CV, tuning) | Methods — Scoring (L82) | ✅ 5-fold stratified CV; weak supervision via PU labels |
| G3 | Hyperparameter tuning methods | Methods — Scoring (L82) | ⚠️ Default RF hyperparameters used; no grid search (noted: consistent with external-label ablation focus) |
| G4 | Method for handling model complexity (regularization) | Methods — Scoring (L82) | ✅ RF inherently regularized via ensemble; no explicit L1/L2 needed |
| G5 | Class imbalance handling in modeling | Methods — Scoring (L80–82) | ✅ balanced_subsample class weighting |

---

## Section H: Methods — Model evaluation

| # | Item | Page/Line | Response |
|---|------|-----------|----------|
| H1 | Model performance measures | Methods — Statistical analysis (L144) | ✅ ROC-AUC, average precision, enrichment fold, Fisher exact test, calibration (Brier score, ECE), DCA |
| H2 | Uncertainty quantification | Methods — Statistical analysis (L144) | ✅ Bootstrap 95% CI (n=1,000); paired bootstrap for AUC differences; Wilson CI for proportions |
| H3 | Model performance across subgroups | Results — Figure 5 | ✅ Histology-stratified; FAM class-stratified; phase-space breakdown with Wilson CIs |
| H4 | Calibration assessment | Supplementary | ✅ Reliability diagram + Brier score + ECE computed (see Supplementary Figure S_calibration) |
| H5 | Clinical utility (decision curve analysis) | Supplementary | ✅ DCA performed for top-5% candidate selection (see Supplementary Figure S_dca) |
| H6 | Internal validation method | Methods — Scoring (L82) | ✅ 5-fold stratified CV |
| H7 | External validation | Methods — Patient-layer validation (L102–106) | ✅ External patient-layer validation (81,619 TCGA records, 3,787 gene pairs) |
| H8 | Comparison to existing models | Results + Discussion | ✅ CFOS vs recurrence-only, expression-only, knowledge-only baselines; comparator harmonization prepared |
| H9 | Clinical utility statements | Discussion (L235 commercial platforms paragraph) | ✅ Clearly stated as triage/stratification tool, not diagnostic or therapeutic decision tool |

---

## Section I: Methods — Other

| # | Item | Page/Line | Response |
|---|------|-----------|----------|
| I1 | Funding | Funding (L338) | ⚠️ Placeholder — [Please insert funding information here] |
| I2 | Conflicts of interest | Competing Interests (L334) | ✅ "The authors declare no competing interests." |
| I3 | Data and code availability | Data/Code sections (L322–326) | ✅ All public; GitHub repository specified |
| I4 | Ethics approval | Methods — Data | ✅ All open data; no new human subjects research |

---

## Section J: Results

| # | Item | Page/Line | Response |
|---|------|-----------|----------|
| J1 | Participant flow diagram | Figure 1 | ✅ Schematic workflow including filtering and candidate flow |
| J2 | Participant characteristics | Results (L156–160) | ✅ 2,444 candidates; FAM distribution; model-level characteristics |
| J3 | Model development results (internal validation) | Results (L162–174) | ✅ CV performance; architecture vs. recurrence comparison |
| J4 | Model specification (final model) | Results (L156–160) | ✅ CFOS_final = 0.4*CFOS_rule + 0.6*CFOS_ML |
| J5 | Model performance (external validation) | Results (L162–174) | ✅ AUC 0.8612; AP 0.2754; enrichment 13.66-fold |
| J6 | Calibration results | Supplementary | ✅ Reliability diagram in Supplementary Figure S_calibration |
| J7 | DCA results | Supplementary | ✅ DCA in Supplementary Figure S_dca |
| J8 | Model updates during validation | — | N/A (no updating performed after external validation) |

---

## Section K: Discussion

| # | Item | Page/Line | Response |
|---|------|-----------|----------|
| K1 | Summary of main findings | Discussion (L219–229) | ✅ Architecture-first, gated-integration; architecture is dominant signal |
| K2 | Comparison with existing literature | Discussion (L233 paragraph) | ✅ Comparison to recurrence-based frameworks; commercial platform positioning |
| K3 | Overall interpretation of results | Discussion (L219–229) | ✅ Structure-first, gated integration-second strategy |
| K4 | Clinical implications | Discussion (L235 paragraph) | ✅ Triage function for Tier III/IV fusions; MTB decision support |
| K5 | Model use case and target users | Discussion (L235 paragraph) | ✅ Molecular pathologists, MTB members, translational researchers |
| K6 | Limitations | Discussion (L237) | ✅ 8 limitations enumerated |
| K7 | Future research | Discussion | ⚠️ Implicit in limitations; could be more explicit |

---

## Compliance Summary

| Category | Items | Compliant | Partial | Non-compliant |
|----------|-------|-----------|---------|---------------|
| Data (C1–C4) | 4 | 3 | 1 | 0 |
| Outcome (D1–D3) | 3 | 2 | 1 | 0 |
| Predictors (E1–E4) | 4 | 4 | 0 | 0 |
| Sample size (F1–F3) | 3 | 3 | 0 | 0 |
| Model development (G1–G5) | 5 | 4 | 1 | 0 |
| Model evaluation (H1–H9) | 9 | 9 | 0 | 0 |
| Other (I1–I4) | 4 | 2 | 0 | 2 (funding placeholder) |
| Results (J1–J8) | 8 | 7 | 1 | 0 |
| Discussion (K1–K7) | 7 | 5 | 2 | 0 |
| **TOTAL** | **47** | **39** | **6** | **2** |

**Overall compliance:** 39/47 items fully addressed (83%); 6 items partial; 2 items require completion (funding statement, author information).
