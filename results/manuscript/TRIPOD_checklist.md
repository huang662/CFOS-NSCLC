# TRIPOD Checklist: Prediction Model Development and Validation

**Reporting guideline for studies developing and/or validating a multivariable prediction model.**

**Study title:** Retained functional architecture outperforms recurrence for prioritizing driver-like fusions in non-small cell lung cancer

**Type of prediction model study:** Type 2a (development + external validation using existing data)

**Date completed:** 2026-05-31

---

## Section I: Title and Abstract

| # | Item | Page/Line | Response |
|---|------|-----------|----------|
| 1 | **Title:** Identify the study as developing and/or validating a multivariable prediction model, the target population, and the outcome to be predicted. | Title (L1) | ✅ Title identifies CFOS-NSCLC as a fusion candidate stratification tool for NSCLC; outcome = driver-likeness (patient-layer exact-pair support) |
| 2 | **Abstract:** Provide a summary of objectives, study design, setting, participants, sample size, predictors, outcome, statistical analysis, results, and conclusions. | Abstract (L12–25) | ✅ Structured Background/Methods/Results/Conclusions; reports sample (2,444 fusions; 81,619 patient records), predictors (5 layers), outcome (patient-layer exact-pair match), AUC (0.8612), enrichment (13.66-fold), and uncertainty (95% CI) |

---

## Section II: Introduction

| # | Item | Page/Line | Response |
|---|------|-----------|----------|
| 3a | **Background:** Explain the medical context (including whether diagnostic or prognostic) and rationale for developing the prediction model. | Introduction (L26–36) | ✅ Background describes NSCLC fusion prioritization bottleneck, limitations of recurrence-based approaches, and rationale for architecture-first strategy |
| 3b | **Objectives:** Specify the objectives, including whether preparing for model development, model validation, or both. | Introduction (L36) | ✅ Explicit: "developed CFOS-NSCLC, an explainable fusion candidate stratification tool" with both model development and external validation |

---

## Section III: Methods — Source of Data

| # | Item | Page/Line | Response |
|---|------|-----------|----------|
| 4a | **Source of data:** Describe the study design or source of data (e.g., randomized trial, cohort, or registry data), separately for development and validation, if applicable. | Methods → Study design (L40–44) | ✅ Design described: open-data framework; development set = FusionGDB/DepMap/CCLE open fusion catalogues (2,444 events); validation set = FusionGDB TCGA LUAD/LUSC open patient fusion records (81,619 records, 3,787 deduplicated events) |
| 4b | **Key dates:** Specify key study dates, including start of accrual; end of accrual; and, if applicable, end of follow-up. | Supplementary Table 1 | ✅ Download dates and data version information provided in Supplementary Table 1 |
| 5a | **Participants:** Specify key elements of the study setting, including eligibility criteria. | Methods → Study design (L40–44), Construction of NSCLC open fusion atlas (L52–56) | ✅ Setting: open NSCLC fusion catalogues; eligibility: conservative filtering (mitochondrial, ribosomal, immunoglobulin, TCR loci removed; read-through events flagged) |
| 5b | **Participants:** Describe the study setting and locations, including time period, setting, and location. | Methods → Portal-independent open-data strategy (L46–50) | ✅ Setting: multi-source open data (FusionGDB, DepMap, CCLE, CIViC, DGIdb, GEO GSE40419); population: NSCLC |
| 6a | **Outcome:** Clearly define the outcome that is predicted by the prediction model, including how and when assessed. | Methods → Independent patient-layer validation (L102–106) | ✅ Outcome defined: patient-layer exact-pair match (gene-pair overlap between CFOS candidates and open TCGA LUAD/LUSC patient fusion records); binary label |
| 6b | **Outcome:** Report any actions to blind assessment of predictors. | NA | N/A — Study uses existing retrospective data; no prospective blinding |
| 7a | **Predictors:** Clearly define all predictors used in developing or validating the multivariable prediction model, including how and when measured. | Methods → Five-layer feature engineering (L58–72) | ✅ Five predictor layers detailed: (1) Architecture features (reading-frame, kinase domain, dimerization), (2) Expression (log1p TPM), (3) Tumor context (recurrence vs. background), (4) Functional dependency (DepMap CRISPR), (5) Knowledge support (CIViC, DGIdb) |
| 7b | **Predictors:** Report any actions to blind assessment of predictors for the outcome. | NA | N/A — Automated extraction from structured databases; no manual adjudication |
| 8a | **Sample size:** Explain how the study size was arrived at. | Methods → Statistical analysis (L142–165) | ⚠️ Partially addressed: post-hoc power analysis added (Schoenfeld-Freedman theoretical power 17.3% at N=1,011; bootstrap empirical power 11.1%). Sample size was determined by available open data rather than prospective calculation. This limitation is explicitly noted. |
| 8b | **Missing data:** Describe how missing data were handled (e.g., complete-case analysis, single imputation, multiple imputation), with details of any imputation method. | Methods → Statistical analysis (L142–165, Missing data subsection) | ✅ Missing data strategy described: TCGA survival analysis → complete cases (0 affected for survival time/vital status; <1% for age); feature matrices → fillna(0) under "absence of evidence" assumption; sensitivity analysis for complete-case exclusion. |
| 9 | **Statistical analysis methods:** Describe all statistical methods used, including those for building the prediction model, model validation, overfitting control, model updating, etc. | Methods → Statistical analysis (L142–165) | ✅ Model building: random forest with weak supervision (PU learning), rule-based weighted linear combination; validation: ROC AUC with bootstrap 95% CI, precision-recall, Fisher exact test with BH correction; overfitting control: 5-fold stratified CV, source-holdout analysis, knowledge-free and recurrence-free sensitivity models |
| 10a | **Model specification:** Describe how predictors were handled in the analyses, including nonlinear transformations. | Methods → Rule-based scoring (L74–88), Five-layer feature engineering (L58–72) | ✅ Predictors normalized/transformed: log1p for expression, background-corrected recurrence, binary architectural items. Rule-based score uses weighted linear combination; ML layer uses random forest on aggregated feature groups; final CFOS = 0.4×rule + 0.6×ML |
| 10b | **Model type:** Specify the type of model (e.g., linear, logistic, survival) and any interaction terms. | Methods → Rule-based scoring (L74–88), Statistical analysis (L142–165) | ✅ Two components: (1) weighted linear combination (rule-based), (2) random forest (ML layer with PU weak labels). Cox proportional hazards for survival analyses with time-varying extension. |
| 10c | **Model selection:** Describe how the model complexity was chosen (e.g., backward elimination, penalization). | Methods → External ablation analysis (L112–114) | ✅ Feature-group ablation against external patient exact-pair label used to assess feature contribution. Five-feature vs. structure-only vs. knowledge-free models compared. No automated variable selection within feature groups. |
| 10d | **Model updating:** Specify the updating procedure for validation. | NA | N/A — Model was developed once and evaluated on independent external validation set without updating. |
| 11 | **Risk groups:** If risk groups were created, describe method. | Results → FAM classification (L170–176) | ✅ FAM classification creates 5 mechanistic classes (dimerization-driven kinase, promoter/kinase-activating, ligand-retaining, amplification-associated, likely passenger). Phase analysis creates 4 recurrence-architecture quadrants. |
| 12 | **Validation of model:** Describe the validation procedure, including the type of validation (e.g., internal, external), and report any performance measure used. | Methods → Independent patient-layer validation (L102–106), Source-holdout analysis (L108–110), External ablation (L112–114) | ✅ External validation against open TCGA LUAD/LUSC patient layer (81,619 records; strict exact-pair matching); multiple performance measures (AUC, precision-recall, top-5% enrichment); internal source-holdout and ablation analyses also conducted |

---

## Section IV: Results — Participants (Development + Validation)

| # | Item | Page/Line | Response |
|---|------|-----------|----------|
| 13a | **Flow of participants:** Describe the flow of participants through the study, including number of participants with complete data for the outcome. | Results (L148–150) | ✅ "After conservative filtering, 2,444 candidate NSCLC fusions were retained"; FAM counts (2350 passenger; 88 domain-truncation; 2 dimerization-driven kinase; 3 ligand-retaining; 1 promoter/kinase-activating) |
| 13b | **Baseline characteristics:** Describe characteristics of the participants, including demographics, clinical characteristics, and number of participants. | Results (L148–154), Supplementary Table 2–3 | ✅ Fusion landscape described with FAM counts; patient-layer sparsity described (97.1% single-case events; 44 exact-pair matches including 11 multicase events). Clinical characteristics of TCGA patient layer in Supplementary Tables. |
| 14a | **Number of participants:** Report the number of participants and outcome events in each analysis. | Results (L198, L204) | ✅ Survival analysis: N=1,011 (architecture-supported 40, events 12); Pharmacogenomic: single-to-few models per group; Patient-layer validation: 3,787 deduplicated events with 44 exact-pair overlaps |
| 14b | **Model specification:** If model was re-specified, report the number of predictor parameters studied, candidate predictors, and final model predictors. | NA | ✅ Model was not re-specified; original 5-feature architecture maintained |

---

## Section V: Results — Model Specification

| # | Item | Page/Line | Response |
|---|------|-----------|----------|
| 15a | **Model presentation:** Present the full prediction model to allow predictions for individuals. | Methods → Rule-based scoring (L76–88); Supplementary Table 2 | ✅ Full scoring formula provided: CFOS_rule = 0.28×A + 0.18×B + 0.20×C + 0.20×D + 0.14×E; architecture-gated final score described; all 2,444 scores in Supplementary Table 2 |
| 15b | **Model interpretation:** Explain how to use the prediction model, including any transformations. | Methods (L74–88), Discussion (L211–228) | ✅ Interpretability emphasized: architecture gate explained; FAM classification for mechanistic interpretation; retained-domain mapping for structural plausibility |
| 16 | **Performance:** Report performance measures (with confidence intervals) for the prediction model. | Results (L158–162) | ✅ Architecture-only AUC 0.8285 (95% CI 0.7584–0.8971); architecture-gated AUC 0.8612 (95% CI 0.7934–0.9299); recurrence-only AUC 0.5517; ungated CFOS AUC 0.6939; enrichment 13.66-fold (95% CI 10.93–16.34). Survival: HR 0.77 (95% CI 0.43–1.35), p = 0.252 |
| 17 | **Model updating:** If model was updated during validation, report results from both development and updated models. | NA | ✅ Not applicable — model not updated during external validation |

---

## Section VI: Discussion

| # | Item | Page/Line | Response |
|---|------|-----------|----------|
| 18 | **Limitations:** Discuss any limitations of the study (such as nonrepresentative sample, few events per predictor, missing data). | Discussion (L227) | ✅ Limitations paragraph enumerates: (1) candidate stratification tool, not functional proof; (2) pharmacogenomic layer is virtual validation; (3) survival/immune analyses are orthogonal support; (4) versioning and caller heterogeneity; (5) AlphaFold monomer confidence, not full complex; (6) limited external tool runtime comparison. Additional: small event count (12 events in 40 architecture-supported patients limits survival inference); PH assumption violation documented |
| 19a | **Interpretation:** Provide an overall interpretation of the results, considering objectives, limitations, results from similar studies, and other relevant evidence. | Discussion (L211–231) | ✅ Architecture-first principle interpreted in context of fusion biology; ungated vs. gated integration finding discussed; limitations acknowledged |
| 19b | **Implications:** Discuss potential clinical use of the model and implications for future research. | Discussion (L225–231), Conclusions (L229–231) | ✅ Practical use described: "candidate screening, reporting prioritization, and downstream functional-validation triage"; future work may involve prospective clinical cohort validation |

---

## Section VII: Other Information

| # | Item | Page/Line | Response |
|---|------|-----------|----------|
| 20 | **Supplementary information:** Provide information about the availability of supplementary resources. | Supplementary Tables (L278–307) | ✅ 28 supplementary tables listed with descriptions |
| 21 | **Funding:** Give the source of funding and the role of the funders for the present study. | Funding (L325–327) | ⚠️ Placeholder: "[Please insert funding information here.]" — MUST BE COMPLETED before submission |
| 22 | **Data availability:** State whether the study protocol, data, and code can be accessed. | Data Availability (L309–315) | ✅ All datasets publicly listed; GitHub repository: https://github.com/huang662/CFOS-NSCLC |
| 23 | **Competing interests:** Disclose any conflict of interest. | Competing Interests (L320–323) | ✅ "The authors declare no competing interests." |

---

## Summary of TRIPOD Compliance

| Category | Complete | Partial | Missing | Total |
|----------|----------|---------|---------|-------|
| Title/Abstract | 2 | 0 | 0 | 2 |
| Introduction | 2 | 0 | 0 | 2 |
| Methods | 9 | 1 (8a: prospective sample size calc) | 0 | 10 |
| Results | 7 | 0 | 0 | 7 |
| Discussion | 3 | 0 | 0 | 3 |
| Other Info | 3 | 1 (21: funding) | 0 | 4 |
| **TOTAL** | **26** | **2** | **0** | **28** |

### Key Pre-Submission Action Items
1. **⚠️ Item 8a:** Note that sample size was data-driven (not prospectively calculated); post-hoc power analysis documents insufficiency. This is acceptable for exploratory/development studies.
2. **⚠️ Item 21:** Complete funding information.
3. **✅ Strength:** Full predictor specification, external validation, transparent reporting of model building, comprehensive supplementary tables.
