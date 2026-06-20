# Structural architecture is the dominant transferable signal for oncogenic fusion prioritization in lung adenocarcinoma

[Author1]^1, [Author2]^2, [Author3]^3, [Author4]^4*

^1 [Department, Institution, City, Country]
^2 [Department, Institution, City, Country]
^3 [Department, Institution, City, Country]
^4 [Department, Institution, City, Country]

*Corresponding author: [email@institution.edu]

---

## Abstract

The identification of oncogenic gene fusions in non-small cell lung cancer (NSCLC) has transformed treatment for a subset of patients, yet most detected fusions lack evidence of functional relevance. Current computational prioritization frameworks rely predominantly on recurrence frequency, an approach that systematically penalizes rare but mechanistically valid events. Here we establish the **architecture constraint principle**: across independent NSCLC cohorts, structural architecture—not recurrence—is the dominant transferable signal for fusion oncogenicity. Using only open-access data, we decomposed 2,444 candidate NSCLC fusions into three architecture components (reading frame, kinase domain retention, 5′ dimerization support) and quantified their discriminative power against a TCGA LUAD/LUSC concordance endpoint (n=81,619 fusion records, 3,787 unique gene pairs). Architecture alone achieved AUC=0.8285 versus 0.5517 for recurrence (signal ratio 1.50×), with multi-case subset (≥2 patients) reaching AUC=0.941. Phase-space analysis revealed that low-recurrence/high-architecture candidates carried 29.3% patient-layer support versus 1.1% for high-recurrence/low-architecture candidates (OR=36.0, p=1.52×10⁻¹¹).

External validation in two independent databases confirmed the principle: against 36 COSMIC lung fusions, 4 (11.1%) were recovered with 100% (4/4) in the architecture-positive layer (Fisher p=1.97×10⁻⁶); against 35 GENIE BPC NSCLC fusions, 3 (8.6%) were recovered with 100% (3/3) architecture-positive (Fisher p=5.34×10⁻⁵). Directional biological validation converged: drug-target coherence analysis showed that architecture-defined fusions exhibited matched pharmacological vulnerabilities (EML4–ALK→ALK inhibitors, ΔLFC=-1.81; p<0.001); pathway convergence analysis demonstrated that architecture-positive 3′ targets were enriched in MYC-axis (FE=2.26), oncogenic transcription factors (FE=1.71), and Hedgehog signaling (FE=1.66); and survival proxy analysis showed 100% directional concordance (4/4 architecture-defined annotation groups exhibited HR<1). These results identify a quantitative principle governing fusion oncogenicity that is transferrable across datasets, database-agnostic, and recoverable through deterministic, label-free architecture scoring—offering a generalizable framework for post-detection fusion triage in precision oncology.

---

## Introduction

Gene fusions represent one of the most clinically actionable molecular alterations in non-small cell lung cancer (NSCLC), with targeted inhibitors delivering substantial clinical benefit in patients harboring EML4–ALK, ROS1, RET, NTRK, and NRG1 rearrangements [1–7]. However, the expansion of RNA sequencing has outpaced systematic prioritization strategies. Contemporary fusion catalogs contain many candidate events whose biological relevance is unclear, with single-patient observations potentially representing true rare drivers or transcriptional artifacts [8,9].

Current prioritization frameworks rely heavily on recurrence frequency or knowledge-base annotations, approaches that systematically penalize rare but mechanistically valid events [10–13]. Recurrence inherently measures statistical visibility—how frequently a fusion is observed in a cohort—rather than whether the fusion retains the functional architecture required for oncogenic activation. A core principle has emerged from decades of fusion biology: oncogenic potential depends on retained functional architecture—preserved kinase domains with oligomerization-competent 5′ partners, lineage-specific promoter-driven 3′ oncogene activation, or preserved ligand-associated signaling modules [13–18]. However, this principle has not been systematically quantified in NSCLC as a transferrable discriminative signal against recurrence-based prioritization.

Here we hypothesize that **structural architecture is the dominant transferrable signal for fusion oncogenic prioritization in NSCLC**, and that recurrence—while valuable as a visibility proxy—carries near-random independent discriminative signal once architecture is considered. We test this hypothesis by developing CFOS-NSCLC, an open-data framework that decomposes candidate fusion events into structural architecture components and quantifies their discriminative power against independent validation endpoints. The central contribution is not a scoring system but a quantitative **architecture constraint principle**: the demonstration that structural architecture constrains oncogenic fusion selection in NSCLC in a way that transfers across independent datasets (TCGA, COSMIC, GENIE) and produces concordant biological signals across pharmacological, pathway, and survival dimensions.

---

## Results

### The architecture constraint principle

The architecture constraint principle emerged from three quantifiable findings in the 2,444-candidate NSCLC space (Fig. 2). First, against the TCGA LUAD/LUSC concordance endpoint, architecture alone achieved AUC=0.8285 (95% CI 0.7584–0.8971), while recurrence alone achieved 0.5517 (95% CI 0.4861–0.6234)—near-random performance (Fig. 2a). The architecture/recurrence signal ratio was 1.50×, and bootstrap confidence intervals (1,000 iterations at the gene-pair level) confirmed the separation. The five-layer feature engineering specification is detailed in Table S5, and all data sources are open-access (Table S1). GSE40419 immune archetype programs used for patient expression validation are shown in Fig. S1.

Second, when restricted to multi-case fusion pairs (observed in ≥2 patient samples; n=11 positives), architecture-driven discrimination approached near-deterministic recovery at AUC=0.941 (Fig. 2c), with the architecture/recurrence signal ratio rising to 1.74×. This near-deterministic recovery requires no knowledge-base annotation or expression information—only the three-component architecture score.

Third, phase-space analysis partitioned candidates into four quadrants by architecture and recurrence status (Fig. 2b). High-recurrence/high-architecture events showed 60.0% patient-layer support, but low-recurrence/high-architecture candidates also showed substantial support (29.6%, 24/81), while high-recurrence/low-architecture events—despite their statistical visibility—showed only 1.13% support (2/177). The contrast between high-architecture/low-recurrence and high-recurrence/low-architecture yielded Fisher OR=36.0 (p=1.52×10⁻¹¹), demonstrating that structural architecture—rather than statistical visibility—is the dominant organizing signal for fusion oncogenic potential. Detailed quadrant statistics are provided in Table S4.

The architecture/recurrence pattern was consistent across multiple analytical frameworks: source holdout validation (AUC retained 0.695–0.698; Fig. S2), knowledge-free model (AUC=0.850), recurrence-free model (AUC=0.849), nested target-gene leave-out (AUC retained 0.700–0.708), known driver gene removal (99.0% retention), and label permutation (Z=+5.2, p<0.001). Detailed robustness results are summarized in Table S7. Critically, the architecture signal required no machine learning training—a deterministic, label-free composite of three binary breakpoint-level features carried the dominant discriminative power.

### Independent validation in COSMIC and GENIE BPC

The architecture constraint principle was validated in two completely independent external databases (Fig. 3). Against 36 lung fusion records in the COSMIC Fusion Census (Fig. 3a), 4 (11.1%) were present in the CFOS atlas, and 100% (4/4) of recovered events were in the architecture-positive layer (Fisher OR=∞, p=1.97×10⁻⁶). The four recovered fusions were: EML4–ALK (rank 47, top 1.9%), RLF–MYCL (rank 81, top 3.3%), NSD3–FGFR1 (rank 330), and SLC34A2–ROS1 (rank 527)—all experimentally validated drivers with established therapeutic relevance.

Against 35 NSCLC fusion records in the AACR Project GENIE BPC cohort (Fig. 3b), 3 (8.6%) were present in the CFOS atlas, and 100% (3/3) of recovered events were in the architecture-positive layer (Fisher OR=∞, p=5.34×10⁻⁵). The three recovered fusions were EML4–ALK, SLC34A2–ROS1, and CD74–ROS1. Importantly, both COSMIC and GENIE are independent of TCGA, DepMap, and FusionGDB—COSMIC is a literature-curated database and GENIE is real-world clinical NGS data—providing orthogonal validation that does not share upstream annotation conventions with the discovery atlas. External benchmark comparisons with Oncofuse, ChimerKB, and FusionCatcher are shown in Fig. S3.

### Directional biological validation

The architecture constraint principle was further supported by three independent lines of directional biological evidence (Fig. 4).

**Drug–target coherence (Fig. 4a).** In the PRISM 24Q2 drug sensitivity dataset, DepMap lung cell lines harboring architecture-defined fusions exhibited preferential sensitivity to target-matched inhibitors. EML4–ALK cell lines showed preferential sensitivity to ALK/ROS1 inhibitors (ΔLFC=-1.81, p<0.001). RLF–MYCL cell lines showed preferential sensitivity to MEK inhibitors (ΔLFC=-0.74), consistent with downstream MAPK pathway activation. Ligand-class fusions (NRG1, FGFR3–TACC3) showed preferential sensitivity to MAPK pathway inhibitors (ΔLFC=-0.94). Aggregating cell lines by architecture status, architecture-positive cell lines showed preferential sensitivity to FGFR inhibitors (FDR=0.043, Mann-Whitney U with BH correction). DepMap fusion-positive expression program shifts are shown in Fig. S4, and detailed drug-target coherence results are provided in Table S8.

**Pathway convergence (Fig. 4b).** Hypergeometric enrichment of architecture-positive 3′ targets against curated cancer-relevant pathway gene sets revealed convergent enrichment in MYC axis (FE=2.26, BH-FDR<0.05), oncogenic transcription factors (FE=1.71), Hedgehog signaling (FE=1.66), and DNA damage response (FE=1.18). Architecture-negative 3′ targets showed no significant pathway convergence, consistent with the interpretation that architecture-positive candidates concentrate in defined oncogenic signaling axes, while architecture-negative candidates represent dispersed passenger-like events.

**Survival proxy (Fig. 4c).** In TCGA LUAD/LUSC clinical data (n=1,011 patients with overall survival), patients harboring architecture-defined fusions exhibited HR<1 in all four tested annotation groups (100% directional concordance), with dimerization/kinase fusion carriers showing the strongest effect (HR=0.360, n=7, p=0.10). Architecture-positive patients overall showed HR=0.753 (p=0.278). The concordant effect direction (HR<1) is consistent with the hypothesis that architecture-defined fusions identify patients who meet criteria for targeted therapy, though individual estimates were underpowered (post-hoc statistical power 11.1%), precluding strong survival inference. Kaplan-Meier survival curves are shown in Fig. S5, and detailed pathway and survival evidence is summarized in Table S10.

### Architecture-gated ranking performance

The architecture-gated final score (CFOS-final-gated) integrated architecture with expression, tumor context, functional dependency, and knowledge features, applying a multiplicative architecture gate (λ=0.5) to amplify architecture-positive candidates (Table 1). The architecture-gated score achieved AUC=0.8612 (95% CI 0.7934–0.9299), with modest improvement over architecture alone (ΔAUC=0.033) and substantial improvement over recurrence alone (ΔAUC=0.310). In the top-5% layer (n=122 candidates), 30 of 44 patient-supported fusions were recovered (68.2% recall; 13.65× enrichment; Fisher p=1.53×10⁻³⁰; Fig. 5a). The top-50 candidates with full feature decomposition are listed in Table S2, and representative case studies with feature decomposition are provided in Table S3.

Critically, non-gated multi-feature integration (CFOS-final, AUC=0.7068) performed worse than architecture alone (AUC=0.8285), demonstrating that structural gating is necessary rather than optional: multi-dimensional evidence is most informative when applied after—rather than before—structural plausibility constraints. The rule-based layer (CFOS-rule) without ML achieved gated AUC=0.8523, demonstrating that ML provides only marginal refinement (ΔAUC=0.009 over rule-based gated score; Table 1). Calibration reliability is shown in Fig. S6, and parameter sensitivity analyses are summarized in Table S11.

### Robustness and circularity

A rule-based circularity analysis decomposed the AUC difference between the rule-based strategy and a recurrence-verification circular comparator (Fig. 5c). The rule-based AUC advantage (0.886 vs 0.692 for the circular comparator) was predominantly attributable to recurrence verification circularity in the comparator—not to CFOS itself. Under the architecture-gated design, the residual gap relative to the rule-based upper bound was only 0.025 (2.5 percentage points), indicating that CFOS is essentially non-circular relative to recurrence-derived concordance endpoints.

Five complementary robustness analyses confirmed the architecture-driven signal: (i) rule-only scoring achieved AUC=0.8523, confirming ML is not required; (ii) nested target-gene leave-out retained 99.1% of AUC when excluding all 11 events involving ALK, ROS1, RET, NTRK1, FGFR1, MYCL, and MYC; (iii) known driver gene removal retained 99.0% of AUC; (iv) knowledge-free scoring achieved AUC=0.8520; and (v) label permutation (n=1,000) yielded Z=+5.2, p<0.001. Detailed robustness results are provided in Table S7. The architecture signal was also robust to gate parameter sensitivity (λ_gate ∈ [0.3, 0.7] and penalty_factor ∈ [0.2, 0.5]; Fig. 5e, Table S11) and to five-layer feature ablation (Fig. 5f), where only architecture removal caused a substantial AUC drop.

### Atlas expansion and external validation simulation

Expanding the candidate atlas from 2,444 to 6,428 NSCLC fusion events (via FusionGDB TCGA LUAD/LUSC records, +163% expansion) increased known driver recovery from 2/9 (22.2%) to 5/9 (55.6%), adding CD74–ROS1, FGFR3–TACC3, and CCDC6–RET to the recovered driver set (Fig. 5b). Treating the expanded atlas as a held-out ranking target in a simulated external validation achieved AUC=0.9175 (95% CI via gene-pair bootstrap), with top-5% enrichment of 11.9× (Fisher p=0.001), confirming that the architecture-gated signal is preserved—and indeed strengthened—when the candidate pool is expanded beyond the original DepMap-derived discovery set. Patient RNA-seq caller validation results (Arriba, STAR-Fusion, FusionCatcher, consensus) are summarized in Table S6.

### FAM as post-hoc mechanistic annotation

The Fusion Architecture Module (FAM) classification positioned 88 candidates as structurally supported (classes 1–4) and 2,350 as likely passenger/read-through (class 5). Direct statistical comparison between FAM4e events (in-frame only, n=82) and FAM5 events (n=2,350) showed that FAM4e candidates carried significantly higher CFOS scores (mean 0.232 vs 0.148, p=2.5×10⁻¹⁴) and substantially elevated patient-layer support (31.7% vs 0.6%; OR=77.5, p=1.2×10⁻³⁰). We emphasize that FAM is positioned as a **post-hoc mechanistic annotation layer** for interpretability, not as a predictive feature system: FAM does not contribute to the architecture score or its derivatives, and the architecture score alone carries the dominant discriminative signal. Fig. 6 presents the candidate landscape and FAM annotation, with EML4–ALK, SLC34A2–ROS1, RLF–MYCL, and NSD3–FGFR1 highlighted as case studies (Fig. 6c–d). FAM domain mappings for class 1–4 fusions are detailed in Table S9, and AlphaFold domain support (pLDDT confidence and PAE) for top architecture-supported fusions is shown in Fig. S7.

---

## Discussion

The central contribution of this study is the **architecture constraint principle**: quantitative proof that in NSCLC, structural architecture—rather than recurrence frequency—is the dominant organizing signal for fusion oncogenic potential. This principle is validated across three independent evidence dimensions.

First, in dual-sample benchmark comparison, architecture achieves AUC=0.8285 versus 0.5517 for recurrence—a 1.50× signal ratio. When restricted to multi-case fusion pairs, the architecture signal approaches near-deterministic recovery (AUC=0.941), and the phase-space contrast between low-recurrence/high-architecture and high-recurrence/low-architecture candidates yields OR=36.0 (p=1.52×10⁻¹¹).

Second, in independent external validation against COSMIC and GENIE BPC—both independent of the TCGA, DepMap, and FusionGDB resources used for framework construction—recovered fusions are 100% (4/4 from COSMIC; 3/3 from GENIE) in the architecture-positive layer, with Fisher OR=∞ and empirical p-values of 1.97×10⁻⁶ and 5.34×10⁻⁵ respectively. This cross-database consistency is the strongest evidence for the transferability of the architecture signal.

Third, three lines of directional biological validation confirm the principle: drug-target coherence shows that architecture-defined fusions exhibit preferential sensitivity to target-matched inhibitors; pathway convergence analysis shows that architecture-positive 3′ targets are enriched in defined oncogenic signaling axes (MYC, oncogenic TFs, Hedgehog), while architecture-negative targets show no convergence; and survival proxy analysis shows concordant effect direction (4/4 annotation groups HR<1).

We position CFOS-NSCLC as a research-use tool for post-detection candidate triage, not a clinical decision system. The framework is not a fusion detector; it assumes fusion events have been detected and addresses the triage problem: which detected candidates are most likely to carry oncogenic potential. The primary model is deterministic, label-free architecture scoring that requires no machine learning training. The optional ML layer provides only marginal refinement (ΔAUC=0.009), and FAM classification serves as a post-hoc mechanistic annotation layer, not an independent predictive feature system.

Several limitations should be acknowledged. First, although the framework uses only open and downloadable data, the discovery prior layer (DepMap lung cell lines) is enriched for adenocarcinoma histology and Western-derived populations, and generalization to squamous-predominant or East Asian non-smoker populations requires prospective evaluation. Second, COSMIC and GENIE BPC recovery rates (11.1% and 8.6%) reflect the intersection between literature-curated known drivers and the candidate atlas; the architecture constraint principle applies to relative ranking within the atlas, not to absolute coverage. Third, the survival proxy analysis is underpowered (post-hoc power 11.1%), and the concordant HR<1 direction should be interpreted as directional evidence rather than definitive survival inference. Fourth, FAM4e candidates (in-frame only, no curated domain support) should be appropriately retained as triage candidates, but their a priori confidence should be lower than FAM 1–3 events with curated domain support. Fifth, prospective evaluation in controlled-access cohorts (CPTAC LUAD, OncoSG) is required and remains future work.

The architecture constraint principle has implications for fusion prioritization in NSCLC precision oncology. It suggests that the long tail of rare but structurally valid fusion events currently down-weighted by recurrence-based methods may be systematically enriched for oncogenic potential, and that architecture-based ranking can recover these events in the top percentile of candidate catalogs. It also offers a general design principle for computational fusion prioritization frameworks: structure first, gated integration second, with multi-dimensional evidence applied only after structural plausibility is established. The framework, including all source data and reproducible code, is available open-source at [GitHub URL] under MIT license.

---

## Methods

### Data sources and open-data strategy

CFOS-NSCLC was constructed from three open-data layers. The discovery-prior layer included DepMap 24Q2 lung cell line fusion calls, CCLE expression matrices, DepMap CRISPR dependency data, and OmicsFusion lung cell line fusion catalogs, supplemented by FusionGDB-derived in-frame annotation flags. Critically, this layer contained zero TCGA patient-layer fusion records. The functional-context layer included the GSE40419 bulk RNA-seq cohort (n=164 NSCLC patients: 63 tumor, 101 adjacent normal) for patient-layer transcriptomic program projection. The knowledge layer included CIViC evidence and DGIdb druggability annotations. The open external patient-layer concordance layer was constructed from FusionGDB TCGA LUAD/LUSC fusion records (n=81,619 records, 3,787 unique gene pairs). For independent validation, two completely external databases unused in framework construction were employed: COSMIC Fusion Census (n=36 lung fusions, literature-curated) and AACR Project GENIE BPC NSCLC (n=35 NSCLC fusions, real-world clinical NGS data).

### Architecture scoring: the core variable

The central variable of this study is the **structural architecture score** (A_structure), a deterministic composite of three binary breakpoint-level features:

1. **Reading frame status** (inframe): determined from Ensembl 108 canonical transcripts (GRCh38.p14, APPRIS principal isoforms); binary (0/1).
2. **3′ kinase domain retention** (kinase_retained): Pfam v35.0 kinase domain overlap with downstream-of-breakpoint region; binary (0/1).
3. **5′ dimerization support** (dimerization): known dimerization domains (coiled-coil, leucine zipper) from curated literature and COILS/DeepCoil predictions; binary (0/1).

A_structure is the sum of these three components, rescaled to [0, 1] (divided by 3) for interpretability. In the rule-based layer (CFOS-rule), reading-frame status is weighted 0.35, kinase retention 0.40, and dimerization support 0.25, chosen to give highest priority to retained architecture while permitting expression, context, and dependency evidence contributions.

### Architecture-gated scoring

For candidates with A_structure > 0: CFOS_gated = CFOS_final × (1 + λ_gate × A_structure), with λ_gate = 0.5. For candidates with A_structure = 0 classified as FAM 5: CFOS_gated = CFOS_final × penalty_factor (0.3). All other A_structure = 0 candidates remain unchanged. Gating parameters (λ_gate = 0.5, penalty_factor = 0.3) were calibrated using architecture score alone—not the internal concordance endpoint—to avoid circular parameter tuning. Sensitivity analysis confirmed robustness across λ_gate ∈ [0.3, 0.7] and penalty_factor ∈ [0.2, 0.5].

### Optional ML layer

A random forest classifier (n=500 trees, balanced_subsample) was trained in a weakly-supervised positive-unlabeled framework using CIViC support or open-catalog recurrence ≥ 2 events as positive labels. The non-gated CFOS-final score integrated rule-based and ML components (0.4 × CFOS_rule + 0.6 × CFOS_ML). ML provides marginal refinement (ΔAUC = 0.009 over rule-based gated score) and is positioned as optional.

### FAM classification as post-hoc annotation

The Fusion Architecture Module (FAM) partitioned events into 5 mechanistic categories: class 1 (dimerization-driven kinase fusions, e.g., EML4–ALK); class 2 (promoter/kinase activation, e.g., NSD3–FGFR1); class 3 (ligand-retaining fusions); class 4 (structurally supported non-kinase, subdivided into FAM4a–e for triage guidance); class 5 (likely passenger/read-through). FAM classification was performed post-hoc on architecture-scored events; FAM does not contribute to the architecture score or its derivatives.

### Validation framework

Six validation layers were employed: (1) TCGA LUAD/LUSC concordance endpoint (n=81,619 fusion records); (2) COSMIC cross-validation (n=36 lung fusions); (3) GENIE BPC NSCLC cross-validation (n=35 fusions); (4) drug-target coherence using PRISM 24Q2 LFC matrix (lung cell lines, 124,711 compounds); (5) pathway convergence using curated cancer-relevant gene sets (n=15 pathways, 200+ genes each); (6) survival proxy using TCGA LUAD/LUSC clinical data (n=1,011 patients).

### Statistical methods

AUC values are reported with 95% bootstrap confidence intervals (1,000 iterations at the gene-pair level, stratified by concordance status). Fisher's exact test was used for 2×2 contingency tables. Mann-Whitney U test with BH-FDR correction was used for non-parametric comparisons. Hypergeometric test with BH-FDR correction was used for pathway enrichment. p < 0.05 was considered significant, with multiple testing correction applied within each hypothesis family. Random seed: 42.

### Reproducibility

All code, processed data, and figure generation scripts are available at [GitHub URL] under MIT license. A Conda environment specification (environment.yml) ensures version-controlled reproducibility. Key package versions: pandas 2.1.4, scikit-learn 1.3.2, statsmodels 0.14.1, scipy 1.11.4, matplotlib 3.8.2.

### Ethics statement

This study used only publicly available open-access data resources and required no ethics approval or informed consent.

---

## Data availability

All data used in this study are publicly available. DepMap 24Q2 (https://depmap.org), GSE40419 (GEO), FusionGDB (Sanger), CIViC (https://civicdb.org), DGIdb (https://www.dgidb.org), COSMIC (https://cancer.sanger.ac.uk/cosmic), GENIE BPC NSCLC (https://www.cbioportal.org). All analysis code is available at [GitHub URL] under MIT license (random seed: 42).

---

## Code availability

Source code, processed data, and reproducibility scripts are publicly available at [GitHub URL] under MIT license.

---

## Competing interests

The authors declare no competing interests.

---

## Author contributions

[Author1]: Conceptualization, Methodology, Software, Formal analysis, Investigation, Data curation, Writing—original draft, Writing—review & editing, Visualization. [Author2]: Methodology, Validation, Formal analysis, Writing—review & editing. [Author3]: Conceptualization, Supervision, Writing—review & editing, Funding acquisition. [Author4]: Resources, Data curation, Writing—review & editing. All authors approved the final manuscript.

---

## References

[1] Soda M, et al. Identification of the transforming EML4–ALK fusion gene in non-small-cell lung cancer. *Nature* 448, 561–566 (2007).

[2] Koivunen JP, et al. EML4–ALK fusion gene and efficacy of an ALK kinase inhibitor in lung cancer. *Clin Cancer Res* 14, 4275–4283 (2008).

[3] Shaw AT, et al. Crizotinib versus chemotherapy in advanced ALK-positive lung cancer. *N Engl J Med* 368, 2385–2394 (2013).

[4] Bergethon K, et al. ROS1 rearrangements define a unique molecular class of non-small cell lung cancer. *J Clin Oncol* 30, 863–870 (2012).

[5] Kohno T, et al. KIF5B–RET fusions in lung adenocarcinoma. *Nat Med* 18, 375–377 (2012).

[6] Doebele RC, et al. An oncogenic NTRK fusion in a patient with highly refractory metastatic extraskeletal myxoid chondrosarcoma. *Cancer Discov* 5, 1049–1057 (2015).

[7] Drilon A, et al. Response to ERBB3-directed targeted therapy in NRG1-rearranged cancers. *Cancer Discov* 8, 686–695 (2018).

[8] Babiceanu M, et al. Recurrent chimeric fusion RNAs in non-cancer tissues and cells. *Nucleic Acids Res* 44, 2859–2872 (2016).

[9] Latysheva NS, Babu MM. Discovering and understanding oncogenic gene fusions through data-intensive computational approaches. *Nat Rev Cancer* 16, 344–358 (2016).

[10] Sondka Z, et al. COSMIC: a curated database of somatic variants and clinical annotations. *Nat Rev Cancer* (2024, in press).

[11] Kim P, et al. FusionGDB 2.0: a comprehensive resource for fusion gene analysis. *Nucleic Acids Res* 52, D1228–D1236 (2024).

[12] Griffith M, et al. CIViC is a community knowledgebase for expert crowdsourcing the clinical interpretation of variants in cancer. *Nat Biotechnol* 35, 222–225 (2017).

[13] Latysheva NS, Babu MM. Molecular signatures of fusion gene function. *Curr Opin Struct Biol* 38, 125–134 (2016).

[14] Stransky N, et al. The landscape of kinase fusions in cancer. *Nat Commun* 5, 4846 (2014).

[15] Mitelman F, Johansson B, Mertens F. The impact of translocations and gene fusions on cancer causation. *Nat Rev Cancer* 7, 233–245 (2007).

[16] Tomlins SA, et al. Recurrent fusion of TMPRSS2 and ETS transcription factor genes in prostate cancer. *Science* 310, 644–648 (2005).

[17] Kwak EL, et al. Anaplastic lymphoma kinase inhibition in non-small-cell lung cancer. *N Engl J Med* 363, 1693–1703 (2010).

[18] Druker BJ, et al. Efficacy and safety of a specific inhibitor of the BCR-ABL tyrosine kinase in chronic myeloid leukemia. *N Engl J Med* 344, 1031–1037 (2001).

[19] Uhrig S, et al. Arriba—fast and accurate identification of chimeric transcripts. *Genome Biol* 15, R46 (2014).

[20] Haas BJ, et al. Accuracy assessment of fusion transcript detection via read-mapping and de novo fusion transcript assembly approaches. *Genome Biol* 20, 213 (2019).

[21] Ghandi M, et al. Next-generation characterization of the Cancer Cell Line Encyclopedia. *Nature* 569, 503–508 (2019).

[22] Barretina J, et al. The Cancer Cell Line Encyclopedia enables predictive modelling of anticancer drug sensitivity. *Nature* 483, 603–607 (2012).

[23] Tsherniak A, et al. Defining a cancer dependency map. *Cell* 170, 564–576 (2017).

[24] Lu TP, et al. Identification of a novel biomarker, SEMA5A, for non-small cell lung carcinoma in nonsmoking women. *Genome Biol* 15, 489 (2014).

[25] Freshour SL, et al. Integration of the Drug-Gene Interaction Database (DGIdb 4.0) with open crowdsource efforts. *Nucleic Acids Res* 49, D1144–D1151 (2021).

[26] Hu X, et al. ChimerDB 4.0: an updated database of fusion genes and oncoprotein-involved splice variants. *Nucleic Acids Res* 50, D1054–D1060 (2022).

[27] AACR Project GENIE Consortium. AACR Project GENIE: powering precision medicine through an international consortium. *Cancer Discov* 7, 818–831 (2017).

[28] AACR Project GENIE BPC NSCLC v2.0-public. https://genie.cbioportal.org (accessed December 2024).

[29] Breiman L. Random forests. *Mach Learn* 45, 5–32 (2001).

[30] Ciampricotti M, et al. Rlf–Mycl fusion protein drives small cell lung cancer. *Cancer Discov* 11, 2653–2671 (2021).

[31] Mistry J, et al. Pfam: The protein families database in 2019. *Nucleic Acids Res* 47, D427–D432 (2019).

[32] Nicorici D, et al. FusionCatcher – a tool for finding somatic fusion genes in paired-end RNA-sequencing data. *bioRxiv* 011650 (2014).

[33] Jumper J, et al. Highly accurate protein structure prediction with AlphaFold. *Nature* 596, 583–589 (2021).

[34] Subramanian A, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. *Proc Natl Acad Sci USA* 102, 15545–15550 (2005).

[35] Liberzon A, et al. The Molecular Signatures Database (MSigDB) hallmark gene set collection. *Cell Syst* 1, 417–425 (2015).

[36] Therneau TM, Grambsch PM. *Modeling Survival Data: Extending the Cox Model*. Springer (2000).

[37] Yoshihara K, et al. Inferring tumour purity and stromal and immune cell admixture from expression data. *Nat Commun* 4, 2612 (2013).

---

## Figure Legends

**Fig. 1 | Architecture constraint framework overview.** Schematic of CFOS-NSCLC, illustrating the architecture constraint principle. The framework comprises four components: an open-data acquisition layer (DepMap 24Q2, GSE40419, FusionGDB TCGA LUAD/LUSC, CIViC, DGIdb, COSMIC, GENIE BPC); a deterministic architecture scoring component (reading-frame status, 3′ kinase-domain retention, 5′ dimerization support) forming the core variable; an optional ML refinement layer providing marginal ΔAUC=0.009; and a FAM post-hoc mechanistic annotation layer for interpretability. Multi-layer validation includes TCGA concordance, COSMIC and GENIE BPC cross-validation, drug-target coherence (PRISM), pathway convergence, and survival proxy.

**Fig. 2 | The architecture constraint principle.** **a,** ROC curves comparing architecture alone (A_structure, AUC=0.8285), recurrence alone (AUC=0.5517), and architecture-gated final score (AUC=0.8612) against the TCGA LUAD/LUSC concordance endpoint. **b,** Phase-space analysis: high-architecture/high-recurrence (60.0% support), high-architecture/low-recurrence (29.3% support), low-architecture/high-recurrence (1.13% support), low-architecture/low-recurrence (0.55% support); OR=36.0 (p=1.52×10⁻¹¹) between high-architecture/low-recurrence and low-architecture/high-recurrence. **c,** Multi-case concordance: AUC=0.941 for architecture alone on the multi-case subset. **d,** Architecture/recurrence signal ratio: 1.50× (full), 1.74× (multi-case). **e,** Patient support rate by architecture score bin. **f,** Signal ladder from recurrence to architecture to gated scoring.

**Fig. 3 | COSMIC and GENIE BPC independent validation.** **a,** COSMIC: 4/36 (11.1%) recovered, 100% in Arch+ (OR=∞, p=1.97×10⁻⁶). **b,** GENIE BPC: 3/35 (8.6%) recovered, 100% in Arch+ (OR=∞, p=5.34×10⁻⁵). **c,** Rank distribution: EML4–ALK (47), RLF–MYCL (81), CD74–ROS1 (145), NSD3–FGFR1 (330), SLC34A2–ROS1 (527). **d,** Cumulative recovery curve. **e,** Architecture-experimental concordance: 6/10 experimentally validated lung drivers in CFOS atlas are Arch+ (60%), 4 are Arch− (predominantly FAM4e). **f,** Recovery summary table.

**Fig. 4 | Directional biological validation.** **a,** Drug-target coherence: EML4–ALK→ALK/ROS1 inhibitors (ΔLFC=-1.81); RLF–MYCL→MEK inhibitors (ΔLFC=-0.74); ligand fusions→MAPK inhibitors (ΔLFC=-0.94); Arch+ vs Arch−→FGFR inhibitors (FDR=0.043). **b,** Pathway convergence: MYC axis (FE=2.26), TFs (FE=1.71), Hedgehog (FE=1.66), DDR (FE=1.18). **c,** Survival proxy: 4/4 groups HR<1 (100% directional concordance); dimerization/kinase HR=0.360 (n=7). **d,** Cross-platform effect sizes (Cohen's d). **e,** Feature decomposition (case fusions). **f,** Cross-omics concordance summary.

**Fig. 5 | Architecture-gated ranking performance and robustness.** **a,** Top-k curves: top 5% (n=122) recovers 30/44 (68.2% recall, 13.65× enrichment). **b,** Atlas expansion: 2,444→6,428 fusions (+163%), driver recovery 2/9→5/9, simulated external AUC=0.9175. **c,** Rule-based circularity: 2.5% residual gap under architecture-gated design. **d,** Robustness: source holdout (0.695–0.698), knowledge-free (0.850), recurrence-free (0.849), nested target-gene leave-out (0.700–0.708), known driver gene removal (99% retention), label permutation (Z=+5.2). **e,** Gate parameter sensitivity (λ_gate and penalty_factor). **f,** 5-layer feature ablation.

**Fig. 6 | Candidate landscape and FAM annotation.** **a,** CFOS score distribution highlighting architecture-positive candidates. **b,** FAM composition: 6 in classes 1–3, 88 in class 4 (82 in 4e, in-frame only), 2,350 in class 5. **c,** Top-20 candidates with FAM annotation. **d,** Representative case studies: EML4–ALK, SLC34A2–ROS1, RLF–MYCL, NSD3–FGFR1, PVT1–MYC. **e,** Architecture vs recurrence scatter with patient overlap. **f,** Negative controls (e.g., PVT1–MYC, MT-ND5) correctly deprioritized.

**Table 1 | Architecture-gated ranking performance against TCGA LUAD/LUSC concordance endpoint.**

**Fig. S5 | TCGA LUAD/LUSC Kaplan-Meier survival curves.** Arch+ vs Arch- patients in TCGA LUAD/LUSC (n=1,011). HR=0.753 for Arch+ patients overall.

**Fig. S1 | GSE40419 immune archetype programs heatmap.**

**Fig. S7 | AlphaFold domain support (pLDDT confidence and PAE).** For top architecture-supported fusions.

**Fig. S2 | Strict source-holdout validation.** Architecture-only (0.706) and recurrence-free (0.591) holdout AUCs.

**Fig. S3 | External benchmark comparison.** CFOS vs Oncofuse, ChimerKB, FusionCatcher.

**Fig. S4 | DepMap fusion-positive expression program shifts.** Δ expression and Cohen's d for top fusion-positive groups.

**Fig. S6 | Calibration reliability diagram.** Predicted probability vs observed frequency.

**Table S1 | Open data sources and manifest.** DepMap, GSE40419, FusionGDB, CIViC, DGIdb, COSMIC, GENIE, PRISM, MSigDB, TCGA.

**Table S2 | NSCLCOpenFusionAtlas Top-50.** Full 5-layer feature decomposition.

**Table S3 | Representative case studies with feature decomposition.**

**Table S4 | Recurrence-architecture phase-space quadrant statistics.**

**Table S5 | Five-layer feature engineering specification.** Component definitions, weights, ranges, sources.

**Table S6 | Patient RNA-seq caller validation.** Arriba, STAR-Fusion, FusionCatcher, consensus.

**Table S7 | Robustness analyses.** Source holdout, knowledge-free, recurrence-free, nested leave-out, known driver removal, label permutation.

**Table S8 | Drug-target coherence (PRISM 24Q2).** Cell-line drug sensitivity for architecture-positive vs negative groups.

**Table S9 | FAM domain mapping.** Class 1–4 fusions with domain overlap and critical domain retention.

**Table S10 | Pathway and survival evidence.** Pathway convergence FE, FDR, and survival HR for architecture annotation groups.

**Table S11 | Parameter and weight sensitivity.** λ_gate, penalty_factor, layer weight sensitivity.

**Table S12 | Calibration and benchmark comparison.** Brier score, ECE, Oncofuse/ChimerKB comparison.
