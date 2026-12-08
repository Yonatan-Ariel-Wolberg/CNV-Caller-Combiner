# Nextflow DSL2 Modules (`modules/`)

This directory houses the Nextflow DSL2 process and sub-workflow definitions. Each module encapsulates execution details (containers, environment scripts, and command-line inputs/outputs) for a specific phase of the pipeline.

---

## Complete Inventory of Modules in `modules/`

The pipeline is organized into modular Nextflow DSL2 process definitions under `modules/`:

### 1. CNV & Structural Variant Callers (`callers/`)

- **[canoes.nf](callers/canoes.nf)**: Negative Binomial HMM exome CNV caller with GC and length covariates.
- **[clamms.nf](callers/clamms.nf)**: Mappability-aware read-depth mixture model caller.
- **[cnvkit.nf](callers/cnvkit.nf)**: On-target & antitarget circular binary segmentation (CBS) caller.
- **[exomedepth.nf](callers/exomedepth.nf)**: Beta-Binomial caller with dynamic reference cohort selection.
- **[gatk-gcnv.nf](callers/gatk-gcnv.nf)**: Hierarchical Bayesian MCMC caller (contig ploidy + GermlineCNVCaller).
- **[icav2-dragen.nf](callers/icav2-dragen.nf)**: Illumina Connected Analytics v2 DRAGEN Germline Enrichment caller.
- **[svaba.nf](callers/svaba.nf)**: Local de novo string-graph assembly & split-read SV caller.
- **[xhmm.nf](callers/xhmm.nf)**: PCA SVD matrix-denoising and Viterbi HMM CNV caller.

### 2. Machine Learning Prioritization (`ml/`)

- **[feature-extraction.nf](ml/feature-extraction.nf)**: Extracts 20+ biophysical, log2 ratio, and concordance features per candidate.
- **[cohort-database.nf](ml/cohort-database.nf)**: Compiles structured SQLite/DuckDB cohort feature databases.
- **[catboost-train.nf](ml/catboost-train.nf)**: Trains CatBoost / XGBoost classifiers and generates SHAP interpretability profiles.
- **[catboost-predict.nf](ml/catboost-predict.nf)**: Evaluates and filters candidate CNVs using trained models and Bayesian-tuned thresholds.

### 3. Filtering & Stratification (`filters/`)

- **[quality-filters.nf](filters/quality-filters.nf)**: Caller-specific Phred, Bayes Factor, Q_SOME, and probe-count gating (`balanced`, `high_precision`, `max_sensitivity`).
- **[allele-frequency-filters.nf](filters/allele-frequency-filters.nf)**: Internal cohort allele frequency filtering ($\le 5\%$) eliminating common technical artifacts.

### 4. SV Merging & Multi-Caller Consensus (`sv-mergers/`)

- **[survivor.nf](sv-mergers/survivor.nf)**: Reciprocal overlap clustering and intra-/cross-caller union merging.
- **[truvari.nf](sv-mergers/truvari.nf)**: Sequence- and breakpoint-aware variant collapsing and consensus evaluation.
- **[common-merger.nf](sv-mergers/common-merger.nf)**: Common merger abstraction for dual Truvari / SURVIVOR routing.

### 5. Sample Quality Assessment (`sample-qc/`)

- **[target-aware-exome-sequencing-quality-assess.nf](sample-qc/target-aware-exome-sequencing-quality-assess.nf)**: Target-aware depth, mean coverage, Qualimap metrics, sex/contig ploidy inference, and MultiQC aggregation.

### 6. Clinical & Functional Annotation (`annotation/`)

- **[annotsv.nf](annotation/annotsv.nf)**: Automated AnnotSV v3.5.10 database staging, CNV annotation, and advisory ACMG/ClinGen 5-tier pathogenicity stratification (Stage 14).
- **[classifycnv.nf](annotation/classifycnv.nf)**: Decoupled ClassifyCNV ACMG/ClinGen rubric cross-validation and VCF scoring (Stage 15).
- **[functional-annotation-scoring.nf](annotation/functional-annotation-scoring.nf)**: StrVCTVRE pathogenicity scoring and ranking.
- **[african-baseline-annotation.nf](annotation/african-baseline-annotation.nf)**: Baseline population allele frequency contrast.
- **[phen2gene.nf](annotation/phen2gene.nf)**: Phenotype-driven HPO gene prioritization.

### 7. Diagnostic Visualization (`visualization/`)

- **[seenv.nf](visualization/seenv.nf)**: Cohort-contrast infographic cards and exonic read-depth profiles via SeeNV.
- **[igv.nf](visualization/igv.nf)**: Headless, standalone zero-data-leakage IGV HTML reports.

### 8. Metric Evaluation & Benchmarking (`evaluation/`)

- **[performance-metric-evaluation.nf](evaluation/performance-metric-evaluation.nf)**: Sensitivity, Precision, $F_2$, MCC, and specificity against Sanger truth sets across size/type strata.
- **[quality-metric-evaluation.nf](evaluation/quality-metric-evaluation.nf)**: DEL/DUP ratios, length distributions, and multi-stage variant attrition funnels.

### 9. Format Conversion & Breakpoint Refinement

- **[format-conversions.nf](conversions/format-conversions.nf)**: 40-point forensic CRAM-to-BAM/BAM-to-CRAM conversions and target slicing.
- **[breakpoint-refinement.nf](refinement/breakpoint-refinement.nf)**: Exon-bounded read-depth consensus reconciliation with split-read assembly breakends.
- **[normalise-quality-scores.nf](normalise/normalise-quality-scores.nf)**: Standardizes quality scores and formats across callers.
- **[bgzip-sort-index.nf](common/bgzip-sort-index.nf)**: Coordinate sorting, INFO/TOOL annotation, bgzip compression, and tabix indexing.
