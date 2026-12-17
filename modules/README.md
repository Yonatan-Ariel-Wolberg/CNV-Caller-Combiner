# Nextflow DSL2 Modules (`modules/`)

This directory holds the atomic Nextflow DSL2 process and helper modules used across **CNV-Caller-Combiner**. Each module wraps one clear task with its pinned container label, input and output channels, and script logic.

> **Architecture note:** The live codebase uses a **2-Part, 8-Phase, 20-Stage** runtime layout. The companion PhD thesis groups these into a consolidated **2-Part, 7-Phase, 17-Stage** taxonomy (combining Stages 1–3, grouping Stages 4–5, and pairing evaluation and clinical annotation steps).
>
> **Backward-compatible `modules-*.nf` wrappers:** Several folders also keep `modules-<name>.nf` sibling files (such as `callers/modules-canoes.nf`, `ml/modules-feature-extraction.nf`, `sv-mergers/modules-truvari.nf`, and `normalise/modules-normalise.nf`). They are backward-compatible DSL2 include wrappers kept for older imports.

---

## 1. Alignment & Pangenome Realignment (`alignment/`, `conversions/`)

These modules prepare verified GRCh38 alignments from BAM, CRAM, or FASTQ inputs. You can run linear BWA-MEM alignment or sovereign on-premise HPRC v2.1 pangenome alignment.

| Module | What It Does |
| :--- | :--- |
| [alignment/modules-pangenome.nf](alignment/modules-pangenome.nf) | Maps reads to the **HPRC v2.1 pangenome** using `vg giraffe` and projects directly to linear GRCh38 BAM or CRAM with PanSN header cleaning, duplicate marking, and optional index caching. |
| [conversions/modules-conversions.nf](conversions/modules-conversions.nf) | Runs verified CRAM/BAM/SAM/FASTQ conversions, target-padded CRAM slicing, BWA-MEM and Sanger NPG alignment, and 1KGP S3 FASTQ downloads under 40 forensic checks. |
| [conversions/format-conversions.nf](conversions/format-conversions.nf) | Canonical alias of `modules-conversions.nf` for verified format conversion and target slicing. |

---

## 2. Sample QC & Consensus Target BED (`sample-qc/`, `common/`, `workflows/utilities/`)

These modules measure library quality, infer genetic sex and contamination, and build empirical consensus capture BEDs.

| Module | What It Does |
| :--- | :--- |
| [sample-qc/target-aware-exome-sequencing-quality-assess.nf](sample-qc/target-aware-exome-sequencing-quality-assess.nf) | Computes target-aware coverage depth, Qualimap metrics, genetic sex and sex-chromosome ploidy, cross-sample contamination, and MultiQC summaries. |
| [common/modules-mosdepth-target.nf](common/modules-mosdepth-target.nf) | Runs `mosdepth` per sample (`RUN_MOSDEPTH`), builds a cohort consensus BED (`>= 20x` depth across `>= 90%` of samples via `BUILD_CONSENSUS`), and exports a GATK/Picard `.interval_list`. |
| [../workflows/utilities/build_mosdepth_consensus_bed.nf](../workflows/utilities/build_mosdepth_consensus_bed.nf) | Standalone Nextflow utility workflow wrapping `modules-mosdepth-target.nf` to build a consensus target BED and `.interval_list` from a BAM samplesheet. |

---

## 3. CNV & Structural Variant Callers (`callers/`)

Six local CNV callers run on-premise alongside `SvABA` split-read assembly. Optional cloud **Illumina DRAGEN** is the sole cloud exception.

| Module | What It Does |
| :--- | :--- |
| [callers/canoes.nf](callers/canoes.nf) | Negative Binomial HMM exome CNV caller using GC-content and target-length covariates. |
| [callers/clamms.nf](callers/clamms.nf) | Mappability- and GC-aware read-depth mixture-model caller paired with Picard insert-size QC. |
| [callers/cnvkit.nf](callers/cnvkit.nf) | On-target and off-target antitarget read-depth caller using circular binary segmentation (CBS). |
| [callers/exomedepth.nf](callers/exomedepth.nf) | Beta-Binomial caller that selects a tailored reference panel for each sample. |
| [callers/gatk-gcnv.nf](callers/gatk-gcnv.nf) | Hierarchical Bayesian caller (`DetermineGermlineContigPloidy` + sharded `GermlineCNVCaller`) supporting COHORT training and frozen CASE-only projection. |
| [callers/icav2-dragen.nf](callers/icav2-dragen.nf) | Optional cloud Illumina Connected Analytics v2 (`icav2-cli-2.43.0`) wrapper for FPGA DRAGEN CNV and SV calling. |
| [callers/svaba.nf](callers/svaba.nf) | Local *de novo* string-graph assembly and split-read caller for base-level breakends. |
| [callers/xhmm.nf](callers/xhmm.nf) | PCA/SVD matrix-denoising and Viterbi HMM exome CNV caller. |

---

## 4. Filtering, Normalisation & Sample Quarantine (`filters/`, `normalise/`)

These modules remove low-quality calls, harmonise scores across callers, quarantine failed libraries, and isolate rare cohort variants.

| Module | What It Does |
| :--- | :--- |
| [filters/quality-filters.nf](filters/quality-filters.nf) | Applies caller-specific quality, Bayes Factor, `Q_SOME`, `SQ`, `QS`, and probe/size cutoffs under `balanced`, `high_precision`, or `max_sensitivity` presets. |
| [normalise/normalise-quality-scores.nf](normalise/normalise-quality-scores.nf) | Scales raw caller scores onto a shared `[0, 1000]` range using adjusted Lander–Waterman probe-length harmonisation and optional sample QC penalties. |
| [filters/allele-frequency-filters.nf](filters/allele-frequency-filters.nf) | Runs Stage 16 pre-IAF `<1x` non-viable library quarantine and adaptive cohort Internal Allele Frequency (`IAF <= 1%` default) filtering with unaffected-control and sex-stratified chrX/chrY accounting. |
| [filters/sample-quarantine.nf](filters/sample-quarantine.nf) | Opt-in Stage 16 outlier-sample quarantine gate (`QUARANTINE_OUTLIER_SAMPLES`) removing noisy failed libraries while protecting suspected aneuploidy (`>= 70%` calls on one chromosome). |

---

## 5. SV Merging, Breakpoint Refinement & Cohort Post-Processing (`sv-mergers/`, `refinement/`, `consensus/`)

These modules combine multi-caller calls per sample, sharpen breakpoints with split-read SVs, and build one metadata-rich cohort VCF.

| Module | What It Does |
| :--- | :--- |
| [sv-mergers/truvari.nf](sv-mergers/truvari.nf) | Default reciprocal-overlap geometric SV collapse engine with fused pysam pre-merging. |
| [sv-mergers/survivor.nf](sv-mergers/survivor.nf) | Distance-based multi-VCF union and intersection merger. |
| [sv-mergers/common-merger.nf](sv-mergers/common-merger.nf) | Common routing layer dispatching either Truvari or SURVIVOR with identical output channels. |
| [refinement/breakpoint-refinement.nf](refinement/breakpoint-refinement.nf) | Reconciles exon-bounded read-depth intervals against `SvABA` or `DRAGEN SV` breakends with zero call attrition. |
| [consensus/consensus-postprocess.nf](consensus/consensus-postprocess.nf) | Runs metadata-preserving inter-sample cohort merging (`>= 50%` bilateral reciprocal overlap, same SVTYPE), cohort flattening (`BCFTOOLS_FLATTEN_COHORT`), and strict carrier-only splitting (`SPLIT_COHORT_VCF`). |

---

## 6. Machine Learning Prioritisation & Ablation (`ml/`)

These modules extract analytical features, train or run chromosome-agnostic CatBoost models, and run native pangenome feature ablations.

| Module | What It Does |
| :--- | :--- |
| [ml/feature-extraction.nf](ml/feature-extraction.nf) | Extracts **46 standard** analytical features (or **50 features** with pangenome graph alignment) covering biophysical traits, depth log2 ratios (L2R), MAPQ, sample QC weights, and caller votes. |
| [ml/cohort-database.nf](ml/cohort-database.nf) | Compiles per-sample feature tables into queryable DuckDB and SQLite cohort feature databases. |
| [ml/catboost-train.nf](ml/catboost-train.nf) | Trains CatBoost models using `GroupKFold` cross-validation, Optuna tuning, and TreeSHAP importance profiles. |
| [ml/catboost-predict.nf](ml/catboost-predict.nf) | Scores and filters candidates (`P >= 0.50` default) via CV or frozen `.cbm` models, with opt-in Hybrid Clinical Megabase Rescue (`>= 1 Mb`, per-carrier `k >= 2`). |
| [ml/modules-ablation.nf](ml/modules-ablation.nf) | Native containerised Nextflow module (`--workflow ablation`) running 8-arm `StratifiedGroupKFold` linear vs. pangenome CatBoost ablations directly from Stage 10 feature TSVs. |

---

## 7. Clinical & Frequency-Agnostic Annotation (`annotation/`)

These modules run Stage 17–18 dual ACMG scoring alongside opt-in frequency-agnostic biological and phenotype-driven prioritisation.

| Module | What It Does |
| :--- | :--- |
| [annotation/annotsv.nf](annotation/annotsv.nf) | Stage 17 automated AnnotSV v3.5.10 database caching, variant annotation, cohort CSV joining, and 5-tier ACMG/ClinGen VCF stratification. |
| [annotation/classifycnv.nf](annotation/classifycnv.nf) | Stage 18 decoupled ClassifyCNV v1.1.1 independent ACMG/ClinGen scoring and VCF tagging. |
| [annotation/functional-annotation-scoring.nf](annotation/functional-annotation-scoring.nf) | Opt-in frequency-agnostic biological scoring (`--workflow functional_scoring`) combining StrVCTVRE v1.10, Collins pHaplo/pTriplo, EBI DDG2P, and intrinsic gene constraint. |
| [annotation/phen2gene.nf](annotation/phen2gene.nf) | Opt-in offline HPO phenotype prioritisation (`--workflow phen2gene`) using Phen2Gene v1.2.3 and bundled H2GKBs v1.1.0. |
| [annotation/african-baseline-annotation.nf](annotation/african-baseline-annotation.nf) | Contrasts candidate calls against African and global reference baseline allele-frequency tracks. |

---

## 8. Diagnostic Visualisation (`visualization/`)

These modules build offline visual reports for clinical sign-out while keeping each patient's variants strictly isolated.

| Module | What It Does |
| :--- | :--- |
| [visualization/modules-seenv.nf](visualization/modules-seenv.nf) | Stage 19 static cohort-contrast read-depth PNG infographic builder (`SEENV_BUILD_COHORT_DB` and `SEENV_GENERATE_INFOGRAPHICS` via SeeNV v1.0.0). |
| [visualization/seenv.nf](visualization/seenv.nf) | Canonical alias of `modules-seenv.nf`. |
| [visualization/modules-igv.nf](visualization/modules-igv.nf) | Stage 20 headless offline `igv-reports` v1.16.0 HTML builder with strict carrier-only filtering and large-CNV (`> 200 kb`) left/right breakpoint splitting. |
| [visualization/igv.nf](visualization/igv.nf) | Canonical alias of `modules-igv.nf`. |

---

## 9. Metric Evaluation & Telemetry (`evaluation/`, `telemetry/`)

These modules benchmark callset accuracy, track stage-by-stage variant attrition, and record process-tree resource telemetry.

| Module | What It Does |
| :--- | :--- |
| [evaluation/performance-metric-evaluation.nf](evaluation/performance-metric-evaluation.nf) | Dual-track probe-level and discrete variant-level truthset evaluation (Recall, Precision, F1, F2, MCC, Specificity) across DEL/DUP and size strata. |
| [evaluation/quality-metric-evaluation.nf](evaluation/quality-metric-evaluation.nf) | Summarises multi-stage call counts, DEL:DUP balance, size distributions, and variant attrition funnels. |
| [telemetry/modules-denet.nf](telemetry/modules-denet.nf) | High-resolution `denet` process-tree profiler (`DENET_PROFILE_COMMAND`) and cohort telemetry aggregator (`DENET_AGGREGATE_TELEMETRY`) backing `-profile denet`. |

---

## 10. Shared Helpers & Subworkflow Hub (`common/`, `workflows/`)

These files provide reusable utility processes, deterministic channel helpers, and standalone subworkflow entry points.

| Module | What It Does |
| :--- | :--- |
| [common/modules-common.nf](common/modules-common.nf) | Shared `BGZIP_SORT_INDEX_VCF` and `NORMALISE_CNV_QUALITY_SCORES` processes reused by caller modules. |
| [common/bgzip-sort-index.nf](common/bgzip-sort-index.nf) | Standalone VCF `INFO/TOOL` tagging, coordinate sorting, bgzip compression, and tabix indexing module. |
| [common/vcf_helpers.nf](common/vcf_helpers.nf) | Single source of truth for canonical sample-ID parsing, unambiguous 7-caller detection, `-resume`-safe caller grouping, and single-file-per-sample VCF deduplication. |
| [workflows/workflows.nf](workflows/workflows.nf) | Modular DSL2 orchestration hub exposing standalone subworkflows (`RUN_CANOES`..`RUN_EXOMEDEPTH`, `RUN_QC`, `RUN_SURVIVOR`, `RUN_TRUVARI`, `RUN_TRAIN`, and feature-extraction flows). |
