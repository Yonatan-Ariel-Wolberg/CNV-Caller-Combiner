# Helper Scripts and Executables (`bin/`)

This directory contains the custom scripts, helper tools, plotting utilities, and container recipe definitions invoked by the Nextflow pipeline processes.

---

## 🛠️ Script Categories

### 1. CNV Caller Helper Scripts
- **[CANOES.R](CANOES.R)**: Core CANOES algorithm code.
- **[run_canoes.R](run_canoes.R)**: R script wrapper to execute CANOES calling.
- **[custom_ref_panel.R](custom_ref_panel.R)** / **[custom_ref_panel.sh](custom_ref_panel.sh)**: Compile reference panels for callers.

### 2. Format Converters & Quality Normalizers
- **[canoes_csv_to_vcf.py](canoes_csv_to_vcf.py)**: Converts raw CANOES CSV outputs to standardized VCF files.
- **[clamms_bed_to_vcf.py](clamms_bed_to_vcf.py)**: Converts CLAMMS BED/TSV outputs to VCF files.
- **[vcf_to_bed.py](vcf_to_bed.py)**: Extract genomic intervals from VCF to BED format.
- [vcf_filter_merge.py](vcf_filter_merge.py): Merges callsets and applies quality filters.
- [normalise_cnv_caller_quality_scores.py](normalise_cnv_caller_quality_scores.py): Normalizes caller-specific raw confidence scores to a standardized range $[0, 1]$.
- [stratify-vcf-by-acmg.py](stratify-vcf-by-acmg.py): Stratifies cohort VCF variants across ACMG class thresholds (1-5, NA, 4-5 pathogenic).

### 3. Machine Learning (ML), Feature Extraction & Quality Analytics
- [feature_extraction.py](feature_extraction.py): Ingests merged CNV callsets and extracts genomic, overlap, cohort frequency, and caller-specific features to construct ML datasets.
- [build_cohort_feature_database.py](build_cohort_feature_database.py): Compiles SQLite/DuckDB cohort-wide feature databases.
- [train_predict_catboost.py](train_predict_catboost.py): In silico prediction and filtering of candidate VCFs using trained CatBoost models with native bgzip and tabix indexing.
- [assess_callset_quality_metrics.py](assess_callset_quality_metrics.py): Multi-stage callset quality metrics extractor with 3-way comparative matrix (Total vs DEL vs DUP).
- [evaluate_caller_performance.py](evaluate_caller_performance.py): Evaluates calling accuracy against a gold standard dataset ($F_2$, MCC, Sensitivity, Precision).
- [compare_pipeline_benchmarks.py](compare_pipeline_benchmarks.py): Statistical significance and McNemar/Cochran's Q testing for pipeline comparisons.
*(Note: Offline model exploration and benchmarking scripts such as `train_xgboost.py`, `train_compare_models.py`, `evaluate_random_forest_performance.py`, and `evaluate_all_combinations.py` are located in [`benchmarks/model_comparisons/`](../benchmarks/model_comparisons/).)*

### 4. Production Plotting & Performance Visualization
- **[plot_cnv_qc_metrics.py](plot_cnv_qc_metrics.py)**: Visualizes general coverage and sequencing QC metrics.
- **[plot_combination_performance.py](plot_combination_performance.py)**: Plots Venn diagrams and overlapping metrics of multi-caller combinations.
- **[plot_evaluation_performance.py](plot_evaluation_performance.py)** & **[plot_evaluation_performance_dynamic.py](plot_evaluation_performance_dynamic.py)**: Generate precision-recall and sensitivity ROC curves for callers.
- **[plot_caller_upset.py](plot_caller_upset.py)**: UpSet plots for caller concordance and overlap sets.
- **[render_cnv_infographics.py](render_cnv_infographics.py)**: High-resolution publication infographics and Pareto frontier diagrams.
*(Note: Ad-hoc and historical plotting utilities are maintained in [`benchmarks/visualization/`](../benchmarks/visualization/).)*

### 5. Containers, Debug Libraries & Environment Setup
- **Shared error-handling & debug libraries (`bin/lib/`)**: `error_handling.py` (Python), `common_debug.sh` (Bash), and `r_error_handling.R` (R) provide uniform exit codes and `CNV_DEBUG=1` verbose tracing.
- **Beginner CLI utilities**: `make_samplesheet.py`, `make_sexinfo.py`, `validate_run.py`, `monitor_run.py`, `diagnose_failure.py`, and `summarize_results.py`.
- **Container recipes**: Docker and Apptainer/Singularity definitions live in [`containers/`](../containers/) with backward-compatibility symlinks preserved in `bin/`.
- **Offline thesis / benchmark scripts**: Comparative research scripts live in [`benchmarks/`](../benchmarks/) and are never invoked during clinical execution.
