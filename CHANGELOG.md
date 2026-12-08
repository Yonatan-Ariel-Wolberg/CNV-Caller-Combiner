# Changelog

All notable changes to **CNV-Caller-Combiner** are documented in this file.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.0.0] - 2026-12-03

### Architecture & Usability Overhaul
- **Modular 2-Part, 8-Phase, 20-Stage Decomposition**: Refactored monolithic `main.nf` (~2,635 lines) into a clean top-level router (~680 lines) backed by `lib/WorkflowUtils.groovy` and six phase subworkflows (`subworkflows/phase1_preprocessing.nf` through `subworkflows/phase6_to_8_clinical.nf`).
- **100% Staged == Continuous Parity**: Added standalone `--workflow` modes for all previously unexposed stages (`filter`, `refine`, `cohort_merge`, `cohort_db`, `iaf`, `classifycnv`, `seenv`, `igv`, `visualize`), guarded `--workflow annotate` against double cohort-merging when given an already-merged `--cohort_vcf`, and unified `--workflow train` / `predict` on `PHASE4_CATBOOST`.
- **Stage 4 Reuse Shortcut (`--prebuilt_caller_vcfs`)**: Added automatic discovery of pre-computed Stage 4 raw caller VCFs (`out_CANOES`..`out_XHMM`), CNVkit `.cnr` ratios, and SvABA VCFs to re-run Stages 5–20 across filter/merger suites in a fraction of full runtime.
- **Self-Contained Smoke-Test Profile (`conf/test.config`)**: Running `nextflow run main.nf -profile test,docker` (or `test,apptainer`) now runs immediately against bundled synthetic chr22 fixtures with zero external data downloads.
- **Four-Tier Documentation & FAIR Metadata**: Added `docs/ARCHITECTURE_20_STAGES.md`, refreshed `README.md`, `BEGINNER_GUIDE.md`, and `docs/DEVELOPER_GUIDE.md` (with five copy-paste modification recipes for beginner and senior bioinformaticians), and added `CITATION.cff`, `.zenodo.json`, `pytest.ini`, and `containers/Dockerfile.classifycnv`.

### Reliability, Containerisation & HPC Hardening
- **160/160 Process Containerisation**: Added missing container labels to `MERGE_EXOMEDEPTH_COUNTS`, `DOWNLOAD_ANNOTSV_DB`, and `DOWNLOAD_1KGP_FASTQS`, plus a reproducible `containers/Dockerfile.classifycnv` recipe.
- **HPC Resilience**: Clamped `max_memory` default to `120.GB` (avoiding 128 GB SLURM RealMemory cliffs), wrapped `scratch` directives in lazy closures, removed stale cluster node excludes, added dead-node (`Integer.MAX_VALUE` / signal) retry handling, and added transient `exit 1` retry on GATK-gCNV cohort/case tasks against shared-filesystem SIF read blips.
- **Frozen GATK-gCNV Model Support**: Added `--publish_gcnv_models` and `--gcnv_pretrained_model_dir` for diagnostic CASE-only projection.
- **Edge-Case Guards**: Hardened singleton batch-tail guards (`N % batch_size == 1`) in CANOES and ExomeDepth, deterministic `.toSortedList` channel ordering, `failOnMismatch: true` joins, and multi-allelic `<DEL>,<DUP>` ALT parsing guards across cohort DB, IAF filtering, and ACMG annotation scripts.
