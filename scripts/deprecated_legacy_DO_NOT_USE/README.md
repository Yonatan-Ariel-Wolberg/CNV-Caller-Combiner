# Deprecated & Quarantined Legacy Scripts (`DO NOT USE`)

This quarantine archive stores historical, hardcoded, synthetic, or structurally broken scripts removed from active execution paths during the Wave C forensic remediation pass. All scripts in this directory have had execute permissions stripped (`chmod -x`) to prevent accidental invocation.

> **Scientific Integrity Policy**: None of the scripts in this archive were invoked by `main.nf` during production pipeline execution. They are preserved non-destructively solely for audit traceability and MUST NOT be executed or cited for thesis or manuscript results.

---

## Quarantine Inventory

### 1. `root_legacy/` (1 hardcoded reporter + 6 broken single-caller E2E wrappers)
- `generate_master_combinations_artifact.py` — Hardcoded contradictory metrics (CatBoost size rows `0.0000` above Total `0.9194`; conflicting sample/probe totals). **Replacement**: `bin/evaluate_all_suites_combinations_stratified.py` & SQLite dual-track views.
- `canoes_germline_cnv_end_to_end.nf`, `clamms_germline_cnv_end_to_end.nf`, `cnvkit_germline_cnv_end_to_end.nf`, `dragen_germline_cnv_end_to_end.nf`, `gcnv_germline_cnv_end_to_end.nf`, `xhmm_germline_cnv_end_to_end.nf` — Legacy standalone wrappers referencing nonexistent `./modules/annotation/annotation.nf` and mismatched process signatures. **Replacement**: `nextflow run main.nf --workflow <canoes|clamms|cnvkit|dragen|gcnv|xhmm|local|full>`.

### 2. `bin_legacy/` (6 hardcoded/flawed offline reporters + 5 dead/broken utilities)
- `track_workflow_attrition_dual_resolution.py` — Ignored `--results-dir` and audited hardcoded attrition dictionaries. **Replacement**: `bin/evaluate_analytical_validity_stages_by_combo.py`.
- `generate_publication_figures_and_tables.py` — Contained hardcoded precision (`0.8840`), synthetic non-monotonic `k>=3` FP algebra, negative FN values, and hardcoded Figure 4D/Table 3–4 values. **Replacement**: SQLite manifest views (`bin/create_dual_track_benchmark_views.py`).
- `convert_to_decimal_scale.py` — Hardcoded obsolete 5-caller (pre-ExomeDepth) poster arrays.
- `compare_pipeline_benchmarks.py` — Invalid McNemar/Page's L formulations, hardcoded `1535 -> 25` CatBoost fallbacks, and hardcoded Markdown narrative contradicting its own tables.
- `build_quality_metrics_sqlite.py` — Hardcoded DRAGEN summary metrics and fabricated `Probes=1, Filter="PASS"` for local callers. **Replacement**: `bin/assess_callset_quality_metrics.py` & `bin/render_quality_and_performance_reports.py`.
- `ingest_stage_stratification_to_sqlite.py` — Cloned Stage 2 metrics onto Stages 6–8 and aliased probe counts as variant counts. **Replacement**: `bin/evaluate_analytical_validity_stages_by_combo.py` & `bin/evaluate_all_suites_combinations_stratified.py`.
- `extract_1kgp_transferability_metrics.py` — Dead no-op stub.
- `test_stage_schema.py` — Dead 1-line stub.
- `plot_caller_upset.py` — Broken set keys (`f"{fname}_{idx}"`) yielding 0 raw intersections.
- `plot_combination_performance.py`, `plot_evaluation_performance.py` — Dead legacy percentage-scale plotters. **Replacement**: `bin/plot_evaluation_performance_dynamic.py`.

### 3. `benchmarks_legacy/` (13 hardcoded/synthetic scripts + 3 broken prototypes)
- `run_significance_tests.py` — 100% hardcoded counts conflating sample counts with variant counts.
- `evaluate_random_forest_performance.py` — Unrunnable historical prototype (`TypeError` on tuple indexing; polarity-blind).
- `test_stratified_evaluation.py` — Fatal historical prototype (bidirectional `id_map` inversion producing 0% recall).
- `generate_breakdowns.py`, `generate_final_plots.py`, `generate_poster_and_slide_figures.py`, `generate_reports.py`, `plot_dragen_vs_local.py`, `plot_stages.py`, `plot_stages_all_metrics.py`, `plot_stages_comparison.py`, `plot_stages_extended.py`, `plot_stages_truvari_qc.py`, `plot_truvari_vs_survivor.py`, `plot_workflows_comparison.py` — Hardcoded/synthetic August-2026 plotting scripts with arithmetic and label contradictions.
- `track_pipeline_stages.py` — Broken scaffold passing raw VCF/TSV directly to `--callset_bed`.

### 4. `workflows_legacy/` (3 broken legacy utility workflows)
- `ddduk-90-control-filter-merge-freq.nf`, `ddduk-90-mosdepth-filter-merge-freq.nf`, `evaluate_score_separated.nf` — Legacy cohort-hardcoded workflows invoking nonexistent `${baseDir}/*.py` paths. **Replacement**: `main.nf` (`--workflow local`, `--workflow annotate`, `--workflow evaluate`).

### 5. `tests_legacy/`
- `test_compare_pipeline_benchmarks.py` — Obsolete unit test targeting an earlier removed API of the quarantined `bin/compare_pipeline_benchmarks.py`.
