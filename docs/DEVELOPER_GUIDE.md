# Developer & Modification Guide (`CNV-Caller-Combiner`)

This guide is designed for **both beginner bioinformaticians** making their first parameter or plot edit **and senior computational scientists** extending the pipeline with new callers, machine-learning features, or clinical modules.

---

## 1. Modular 20-Stage Architecture (Where Everything Lives)

`main.nf` has been decomposed into a clean top-level router (~680 lines) backed by a shared Groovy utility library and six phase subworkflows mapping directly onto the **2-Part, 8-Phase, 20-Stage** architecture ([docs/ARCHITECTURE_20_STAGES.md](ARCHITECTURE_20_STAGES.md)):

```text
CNV-Caller-Combiner/
├── main.nf                               # Thin CLI router, pre-flight validation & lifecycle hooks
├── lib/
│   └── WorkflowUtils.groovy              # Canonical 20-stage map, param aliases, caller flags & --help
├── subworkflows/
│   ├── phase1_preprocessing.nf           # Part 1, Phase 1 (Stages 1–3): Pangenome/BAM, QC, Mosdepth BED
│   ├── phase2_calling.nf                 # Part 1, Phase 2 (Stages 4–6): 6 local + DRAGEN + SvABA, filter, L-W norm
│   ├── phase3_merging.nf                 # Part 1, Phase 3 (Stages 7–9): Truvari/SURVIVOR, refine, cohort merge
│   ├── phase4_ml.nf                      # Part 1, Phase 4 (Stages 10–13): Features, DuckDB, CatBoost train/predict
│   ├── phase5_evaluation.nf              # Part 1, Phase 5 (Stages 14–15): Quality metrics, funnel & truthset eval
│   └── phase6_to_8_clinical.nf           # Part 2, Phases 6–8 (Stages 16–20): IAF, AnnotSV, ClassifyCNV, SeeNV, IGV
├── modules/                              # Atomic Nextflow DSL2 processes (Single Responsibility Principle)
├── conf/
│   ├── resources.config                  # CPU, RAM, walltime, scratch closures & transient retry logic
│   ├── executors.config                  # SLURM, PBS, SGE, AWS/GCP/Azure, Docker/Podman/Apptainer profiles
│   └── test.config                       # Self-contained chr22 smoke-test defaults (`-profile test`)
├── bin/                                  # Worker scripts (Python/R/Bash) & shared error-handling libs (`bin/lib/`)
└── tests/                                # 1,240+ pytest unit, contract, portability & stub-run regression tests
```

---

## 2. Quick Lookup: Where to Edit Common Concerns

| What You Want to Change | File to Edit | `-resume` Safe? |
| :--- | :--- | :---: |
| **Per-process CPU / RAM / walltime / scratch** | `conf/resources.config` | Yes |
| **HPC scheduler / Cloud / Container / FIPS profiles** | `conf/executors.config` | Yes |
| **Quality filter thresholds (`balanced`, `high_precision`, `max_sensitivity`)** | `nextflow.config` (or CLI `--canoes_q_some_min`, etc.) | Re-runs Stage 5+ only |
| **Container versions & offline SIF lockfile** | `containers/container_manifest.lock.json` + `nextflow.config` | Only affected tool |
| **CLI aliases, caller toggles, or 20-stage metadata** | `lib/WorkflowUtils.groovy` + `nextflow_schema.json` | Yes |
| **Add/modify a Phase step or channel wiring** | `subworkflows/phase*.nf` | Only downstream stages |
| **Modify a single tool's command or script** | `modules/<category>/<tool>.nf` + `bin/<script>` | Only affected tool |

---

## 3. Five Copy-Paste Modification Recipes

### Recipe 1 (Beginner): Tune a Filtering Threshold or Memory Limit Without Touching Core Code
Prefer CLI overrides or a custom `-c my_overrides.config` file so you never fork core configs:
```bash
# Override a Stage 5 threshold on the command line (reuses cached Stage 4 VCFs with -resume)
nextflow run main.nf -profile slurm,apptainer,medium,balanced \
  --workflow local -params-file my_params.json \
  --canoes_q_some_min 95 --exomedepth_bf_min 20 -resume
```
To give one process more memory (e.g. `XHMM_DISCOVER`) without editing `conf/resources.config`:
```groovy
// my_overrides.config -> pass via `-c my_overrides.config`
process {
    withName: '.*XHMM_DISCOVER' {
        memory = { 48.GB * task.attempt }
    }
}
```

### Recipe 2 (Beginner): Run the 30-Second Verification Suite Before Committing Changes
Always verify your edits with three fast, zero-HPC checks:
```bash
# 1. Verify Nextflow compiles all configs, lib/, and subworkflows/
nextflow config -profile slurm,apptainer,medium,balanced > /dev/null && echo "CONFIG OK"

# 2. Run the self-contained synthetic chr22 smoke test (stub-run < 10s, or live with docker/apptainer)
nextflow run main.nf -profile test -stub-run

# 3. Run the Python regression test suite
pytest -q tests/test_main_workflow.py tests/test_fips_portability_and_resources.py \
          tests/test_module_docs.py tests/test_readme_use_case_errors.py
```

### Recipe 3 (Senior Scientist): Add an 8th CNV Caller End-to-End
Follow this clean 6-file checklist:
1. **Pin its container**: Add the OCI image URI to `containers/container_manifest.lock.json` and add a `withLabel: '<newcaller>'` container block in `nextflow.config` using `resolveContainer(..., params.get('offline_sif_dir', ''))`.
2. **Right-size resources**: Add CPU/RAM/walltime rules in `conf/resources.config` using `clampResource(...)`.
3. **Create the atomic module**: Add `modules/callers/modules-<newcaller>.nf` emitting `sorted_vcf` (`*.raw.<newcaller>.cnv.vcf.gz`) and supporting `params.reference_samples` for Stage 2 Soft QC parity.
4. **Wire Stage 5 filter & Stage 6 normalisation**:
   * Add `FILTER_<NEWCALLER>_QUALITY` in `modules/filters/quality-filters.nf`.
   * Add its confidence metric mapping to `bin/normalise_cnv_caller_quality_scores.py`.
5. **Register in orchestration**:
   * Add `'<newcaller>_dir'` to `CALLER_DIR_PARAMS` and `'<NEWCALLER>'` to `VALID_NORMALISE_CALLERS` in `lib/WorkflowUtils.groovy`.
   * Add the 15-line caller $\to$ filter $\to$ normalise block in `subworkflows/phase2_calling.nf` (both `PHASE2_CALLING` and `PHASE2_FILTER_NORMALISE`).
   * Add `case['<newcaller>']:` in `main.nf` and update `nextflow_schema.json`.
6. **Document & test**: Add `docs/modules/<newcaller>.md` (with `## Methodology`, `## Processes in this module`, `## Required parameters`) and a unit test under `tests/`.

### Recipe 4 (Senior Scientist): Add a New Biophysical Feature to CatBoost (Stages 10–13)
1. **Compute the feature**: Add your deterministic feature calculation in `bin/extract_cnv_features.py` (guarding against `NaN`/`Inf`/zero denominators via `bin/lib/error_handling.py`).
2. **Update the feature contract**: Register the column in `bin/train_predict_catboost.py` (never include chromosome IDs or target-leaking pathogenicity annotations; keep models chromosome-agnostic).
3. **Verify zero schema drift**: Run `pytest -q tests/test_feature_extraction_module.py tests/test_catboost_*.py` and re-freeze any diagnostic `.cbm` bundle with matching feature schema metadata.

### Recipe 5 (Senior Scientist): Add a New Part 2 Clinical Annotator or Visualiser (Stages 17–20)
1. **Create the atomic module**: Place it under `modules/annotation/` or `modules/visualization/` with a pinned container `label` and strict carrier-only VCF slicing (never mix multi-sample cohort variants across patient BAMs!).
2. **Wire into `subworkflows/phase6_to_8_clinical.nf`**: Add the process inside `PHASE7_ANNOTATE_AND_SCORE` or `PHASE8_VISUALISE`, emitting its output channel.
3. **Expose standalone**: Add a matching `--workflow <name>` entry in `main.nf`, `lib/WorkflowUtils.groovy` (`CANONICAL_STAGES`), and `nextflow_schema.json` so Staged == Continuous parity remains 100%.

---

## 4. Shared Error-Handling & Debugging Libraries (`bin/lib/`)

Every worker script shares consistent exit codes and `CNV_DEBUG=1` verbose tracing (activated automatically via `-profile debug`):
* **Python (`bin/lib/error_handling.py`)**: `setup_logging()`, `run_with_diagnostics()`, `require_file()`, `require_columns()`, standard `sysexits` codes (`65=DATAERR`, `66=NOINPUT`, `74=IOERR`, `137=OOM`), and optional JSON error sidecar (`CNV_ERROR_JSON`).
* **Bash (`bin/lib/common_debug.sh`)**: `cnv_strict_mode` (`set -Eeuo pipefail` + `ERR` trap printing script/line/stack + `set -x` under `CNV_DEBUG=1`), `require_file()`, `require_cmd()`, and `run_with_retry()`.
* **R (`bin/lib/r_error_handling.R`)**: `cnv_init_r_diagnostics()` (full call-stack traceback + GC stats), `cnv_require_file()`, and `cnv_run_safely()`.
* **Nextflow (`-profile debug` & `bin/diagnose_failure.py`)**: Fail-fast on deterministic input/schema errors (`[2, 65, 66, 78, 100]`); automatic linear RAM/time retry on OOM, timeout, dead-node (`Integer.MAX_VALUE`), and signal exits (`[104, 125, 130, 134, 135, 137, 138, 139, 140, 141, 142, 143, 247, 255]`); automated JSON + Markdown failure classification written to `${params.outdir}/pipeline_info/` on `workflow.onError`.
