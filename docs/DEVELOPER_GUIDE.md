# Developer & Modification Guide (`CNV-Caller-Combiner`)

This guide helps **both new developers** making small parameter edits **and senior pipeline engineers** adding new callers, machine-learning features, or clinical modules.

---

## 1. Modular 20-Stage Architecture (Where Everything Lives)

`main.nf` acts as a thin CLI router (~680 lines). It delegates work to a shared Groovy helper library and six phase subworkflows that match the **2-Part, 8-Phase, 20-Stage** architecture ([docs/ARCHITECTURE_20_STAGES.md](ARCHITECTURE_20_STAGES.md)).

> **Companion PhD thesis mapping:** The companion PhD thesis groups this 2-Part, 8-Phase, 20-Stage runtime layout into a consolidated **2-Part, 7-Phase, 17-Stage** taxonomy (combining Stages 1–3, grouping Stages 4–5, and pairing evaluation and clinical annotation steps).

```text
CNV-Caller-Combiner/
├── main.nf                               # Thin CLI router, pre-flight validation & lifecycle hooks
├── lib/
│   └── WorkflowUtils.groovy              # Canonical 20-stage map, param aliases, caller flags & --help
├── subworkflows/
│   ├── phase1_preprocessing.nf           # Part 1, Phase 1 (Stages 1–3): HPRC v2.1 pangenome/BAM, QC, Mosdepth BED
│   ├── phase2_calling.nf                 # Part 1, Phase 2 (Stages 4–6): 6 local + DRAGEN + SvABA, filter, L-W norm
│   ├── phase3_merging.nf                 # Part 1, Phase 3 (Stages 7–9): Truvari/SURVIVOR, refine, cohort merge
│   ├── phase4_ml.nf                      # Part 1, Phase 4 (Stages 10–13): Features, DuckDB/SQLite, CatBoost & ablation
│   ├── phase5_evaluation.nf              # Part 1, Phase 5 (Stages 14–15): Quality metrics, funnel & dual-track eval
│   └── phase6_to_8_clinical.nf           # Part 2, Phases 6–8 (Stages 16–20): Pre-IAF quarantine, IAF, AnnotSV, ClassifyCNV, functional_scoring, phen2gene, SeeNV, IGV
├── modules/                              # Atomic Nextflow DSL2 processes (including denet telemetry & pangenome)
├── containers/                           # 28/28 SHA-256 locked containers (27 local + optional cloud DRAGEN icav2-cli)
├── conf/
│   ├── resources.config                  # CPU, RAM, walltime, scratch closures & transient retry logic
│   ├── executors.config                  # SLURM, PBS, SGE, AWS/GCP/Azure, Docker/Podman/Apptainer & denet profiles
│   └── test.config                       # Self-contained chr22 smoke-test defaults (`-profile test`)
├── bin/                                  # Worker scripts (Python/R/Bash) & shared libraries (`bin/lib/`)
└── tests/                                # 1,390+ pytest unit, contract, portability & stub-run regression tests
```

### Key Standalone Analysis & Telemetry Modes
* **Frequency-agnostic clinical scoring (`--workflow functional_scoring`):** Scores AnnotSV outputs using StrVCTVRE v1.10, Collins pHaplo/pTriplo, EBI DDG2P, and intrinsic gene constraint without external allele frequency priors.
* **Offline phenotype prioritisation (`--workflow phen2gene`):** Ranks patient CNVs from an HPO manifest using offline Phen2Gene v1.2.3 and bundled H2GKB knowledge bases.
* **Native feature ablation (`--workflow ablation`):** Runs a containerised 8-arm `StratifiedGroupKFold` linear vs. pangenome CatBoost ablation directly from Stage 10 feature TSVs.
* **Process-tree telemetry (`-profile denet`):** Wraps tasks with `denet` (see `modules/telemetry/modules-denet.nf`), aggregates traces via `bin/aggregate_denet_telemetry.py`, and generates right-sized Nextflow rules via `bin/optimise_resources_from_denet.py`.

---

## 2. Quick Lookup: Where to Edit Common Concerns

| What You Want to Change | File to Edit | `-resume` Safe? |
| :--- | :--- | :---: |
| **Per-process CPU, RAM, walltime, or scratch** | `conf/resources.config` | Yes |
| **HPC scheduler, Cloud, Container, FIPS, or `denet` profiles** | `conf/executors.config` | Yes |
| **Quality filter presets (`balanced`, `high_precision`, `max_sensitivity`)** | `nextflow.config` (or CLI flags like `--canoes_q_some_min`) | Re-runs Stage 5+ only |
| **Container versions & SHA-256 lockfile (`28/28` images)** | `containers/container_manifest.lock.json` + `nextflow.config` | Only affected tool |
| **CLI aliases, caller toggles, or 20-stage metadata** | `lib/WorkflowUtils.groovy` + `nextflow_schema.json` | Yes |
| **Phase wiring or standalone modes (`ablation`, `functional_scoring`, `phen2gene`)** | `subworkflows/phase*.nf` + `main.nf` | Only downstream stages |
| **A single tool command or helper script** | `modules/<category>/<tool>.nf` + `bin/<script>` | Only affected tool |

---

## 3. Five Copy-Paste Modification Recipes

### Recipe 1 (Beginner): Tune a Filtering Threshold or Memory Limit Without Touching Core Code
Use CLI flags or a small `-c my_overrides.config` file instead of editing core configs. That keeps upgrades and `-resume` runs clean:

```bash
# Override a Stage 5 threshold on the command line (reuses cached Stage 4 VCFs with -resume)
nextflow run main.nf -profile slurm,apptainer,medium,balanced \
  --workflow local -params-file my_params.json \
  --canoes_q_some_min 95 --exomedepth_bf_min 20 -resume
```

To raise memory for one process (such as `XHMM_DISCOVER`) without changing `conf/resources.config`:

```groovy
// my_overrides.config -> pass via `-c my_overrides.config`
process {
    withName: '.*XHMM_DISCOVER' {
        memory = { 48.GB * task.attempt }
    }
}
```

### Recipe 2 (Beginner): Run the 30-Second Verification Suite Before Committing Changes
Run three quick local checks before you commit. None of them need an HPC cluster:

```bash
# 1. Check that Nextflow compiles all configs, lib/, and subworkflows/
nextflow config -profile slurm,apptainer,medium,balanced > /dev/null && echo "CONFIG OK"

# 2. Run the self-contained synthetic chr22 smoke test (stub-run < 10s, or live with docker/apptainer)
nextflow run main.nf -profile test -stub-run

# 3. Run core Python regression tests (full suite has 1,390+ pytest checks)
pytest -q tests/test_main_workflow.py tests/test_fips_portability_and_resources.py \
          tests/test_module_docs.py tests/test_readme_use_case_errors.py
```

### Recipe 3 (Senior Scientist): Add an 8th CNV Caller End-to-End
Follow this 6-step checklist:

1. **Pin its container:** Add the OCI image URI and SHA-256 digest to `containers/container_manifest.lock.json` (`28/28` current images are locked). Add a `withLabel: '<newcaller>'` block in `nextflow.config` using `resolveContainer(..., params.get('offline_sif_dir', ''))`.
2. **Right-size resources:** Add CPU, RAM, and walltime rules in `conf/resources.config` using `clampResource(...)`. Verify real usage later with `-profile ...,denet`.
3. **Create the atomic module:** Add `modules/callers/modules-<newcaller>.nf`. Emit `sorted_vcf` (`*.raw.<newcaller>.cnv.vcf.gz`) and support `params.reference_samples` for Stage 2 Soft QC parity.
4. **Wire Stage 5 filter and Stage 6 normalisation:**
   * Add `FILTER_<NEWCALLER>_QUALITY` in `modules/filters/quality-filters.nf`.
   * Add its raw confidence metric mapping to `bin/normalise_cnv_caller_quality_scores.py`.
5. **Register in orchestration:**
   * Add `'<newcaller>_dir'` to `CALLER_DIR_PARAMS` and `'<NEWCALLER>'` to `VALID_NORMALISE_CALLERS` in `lib/WorkflowUtils.groovy`.
   * Add the caller $\to$ filter $\to$ normalise block in `subworkflows/phase2_calling.nf` (both `PHASE2_CALLING` and `PHASE2_FILTER_NORMALISE`).
   * Add `case '<newcaller>':` in `main.nf` and declare all new parameters in `nextflow_schema.json`.
6. **Document and test:** Add `docs/modules/<newcaller>.md` (with `## Methodology`, `## Processes in this module`, and `## Required parameters`) and add unit tests under `tests/`.

### Recipe 4 (Senior Scientist): Add a New Biophysical Feature to CatBoost (Stages 10–13)
1. **Compute the feature:** Add your deterministic calculation in `bin/feature_extraction.py`. Guard against `NaN`, `Inf`, and zero denominators using `bin/lib/error_handling.py`.
2. **Update the feature contract:** Register the column in `bin/train_predict_catboost.py`. Keep models chromosome-agnostic and never add clinical pathogenicity priors or target-leaking tags.
3. **Verify zero schema drift:** Run `pytest -q tests/test_feature_extraction_module.py tests/test_catboost_*.py`. If you distribute a frozen diagnostic `.cbm` bundle, rebuild it with matching feature-schema metadata and optionally benchmark the feature with `--workflow ablation`.

### Recipe 5 (Senior Scientist): Add a New Part 2 Clinical Annotator or Visualiser (Stages 17–20)
1. **Create the atomic module:** Place it under `modules/annotation/` or `modules/visualization/` with a pinned container `label`. Use strict carrier-only VCF slicing so one patient's calls never appear on another patient's BAM.
2. **Wire into `subworkflows/phase6_to_8_clinical.nf`:** Call the process inside `PHASE7_ANNOTATE_AND_SCORE` (alongside AnnotSV, ClassifyCNV, `functional_scoring`, and `phen2gene`) or `PHASE8_VISUALISE` (alongside SeeNV and IGV), and emit its output channel.
3. **Expose standalone:** Add a matching `--workflow <name>` route in `main.nf`, register it in `lib/WorkflowUtils.groovy` (`CANONICAL_STAGES`), and add its options to `nextflow_schema.json` so Staged == Continuous parity stays 100%.

---

## 4. Shared Error-Handling & Debugging Libraries (`bin/lib/`)

Every worker script shares uniform exit codes and `CNV_DEBUG=1` verbose tracing (enabled automatically with `-profile debug`):

* **Python (`bin/lib/error_handling.py`):** Provides `setup_logging()`, `run_with_diagnostics()`, `require_file()`, `require_columns()`, standard `sysexits` codes (`65=DATAERR`, `66=NOINPUT`, `74=IOERR`, `137=OOM`), and an optional JSON error sidecar (`CNV_ERROR_JSON`).
* **Bash (`bin/lib/common_debug.sh` & `bin/lib/slurm_checkpoint.sh`):** Provides `cnv_strict_mode` (`set -Eeuo pipefail`, `ERR` line/stack trap, and `set -x` under `CNV_DEBUG=1`), `require_file()`, `require_cmd()`, `run_with_retry()`, and SLURM checkpoint/requeue helpers.
* **R (`bin/lib/r_error_handling.R`):** Provides `cnv_init_r_diagnostics()` (full call-stack traceback and GC stats), `cnv_require_file()`, and `cnv_run_safely()`.
* **Nextflow (`-profile debug`, `-profile denet`, & `bin/diagnose_failure.py`):** Fails fast on deterministic input or schema errors (`[2, 65, 66, 78, 100]`). Automatically retries OOM, timeout, dead-node (`Integer.MAX_VALUE`), and signal exits (`[104, 125, 130, 134, 135, 137, 138, 139, 140, 141, 142, 143, 247, 255]`) with linear RAM and time scaling. Writes automated JSON and Markdown failure reports to `${params.outdir}/pipeline_info/` on `workflow.onError`.
