# Machine Learning Training & Prediction (CatBoost & XGBoost)

## Methodology
**CNV-Caller-Combiner** uses gradient-boosted decision trees — **CatBoost** (default) with optional **XGBoost** comparison — to suppress multi-caller false positives while preserving rare pathogenic CNVs:
* **Chromosome-Agnostic 40-Feature Core**: Trains on 40 chromosome-agnostic biophysical, read-depth $\log_2$ ratio, target-geometry, and multi-caller concordance features (`chrom_encoded` permanently ablated to prevent spatial leakage), with optional top-$k$ biophysical feature selection (`params.catboost_n_features = 12`).
* **Strict Patient-Stratified Nested Cross-Validation (`GroupKFold`)**: Groups all candidate segments by `sample_id` during 5-fold CV and nests all preprocessing and Optuna hyperparameter tuning (`params.catboost_n_trials = 30`, optimising `PRAUC`) strictly inside each training fold to prevent data leakage.
* **Dual-Pathway Integration (`--ml_pathway`)**:
  - **Pathway CatBoost (default; CLI `catboost` / legacy `B`)**: Runs CatBoost *in silico* validation ($\hat{p}_w \ge 0.50$) on the full $k \ge 1$ union callset before adaptive cohort-internal allele frequency gating (separating Analytical Validity from Clinical Utility).
  - **Pathway IAF (optional high-throughput; CLI `iaf` / legacy `A`)**: Applies cohort-internal AF filtering prior to CatBoost prioritisation.
* **Explainability**: Generates TreeSHAP per-variant attributions for clinical auditability.

---

## Processes in this module
Implemented in `modules/ml/modules-train.nf` (subworkflow `TRAIN`) and `modules/ml/modules-predict.nf`:

| Process | Label | Function |
| :--- | :--- | :--- |
| `TRAIN_XGBOOST` | `train` | Trains and cross-validates the CatBoost (default) or XGBoost classifier with fold-nested Optuna tuning, TreeSHAP importance, and PR/ROC evaluation metrics. |
| `RUN_CATBOOST_PREDICT` | `train` | Scores unlabelled cohort candidate variants using a trained model, emitting calibrated probability scores (`ML_SCORE`) and filtered VCF/TSV callsets ($\hat{p}_w \ge$ `params.catboost_threshold`). |

---

## Required parameters
* `workflow`: `train` (for training) or invoked automatically in Phase 4 of `local` / `full` / `diagnostic`
* `--features_dir`: Directory containing per-sample `*_features.tsv` feature matrices.
* `--truth_labels`: Tab-delimited truth-label TSV (`sample_id`, `chrom`, `start`, `end`, `cnv_type`, `truth_label`).
* `--outdir`: Output directory.

### Key tuning parameters
* `--ml_pathway`: `'B'` (default: ML -> IAF) or `'A'` (IAF -> ML).
* `--catboost_threshold`: Classification probability threshold (default: `0.5`).
* `--catboost_select_features`: Enable biophysical feature selection (default: `true`, `--catboost_n_features 12`).
* `--catboost_tune_hyperparameters`: Enable fold-nested Optuna tuning (default: `true`, `--catboost_n_trials 30`, `--catboost_eval_metric PRAUC`).

---

## Output Files
* `out_TRAIN/catboost_model.cbm` (and CV metrics / SHAP plots): Trained production model and evaluation artefacts.
* `out_PREDICT/cohort_ml_validated.vcf.gz`: CatBoost-prioritised VCF annotated with `ML_SCORE`.
