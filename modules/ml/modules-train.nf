#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// =====================================================================================
// GLOBAL FILE INSTANTIATION
// =====================================================================================
outdir = file(params.outdir, type: 'dir')

// =====================================================================================
// PROCESS: TRAIN XGBOOST CLASSIFIER
// =====================================================================================
//
// Trains a gradient-boosted tree classifier (XGBoost) on the CNV feature
// matrices produced by the feature_extraction workflow.
//
// All *_features.tsv files staged into the process working directory are
// discovered automatically, so the caller simply collects every
// EXTRACT_FEATURES output into a single channel before calling this process.
//
// Input tuple layout:
//   path  features_tsv_files -- collected list of *_features.tsv files
//   path  truth_labels       -- TSV with columns: sample_id, chrom, start, end,
//                               cnv_type, truth_label  (1 = true CNV, 0 = false positive)
//   val   probes_bed         -- optional BED file path (CHR, START, END) used for
//                               probe-overlap fallback matching when CNV
//                               coordinates differ between features/truth labels
//
// Outputs:
//   model  -- trained XGBoost model saved in JSON format (cnv_model.json)
//   report -- plain-text training summary (training_report.txt)
//   roc_plot / pr_plot -- ROC and precision-recall curve plots (SVG)
//   roc_data / pr_data -- ROC and precision-recall points (TSV)
//   shap_values -- per-call SHAP values (TSV)
//   shap_summary_plot / shap_beeswarm_plot -- SHAP summary plots (SVG)

process TRAIN_XGBOOST {
    tag "train"
    label 'train'
    publishDir "${outdir}/out_TRAIN", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path(features_tsv_files)
    path(truth_labels)
    path(probes_bed)
    path(map_file)

    output:
    path("cnv_model.json"),      emit: model
    path("training_report.txt"), emit: report
    path("roc_curve.svg"),       emit: roc_plot
    path("pr_curve.svg"),        emit: pr_plot
    path("roc_curve.tsv"),       emit: roc_data
    path("pr_curve.tsv"),        emit: pr_data
    path("shap_values.tsv"),     emit: shap_values
    path("shap_summary_bar.svg"), emit: shap_summary_bar_plot
    path("shap_summary_beeswarm.svg"), emit: shap_beeswarm_plot

    script:
    def has_probes = probes_bed && !(probes_bed instanceof Collection && probes_bed.isEmpty()) && probes_bed.name != 'NO_BED' && probes_bed.name != 'NO_FILE'
    def probes_arg = has_probes ? "--probes_bed '${probes_bed}'" : ""
    def has_map    = map_file && !(map_file instanceof Collection && map_file.isEmpty()) && map_file.name != 'NO_MAP' && map_file.name != 'NO_FILE'
    def map_arg    = has_map ? "--map_file '${map_file}'" : ""
    def classifier = params.get('ml_classifier', 'catboost')
    """
    set -euo pipefail

    # Strict container immutability check: fail fast rather than invoking live package managers
    python3 -c "import catboost, xgboost, sklearn, pandas, numpy" || {
        echo "ERROR: Required ML dependencies (catboost, xgboost, sklearn, pandas, numpy) missing from container." >&2
        echo "Rebuild the immutable container image (${params.train_container}) rather than installing at runtime." >&2
        exit 1
    }

    python3 ${projectDir}/benchmarks/model_comparisons/train_xgboost.py \\
        --features_dir   '.' \\
        --truth_labels   '${truth_labels}' \\
        ${probes_arg} \\
        ${map_arg} \\
        --classifier     '${classifier}' \\
        --output_model   cnv_model.json \\
        --output_report  training_report.txt \\
        --output_roc_plot roc_curve.svg \\
        --output_pr_plot  pr_curve.svg \\
        --output_roc_data roc_curve.tsv \\
        --output_pr_data  pr_curve.tsv \\
        --output_shap_values shap_values.tsv \\
        --output_shap_summary_plot shap_summary_bar.svg \\
        --output_shap_beeswarm_plot shap_summary_beeswarm.svg
    """
}

// =====================================================================================
// PROCESS: TRAIN CATBOOST CLASSIFIER (CANONICAL PATHWAY B TRAIN-ONLY ENGINE; D05)
// =====================================================================================
// Executes the exact same bin/train_predict_catboost.py training, nested GroupKFold CV,
// Optuna tuning, TreeSHAP feature selection, and Platt calibration pipeline as continuous
// Stage 12 (RUN_CATBOOST_PREDICT), serializing catboost_model.cbm + calibration sidecar
// for downstream staged inference (--workflow predict --catboost_pretrained_model).
process TRAIN_CATBOOST {
    tag "train_catboost"
    label 'train'
    publishDir "${outdir}/out_TRAIN", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path(features_tsv_files)
    path(truth_labels)
    path(probes_bed)
    path(map_file)

    output:
    path("catboost_model.cbm"),                    emit: model
    path("catboost_model.calibration.json"),       emit: calibrator, optional: true
    path("catboost_prediction_summary.txt"),       emit: report
    path("catboost_roc_data.tsv"),                 emit: roc_data, optional: true
    path("catboost_pr_data.tsv"),                  emit: pr_data, optional: true
    path("catboost_shap_values.tsv"),              emit: shap_values, optional: true
    path("selected_features.txt"),                 emit: selected_features, optional: true
    path("best_hyperparameters.json"),             emit: best_hyperparameters, optional: true
    path("catboost_scored_candidates.tsv"),        emit: scored_candidates, optional: true
    path("catboost_predicted_performance.txt"),    emit: predicted_performance, optional: true
    path("catboost_bootstrap_metrics.tsv"),        emit: bootstrap_metrics, optional: true
    path("catboost_bootstrap_metrics_comparison.md"), emit: bootstrap_comparison, optional: true

    script:
    def has_probes = probes_bed && !(probes_bed instanceof Collection && probes_bed.isEmpty()) && probes_bed.name != 'NO_BED' && probes_bed.name != 'NO_FILE'
    def probes_arg = has_probes ? "--probes-bed '${probes_bed}'" : ""
    def has_map    = map_file && !(map_file instanceof Collection && map_file.isEmpty()) && map_file.name != 'NO_MAP' && map_file.name != 'NO_FILE'
    def map_arg    = has_map ? "--map-file '${map_file}'" : ""
    def metric_arg = "--eval-metric ${params.get('catboost_eval_metric', 'PRAUC')}"
    def tune_arg   = params.get('catboost_tune_hyperparameters', true) ? "--tune-hyperparameters --n-trials ${params.get('catboost_n_trials', 30)}" : ""
    def sel_arg    = params.get('catboost_select_features', true) ? "--select-features --n-features ${params.get('catboost_n_features', 12)}" : ""
    def excl_pg    = params.get('catboost_exclude_pangenome_features', false) ? "--exclude-pangenome-features" : ""
    """
    set -euo pipefail
    python3 "${projectDir}/bin/train_predict_catboost.py" \\
        --features-dir . \\
        --train-only \\
        --truth-labels '${truth_labels}' \\
        --output-dir . \\
        --threshold ${params.get('catboost_threshold', 0.5)} \\
        ${metric_arg} \\
        ${tune_arg} \\
        ${sel_arg} \\
        ${excl_pg} \\
        ${probes_arg} \\
        ${map_arg}
    """
}

// =====================================================================================
// SUB-WORKFLOW
// =====================================================================================

workflow TRAIN {
    take:
        features_tsv_ch
        truth_labels_ch
        probes_bed_ch

    main:
        features_tsv_ch.ifEmpty { error "TRAIN received no feature TSV files. Check that features_tsv_ch is not empty." }
        def map_f   = (params.get('map_file', false) && file(params.map_file).exists()) ? file(params.map_file) : []
        def backend = (params.get('ml_backend', 'catboost') ?: 'catboost').toString().trim().toLowerCase()

        if (backend == 'xgboost') {
            TRAIN_XGBOOST(features_tsv_ch.collect(), truth_labels_ch, probes_bed_ch, Channel.value(map_f))
            ch_model       = TRAIN_XGBOOST.out.model
            ch_calibrator  = Channel.empty()
            ch_report      = TRAIN_XGBOOST.out.report
            ch_roc_plot    = TRAIN_XGBOOST.out.roc_plot
            ch_pr_plot     = TRAIN_XGBOOST.out.pr_plot
            ch_roc_data    = TRAIN_XGBOOST.out.roc_data
            ch_pr_data     = TRAIN_XGBOOST.out.pr_data
            ch_shap_values = TRAIN_XGBOOST.out.shap_values
            ch_shap_bar    = TRAIN_XGBOOST.out.shap_summary_bar_plot
            ch_shap_bee    = TRAIN_XGBOOST.out.shap_beeswarm_plot
        } else {
            TRAIN_CATBOOST(features_tsv_ch.collect(), truth_labels_ch, probes_bed_ch, Channel.value(map_f))
            ch_model       = TRAIN_CATBOOST.out.model
            ch_calibrator  = TRAIN_CATBOOST.out.calibrator
            ch_report      = TRAIN_CATBOOST.out.report
            ch_roc_plot    = Channel.empty()
            ch_pr_plot     = Channel.empty()
            ch_roc_data    = TRAIN_CATBOOST.out.roc_data
            ch_pr_data     = TRAIN_CATBOOST.out.pr_data
            ch_shap_values = TRAIN_CATBOOST.out.shap_values
            ch_shap_bar    = Channel.empty()
            ch_shap_bee    = Channel.empty()
        }

    emit:
        model                 = ch_model
        calibrator            = ch_calibrator
        report                = ch_report
        roc_plot              = ch_roc_plot
        pr_plot               = ch_pr_plot
        roc_data              = ch_roc_data
        pr_data               = ch_pr_data
        shap_values           = ch_shap_values
        shap_summary_bar_plot = ch_shap_bar
        shap_beeswarm_plot    = ch_shap_bee
}
