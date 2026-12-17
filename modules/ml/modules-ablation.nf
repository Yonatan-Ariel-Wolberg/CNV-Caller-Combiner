#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: modules-ablation.nf (Native Nextflow Linear vs. Pangenome CatBoost Ablation)
 * =================================================================================================
 * Runs containerised, SLURM-scheduled, -resume-cached 8-arm StratifiedGroupKFold CatBoost
 * feature ablations (Arm 0 Linear vs. Arms 1-7 Pangenome + optional zero-shot frozen model)
 * directly from Stage 10 *_features.tsv outputs, eliminating ad-hoc offline analysis scripts.
 * =================================================================================================
 */

/**
 * Runs an 8-arm StratifiedGroupKFold CatBoost feature ablation comparing linear-reference
 * (Arm 0) against pangenome-enriched feature sets (Arms 1-7), with optional paired bootstrap
 * comparisons and zero-shot frozen-model evaluation.
 * Emits: `summary_json`, `arms_tsv`, `bootstrap_tsv`, `importance_tsv`, and `report_md`.
 */
process RUN_CATBOOST_ABLATION {
    tag "${cohort_name}"
    label 'train'
    publishDir "${params.outdir}/catboost_ablation/${cohort_name}", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    // Cohort label, staged pangenome/linear feature folders, truth set, and optional covariates/models
    val cohort_name
    path pg_features, stageAs: 'pg_features/*'
    path lin_features, stageAs: 'lin_features/*'
    path truth_bed
    path probes_bed
    path map_file
    path family_map
    path zero_shot_model

    output:
    tuple val(cohort_name), path("${cohort_name}_ablation_summary.json"), emit: summary_json
    tuple val(cohort_name), path("${cohort_name}_ablation_arms.tsv"), emit: arms_tsv
    tuple val(cohort_name), path("${cohort_name}_paired_bootstrap.tsv"), emit: bootstrap_tsv
    tuple val(cohort_name), path("${cohort_name}_feature_importance.tsv"), emit: importance_tsv
    tuple val(cohort_name), path("${cohort_name}_ablation_report.md"), emit: report_md

    script:
    // Build optional CLI flags only when genuine files (not empty lists or sentinel placeholders) are staged
    def has_lin = lin_features && !(lin_features instanceof Collection && lin_features.isEmpty()) && !(lin_features instanceof nextflow.processor.TaskPath && lin_features.name == 'NO_LINEAR') && lin_features.toString() != 'NO_LINEAR'
    def lin_arg = has_lin ? "--linear-features-dir lin_features" : ""
    def has_probes = probes_bed && !(probes_bed instanceof Collection && probes_bed.isEmpty()) && probes_bed.name != 'NO_BED' && probes_bed.name != 'NO_FILE'
    def probes_arg = has_probes ? "--probes-bed '${probes_bed}'" : ""
    def has_map = map_file && !(map_file instanceof Collection && map_file.isEmpty()) && map_file.name != 'NO_MAP' && map_file.name != 'NO_FILE'
    def map_arg = has_map ? "--map-file '${map_file}'" : ""
    def has_fam = family_map && !(family_map instanceof Collection && family_map.isEmpty()) && family_map.name != 'NO_FAM' && family_map.name != 'NO_FILE'
    def fam_arg = has_fam ? "--family-map '${family_map}'" : ""
    def has_zs = zero_shot_model && !(zero_shot_model instanceof Collection && zero_shot_model.isEmpty()) && zero_shot_model.name != 'NO_MODEL' && zero_shot_model.name != 'NO_FILE'
    def zs_arg = has_zs ? "--zero-shot-model '${zero_shot_model}'" : ""
    // Resolve cross-validation fold count, bootstrap resamples, and RNG seed with deterministic defaults
    def n_folds = (params.get('ablation_n_folds', null) != null) ? (params.ablation_n_folds as int) : 5
    def boot_n  = (params.get('ablation_bootstrap_n', null) != null) ? (params.ablation_bootstrap_n as int) : 1000
    def seed    = (params.get('ablation_seed', null) != null) ? (params.ablation_seed as int) : 42
    """
    #!/bin/bash
    set -euo pipefail
    # Execute containerised 8-arm StratifiedGroupKFold ablation and paired bootstrap evaluation
    python3 "${projectDir}/bin/run_pangenome_catboost_ablation.py" \\
        --cohort-name "${cohort_name}" \\
        --pangenome-features-dir pg_features \\
        ${lin_arg} \\
        --truth-bed "${truth_bed}" \\
        ${probes_arg} \\
        ${map_arg} \\
        ${fam_arg} \\
        ${zs_arg} \\
        --n-folds ${n_folds} \\
        --bootstrap-n ${boot_n} \\
        --seed ${seed} \\
        --threads ${task.cpus} \\
        --output-dir . \\
        --output-prefix "${cohort_name}"
    """

    stub:
    """
    # Create empty placeholder ablation outputs for Nextflow -stub-run validation
    echo '{}' > "${cohort_name}_ablation_summary.json"
    touch "${cohort_name}_ablation_arms.tsv" "${cohort_name}_paired_bootstrap.tsv" "${cohort_name}_feature_importance.tsv" "${cohort_name}_ablation_report.md"
    """
}

/**
 * Subworkflow wrapper invoking RUN_CATBOOST_ABLATION and re-emitting all five ablation deliverables.
 */
workflow CATBOOST_ABLATION {
    take:
        cohort_name_ch
        pg_features_ch
        lin_features_ch
        truth_bed_ch
        probes_bed_ch
        map_file_ch
        family_map_ch
        zero_shot_model_ch

    main:
        // Dispatch containerised ablation job with staged feature directories and optional sidecars
        RUN_CATBOOST_ABLATION(
            cohort_name_ch,
            pg_features_ch,
            lin_features_ch,
            truth_bed_ch,
            probes_bed_ch,
            map_file_ch,
            family_map_ch,
            zero_shot_model_ch
        )

    emit:
        summary_json   = RUN_CATBOOST_ABLATION.out.summary_json
        arms_tsv       = RUN_CATBOOST_ABLATION.out.arms_tsv
        bootstrap_tsv  = RUN_CATBOOST_ABLATION.out.bootstrap_tsv
        importance_tsv = RUN_CATBOOST_ABLATION.out.importance_tsv
        report_md      = RUN_CATBOOST_ABLATION.out.report_md
}
