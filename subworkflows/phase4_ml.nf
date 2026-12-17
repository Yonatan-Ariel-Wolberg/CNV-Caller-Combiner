#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * SUBWORKFLOW: subworkflows/phase4_ml.nf
 * =================================================================================================
 * Part 1, Phase 4 (Stages 10-13) — Feature Extraction, Cohort Feature DB & CatBoost ML Triage
 *
 *   - Stage 10 : Feature Extraction (`FEATURE_EXTRACTION`) — computes biophysical, coverage-ratio,
 *                caller-concordance, and pangenome MAPQ features strictly on post-Stage-8 refined
 *                coordinates.
 *   - Stage 11 : Cohort-Level Feature Database Construction (`BUILD_COHORT_FEATURE_DATABASE`) —
 *                unifies per-sample features with the Stage 9 cohort VCF into DuckDB/SQLite/Parquet.
 *   - Stage 12 : CatBoost Classifier Training (GroupKFold CV when `--truth_labels` is provided).
 *   - Stage 13 : CatBoost in silico Validation & Inference (`RUN_CATBOOST_PREDICT`, supporting
 *                both Pathway CatBoost [ML -> IAF] and Pathway IAF [IAF -> ML], plus frozen diagnostic
 *                models via `--catboost_pretrained_model`).
 *
 * Exports:
 *   - PHASE4_FEATURES_AND_DB : Stages 10-11 (reused identically by continuous and standalone modes).
 *   - PHASE4_CATBOOST        : Stages 12-13 (reused identically by Pathway CatBoost, Pathway IAF, and `--workflow predict`).
 * =================================================================================================
 */

include { build_tool_vcfs_str }           from '../modules/common/vcf_helpers.nf'
include { FEATURE_EXTRACTION }            from '../modules/ml/modules-feature-extraction.nf'
include { BUILD_COHORT_FEATURE_DATABASE } from '../modules/ml/modules-cohort-database.nf'
include { RUN_CATBOOST_PREDICT }          from '../modules/ml/modules-predict.nf'

/**
 * Part 1, Phase 4 feature-engineering subworkflow (Stages 10-11).
 * Assembles per-sample biophysical, coverage, alignment, and caller-concordance inputs
 * for post-Stage-8 refined CNV calls, extracts the multidimensional feature TSVs, and
 * builds the unified cohort feature database (DuckDB / SQLite / Parquet) when cohort
 * merging is active.
 */
workflow PHASE4_FEATURES_AND_DB {
    take:
        ch_refined_intrasample  // [ sample_id, refined_vcf ]
        ch_collapsed_vcf        // [ sample_id, collapsed_vcf ] (empty for SURVIVOR)
        grouped_vcfs            // [ sample_id, [caller_vcfs...] ]
        ch_coverage_cnn         // [ sample_id, cnr_or_cnn ]
        ch_samplesheet_bams     // [ sample_id, bam, bai ]
        ch_cohort_merged        // [ 'full_cohort', cohort_vcf ]
        merger_mode             // 'truvari' | 'survivor'

    main:
        // Resolve optional cohort-wide auxiliary tracks (global BAM fallback, FASTA, targets, mappability)
        def bam_f      = params.get('bam_file', false) ? file(params.bam_file) : []
        def fasta_path = WorkflowUtils.resolveParam(params, 'ref')
        def fasta_f    = fasta_path ? file(fasta_path) : []
        def bed_path   = WorkflowUtils.resolveParam(params, 'probes_bed') ?: params.get('bed_file', null)
        def bed_f      = bed_path ? file(bed_path) : []
        def map_path   = params.get('mappability', params.get('mappability_file', false))
        def map_f      = map_path ? file(map_path) : []

        // Project samplesheet alignments to [sample_id, bam] for left-outer join with merged VCFs
        def ch_persample_bam = ch_samplesheet_bams.map { id, bam, bai -> [id, bam] }
        def feature_inputs_ch

        if (merger_mode == 'truvari') {
            // Truvari mode: join collapsed member VCFs (MatchId provenance) + optional coverage & BAM tracks
            feature_inputs_ch = ch_refined_intrasample
                .join(ch_collapsed_vcf, remainder: true)
                .join(grouped_vcfs)
                .join(ch_coverage_cnn, remainder: true)
                .join(ch_persample_bam, remainder: true)
                .filter { item ->
                    item.size() >= 4 && item[1] != null && item[1] != [] && item[3] != null
                }
                .map { item ->
                    def sample_id     = item[0]
                    def merged_vcf    = item[1]
                    def collapsed_vcf = (item[2] != null) ? item[2] : []
                    def vcfs          = item[3]
                    def cov_file      = (item.size() > 4 && item[4] != null) ? item[4] : []
                    def sample_bam    = (item.size() > 5 && item[5] != null) ? item[5] : bam_f
                    [sample_id, merged_vcf, collapsed_vcf, build_tool_vcfs_str(vcfs), 'truvari',
                     sample_bam, fasta_f, bed_f, map_f, cov_file]
                }
        } else {
            // SURVIVOR mode: collapsed_vcf slot is empty; SUPP_VEC provenance is read from the union VCF
            feature_inputs_ch = ch_refined_intrasample
                .join(grouped_vcfs)
                .join(ch_coverage_cnn, remainder: true)
                .join(ch_persample_bam, remainder: true)
                .filter { item ->
                    item.size() >= 3 && item[1] != null && item[1] != [] && item[2] != null
                }
                .map { item ->
                    def sample_id  = item[0]
                    def merged_vcf = item[1]
                    def vcfs       = item[2]
                    def cov_file   = (item.size() > 3 && item[3] != null) ? item[3] : []
                    def sample_bam = (item.size() > 4 && item[4] != null) ? item[4] : bam_f
                    [sample_id, merged_vcf, [], build_tool_vcfs_str(vcfs), 'survivor',
                     sample_bam, fasta_f, bed_f, map_f, cov_file]
                }
        }

        // Stage 10: Per-Sample Biophysical & Concordance Feature Extraction
        FEATURE_EXTRACTION(feature_inputs_ch)

        // Stage 11: Cohort-Level Feature Database Construction (DuckDB / SQLite / Parquet)
        if (!params.get('skip_cohort_merge', false)) {
            // Stage reference FASTA and probe BED alongside all per-sample feature tables
            def ch_ref_fasta_db = WorkflowUtils.resolveParam(params, 'ref') ? file(WorkflowUtils.resolveParam(params, 'ref')) : []
            def ch_target_bed_db = WorkflowUtils.resolveParam(params, 'probes_bed') ? file(WorkflowUtils.resolveParam(params, 'probes_bed')) : []
            BUILD_COHORT_FEATURE_DATABASE(
                ch_cohort_merged,
                FEATURE_EXTRACTION.out.features_tsv.map { it[1] }.collect(),
                ch_ref_fasta_db,
                ch_target_bed_db
            )
        }

    emit:
        features_tsv = FEATURE_EXTRACTION.out.features_tsv
}

/**
 * Part 1, Phase 4 CatBoost training and in silico validation subworkflow (Stages 12-13).
 * Trains a GroupKFold cross-validated CatBoost classifier when truth labels/BED are supplied,
 * or executes frozen-model diagnostic inference when `--catboost_pretrained_model` is provided,
 * filtering false positives across the supplied cohort or per-sample VCF callsets.
 */
workflow PHASE4_CATBOOST {
    take:
        features_tsv_list   // collected list of *_features.tsv files
        vcfs_for_ml         // collected list of cohort or per-sample VCFs to score

    main:
        // Determine whether supervised training or pretrained inference inputs are configured
        def has_truth_labels  = WorkflowUtils.isParamSet(params, 'truth_labels')
        def has_truth_bed     = WorkflowUtils.isParamSet(params, 'truth_bed')
        def truth_source_path = has_truth_labels ? params.truth_labels : (has_truth_bed ? params.truth_bed : null)
        def has_pretrained_cb = WorkflowUtils.isParamSet(params, 'catboost_pretrained_model')
        def run_catboost      = !params.skip_ml_training && (truth_source_path != null || has_pretrained_cb)

        // Default to empty output channels when ML triage is bypassed
        ch_predicted = Channel.empty()
        ch_model     = Channel.empty()
        ch_scored    = Channel.empty()
        ch_perf      = Channel.empty()

        if (!run_catboost) {
            log.info "[Phase 4 | Stages 12-13] Skipping CatBoost classifier (skip_ml_training=${params.skip_ml_training}, truth_labels=${has_truth_labels}, truth_bed=${has_truth_bed}, catboost_pretrained_model=${has_pretrained_cb})."
        } else {
            // Stage optional truth labels, probe BED, and sample-ID crosswalk map into CatBoost runner
            def ch_truth  = Channel.value(truth_source_path ? file(truth_source_path) : [])
            def probes_p  = WorkflowUtils.resolveParam(params, 'probes_bed')
            def ch_probes = Channel.value(probes_p ? file(probes_p) : [])
            def map_f     = (params.get('map_file', false) && file(params.map_file).exists()) ? file(params.map_file) : []

            // Execute CatBoost GroupKFold training / OOF validation or zero-shot pretrained scoring
            RUN_CATBOOST_PREDICT(
                features_tsv_list,
                vcfs_for_ml,
                ch_truth,
                ch_probes,
                Channel.value(map_f)
            )
            ch_predicted = RUN_CATBOOST_PREDICT.out.predicted_vcfs
            ch_model     = RUN_CATBOOST_PREDICT.out.model
            ch_scored    = RUN_CATBOOST_PREDICT.out.scored_candidates
            ch_perf      = RUN_CATBOOST_PREDICT.out.predicted_performance
        }

    emit:
        predicted_vcfs        = ch_predicted
        model                 = ch_model
        scored_candidates     = ch_scored
        predicted_performance = ch_perf
}
