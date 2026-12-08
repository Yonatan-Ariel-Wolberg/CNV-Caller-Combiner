#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * SUBWORKFLOW: subworkflows/phase5_evaluation.nf
 * =================================================================================================
 * Part 1, Phase 5 (Stages 14-15) — Quality Metric Assessment & Truthset Performance Evaluation
 *
 *   - Stage 14 : Quality Metric Extraction, Calculation & Plotting across all callset checkpoints
 *                (`ASSESS_CALLSET_QUALITY_METRICS`, `COMPILE_ALL_STAGES_QUALITY_REPORT`,
 *                `GENERATE_ATTRITION_FUNNEL`).
 *   - Stage 15 : Performance Metric Calculation & Plotting (`EVALUATE_COMPARATIVE` +
 *                `EVALUATE_ANALYTICAL_VALIDITY_COMBOS`) — executes automatically whenever a CNV
 *                truthset (`--truth_bed`) and target BED (`--probes_bed`) are supplied.
 * =================================================================================================
 */

include {
    EVALUATE_COMPARATIVE;
    EVALUATE_ANALYTICAL_VALIDITY_COMBOS
} from '../modules/evaluation/performance-metric-evaluation.nf'

include {
    ASSESS_CALLSET_QUALITY_METRICS;
    COMPILE_ALL_STAGES_QUALITY_REPORT;
    GENERATE_ATTRITION_FUNNEL
} from '../modules/evaluation/quality-metric-evaluation.nf'

workflow PHASE5_EVALUATION {
    take:
        raw_vcfs_comp
        filtered_vcfs_comp
        normalised_vcfs_comp
        ch_intrasample_merged
        ch_refined_intrasample
        ch_cohort_merged_raw
        ch_catboost_predicted
        ch_af_filtered
        ch_annotated_vcf
        ch_classifycnv_scored
        ch_acmg_vcfs
        caller_count
        sv_ran
        ran_catboost
        is_pathway_b
        merger_mode

    main:
        def qc_str       = params.get('run_qc', false) ? "QC" : "NoQC"
        def is_mosdepth  = (params.probes_bed ?: '').toString().contains('mosdepth') || (params.standard_bed ?: '').toString().contains('mosdepth')
        def bed_str      = is_mosdepth ? "Mosdepth" : "Control"
        def merger_str   = merger_mode.toUpperCase()
        def label_suffix = "_${bed_str}_${qc_str}_${merger_str}"

        def all_evals         = Channel.empty()
        def all_quality_evals = Channel.empty()

        // Checkpoint 1: Raw CNV Callset (Stage 4)
        all_evals         = all_evals.mix(raw_vcfs_comp.map { label, f -> ["1_raw_${label}${label_suffix}", f] })
        all_quality_evals = all_quality_evals.mix(raw_vcfs_comp.map { label, f -> ["1_raw_${label}", f] })

        // Checkpoint 2: Quality-Filtered CNV Callset (Stage 5)
        all_evals         = all_evals.mix(filtered_vcfs_comp.map { label, f -> ["2_quality_filtered_${label}${label_suffix}", f] })
        all_quality_evals = all_quality_evals.mix(filtered_vcfs_comp.map { label, f -> ["2_quality_filtered_${label}", f] })

        // Checkpoint 3: Quality-Normalised CNV Callset (Stage 6)
        all_evals         = all_evals.mix(normalised_vcfs_comp.map { label, f -> ["3_normalised_${label}${label_suffix}", f] })
        all_quality_evals = all_quality_evals.mix(normalised_vcfs_comp.map { label, f -> ["3_normalised_${label}", f] })

        if (caller_count >= 1) {
            // Checkpoint 4: Intra-Sample Inter-Tool Merged Callset (Stage 7)
            all_evals         = all_evals.mix(ch_intrasample_merged.map { sample_id, f -> ["4_merged_intrasample${label_suffix}", f] })
            all_quality_evals = all_quality_evals.mix(ch_intrasample_merged.map { sample_id, f -> ["4_merged_intrasample", f] })

            // Checkpoint 5: Breakpoint-Refined Callset (Stage 8)
            if (params.get('run_refinement', true) && sv_ran) {
                all_evals         = all_evals.mix(ch_refined_intrasample.map { sample_id, f -> ["5_refined_intrasample${label_suffix}", f] })
                all_quality_evals = all_quality_evals.mix(ch_refined_intrasample.map { sample_id, f -> ["5_refined_intrasample", f] })
            }

            // Checkpoint 6: Inter-Sample Cohort Merged Callset (Stage 9)
            if (!params.get('skip_cohort_merge', false)) {
                all_evals         = all_evals.mix(ch_cohort_merged_raw.map { f -> ["6_cohort_merged${label_suffix}", f] })
                all_quality_evals = all_quality_evals.mix(ch_cohort_merged_raw.map { f -> ["6_cohort_merged", f] })
            }

            def ch_catboost_vcfs = ch_catboost_predicted.flatten().filter { f -> !f.name.endsWith('.tbi') && !f.name.endsWith('.csi') }
            if (is_pathway_b) {
                // Pathway B (Canonical): Stage 13 CatBoost -> Stage 16 IAF
                if (ran_catboost) {
                    all_evals         = all_evals.mix(ch_catboost_vcfs.map { f -> ["7_insilico_validated${label_suffix}", f] })
                    all_quality_evals = all_quality_evals.mix(ch_catboost_vcfs.map { f -> ["7_insilico_validated", f] })
                }
                if (!params.get('skip_cohort_merge', false) && !params.get('skip_af_filtering', false)) {
                    all_evals         = all_evals.mix(ch_af_filtered.map { run_name, f -> ["8_af_filtered${label_suffix}", f] })
                    all_quality_evals = all_quality_evals.mix(ch_af_filtered.map { run_name, f -> ["8_af_filtered", f] })
                }
            } else {
                // Pathway A (Alternative): Stage 16 IAF -> Stage 13 CatBoost
                if (!params.get('skip_cohort_merge', false) && !params.get('skip_af_filtering', false)) {
                    all_evals         = all_evals.mix(ch_af_filtered.map { run_name, f -> ["7_af_filtered${label_suffix}", f] })
                    all_quality_evals = all_quality_evals.mix(ch_af_filtered.map { run_name, f -> ["7_af_filtered", f] })
                }
                if (ran_catboost) {
                    all_evals         = all_evals.mix(ch_catboost_vcfs.map { f -> ["8_insilico_validated${label_suffix}", f] })
                    all_quality_evals = all_quality_evals.mix(ch_catboost_vcfs.map { f -> ["8_insilico_validated", f] })
                }
            }

            // Checkpoint 9: AnnotSV Variant Annotated Callset (Stage 17)
            all_evals         = all_evals.mix(ch_annotated_vcf.map { run_name, f -> ["9_annotsv_annotated${label_suffix}", f] })
            all_quality_evals = all_quality_evals.mix(ch_annotated_vcf.map { run_name, f -> ["9_annotsv_annotated", f] })

            // Checkpoint 10: ClassifyCNV Scored Callset (Stage 18)
            all_evals         = all_evals.mix(ch_classifycnv_scored.map { run_name, f -> ["10_classifycnv_scored${label_suffix}", f] })
            all_quality_evals = all_quality_evals.mix(ch_classifycnv_scored.map { run_name, f -> ["10_classifycnv_scored", f] })

            // ACMG-Stratified Quality Checkpoints (default-enabled unless --skip_acmg_stratification true)
            if (!params.get('skip_acmg_stratification', false)) {
                def ch_acmg_qual = ch_acmg_vcfs.map { run_name, files -> files }.flatten().map { f ->
                    def score = f.name.replaceAll(/^ACMG/, '').replaceAll(/\..*/, '')
                    ["ACMG_${score}", f]
                }
                all_quality_evals = all_quality_evals.mix(ch_acmg_qual)
            }
        }

        // Stage 14: Quality Metric Extraction, Summary Compilation & Attrition Funnel
        def probes_p_qual        = WorkflowUtils.resolveParam(params, 'probes_bed')
        def probes_f_qual        = probes_p_qual ? file(probes_p_qual) : []
        def grouped_quality_in   = all_quality_evals.groupTuple()
        ASSESS_CALLSET_QUALITY_METRICS(grouped_quality_in, probes_f_qual)

        // Stage 15: Performance Metric Evaluation (only if CNV truthset is provided)
        def comp_probes_path = WorkflowUtils.resolveParam(params, 'probes_bed')
        if (params.get('truth_bed', false) && comp_probes_path) {
            def truth_f    = file(params.truth_bed)
            def probes_f   = file(comp_probes_path)
            def map_f_eval = (params.get('map_file', false) && file(params.map_file).exists()) ? file(params.map_file) : []
            EVALUATE_COMPARATIVE(all_evals, truth_f, probes_f)
            def comp_reports_ch   = EVALUATE_COMPARATIVE.out.performance_reports.map { it instanceof List ? it[-1] : it }
            def all_stage_reports = ASSESS_CALLSET_QUALITY_METRICS.out.summary_file.mix(comp_reports_ch).toSortedList { a, b -> a.name <=> b.name }
            COMPILE_ALL_STAGES_QUALITY_REPORT(all_stage_reports)
            GENERATE_ATTRITION_FUNNEL(all_stage_reports)
            if (params.get('run_combinatorial_stage_eval', true)) {
                EVALUATE_ANALYTICAL_VALIDITY_COMBOS(all_stage_reports, truth_f, probes_f, map_f_eval)
            }
        } else {
            def qual_only_reports = ASSESS_CALLSET_QUALITY_METRICS.out.summary_file.toSortedList { a, b -> a.name <=> b.name }
            COMPILE_ALL_STAGES_QUALITY_REPORT(qual_only_reports)
            GENERATE_ATTRITION_FUNNEL(qual_only_reports)
        }
}
