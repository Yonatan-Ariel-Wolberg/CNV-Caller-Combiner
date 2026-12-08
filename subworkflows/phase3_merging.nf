#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * SUBWORKFLOW: subworkflows/phase3_merging.nf
 * =================================================================================================
 * Part 1, Phase 3 (Stages 7-9) — Intra-Sample Merging, Breakpoint Refinement & Cohort Merging
 *
 *   - Stage 7 : Intra-Sample, Inter-Tool CNV Merging (`Truvari` default or `SURVIVOR`).
 *   - Stage 8 : Breakpoint Refinement (local CNV+SvABA or cloud CNV+DRAGEN SV; zero-attrition
 *               left outer join via `RUN_BREAKPOINT_REFINEMENT`).
 *   - Stage 9 : Inter-Sample Cohort CNV Merging (`MERGE_CONSENSUS_COHORT`).
 *
 * All three stages are also runnable independently via `--workflow merge`, `--workflow refine`,
 * and `--workflow cohort_merge` with identical process parameters (100% Staged == Continuous).
 * =================================================================================================
 */

include { group_caller_vcfs }         from '../modules/common/vcf_helpers.nf'
include { TRUVARI }                   from '../modules/sv-mergers/modules-truvari.nf'
include { SURVIVOR }                  from '../modules/sv-mergers/modules-survivor.nf'
include { RUN_BREAKPOINT_REFINEMENT } from '../modules/refinement/breakpoint-refinement.nf'
include { MERGE_CONSENSUS_COHORT }    from '../modules/consensus/consensus-postprocess.nf'

workflow PHASE3_MERGING {
    take:
        ch_normalised_vcfs   // [ sample_id, vcf ]
        ch_sv_vcfs           // [ sample_id, sv_vcf, sv_tbi ] (may be empty)
        sv_ran               // boolean
        merger_mode          // 'truvari' | 'survivor'

    main:
        grouped_vcfs          = group_caller_vcfs(ch_normalised_vcfs)
        ch_intrasample_merged = Channel.empty()
        ch_intrasample_tbi    = Channel.empty()
        ch_collapsed_vcf      = Channel.empty()

        // -------------------------------------------------------------------------
        // Stage 7: Intra-Sample, Inter-Tool CNV Merging (Truvari or SURVIVOR)
        // -------------------------------------------------------------------------
        if (merger_mode == 'truvari') {
            TRUVARI(grouped_vcfs)
            ch_intrasample_merged = TRUVARI.out.merged_vcf
            ch_intrasample_tbi    = TRUVARI.out.merged_tbi
            ch_collapsed_vcf      = TRUVARI.out.collapsed_vcf
        } else {
            SURVIVOR(grouped_vcfs)
            ch_intrasample_merged = SURVIVOR.out.union_vcf
            ch_intrasample_tbi    = SURVIVOR.out.union_tbi
        }

        // -------------------------------------------------------------------------
        // Stage 8: Breakpoint Refinement (zero-attrition left outer join)
        // -------------------------------------------------------------------------
        ch_refined_intrasample = ch_intrasample_merged
        if (params.get('run_refinement', true) && sv_ran) {
            def ch_to_refine = ch_intrasample_merged
                .join(ch_intrasample_tbi)
                .map { id, vcf, tbi -> [id, vcf, tbi] }
            RUN_BREAKPOINT_REFINEMENT(ch_to_refine, ch_sv_vcfs)
            ch_refined_intrasample = RUN_BREAKPOINT_REFINEMENT.out.refined_vcf.map { id, vcf, tbi -> [id, vcf] }
        }

        // -------------------------------------------------------------------------
        // Stage 9: Inter-Sample Cohort CNV Merging
        // -------------------------------------------------------------------------
        ch_cohort_merged     = Channel.empty()
        ch_cohort_merged_raw = Channel.empty()
        if (!params.get('skip_cohort_merge', false)) {
            MERGE_CONSENSUS_COHORT(ch_refined_intrasample.map { it[1] }.toSortedList { a, b -> a.name <=> b.name })
            ch_cohort_merged_raw = MERGE_CONSENSUS_COHORT.out.merged_vcf
            ch_cohort_merged     = Channel.of('full_cohort').combine(ch_cohort_merged_raw)
        }

    emit:
        grouped_vcfs        = grouped_vcfs
        intrasample_merged  = ch_intrasample_merged
        intrasample_tbi     = ch_intrasample_tbi
        collapsed_vcf       = ch_collapsed_vcf
        refined_intrasample = ch_refined_intrasample
        cohort_merged       = ch_cohort_merged
        cohort_merged_raw   = ch_cohort_merged_raw
}
