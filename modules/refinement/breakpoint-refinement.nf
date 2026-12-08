#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =============================================================================
 * MODULE: REFINE_CONSENSUS_BREAKPOINTS
 * SINGLE RESPONSIBILITY PRINCIPLE (SRP):
 * This module has exactly one responsibility: upgrading exon-bounded read-depth
 * CNV consensus calls to nucleotide-resolution breakends by spatially intersecting
 * them with orthogonal split-read assembly breakends (SvABA / DRAGEN-SV).
 *
 * KEY GUARANTEES:
 * 1. Zero Attrition: 100% of consensus calls are retained (unmatched calls keep
 *    their exon-bounded coordinates and are flagged IMPRECISE).
 * 2. Focal Slack Control: Prevents small focal deletions (<10 kb) from matching
 *    distant intronic structural variants.
 * =============================================================================
 */
process REFINE_CONSENSUS_BREAKPOINTS {
    tag "$sample_id"
    label 'pysam'
    publishDir "${params.outdir}/consensus_refined", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    // Tuple channel containing sample identifier, depth consensus VCF+index, and SV assembly VCF+index
    tuple val(sample_id), path(consensus_vcf), path(consensus_tbi), path(sv_vcf), path(sv_tbi)

    output:
    // Emits the refined VCF (with updated PRECISE coordinates) and human-readable audit summary
    tuple val(sample_id), path("${sample_id}.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz"), path("${sample_id}.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz.tbi"), emit: refined_vcf
    path("${sample_id}_refinement_summary.txt"), emit: summary

    script:
    """
    python3 ${projectDir}/bin/refine_breakpoints.py \\
        --consensus-vcf ${consensus_vcf} \\
        --sv-vcf ${sv_vcf} \\
        --output-vcf ${sample_id}.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz \\
        --summary ${sample_id}_refinement_summary.txt \\
        --max-flank ${params.get('refinement_max_flank', 50000)} \\
        --max-delta ${params.get('refinement_max_delta', 25000)} \\
        --focal-threshold ${params.get('refinement_focal_threshold', 10000)} \\
        --min-focal-delta ${params.get('refinement_min_focal_delta', 1000)} \\
        --focal-slack-ratio ${params.get('refinement_focal_slack_ratio', 1.0)} \\
        --min-recip-overlap ${params.get('refinement_min_recip_overlap', 0.20)}
    """
}

// Subworkflow entry point: pairs sample channels with zero-attrition passthrough
workflow RUN_BREAKPOINT_REFINEMENT {
    take:
    consensus_vcf_ch // Asynchronous input channel: [sample_id, vcf, tbi]
    sv_vcf_ch        // Asynchronous input channel: [sample_id, sv_vcf, sv_tbi]

    main:
    // Left outer join (remainder: true) preserves 100% of consensus samples:
    // samples with matching SV breakends are refined; samples lacking SV VCFs pass through unchanged.
    joined_ch = consensus_vcf_ch
        .join(sv_vcf_ch, remainder: true)
        .filter { item -> item.size() >= 3 && item[1] != null }
        .branch { item ->
            matched: item.size() >= 5 && item[3] != null && item[4] != null
                return [item[0], item[1], item[2], item[3], item[4]]
            unmatched: true
                return [item[0], item[1], item[2]]
        }

    REFINE_CONSENSUS_BREAKPOINTS(joined_ch.matched)
    all_refined_ch = REFINE_CONSENSUS_BREAKPOINTS.out.refined_vcf.mix(joined_ch.unmatched)

    emit:
    refined_vcf = all_refined_ch
    summary     = REFINE_CONSENSUS_BREAKPOINTS.out.summary
}
