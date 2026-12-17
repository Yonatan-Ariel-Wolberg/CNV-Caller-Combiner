#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// ================================================================================
//  QUALITY METRIC EVALUATION MODULE
//  Extracts, assesses, and visualizes CNV callset quality metrics and variant
//  attrition dynamics across all pipeline stages and strata:
//    1. Variant counts, DEL / DUP counts & DEL/DUP ratio
//    2. Length distributions (Median bp, IQR, Total Genomic Footprint in Mb)
//    3. Target probe support (Median probes/call, single-probe vs multi-probe %)
//    4. Quality score distributions (QUAL)
//    5. Sample-level distribution (Mean/median calls per sample, outlier detection)
//    6. Target depth of coverage, GC content, and mappability analysis
//    7. Multi-stage summary reports (.md, .tsv)
//    8. Variant Attrition Funnel tracking candidate progression & drop-off
// ================================================================================

/**
 * Evaluates post-consensus rare CNV quality metrics for a pipeline run by combining
 * the rare-CNV CSV, AnnotSV annotations, staged filtered VCFs, and exome target probes.
 * Emits: `metrics_reports` tuple `(run_name, summary txt, metrics csv)` and optional `acmg_sample_counts`.
 */
process ANALYZE_CNV_QUALITY_METRICS {
    tag "${run_name}"
    publishDir "${params.outdir}/consensus_metrics", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    // Run label, rare-CNV table, AnnotSV table, staged VCFs, and capture target BED
    tuple val(run_name), path(rare_cnvs_csv), path(annotated_tsv), path(filtered_vcfs)
    path probes_bed

    output:
    tuple val(run_name), path("${run_name}_cnv_metrics_summary.txt"), path("${run_name}_cnv_vcf_metrics.csv"), emit: metrics_reports
    path "${run_name}_cnv_counts_per_sample_per_acmg.csv", emit: acmg_sample_counts, optional: true

    script:
    """
    # Compute summary statistics and per-VCF metrics across staged filtered VCFs and ACMG tiers
    python3 "${projectDir}/bin/analyze_cnv_quality_metrics.py" \\
        --input-csv "${rare_cnvs_csv}" \\
        --annotsv-tsv "${annotated_tsv}" \\
        --vcf-dir . \\
        --probes-bed "${probes_bed}" \\
        --run-name "${run_name}" \\
        --output-summary "${run_name}_cnv_metrics_summary.txt" \\
        --output-csv "${run_name}_cnv_vcf_metrics.csv"
    """
}

/**
 * Generates a visual and tabular variant attrition funnel tracking candidate CNV retention
 * and filtering drop-off across upstream and downstream pipeline stages.
 * Emits: `table` (`attrition_funnel_table.md`) and `plot` (`attrition_funnel.png`).
 */
process GENERATE_ATTRITION_FUNNEL {
    label 'feature_extraction'
    publishDir "${params.outdir}/attrition_funnel", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    // Evaluation report files gathered from completed pipeline stages
    path eval_reports

    output:
    path "attrition_funnel_table.md", emit: table
    path "attrition_funnel.png", emit: plot

    script:
    """
    # Summarise stage-by-stage candidate counts into a Markdown table and funnel figure
    python3 "${projectDir}/bin/generate_attrition_funnel.py" \\
        --eval-dir . \\
        --results-dir "${params.outdir}" \\
        --output-prefix attrition_funnel
    """
}

/**
 * Profiles an individual pipeline stage's callset (counts, DEL/DUP ratio, length distribution,
 * probe support, and quality distribution) across its staged VCF files.
 * Emits: `report` tuple `(label, summary txt, metrics csv)` and standalone `summary_file`.
 */
process ASSESS_CALLSET_QUALITY_METRICS {
    tag "${label}"
    label 'feature_extraction'
    publishDir "${params.outdir}/callset_quality_assessments/${label}", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    // Stage identifier with its VCF files, plus an optional exome probes BED (or sentinel placeholder)
    tuple val(label), path(vcfs)
    path probes_bed

    output:
    tuple val(label), path("${label}_quality_summary.txt"), path("${label}_quality_metrics.csv"), emit: report
    path "${label}_quality_summary.txt", emit: summary_file

    script:
    // Omit --probes-bed when the channel carries an empty list or sentinel placeholder file
    def has_probes = probes_bed && !(probes_bed instanceof List && probes_bed.isEmpty()) && !(probes_bed.name in ['NO_BED', 'NO_FILE'])
    def probes_arg = has_probes ? "--probes-bed \"${probes_bed}\"" : ""
    """
    # Compute stage-level callset distributions and write both text summary and CSV metrics
    python3 "${projectDir}/bin/assess_callset_quality_metrics.py" \\
        --vcf-files ${vcfs} \\
        --stage-name "${label}" \\
        ${probes_arg} \\
        --output-summary "${label}_quality_summary.txt" \\
        --output-csv "${label}_quality_metrics.csv"
    """
}

/**
 * Aggregates per-stage callset quality summaries into unified cross-stage Markdown and TSV
 * tables, and optionally renders comprehensive quality and benchmark performance reports.
 * Emits: `markdown_table`, `tsv_table`, and optional comprehensive/stage-specific Markdown reports.
 */
process COMPILE_ALL_STAGES_QUALITY_REPORT {
    label 'feature_extraction'
    publishDir "${params.outdir}/callset_quality_assessments", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    // Per-stage summary reports collected from ASSESS_CALLSET_QUALITY_METRICS
    path summary_reports

    output:
    path "all_stages_quality_metrics_summary.md", emit: markdown_table
    path "all_stages_quality_metrics_summary.tsv", emit: tsv_table
    path "quality_metrics_comprehensive_report.md", emit: comprehensive_quality_report, optional: true
    path "performance_metrics_comprehensive_report.md", emit: comprehensive_performance_report, optional: true
    path "stage_specific_reports/*.md", emit: stage_specific_reports, optional: true

    script:
    // Resolve optional target BED and truth BED paths only when existing files are configured
    def tbed_src = params.get('consensus_bed', null) ?: params.get('probes_bed', null) ?: params.get('probes', null) ?: params.get('target_bed', null)
    def tbed_arg = (tbed_src && file(tbed_src).exists()) ? "--target-bed \"${file(tbed_src)}\"" : ""
    def truth_src = params.get('truth_bed', null)
    def truth_arg = (truth_src && file(truth_src).exists()) ? "--truth-bed \"${file(truth_src)}\"" : ""
    """
    # Merge all staged stage-level quality summaries into unified Markdown and TSV tables
    python3 "${projectDir}/bin/compile_quality_summary.py" \\
        --output-md all_stages_quality_metrics_summary.md \\
        --output-tsv all_stages_quality_metrics_summary.tsv

    # Render extended quality and benchmark performance reports when the helper script is installed
    if [ -f "${projectDir}/bin/render_quality_and_performance_reports.py" ]; then
        python3 "${projectDir}/bin/render_quality_and_performance_reports.py" \\
            --staged-dir . \\
            --results-dir "${params.outdir}" \\
            ${tbed_arg} \\
            ${truth_arg} \\
            --output-dir .
    fi
    """
}
