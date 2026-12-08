#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: sample-quarantine.nf (Opt-In Caller-Aware Poor-Quality Sample Quarantine Gate)
 * =================================================================================================
 * Opt-in gate (`--quarantine_outlier_samples true`, default false) executed cleanly after Stage 16
 * rare-CNV IAF filtering (or standalone on any cohort VCF). Quarantines ONLY samples classified as
 * POOR_QUALITY_LIBRARY_NOISE (excess call burden > max(T_floor, Q75 + 3*IQR), homozygous 1/1 DEL
 * burst > 20, or DEL:DUP > 5:1 polarity collapse scattered genome-wide) while strictly PROTECTING
 * SUSPECTED_ANEUPLOIDY_OR_LOCALISED samples (>= 70% calls on a single chromosome).
 * =================================================================================================
 */

process QUARANTINE_OUTLIER_SAMPLES {
    label 'pysam'
    tag "${run_name}"
    publishDir "${params.outdir}/consensus_cohort/sample_quarantine", mode: params.get('publish_dir_mode', 'copy')

    input:
    tuple val(run_name), path(cohort_vcf)

    output:
    tuple val(run_name), path('cohort.quarantined.internal-af-filtered.cnv.vcf.gz'), emit: quarantined_vcf
    tuple val(run_name), path('cohort.quarantined.internal-af-filtered.cnv.vcf.gz.tbi'), emit: quarantined_tbi, optional: true
    tuple val(run_name), path('sample_quarantine_audit.tsv'), path('sample_quarantine_summary.json'), emit: quarantine_reports

    script:
    def hom_del_cut = params.get('quarantine_hom_del_cutoff', 20)
    def dd_cut      = params.get('quarantine_del_dup_ratio_cutoff', 5.0)
    def aneu_frac   = params.get('quarantine_aneuploidy_chrom_frac', 0.70)
    def thr_opt     = (params.get('quarantine_outlier_threshold', null) != null) ? "--outlier-threshold ${params.quarantine_outlier_threshold}" : ""
    """
    python3 "${projectDir}/bin/quarantine_outlier_samples.py" \\
        --input-vcf "${cohort_vcf}" \\
        --output-vcf "cohort.quarantined.internal-af-filtered.cnv.vcf.gz" \\
        --stage-name "6_frequency_filtered_rare_CNVs_${run_name}" \\
        --hom-del-cutoff ${hom_del_cut} \\
        --del-dup-ratio-cutoff ${dd_cut} \\
        --aneuploidy-chrom-frac ${aneu_frac} \\
        ${thr_opt} \\
        --output-audit-tsv "sample_quarantine_audit.tsv" \\
        --output-summary-json "sample_quarantine_summary.json"
    """
}
