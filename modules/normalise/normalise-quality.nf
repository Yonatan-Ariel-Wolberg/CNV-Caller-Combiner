#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: normalise-quality.nf (Unified Phred Quality Normalization)
 * =================================================================================================
 *
 * SCIENTIFIC FOUNDATION & QUALITY HARMONIZATION:
 * -------------------------------------------------------------------------------------------------
 * Multi-caller consensus merging engines (SURVIVOR, Truvari) and machine learning feature extractors
 * require comparable quality metrics. Because callers report quality on radically different numerical
 * scales (e.g. ExomeDepth BF in [0, 100+], GATK QS in [0, 1000+], CANOES Q_SOME in [0, 100], and
 * CNVkit without native Phred scores), un-normalized inputs lead to severe prioritization distortion.
 *
 * This module executes `bin/normalise_cnv_caller_quality_scores.py` to project all caller metrics
 * onto a unified Phred-like scale QUAL_norm in [0, 1000], where high-confidence PASS events map to 100.0:
 *   - Preserves original raw scores in FORMAT/OQ and records the original metric name in FORMAT/OAS.
 *   - Applies Target-Aware Probe-Length Harmonic Normalisation (Lander-Waterman model):
 *       Phi(N_probes, L) = sqrt(N_probes) * clip(sqrt((L / N_probes) / L_ref), 0.5, 2.0)
 *     ensuring that confidence scales with physical sequencing evidence rather than discriminating
 *     against focal single exons.
 * =================================================================================================
 */

process NORMALISE_CNV_QUALITY_SCORES {
    tag "${vcf.simpleName}"
    label 'pysam'
    publishDir { "${params.outdir}/${dir_suffix}/vcfs" }, mode: 'copy', overwrite: true

    input:
    path vcf
    val  caller_name  // value passed to --caller (e.g. 'CANOES', 'GATK')
    val  dir_suffix   // publish directory suffix  (e.g. 'out_CANOES', 'out_GCNV')

    output:
    path("*.quality-normalised*.vcf.gz"),     emit: normalised_vcf
    path("*.quality-normalised*.vcf.gz.tbi"), emit: normalised_vcf_index

    script:
    def caller = caller_name.toLowerCase()
    if (caller == 'gatk' || caller == 'gcnv') caller = 'gatk-gcnv'
    def base_id = vcf.name
        .replaceAll(/\.(raw\.)?(canoes|clamms|xhmm|cnvkit|gcnv|gatk-gcnv|dragen|exomedepth).*/, '')
        .replaceAll(/_(CANOES|CLAMMS|XHMM|CNVKIT|GCNV|DRAGEN|EXOMEDEPTH).*/, '')
        .replaceAll(/(\.sorted|\.quality-normalised|\.normalised|\.quality-filtered|\.qs-filtered|\.filtered|\.raw|\.cnv|\.annotated)*\.(vcf|vcf\.gz)$/, '')
        .replaceAll(/\.md$/, '')

    def normalised_base = (caller == 'xhmm')
        ? "${base_id}.quality-normalised.quality-filtered.xhmm.cnv"
        : "${base_id}.quality-normalised.quality-filtered.raw.${caller}.cnv"
    def normalised_gz   = "${normalised_base}.vcf.gz"

    def lw_flag = (params.get('enable_probe_length_harmonisation', false) || params.get('enable_lander_waterman', false))
        ? "--enable_probe_length_harmonisation"
        : ""
    def penalties_flag = (params.get('sample_qc_penalties', null))
        ? "--sample_qc_penalties ${params.sample_qc_penalties}"
        : ""
    """
    normalise_cnv_caller_quality_scores.py \\
        --input_vcf ${vcf} \\
        --output_vcf ${normalised_base}.vcf \\
        --caller ${caller_name} \\
        ${lw_flag} \\
        ${penalties_flag}
    python3 -c "import pysam; pysam.tabix_index('${normalised_base}.vcf', preset='vcf', force=True)"
    rm -f ${normalised_base}.vcf
    """
}

// Sub-workflow wrapper for normalising a channel of VCFs
workflow NORMALISE {
    take:
        vcf_ch // channel of [ vcf, caller_name, dir_suffix ]

    main:
        NORMALISE_CNV_QUALITY_SCORES(vcf_ch)

    emit:
        normalised_vcf       = NORMALISE_CNV_QUALITY_SCORES.out.normalised_vcf
        normalised_vcf_index = NORMALISE_CNV_QUALITY_SCORES.out.normalised_vcf_index
}
