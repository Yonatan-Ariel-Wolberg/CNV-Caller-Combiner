#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// =====================================================================================
// GLOBAL FILE INSTANTIATION
// =====================================================================================
outdir = file(params.outdir, type: 'dir')

// =====================================================================================
// PROCESS: NORMALISE CNV QUALITY SCORES (standalone, caller-agnostic)
// =====================================================================================
//
// Runs bin/normalise_cnv_caller_quality_scores.py on a pre-existing caller VCF.
//
// Input tuple layout:
//   val  sample_name    -- bare sample identifier (no extension)
//   path vcf            -- raw caller VCF (plain .vcf or bgzipped .vcf.gz)
//   val  caller         -- one of: CANOES CLAMMS XHMM GATK CNVKIT DRAGEN EXOMEDEPTH
//   path penalties_file -- optional staged sample_qc_penalties TSV (or [])
//   path sexinfo_file   -- optional staged sexinfo TSV (or [])
//
// Outputs:
//   normalised_vcf       -- coordinate-sorted bgzipped normalised VCF (*.normalised.vcf.gz)
//   normalised_vcf_index -- tabix index                               (*.normalised.vcf.gz.tbi)

process NORMALISE_CNV_QUALITY_SCORES {
    tag "${sample_name} [${caller}]"
    label 'pysam'
    publishDir "${outdir}/out_NORMALISED/${caller}", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_name), path(vcf), val(caller)
    path penalties_file
    path sexinfo_file

    output:
    tuple val(sample_name), path("*.normalised.vcf.gz"),     emit: normalised_vcf
    tuple val(sample_name), path("*.normalised.vcf.gz.tbi"), emit: normalised_vcf_index

    script:
    // Strip .normalised/.sorted/.vcf(.gz) to get a clean base name without double .normalised
    def base     = vcf.name.replaceAll(/(?i)(\.normalised)?(\.sorted)?\.vcf(\.gz)?$/, '')
    def norm_vcf = "${base}.normalised.vcf"
    def norm_gz  = "${norm_vcf}.gz"

    // Target-Aware Probe-Length Harmonisation (Hybrid Capture Lander-Waterman):
    def lw_flag = (params.get('enable_probe_length_harmonisation', false) || params.get('enable_lander_waterman', false))
        ? "--enable_probe_length_harmonisation"
        : ""
    def ref_exon_len = params.get('ref_exon_length', 300.0)
    def has_penalties = penalties_file && !(penalties_file instanceof Collection && penalties_file.isEmpty()) && !penalties_file.toString().startsWith('NO_')
    def has_sexinfo   = sexinfo_file && !(sexinfo_file instanceof Collection && sexinfo_file.isEmpty()) && !sexinfo_file.toString().startsWith('NO_')
    def penalties_flag = has_penalties ? "--sample_qc_penalties '${penalties_file}'" : ""
    def sexinfo_flag   = has_sexinfo   ? "--sexinfo '${sexinfo_file}'" : ""
    """
    normalise_cnv_caller_quality_scores.py \\
        --input_vcf  '${vcf}'      \\
        --output_vcf '${norm_vcf}.unsorted' \\
        --caller     '${caller}'   \\
        --ref_exon_length ${ref_exon_len} \\
        ${lw_flag} \\
        ${penalties_flag} \\
        ${sexinfo_flag}

    python3 - <<'PYEOF'
import os, pysam
in_p = "${norm_vcf}.unsorted"
sorted_p = "${norm_vcf}"
out_gz = "${norm_gz}"
with pysam.VariantFile(in_p) as vf:
    contig_order = {name: i for i, name in enumerate(vf.header.contigs)}
    recs = list(vf)
    recs.sort(key=lambda r: (contig_order.get(r.chrom, 999999), r.chrom, r.pos, r.stop))
    with pysam.VariantFile(sorted_p, "w", header=vf.header) as out_vf:
        for r in recs:
            out_vf.write(r)
pysam.tabix_compress(sorted_p, out_gz, force=True)
pysam.tabix_index(out_gz, preset="vcf", force=True)
for tmp in (in_p, sorted_p):
    if os.path.exists(tmp):
        os.remove(tmp)
PYEOF
    """
}

// =====================================================================================
// SUB-WORKFLOW
// =====================================================================================

workflow NORMALISE {
    take:
        // Channel of tuples: [ sample_name, vcf_path, caller_name ]
        // caller_name must be one of the values accepted by
        // normalise_cnv_caller_quality_scores.py --caller:
        //   CANOES  CLAMMS  XHMM  GATK  CNVKIT  DRAGEN  EXOMEDEPTH
        vcf_ch

    main:
        def penalties_param = params.get('sample_qc_penalties', null)
        def penalties_ch    = (penalties_param && file(penalties_param).exists())
            ? Channel.value(file(penalties_param))
            : Channel.value([])
        def sexinfo_param   = params.get('sexinfo', null)
        def sexinfo_ch      = (sexinfo_param && file(sexinfo_param).exists())
            ? Channel.value(file(sexinfo_param))
            : Channel.value([])

        NORMALISE_CNV_QUALITY_SCORES(vcf_ch, penalties_ch, sexinfo_ch)

    emit:
        normalised_vcf       = NORMALISE_CNV_QUALITY_SCORES.out.normalised_vcf
        normalised_vcf_index = NORMALISE_CNV_QUALITY_SCORES.out.normalised_vcf_index
}
