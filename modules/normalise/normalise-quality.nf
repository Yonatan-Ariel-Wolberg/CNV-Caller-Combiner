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
 *   - Applies Target-Aware Probe-Length Harmonic Normalisation (strictly monotonic Phi_raw in [0.50, 2.00]).
 *   - Properly stages optional sample_qc_penalties and sexinfo files as Nextflow path inputs for
 *     full container isolation (--no-home / Docker / Cloud) and deterministic -resume caching.
 * =================================================================================================
 */

/**
 * Stage 6 core normalisation process: projects raw or quality-filtered CNV calls from any
 * supported caller onto a unified Phred quality scale [0, 1000] with optional probe-length
 * harmonic adjustment, soft QC penalties, and sex-aware ploidy handling, then sorts and
 * BGZF/tabix-indexes the resulting VCF in-process via pysam.
 */
process NORMALISE_CNV_QUALITY_SCORES_PROC {
    tag "${vcf.simpleName}"
    label 'pysam'
    publishDir { "${params.outdir}/${dir_suffix}/vcfs" }, mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path vcf
    val  caller_name    // value passed to --caller (e.g. 'CANOES', 'GATK')
    val  dir_suffix     // publish directory suffix  (e.g. 'out_CANOES', 'out_GCNV')
    path penalties_file // optional staged sample_qc_penalties TSV (or [])
    path sexinfo_file   // optional staged sexinfo TSV (or [])

    output:
    path("*.quality-normalised*.vcf.gz"),     emit: normalised_vcf
    path("*.quality-normalised*.vcf.gz.tbi"), emit: normalised_vcf_index

    script:
    // Canonicalise caller token and strip pipeline/caller suffixes to recover clean SampleID
    def caller = caller_name.toLowerCase()
    if (caller == 'gatk' || caller == 'gcnv') caller = 'gatk-gcnv'
    def base_id = vcf.name
        .replaceAll(/(?i)\.(vcf(\.gz)?|tbi|csi)$/, '')
        .replaceAll(/(?i)\.(raw\.)?(canoes|clamms|xhmm|cnvkit|gcnv|gatk-gcnv|dragen|exomedepth)(\..*|$)/, '')
        .replaceAll(/(?i)_(canoes|clamms|xhmm|cnvkit|gcnv|gatk-gcnv|dragen|exomedepth).*$/, '')
        .replaceAll(/(?i)(\.sorted|\.quality-normalised|\.normalised|\.quality-filtered|\.qs-filtered|\.filtered|\.raw|\.cnv|\.annotated|(\.|_)genotyped_segments)+$/, '')
        .replaceAll(/(?i)\.md$/, '')

    // Build canonical Stage 6 output filenames preserving full upstream stage lineage
    def normalised_base = "${base_id}.quality-normalised.quality-filtered.raw.${caller}.cnv"
    def normalised_vcf  = "${normalised_base}.vcf"
    def normalised_gz   = "${normalised_base}.vcf.gz"

    // Explicitly dereference params.* inside process scope so Nextflow TaskHasher tracks -resume changes
    def _nxf_lw      = params.enable_probe_length_harmonisation
    def _nxf_prof    = params.filter_profile
    def _nxf_cdel    = params.clamms_q_exact_del_min
    def _nxf_cdup    = params.clamms_q_exact_dup_min
    def lw_flag = (_nxf_lw || params.get('enable_lander_waterman', false))
        ? "--enable_probe_length_harmonisation"
        : ""
    def ref_exon_len = params.get('ref_exon_length', 300.0)
    // Detect real staged auxiliary files while ignoring empty collections or NO_* sentinels
    def has_penalties = penalties_file && !(penalties_file instanceof Collection && penalties_file.isEmpty()) && !penalties_file.toString().startsWith('NO_')
    def has_sexinfo   = sexinfo_file && !(sexinfo_file instanceof Collection && sexinfo_file.isEmpty()) && !sexinfo_file.toString().startsWith('NO_')
    def penalties_flag = has_penalties ? "--sample_qc_penalties '${penalties_file}'" : ""
    def sexinfo_flag   = has_sexinfo   ? "--sexinfo '${sexinfo_file}'" : ""
    // Derive profile-calibrated CLAMMS Q_EXACT floor defaults unless overridden via params
    def prof = (_nxf_prof ?: 'balanced').toString().toLowerCase()
    def clamms_del_default = (prof == 'high_precision') ? 0.5 : (prof == 'max_sensitivity' ? -1.0 : 0.0)
    def clamms_dup_default = (prof == 'high_precision') ? -0.2 : (prof == 'max_sensitivity' ? -1.0 : -0.5)
    def clamms_del_min = (_nxf_cdel != null) ? _nxf_cdel : clamms_del_default
    def clamms_dup_min = (_nxf_cdup != null) ? _nxf_cdup : clamms_dup_default
    """
    # NXF_NORM_SIGNATURE=${prof}|lw=${lw_flag ? 1 : 0}|cdel=${clamms_del_min}|cdup=${clamms_dup_min}
    # Step 1: Project caller-specific quality scores onto unified [0, 1000] Phred scale
    normalise_cnv_caller_quality_scores.py \\
        --input_vcf '${vcf}' \\
        --output_vcf '${normalised_vcf}.unsorted' \\
        --caller '${caller_name}' \\
        --ref_exon_length ${ref_exon_len} \\
        --clamms_q_exact_del_min ${clamms_del_min} \\
        --clamms_q_exact_dup_min ${clamms_dup_min} \\
        ${lw_flag} \\
        ${penalties_flag} \\
        ${sexinfo_flag}

    # Step 2: Sort records strictly by header contig order, BGZF-compress, and tabix-index via pysam
    python3 - <<'PYEOF'
import os, pysam
in_p = "${normalised_vcf}.unsorted"
sorted_p = "${normalised_vcf}"
out_gz = "${normalised_gz}"
with pysam.VariantFile(in_p) as vf:
    # Preserve reference header contig ordering before writing coordinate-sorted output
    contig_order = {name: i for i, name in enumerate(vf.header.contigs)}
    recs = list(vf)
    recs.sort(key=lambda r: (contig_order.get(r.chrom, 999999), r.chrom, r.pos, r.stop))
    with pysam.VariantFile(sorted_p, "w", header=vf.header) as out_vf:
        for r in recs:
            out_vf.write(r)
# Compress to BGZF, build tabix index, and clean up intermediate uncompressed VCFs
pysam.tabix_compress(sorted_p, out_gz, force=True)
pysam.tabix_index(out_gz, preset="vcf", force=True)
for tmp in (in_p, sorted_p):
    if os.path.exists(tmp):
        os.remove(tmp)
PYEOF
    """
}

// Backward-compatible 3-arg workflow wrapper matching all main.nf aliases (NORM_*_FULL / NORM_*_GATHER)
// while staging optional sample_qc_penalties and sexinfo as true Nextflow path inputs.
workflow NORMALISE_CNV_QUALITY_SCORES {
    take:
        vcf_ch
        caller_name
        dir_suffix

    main:
        // Resolve optional cohort QC penalty table and sexinfo metadata into value channels
        def penalties_param = params.get('sample_qc_penalties', null)
        def penalties_ch    = (penalties_param && file(penalties_param).exists())
            ? Channel.value(file(penalties_param))
            : Channel.value([])
        def sexinfo_param   = params.get('sexinfo', null)
        def sexinfo_ch      = (sexinfo_param && file(sexinfo_param).exists())
            ? Channel.value(file(sexinfo_param))
            : Channel.value([])

        NORMALISE_CNV_QUALITY_SCORES_PROC(vcf_ch, caller_name, dir_suffix, penalties_ch, sexinfo_ch)

    emit:
        normalised_vcf       = NORMALISE_CNV_QUALITY_SCORES_PROC.out.normalised_vcf
        normalised_vcf_index = NORMALISE_CNV_QUALITY_SCORES_PROC.out.normalised_vcf_index
}

// Sub-workflow wrapper for normalising a tuple channel of [ vcf, caller_name, dir_suffix ]
workflow NORMALISE {
    take:
        vcf_ch // channel of [ vcf, caller_name, dir_suffix ]

    main:
        // Resolve optional auxiliary tracks and unpack input tuples into parallel channels
        def penalties_param = params.get('sample_qc_penalties', null)
        def penalties_ch    = (penalties_param && file(penalties_param).exists())
            ? Channel.value(file(penalties_param))
            : Channel.value([])
        def sexinfo_param   = params.get('sexinfo', null)
        def sexinfo_ch      = (sexinfo_param && file(sexinfo_param).exists())
            ? Channel.value(file(sexinfo_param))
            : Channel.value([])

        def unpacked = vcf_ch.multiMap { vcf, caller_name, dir_suffix ->
            vcf:    vcf
            caller: caller_name
            dir:    dir_suffix
        }
        NORMALISE_CNV_QUALITY_SCORES_PROC(unpacked.vcf, unpacked.caller, unpacked.dir, penalties_ch, sexinfo_ch)

    emit:
        normalised_vcf       = NORMALISE_CNV_QUALITY_SCORES_PROC.out.normalised_vcf
        normalised_vcf_index = NORMALISE_CNV_QUALITY_SCORES_PROC.out.normalised_vcf_index
}
