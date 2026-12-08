#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: allele-frequency-filters.nf (Adaptive Cohort Rarity & Multi-Population Filtering)
 * =================================================================================================
 *
 * SCIENTIFIC FOUNDATION & PURIFYING SELECTION GATING:
 * -------------------------------------------------------------------------------------------------
 * In clinical genomics and rare disease diagnostics, population allele frequency is the single most
 * effective orthogonal filter for isolating candidate pathogenic structural variants. High-penetrance
 * neurodevelopmental disorders are subject to intense negative selection, constraining causal variants
 * to ultra-rare frequencies (AF <= 1% or private singletons).
 *
 * This module executes two complementary filtering regimes:
 *   1. Monotonic Unaffected-Control Internal Allele Frequency (Equation 7.2 & Equation 7.3):
 *      Applies a globally monotonic, non-decreasing, singleton-preserving ceiling:
 *          K_allowed(N_ref; alpha) = max(1, floor(alpha * N_ref))
 *      Computed strictly on unaffected controls / unrelated parental founders when --pedigree or
 *      --control_samples is supplied (preventing recurrent pathogenic microdeletions such as
 *      22q11.2del in affected probands from being falsely discarded), with sex-stratified
 *      non-PAR allele numbers AN_chrX = M + 2*F and AN_chrY = M (excluding female chrY artifacts).
 *   2. Multi-Population Maximum Allele Frequency (AF_POPMAX <= 1%):
 *      Cross-references external population reference catalogs (gnomAD-SV, 1000 Genomes, H3Africa)
 *      with bilateral reciprocal overlap (min(ro1, ro2) >= 50%) and strict SVTYPE concordance
 *      (DEL<->DEL/LOSS, DUP<->DUP/GAIN).
 *   3. Exact Variant-Key VCF Filtering (Stage 13b):
 *      Filters the cohort VCF strictly by exact passing variant keys (CHROM, POS, END, SVTYPE) in
 *      Python/pysam, guaranteeing zero record duplication and zero leakage of excluded common or
 *      opposite-SVTYPE overlapping variants.
 * =================================================================================================
 */

// =====================================================================================
// PARAMETERS FOR ALLELE FREQUENCY FILTERS
// =====================================================================================

params.total_samples          = null // Dynamically derived from samplesheet/cohort when null
params.total_control_samples  = null
params.max_af                 = 0.01
params.max_pop_af             = 0.01
params.min_pop_overlap        = 0.50
params.control_samples        = null
params.pedigree               = null
params.sex_info               = null
params.sexinfo                = null
params.no_deduplicate_families = false
params.pop_tracks             = null // Flexible string: "AFR=/path/afr.bed,NFE=/path/nfe.bed,..."
params.pop_tracks_manifest    = null // Manifest TSV/CSV: subpopulation_name, track_path
params.pop_vcf                = null // Multi-population VCF (e.g. gnomAD-SV)
params.pop_vcfs               = null // Comma-separated DB=PATH pairs for reference VCFs
params.gnomad_afr             = null
params.thousand_g_lwk         = null
params.gnomad_nfe             = null
params.gnomad_sas             = null
params.gnomad_eas             = null
params.gnomad_amr             = null
params.gnomad_fin             = null
params.gnomad_mid             = null
params.gnomad_asj             = null

def _collect_staged_file_with_index(String raw_path) {
    def staged = []
    if (!raw_path) return staged
    def f = file(raw_path, checkIfExists: true)
    staged << f
    def tbi = file("${raw_path}.tbi")
    if (tbi.exists()) staged << tbi
    def csi = file("${raw_path}.csi")
    if (csi.exists()) staged << csi
    return staged
}

process FILTER_RARE_CNVS {
    tag "${run_name}"
    label 'pysam'
    publishDir "${params.outdir}/consensus_cohort", mode: params.get('publish_dir_mode', 'copy')

    input:
    tuple val(run_name), path(cohort_tsv)
    path control_samples_file
    path pedigree_file
    path sex_info_file
    path pop_manifest_file
    path pop_files
    path samplesheet_file

    output:
    tuple val(run_name), path("${params.get('cohort_prefix', 'Cohort')}_Rare_CNVs.csv"), path('rare_regions.tsv'), emit: rare_data
    tuple val(run_name), path("${params.get('cohort_prefix', 'Cohort')}_PopMax_Excluded_CNVs.csv"), emit: excluded_data, optional: true

    script:
    def prefix       = params.get('cohort_prefix', 'Cohort')
    def genome_build = params.get('genome_build', params.get('build', 'GRCh38'))
    def extra_args   = []

    if (params.get('total_samples', null) != null) {
        extra_args << "--total-samples ${params.total_samples}"
    }
    if (samplesheet_file) {
        extra_args << "--samplesheet \"${samplesheet_file}\""
    }
    if (control_samples_file) {
        extra_args << "--control-samples \"${control_samples_file}\""
    }
    if (pedigree_file) {
        extra_args << "--pedigree \"${pedigree_file}\""
    }
    if (params.get('total_control_samples', null) != null) {
        extra_args << "--total-control-samples ${params.total_control_samples}"
    }
    if (sex_info_file) {
        extra_args << "--sex-info \"${sex_info_file}\""
    }
    if (params.get('no_deduplicate_families', false)) {
        extra_args << "--no-deduplicate-families"
    }
    if (pop_manifest_file) {
        extra_args << "--pop-tracks-manifest \"${pop_manifest_file}\""
    }

    // Rewrite staged population track/VCF paths to their local staged basenames inside task workdir
    def stage_basename = { String p -> p ? file(p).name : null }
    if (params.pop_tracks) {
        def remapped = params.pop_tracks.toString().split(',').collect { item ->
            if (item.contains('=')) {
                def kv = item.split('=', 2)
                return "${kv[0].trim()}=${stage_basename(kv[1].trim())}"
            }
            return item.trim()
        }.findAll { it }.join(',')
        if (remapped) extra_args << "--pop-tracks \"${remapped}\""
    }
    if (params.pop_vcf) {
        extra_args << "--pop-vcf \"${stage_basename(params.pop_vcf.toString())}\""
    }
    if (params.pop_vcfs) {
        def remapped_vcfs = params.pop_vcfs.toString().split(',').collect { item ->
            if (item.contains('=')) {
                def kv = item.split('=', 2)
                return "${kv[0].trim()}=${stage_basename(kv[1].trim())}"
            }
            return stage_basename(item.trim())
        }.findAll { it }.join(',')
        if (remapped_vcfs) extra_args << "--pop-vcfs \"${remapped_vcfs}\""
    }
    if (params.gnomad_afr)     extra_args << "--gnomad-afr \"${stage_basename(params.gnomad_afr.toString())}\""
    if (params.thousand_g_lwk) extra_args << "--thousand-g-lwk \"${stage_basename(params.thousand_g_lwk.toString())}\""
    if (params.gnomad_nfe)     extra_args << "--gnomad-nfe \"${stage_basename(params.gnomad_nfe.toString())}\""
    if (params.gnomad_sas)     extra_args << "--gnomad-sas \"${stage_basename(params.gnomad_sas.toString())}\""
    if (params.gnomad_eas)     extra_args << "--gnomad-eas \"${stage_basename(params.gnomad_eas.toString())}\""
    if (params.gnomad_amr)     extra_args << "--gnomad-amr \"${stage_basename(params.gnomad_amr.toString())}\""
    if (params.gnomad_fin)     extra_args << "--gnomad-fin \"${stage_basename(params.gnomad_fin.toString())}\""
    if (params.gnomad_mid)     extra_args << "--gnomad-mid \"${stage_basename(params.gnomad_mid.toString())}\""
    if (params.gnomad_asj)     extra_args << "--gnomad-asj \"${stage_basename(params.gnomad_asj.toString())}\""

    def extra_args_str = extra_args.join(" ")
    """
    python3 "${projectDir}/bin/filter_rare_cnvs.py" \\
        --input-tsv "${cohort_tsv}" \\
        --output-csv "${prefix}_Rare_CNVs.csv" \\
        --output-excluded-csv "${prefix}_PopMax_Excluded_CNVs.csv" \\
        --max-af ${params.get('max_af', 0.01)} \\
        --max-pop-af ${params.get('max_pop_af', 0.01)} \\
        --min-pop-overlap ${params.get('min_pop_overlap', 0.50)} \\
        --genome-build "${genome_build}" \\
        --output-regions "rare_regions.tsv" \\
        ${extra_args_str}
    """
}

process FILTER_VCF_BY_RARE_REGIONS {
    label 'pysam'
    tag "${run_name}"
    publishDir "${params.outdir}/consensus_cohort", mode: params.get('publish_dir_mode', 'copy')

    input:
    tuple val(run_name), path(merged_vcf), path(rare_regions)

    output:
    tuple val(run_name), path('cohort.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz'), emit: rare_vcf
    tuple val(run_name), path('cohort.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz.tbi'), emit: rare_tbi
    path('cohort_rare.vcf'), emit: uncompressed_vcf, optional: true
    path('frequency-filtered.cohort.cnv.vcf.gz'), emit: legacy_rare_vcf, optional: true
    path('frequency-filtered.cohort.cnv.vcf.gz.tbi'), emit: legacy_rare_tbi, optional: true

    script:
    def final_name = "cohort.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz"
    """
    # Exact variant-key (CHROM, POS, END, SVTYPE) filtering in Python/pysam:
    # avoids both -R multi-query duplication and -T --targets-overlap 1 leakage
    # of excluded common polymorphisms or opposite-SVTYPE calls.
    python3 "${projectDir}/bin/filter_rare_cnvs.py" \\
        --filter-vcf-in "${merged_vcf}" \\
        --rare-regions-in "${rare_regions}" \\
        --filter-vcf-out "${final_name}" \\
        --uncompressed-vcf-out "cohort_rare.vcf" \\
        --legacy-vcf-out "frequency-filtered.cohort.cnv.vcf.gz"
    """
}

// Backward-compatibility & staging wrappers
workflow filterRareCnvs {
    take: cohort_ch
    main:
        def ctrl_ch = Channel.value(params.get('control_samples', null) ? file(params.control_samples, checkIfExists: true) : [])
        def ped_ch  = Channel.value(params.get('pedigree', null) ? file(params.pedigree, checkIfExists: true) : [])
        def sex_param = params.get('sex_info', null) ?: params.get('sexinfo', null)
        def sex_ch  = Channel.value(sex_param ? file(sex_param, checkIfExists: true) : [])
        def man_ch  = Channel.value(params.get('pop_tracks_manifest', null) ? file(params.pop_tracks_manifest, checkIfExists: true) : [])
        def ss_param = params.get('samplesheet_bams', null) ?: params.get('samplesheet_crams', null)
        def ss_ch   = Channel.value(ss_param && file(ss_param).exists() ? file(ss_param) : [])

        def pop_stage_list = []
        if (params.pop_tracks_manifest) {
            def mf = file(params.pop_tracks_manifest, checkIfExists: true)
            def msep = mf.name.toLowerCase().endsWith('.tsv') ? '\t' : ','
            def saw_data_line = false
            mf.eachLine { line ->
                def trimmed = line.trim()
                if (!trimmed || trimmed.startsWith('#')) return
                def cols = trimmed.split(msep, -1)
                if (!saw_data_line) {
                    saw_data_line = true
                    def h0 = cols[0].trim().toLowerCase()
                    if (h0 in ['subpopulation_name', 'population', 'pop', 'name', 'subpop', 'track']) return
                }
                if (cols.size() >= 2 && cols[1].trim()) {
                    pop_stage_list.addAll(_collect_staged_file_with_index(cols[1].trim()))
                }
            }
        }
        if (params.pop_tracks) {
            params.pop_tracks.toString().split(',').each { item ->
                if (item.contains('=')) {
                    def p = item.split('=', 2)[1].trim()
                    pop_stage_list.addAll(_collect_staged_file_with_index(p))
                }
            }
        }
        if (params.pop_vcf) {
            pop_stage_list.addAll(_collect_staged_file_with_index(params.pop_vcf.toString()))
        }
        if (params.pop_vcfs) {
            params.pop_vcfs.toString().split(',').each { item ->
                def p = item.contains('=') ? item.split('=', 2)[1].trim() : item.trim()
                if (p) pop_stage_list.addAll(_collect_staged_file_with_index(p))
            }
        }
        [
            params.gnomad_afr, params.thousand_g_lwk, params.gnomad_nfe,
            params.gnomad_sas, params.gnomad_eas, params.gnomad_amr,
            params.gnomad_fin, params.gnomad_mid, params.gnomad_asj
        ].each { p ->
            if (p) pop_stage_list.addAll(_collect_staged_file_with_index(p.toString()))
        }
        def pop_files_ch = Channel.value(pop_stage_list ? pop_stage_list.unique() : [])

        FILTER_RARE_CNVS(cohort_ch, ctrl_ch, ped_ch, sex_ch, man_ch, pop_files_ch, ss_ch)
    emit:
        rare_data     = FILTER_RARE_CNVS.out.rare_data
        excluded_data = FILTER_RARE_CNVS.out.excluded_data
}

workflow filterVcfByRareRegions {
    take: vcf_and_regions
    main:
        FILTER_VCF_BY_RARE_REGIONS(vcf_and_regions)
    emit:
        rare_vcf = FILTER_VCF_BY_RARE_REGIONS.out.rare_vcf
        rare_tbi = FILTER_VCF_BY_RARE_REGIONS.out.rare_tbi
}
