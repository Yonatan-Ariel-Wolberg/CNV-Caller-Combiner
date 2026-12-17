#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * SUBWORKFLOW: subworkflows/phase2_calling.nf
 * =================================================================================================
 * Part 1, Phase 2 (Stages 4-6) — CNV/SV Calling, Quality Filtering & Lander-Waterman Normalisation
 *
 *   - Stage 4 : Multi-caller CNV discovery
 *                 * Local callers : CANOES, CLAMMS, CNVkit, ExomeDepth, GATK-gCNV, XHMM
 *                 * Cloud caller  : Illumina DRAGEN Germline Enrichment CNV Caller
 *               plus parallel SV discovery (`SvABA` local / `DRAGEN SV` cloud) for Stage 8
 *               breakpoint refinement.
 *               Supports `--prebuilt_caller_vcfs <dir>` to reuse pre-computed Stage 4 raw VCFs
 *               (and CNVkit `.cnr` / SvABA VCFs when present) and jump directly into Stages 5-20!
 *   - Stage 5 : Caller-Specific Quality Score Filtering (`balanced` / `high_precision` / `max_sensitivity`).
 *   - Stage 6 : Caller-Specific Quality Score Normalisation (adjusted Lander-Waterman equation -> [0, 1000]).
 *
 * Exports:
 *   - PHASE2_CALLING            : Full Stages 4-6 used by `local`, `diagnostic`, `full`, `full_with_dragen`.
 *   - PHASE2_FILTER_NORMALISE   : Reusable Stages 5-6 over existing caller VCF directories (used by
 *                                 standalone `--workflow filter`, `merge`, `truvari`, `survivor`).
 *
 * Extension Point (Senior Scientists):
 *   To plug in an 8th CNV caller, add its module `include`, follow the 15-line caller -> filter ->
 *   normalise pattern below, and register its directory parameter in `lib/WorkflowUtils.groovy`.
 * =================================================================================================
 */

// Shared VCF provenance and autosome discovery utilities
include { extract_sample_id_from_vcf; detect_autosomes } from '../modules/common/vcf_helpers.nf'

// Stage 4 CNV and SV discovery modules (7 CNV callers + SvABA local assembly SV caller)
include { CANOES }     from '../modules/callers/modules-canoes.nf'
include { CLAMMS }     from '../modules/callers/modules-clamms.nf'
include { XHMM }       from '../modules/callers/modules-xhmm.nf'
include { CNVKIT }     from '../modules/callers/modules-cnvkit.nf'
include { GATK_GCNV }  from '../modules/callers/modules-gatk-gcnv.nf'
include { DRAGEN }     from '../modules/callers/modules-icav2-dragen.nf'
include { EXOMEDEPTH } from '../modules/callers/modules-exomedepth.nf'
include { SVABA }      from '../modules/callers/modules-svaba.nf'

// Stage 5 caller-specific quality score filters (aliased separately for full vs standalone DAGs)
include {
    FILTER_CANOES_QUALITY;
    FILTER_CLAMMS_QUALITY;
    FILTER_XHMM_QUALITY;
    FILTER_CNVKIT_QUALITY;
    FILTER_GCNV_QUALITY;
    FILTER_DRAGEN_QUALITY;
    FILTER_EXOMEDEPTH_QUALITY;
    FILTER_CANOES_QUALITY as FILTER_CANOES_FULL;
    FILTER_CLAMMS_QUALITY as FILTER_CLAMMS_FULL;
    FILTER_XHMM_QUALITY as FILTER_XHMM_FULL;
    FILTER_CNVKIT_QUALITY as FILTER_CNVKIT_FULL;
    FILTER_GCNV_QUALITY as FILTER_GCNV_FULL;
    FILTER_DRAGEN_QUALITY as FILTER_DRAGEN_FULL;
    FILTER_EXOMEDEPTH_QUALITY as FILTER_EXOMEDEPTH_FULL
} from '../modules/filters/quality-filters.nf'

// Stage 6 adjusted Lander-Waterman Phred quality normalisers (full vs gather aliases)
include {
    NORMALISE_CNV_QUALITY_SCORES as NORM_CANOES_FULL;
    NORMALISE_CNV_QUALITY_SCORES as NORM_CLAMMS_FULL;
    NORMALISE_CNV_QUALITY_SCORES as NORM_XHMM_FULL;
    NORMALISE_CNV_QUALITY_SCORES as NORM_CNVKIT_FULL;
    NORMALISE_CNV_QUALITY_SCORES as NORM_GCNV_FULL;
    NORMALISE_CNV_QUALITY_SCORES as NORM_DRAGEN_FULL;
    NORMALISE_CNV_QUALITY_SCORES as NORM_EXOMEDEPTH_FULL;
    NORMALISE_CNV_QUALITY_SCORES as NORM_CANOES_GATHER;
    NORMALISE_CNV_QUALITY_SCORES as NORM_CLAMMS_GATHER;
    NORMALISE_CNV_QUALITY_SCORES as NORM_XHMM_GATHER;
    NORMALISE_CNV_QUALITY_SCORES as NORM_CNVKIT_GATHER;
    NORMALISE_CNV_QUALITY_SCORES as NORM_GCNV_GATHER;
    NORMALISE_CNV_QUALITY_SCORES as NORM_DRAGEN_GATHER;
    NORMALISE_CNV_QUALITY_SCORES as NORM_EXOMEDEPTH_GATHER
} from '../modules/normalise/normalise-quality.nf'

// Shared SV VCF indexing and caller-independent target coverage fallback
include { BGZIP_SORT_INDEX_SV_VCF } from '../modules/common/bgzip-sort-index.nf'
include { COMPUTE_TARGET_COVERAGE } from '../modules/ml/modules-feature-extraction.nf'

/**
 * Helper to locate pre-built Stage 4 raw VCFs inside `--prebuilt_caller_vcfs/<out_dir>`.
 * Strictly selects `*.raw.*.vcf*` (excluding `.tbi`, `.csi`, `quality-filtered`, `quality-normalised`)
 * so Stages 5-6 never accidentally re-filter already filtered VCFs.
 */
def discover_prebuilt_raw_vcfs(String root_dir, String subdir, String caller_token) {
    def candidates = [
        new File("${root_dir}/${subdir}/vcfs"),
        new File("${root_dir}/${subdir}")
    ]
    def target_dir = candidates.find { it.exists() && it.isDirectory() }
    if (!target_dir) return null
    def raw_files = target_dir.listFiles()?.findAll { f ->
        def n = f.name.toLowerCase()
        f.isFile() &&
        (n.endsWith('.vcf') || n.endsWith('.vcf.gz')) &&
        !n.endsWith('.tbi') && !n.endsWith('.csi') &&
        !n.contains('quality-filtered') && !n.contains('quality-normalised') &&
        (n.contains(".raw.${caller_token}.") || n.contains(".raw."))
    } ?: []
    return raw_files.isEmpty() ? null : raw_files.sort { it.name }
}

/**
 * Part 1, Phase 2 orchestrator subworkflow (Stages 4-6).
 * Executes all enabled local and cloud CNV callers (or ingests pre-built Stage 4 raw VCFs
 * via `--prebuilt_caller_vcfs`), chains caller-specific quality score filtering (Stage 5)
 * and unified Phred quality normalisation (Stage 6), extracts fallback target coverage when
 * CNVkit `.cnr` tracks are absent, and gathers prioritised SV VCFs for Stage 8 refinement.
 */
workflow PHASE2_CALLING {
    take:
        ch_samplesheet_bams
        ch_unsliced_bams
        ref_fa_common
        ref_fai_common
        workflow_mode

    main:
        // Accumulators for normalised per-sample caller VCFs, evaluation checkpoints, and auxiliary tracks
        caller_vcf_channels  = []
        raw_vcfs_comp        = Channel.empty()
        filtered_vcfs_comp   = Channel.empty()
        normalised_vcfs_comp = Channel.empty()
        dragen_sv_ch         = Channel.empty()
        ch_coverage_cnn      = Channel.empty()
        dragen_ran           = false
        has_cnvkit_cnr       = false
        sv_ran               = false

        // Stage 5/6 bypass toggles and optional Stage 4 prebuilt VCF reuse directory
        def skip_filter = params.get('skip_quality_filtering', false)
        def skip_norm   = params.get('skip_normalisation', false) || params.get('skip_quality_normalisation', false)
        def prebuilt    = params.get('prebuilt_caller_vcfs', null)?.toString()?.trim() ?: null

        if (prebuilt) {
            log.info "[Phase 2 | Stage 4 Reuse] Loading pre-generated Stage 4 raw caller VCFs from: ${prebuilt}"
        }

        // -------------------------------------------------------------------------
        // 1. CANOES (Negative Binomial HMM)
        // -------------------------------------------------------------------------
        def should_run_canoes = WorkflowUtils.isCallerEnabled(params, 'canoes', workflow_mode)
        def canoes_prebuilt   = prebuilt ? discover_prebuilt_raw_vcfs(prebuilt, 'out_CANOES', 'canoes') : null
        if (should_run_canoes && (canoes_prebuilt || ((params.get('fai', false) || params.get('ref', false) || params.get('fasta', false)) && (params.get('samplesheet_bams', false) || params.get('samplesheet_crams', false))))) {
            def canoes_raw
            if (canoes_prebuilt) {
                canoes_raw = Channel.fromList(canoes_prebuilt.collect { file(it.absolutePath) })
            } else {
                def canoes_probes_p = params.probes ?: params.probes_bed ?: params.targets
                def chroms          = detect_autosomes(canoes_probes_p)
                def canoes_bam_list = ch_samplesheet_bams.collectFile(sort: true) { item -> [ 'canoes_bam_list_unsorted.txt', "${item[0]}\t${item[1]}\n" ] }
                CANOES(canoes_bam_list, file(WorkflowUtils.resolveParam(params, 'fai') ?: "${ref_fa_common}.fai"), Channel.fromList(chroms))
                canoes_raw = CANOES.out.sorted_vcf.flatten()
            }
            // Stage 4 -> Stage 5 quality filtering -> Stage 6 Lander-Waterman normalisation (CANOES)
            raw_vcfs_comp = raw_vcfs_comp.mix(canoes_raw.map { f -> ["CANOES_raw", f] })
            def canoes_for_norm = canoes_raw
            if (!skip_filter) {
                FILTER_CANOES_FULL(canoes_raw.filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }.map { f -> ['CANOES_full', f] })
                canoes_for_norm    = FILTER_CANOES_FULL.out.filtered_data.map { it[2] }.flatten()
                filtered_vcfs_comp = filtered_vcfs_comp.mix(canoes_for_norm.map { f -> ["CANOES_filtered", f] })
            }
            if (!skip_norm) {
                // Normalise CANOES Q_SOME scores onto unified [0, 1000] Phred scale
                NORM_CANOES_FULL(canoes_for_norm, 'CANOES', 'out_CANOES')
                caller_vcf_channels << NORM_CANOES_FULL.out.normalised_vcf.map { f -> [extract_sample_id_from_vcf(f), f] }
                normalised_vcfs_comp = normalised_vcfs_comp.mix(NORM_CANOES_FULL.out.normalised_vcf.map { f -> ["CANOES", f] })
            } else {
                caller_vcf_channels << canoes_for_norm.map { f -> [extract_sample_id_from_vcf(f), f] }
                normalised_vcfs_comp = normalised_vcfs_comp.mix(canoes_for_norm.map { f -> ["CANOES", f] })
            }
        }

        // -------------------------------------------------------------------------
        // 2. CLAMMS (Finite Mixture Model + k-d Tree Panel)
        // -------------------------------------------------------------------------
        def should_run_clamms = WorkflowUtils.isCallerEnabled(params, 'clamms', workflow_mode)
        def clamms_prebuilt   = prebuilt ? discover_prebuilt_raw_vcfs(prebuilt, 'out_CLAMMS', 'clamms') : null
        if (should_run_clamms && (clamms_prebuilt || ((params.get('fai', false) || params.get('ref', false) || params.get('fasta', false)) && (params.get('samplesheet_bams', false) || params.get('samplesheet_crams', false))))) {
            def clamms_raw
            if (clamms_prebuilt) {
                clamms_raw = Channel.fromList(clamms_prebuilt.collect { file(it.absolutePath) })
            } else {
                // Emit deterministic sorted sample ID list required for CLAMMS cohort BED-to-VCF export
                def clamms_sample_list = ch_samplesheet_bams.map { it -> it[0] + '\n' }.collectFile(name: 'clamms_sample_list.txt', sort: true)
                CLAMMS(ch_samplesheet_bams, file(WorkflowUtils.resolveParam(params, 'fai') ?: "${ref_fa_common}.fai"), clamms_sample_list)
                clamms_raw = CLAMMS.out.sorted_vcf.flatten()
            }
            // Record raw checkpoint and chain Stage 5 filtering + Stage 6 quality normalisation (CLAMMS)
            raw_vcfs_comp = raw_vcfs_comp.mix(clamms_raw.map { f -> ["CLAMMS_raw", f] })
            def clamms_for_norm = clamms_raw
            if (!skip_filter) {
                FILTER_CLAMMS_FULL(clamms_raw.filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }.map { f -> ['CLAMMS_full', f] })
                clamms_for_norm    = FILTER_CLAMMS_FULL.out.filtered_data.map { it[2] }.flatten()
                filtered_vcfs_comp = filtered_vcfs_comp.mix(clamms_for_norm.map { f -> ["CLAMMS_filtered", f] })
            }
            if (!skip_norm) {
                // Normalise CLAMMS Q_SOME / Q_EXACT metrics onto unified Phred scale
                NORM_CLAMMS_FULL(clamms_for_norm, 'CLAMMS', 'out_CLAMMS')
                caller_vcf_channels << NORM_CLAMMS_FULL.out.normalised_vcf.map { f -> [extract_sample_id_from_vcf(f), f] }
                normalised_vcfs_comp = normalised_vcfs_comp.mix(NORM_CLAMMS_FULL.out.normalised_vcf.map { f -> ["CLAMMS", f] })
            } else {
                caller_vcf_channels << clamms_for_norm.map { f -> [extract_sample_id_from_vcf(f), f] }
                normalised_vcfs_comp = normalised_vcfs_comp.mix(clamms_for_norm.map { f -> ["CLAMMS", f] })
            }
        }

        // -------------------------------------------------------------------------
        // 3. XHMM (PCA/SVD Denoising + Viterbi HMM)
        // -------------------------------------------------------------------------
        def should_run_xhmm = WorkflowUtils.isCallerEnabled(params, 'xhmm', workflow_mode)
        def xhmm_prebuilt   = prebuilt ? discover_prebuilt_raw_vcfs(prebuilt, 'out_XHMM', 'xhmm') : null
        if (should_run_xhmm && (xhmm_prebuilt || params.get('samplesheet_bams', false) || params.get('samplesheet_crams', false))) {
            def xhmm_raw
            if (xhmm_prebuilt) {
                xhmm_raw = Channel.fromList(xhmm_prebuilt.collect { file(it.absolutePath) })
            } else {
                XHMM(ch_samplesheet_bams)
                xhmm_raw = XHMM.out.sorted_vcf.flatten()
            }
            // Record raw checkpoint and chain Stage 5 filtering + Stage 6 quality normalisation (XHMM)
            raw_vcfs_comp = raw_vcfs_comp.mix(xhmm_raw.map { f -> ["XHMM_raw", f] })
            def xhmm_for_norm = xhmm_raw
            if (!skip_filter) {
                FILTER_XHMM_FULL(xhmm_raw.filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }.map { f -> ['XHMM_full', f] })
                xhmm_for_norm      = FILTER_XHMM_FULL.out.filtered_data.map { it[2] }.flatten()
                filtered_vcfs_comp = filtered_vcfs_comp.mix(xhmm_for_norm.map { f -> ["XHMM_filtered", f] })
            }
            if (!skip_norm) {
                // Normalise XHMM Q_SOME / mean_RD scores onto unified Phred scale
                NORM_XHMM_FULL(xhmm_for_norm, 'XHMM', 'out_XHMM')
                caller_vcf_channels << NORM_XHMM_FULL.out.normalised_vcf.map { f -> [extract_sample_id_from_vcf(f), f] }
                normalised_vcfs_comp = normalised_vcfs_comp.mix(NORM_XHMM_FULL.out.normalised_vcf.map { f -> ["XHMM", f] })
            } else {
                caller_vcf_channels << xhmm_for_norm.map { f -> [extract_sample_id_from_vcf(f), f] }
                normalised_vcfs_comp = normalised_vcfs_comp.mix(xhmm_for_norm.map { f -> ["XHMM", f] })
            }
        }

        // -------------------------------------------------------------------------
        // 4. CNVkit (On-Target + 100 kb Antitarget CBS Segmentation)
        // -------------------------------------------------------------------------
        def should_run_cnvkit   = WorkflowUtils.isCallerEnabled(params, 'cnvkit', workflow_mode)
        def cnvkit_prebuilt     = prebuilt ? discover_prebuilt_raw_vcfs(prebuilt, 'out_CNVKIT', 'cnvkit') : null
        def cnvkit_targets_path = WorkflowUtils.resolveParam(params, 'probes_bed') ?: ''
        def cnvkit_fasta_path   = WorkflowUtils.resolveParam(params, 'ref') ?: ''
        def has_cnvkit_inputs   = should_run_cnvkit && (params.get('bams', false) || params.get('samplesheet_bams', false) || params.get('samplesheet_crams', false)) && cnvkit_fasta_path && cnvkit_targets_path && params.get('refflat', false)

        if (should_run_cnvkit && (cnvkit_prebuilt || has_cnvkit_inputs)) {
            def cnvkit_raw
            if (cnvkit_prebuilt) {
                cnvkit_raw = Channel.fromList(cnvkit_prebuilt.collect { file(it.absolutePath) })
                // Reuse pre-computed reference-normalised .cnr coverage files recursively (out_CNVKIT/calls/<sid>/<sid>.cnr)
                def cnr_dir = new File("${prebuilt}/out_CNVKIT")
                def cnr_files = []
                if (cnr_dir.exists()) {
                    cnr_dir.eachFileRecurse(groovy.io.FileType.FILES) { f ->
                        if (f.name.endsWith('.cnr')) cnr_files << f
                    }
                    cnr_files.sort { it.name }
                }
                if (!cnr_files.isEmpty()) {
                    ch_coverage_cnn = Channel.fromList(cnr_files.collect { f ->
                        [ f.name.replaceAll(/\.cnr$/, '').replaceAll(/\.md$/, ''), file(f.absolutePath) ]
                    })
                    has_cnvkit_cnr = true
                }
            } else {
                def ch_bams_cnvkit_resolved
                if (params.get('bams', false)) {
                    def glob_pattern_full = params.bams.contains('{') ? params.bams : params.bams.replaceAll(/\.bam$/, '.{bam,bai,bam.bai}')
                    ch_bams_cnvkit_resolved = Channel.fromPath(glob_pattern_full)
                        .map { it ->
                            def sample_id = it.name.replaceAll(/\.bam\.bai$/, '').replaceAll(/\.bam$/, '').replaceAll(/\.bai$/, '').replaceAll(/\.md$/, '')
                            [sample_id, it]
                        }
                        .groupTuple(size: 2)
                        .map { id, files -> [id, files.find { it.extension == 'bam' }, files.find { it.extension == 'bai' }] }
                        .ifEmpty { error "CNVkit step received no BAMs. Check the --bams parameter value matches existing BAM files." }
                } else {
                    // CNVkit requires unsliced alignments so antitarget (off-target) coverage is preserved
                    ch_bams_cnvkit_resolved = ch_unsliced_bams
                }
                CNVKIT(
                    ch_bams_cnvkit_resolved,
                    file(cnvkit_fasta_path),
                    file(cnvkit_targets_path),
                    file(params.refflat),
                    ch_bams_cnvkit_resolved.first().map { it[1] }
                )
                cnvkit_raw      = CNVKIT.out.sorted_vcf.flatten()
                ch_coverage_cnn = CNVKIT.out.cnr
                has_cnvkit_cnr  = true
            }
            // Record raw checkpoint and chain Stage 5 filtering + Stage 6 normalisation (CNVkit)
            raw_vcfs_comp = raw_vcfs_comp.mix(cnvkit_raw.map { f -> ["CNVKIT_raw", f] })
            def cnvkit_for_norm = cnvkit_raw
            if (!skip_filter) {
                FILTER_CNVKIT_FULL(cnvkit_raw.filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }.map { f -> ['CNVKIT_full', f] })
                cnvkit_for_norm    = FILTER_CNVKIT_FULL.out.filtered_data.map { it[2] }.flatten()
                filtered_vcfs_comp = filtered_vcfs_comp.mix(cnvkit_for_norm.map { f -> ["CNVKIT_filtered", f] })
            }
            if (!skip_norm) {
                // Convert CNVkit segment log2/probe evidence onto unified Phred quality scale
                NORM_CNVKIT_FULL(cnvkit_for_norm, 'CNVKIT', 'out_CNVKIT')
                caller_vcf_channels << NORM_CNVKIT_FULL.out.normalised_vcf.map { f -> [extract_sample_id_from_vcf(f), f] }
                normalised_vcfs_comp = normalised_vcfs_comp.mix(NORM_CNVKIT_FULL.out.normalised_vcf.map { f -> ["CNVKIT", f] })
            } else {
                caller_vcf_channels << cnvkit_for_norm.map { f -> [extract_sample_id_from_vcf(f), f] }
                normalised_vcfs_comp = normalised_vcfs_comp.mix(cnvkit_for_norm.map { f -> ["CNVKIT", f] })
            }
        }

        // -------------------------------------------------------------------------
        // 5. GATK-gCNV (Hierarchical Bayesian MCMC / ADVI + Ploidy Priors)
        // -------------------------------------------------------------------------
        def should_run_gatk   = WorkflowUtils.isCallerEnabled(params, 'gatk', workflow_mode)
        def gcnv_prebuilt     = prebuilt ? discover_prebuilt_raw_vcfs(prebuilt, 'out_GCNV', 'gatk-gcnv') : null
        def gatk_targets_path = WorkflowUtils.resolveParam(params, 'probes_bed') ?: ''
        def gatk_fasta_path   = WorkflowUtils.resolveParam(params, 'ref') ?: ''
        def gatk_fai_path     = WorkflowUtils.resolveParam(params, 'fai') ?: "${gatk_fasta_path}.fai"
        def gatk_dict_path    = WorkflowUtils.resolveParam(params, 'dict') ?: ''
        def has_gatk_inputs   = should_run_gatk && !params.skip_gcnv_training && (params.get('samples_path', false) || params.get('samplesheet_bams', false) || params.get('samplesheet_crams', false)) && gatk_fasta_path && gatk_fai_path && gatk_dict_path && gatk_targets_path

        if (should_run_gatk && (gcnv_prebuilt || has_gatk_inputs)) {
            def gcnv_raw
            if (gcnv_prebuilt) {
                gcnv_raw = Channel.fromList(gcnv_prebuilt.collect { file(it.absolutePath) })
            } else {
                // Resolve either explicit glob (--samples_path) or Phase 1 staged BAM/CRAM channel
                def ch_bams_gcnv_resolved
                if (params.get('samples_path', false)) {
                    ch_bams_gcnv_resolved = Channel.fromPath(params.samples_path)
                        .filter { it.name.endsWith('.bam') || it.name.endsWith('.cram') }
                        .map { it ->
                            def index_file = file(WorkflowUtils.resolveIndexPath(it.toString(), null))
                            return [ it.baseName.replaceAll(/\.md$/, ''), it, index_file ]
                        }
                } else {
                    ch_bams_gcnv_resolved = ch_samplesheet_bams
                }
                GATK_GCNV(
                    ch_bams_gcnv_resolved,
                    file(gatk_fasta_path),
                    file(gatk_fai_path),
                    file(gatk_dict_path),
                    file(gatk_targets_path)
                )
                gcnv_raw = GATK_GCNV.out.sorted_vcf.flatten()
            }
            // Record raw checkpoint; exclude per-interval VCFs before segment quality filtering
            raw_vcfs_comp = raw_vcfs_comp.mix(gcnv_raw.map { f -> ["GCNV_raw", f] })
            def gcnv_for_norm = gcnv_raw
            if (!skip_filter) {
                def gcnv_probes_path = params.probes_bed ?: params.probes ?: params.targets ?: gatk_targets_path
                FILTER_GCNV_FULL(gcnv_raw.filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') && !it.name.contains('genotyped_intervals') }.map { f -> ['GCNV_full', f] }, Channel.value(file(gcnv_probes_path)))
                gcnv_for_norm      = FILTER_GCNV_FULL.out.filtered_data.map { it[2] }.flatten()
                filtered_vcfs_comp = filtered_vcfs_comp.mix(gcnv_for_norm.map { f -> ["GCNV_filtered", f] })
            }
            if (!skip_norm) {
                // Normalise GATK-gCNV QS/QA segment posteriors onto unified Phred scale
                NORM_GCNV_FULL(gcnv_for_norm, 'GATK', 'out_GCNV')
                caller_vcf_channels << NORM_GCNV_FULL.out.normalised_vcf.map { f -> [extract_sample_id_from_vcf(f), f] }
                normalised_vcfs_comp = normalised_vcfs_comp.mix(NORM_GCNV_FULL.out.normalised_vcf.map { f -> ["GCNV", f] })
            } else {
                caller_vcf_channels << gcnv_for_norm.map { f -> [extract_sample_id_from_vcf(f), f] }
                normalised_vcfs_comp = normalised_vcfs_comp.mix(gcnv_for_norm.map { f -> ["GCNV", f] })
            }
        }

        // -------------------------------------------------------------------------
        // 6. DRAGEN (Illumina ICAv2 Cloud Germline Enrichment CNV + SV Caller)
        // -------------------------------------------------------------------------
        def should_run_dragen = WorkflowUtils.isCallerEnabled(params, 'dragen', workflow_mode)
        def dragen_prebuilt   = prebuilt ? discover_prebuilt_raw_vcfs(prebuilt, 'out_DRAGEN', 'dragen') : null
        // Strictly bypass cloud DRAGEN execution under sovereign local and diagnostic modes
        if (should_run_dragen && workflow_mode != 'local' && workflow_mode != 'diagnostic') {
            if (dragen_prebuilt) {
                // Reuse pre-downloaded Stage 4 DRAGEN CNV VCFs and run Stages 5-6 locally
                def dragen_raw = Channel.fromList(dragen_prebuilt.collect { file(it.absolutePath) })
                raw_vcfs_comp  = raw_vcfs_comp.mix(dragen_raw.map { f -> ["DRAGEN_raw", f] })
                def dragen_for_norm = dragen_raw
                if (!skip_filter) {
                    FILTER_DRAGEN_FULL(dragen_raw.filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }.map { f -> ['DRAGEN_full', f] })
                    dragen_for_norm    = FILTER_DRAGEN_FULL.out.filtered_data.map { it[2] }.flatten()
                    filtered_vcfs_comp = filtered_vcfs_comp.mix(dragen_for_norm.map { f -> ["DRAGEN_filtered", f] })
                }
                if (!skip_norm) {
                    NORM_DRAGEN_FULL(dragen_for_norm, 'DRAGEN', 'out_DRAGEN')
                    caller_vcf_channels << NORM_DRAGEN_FULL.out.normalised_vcf.map { f -> [extract_sample_id_from_vcf(f), f] }
                    normalised_vcfs_comp = normalised_vcfs_comp.mix(NORM_DRAGEN_FULL.out.normalised_vcf.map { f -> ["DRAGEN", f] })
                } else {
                    caller_vcf_channels << dragen_for_norm.map { f -> [extract_sample_id_from_vcf(f), f] }
                    normalised_vcfs_comp = normalised_vcfs_comp.mix(dragen_for_norm.map { f -> ["DRAGEN", f] })
                }
            } else if (params.get('cramFilePairsUploadPath', false)) {
                // Discover indexed un-surjected CRAM/BAM pairs for ICAv2 FPGA cloud calling
                Channel.fromPath(params.cramFilePairsUploadPath, checkIfExists: true)
                    .filter { f -> f.name.endsWith('.cram') || f.name.endsWith('.bam') }
                    .map { primary ->
                        def sampleId  = primary.name.replaceAll(/\.(cram|bam)$/, '').replaceAll(/\.md$/, '')
                        def indexFile = file(WorkflowUtils.resolveIndexPath(primary.toString(), null))
                        [sampleId, [primary, indexFile.exists() ? indexFile : null]]
                    }
                    .filter { sampleId, pair -> pair[1] != null }
                    .ifEmpty { error "DRAGEN path: no indexed CRAM/BAM pairs found in '${params.cramFilePairsUploadPath}'." }
                    .set { ch_cramPairs_full_dragen }
                // Dispatch cloud DRAGEN batch and capture both CNV and Manta-derived SV channels
                DRAGEN(ch_cramPairs_full_dragen)
                dragen_ran   = true
                dragen_sv_ch = DRAGEN.out.sv_vcf_tuple
                def dragen_raw = DRAGEN.out.sorted_vcf.flatten()
                raw_vcfs_comp  = raw_vcfs_comp.mix(dragen_raw.map { f -> ["DRAGEN_raw", f] })
                def dragen_for_norm = dragen_raw
                if (!skip_filter) {
                    FILTER_DRAGEN_FULL(dragen_raw.filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }.map { f -> ['DRAGEN_full', f] })
                    dragen_for_norm    = FILTER_DRAGEN_FULL.out.filtered_data.map { it[2] }.flatten()
                    filtered_vcfs_comp = filtered_vcfs_comp.mix(dragen_for_norm.map { f -> ["DRAGEN_filtered", f] })
                }
                if (!skip_norm) {
                    NORM_DRAGEN_FULL(dragen_for_norm, 'DRAGEN', 'out_DRAGEN')
                    caller_vcf_channels << NORM_DRAGEN_FULL.out.normalised_vcf.map { f -> [extract_sample_id_from_vcf(f), f] }
                    normalised_vcfs_comp = normalised_vcfs_comp.mix(NORM_DRAGEN_FULL.out.normalised_vcf.map { f -> ["DRAGEN", f] })
                } else {
                    caller_vcf_channels << dragen_for_norm.map { f -> [extract_sample_id_from_vcf(f), f] }
                    normalised_vcfs_comp = normalised_vcfs_comp.mix(dragen_for_norm.map { f -> ["DRAGEN", f] })
                }
            }
        }

        // -------------------------------------------------------------------------
        // 7. ExomeDepth (Discrete Beta-Binomial + Dynamic Reference Selection)
        // -------------------------------------------------------------------------
        def should_run_exomedepth   = WorkflowUtils.isCallerEnabled(params, 'exomedepth', workflow_mode)
        def exomedepth_prebuilt     = prebuilt ? discover_prebuilt_raw_vcfs(prebuilt, 'out_EXOMEDEPTH', 'exomedepth') : null
        def exomedepth_probes_path  = WorkflowUtils.resolveParam(params, 'probes_bed') ?: ''

        if (should_run_exomedepth && (exomedepth_prebuilt || ((params.get('samplesheet_bams', false) || params.get('samplesheet_crams', false)) && exomedepth_probes_path))) {
            def exomedepth_raw
            if (exomedepth_prebuilt) {
                exomedepth_raw = Channel.fromList(exomedepth_prebuilt.collect { file(it.absolutePath) })
            } else {
                // Build deterministic SampleID<TAB>BAM manifest so ExomeDepth preserves exact IDs
                def exomedepth_bam_list = ch_samplesheet_bams.collectFile(sort: true) { item -> [ 'exomedepth_bam_list.txt', "${item[0]}\t${item[1]}\n" ] }
                EXOMEDEPTH(exomedepth_bam_list, file(exomedepth_probes_path), file(WorkflowUtils.resolveParam(params, 'fai') ?: "${ref_fa_common}.fai"))
                exomedepth_raw = EXOMEDEPTH.out.sorted_vcf.flatten()
            }
            // Record raw checkpoint and chain Stage 5 Bayes-Factor filtering + Stage 6 normalisation
            raw_vcfs_comp = raw_vcfs_comp.mix(exomedepth_raw.map { f -> ["EXOMEDEPTH_raw", f] })
            def exomedepth_for_norm = exomedepth_raw
            if (!skip_filter) {
                FILTER_EXOMEDEPTH_FULL(exomedepth_raw.filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }.map { f -> ['EXOMEDEPTH_full', f] })
                exomedepth_for_norm = FILTER_EXOMEDEPTH_FULL.out.filtered_data.map { it[2] }.flatten()
                filtered_vcfs_comp  = filtered_vcfs_comp.mix(exomedepth_for_norm.map { f -> ["EXOMEDEPTH_filtered", f] })
            }
            if (!skip_norm) {
                NORM_EXOMEDEPTH_FULL(exomedepth_for_norm, 'EXOMEDEPTH', 'out_EXOMEDEPTH')
                caller_vcf_channels << NORM_EXOMEDEPTH_FULL.out.normalised_vcf.map { f -> [extract_sample_id_from_vcf(f), f] }
                normalised_vcfs_comp = normalised_vcfs_comp.mix(NORM_EXOMEDEPTH_FULL.out.normalised_vcf.map { f -> ["EXOMEDEPTH", f] })
            } else {
                caller_vcf_channels << exomedepth_for_norm.map { f -> [extract_sample_id_from_vcf(f), f] }
                normalised_vcfs_comp = normalised_vcfs_comp.mix(exomedepth_for_norm.map { f -> ["EXOMEDEPTH", f] })
            }
        }

        // -------------------------------------------------------------------------
        // Caller-independent target coverage fallback when CNVkit .cnr is absent
        // -------------------------------------------------------------------------
        def cov_target_p = WorkflowUtils.resolveParam(params, 'probes_bed') ?: false
        if (!has_cnvkit_cnr && (params.get('samplesheet_bams', false) || params.get('samplesheet_crams', false)) && cov_target_p && file(cov_target_p.toString()).exists()) {
            COMPUTE_TARGET_COVERAGE(ch_samplesheet_bams, file(cov_target_p))
            ch_coverage_cnn = COMPUTE_TARGET_COVERAGE.out.coverage_cnn
        }

        // -------------------------------------------------------------------------
        // Stage 4b: Parallel SV Calling (SvABA local / DRAGEN SV cloud) for Stage 8
        // -------------------------------------------------------------------------
        // Collect candidate SV VCFs with explicit priority rank: 1=SvABA, 2=live DRAGEN SV, 3=dragen_sv_dir
        def ch_sv_ranked = Channel.empty()
        def svaba_prebuilt_dir = prebuilt ? new File("${prebuilt}/out_SVABA") : null
        def svaba_prebuilt_vcfs = (svaba_prebuilt_dir && svaba_prebuilt_dir.exists()) ?
            (svaba_prebuilt_dir.listFiles()?.findAll { it.isFile() && (it.name.endsWith('.vcf.gz') || it.name.endsWith('.vcf')) && !it.name.endsWith('.tbi') } ?: []) : []

        if (params.get('run_svaba', false) && !svaba_prebuilt_vcfs.isEmpty()) {
            // Partition prebuilt SvABA VCFs into already tabix-indexed vs unindexed files
            def indexed_svaba   = svaba_prebuilt_vcfs.findAll { new File("${it.absolutePath}.tbi").exists() }
            def unindexed_svaba = svaba_prebuilt_vcfs.findAll { !new File("${it.absolutePath}.tbi").exists() }
            if (!indexed_svaba.isEmpty()) {
                def ch_svaba_idx = Channel.fromList(indexed_svaba.collect { f ->
                    def nf_f = file(f.absolutePath)
                    [ extract_sample_id_from_vcf(nf_f), [1, nf_f, file("${f.absolutePath}.tbi")] ]
                })
                ch_sv_ranked = ch_sv_ranked.mix(ch_svaba_idx)
            }
            if (!unindexed_svaba.isEmpty()) {
                def ch_svaba_pre = Channel.fromList(unindexed_svaba.collect { file(it.absolutePath) })
                BGZIP_SORT_INDEX_SV_VCF(ch_svaba_pre, 'SVABA', 'out_SVABA/sv_vcfs')
                ch_sv_ranked = ch_sv_ranked.mix(BGZIP_SORT_INDEX_SV_VCF.out.sv_vcf_tuple.map { id, vcf, tbi -> [id, [1, vcf, tbi]] })
            }
            sv_ran = true
        } else if (params.get('run_svaba', false) && (params.get('samplesheet_bams', false) || params.get('samplesheet_crams', false)) && WorkflowUtils.resolveParam(params, 'ref')) {
            // Run SvABA local de novo assembly SV caller directly on staged alignments
            def svaba_bed_p = params.get('probes_bed', null) ?: WorkflowUtils.resolveParam(params, 'probes_bed')
            SVABA(ch_samplesheet_bams, file(WorkflowUtils.resolveParam(params, 'ref')), file(WorkflowUtils.resolveParam(params, 'fai')), file(svaba_bed_p))
            ch_sv_ranked = ch_sv_ranked.mix(SVABA.out.sv_vcf.map { id, vcf, tbi -> [id, [1, vcf, tbi]] })
            sv_ran = true
        }
        if (dragen_ran) {
            // Register live ICAv2 DRAGEN SV output at priority rank 2
            ch_sv_ranked = ch_sv_ranked.mix(dragen_sv_ch.map { id, vcf, tbi -> [id, [2, vcf, tbi]] })
            sv_ran = true
        }
        if (params.get('dragen_sv_dir', false)) {
            // Standardise externally supplied DRAGEN SV VCFs at priority rank 3
            def dragen_sv_raw = Channel.fromPath("${params.dragen_sv_dir}/*.sv.vcf*")
                .filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }
            BGZIP_SORT_INDEX_SV_VCF(dragen_sv_raw, 'DRAGEN', 'out_DRAGEN/sv_vcfs')
            ch_sv_ranked = ch_sv_ranked.mix(BGZIP_SORT_INDEX_SV_VCF.out.sv_vcf_tuple.map { id, vcf, tbi -> [id, [3, vcf, tbi]] })
            sv_ran = true
        }

        // Deterministically select the single highest-priority SV VCF per sample for Stage 8
        ch_sv_vcfs = ch_sv_ranked
            .groupTuple()
            .map { id, entries ->
                def best = entries.sort { a, b -> (a[0] as int) <=> (b[0] as int) ?: a[1].name <=> b[1].name }[0]
                [id, best[1], best[2]]
            }

        // Union all active caller VCF channels into a single [sample_id, vcf] stream
        ch_all_vcfs = Channel.empty()
        if (caller_vcf_channels.size() >= 1) {
            ch_all_vcfs = caller_vcf_channels[0]
            caller_vcf_channels.drop(1).each { ch_part -> ch_all_vcfs = ch_all_vcfs.mix(ch_part) }
        } else if (!(workflow_mode == 'dragen' || params.get('cramFilePairsUploadPath', false) || params.get('dragen_sv_dir', false))) {
            exit 1, "Error: workflow requires at least one CNV caller input. Configure at least 1 caller or pass --prebuilt_caller_vcfs."
        }

    emit:
        normalised_vcfs      = ch_all_vcfs
        raw_vcfs_comp        = raw_vcfs_comp
        filtered_vcfs_comp   = filtered_vcfs_comp
        normalised_vcfs_comp = normalised_vcfs_comp
        coverage_cnn         = ch_coverage_cnn
        sv_vcfs              = ch_sv_vcfs
}

/**
 * Standalone Stages 5-6: Gather existing caller VCF directories, optionally filter (Stage 5)
 * and optionally normalise (Stage 6). Shared by `--workflow filter`, `merge`, `truvari`, `survivor`.
 */
workflow PHASE2_FILTER_NORMALISE {
    main:
        // Output accumulators: unified [sample_id, vcf] stream and stage-labeled evaluation stream
        ch      = Channel.empty()
        ch_comp = Channel.empty()
        def skip_filter = params.get('skip_quality_filtering', false)
        def skip_norm   = params.get('skip_normalisation', false) || params.get('skip_quality_normalisation', false)

        // Caller 1/7: CANOES directory ingestion -> Stage 5 filter -> Stage 6 normalisation
        if (params.get('canoes_dir', false)) {
            def canoes_raw   = Channel.fromPath(params.canoes_dir + "/*.vcf*").filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }
            def vcf_filtered = canoes_raw
            if (!skip_filter) {
                FILTER_CANOES_QUALITY(canoes_raw.map { f -> ['CANOES', f] })
                vcf_filtered = FILTER_CANOES_QUALITY.out.filtered_data.map { it[2] }.flatten()
            }
            def vcf_norm = vcf_filtered
            if (!skip_norm) {
                NORM_CANOES_GATHER(vcf_filtered, 'CANOES', 'out_CANOES')
                vcf_norm = NORM_CANOES_GATHER.out.normalised_vcf
            }
            ch      = ch.mix(vcf_norm.map { f -> [extract_sample_id_from_vcf(f), f] })
            ch_comp = ch_comp.mix(vcf_filtered.map { f -> ["CANOES_filtered", f] })
        }
        // Caller 2/7: CLAMMS directory ingestion -> Stage 5 filter -> Stage 6 normalisation
        if (params.get('clamms_dir', false)) {
            def clamms_raw   = Channel.fromPath(params.clamms_dir + "/*.vcf*").filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }
            def vcf_filtered = clamms_raw
            if (!skip_filter) {
                FILTER_CLAMMS_QUALITY(clamms_raw.map { f -> ['CLAMMS', f] })
                vcf_filtered = FILTER_CLAMMS_QUALITY.out.filtered_data.map { it[2] }.flatten()
            }
            def vcf_norm = vcf_filtered
            if (!skip_norm) {
                NORM_CLAMMS_GATHER(vcf_filtered, 'CLAMMS', 'out_CLAMMS')
                vcf_norm = NORM_CLAMMS_GATHER.out.normalised_vcf
            }
            ch      = ch.mix(vcf_norm.map { f -> [extract_sample_id_from_vcf(f), f] })
            ch_comp = ch_comp.mix(vcf_filtered.map { f -> ["CLAMMS_filtered", f] })
        }
        // Caller 3/7: XHMM directory ingestion -> Stage 5 filter -> Stage 6 normalisation
        if (params.get('xhmm_dir', false)) {
            def xhmm_raw     = Channel.fromPath(params.xhmm_dir + "/*.vcf*").filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }
            def vcf_filtered = xhmm_raw
            if (!skip_filter) {
                FILTER_XHMM_QUALITY(xhmm_raw.map { f -> ['XHMM', f] })
                vcf_filtered = FILTER_XHMM_QUALITY.out.filtered_data.map { it[2] }.flatten()
            }
            def vcf_norm = vcf_filtered
            if (!skip_norm) {
                NORM_XHMM_GATHER(vcf_filtered, 'XHMM', 'out_XHMM')
                vcf_norm = NORM_XHMM_GATHER.out.normalised_vcf
            }
            ch      = ch.mix(vcf_norm.map { f -> [extract_sample_id_from_vcf(f), f] })
            ch_comp = ch_comp.mix(vcf_filtered.map { f -> ["XHMM_filtered", f] })
        }
        // Caller 4/7: CNVkit directory ingestion -> Stage 5 filter -> Stage 6 normalisation
        if (params.get('cnvkit_dir', false)) {
            def cnvkit_raw   = Channel.fromPath(params.cnvkit_dir + "/*.vcf*").filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }
            def vcf_filtered = cnvkit_raw
            if (!skip_filter) {
                FILTER_CNVKIT_QUALITY(cnvkit_raw.map { f -> ['CNVKIT', f] })
                vcf_filtered = FILTER_CNVKIT_QUALITY.out.filtered_data.map { it[2] }.flatten()
            }
            def vcf_norm = vcf_filtered
            if (!skip_norm) {
                NORM_CNVKIT_GATHER(vcf_filtered, 'CNVKIT', 'out_CNVKIT')
                vcf_norm = NORM_CNVKIT_GATHER.out.normalised_vcf
            }
            ch      = ch.mix(vcf_norm.map { f -> [extract_sample_id_from_vcf(f), f] })
            ch_comp = ch_comp.mix(vcf_filtered.map { f -> ["CNVKIT_filtered", f] })
        }
        // Caller 5/7: GATK-gCNV directory ingestion (skipping per-interval VCFs) -> Stage 5 -> Stage 6
        if (params.get('gcnv_dir', false)) {
            def gcnv_raw     = Channel.fromPath(params.gcnv_dir + "/*.vcf*").filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }
            def vcf_filtered = gcnv_raw
            if (!skip_filter) {
                def gcnv_probes_p = params.probes_bed ?: params.probes ?: params.targets ?: params.target_bed
                FILTER_GCNV_QUALITY(gcnv_raw.filter { !it.name.contains('genotyped_intervals') }.map { f -> ['GCNV', f] }, Channel.value(file(gcnv_probes_p)))
                vcf_filtered = FILTER_GCNV_QUALITY.out.filtered_data.map { it[2] }.flatten()
            }
            def vcf_norm = vcf_filtered
            if (!skip_norm) {
                NORM_GCNV_GATHER(vcf_filtered, 'GATK', 'out_GCNV')
                vcf_norm = NORM_GCNV_GATHER.out.normalised_vcf
            }
            ch      = ch.mix(vcf_norm.map { f -> [extract_sample_id_from_vcf(f), f] })
            ch_comp = ch_comp.mix(vcf_filtered.map { f -> ["GCNV_filtered", f] })
        }
        // Caller 6/7: DRAGEN directory ingestion -> Stage 5 filter -> Stage 6 normalisation
        if (params.get('dragen_dir', false)) {
            def dragen_raw   = Channel.fromPath(params.dragen_dir + "/*.vcf*").filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }
            def vcf_filtered = dragen_raw
            if (!skip_filter) {
                FILTER_DRAGEN_QUALITY(dragen_raw.map { f -> ['DRAGEN', f] })
                vcf_filtered = FILTER_DRAGEN_QUALITY.out.filtered_data.map { it[2] }.flatten()
            }
            def vcf_norm = vcf_filtered
            if (!skip_norm) {
                NORM_DRAGEN_GATHER(vcf_filtered, 'DRAGEN', 'out_DRAGEN')
                vcf_norm = NORM_DRAGEN_GATHER.out.normalised_vcf
            }
            ch      = ch.mix(vcf_norm.map { f -> [extract_sample_id_from_vcf(f), f] })
            ch_comp = ch_comp.mix(vcf_filtered.map { f -> ["DRAGEN_filtered", f] })
        }
        // Caller 7/7: ExomeDepth directory ingestion -> Stage 5 filter -> Stage 6 normalisation
        if (params.get('exomedepth_dir', false)) {
            def exomedepth_raw = Channel.fromPath(params.exomedepth_dir + "/*.vcf*").filter { !it.name.endsWith('.tbi') && !it.name.endsWith('.csi') }
            def vcf_filtered   = exomedepth_raw
            if (!skip_filter) {
                FILTER_EXOMEDEPTH_QUALITY(exomedepth_raw.map { f -> ['EXOMEDEPTH', f] })
                vcf_filtered = FILTER_EXOMEDEPTH_QUALITY.out.filtered_data.map { it[2] }.flatten()
            }
            def vcf_norm = vcf_filtered
            if (!skip_norm) {
                NORM_EXOMEDEPTH_GATHER(vcf_filtered, 'EXOMEDEPTH', 'out_EXOMEDEPTH')
                vcf_norm = NORM_EXOMEDEPTH_GATHER.out.normalised_vcf
            }
            ch      = ch.mix(vcf_norm.map { f -> [extract_sample_id_from_vcf(f), f] })
            ch_comp = ch_comp.mix(vcf_filtered.map { f -> ["EXOMEDEPTH_filtered", f] })
        }

    emit:
        vcfs         = ch
        labeled_vcfs = ch_comp
}
