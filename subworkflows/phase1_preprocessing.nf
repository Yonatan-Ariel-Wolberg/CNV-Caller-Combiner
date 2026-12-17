#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * SUBWORKFLOW: subworkflows/phase1_preprocessing.nf
 * =================================================================================================
 * Part 1, Phase 1 (Stages 1-3) — Alignment Staging, Pangenome Surjection, Cohort QC & Target BED
 *
 *   - Stage 1 : Pangenome surjection (`vg giraffe` -> GRCh38 BAM) & 40-point verified CRAM -> BAM
 *               conversion (with automatic CRAM/BAM detection from `--samplesheet_bams` or
 *               `--samplesheet_crams`).
 *   - Stage 2 : Cohort QC (`Soft Penalisation` / `Enabled` / `Disabled`), exposed standalone via
 *               `--workflow qc`.
 *   - Stage 3 : Target BED resolution (`Soft Penalisation` / `Control Target BED` / `Mosdepth
 *               Consensus Target BED Generation`), exposed standalone via `--workflow mosdepth_consensus`.
 *
 * Extension Point (Senior Scientists):
 *   Add a new pre-calling alignment normalisation step (e.g., BQSR or custom graph aligner) inside
 *   `PHASE1_PREPROCESSING` before the `emit:` block; all downstream Stage 4 callers receive the
 *   normalised `bams` and `unsliced_bams` channels automatically.
 * =================================================================================================
 */

// Stage 1a: Forensic alignment conversion processes (CRAM -> BAM / target-padded BAM)
include {
    CONVERT_CRAM_TO_BAM_VERIFIED;
    CONVERT_CRAM_TO_TARGET_PADDED_BAM
} from '../modules/conversions/modules-conversions.nf'

// Stage 1b: Cohort-uniform HPRC GRCh38 pangenome graph realignment wrapper
include {
    RUN_PANGENOME_BAM_REALIGNMENT
} from '../modules/alignment/modules-pangenome.nf'

// Stage 3: Mosdepth empirical consensus target BED and Picard interval_list builders
include {
    RUN_MOSDEPTH;
    BUILD_CONSENSUS;
    CONVERT_BED_TO_INTERVAL_LIST
} from '../modules/common/modules-mosdepth-target.nf'

/**
 * Part 1, Phase 1 primary entry subworkflow (Stages 1a-1b).
 * Resolves BAM or CRAM alignment inputs from samplesheets, performs 40-point verified
 * CRAM-to-BAM conversion (preserving an unsliced stream for CNVkit antitarget bins when
 * target slicing is enabled), and optionally realigns the full cohort through the HPRC
 * pangenome graph so all downstream read-depth callers share an identical alignment baseline.
 */
workflow PHASE1_PREPROCESSING {
    main:
        // Initialise alignment channels and resolve reference FASTA + .fai index paths
        ch_samplesheet_bams = Channel.empty()
        ch_unsliced_bams    = Channel.empty()
        ref_fa_common       = file(WorkflowUtils.resolveParam(params, 'ref') ?: '')
        ref_fai_common      = file(WorkflowUtils.resolveParam(params, 'fai') ?: "${ref_fa_common}.fai")

        // -------------------------------------------------------------------------
        // Stage 1a: Resolve BAM / CRAM alignment channels (with verified CRAM->BAM)
        // -------------------------------------------------------------------------
        if (params.get('samplesheet_bams', false)) {
            // Inspect the first data row to auto-detect CRAM paths supplied under --samplesheet_bams
            def ss_file       = file(params.samplesheet_bams)
            def first_row     = ss_file.exists() ? ss_file.readLines().find { it.trim() && !it.startsWith('SampleID') } : null
            def is_cram_sheet = first_row && first_row.trim().toLowerCase().split('\t').any { it.endsWith('.cram') }

            if (is_cram_sheet) {
                // Convert CRAM rows to forensically verified GRCh38 BAM+BAI pairs
                def ch_input_crams = Channel.fromPath(params.samplesheet_bams)
                    .splitCsv(header: true, sep: '\t')
                    .map { row ->
                        def crai_p = WorkflowUtils.resolveIndexPath("${row.BAM}", row.CRAI ?: null)
                        [ "${row.SampleID}".replaceAll(/\.md$/, ''), file("${row.BAM}"), file(crai_p) ]
                    }
                CONVERT_CRAM_TO_BAM_VERIFIED(ch_input_crams, ref_fa_common, ref_fai_common)
                ch_samplesheet_bams = CONVERT_CRAM_TO_BAM_VERIFIED.out.bam_and_index
                ch_unsliced_bams    = CONVERT_CRAM_TO_BAM_VERIFIED.out.bam_and_index
            } else {
                // Stage native BAM+BAI pairs directly and mirror them onto ch_unsliced_bams
                ch_samplesheet_bams = Channel.fromPath(params.samplesheet_bams)
                    .splitCsv(header: true, sep: '\t')
                    .map { row ->
                        def sample_id = "${row.SampleID}".replaceAll(/\.md$/, '')
                        def bam_file  = file("${row.BAM}")
                        def bai_path  = WorkflowUtils.resolveIndexPath("${row.BAM}", row.BAI ?: null)
                        [ sample_id, bam_file, file(bai_path) ]
                    }
                ch_unsliced_bams = ch_samplesheet_bams
            }
        } else if (params.get('samplesheet_crams', false)) {
            // Parse explicit CRAM samplesheet and resolve matching .crai indices
            def ch_input_crams = Channel.fromPath(params.samplesheet_crams)
                .splitCsv(header: true, sep: '\t')
                .map { row ->
                    def crai_p = WorkflowUtils.resolveIndexPath("${row.CRAM}", row.CRAI ?: null)
                    [ "${row.SampleID}".replaceAll(/\.md$/, ''), file("${row.CRAM}"), file(crai_p) ]
                }
            def target_bed_for_slicing = params.get('target_bed', params.get('probes', params.get('exome_targets', params.get('targets', false))))
            if (target_bed_for_slicing && params.get('enable_target_slicing', false)) {
                // Emit both target-padded BAMs (for exonic callers) and unsliced BAMs (for CNVkit antitargets)
                log.warn "Target-padded BAM slicing explicitly enabled via --enable_target_slicing. Note: Hybrid on/off-target callers (e.g. CNVkit) require unsliced alignments for accurate antitarget depth estimation."
                CONVERT_CRAM_TO_TARGET_PADDED_BAM(ch_input_crams, ref_fa_common, ref_fai_common, file(target_bed_for_slicing))
                ch_samplesheet_bams = CONVERT_CRAM_TO_TARGET_PADDED_BAM.out.bam_and_index
                CONVERT_CRAM_TO_BAM_VERIFIED(ch_input_crams, ref_fa_common, ref_fai_common)
                ch_unsliced_bams = CONVERT_CRAM_TO_BAM_VERIFIED.out.bam_and_index
            } else {
                // Default unsliced conversion feeds all downstream callers with full off-target coverage
                CONVERT_CRAM_TO_BAM_VERIFIED(ch_input_crams, ref_fa_common, ref_fai_common)
                ch_samplesheet_bams = CONVERT_CRAM_TO_BAM_VERIFIED.out.bam_and_index
                ch_unsliced_bams    = CONVERT_CRAM_TO_BAM_VERIFIED.out.bam_and_index
            }
        }

        // -------------------------------------------------------------------------
        // Stage 1b: Optional Cohort-Uniform Pangenome Surjection (HPRC GRCh38)
        // -------------------------------------------------------------------------
        if (params.get('enable_pangenome_realign', false) && (params.get('samplesheet_bams', false) || params.get('samplesheet_crams', false))) {
            // Realign every local sample through the fixed graph so reference controls and probands match
            log.info "[Stage 1 | Pangenome] Opt-in vg giraffe pangenome graph realignment ENABLED (release=${params.get('pangenome_release') ?: params.get('pangenome_gbz') ?: 'params-defined'})"
            RUN_PANGENOME_BAM_REALIGNMENT(ch_unsliced_bams, ref_fa_common, ref_fai_common)
            ch_samplesheet_bams = RUN_PANGENOME_BAM_REALIGNMENT.out.bams
            ch_unsliced_bams    = RUN_PANGENOME_BAM_REALIGNMENT.out.bams
        }

    emit:
        bams          = ch_samplesheet_bams
        unsliced_bams = ch_unsliced_bams
        ref_fasta     = ref_fa_common
        ref_fai       = ref_fai_common
}

/**
 * Standalone Stage 3: Mosdepth Consensus Target BED Generation (`--workflow mosdepth_consensus`).
 * Computes per-sample exonic capture depth via Mosdepth, derives an empirically callable
 * karyotypic consensus target BED across the cohort, and converts it to Picard interval_list
 * format for downstream callers (CLAMMS, GATK-gCNV, Picard HsMetrics).
 */
workflow PHASE1_MOSDEPTH_CONSENSUS {
    main:
        // Parse cohort BAM samplesheet using flexible column aliases (SampleID/sample_id, BAM/bam)
        def mos_bams = Channel.fromPath(params.samplesheet_bams)
            .splitCsv(header: true, sep: '\t')
            .map { row ->
                def sid     = (row.SampleID ?: row.sample_id ?: row.sample ?: row.ID).toString().replaceAll(/\.md$/, '')
                def bam_raw = (row.BAM ?: row.bam).toString()
                def bai_raw = WorkflowUtils.resolveIndexPath(bam_raw, (row.BAI ?: row.bai)?.toString())
                [ sid, file(bam_raw), file(bai_raw) ]
            }
        // Run per-sample Mosdepth depth profiling, aggregate consensus BED, and build Picard interval_list
        def mos_target = file(params.target_bed ?: params.probes)
        RUN_MOSDEPTH(mos_bams, file(params.ref ?: params.fasta), file(params.fai), mos_target)
        BUILD_CONSENSUS(RUN_MOSDEPTH.out.usable_beds.collect(), mos_target)
        CONVERT_BED_TO_INTERVAL_LIST(BUILD_CONSENSUS.out.karyotypic_bed, file(params.dict))

    emit:
        consensus_bed = BUILD_CONSENSUS.out.karyotypic_bed
        interval_list = CONVERT_BED_TO_INTERVAL_LIST.out.interval_list
}
