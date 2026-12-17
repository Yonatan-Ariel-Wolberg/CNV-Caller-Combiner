#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: modules-feature-extraction.nf (Multidimensional Genomic Feature Extraction Engine)
 * =================================================================================================
 *
 * SCIENTIFIC FOUNDATION & MULTIDIMENSIONAL FEATURE DESIGN:
 * -------------------------------------------------------------------------------------------------
 * Structural variant consensus merging provides spatial clustering, but simple majority voting
 * treats all callers and all genomic regions identically. To enable supervised machine learning
 * classification, candidate variants must be characterized across orthogonal biophysical, coverage,
 * and concordance dimensions.
 *
 * This module extracts 27 multidimensional features informed by CN-Learn (Pounraja et al., 2019)
 * and pd3/cnv-paper-2020 (Danecek et al., 2020):
 *   1. Structural & Genomic Properties:
 *      - chrom_encoded: Factorized chromosome category.
 *      - cnv_size: Variant span in base-pairs.
 *      - gc_content: Exact GC fraction of the target intervals from reference FASTA.
 *      - mappability: Mean GEM mappability score across the variant coordinates.
 *   2. Probe-Level Coverage & Log2 Ratios (L2R):
 *      - n_probes: Count of capture intervals intersecting the variant.
 *      - n_probes_flank: Count of flanking probes within 50 kb.
 *      - rd_ratio: Observed read depth relative to sample diploid baseline.
 *      - l2r_mean: Mean log2 copy ratio across supporting probes.
 *      - l2r_dev: Deviation of log2 ratio from expected copy state.
 *      - l2r_flank_diff: Contrast between intra-variant log2 ratio and flanking diploid baselines.
 *   3. Caller Support & Quality Evidence:
 *      - num_callers: Total count of concordant algorithms supporting the event.
 *      - is_{caller}: One-hot binary indicators for CANOES, CLAMMS, XHMM, CNVkit, GATK, DRAGEN, ExomeDepth.
 *      - qual_norm_{caller}: Unified Phred quality scores from each contributing caller.
 *
 * GRACEFUL DEGRADATION:
 * -------------------------------------------------------------------------------------------------
 * The engine operates non-parametrically: if a caller or auxiliary track (e.g. mappability or BAM)
 * is omitted, corresponding features evaluate to NaN, which downstream CatBoost decision trees
 * handle natively via `nan_mode='Min'` without artificial imputation bias.
 * =================================================================================================
 */

// =====================================================================================
// GLOBAL FILE INSTANTIATION & PARAMETERS
// =====================================================================================
outdir = file(params.outdir, type: 'dir')

// =====================================================================================
// PROCESS: COMPUTE_TARGET_COVERAGE
// =====================================================================================
// Decoupled caller-independent target coverage and log2 ratio extraction using CNVkit coverage.
// Runs whenever BAMs and a target BED are available, regardless of whether CNVkit itself
// was selected as a CNV caller.
process COMPUTE_TARGET_COVERAGE {
    tag "$sample_id"
    label 'cnvkit'
    publishDir "${outdir}/out_COVERAGE/${sample_id}", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(bam), path(bai)
    path target_bed

    output:
    tuple val(sample_id), path("${sample_id}.targetcoverage.cnn"), emit: coverage_cnn

    script:
    """
    # Dereference symlinked .bai locally so touch refreshes mtime without mutating upstream indices
    if [ -L "${bai}" ]; then
        real_bai=\$(readlink -f "${bai}")
        rm -f "${bai}"
        cp "\$real_bai" "${bai}"
    fi
    [ -e "${bai}" ] && touch "${bai}"

    # Extract per-target coverage and log2 depth profile independently of caller selection
    cnvkit.py coverage ${bam} ${target_bed} -o ${sample_id}.targetcoverage.cnn -p ${task.cpus}
    """
}

// =====================================================================================
// PROCESS: EXTRACT_FEATURES
// =====================================================================================
// Runs bin/feature_extraction.py on a SURVIVOR- or Truvari-merged VCF and the
// per-caller normalised VCFs produced by normalise_cnv_caller_quality_scores.py.
//
// All per-caller VCF inputs and auxiliary annotation files are OPTIONAL.
// Features that require absent files will be NaN in the output TSV rather
// than causing the process to fail.
//
// Input tuple layout (all optional fields default to [] / '' when absent):
//   val  sample_id
//   path merged_vcf        -- SURVIVOR or Truvari merged VCF
//   path collapsed_vcf     -- Truvari collapsed VCF (truvari collapse -c output)
//                             Pass [] when not available (SURVIVOR mode or absent).
//                             Used with MatchId to trace which callers contributed
//                             to each representative merged call in Truvari mode.
//   val  tool_vcfs_str     -- comma-separated caller=vcf_path pairs
//                             (empty string '' if no per-caller VCFs available)
//   val  merger_mode       -- 'survivor' | 'truvari'
//   path bam_file          -- BAM/CRAM for RD-ratio and L2R stats  (or [])
//   path reference_fasta   -- indexed FASTA for GC content          (or [])
//   path bed_file          -- capture target BED for probe counts   (or [])
//   path mappability_file  -- 4-column mappability BED              (or [])
//   path coverage_file     -- Precomputed target coverage (.cnn/.cnr/bed) (or [])

process EXTRACT_FEATURES {
    tag "${sample_id}"
    label 'feature_extraction'
    publishDir "${outdir}/out_FEATURES/${sample_id}", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id),
          path(merged_vcf),
          path(collapsed_vcf),
          val(tool_vcfs_str),
          path(tool_vcfs),
          val(merger_mode),
          path(bam_file),
          path(bam_index),
          path(reference_fasta),
          path(reference_fai),
          path(bed_file, stageAs: 'target_bed/*'),
          path(mappability_file),
          path(coverage_file),
          path(consensus_bed, stageAs: 'consensus_bed/*'),
          path(pangenome_refgaps_bed, stageAs: 'refgaps_bed/*')

    output:
    tuple val(sample_id), path("${sample_id}_features.tsv"), emit: features_tsv

    script:
    // Construct optional CLI flags while ignoring Nextflow placeholder/sentinel filenames
    def bam_arg       = (bam_file && bam_file.name != 'NO_FILE' && bam_file.name != 'EMPTY_BAM') ? "--bam_file '${bam_file}'" : ''
    def fasta_arg     = (reference_fasta && reference_fasta.name != 'NO_FILE' && reference_fasta.name != 'EMPTY_FASTA') ? "--reference_fasta '${reference_fasta}'" : ''
    def bed_arg       = (bed_file && bed_file.name != 'NO_FILE' && bed_file.name != 'EMPTY_BED') ? "--bed_file '${bed_file}'" : ''
    def map_arg       = (mappability_file && mappability_file.name != 'NO_FILE' && mappability_file.name != 'EMPTY_MAP') ? "--mappability_file '${mappability_file}'" : ''
    def cov_arg       = (coverage_file && coverage_file.name != 'NO_FILE' && coverage_file.name != 'EMPTY_COV') ? "--coverage_file '${coverage_file}'" : ''
    def consensus_arg = (consensus_bed && consensus_bed.name != 'NO_FILE' && consensus_bed.name != 'NO_BED') ? "--consensus_bed '${consensus_bed}'" : ''
    def refgaps_arg   = (pangenome_refgaps_bed && pangenome_refgaps_bed.name != 'NO_FILE' && pangenome_refgaps_bed.name != 'NO_BED') ? "--pangenome_refgaps_bed '${pangenome_refgaps_bed}'" : ''
    def tool_vcfs_arg = tool_vcfs_str ? "--tool_vcfs '${tool_vcfs_str}'" : ''
    def collapsed_arg = (collapsed_vcf && collapsed_vcf.name != 'NO_FILE' && collapsed_vcf.name != 'EMPTY_COLLAPSED') ? "--collapsed_vcf '${collapsed_vcf}'" : ''
    """
    # Compute biophysical, read-depth, concordance, and pangenome MAPQ features per variant
    python ${projectDir}/bin/feature_extraction.py \\
        --merged_vcf    '${merged_vcf}'            \\
        --output        '${sample_id}_features.tsv' \\
        --merger_mode   '${merger_mode}'           \\
        --sample_id     '${sample_id}'             \\
        ${collapsed_arg} \\
        ${tool_vcfs_arg} \\
        ${bam_arg}       \\
        ${fasta_arg}     \\
        ${bed_arg}       \\
        ${map_arg}       \\
        ${cov_arg}       \\
        ${consensus_arg} \\
        ${refgaps_arg}
    """
}

// =====================================================================================
// SUB-WORKFLOW
// =====================================================================================

// Infer canonical lowercase caller token from a staged per-caller VCF filename
def _infer_caller_token_fe(String fname) {
    def u = fname.toUpperCase()
    if (u.contains('CANOES'))     return 'canoes'
    if (u.contains('CLAMMS'))     return 'clamms'
    if (u.contains('XHMM'))       return 'xhmm'
    if (u.contains('EXOMEDEPTH')) return 'exomedepth'
    if (u.contains('CNVKIT'))     return 'cnvkit'
    if (u.contains('GCNV') || u.contains('GATK')) return 'gatk_gcnv'
    if (u.contains('DRAGEN'))     return 'dragen'
    return null
}

/**
 * Stage 10 feature-extraction subworkflow.
 * Unpacks 10-element per-sample input tuples, stages all per-caller normalised VCFs
 * alongside their tabix/CSI, BAM/CRAM, and FASTA .fai indices into isolated task workdirs,
 * and dispatches EXTRACT_FEATURES to produce per-sample feature TSV tables.
 */
workflow FEATURE_EXTRACTION {
    take:
        // Channel of tuples:
        // [ sample_id, merged_vcf, collapsed_vcf, tool_vcfs_str_or_list, merger_mode,
        //   bam_file, reference_fasta, bed_file, mappability_file (, coverage_file) ]
        feature_inputs

    main:
        // Resolve optional cohort-wide Mosdepth consensus BED and pangenome ref-gap masks
        def consensus_bed_f = (params.get('consensus_bed', false) && file(params.consensus_bed).exists()) ? file(params.consensus_bed) : []
        def pg_refgaps_f    = (params.get('pangenome_refgaps_bed', false) && file(params.pangenome_refgaps_bed).exists()) ? file(params.pangenome_refgaps_bed) : []
        ch_inputs = feature_inputs.map { item ->
            // Unpack required and optional per-sample input tuple fields
            def sample_id        = item[0]
            def merged_vcf       = item[1]
            def collapsed_vcf    = item[2] ?: []
            def raw_tools        = item[3]
            def merger_mode      = item[4]
            def bam_file         = item[5] ?: []
            def reference_fasta  = item[6] ?: []
            def bed_file         = item[7] ?: []
            def mappability_file = item[8] ?: []
            def coverage_file    = (item.size() > 9 && item[9] != null) ? item[9] : []

            // Stage per-caller VCFs (and optional .tbi/.csi indices) into task workdir (AUD-080)
            def staged_tool_files = []
            def staged_pairs = []
            if (raw_tools instanceof CharSequence && raw_tools.toString().trim()) {
                raw_tools.toString().split(',').each { pair ->
                    def kv = pair.split('=', 2)
                    if (kv.size() == 2) {
                        def cname = kv[0].trim()
                        def vpath = kv[1].trim()
                        if (vpath) {
                            def vf = file(vpath)
                            if (vf.exists()) {
                                staged_tool_files << vf
                                staged_pairs << "${cname}=${vf.name}"
                                def tbi = file("${vpath}.tbi")
                                if (tbi.exists()) staged_tool_files << tbi
                                def csi = file("${vpath}.csi")
                                if (csi.exists()) staged_tool_files << csi
                            }
                        }
                    }
                }
            } else if (raw_tools instanceof Collection) {
                raw_tools.each { entry ->
                    if (entry != null) {
                        def vf = (entry instanceof java.nio.file.Path) ? entry : file(entry.toString())
                        if (vf.exists() && !vf.name.endsWith('.tbi') && !vf.name.endsWith('.csi')) {
                            def cname = _infer_caller_token_fe(vf.name)
                            if (cname) {
                                staged_tool_files << vf
                                staged_pairs << "${cname}=${vf.name}"
                                def tbi = file("${vf}.tbi")
                                if (tbi.exists()) staged_tool_files << tbi
                                def csi = file("${vf}.csi")
                                if (csi.exists()) staged_tool_files << csi
                            }
                        }
                    }
                }
            }

            // Stage BAM/CRAM index sibling if present
            def bam_idx = []
            if (bam_file && !(bam_file instanceof Collection) && bam_file.name != 'NO_FILE' && bam_file.name != 'EMPTY_BAM') {
                def bstr = bam_file.toString()
                for (cand in ["${bstr}.bai", "${bstr}.crai", bstr.replaceAll(/\.bam$/, '.bai'), bstr.replaceAll(/\.cram$/, '.crai')]) {
                    def idx_f = file(cand)
                    if (idx_f.exists()) {
                        bam_idx = idx_f
                        break
                    }
                }
            }

            // Stage FASTA .fai sibling if present
            def fasta_fai = []
            if (reference_fasta && !(reference_fasta instanceof Collection) && reference_fasta.name != 'NO_FILE' && reference_fasta.name != 'EMPTY_FASTA') {
                def fai_f = file("${reference_fasta}.fai")
                if (fai_f.exists()) fasta_fai = fai_f
            }

            [
                sample_id,
                merged_vcf,
                collapsed_vcf,
                staged_pairs.join(','),
                staged_tool_files,
                merger_mode,
                bam_file,
                bam_idx,
                reference_fasta,
                fasta_fai,
                bed_file,
                mappability_file,
                coverage_file,
                consensus_bed_f,
                pg_refgaps_f
            ]
        }
        EXTRACT_FEATURES(ch_inputs)

    emit:
        features_tsv = EXTRACT_FEATURES.out.features_tsv
}
