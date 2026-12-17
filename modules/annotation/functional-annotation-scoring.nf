#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// =====================================================================================
// MODULE: functional-annotation-scoring.nf
// Purpose:
//   1. Annotates structural and copy number variants using AnnotSV purely for gene,
//      transcript, and functional impact features.
//   2. Prioritizes variants using a 100% FREQUENCY-AGNOSTIC biological scoring model.
//      No population frequency databases (e.g. gnomAD-SV, 1000 Genomes, DGV, ClinGen AF)
//      are used or required, eliminating database ascertainment bias in diverse cohorts.
// =====================================================================================

params.outdir                     = './results'
params.annotsv_db                 = null
params.annotsv_dir                = "${projectDir}/annotsv_db"
params.genome_build               = 'GRCh38'
params.min_score                  = 0.0  // Set e.g. 40.0 to only keep Moderate & High priority calls
params.strvctvre_tabix            = null // Optional path to precomputed StrVCTVRE tabix file (.tsv.gz)
params.strvctvre_script           = null // Optional path to StrVCTVRE.py / CLI for dynamic exonic SV scoring
params.strvctvre_phylop_bw        = null // Optional path to hg38/hg19 phyloP100way bigWig for StrVCTVRE CLI
params.strvctvre_python           = null // Optional Python executable for StrVCTVRE CLI environment
params.dosage_scores_tsv          = null // Optional Collins et al. (Cell 2022) pHaplo/pTriplo TSV(.gz)
params.ddg2p_file                 = null // Optional EBI Gene2Phenotype DDG2P CSV/TSV(.gz)
params.functional_annotation_mode = 'all' // 'all' or 'full' (after aggregating split-row CDS evidence)

// =====================================================================================
// PROCESS 1: ANNOTATE_FUNCTIONAL_ANNOTSV
// Annotates input VCF calls in AnnotSV full mode to extract gene, constraint (pLI/LOEUF),
// ClinGen HI/TS, OMIM morbid, and coding-region location fields without population AF bias.
// =====================================================================================
process ANNOTATE_FUNCTIONAL_ANNOTSV {
    tag "${sample_id}"
    label 'annotsv'
    publishDir "${params.outdir}/functional_scoring/1_annotated", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(vcf_file)
    path db_dir

    output:
    tuple val(sample_id), path("${sample_id}.annotsv.tsv"), emit: annotated_tsv

    script:
    def genome_build = params.get('genome_build', params.get('build', 'GRCh38'))
    """
    #!/bin/bash
    set -euo pipefail

    # Count non-header variant records across plain or bgzipped VCF inputs
    if [[ "${vcf_file}" == *.gz ]]; then
        n_variants=\$(gzip -dc "${vcf_file}" | grep -vc '^#' || true)
    else
        n_variants=\$(grep -vc '^#' "${vcf_file}" || true)
    fi

    # Emit a valid header-only TSV when the input VCF contains zero variant calls
    if [ "\${n_variants}" -eq 0 ]; then
        printf "Annotation_mode\\tSV_chrom\\tSV_start\\tSV_end\\tSV_type\\tGene_name\\tpLI\\tLOEUF\\tClinGen_HI\\tClinGen_TS\\tOMIM_morbid\\tLocation\\n" > "${sample_id}.annotsv.tsv"
        exit 0
    fi

    # Resolve the AnnotSV Annotations_Human root across common staged and container layouts
    DB_RESOLVED="\$(readlink -f "${db_dir}")"
    ANNOT_DIR=""
    if [ -d "\${DB_RESOLVED}/share/AnnotSV/Annotations_Human" ]; then
        ANNOT_DIR="\${DB_RESOLVED}/share/AnnotSV"
    elif [ -d "\${DB_RESOLVED}/Annotations_Human" ]; then
        ANNOT_DIR="\${DB_RESOLVED}"
    elif [ "\$(basename "\${DB_RESOLVED}")" = "Annotations_Human" ]; then
        ANNOT_DIR="\$(dirname "\${DB_RESOLVED}")"
    elif [ -d "/usr/local/share/AnnotSV/Annotations_Human" ]; then
        ANNOT_DIR="/usr/local/share/AnnotSV"
    else
        echo "ERROR: Could not locate AnnotSV Annotations_Human under \${DB_RESOLVED} or /usr/local/share/AnnotSV." >&2
        exit 1
    fi

    # Run AnnotSV in full annotation mode without masking crashes
    AnnotSV \\
        -SVinputFile "${vcf_file}" \\
        -annotationsDir "\${ANNOT_DIR}" \\
        -genomeBuild "${genome_build}" \\
        -outputDir . \\
        -outputFile "${sample_id}.annotsv" \\
        -annotationMode full \\
        -overwrite 1

    # Fail fast if AnnotSV silently produced an empty or header-only output for non-empty VCF
    if [ ! -s "${sample_id}.annotsv.tsv" ] || [ "\$(wc -l < "${sample_id}.annotsv.tsv")" -lt 2 ]; then
        echo "ERROR: AnnotSV produced empty output for \${n_variants} variants in ${sample_id}." >&2
        exit 1
    fi
    """
}

// =====================================================================================
// PROCESS 2: ANNOTATE_STRVCTVRE
// Appends StrVCTVRE exonic structural-variant deleteriousness scores from a precomputed
// tabix track and/or dynamic StrVCTVRE CLI + phyloP100way bigWig evaluation.
// =====================================================================================
process ANNOTATE_STRVCTVRE {
    tag "${sample_id}"
    label 'strvctvre'
    publishDir "${params.outdir}/functional_scoring/2_strvctvre", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(annotated_tsv)
    path strvctvre_files
    path phylop_bw_file

    output:
    tuple val(sample_id), path("${sample_id}.strvctvre.tsv"), emit: strvctvre_tsv

    script:
    // Assemble optional CLI flags for precomputed tabix lookup vs dynamic StrVCTVRE invocation
    def genome_build = params.get('genome_build', params.get('build', 'GRCh38'))
    def tabix_param  = params.get('strvctvre_tabix', null)
    def tabix_name   = tabix_param ? file(tabix_param).name : null
    def tabix_arg    = tabix_name ? "--strvctvre-tabix \"${tabix_name}\"" : ""
    def script_param = params.get('strvctvre_script', null)
    def script_arg   = script_param ? "--strvctvre-script \"${script_param}\"" : ""
    def phylop_arg   = phylop_bw_file ? "--phylop-bw \"${phylop_bw_file}\"" : ""
    def py_param     = params.get('strvctvre_python', null)
    def py_arg       = py_param ? "--strvctvre-python \"${py_param}\"" : ""
    """
    # Annotate exonic CNVs with StrVCTVRE deleteriousness scores
    python3 "${projectDir}/bin/annotate_strvctvre.py" \\
        --input "${annotated_tsv}" \\
        --output "${sample_id}.strvctvre.tsv" \\
        --genome-build "${genome_build}" \\
        ${tabix_arg} \\
        ${script_arg} \\
        ${phylop_arg} \\
        ${py_arg}
    """
}

// =====================================================================================
// PROCESS 3: SCORE_FREQUENCY_AGNOSTIC
// Computes a 100% frequency-agnostic biological prioritisation score integrating gene
// constraint, Collins pHaplo/pTriplo dosage sensitivity, DDG2P disease genes, and StrVCTVRE.
// =====================================================================================
process SCORE_FREQUENCY_AGNOSTIC {
    tag "${sample_id}"
    label 'pysam'
    publishDir "${params.outdir}/functional_scoring/3_prioritized", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(annotated_tsv)
    path dosage_scores_file
    path ddg2p_file

    output:
    tuple val(sample_id), path("${sample_id}.prioritized.tsv"), emit: scored_tsv

    script:
    // Resolve score filter threshold, annotation mode, and optional dosage/DDG2P inputs
    def min_sc     = params.get('min_score', 0.0)
    def annot_mode = params.get('functional_annotation_mode', 'all')
    def dosage_arg = dosage_scores_file ? "--dosage-scores \"${dosage_scores_file}\"" : ""
    def ddg2p_arg  = ddg2p_file ? "--ddg2p \"${ddg2p_file}\"" : ""
    """
    # Score annotated variants strictly from biological constraint without external AF databases
    python3 "${projectDir}/bin/score_frequency_agnostic.py" \\
        --input "${annotated_tsv}" \\
        --output "${sample_id}.prioritized.tsv" \\
        --min-score ${min_sc} \\
        --annotation-mode "${annot_mode}" \\
        ${dosage_arg} \\
        ${ddg2p_arg}
    """
}

// =====================================================================================
// WORKFLOW DEFINITIONS
// =====================================================================================

/**
 * Subworkflow for scoring existing AnnotSV TSV tables with StrVCTVRE and the
 * frequency-agnostic biological constraint model (Collins pHaplo/pTriplo + DDG2P).
 */
workflow SCORE_ANNOTSV_FUNCTIONAL {
    take:
        annotated_tsv_ch // tuple(run_or_sample_id, annotated_tsv)

    main:
        // Stage optional StrVCTVRE tabix file alongside its .tbi/.csi index and optional resource tracks
        def strv_stage = []
        if (params.get('strvctvre_tabix', null)) {
            strv_stage << file(params.strvctvre_tabix, checkIfExists: true)
            def tbi = file("${params.strvctvre_tabix}.tbi")
            if (tbi.exists()) strv_stage << tbi
            def csi = file("${params.strvctvre_tabix}.csi")
            if (csi.exists()) strv_stage << csi
        }
        def strv_ch   = Channel.value(strv_stage ?: [])
        def phylop_ch = Channel.value(params.get('strvctvre_phylop_bw', null) ? file(params.strvctvre_phylop_bw, checkIfExists: true) : [])
        def dosage_ch = Channel.value(params.get('dosage_scores_tsv', null) ? file(params.dosage_scores_tsv, checkIfExists: true) : [])
        def ddg2p_ch  = Channel.value(params.get('ddg2p_file', null) ? file(params.ddg2p_file, checkIfExists: true) : [])

        // Step 1: Annotate with StrVCTVRE deleteriousness scores (tabix and/or dynamic CLI)
        ANNOTATE_STRVCTVRE(annotated_tsv_ch, strv_ch, phylop_ch)

        // Step 2: Score using frequency-agnostic biological constraints, Collins pHaplo/pTriplo, DDG2P & StrVCTVRE
        SCORE_FREQUENCY_AGNOSTIC(ANNOTATE_STRVCTVRE.out.strvctvre_tsv, dosage_ch, ddg2p_ch)

    emit:
        strvctvre_tsv   = ANNOTATE_STRVCTVRE.out.strvctvre_tsv
        prioritized_tsv = SCORE_FREQUENCY_AGNOSTIC.out.scored_tsv
}

/**
 * End-to-end frequency-agnostic functional annotation and prioritisation subworkflow.
 * Runs AnnotSV full-mode gene/constraint annotation on raw or filtered CNV VCFs, then
 * delegates to SCORE_ANNOTSV_FUNCTIONAL for StrVCTVRE and biological dosage scoring.
 */
workflow FUNCTIONAL_ANNOTATION_SCORING {
    take:
        vcf_ch  // tuple(sample_id, vcf_file)

    main:
        // Resolve local AnnotSV database directory prior to full-mode annotation
        def db_path = params.get('annotsv_db', null) ?: params.get('annotsv_dir', "${projectDir}/annotsv_db")
        def db_ch = Channel.value(file(db_path, checkIfExists: true))

        // Step 1: Annotate with AnnotSV (genes, pLI, LOEUF, CDS, OMIM)
        ANNOTATE_FUNCTIONAL_ANNOTSV(vcf_ch, db_ch)

        // Steps 2-3: StrVCTVRE + frequency-agnostic biological constraint scoring
        SCORE_ANNOTSV_FUNCTIONAL(ANNOTATE_FUNCTIONAL_ANNOTSV.out.annotated_tsv)

    emit:
        annotated_tsv   = ANNOTATE_FUNCTIONAL_ANNOTSV.out.annotated_tsv
        strvctvre_tsv   = SCORE_ANNOTSV_FUNCTIONAL.out.strvctvre_tsv
        prioritized_tsv = SCORE_ANNOTSV_FUNCTIONAL.out.prioritized_tsv
}
