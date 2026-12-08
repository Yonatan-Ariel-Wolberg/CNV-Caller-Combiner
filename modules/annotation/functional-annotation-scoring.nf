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

params.outdir          = './results'
params.annotsv_db      = null
params.annotsv_dir     = "${projectDir}/annotsv_db"
params.genome_build    = 'GRCh38'
params.min_score       = 0.0  // Set e.g. 40.0 to only keep Moderate & High priority calls
params.strvctvre_tabix = null // Optional path to precomputed StrVCTVRE tabix file

// =====================================================================================
// PROCESS 1: ANNOTATE_FUNCTIONAL_ANNOTSV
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

    if [[ "${vcf_file}" == *.gz ]]; then
        n_variants=\$(gzip -dc "${vcf_file}" | grep -vc '^#' || true)
    else
        n_variants=\$(grep -vc '^#' "${vcf_file}" || true)
    fi

    if [ "\${n_variants}" -eq 0 ]; then
        printf "Annotation_mode\\tSV_chrom\\tSV_start\\tSV_end\\tSV_type\\tGene_name\\tpLI\\tLOEUF\\tClinGen_HI\\tClinGen_TS\\tOMIM_morbid\\tLocation\\n" > "${sample_id}.annotsv.tsv"
        exit 0
    fi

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

    if [ ! -s "${sample_id}.annotsv.tsv" ] || [ "\$(wc -l < "${sample_id}.annotsv.tsv")" -lt 2 ]; then
        echo "ERROR: AnnotSV produced empty output for \${n_variants} variants in ${sample_id}." >&2
        exit 1
    fi
    """
}

// =====================================================================================
// PROCESS 2: ANNOTATE_STRVCTVRE
// =====================================================================================
process ANNOTATE_STRVCTVRE {
    tag "${sample_id}"
    label 'pysam'
    publishDir "${params.outdir}/functional_scoring/2_strvctvre", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(annotated_tsv)
    path strvctvre_files

    output:
    tuple val(sample_id), path("${sample_id}.strvctvre.tsv"), emit: strvctvre_tsv

    script:
    def tabix_name = params.strvctvre_tabix ? file(params.strvctvre_tabix).name : null
    def strvctvre_arg = tabix_name ? "--strvctvre-tabix \"${tabix_name}\"" : ""
    """
    python3 "${projectDir}/bin/annotate_strvctvre.py" \\
        --input "${annotated_tsv}" \\
        --output "${sample_id}.strvctvre.tsv" \\
        --genome-build "${params.genome_build}" \\
        ${strvctvre_arg}
    """
}

// =====================================================================================
// PROCESS 3: SCORE_FREQUENCY_AGNOSTIC
// =====================================================================================
process SCORE_FREQUENCY_AGNOSTIC {
    tag "${sample_id}"
    label 'pysam'
    publishDir "${params.outdir}/functional_scoring/3_prioritized", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(annotated_tsv)

    output:
    tuple val(sample_id), path("${sample_id}.prioritized.tsv"), emit: scored_tsv

    script:
    """
    python3 "${projectDir}/bin/score_frequency_agnostic.py" \\
        --input "${annotated_tsv}" \\
        --output "${sample_id}.prioritized.tsv" \\
        --min-score ${params.min_score}
    """
}

// =====================================================================================
// WORKFLOW DEFINITION
// =====================================================================================
workflow FUNCTIONAL_ANNOTATION_SCORING {
    take:
        vcf_ch  // tuple(sample_id, vcf_file)

    main:
        def db_path = params.get('annotsv_db', null) ?: params.get('annotsv_dir', "${projectDir}/annotsv_db")
        def db_ch = Channel.value(file(db_path, checkIfExists: true))

        def strv_stage = []
        if (params.strvctvre_tabix) {
            strv_stage << file(params.strvctvre_tabix, checkIfExists: true)
            def tbi = file("${params.strvctvre_tabix}.tbi")
            if (tbi.exists()) strv_stage << tbi
            def csi = file("${params.strvctvre_tabix}.csi")
            if (csi.exists()) strv_stage << csi
        }
        def strv_ch = Channel.value(strv_stage ?: [])

        // Step 1: Annotate with AnnotSV (genes, pLI, LOEUF, CDS, OMIM)
        ANNOTATE_FUNCTIONAL_ANNOTSV(vcf_ch, db_ch)

        // Step 2: Annotate with StrVCTVRE deleteriousness scores
        ANNOTATE_STRVCTVRE(ANNOTATE_FUNCTIONAL_ANNOTSV.out.annotated_tsv, strv_ch)

        // Step 3: Score using frequency-agnostic biological constraints & StrVCTVRE
        SCORE_FREQUENCY_AGNOSTIC(ANNOTATE_STRVCTVRE.out.strvctvre_tsv)

    emit:
        annotated_tsv   = ANNOTATE_FUNCTIONAL_ANNOTSV.out.annotated_tsv
        strvctvre_tsv   = ANNOTATE_STRVCTVRE.out.strvctvre_tsv
        prioritized_tsv = SCORE_FREQUENCY_AGNOSTIC.out.scored_tsv
}
