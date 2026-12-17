#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// =====================================================================================
// COHORT FEATURE DATABASE MODULE
// Aggregates cohort-level consensus VCFs and sample-level extracted feature tables
// into relational and columnar databases (SQLite, Parquet, compressed TSVs)
// for machine learning model training and variant prioritization.
// =====================================================================================

/**
 * Compiles the cohort consensus VCF, per-sample extracted feature tables, reference FASTA,
 * exome target BED, and optional pangenome reference-gap BED into a relational SQLite database,
 * compressed variant/carrier TSV tables, and an optional Parquet export.
 * Emits: `sqlite_db`, `variants_tsv`, `carriers_tsv`, and optional `parquet_db`.
 */
process BUILD_COHORT_FEATURE_DATABASE_PROC {
    label 'feature_extraction'
    tag "${run_name}"
    publishDir "${params.outdir}/consensus_cohort/database", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    // Cohort VCF tuple, per-sample feature TSVs, reference FASTA, capture BED, and optional ref-gap BED
    tuple val(run_name), path(cohort_vcf)
    path sample_features
    path ref_fasta
    path target_bed
    path pangenome_refgaps_bed

    output:
    path "cohort_cnv_features.db", emit: sqlite_db
    path "cohort_cnv_features.variants.tsv.gz", emit: variants_tsv
    path "cohort_cnv_features.carriers.tsv.gz", emit: carriers_tsv
    path "cohort_cnv_features.parquet", emit: parquet_db, optional: true

    script:
    // Guard optional inputs against empty lists and sentinel placeholder names before building CLI args
    def has_fasta   = ref_fasta && !(ref_fasta instanceof Collection && ref_fasta.isEmpty()) && ref_fasta.name != 'NO_FASTA' && ref_fasta.name != 'NO_FILE'
    def has_bed     = target_bed && !(target_bed instanceof Collection && target_bed.isEmpty()) && target_bed.name != 'NO_BED' && target_bed.name != 'NO_FILE'
    def has_feats   = sample_features && !(sample_features instanceof Collection && sample_features.isEmpty())
    def has_refgaps = pangenome_refgaps_bed && !(pangenome_refgaps_bed instanceof Collection && pangenome_refgaps_bed.isEmpty()) && pangenome_refgaps_bed.name != 'NO_BED' && pangenome_refgaps_bed.name != 'NO_FILE'
    def fasta_arg   = has_fasta ? "--fasta '${ref_fasta}'" : ""
    def bed_arg     = has_bed ? "--target-bed '${target_bed}'" : ""
    def feat_arg    = has_feats ? "--sample-features-dir ." : ""
    def refgaps_arg = has_refgaps ? "--pangenome-refgaps-bed '${pangenome_refgaps_bed}'" : ""
    """
    set -euo pipefail
    # Build the unified SQLite database, gzipped TSV tables, and optional Parquet matrix
    python3 "${projectDir}/bin/build_cohort_feature_database.py" \\
        --cohort-vcf "${cohort_vcf}" \\
        ${feat_arg} \\
        ${fasta_arg} \\
        ${bed_arg} \\
        ${refgaps_arg} \\
        --output-prefix "cohort_cnv_features"
    """
}

/**
 * Subworkflow wrapper preserving the 4-argument call signature while staging any configured
 * `params.pangenome_refgaps_bed` file as a container-accessible Nextflow path input.
 */
workflow BUILD_COHORT_FEATURE_DATABASE {
    take:
        cohort_vcf_ch
        sample_features_ch
        ref_fasta_ch
        target_bed_ch

    main:
        // Stage optional pangenome reference-gap BED if configured and present on disk
        def refgaps_p = params.get('pangenome_refgaps_bed', null)
        def refgaps_f = (refgaps_p && refgaps_p.toString().trim() && file(refgaps_p).exists()) ? file(refgaps_p) : []
        // Run database compilation and forward all generated relational/columnar artefacts
        BUILD_COHORT_FEATURE_DATABASE_PROC(
            cohort_vcf_ch,
            sample_features_ch,
            ref_fasta_ch,
            target_bed_ch,
            Channel.value(refgaps_f)
        )

    emit:
        sqlite_db    = BUILD_COHORT_FEATURE_DATABASE_PROC.out.sqlite_db
        variants_tsv = BUILD_COHORT_FEATURE_DATABASE_PROC.out.variants_tsv
        carriers_tsv = BUILD_COHORT_FEATURE_DATABASE_PROC.out.carriers_tsv
        parquet_db   = BUILD_COHORT_FEATURE_DATABASE_PROC.out.parquet_db
}
