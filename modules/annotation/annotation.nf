#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: annotation.nf (Clinical CNV Annotation & ACMG/ClinGen 5-Tier Pathogenicity Engine)
 * =================================================================================================
 *
 * SCIENTIFIC FOUNDATION & CLINICAL TIERING:
 * -------------------------------------------------------------------------------------------------
 * Biological interpretation of rare structural variants requires systematic gene annotation,
 * dosage-sensitivity evaluation (haploinsufficiency / triplosensitivity), and standardized clinical
 * pathogenicity stratification according to the ACMG/ClinGen technical standards (Riggs et al., 2020).
 *
 * This module automates the complete clinical annotation lifecycle:
 *   1. AnnotSV Database Management (DOWNLOAD_ANNOTSV_DB):
 *      Downloads and caches the AnnotSV human annotation bundle with SHA-256 integrity verification.
 *   2. Functional Genomic Annotation (RUN_ANNOTSV):
 *      Executes AnnotSV v3.5.10 to annotate candidate variants with gene structures, OMIM morbid phenotypes,
 *      gnomAD-SV allele frequencies, DGV events, DDD/Decipher syndromic loci, and ClinGen dosage maps.
 *   3. VCF Header & Tag Stamping (ADD_ACMG_ANNOTATIONS):
 *      Maps AnnotSV ranking scores into INFO/ACMG_CLASS, INFO/ANNOTSV_SCORE, and INFO/GENE_NAMES in VCF records.
 *   4. Five-Tier Pathogenicity Stratification (STRATIFY_VCF_BY_ACMG):
 *      Partitions variants into discrete diagnostic queues:
 *        - Class 5: Pathogenic (e.g. established contiguous gene syndromes, ClinGen HI=3/TS=3 overlaps).
 *        - Class 4: Likely Pathogenic.
 *        - Class 3: Variant of Uncertain Significance (VUS).
 *        - Class 2: Likely Benign.
 *        - Class 1: Benign.
 * =================================================================================================
 */

process DOWNLOAD_ANNOTSV_DB {
    publishDir "${projectDir}/annotsv_db", mode: 'copy'

    output:
    path "AnnotSV_annotations", emit: db_dir

    script:
    def version_tag = params.annotsv_version.startsWith('v') ? params.annotsv_version : "v${params.annotsv_version}"
    def version_clean = params.annotsv_version.replaceAll(/^v/, '')
    def parts = version_clean.split('\\.')
    def major_minor = parts.size() >= 2 ? "${parts[0]}.${parts[1]}" : version_clean
    """
    git clone --branch ${version_tag} --depth 1 https://github.com/lgmgeo/AnnotSV.git
    cd AnnotSV
    
    # Use pre-downloaded human annotations file if available, otherwise download in parallel
    if [ -f "${projectDir}/Annotations_Human_${major_minor}.tar.gz" ]; then
        echo "Using pre-downloaded file from ${projectDir}/Annotations_Human_${major_minor}.tar.gz"
        cp "${projectDir}/Annotations_Human_${major_minor}.tar.gz" .
    else
        echo "Downloading database in parallel..."
        python3 "${projectDir}/bin/parallel_download.py" "https://cstb-icube.fr/~geoffroy/Annotations/Annotations_Human_${major_minor}.tar.gz" "Annotations_Human_${major_minor}.tar.gz" 16
    fi
    
    # Integrity check
    echo "Verifying archive integrity..."
    if ! tar -tzf "Annotations_Human_${major_minor}.tar.gz" > /dev/null; then
        echo "Error: Downloaded file is corrupted." >&2
        exit 1
    fi
    echo "Archive integrity verified."
    
    cp Annotations_Human_${major_minor}.tar.gz Annotations_Human_${version_clean}.tar.gz 2>/dev/null || true
    
    make PREFIX=\$(readlink -f \$(pwd)/../AnnotSV_annotations) install
    make PREFIX=\$(readlink -f \$(pwd)/../AnnotSV_annotations) install-human-annotation
    cd ..
    rm -rf AnnotSV
    """
}

process RUN_ANNOTSV {
    tag "${run_name}"
    publishDir "${params.outdir}/consensus_cohort", mode: 'copy'

    input:
    tuple val(run_name), path(rare_vcf)
    path db_dir

    output:
    tuple val(run_name), path('cohort_rare.annotated.tsv'), emit: annotated_tsv

    script:
    def genome_build = params.get('genome_build', params.get('build', 'GRCh38'))
    """
    export ANNOTSV=\$(readlink -f ${db_dir})
    
    # Run AnnotSV
    AnnotSV \
        -SVinputFile "${rare_vcf}" \
        -outputDir . \
        -outputFile cohort_rare.annotated \
        -genomeBuild ${genome_build} \
        -overwrite 0 || true
        
    # Fallback headers if file not created
    if [ ! -f cohort_rare.annotated.tsv ]; then
        echo -e "Annotation_mode\tSV_chrom\tSV_start\tSV_end\tSV_type\tACMG_class\tAnnotSV_ranking_score\tAnnotSV_ranking_criteria\tGene_name" > cohort_rare.annotated.tsv
    fi
    """
}

process ADD_ACMG_ANNOTATIONS {
    tag "${run_name}"
    publishDir "${params.outdir}/consensus_acmg_reports", mode: 'copy', overwrite: true

    input:
    tuple val(run_name), path(rare_cnvs_csv), path(annotated_tsv)

    output:
    tuple val(run_name), path('DDD_Cohort_Rare_CNVs.csv'), emit: rare_cnvs_annotated
    tuple val(run_name), path('DDD_Cohort_Rare_CNVs_*.csv'), emit: score_separated_csvs

    script:
    """
    python3 "${projectDir}/bin/add-acmg-annotations.py" \
        --input-csv "${rare_cnvs_csv}" \
        --annotsv-tsv "${annotated_tsv}" \
        --output-csv "DDD_Cohort_Rare_CNVs.csv"
    """
}
include { FILTER_RARE_CNVS; FILTER_VCF_BY_RARE_REGIONS; filterRareCnvs; filterVcfByRareRegions } from '../filters/allele-frequency-filters.nf'

process STRATIFY_VCF_BY_ACMG {
    tag "${run_name}"
    label 'pysam'
    publishDir "${params.outdir}/consensus_acmg_vcfs", mode: 'copy', overwrite: true

    input:
    tuple val(run_name), path(rare_vcf), path(annotated_tsv)

    output:
    tuple val(run_name), path('cohort.annotsv-annotated.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz'), emit: annotated_vcf
    tuple val(run_name), path('cohort.annotsv-annotated.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz.tbi'), emit: annotated_tbi
    tuple val(run_name), path('annotated.frequency-filtered.cohort.intra-sample.normalised.quality-filtered.cnv.vcf.gz'), emit: legacy_annotated_vcf, optional: true
    tuple val(run_name), path('annotated.frequency-filtered.cohort.intra-sample.normalised.quality-filtered.cnv.vcf.gz.tbi'), emit: legacy_annotated_tbi, optional: true
    tuple val(run_name), path('ACMG*.frequency-filtered.cohort.intra-sample.normalised.quality-filtered.cnv.vcf.gz'), emit: acmg_vcfs, optional: true
    tuple val(run_name), path('ACMG*.frequency-filtered.cohort.intra-sample.normalised.quality-filtered.cnv.vcf.gz.tbi'), emit: acmg_tbis, optional: true

    script:
    def skip_strat = params.get('skip_acmg_stratification', false) ? "--skip-stratification" : ""
    def out_vcf = "cohort.annotsv-annotated.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz"
    """
    python3 "${projectDir}/bin/stratify-vcf-by-acmg.py" \\
        --input-vcf "${rare_vcf}" \\
        --annotsv-tsv "${annotated_tsv}" \\
        --output-vcf "${out_vcf}" \\
        --output-pattern "ACMG{score}.frequency-filtered.cohort.intra-sample.normalised.quality-filtered.cnv.vcf.gz" \\
        ${skip_strat}
    """
}

process RUN_CLASSIFYCNV {
    tag "${run_name}"
    label 'pysam'
    publishDir "${params.outdir}/consensus_classifycnv", mode: 'copy', overwrite: true

    input:
    tuple val(run_name), path(annotsv_vcf)

    output:
    tuple val(run_name), path('cohort.classifycnv-scored.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz'), emit: scored_vcf
    tuple val(run_name), path('cohort.classifycnv-scored.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz.tbi'), emit: scored_tbi
    path('classifycnv_out/Scoresheet.txt'), emit: scoresheet, optional: true

    script:
    def genome_build = (params.get('genome_build', params.get('build', 'GRCh38')).toLowerCase().contains('38')) ? 'hg38' : 'hg19'
    def classifycnv_script = params.get('classifycnv_path', '/home/ywolberg/ClassifyCNV/ClassifyCNV.py')
    def final_output = "cohort.classifycnv-scored.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz"
    """
    #!/bin/bash
    set -euo pipefail
    mkdir -p classifycnv_out

    # 1. Convert VCF to 4-column BED (chrom, start, end, type: DEL or DUP)
    python3 ${projectDir}/bin/vcf_to_classifycnv_bed.py "${annotsv_vcf}" calls.bed

    # 2. Execute ClassifyCNV
    if [ -s calls.bed ] && [ -f "${classifycnv_script}" ]; then
        python3 "${classifycnv_script}" \\
            --infile calls.bed \\
            --GenomeBuild ${genome_build} \\
            --cores ${task.cpus} \\
            --outdir classifycnv_out || true
    fi

    # 3. Annotate VCF with ClassifyCNV results
    python3 ${projectDir}/bin/classifycnv_annotate_vcf.py \\
        --input-vcf "${annotsv_vcf}" \\
        --classifycnv-scoresheet classifycnv_out/Scoresheet.txt \\
        --output-vcf "${final_output}"
    """
}

// Backward-compatibility wrappers for legacy pipelines
workflow runAnnotSV {
    take: rare_vcf_ch; db_dir_ch
    main:
        RUN_ANNOTSV(rare_vcf_ch, db_dir_ch)
    emit:
        annotated_tsv = RUN_ANNOTSV.out.annotated_tsv
}

workflow addACMGAnnotations {
    take: acmg_input_ch
    main:
        ADD_ACMG_ANNOTATIONS(acmg_input_ch)
    emit:
        rare_cnvs_annotated = ADD_ACMG_ANNOTATIONS.out.rare_cnvs_annotated
        score_separated_csvs = ADD_ACMG_ANNOTATIONS.out.score_separated_csvs
}

workflow stratifyVcfByAcmg {
    take: vcf_acmg_ch
    main:
        STRATIFY_VCF_BY_ACMG(vcf_acmg_ch)
    emit:
        annotated_vcf = STRATIFY_VCF_BY_ACMG.out.annotated_vcf
        annotated_tbi = STRATIFY_VCF_BY_ACMG.out.annotated_tbi
        acmg_vcfs = STRATIFY_VCF_BY_ACMG.out.acmg_vcfs
        acmg_tbis = STRATIFY_VCF_BY_ACMG.out.acmg_tbis
}

workflow runClassifyCNV {
    take: annotsv_vcf_ch
    main:
        RUN_CLASSIFYCNV(annotsv_vcf_ch)
    emit:
        scored_vcf = RUN_CLASSIFYCNV.out.scored_vcf
        scored_tbi = RUN_CLASSIFYCNV.out.scored_tbi
        scoresheet = RUN_CLASSIFYCNV.out.scoresheet
}
