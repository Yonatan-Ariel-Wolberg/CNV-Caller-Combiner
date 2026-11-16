#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * MODULE: modules-conversions.nf
 *
 * Implements verified alignment format conversions between CRAM and BAM
 * using the 44-Point Forensic Verification Suite:
 *   - CONVERT_CRAM_TO_BAM_VERIFIED
 *   - CONVERT_BAM_TO_CRAM_VERIFIED
 */

process CONVERT_CRAM_TO_BAM_VERIFIED {
    tag "$sample_id"
    label 'samtools'
    container 'quay.io/biocontainers/samtools:1.21--h96c455f_1'
    publishDir "${params.outdir}/converted_bams", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(cram), path(crai)
    path fasta
    path fasta_fai

    output:
    tuple val(sample_id), path("${sample_id}.bam"), path("${sample_id}.bam.bai"), emit: bam_and_index

    script:
    """
    bash ${projectDir}/bin/convert_cram_to_bam_verified.sh \\
        ${cram} \\
        ${fasta} \\
        ${sample_id}.bam \\
        ${task.cpus}
    """
}

process CONVERT_CRAM_TO_TARGET_PADDED_BAM {
    tag "$sample_id"
    label 'samtools'
    container 'quay.io/biocontainers/samtools:1.21--h96c455f_1'
    publishDir "${params.outdir}/converted_bams", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(cram), path(crai)
    path fasta
    path fasta_fai
    path target_bed

    output:
    tuple val(sample_id), path("${sample_id}.bam"), path("${sample_id}.bam.bai"), emit: bam_and_index

    script:
    def pad = params.get('padding_bp', 250)
    """
    bash ${projectDir}/bin/convert_cram_to_target_padded_bam.sh \\
        ${cram} \\
        ${fasta} \\
        ${target_bed} \\
        ${sample_id}.bam \\
        ${task.cpus} \\
        ${pad}
    """
}

process CONVERT_BAM_TO_CRAM_VERIFIED {
    tag "$sample_id"
    label 'samtools'
    container 'quay.io/biocontainers/samtools:1.21--h96c455f_1'
    publishDir "${params.outdir}/converted_crams", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(bam), path(bai)
    path fasta
    path fasta_fai

    output:
    tuple val(sample_id), path("${sample_id}.cram"), path("${sample_id}.cram.crai"), emit: cram_and_index

    script:
    """
    bash ${projectDir}/bin/convert_bam_to_cram_verified.sh \\
        ${bam} \\
        ${fasta} \\
        ${sample_id}.cram \\
        ${task.cpus}
    """
}

workflow RUN_CRAM_TO_BAM_CONVERSION {
    take:
    cram_pairs_ch   // tuple val(sample_id), path(cram), path(crai)
    fasta
    fasta_fai

    main:
    CONVERT_CRAM_TO_BAM_VERIFIED(cram_pairs_ch, fasta, fasta_fai)

    emit:
    bams = CONVERT_CRAM_TO_BAM_VERIFIED.out.bam_and_index
}

workflow RUN_BAM_TO_CRAM_CONVERSION {
    take:
    bam_pairs_ch    // tuple val(sample_id), path(bam), path(bai)
    fasta
    fasta_fai

    main:
    CONVERT_BAM_TO_CRAM_VERIFIED(bam_pairs_ch, fasta, fasta_fai)

    emit:
    crams = CONVERT_BAM_TO_CRAM_VERIFIED.out.cram_and_index
}

workflow RUN_CRAM_TO_TARGET_PADDED_BAM_CONVERSION {
    take:
    cram_pairs_ch   // tuple val(sample_id), path(cram), path(crai)
    fasta
    fasta_fai
    target_bed

    main:
    CONVERT_CRAM_TO_TARGET_PADDED_BAM(cram_pairs_ch, fasta, fasta_fai, target_bed)

    emit:
    bams = CONVERT_CRAM_TO_TARGET_PADDED_BAM.out.bam_and_index
}

process CONVERT_SAM_TO_BAM_VERIFIED {
    tag "$sample_id"
    label 'samtools'
    container 'quay.io/biocontainers/samtools:1.21--h96c455f_1'
    publishDir "${params.outdir}/converted_bams", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(sam)

    output:
    tuple val(sample_id), path("${sample_id}.bam"), path("${sample_id}.bam.bai"), emit: bam_and_index

    script:
    """
    bash ${projectDir}/bin/convert_sam_to_bam_verified.sh \\
        ${sam} \\
        ${sample_id}.bam \\
        ${task.cpus}
    """
}

process CONVERT_SAM_TO_CRAM_VERIFIED {
    tag "$sample_id"
    label 'samtools'
    container 'quay.io/biocontainers/samtools:1.21--h96c455f_1'
    publishDir "${params.outdir}/converted_crams", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(sam)
    path fasta
    path fasta_fai

    output:
    tuple val(sample_id), path("${sample_id}.cram"), path("${sample_id}.cram.crai"), emit: cram_and_index

    script:
    """
    bash ${projectDir}/bin/convert_sam_to_cram_verified.sh \\
        ${sam} \\
        ${fasta} \\
        ${sample_id}.cram \\
        ${task.cpus}
    """
}

process CONVERT_BAM_TO_SAM_VERIFIED {
    tag "$sample_id"
    label 'samtools'
    container 'quay.io/biocontainers/samtools:1.21--h96c455f_1'
    publishDir "${params.outdir}/converted_sams", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id), path("${sample_id}.sam"), emit: sam

    script:
    """
    bash ${projectDir}/bin/convert_bam_to_sam_verified.sh \\
        ${bam} \\
        ${sample_id}.sam \\
        ${task.cpus}
    """
}

process CONVERT_CRAM_TO_SAM_VERIFIED {
    tag "$sample_id"
    label 'samtools'
    container 'quay.io/biocontainers/samtools:1.21--h96c455f_1'
    publishDir "${params.outdir}/converted_sams", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(cram), path(crai)
    path fasta
    path fasta_fai

    output:
    tuple val(sample_id), path("${sample_id}.sam"), emit: sam

    script:
    """
    bash ${projectDir}/bin/convert_cram_to_sam_verified.sh \\
        ${cram} \\
        ${fasta} \\
        ${sample_id}.sam \\
        ${task.cpus}
    """
}

process CONVERT_BAM_TO_FASTQ_VERIFIED {
    tag "$sample_id"
    label 'samtools'
    container 'quay.io/biocontainers/samtools:1.21--h96c455f_1'
    publishDir "${params.outdir}/extracted_fastqs", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id), path("${sample_id}_1.fastq.gz"), path("${sample_id}_2.fastq.gz"), emit: fastq_pair

    script:
    """
    bash ${projectDir}/bin/convert_bam_to_fastq_verified.sh \\
        ${bam} \\
        ${sample_id}_1.fastq.gz \\
        ${sample_id}_2.fastq.gz \\
        ${task.cpus}
    """
}

process CONVERT_CRAM_TO_FASTQ_VERIFIED {
    tag "$sample_id"
    label 'samtools'
    container 'quay.io/biocontainers/samtools:1.21--h96c455f_1'
    publishDir "${params.outdir}/extracted_fastqs", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(cram), path(crai)
    path fasta
    path fasta_fai

    output:
    tuple val(sample_id), path("${sample_id}_1.fastq.gz"), path("${sample_id}_2.fastq.gz"), emit: fastq_pair

    script:
    """
    bash ${projectDir}/bin/convert_cram_to_fastq_verified.sh \\
        ${cram} \\
        ${fasta} \\
        ${sample_id}_1.fastq.gz \\
        ${sample_id}_2.fastq.gz \\
        ${task.cpus}
    """
}

process CONVERT_SAM_TO_FASTQ_VERIFIED {
    tag "$sample_id"
    label 'samtools'
    container 'quay.io/biocontainers/samtools:1.21--h96c455f_1'
    publishDir "${params.outdir}/extracted_fastqs", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(sam)

    output:
    tuple val(sample_id), path("${sample_id}_1.fastq.gz"), path("${sample_id}_2.fastq.gz"), emit: fastq_pair

    script:
    """
    bash ${projectDir}/bin/convert_sam_to_fastq_verified.sh \\
        ${sam} \\
        ${sample_id}_1.fastq.gz \\
        ${sample_id}_2.fastq.gz \\
        ${task.cpus}
    """
}

process ALIGN_FASTQ_TO_SAM_VERIFIED {
    tag "$sample_id"
    label 'bwa'
    container 'quay.io/biocontainers/mulled-v2-fe8faa35dbf6dc65a0f7f5d4ea12e31a79f73e40:219b6c272b25e7e642ae3ff0bf0c5c81a5135ab4-0'
    publishDir "${params.outdir}/aligned_sams", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(r1), path(r2)
    path fasta
    path fasta_fai

    output:
    tuple val(sample_id), path("${sample_id}.sam"), emit: sam
    path "${sample_id}.sam.fastq_qc.json", emit: fastq_qc, optional: true

    script:
    """
    bash ${projectDir}/bin/align_fastq_to_sam_verified.sh \\
        ${sample_id} \\
        ${r1} \\
        ${r2} \\
        ${fasta} \\
        ${sample_id}.sam \\
        ${task.cpus}
    """
}

process ALIGN_FASTQ_TO_BAM_VERIFIED {
    tag "$sample_id"
    label 'bwa'
    container 'quay.io/biocontainers/mulled-v2-fe8faa35dbf6dc65a0f7f5d4ea12e31a79f73e40:219b6c272b25e7e642ae3ff0bf0c5c81a5135ab4-0'
    publishDir "${params.outdir}/aligned_bams", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(r1), path(r2)
    path fasta
    path fasta_fai

    output:
    tuple val(sample_id), path("${sample_id}.bam"), path("${sample_id}.bam.bai"), emit: bam_and_index
    path "${sample_id}.bam.flagstat", emit: flagstat, optional: true
    path "${sample_id}.bam.fastq_qc.json", emit: fastq_qc, optional: true

    script:
    def target_bed_opt = params.get('probes', params.get('probes_bed', params.get('targets', '')))
    """
    bash ${projectDir}/bin/align_fastq_to_bam_verified.sh \\
        ${sample_id} \\
        ${r1} \\
        ${r2} \\
        ${fasta} \\
        ${sample_id}.bam \\
        ${task.cpus} \\
        ${target_bed_opt}
    """
}

process ALIGN_FASTQ_TO_CRAM_VERIFIED {
    tag "$sample_id"
    label 'bwa'
    container 'quay.io/biocontainers/mulled-v2-fe8faa35dbf6dc65a0f7f5d4ea12e31a79f73e40:219b6c272b25e7e642ae3ff0bf0c5c81a5135ab4-0'
    publishDir "${params.outdir}/aligned_crams", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(r1), path(r2)
    path fasta
    path fasta_fai

    output:
    tuple val(sample_id), path("${sample_id}.cram"), path("${sample_id}.cram.crai"), emit: cram_and_index
    path "${sample_id}.cram.flagstat", emit: flagstat, optional: true
    path "${sample_id}.cram.fastq_qc.json", emit: fastq_qc, optional: true

    script:
    def target_bed_opt = params.get('probes', params.get('probes_bed', params.get('targets', '')))
    """
    bash ${projectDir}/bin/align_fastq_to_cram_verified.sh \\
        ${sample_id} \\
        ${r1} \\
        ${r2} \\
        ${fasta} \\
        ${sample_id}.cram \\
        ${task.cpus} \\
        ${target_bed_opt}
    """
}

workflow RUN_FASTQ_TO_BAM_ALIGNMENT {
    take:
    fastq_pairs_ch
    fasta
    fasta_fai

    main:
    ALIGN_FASTQ_TO_BAM_VERIFIED(fastq_pairs_ch, fasta, fasta_fai)

    emit:
    bams = ALIGN_FASTQ_TO_BAM_VERIFIED.out.bam_and_index
}

workflow RUN_FASTQ_TO_CRAM_ALIGNMENT {
    take:
    fastq_pairs_ch
    fasta
    fasta_fai

    main:
    ALIGN_FASTQ_TO_CRAM_VERIFIED(fastq_pairs_ch, fasta, fasta_fai)

    emit:
    crams = ALIGN_FASTQ_TO_CRAM_VERIFIED.out.cram_and_index
}

workflow RUN_BAM_TO_FASTQ_EXTRACTION {
    take:
    bam_pairs_ch

    main:
    CONVERT_BAM_TO_FASTQ_VERIFIED(bam_pairs_ch)

    emit:
    fastqs = CONVERT_BAM_TO_FASTQ_VERIFIED.out.fastq_pair
}

workflow RUN_CRAM_TO_FASTQ_EXTRACTION {
    take:
    cram_pairs_ch
    fasta
    fasta_fai

    main:
    CONVERT_CRAM_TO_FASTQ_VERIFIED(cram_pairs_ch, fasta, fasta_fai)

    emit:
    fastqs = CONVERT_CRAM_TO_FASTQ_VERIFIED.out.fastq_pair
}

process ALIGN_FASTQ_TO_BAM_SANGER_VERIFIED {
    tag "$sample_id"
    label 'bwa'
    container 'quay.io/biocontainers/mulled-v2-fe8faa35dbf6dc65a0f7f5d4ea12e31a79f73e40:219b6c272b25e7e642ae3ff0bf0c5c81a5135ab4-0'
    publishDir "${params.outdir}/aligned_sanger_bams", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(r1), path(r2)
    path fasta
    path fasta_fai

    output:
    tuple val(sample_id), path("${sample_id}.bam"), path("${sample_id}.bam.bai"), emit: bam_and_index
    path "${sample_id}.bam.flagstat", emit: flagstat, optional: true
    path "${sample_id}.bam.phix_metrics.tsv", emit: phix_metrics, optional: true
    path "${sample_id}.bam.fastp.json", emit: fastp_json, optional: true
    path "${sample_id}.bam.fastp.html", emit: fastp_html, optional: true
    path "${sample_id}.bam.markdup_metrics.txt", emit: markdup_metrics, optional: true

    script:
    def target_bed_opt = params.get('probes', params.get('probes_bed', params.get('targets', '')))
    def phix_ref_opt = params.get('phix_fasta', "${projectDir}/data/references/phix/phix174.fa")
    """
    bash ${projectDir}/bin/align_fastq_to_bam_sanger_verified.sh \\
        ${sample_id} \\
        ${r1} \\
        ${r2} \\
        ${fasta} \\
        ${sample_id}.bam \\
        ${task.cpus} \\
        "${target_bed_opt}" \\
        "${phix_ref_opt}"
    """
}

process ALIGN_FASTQ_TO_CRAM_SANGER_VERIFIED {
    tag "$sample_id"
    label 'bwa'
    container 'quay.io/biocontainers/mulled-v2-fe8faa35dbf6dc65a0f7f5d4ea12e31a79f73e40:219b6c272b25e7e642ae3ff0bf0c5c81a5135ab4-0'
    publishDir "${params.outdir}/aligned_sanger_crams", mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(r1), path(r2)
    path fasta
    path fasta_fai

    output:
    tuple val(sample_id), path("${sample_id}.cram"), path("${sample_id}.cram.crai"), emit: cram_and_index
    path "${sample_id}.cram.flagstat", emit: flagstat, optional: true
    path "${sample_id}.cram.phix_metrics.tsv", emit: phix_metrics, optional: true
    path "${sample_id}.cram.fastp.json", emit: fastp_json, optional: true

    script:
    def target_bed_opt = params.get('probes', params.get('probes_bed', params.get('targets', '')))
    def phix_ref_opt = params.get('phix_fasta', "${projectDir}/data/references/phix/phix174.fa")
    """
    bash ${projectDir}/bin/align_fastq_to_cram_sanger_verified.sh \\
        ${sample_id} \\
        ${r1} \\
        ${r2} \\
        ${fasta} \\
        ${sample_id}.cram \\
        ${task.cpus} \\
        "${target_bed_opt}" \\
        "${phix_ref_opt}"
    """
}

workflow RUN_FASTQ_TO_BAM_SANGER_ALIGNMENT {
    take:
    fastq_pairs_ch
    fasta
    fasta_fai

    main:
    ALIGN_FASTQ_TO_BAM_SANGER_VERIFIED(fastq_pairs_ch, fasta, fasta_fai)

    emit:
    bams = ALIGN_FASTQ_TO_BAM_SANGER_VERIFIED.out.bam_and_index
}

workflow RUN_FASTQ_TO_CRAM_SANGER_ALIGNMENT {
    take:
    fastq_pairs_ch
    fasta
    fasta_fai

    main:
    ALIGN_FASTQ_TO_CRAM_SANGER_VERIFIED(fastq_pairs_ch, fasta, fasta_fai)

    emit:
    crams = ALIGN_FASTQ_TO_CRAM_SANGER_VERIFIED.out.cram_and_index
}

process DOWNLOAD_1KGP_FASTQS {
    tag "$sample_id"
    cpus 2
    memory '4 GB'
    time '4h'
    publishDir "${params.outdir}/downloaded_fastqs", mode: 'copy', overwrite: false

    input:
    tuple val(sample_id), val(run_accession), val(r1_url), val(r2_url)

    output:
    tuple val(sample_id), path("${sample_id}_1.fastq.gz"), path("${sample_id}_2.fastq.gz"), emit: fastq_pairs

    script:
    """
    bash ${projectDir}/bin/download_sample_fastqs_s3.sh \\
        "${sample_id}" \\
        "${run_accession}" \\
        "${sample_id}_1.fastq.gz" \\
        "${sample_id}_2.fastq.gz" \\
        "${r1_url}" \\
        "${r2_url}"
    """
}

workflow RUN_1KGP_FASTQ_ACQUISITION {
    take:
    manifest_ch

    main:
    DOWNLOAD_1KGP_FASTQS(manifest_ch)

    emit:
    fastq_pairs = DOWNLOAD_1KGP_FASTQS.out.fastq_pairs
}

