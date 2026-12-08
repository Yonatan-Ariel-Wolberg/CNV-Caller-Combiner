#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: modules-conversions.nf (Verified Alignment Conversions, Slicing & FASTQ Acquisition)
 * =================================================================================================
 * Purpose:
 *   Provides atomic, forensically verified alignment conversion and FASTQ-to-BAM/CRAM alignment
 *   processes adhering to the 40-Point Forensic Verification Suite (zero-tolerance header, EOF,
 *   flagstat, and index checks before downstream CNV/SV calling).
 *
 * Processes & Subworkflows:
 *   - CRAM <-> BAM <-> SAM conversions : CONVERT_{CRAM,BAM,SAM}_TO_{BAM,CRAM,SAM}_VERIFIED,
 *                                        CONVERT_CRAM_TO_TARGET_PADDED_BAM
 *   - Alignment -> FASTQ extraction    : CONVERT_{BAM,CRAM,SAM}_TO_FASTQ_VERIFIED
 *   - FASTQ -> SAM/BAM/CRAM alignment  : ALIGN_FASTQ_TO_{SAM,BAM,CRAM}_VERIFIED,
 *                                        ALIGN_FASTQ_TO_{BAM,CRAM}_SANGER_VERIFIED
 *   - Remote 1KGP S3 acquisition       : DOWNLOAD_1KGP_FASTQS / RUN_1KGP_FASTQ_ACQUISITION
 *
 * Usage:
 *   Included by main.nf for Phase 1 alignment preparation and standalone conversion workflows.
 * Author/Context: CNV-Caller-Combiner Nextflow DSL2 Pipeline
 * =================================================================================================
 */

// -----------------------------------------------------------------------------
// Section 1: Verified CRAM <-> BAM conversions (40-point forensic gate barrier)
// -----------------------------------------------------------------------------
// Decompress CRAM to coordinate-sorted indexed BAM with full forensic verification
process CONVERT_CRAM_TO_BAM_VERIFIED {
    tag "$sample_id"
    label 'samtools'
    publishDir "${params.outdir}/converted_bams", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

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

// Convert CRAM directly to target-padded BAM (+/- params.padding_bp around targets)
// Published into a distinct directory & filename to avoid races with CONVERT_CRAM_TO_BAM_VERIFIED
process CONVERT_CRAM_TO_TARGET_PADDED_BAM {
    tag "$sample_id"
    label 'samtools'
    publishDir "${params.outdir}/converted_target_bams", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(cram), path(crai)
    path fasta
    path fasta_fai
    path target_bed

    output:
    tuple val(sample_id), path("${sample_id}.target_padded.bam"), path("${sample_id}.target_padded.bam.bai"), emit: bam_and_index

    script:
    def pad = params.get('padding_bp', 250)
    """
    bash ${projectDir}/bin/convert_cram_to_target_padded_bam.sh \\
        ${cram} \\
        ${fasta} \\
        ${target_bed} \\
        ${sample_id}.target_padded.bam \\
        ${task.cpus} \\
        ${pad}
    """
}

// Compress BAM back to reference-encoded CRAM + CRAI with forensic verification
process CONVERT_BAM_TO_CRAM_VERIFIED {
    tag "$sample_id"
    label 'samtools'
    publishDir "${params.outdir}/converted_crams", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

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

    stub:
    """
    touch "${sample_id}.cram" "${sample_id}.cram.crai"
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

// -----------------------------------------------------------------------------
// Section 2: Verified SAM <-> BAM/CRAM and alignment-to-FASTQ conversions
// -----------------------------------------------------------------------------
// Convert SAM to sorted, indexed BAM with header/flagstat validation
process CONVERT_SAM_TO_BAM_VERIFIED {
    tag "$sample_id"
    label 'samtools'
    publishDir "${params.outdir}/converted_bams", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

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

// Convert SAM to reference-compressed CRAM + CRAI with integrity checks
process CONVERT_SAM_TO_CRAM_VERIFIED {
    tag "$sample_id"
    label 'samtools'
    publishDir "${params.outdir}/converted_crams", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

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

// Export BAM back to uncompressed SAM with record-count verification
process CONVERT_BAM_TO_SAM_VERIFIED {
    tag "$sample_id"
    label 'samtools'
    publishDir "${params.outdir}/converted_sams", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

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

// Export CRAM to uncompressed SAM with reference decoding verification
process CONVERT_CRAM_TO_SAM_VERIFIED {
    tag "$sample_id"
    label 'samtools'
    publishDir "${params.outdir}/converted_sams", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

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

// Extract paired-end R1/R2 gzipped FASTQs from BAM (read-count verified)
process CONVERT_BAM_TO_FASTQ_VERIFIED {
    tag "$sample_id"
    label 'samtools'
    publishDir "${params.outdir}/extracted_fastqs", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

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

    stub:
    """
    touch "${sample_id}_1.fastq.gz" "${sample_id}_2.fastq.gz"
    """
}

// Extract paired-end R1/R2 gzipped FASTQs from CRAM (read-count verified)
process CONVERT_CRAM_TO_FASTQ_VERIFIED {
    tag "$sample_id"
    label 'samtools'
    publishDir "${params.outdir}/extracted_fastqs", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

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

    stub:
    """
    touch "${sample_id}_1.fastq.gz" "${sample_id}_2.fastq.gz"
    """
}

// Extract paired-end R1/R2 gzipped FASTQs from SAM (read-count verified)
process CONVERT_SAM_TO_FASTQ_VERIFIED {
    tag "$sample_id"
    label 'samtools'
    publishDir "${params.outdir}/extracted_fastqs", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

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

// -----------------------------------------------------------------------------
// Section 3: Verified BWA-MEM FASTQ-to-SAM/BAM/CRAM alignment pipelines
// -----------------------------------------------------------------------------
// Align paired-end FASTQs to SAM with FASTQ QC JSON emission
process ALIGN_FASTQ_TO_SAM_VERIFIED {
    tag "$sample_id"
    label 'bwa'
    publishDir "${params.outdir}/aligned_sams", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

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

// Align paired-end FASTQs to sorted, indexed GRCh38 BAM (with flagstat & QC)
process ALIGN_FASTQ_TO_BAM_VERIFIED {
    tag "$sample_id"
    label 'bwa'
    publishDir "${params.outdir}/aligned_bams", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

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

// Align paired-end FASTQs to sorted, indexed CRAM (with flagstat & QC)
process ALIGN_FASTQ_TO_CRAM_VERIFIED {
    tag "$sample_id"
    label 'bwa'
    publishDir "${params.outdir}/aligned_crams", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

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

// -----------------------------------------------------------------------------
// Section 4: Sanger-protocol alignment (fastp + PhiX filter + markdup) & S3 fetch
// -----------------------------------------------------------------------------
// Align paired-end FASTQs to BAM using Sanger QC/PhiX/markdup workflow
process ALIGN_FASTQ_TO_BAM_SANGER_VERIFIED {
    tag "$sample_id"
    label 'bwa'
    publishDir "${params.outdir}/aligned_sanger_bams", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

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

// Align paired-end FASTQs to CRAM using Sanger QC/PhiX/markdup workflow
process ALIGN_FASTQ_TO_CRAM_SANGER_VERIFIED {
    tag "$sample_id"
    label 'bwa'
    publishDir "${params.outdir}/aligned_sanger_crams", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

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

// Download paired-end 1000 Genomes exome FASTQs from public S3 mirrors
process DOWNLOAD_1KGP_FASTQS {
    tag "$sample_id"
    label 'pysam'
    publishDir "${params.outdir}/downloaded_fastqs", mode: params.get('publish_dir_mode', 'copy'), overwrite: false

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

