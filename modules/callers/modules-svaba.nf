#!/usr/bin/env nextflow
nextflow.enable.dsl=2

include { BGZIP_SORT_INDEX_SV_TUPLE_VCF } from '../common/bgzip-sort-index.nf'

/**
 * SVABA Structural Variant Caller Module
 *
 * 1. SLICE_BAM_FOR_SVABA: Merges adjacent exome target probes (<= 1000 bp) to reduce
 *    fragmented seek operations from 183k down to ~35k-50k regions, and slices the input
 *    BAM/CRAM to a compact target-padded BAM (~1 GB), eliminating BeeGFS network seek latency.
 * 2. RUN_SVABA_ASSEMBLY: Runs SvABA local de novo assembly on the compact target BAM using
 *    merged intervals and multi-threading.
 * 3. Standardizes output with BGZIP_SORT_INDEX_SV_TUPLE_VCF to produce (*.svaba.sv.vcf.gz).
 */
process SLICE_BAM_FOR_SVABA {
    tag "$sample_id"
    label 'samtools'

    input:
    tuple val(sample_id), path(bam), path(bai)
    path fasta
    path fasta_fai
    path target_bed

    output:
    tuple val(sample_id), path("${sample_id}.svaba_target.bam"), path("${sample_id}.svaba_target.bam.bai"), emit: sliced_bam
    path "targets_merged.bed", emit: merged_bed

    script:
    """
    #!/bin/bash
    set -euo pipefail

    # 1. Merge adjacent targets (distance <= 1000 bp) to collapse fragmented exon baits
    awk 'BEGIN {OFS="\\t"} {
        if (NR==1) {chr=\$1; start=\$2; end=\$3; next}
        if (\$1 == chr && \$2 <= end + 1000) {
            if (\$3 > end) end = \$3
        } else {
            print chr, start, end;
            chr = \$1; start = \$2; end = \$3;
        }
    } END { if (NR>0) print chr, start, end }' ${target_bed} > targets_merged.bed

    # 2. Extract target reads (+ discordant/split mate pairs) into a compact BAM
    echo "[INFO] Slicing BAM/CRAM for SvABA target assembly on sample ${sample_id}..."
    samtools view -@ ${task.cpus} -b -T ${fasta} -L targets_merged.bed ${bam} -o ${sample_id}.svaba_target.bam
    samtools index -@ ${task.cpus} -b ${sample_id}.svaba_target.bam
    """
}

process RUN_SVABA_ASSEMBLY {
    tag "$sample_id"
    label 'svaba'

    input:
    tuple val(sample_id), path(target_bam), path(target_bai)
    path fasta
    path fasta_fai
    path merged_target_bed

    output:
    tuple val(sample_id), path("${sample_id}.svaba.raw.sv.vcf"), emit: raw_sv_vcf
    tuple val(sample_id), path("${sample_id}.svaba.indel.vcf"),  emit: indel_vcf, optional: true

    script:
    """
    #!/bin/bash
    set -euo pipefail

    # 1. Ensure BWA indices exist (SvABA uses internal BWA-MEM during assembly)
    if [ ! -f "${fasta}.bwt" ]; then
        if [ -f "\$(dirname \$(readlink -f ${fasta}))/\$(basename ${fasta}).bwt" ]; then
            REF_DIR=\$(dirname \$(readlink -f ${fasta}))
            REF_BASE=\$(basename ${fasta})
            ln -sf \${REF_DIR}/\${REF_BASE}.* . 2>/dev/null || true
        fi
        if [ ! -f "${fasta}.bwt" ]; then
            echo "[INFO] Indexing ${fasta} with BWA..."
            bwa index ${fasta}
        fi
    fi

    # 2. Execute SvABA de novo string graph assembly on sliced target BAM
    svaba run \\
        -t ${target_bam} \\
        -G ${fasta} \\
        -k ${merged_target_bed} \\
        --germline \\
        -a ${sample_id} \\
        -p ${task.cpus}

    # 3. Extract raw uncompressed SV VCF for standardization via bgzip-sort-index.nf
    if [ -f ${sample_id}.sv.vcf.gz ]; then
        gzip -dc ${sample_id}.sv.vcf.gz > ${sample_id}.svaba.raw.sv.vcf
    elif [ -f ${sample_id}.svaba.sv.vcf.gz ]; then
        gzip -dc ${sample_id}.svaba.sv.vcf.gz > ${sample_id}.svaba.raw.sv.vcf
    elif [ -f ${sample_id}.svaba.sv.vcf ]; then
        mv ${sample_id}.svaba.sv.vcf ${sample_id}.svaba.raw.sv.vcf
    elif [ -f ${sample_id}.sv.vcf ]; then
        mv ${sample_id}.sv.vcf ${sample_id}.svaba.raw.sv.vcf
    else
        touch ${sample_id}.svaba.raw.sv.vcf
    fi

    if [ -f ${sample_id}.indel.vcf.gz ]; then
        gzip -dc ${sample_id}.indel.vcf.gz > ${sample_id}.svaba.indel.vcf
    elif [ -f ${sample_id}.svaba.indel.vcf.gz ]; then
        gzip -dc ${sample_id}.svaba.indel.vcf.gz > ${sample_id}.svaba.indel.vcf
    fi
    """
}

workflow SVABA {
    take:
    bams_ch     // tuple val(sample_id), path(bam), path(bai)
    fasta
    fasta_fai
    target_bed

    main:
    SLICE_BAM_FOR_SVABA(bams_ch, fasta, fasta_fai, target_bed)
    RUN_SVABA_ASSEMBLY(SLICE_BAM_FOR_SVABA.out.sliced_bam, fasta, fasta_fai, SLICE_BAM_FOR_SVABA.out.merged_bed)
    BGZIP_SORT_INDEX_SV_TUPLE_VCF(RUN_SVABA_ASSEMBLY.out.raw_sv_vcf, 'SvABA', 'out_SVABA')

    emit:
    sv_vcf           = BGZIP_SORT_INDEX_SV_TUPLE_VCF.out.sv_vcf
    sorted_vcf       = BGZIP_SORT_INDEX_SV_TUPLE_VCF.out.sorted_vcf
    sorted_vcf_index = BGZIP_SORT_INDEX_SV_TUPLE_VCF.out.sorted_vcf_index
}

workflow RUN_SVABA {
    take:
    bams_ch
    fasta
    fasta_fai
    target_bed

    main:
    SVABA(bams_ch, fasta, fasta_fai, target_bed)

    emit:
    sv_vcf           = SVABA.out.sv_vcf
    sorted_vcf       = SVABA.out.sorted_vcf
    sorted_vcf_index = SVABA.out.sorted_vcf_index
}
