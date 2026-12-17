#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// =====================================================================================
// MODULE: bgzip-sort-index.nf
// Centralized VCF standardization for Raw CNV and Raw SV Callsets:
//   - Sample ID sanitation and VCF reheadering
//   - INFO/TOOL tag injection (e.g. TOOL=CANOES, TOOL=GATK-gCNV, TOOL=SvABA, TOOL=DRAGEN)
//   - Coordinate sorting (bcftools sort)
//   - Bgzip compression (*.raw.<caller>.cnv.vcf.gz or *.raw.<caller>.sv.vcf.gz)
//   - Tabix indexing (*.tbi)
// =====================================================================================

/**
 * Map a publish directory suffix and tool annotation label to the canonical lowercase
 * caller token used in standardised VCF filenames (e.g. 'gatk-gcnv', 'exomedepth').
 */
def get_canonical_caller(String dir_suffix, String tool_annot) {
    def caller = dir_suffix.replaceAll(/^out_/, '').replaceAll(/\/.*$/, '').toLowerCase()
    if (caller == 'gatk' || caller == 'gcnv' || tool_annot.toLowerCase().contains('gcnv') || tool_annot.toLowerCase().contains('gatk')) {
        return 'gatk-gcnv'
    }
    if (caller == 'exome_depth' || caller == 'exomedepth') return 'exomedepth'
    return caller
}

// 1. Process for single CNV VCF file input
// Used by CANOES, CLAMMS, XHMM, CNVkit, ExomeDepth, and DRAGEN CNV
process BGZIP_SORT_INDEX_VCF {
    tag "${vcf_file.simpleName}"
    label 'bcftools'
    publishDir { "${params.outdir}/${dir_suffix}/vcfs" }, mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path vcf_file
    val  tool_annot  // e.g. 'CANOES', 'CLAMMS', 'XHMM', 'CNVkit', 'DRAGEN', 'EXOMEDEPTH'
    val  dir_suffix  // e.g. 'out_CANOES', 'out_CNVKIT', 'out_DRAGEN'

    output:
    path("*.cnv.vcf.gz"),     emit: sorted_vcf
    path("*.cnv.vcf.gz.tbi"), emit: sorted_vcf_index

    script:
    // Strip caller, stage, extension, and markdup tokens to derive canonical bare SampleID
    def caller = get_canonical_caller(dir_suffix.toString(), tool_annot.toString())
    def sample_name = vcf_file.name
        .replaceAll(/(?i)_(CANOES|CLAMMS|XHMM|CNVKIT|GATK[-_]?GCNV|GCNV|DRAGEN|EXOMEDEPTH|SVABA).*/, '')
        .replaceAll(/(?i)\.(raw\.)?(canoes|clamms|xhmm|cnvkit|gatk[-_]?gcnv|gcnv|dragen|exomedepth|svaba).*/, '')
        .replaceAll(/(?i)(\.sorted|\.filtered|\.cnv|\.annotated)*\.(vcf|vcf\.gz)$/, '')
        .replaceAll(/(?i)\.vcf$/, '')
        .replaceAll(/(?i)\.md$/, '')
    def sorted_gz = "${sample_name}.raw.${caller}.cnv.vcf.gz"
    """
    #!/bin/bash
    set -euo pipefail

    # Define INFO/TOOL header line so downstream mergers and feature extractors know caller provenance
    printf '##INFO=<ID=TOOL,Number=1,Type=String,Description="Calling tool">\\n' > extra_header.txt

    # Reheader single-sample VCFs to the sanitised SampleID; pass multi-sample VCFs through unchanged
    n_samples=\$(bcftools query -l "${vcf_file}" 2>/dev/null | wc -l || echo 0)
    if [ "\${n_samples}" -eq 1 ]; then
        echo "${sample_name}" > sample_id.txt
        bcftools reheader -s sample_id.txt "${vcf_file}" -o reheadered.vcf
    else
        bcftools view "${vcf_file}" -O v -o reheadered.vcf
    fi

    # Build uncompressed BED first so empty-VCF check is not fooled by bgzip's 28-byte EOF block
    # and handle missing/non-numeric END (e.g. BND records) safely.
    bcftools query -f '%CHROM\\t%POS0\\t%END\\n' reheadered.vcf 2>/dev/null | \\
        awk -v tool="${tool_annot}" 'BEGIN{OFS="\\t"} NF>=2 {
            s = \$2 + 0;
            e = (NF >= 3 && \$3 ~ /^[0-9]+\$/ && (\$3 + 0) > s) ? (\$3 + 0) : (s + 1);
            print \$1, s, e, tool;
        }' | \\
        LC_ALL=C sort -k1,1 -k2,2n -k3,3n -u > ${sample_name}_tool_annot.bed || true

    # Annotate INFO/TOOL via tabix-indexed BED when records exist, else inject header metadata only
    if [ -s ${sample_name}_tool_annot.bed ]; then
        bgzip -c ${sample_name}_tool_annot.bed > ${sample_name}_tool_annot.bed.gz
        tabix -p bed ${sample_name}_tool_annot.bed.gz
        bcftools annotate \\
            -a ${sample_name}_tool_annot.bed.gz \\
            -c CHROM,FROM,TO,INFO/TOOL \\
            -h extra_header.txt \\
            reheadered.vcf \\
            -O z -o ${sample_name}_annotated.vcf.gz
    else
        bcftools annotate \\
            -h extra_header.txt \\
            reheadered.vcf \\
            -O z -o ${sample_name}_annotated.vcf.gz
    fi

    # Coordinate-sort, BGZF-compress, tabix-index, and remove temporary staging files
    bcftools sort ${sample_name}_annotated.vcf.gz -o ${sorted_gz} -O z
    tabix -p vcf ${sorted_gz}

    rm -f ${sample_name}_tool_annot.bed ${sample_name}_tool_annot.bed.gz ${sample_name}_tool_annot.bed.gz.tbi \\
          ${sample_name}_annotated.vcf.gz reheadered.vcf sample_id.txt extra_header.txt
    """
}

// 2. Process for tuple CNV VCF input: tuple(sample_id, vcf_file)
// Specifically used by callers like GATK gCNV whose output files lack sample IDs in their filenames
process BGZIP_SORT_INDEX_TUPLE_VCF {
    tag "${sample_id}"
    label 'bcftools'
    publishDir { "${params.outdir}/${dir_suffix}/vcfs" }, mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(vcf_file)
    val tool_annot  // e.g. 'GATK-gCNV'
    val dir_suffix  // e.g. 'out_GCNV'

    output:
    path("*.cnv.vcf.gz"),                                              emit: sorted_vcf
    path("*.cnv.vcf.gz.tbi"),                                          emit: sorted_vcf_index
    tuple val(clean_sample_id), path("*.cnv.vcf.gz"), path("*.cnv.vcf.gz.tbi"), emit: sorted_vcf_tuple

    script:
    // Use explicit tuple sample_id (stripping legacy .md suffix) for deterministic output naming
    def caller = get_canonical_caller(dir_suffix.toString(), tool_annot.toString())
    clean_sample_id = sample_id.toString().replaceAll(/(?i)\.md$/, '')
    def sorted_gz = "${clean_sample_id}.raw.${caller}.cnv.vcf.gz"
    """
    #!/bin/bash
    set -euo pipefail

    # Emit INFO/TOOL header definition and standardise single-sample VCF column label
    printf '##INFO=<ID=TOOL,Number=1,Type=String,Description="Calling tool">\\n' > extra_header.txt

    n_samples=\$(bcftools query -l "${vcf_file}" 2>/dev/null | wc -l || echo 0)
    if [ "\${n_samples}" -eq 1 ]; then
        echo "${clean_sample_id}" > sample_id.txt
        bcftools reheader -s sample_id.txt "${vcf_file}" -o reheadered.vcf
    else
        bcftools view "${vcf_file}" -O v -o reheadered.vcf
    fi

    # Build uncompressed interval BED for INFO/TOOL tagging, clamping missing END to POS0 + 1
    bcftools query -f '%CHROM\\t%POS0\\t%END\\n' reheadered.vcf 2>/dev/null | \\
        awk -v tool="${tool_annot}" 'BEGIN{OFS="\\t"} NF>=2 {
            s = \$2 + 0;
            e = (NF >= 3 && \$3 ~ /^[0-9]+\$/ && (\$3 + 0) > s) ? (\$3 + 0) : (s + 1);
            print \$1, s, e, tool;
        }' | \\
        LC_ALL=C sort -k1,1 -k2,2n -k3,3n -u > ${clean_sample_id}_tool_annot.bed || true

    # Apply INFO/TOOL annotation when non-empty, otherwise preserve header-only VCF safely
    if [ -s ${clean_sample_id}_tool_annot.bed ]; then
        bgzip -c ${clean_sample_id}_tool_annot.bed > ${clean_sample_id}_tool_annot.bed.gz
        tabix -p bed ${clean_sample_id}_tool_annot.bed.gz
        bcftools annotate \\
            -a ${clean_sample_id}_tool_annot.bed.gz \\
            -c CHROM,FROM,TO,INFO/TOOL \\
            -h extra_header.txt \\
            reheadered.vcf \\
            -O z -o ${clean_sample_id}_annotated.vcf.gz
    else
        bcftools annotate \\
            -h extra_header.txt \\
            reheadered.vcf \\
            -O z -o ${clean_sample_id}_annotated.vcf.gz
    fi

    # Coordinate-sort, index with tabix, and clean up intermediate files
    bcftools sort ${clean_sample_id}_annotated.vcf.gz -o ${sorted_gz} -O z
    tabix -p vcf ${sorted_gz}

    rm -f ${clean_sample_id}_tool_annot.bed ${clean_sample_id}_tool_annot.bed.gz ${clean_sample_id}_tool_annot.bed.gz.tbi \\
          ${clean_sample_id}_annotated.vcf.gz reheadered.vcf sample_id.txt extra_header.txt
    """
}

// 3. Process for SV tuple input: tuple(sample_id, vcf_file)
// Specifically used by SV callers like SvABA
process BGZIP_SORT_INDEX_SV_TUPLE_VCF {
    tag "${sample_id}"
    label 'bcftools'
    publishDir { "${params.outdir}/${dir_suffix}" }, mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(vcf_file)
    val tool_annot  // e.g. 'SvABA'
    val dir_suffix  // e.g. 'out_SVABA'

    output:
    tuple val(clean_sample_id), path("*.sv.vcf.gz"), path("*.sv.vcf.gz.tbi"), emit: sv_vcf
    path("*.sv.vcf.gz"),                                                      emit: sorted_vcf
    path("*.sv.vcf.gz.tbi"),                                                  emit: sorted_vcf_index

    script:
    // Standardise SV callset filename to <sample_id>.raw.<caller>.sv.vcf.gz
    def caller = get_canonical_caller(dir_suffix.toString(), tool_annot.toString())
    clean_sample_id = sample_id.toString().replaceAll(/(?i)\.md$/, '')
    def sorted_gz = "${clean_sample_id}.raw.${caller}.sv.vcf.gz"
    """
    #!/bin/bash
    set -euo pipefail

    # Define INFO/TOOL header and normalise single-sample column ID before breakend annotation
    printf '##INFO=<ID=TOOL,Number=1,Type=String,Description="Calling tool">\\n' > extra_header.txt

    n_samples=\$(bcftools query -l "${vcf_file}" 2>/dev/null | wc -l || echo 0)
    if [ "\${n_samples}" -eq 1 ]; then
        echo "${clean_sample_id}" > sample_id.txt
        bcftools reheader -s sample_id.txt "${vcf_file}" -o reheadered.vcf
    else
        bcftools view "${vcf_file}" -O v -o reheadered.vcf
    fi

    # Check uncompressed BED non-emptiness BEFORE bgzip (avoids 28-byte EOF false positive)
    # and coerce missing/dot END on BND breakend records to POS0 + 1.
    bcftools query -f '%CHROM\\t%POS0\\t%END\\n' reheadered.vcf 2>/dev/null | \\
        awk -v tool="${tool_annot}" 'BEGIN{OFS="\\t"} NF>=2 {
            s = \$2 + 0;
            e = (NF >= 3 && \$3 ~ /^[0-9]+\$/ && (\$3 + 0) > s) ? (\$3 + 0) : (s + 1);
            print \$1, s, e, tool;
        }' | \\
        LC_ALL=C sort -k1,1 -k2,2n -k3,3n -u > ${clean_sample_id}_tool_annot.bed || true

    # Inject INFO/TOOL tags onto all SV/BND records and compress directly to BGZF
    if [ -s ${clean_sample_id}_tool_annot.bed ]; then
        bgzip -c ${clean_sample_id}_tool_annot.bed > ${clean_sample_id}_tool_annot.bed.gz
        tabix -p bed ${clean_sample_id}_tool_annot.bed.gz
        bcftools annotate \\
            -a ${clean_sample_id}_tool_annot.bed.gz \\
            -c CHROM,FROM,TO,INFO/TOOL \\
            -h extra_header.txt \\
            reheadered.vcf \\
            -O z -o ${sorted_gz}
    else
        bcftools annotate \\
            -h extra_header.txt \\
            reheadered.vcf \\
            -O z -o ${sorted_gz}
    fi

    # Coordinate-sort in place via temp file, build tabix index, and purge staging files
    bcftools sort ${sorted_gz} -o ${sorted_gz}.tmp -O z
    mv ${sorted_gz}.tmp ${sorted_gz}
    tabix -p vcf ${sorted_gz}

    rm -f ${clean_sample_id}_tool_annot.bed ${clean_sample_id}_tool_annot.bed.gz ${clean_sample_id}_tool_annot.bed.gz.tbi \\
          reheadered.vcf sample_id.txt extra_header.txt
    """
}

// 4. Process for single SV VCF file input
// Specifically used for standalone or ingested SV VCFs (e.g. DRAGEN SV)
process BGZIP_SORT_INDEX_SV_VCF {
    tag "${vcf_file.simpleName}"
    label 'bcftools'
    publishDir { "${params.outdir}/${dir_suffix}" }, mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path vcf_file
    val  tool_annot  // e.g. 'DRAGEN'
    val  dir_suffix  // e.g. 'out_DRAGEN/sv_vcfs'

    output:
    path("*.sv.vcf.gz"),                                                      emit: sorted_vcf
    path("*.sv.vcf.gz.tbi"),                                                  emit: sorted_vcf_index
    tuple val(sample_name), path("*.sv.vcf.gz"), path("*.sv.vcf.gz.tbi"),     emit: sv_vcf_tuple

    script:
    // Derive canonical bare SampleID from external SV VCF filename (e.g. DRAGEN *.sv.vcf.gz)
    def caller = get_canonical_caller(dir_suffix.toString(), tool_annot.toString())
    sample_name = vcf_file.name
        .replaceAll(/(?i)_(CANOES|CLAMMS|XHMM|CNVKIT|GATK[-_]?GCNV|GCNV|DRAGEN|EXOMEDEPTH|SVABA).*/, '')
        .replaceAll(/(?i)\.(raw\.)?(canoes|clamms|xhmm|cnvkit|gatk[-_]?gcnv|gcnv|dragen|exomedepth|svaba).*/, '')
        .replaceAll(/(?i)(\.sorted|\.filtered|\.cnv|\.sv|\.annotated)*\.(vcf|vcf\.gz)$/, '')
        .replaceAll(/(?i)\.vcf$/, '')
        .replaceAll(/(?i)\.md$/, '')
    def sorted_gz = "${sample_name}.raw.${caller}.sv.vcf.gz"
    """
    #!/bin/bash
    set -euo pipefail

    # Inject INFO/TOOL header and align single-sample VCF column label to bare SampleID
    printf '##INFO=<ID=TOOL,Number=1,Type=String,Description="Calling tool">\\n' > extra_header.txt

    n_samples=\$(bcftools query -l "${vcf_file}" 2>/dev/null | wc -l || echo 0)
    if [ "\${n_samples}" -eq 1 ]; then
        echo "${sample_name}" > sample_id.txt
        bcftools reheader -s sample_id.txt "${vcf_file}" -o reheadered.vcf
    else
        bcftools view "${vcf_file}" -O v -o reheadered.vcf
    fi

    # Extract 0-based coordinate spans for INFO/TOOL tagging (clamping BND records without END)
    bcftools query -f '%CHROM\\t%POS0\\t%END\\n' reheadered.vcf 2>/dev/null | \\
        awk -v tool="${tool_annot}" 'BEGIN{OFS="\\t"} NF>=2 {
            s = \$2 + 0;
            e = (NF >= 3 && \$3 ~ /^[0-9]+\$/ && (\$3 + 0) > s) ? (\$3 + 0) : (s + 1);
            print \$1, s, e, tool;
        }' | \\
        LC_ALL=C sort -k1,1 -k2,2n -k3,3n -u > ${sample_name}_tool_annot.bed || true

    # Annotate INFO/TOOL across SV records (or header-only if zero SVs present)
    if [ -s ${sample_name}_tool_annot.bed ]; then
        bgzip -c ${sample_name}_tool_annot.bed > ${sample_name}_tool_annot.bed.gz
        tabix -p bed ${sample_name}_tool_annot.bed.gz
        bcftools annotate \\
            -a ${sample_name}_tool_annot.bed.gz \\
            -c CHROM,FROM,TO,INFO/TOOL \\
            -h extra_header.txt \\
            reheadered.vcf \\
            -O z -o ${sorted_gz}
    else
        bcftools annotate \\
            -h extra_header.txt \\
            reheadered.vcf \\
            -O z -o ${sorted_gz}
    fi

    # Coordinate-sort, create tabix index for Stage 8 breakpoint refinement, and clean temps
    bcftools sort ${sorted_gz} -o ${sorted_gz}.tmp -O z
    mv ${sorted_gz}.tmp ${sorted_gz}
    tabix -p vcf ${sorted_gz}

    rm -f ${sample_name}_tool_annot.bed ${sample_name}_tool_annot.bed.gz ${sample_name}_tool_annot.bed.gz.tbi \\
          reheadered.vcf sample_id.txt extra_header.txt
    """
}
