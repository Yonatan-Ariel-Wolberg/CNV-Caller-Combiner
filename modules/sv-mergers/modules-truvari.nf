#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: Truvari Multi-Caller Consensus Merging & Clustering Engine
 * =================================================================================================
 *
 * SCIENTIFIC FOUNDATION & RECIPROCAL OVERLAP CLUSTERING:
 * -------------------------------------------------------------------------------------------------
 * Structural variant callers and read-depth CNV algorithms emit disparate representations of the
 * same underlying biological event due to differences in boundary estimation, binning, and target
 * definitions. Simple coordinate matching fails to resolve slight boundary offsets.
 *
 * This module leverages Truvari (English et al., Genome Biol 2022) to perform intra-sample cross-tool
 * clustering and consensus merging under rigorous geometric constraints:
 *   - Reciprocal Overlap (--pctovl 0.5): Two variant calls must share at least 50% reciprocal overlap.
 *   - Size Similarity (--pctsize 0.5): The shorter variant's length must be at least 50% of the longer variant.
 *   - Size Bounds (--sizemin 50 --sizemax 50000000): Enforces structural variant size limits (50 bp to 50 Mb).
 *   - Quality-Optimal Representative (--keep maxqual): Retains the highest normalised Phred-score caller call.
 *   - Sequence Similarity Disabling (--pctseq 0): CRITICAL FOR READ-DEPTH CNVS. Read-depth algorithms
 *     emit symbolic alleles (<DEL>, <DUP>) rather than explicit nucleotide sequences. Disabling sequence
 *     comparison allows geometric clustering strictly on genomic coordinates and SV types.
 *
 * PIPELINE WORKFLOW & INTRA-SAMPLE CONSENSUS STAGES:
 * -------------------------------------------------------------------------------------------------
 * 1. Sample Name Normalization & Concatenation (MERGE_VCFS):
 *    Standardizes sample column headers via `bcftools reheader` to prevent "Different sample names"
 *    errors, splits multi-allelic records via `bcftools norm -m -any`, filters strictly to called
 *    alternate alleles (`bcftools view -i 'GT="alt"'`), and concatenates all caller VCFs.
 * 2. Intra-Sample Collapsing (COLLAPSE_VCFS):
 *    Executes `truvari collapse --intra --keep maxqual` to cluster overlapping multi-caller predictions
 *    into representative consensus events (*_truvari_merged.vcf) and records collapsed support.
 * 3. Provenance & Concordance Annotation (annotate_intra_merged_vcf.py):
 *    Tracks caller support (INFO/TOOLS, INFO/NUM_TOOLS, FORMAT/CONCORDANCE), preserves diploid GT/CN
 *    and QC_* filters, and transfers per-caller quality scores for downstream ML feature extraction.
 * =================================================================================================
 */

// =====================================================================================
// GLOBAL FILE INSTANTIATION & PARAMETERS
// =====================================================================================
outdir = file(params.outdir, type: 'dir')

// =====================================================================================
// PROCESSES FOR TRUVARI
// =====================================================================================

process MERGE_VCFS {
    tag "${sample_id}"
    label 'bcftools'

    input:
    // Takes a sample ID and a list of VCF files (from multiple callers) associated with that sample
    tuple val(sample_id), path(vcfs)

    output:
    tuple val(sample_id), path("merged_${sample_id}.vcf.gz"), path("merged_${sample_id}.vcf.gz.tbi"), emit: merged_data

    script:
    """
    set -euo pipefail
    sorted_vcfs=""
    idx=0

    for vcf in ${vcfs}; do
        [[ "\$vcf" == *.tbi || "\$vcf" == *.csi ]] && continue
        idx=\$((idx + 1))
        if [[ "\$vcf" == *.gz ]]; then
            sorted_vcf="in_\${idx}_\$(basename "\$vcf" .gz).sorted.gz"
            bcftools sort -o "\$sorted_vcf" -O z "\$vcf"
        else
            bgzip_vcf="in_\${idx}_\${vcf}.gz"
            sorted_vcf="in_\${idx}_\${vcf}.sorted.gz"

            # Remove records with empty CHROM fields (safe on header-only VCFs)
            awk '/^#/ || \$1 != "" {print}' "\$vcf" > "cleaned_\${idx}_\${vcf}"
            bgzip -c "cleaned_\${idx}_\${vcf}" > "\$bgzip_vcf"
            bcftools sort -o "\$sorted_vcf" -O z "\$bgzip_vcf"
        fi

        # Rename sample column to sample_id (only on single-sample VCFs) to avoid "Different sample names" error during bcftools concat
        n_samples=\$(bcftools query -l "\$sorted_vcf" | wc -l)
        if [ "\$n_samples" -eq 1 ]; then
            echo "${sample_id}" > sample_name.txt
            bcftools reheader -s sample_name.txt -o "reheadered_\$sorted_vcf" "\$sorted_vcf"
            mv "reheadered_\$sorted_vcf" "\$sorted_vcf"
        fi

        # Inject INFO/TOOL provenance if absent (explicit 7-caller match, no generic fallback)
        # so raw/pre-filtered VCFs retain caller attribution after bcftools concat.
        vcf_base=\$(basename "\$vcf")
        caller_tag=""
        case "\${vcf_base,,}" in
            *exomedepth*|*exome_depth*|*exome-depth*) caller_tag="EXOMEDEPTH" ;;
            *gatk-gcnv*|*gatk_gcnv*|*gcnv*|*gatk*)     caller_tag="GATK_GCNV" ;;
            *canoes*)                                  caller_tag="CANOES" ;;
            *clamms*)                                  caller_tag="CLAMMS" ;;
            *xhmm*)                                    caller_tag="XHMM" ;;
            *cnvkit*|*cnv-kit*|*cnv_kit*)              caller_tag="CNVKIT" ;;
            *dragen*)                                  caller_tag="DRAGEN" ;;
        esac
        if [ -n "\$caller_tag" ]; then
            bcftools view "\$sorted_vcf" \\
                | awk -v tag="\$caller_tag" 'BEGIN{OFS="\\t"; has_tool_hdr=0}
                /^##INFO=<ID=TOOL,/ { has_tool_hdr=1; print; next }
                /^##/ { print; next }
                /^#CHROM/ {
                    if (!has_tool_hdr) print "##INFO=<ID=TOOL,Number=1,Type=String,Description=\\"CNV calling algorithm provenance\\">";
                    print; next
                }
                {
                    if (\$8 == "." || \$8 == "") {
                        \$8 = "TOOL=" tag;
                    } else if (\$8 !~ /(^|;)TOOL=/) {
                        \$8 = \$8 ";TOOL=" tag;
                    }
                    print;
                }' \\
                | bcftools view -O z -o "tagged_\$sorted_vcf"
            mv "tagged_\$sorted_vcf" "\$sorted_vcf"
        fi

        tabix -f -p vcf "\$sorted_vcf"
        sorted_vcfs="\$sorted_vcfs \$sorted_vcf"
    done

    # Concatenate all sorted VCF files for this sample
    merged_vcf="merged_${sample_id}.vcf.gz"
    bcftools concat -a -O z -o "\$merged_vcf" \$sorted_vcfs

    # Split multi-allelic records (e.g. from CLAMMS/XHMM), filter strictly to GT="alt", and re-sort
    # so uncalled split ref records (GT=0) never become phantom opposite-type CNVs and contig order is tabix-safe.
    bcftools norm -m -any "\$merged_vcf" | bcftools view -i 'GT="alt"' -O u | bcftools sort -O z -o "split_\$merged_vcf"
    mv "split_\$merged_vcf" "\$merged_vcf"

    # Index the merged VCF
    tabix -f -p vcf "\$merged_vcf"
    """
}

process COLLAPSE_VCFS {
    tag "${sample_id}"
    label 'truvari'
    publishDir "${outdir}/out_TRUVARI/${sample_id}", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(merged_vcf), path(merged_vcf_tbi)

    output:
    tuple val(sample_id), path("${sample_id}.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz"), emit: merged_vcf
    tuple val(sample_id), path("${sample_id}.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz.tbi"), emit: merged_tbi
    tuple val(sample_id), path("${sample_id}_truvari_collapsed.vcf"), emit: collapsed_vcf
    path("${sample_id}_truvari_merged.vcf")

    script:
    def sizemax = params.get('truvari_sizemax', 50000000)
    def refdist = params.get('truvari_refdist', 100000)
    """
    set -euo pipefail
    # Collapse with Truvari keeping the highest normalised-QUAL call per cluster (--keep maxqual).
    # Explicit --refdist prevents Truvari's 500 bp WGS default from splitting concordant WES calls
    # whose outer exon coordinates shift across flanking introns while passing 50% overlap and size similarity.
    truvari collapse \\
        --intra \\
        --debug \\
        --keep maxqual \\
        --refdist ${refdist} \\
        --pctseq 0 \\
        --pctsize 0.5 \\
        --pctovl 0.5 \\
        --sizemin 50 \\
        --sizemax ${sizemax} \\
        --fast-cluster \\
        -i "${merged_vcf}" \\
        -o "${sample_id}_truvari_merged.vcf" \\
        -c "${sample_id}_truvari_collapsed.vcf"

    python3 ${projectDir}/bin/annotate_intra_merged_vcf.py \\
        --input-vcf "${sample_id}_truvari_merged.vcf" \\
        --output-vcf "${sample_id}.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz" \\
        --sample-id "${sample_id}" \\
        --collapsed-vcf "${sample_id}_truvari_collapsed.vcf" \\
        --merger-mode truvari
    """
}

// Fused single-container per-sample merge + Truvari intra-sample collapse + provenance annotation
// (eliminates 1 MERGE_VCFS SLURM micro-job hop per sample via pure-pysam merge inside the truvari image)
process TRUVARI_MERGE_AND_COLLAPSE {
    tag "${sample_id}"
    label 'truvari'
    publishDir "${outdir}/out_TRUVARI/${sample_id}", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(vcfs)

    output:
    tuple val(sample_id), path("${sample_id}.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz"), emit: merged_vcf
    tuple val(sample_id), path("${sample_id}.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz.tbi"), emit: merged_tbi
    tuple val(sample_id), path("${sample_id}_truvari_collapsed.vcf"), emit: collapsed_vcf
    path("${sample_id}_truvari_merged.vcf")

    script:
    def sizemax = params.get('truvari_sizemax', 50000000)
    def refdist = params.get('truvari_refdist', 100000)
    """
    set -euo pipefail
    python3 ${projectDir}/bin/merge_sample_vcfs_pysam.py \\
        --sample-id "${sample_id}" \\
        --output "merged_${sample_id}.vcf.gz" \\
        ${vcfs}

    truvari collapse \\
        --intra \\
        --debug \\
        --keep maxqual \\
        --refdist ${refdist} \\
        --pctseq 0 \\
        --pctsize 0.5 \\
        --pctovl 0.5 \\
        --sizemin 50 \\
        --sizemax ${sizemax} \\
        --fast-cluster \\
        -i "merged_${sample_id}.vcf.gz" \\
        -o "${sample_id}_truvari_merged.vcf" \\
        -c "${sample_id}_truvari_collapsed.vcf"

    python3 ${projectDir}/bin/annotate_intra_merged_vcf.py \\
        --input-vcf "${sample_id}_truvari_merged.vcf" \\
        --output-vcf "${sample_id}.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz" \\
        --sample-id "${sample_id}" \\
        --collapsed-vcf "${sample_id}_truvari_collapsed.vcf" \\
        --merger-mode truvari

    rm -f "merged_${sample_id}.vcf.gz" "merged_${sample_id}.vcf.gz.tbi"
    """
}

// =====================================================================================
// SUB-WORKFLOW TO CHAIN THE PROCESSES TOGETHER
// =====================================================================================

workflow TRUVARI {
    take:
        grouped_vcfs

    main:
        grouped_vcfs.ifEmpty { error "TRUVARI received no VCF groups. Check that callers have produced VCF output." }
        if (params.get('fuse_microtasks', true)) {
            TRUVARI_MERGE_AND_COLLAPSE(grouped_vcfs)
            ch_merged_vcf    = TRUVARI_MERGE_AND_COLLAPSE.out.merged_vcf
            ch_merged_tbi    = TRUVARI_MERGE_AND_COLLAPSE.out.merged_tbi
            ch_collapsed_vcf = TRUVARI_MERGE_AND_COLLAPSE.out.collapsed_vcf
        } else {
            MERGE_VCFS(grouped_vcfs)
            COLLAPSE_VCFS(MERGE_VCFS.out.merged_data)
            ch_merged_vcf    = COLLAPSE_VCFS.out.merged_vcf
            ch_merged_tbi    = COLLAPSE_VCFS.out.merged_tbi
            ch_collapsed_vcf = COLLAPSE_VCFS.out.collapsed_vcf
        }

    emit:
        merged_vcf    = ch_merged_vcf
        merged_tbi    = ch_merged_tbi
        collapsed_vcf = ch_collapsed_vcf
}
