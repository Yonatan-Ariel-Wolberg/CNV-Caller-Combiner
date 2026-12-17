#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: consensus-postprocess.nf (Inter-Sample Cohort Merging, Sanitisation & Flattening)
 * =================================================================================================
 * Purpose:
 *   Aggregates intra-sample refined consensus VCFs across an entire cohort into a single unified
 *   multi-sample VCF via metadata-preserving reciprocal-overlap (>=50%, same-SVTYPE) clustering,
 *   flattens cohort calls into a per-sample TSV for adaptive allele-frequency filtering, and
 *   slices rare cohort VCFs back into carrier-only per-sample diagnostic files.
 *
 * Processes & Subworkflows:
 *   - RUN_MERGE_CONSENSUS_COHORT : Metadata-preserving RO inter-sample merge (merge_consensus_cohort.py).
 *   - BGZIP_INDEX_COHORT         : Coordinate-sort, bgzip, and tabix-index the cohort VCF.
 *   - MERGE_CONSENSUS_COHORT     : Subworkflow chaining RO cohort merge -> sort/bgzip/tabix.
 *   - SPLIT_COHORT_VCF           : Extracts carrier-only per-sample rare VCFs from the cohort VCF.
 *   - SANITIZE_COHORT_VCF        : Normalises malformed single-dot GT tokens without conflating ./. with 0/0.
 *   - BCFTOOLS_FLATTEN_COHORT    : Emits 6-column cohort_cnvs_by_sample.tsv (GT="alt" + SURVIVOR %TY fallback).
 *
 * Author/Context: CNV-Caller-Combiner Nextflow DSL2 Pipeline (Phase 3 Stage 8 & Phase 5 Stage 13)
 * =================================================================================================
 */

// -----------------------------------------------------------------------------
// Stage 8a: Merge per-sample refined consensus VCFs across the full cohort
//           using metadata-preserving bilateral reciprocal-overlap clustering
// -----------------------------------------------------------------------------
process RUN_MERGE_CONSENSUS_COHORT {
    label 'pysam'

    input:
    path vcfs

    output:
    path 'cohort_merged.raw.vcf', emit: raw_vcf

    script:
    def min_ro      = params.get('cohort_min_recip_overlap', 0.50)
    def min_sv_size = params.get('cohort_min_sv_size', 1)
    """
    set -euo pipefail
    # Build an explicit manifest of VCF paths, skipping any staged tabix/CSI index siblings
    > vcf_list.txt
    for vcf in ${vcfs}; do
        [[ "\$vcf" == *.tbi || "\$vcf" == *.csi ]] && continue
        echo "\$vcf" >> vcf_list.txt
    done

    # Cluster same-SVTYPE calls across samples via reciprocal overlap while preserving INFO/FORMAT fields
    python3 ${projectDir}/bin/merge_consensus_cohort.py \\
        --vcf-list vcf_list.txt \\
        --output-vcf cohort_merged.raw.vcf \\
        --min-recip-overlap ${min_ro} \\
        --min-sv-size ${min_sv_size}
    """
}

// -----------------------------------------------------------------------------
// Stage 8b: Sort, compress (BGZF), and tabix-index the inter-sample cohort VCF
// -----------------------------------------------------------------------------
process BGZIP_INDEX_COHORT {
    label 'bcftools'
    publishDir "${params.outdir}/consensus_cohort", mode: params.get('publish_dir_mode', 'copy')

    input:
    path raw_vcf

    output:
    path 'cohort.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz', emit: merged_vcf
    path 'cohort.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz.tbi', emit: merged_tbi
    path 'cohort.cnv.vcf.gz', emit: legacy_vcf, optional: true
    path 'cohort_merged.vcf'

    script:
    def final_name = "cohort.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz"
    """
    set -euo pipefail
    # Coordinate-sort and BGZF-compress the canonical cohort VCF, then mirror legacy filename aliases
    bcftools sort -O z -o "${final_name}" "${raw_vcf}"
    tabix -f -p vcf "${final_name}"
    cp "${final_name}" cohort.cnv.vcf.gz
    tabix -f -p vcf cohort.cnv.vcf.gz
    cp "${raw_vcf}" cohort_merged.vcf
    """
}

// -----------------------------------------------------------------------------
// Subworkflow: Complete Stage 8 inter-sample merge + indexing wrapper
// -----------------------------------------------------------------------------
workflow MERGE_CONSENSUS_COHORT {
    take:
        vcfs    // Collected list of per-sample refined consensus VCFs

    main:
        RUN_MERGE_CONSENSUS_COHORT(vcfs)
        BGZIP_INDEX_COHORT(RUN_MERGE_CONSENSUS_COHORT.out.raw_vcf)

    emit:
        merged_vcf = BGZIP_INDEX_COHORT.out.merged_vcf
        merged_tbi = BGZIP_INDEX_COHORT.out.merged_tbi
}

// -----------------------------------------------------------------------------
// Utility: Slice a cohort VCF back into carrier-only per-sample rare VCFs
// -----------------------------------------------------------------------------
process SPLIT_COHORT_VCF {
    label 'bcftools'
    tag "${sample_id}"
    publishDir "${params.outdir}/split_rare_vcfs", mode: params.get('publish_dir_mode', 'copy')

    input:
    tuple val(sample_id), path(cohort_vcf)

    output:
    tuple val(sample_id), path("${sample_id}_rare.vcf"), emit: rare_vcf

    script:
    """
    set -euo pipefail
    # Inspect cohort sample headers to retain only carrier records for the requested sample
    bcftools query -l "${cohort_vcf}" > vcf_samples.txt
    bcftools view -h "${cohort_vcf}" > vcf_header.txt
    if grep -Fxq "${sample_id}" vcf_samples.txt; then
        # Support both legacy SURVIVOR FORMAT/TY presence and standard diploid GT="alt" carriers
        if grep -q '^##FORMAT=<ID=TY,' vcf_header.txt; then
            bcftools view -s "${sample_id}" -i 'GT="alt" || (FMT/TY!="NaN" && FMT/TY!="." && FMT/TY!="" && FMT/TY!="0/0")' "${cohort_vcf}" -O v -o "${sample_id}_rare.vcf"
        else
            bcftools view -s "${sample_id}" -i 'GT="alt"' "${cohort_vcf}" -O v -o "${sample_id}_rare.vcf"
        fi
    else
        # Sample not present in cohort VCF header: emit valid header-only VCF (never 0-byte file)
        awk -v sid="${sample_id}" 'BEGIN{OFS="\\t"} /^#CHROM/ {print \$1,\$2,\$3,\$4,\$5,\$6,\$7,\$8,\$9,sid; next} {print}' vcf_header.txt > "${sample_id}_rare.vcf"
    fi
    rm -f vcf_samples.txt vcf_header.txt
    """
}

// -----------------------------------------------------------------------------
// Stage 13a: Sanitise malformed bare '.' genotypes without conflating ./. with 0/0
// -----------------------------------------------------------------------------
process SANITIZE_COHORT_VCF {
    label 'bcftools'
    tag "${run_name}"
    publishDir "${params.outdir}/consensus_cohort", mode: params.get('publish_dir_mode', 'copy')

    input:
    tuple val(run_name), path(merged_vcf)

    output:
    tuple val(run_name), path('cohort_merged_sanitized.vcf'), emit: sanitized_vcf

    script:
    """
    set -euo pipefail
    # Normalise bare single-dot missing genotype tokens ('.' -> './.') without falsely turning
    # missing genotypes ('./.') into confirmed homozygous-reference ('0/0') calls.
    bcftools view "${merged_vcf}" \\
        | awk 'BEGIN{OFS="\\t"} /^#/ {print; next} NF>0 {
            for (i=10; i<=NF; i++) {
                if (\$i == ".") \$i = "./.";
                else if (\$i ~ /^\\.:/) sub(/^\\.:/, "./.:", \$i);
            }
            print;
        }' > cohort_merged_sanitized.vcf
    """
}

// -----------------------------------------------------------------------------
// Stage 13b: Flatten multi-sample cohort VCF into carrier-level TSV rows
//            Supports standard GT="alt" cohort VCFs AND legacy SURVIVOR %TY VCFs
// -----------------------------------------------------------------------------
process BCFTOOLS_FLATTEN_COHORT {
    label 'bcftools'
    tag "${run_name}"
    publishDir "${params.outdir}/consensus_cohort", mode: params.get('publish_dir_mode', 'copy')

    input:
    tuple val(run_name), path(merged_vcf)

    output:
    tuple val(run_name), path('cohort_cnvs_by_sample.tsv'), emit: cohort_tsv

    script:
    """
    set -euo pipefail
    bcftools view -h "${merged_vcf}" > vcf_header.txt
    if grep -q '^##FORMAT=<ID=TY,' vcf_header.txt; then
        # Legacy SURVIVOR cohort VCF: check both GT alt alleles and SURVIVOR FORMAT/TY
        bcftools query -f '[%CHROM\\t%POS\\t%INFO/END\\t%INFO/SVTYPE\\t%SAMPLE\\t%GT\\t%TY\\t%INFO/SVLEN\\n]' "${merged_vcf}" \\
            | awk 'BEGIN{OFS="\\t"} {
                is_alt = (\$6 ~ /[1-9]/);
                has_ty = (\$7 != "NaN" && \$7 != "0/0" && \$7 != "0" && \$7 != "." && \$7 != "");
                if (!is_alt && !has_ty) next;
                end_v = \$3;
                if (end_v == "." || end_v == "" || (end_v + 0) <= (\$2 + 0)) {
                    svl = \$8; sub(/,.*/, "", svl);
                    if (svl ~ /^-?[0-9]+(\\.[0-9]+)?\$/) {
                        svl_abs = (svl + 0 < 0) ? -(svl + 0) : (svl + 0);
                        end_v = int(\$2 + svl_abs);
                    } else {
                        end_v = int(\$2 + 1);
                    }
                }
                gt_out = is_alt ? \$6 : "0/1";
                print \$1, \$2, end_v, \$4, \$5, gt_out;
            }' > cohort_cnvs_by_sample.tsv
    else
        # Standard metadata-preserving RO cohort VCF (uses GT="alt" + INFO/SVTYPE)
        bcftools query -f '[%CHROM\\t%POS\\t%INFO/END\\t%INFO/SVTYPE\\t%SAMPLE\\t%GT\\t%INFO/SVLEN\\n]' "${merged_vcf}" \\
            | awk 'BEGIN{OFS="\\t"} \$6 ~ /[1-9]/ {
                end_v = \$3;
                if (end_v == "." || end_v == "" || (end_v + 0) <= (\$2 + 0)) {
                    svl = \$7; sub(/,.*/, "", svl);
                    if (svl ~ /^-?[0-9]+(\\.[0-9]+)?\$/) {
                        svl_abs = (svl + 0 < 0) ? -(svl + 0) : (svl + 0);
                        end_v = int(\$2 + svl_abs);
                    } else {
                        end_v = int(\$2 + 1);
                    }
                }
                print \$1, \$2, end_v, \$4, \$5, \$6;
            }' > cohort_cnvs_by_sample.tsv
    fi
    rm -f vcf_header.txt
    """
}

// Backward-compatibility wrapper invoking SANITIZE_COHORT_VCF for legacy subworkflow callers
workflow sanitizeCohortVcf {
    take: vcf_ch
    main:
        SANITIZE_COHORT_VCF(vcf_ch)
    emit:
        sanitized_vcf = SANITIZE_COHORT_VCF.out.sanitized_vcf
}

// Backward-compatibility wrapper invoking BCFTOOLS_FLATTEN_COHORT for legacy subworkflow callers
workflow bcftoolsFlattenCohort {
    take: vcf_ch
    main:
        BCFTOOLS_FLATTEN_COHORT(vcf_ch)
    emit:
        cohort_tsv = BCFTOOLS_FLATTEN_COHORT.out.cohort_tsv
}

// Re-export Stage 11 cohort feature database builder for callers importing consensus-postprocess.nf
include { BUILD_COHORT_FEATURE_DATABASE } from '../ml/modules-cohort-database.nf'
