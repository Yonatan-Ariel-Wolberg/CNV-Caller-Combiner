#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: SURVIVOR Multi-Caller Consensus Merging Engine
 * =================================================================================================
 *
 * SCIENTIFIC FOUNDATION & FAST DISTANCE-BASED MERGING:
 * -------------------------------------------------------------------------------------------------
 * SURVIVOR (Jeffares et al., Nat Commun 2017) provides an ultra-fast C++ interval tree engine for
 * merging and comparing structural variant callsets across algorithms and samples.
 *
 * It operates via a 5-parameter distance-based geometric clustering model:
 *   - max_distance (params.survivor_intra_distance, default 1000 bp): Allowable breakpoint distance.
 *   - min_callers (k >= 1 for union, k >= 2 for consensus intersection): Minimum caller support threshold.
 *   - type_match (1 = True): Requires exact SV type matching (DEL with DEL, DUP with DUP).
 *   - strand_match (0 = False): Disregards strand orientation for non-translocation events.
 *   - min_size (params.survivor_min_sv_size, default 50 bp): Enforces structural variant lower bound.
 *
 * DUAL RUN MODES:
 * -------------------------------------------------------------------------------------------------
 * 1. Union Mode (k >= 1): Retains all unique variants predicted by any single caller; essential for
 *    downstream machine learning feature extraction to assess the full landscape of false positives and singletons.
 * 2. Intersection Mode (k >= 2): Enforces multi-caller consensus; purges single-caller false-positive noise
 *    prior to downstream diagnostic evaluation.
 * =================================================================================================
 */

// =====================================================================================
// GLOBAL FILE INSTANTIATION & PARAMETERS
// =====================================================================================
outdir = file(params.outdir, type: 'dir')

// =====================================================================================
// PROCESSES FOR SURVIVOR
// =====================================================================================

/**
 * Merges per-caller CNV VCFs for a single sample using `SURVIVOR merge` in both union mode
 * (k >= 1) and consensus intersection mode (k >= 2). Copies inputs into local working files,
 * drops uncalled/reference records, and normalises haploid genotypes to copy-number-consistent
 * diploid genotypes (`0/1` vs `1/1`) so staged symlinks are never mutated in-place.
 * Emits: `raw_union_vcf`, `raw_intersection_vcf`, and pass-through `input_vcfs`.
 */
process RUN_SURVIVOR_MERGE {
    tag "${sample_id}"
    label 'survivor'

    input:
    // Takes a sample ID and a list of VCF files (from multiple callers) associated with that sample
    tuple val(sample_id), path(vcfs)

    output:
    tuple val(sample_id), path("${sample_id}_survivor_union.vcf"), emit: raw_union_vcf
    tuple val(sample_id), path("${sample_id}_survivor_intersection.vcf"), emit: raw_intersection_vcf
    tuple val(sample_id), path(vcfs), emit: input_vcfs

    script:
    // Resolve maximum breakpoint distance (bp) and minimum SV span (bp) from pipeline parameters
    def max_dist    = params.get('survivor_intra_distance', params.get('survivor_max_dist', 1000))
    def min_sv_size = params.get('survivor_min_sv_size', 50)
    """
    set -euo pipefail
    # Build an explicit file manifest of normalised uncompressed per-caller VCFs for SURVIVOR
    list_file="${sample_id}_vcfs.list"
    rm -f "\$list_file"
    idx=0

    # Write normalised inputs to fresh local files (norm_*) so staged symlinks are NEVER mutated in-place
    for vcf in ${vcfs}; do
        # Skip index sidecars staged alongside BGZF-compressed VCFs
        [[ "\$vcf" == *.tbi || "\$vcf" == *.csi ]] && continue
        idx=\$((idx + 1))
        fname=\$(basename "\$vcf" .gz)
        norm_out="norm_\${idx}_\${fname}"
        # Decompress .gz inputs because SURVIVOR expects plain-text VCFs
        if [[ "\$vcf" == *.gz ]]; then
            gunzip -c "\$vcf" > "\${norm_out}.raw"
        else
            cp "\$vcf" "\${norm_out}.raw"
        fi
        # Ensure diploid GT for SURVIVOR compatibility without falsifying het calls to 1/1;
        # derive 1/1 vs 0/1 from CN/MLCN and skip uncalled reference records.
        awk 'BEGIN{OFS="\\t"} /^#/ {print; next} {
            split(\$9, format_keys, ":");
            cn_idx = 0;
            for (i=1; i<=length(format_keys); i++) {
                if (format_keys[i] == "CN" || format_keys[i] == "MLCN") { cn_idx = i; break; }
            }
            if (format_keys[1] == "GT") {
                split(\$10, fields, ":");
                gt = fields[1];
                if (gt == "." || gt == "./." || gt == "0" || gt == "0/0" || gt == "0|0") next;
                if (gt !~ /[\\/|]/) {
                    cn_str = (cn_idx > 0) ? fields[cn_idx] : ".";
                    if (cn_str !~ /^[0-9]+\$/) {
                        n_inf = split(\$8, inf_arr, ";");
                        for (j=1; j<=n_inf; j++) {
                            if (inf_arr[j] ~ /^(CN|MLCN)=/) {
                                split(inf_arr[j], kv, "=");
                                cn_str = kv[2];
                                break;
                            }
                        }
                    }
                    if (cn_str ~ /^[0-9]+\$/ && ((cn_str + 0) == 0 || (cn_str + 0) >= 4)) {
                        fields[1] = "1/1";
                    } else {
                        fields[1] = "0/1";
                    }
                    s = fields[1];
                    for (i=2; i<=length(fields); i++) s = s ":" fields[i];
                    \$10 = s;
                }
            }
            print;
        }' "\${norm_out}.raw" > "\${norm_out}"
        rm -f "\${norm_out}.raw"
        echo "\${norm_out}" >> "\$list_file"
    done

    # Args: list max_dist min_support use_type use_strand est_dist min_sv_size output
    # use_strand=0: CNV callers do not produce strand information

    # Union merge: report SVs supported by at least 1 caller
    SURVIVOR merge \\
        "\$list_file" \\
        ${max_dist} \\
        1 \\
        1 \\
        0 \\
        0 \\
        ${min_sv_size} \\
        "${sample_id}_survivor_union.vcf"

    # Intersection merge: report SVs supported by at least 2 callers
    SURVIVOR merge \\
        "\$list_file" \\
        ${max_dist} \\
        2 \\
        1 \\
        0 \\
        0 \\
        ${min_sv_size} \\
        "${sample_id}_survivor_intersection.vcf"
    """
}

/**
 * Decorates raw SURVIVOR union and intersection VCFs with caller provenance (`FORMAT/TOOLS`,
 * `FORMAT/CONCORDANCE`, normalised and raw per-caller quality scores), compresses to BGZF,
 * and tabix-indexes both deliverables via `bin/annotate_intra_merged_vcf.py`.
 * Emits: `union_vcf`, `union_tbi`, `intersection_vcf`, `intersection_tbi`, and raw SURVIVOR VCFs.
 */
process BGZIP_INDEX_SURVIVOR {
    tag "${sample_id}"
    label 'pysam'
    publishDir "${outdir}/out_SURVIVOR/${sample_id}", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    // Sample ID paired with raw union VCF, raw intersection VCF, and original per-caller VCFs
    tuple val(sample_id), path(raw_union_vcf), path(raw_intersection_vcf), path(vcfs)

    output:
    tuple val(sample_id), path("${sample_id}.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz"), emit: union_vcf
    tuple val(sample_id), path("${sample_id}.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz.tbi"), emit: union_tbi
    tuple val(sample_id), path("${sample_id}.intra-sample-merged-intersection.quality-normalised.quality-filtered.raw.cnv.vcf.gz"), emit: intersection_vcf
    tuple val(sample_id), path("${sample_id}.intra-sample-merged-intersection.quality-normalised.quality-filtered.raw.cnv.vcf.gz.tbi"), emit: intersection_tbi
    path("${sample_id}_survivor_union.vcf")
    path("${sample_id}_survivor_intersection.vcf")

    script:
    // Use the same breakpoint tolerance used during SURVIVOR merging when matching partner calls
    def max_dist = params.get('survivor_intra_distance', params.get('survivor_max_dist', 1000))
    """
    set -euo pipefail
    # Build a comma-separated list of per-caller VCF inputs (excluding tabix/CSI indices)
    tool_vcfs_str=""
    for v in ${vcfs}; do
        [[ "\$v" == *.tbi || "\$v" == *.csi ]] && continue
        if [ -z "\$tool_vcfs_str" ]; then
            tool_vcfs_str="\$v"
        else
            tool_vcfs_str="\${tool_vcfs_str},\$v"
        fi
    done

    # annotate_intra_merged_vcf.py pre-loads per-caller VCFs sequentially in memory
    # (zero .tbi dependency) and matches partners by SVTYPE + reciprocal overlap / proximity.
    # Annotate, BGZF-compress, and index the k >= 1 union VCF
    python3 ${projectDir}/bin/annotate_intra_merged_vcf.py \\
        --input-vcf "${raw_union_vcf}" \\
        --output-vcf "${sample_id}.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz" \\
        --sample-id "${sample_id}" \\
        --tool-vcfs "\$tool_vcfs_str" \\
        --merger-mode survivor \\
        --max-dist ${max_dist}

    # Ensure the raw union VCF is present under its expected publish name
    if [ "${raw_union_vcf}" != "${sample_id}_survivor_union.vcf" ]; then
        cp "${raw_union_vcf}" "${sample_id}_survivor_union.vcf"
    fi

    # Annotate, BGZF-compress, and index the k >= 2 consensus intersection VCF
    python3 ${projectDir}/bin/annotate_intra_merged_vcf.py \\
        --input-vcf "${raw_intersection_vcf}" \\
        --output-vcf "${sample_id}.intra-sample-merged-intersection.quality-normalised.quality-filtered.raw.cnv.vcf.gz" \\
        --sample-id "${sample_id}" \\
        --tool-vcfs "\$tool_vcfs_str" \\
        --merger-mode survivor \\
        --max-dist ${max_dist}

    # Ensure the raw intersection VCF is present under its expected publish name
    if [ "${raw_intersection_vcf}" != "${sample_id}_survivor_intersection.vcf" ]; then
        cp "${raw_intersection_vcf}" "${sample_id}_survivor_intersection.vcf"
    fi
    """
}

// =====================================================================================
// SUB-WORKFLOW TO CHAIN THE PROCESSES TOGETHER
// =====================================================================================

/**
 * Intra-sample SURVIVOR subworkflow: merges per-sample caller VCFs into union and
 * intersection callsets, then joins and annotates them with caller provenance and indices.
 */
workflow SURVIVOR {
    take:
        grouped_vcfs

    main:
        // Fail loudly if upstream callers emitted zero sample VCF groups
        grouped_vcfs.ifEmpty { error "SURVIVOR received no VCF groups. Check that callers have produced VCF output." }
        RUN_SURVIVOR_MERGE(grouped_vcfs)
        // Re-pair each sample's union VCF, intersection VCF, and source caller VCFs before annotation
        def paired_survivor = RUN_SURVIVOR_MERGE.out.raw_union_vcf
            .join(RUN_SURVIVOR_MERGE.out.raw_intersection_vcf)
            .join(RUN_SURVIVOR_MERGE.out.input_vcfs)
        BGZIP_INDEX_SURVIVOR(paired_survivor)

    emit:
        union_vcf        = BGZIP_INDEX_SURVIVOR.out.union_vcf
        union_tbi        = BGZIP_INDEX_SURVIVOR.out.union_tbi
        intersection_vcf = BGZIP_INDEX_SURVIVOR.out.intersection_vcf
}
