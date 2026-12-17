#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: quality-filters.nf (Calibrated Multi-Profile Quality & Size Gating)
 * =================================================================================================
 *
 * SCIENTIFIC FOUNDATION & PROFILE-DRIVEN FILTERING:
 * -------------------------------------------------------------------------------------------------
 * Raw copy number variant predictions contain substantial numbers of false-positive calls driven
 * by hybridization noise, GC undulations, and stochastic read sampling. Each calling algorithm
 * emits native confidence metrics based on fundamentally different statistical distributions:
 *   - CANOES:    Q_SOME (Negative Binomial HMM Phred-scaled likelihood of non-diploid state).
 *   - CLAMMS:    Q_SOME (Mixture model likelihood) and Q_EXACT (Boundary confidence score).
 *   - XHMM:      SQ (Phred-scaled CNV quality score), NDQ (Non-diploid quality), EQ (Exact event quality).
 *   - CNVkit:    Number of supporting on/off-target probes (PROBES) and segment length.
 *   - GATK-gCNV: QS (Phred-scaled Quality Score), QS_DEL vs QS_DUP, and single-interval NP==1 gate.
 *   - ExomeDepth:Bayes Factor (BF, log10 posterior odds of CNV model versus diploid null model).
 *   - DRAGEN:    QUAL (Tangent-space HSLM confidence) and BC (Target bin count).
 *   - SvABA:     QUAL (Assembly string graph log-odds score).
 *
 * THE THREE CALIBRATED OPERATIONAL PROFILES:
 * -------------------------------------------------------------------------------------------------
 * 1. Balanced (Production Default):
 *    Optimizes F1 and F2 scores, striking an equitable balance between precision (~75-85%) and sensitivity.
 * 2. High-Precision (Conservative Clinical Screening):
 *    Tightens thresholds (e.g., ExomeDepth BF >= 30, GATK QS >= 400, CANOES Q_SOME >= 80, CNVkit probes >= 5)
 *    to eliminate borderline calls and minimize unnecessary confirmatory wet-lab validation (MLPA/qPCR).
 * 3. Max-Sensitivity (Exploratory / Rare Disease Discovery):
 *    Relaxes thresholds (e.g., ExomeDepth BF >= 5, CANOES Q_SOME >= 50, GATK QS >= 50, CNVkit probes >= 2)
 *    to maximize candidate recovery, delegating false-positive pruning to downstream CatBoost ML prioritization.
 * =================================================================================================
 */

/**
 * Resolves a numeric filter threshold for a given caller metric key.
 * Precedence order: explicit CLI/config parameter override -> active `filter_profile`
 * (`balanced`, `high_precision`, or `max_sensitivity`) -> caller's balanced fallback.
 */
def get_filter_threshold(String key, def default_balanced) {
    // Accept both hyphenated (`--filter-profile`) and underscored (`--filter_profile`) parameter spellings
    def raw_profile = params.get('filter-profile', params.get('filter_profile', 'balanced'))
    def profile = (raw_profile == 'default') ? 'balanced' : raw_profile
    // Lookup table of calibrated per-caller thresholds across the three operational profiles
    def profile_map = [
        'balanced': [
            canoes_q_some_min: 65, canoes_min_size: 500,
            clamms_q_some_min: 50, clamms_q_exact_del_min: 0.0, clamms_q_exact_dup_min: -0.5,
            xhmm_sq_min: 50, xhmm_ndq_min: 30, xhmm_eq_min: 30, xhmm_min_size: 500,
            cnvkit_min_size: 5000, cnvkit_min_probes: 3, cnvkit_abs_log2_min: 0.45,
            gcnv_qs_del_min: 100, gcnv_qs_dup_min: 50, gcnv_single_interval_qs_min: 100,
            dragen_qual_min: 30, dragen_min_bc: 2, dragen_min_size: 5000,
            dragen_sv_qual_min: 30, svaba_qual_min: 30,
            exomedepth_bf_min: 10.0, exomedepth_min_size: 500
        ],
        'high_precision': [
            canoes_q_some_min: 80, canoes_min_size: 1000,
            clamms_q_some_min: 100, clamms_q_exact_del_min: 0.5, clamms_q_exact_dup_min: -0.2,
            xhmm_sq_min: 60, xhmm_ndq_min: 60, xhmm_eq_min: 60, xhmm_min_size: 1000,
            cnvkit_min_size: 10000, cnvkit_min_probes: 5, cnvkit_abs_log2_min: 0.55,
            gcnv_qs_del_min: 400, gcnv_qs_dup_min: 400, gcnv_single_interval_qs_min: 1000,
            dragen_qual_min: 50, dragen_min_bc: 3, dragen_min_size: 10000,
            dragen_sv_qual_min: 50, svaba_qual_min: 50,
            exomedepth_bf_min: 30.0, exomedepth_min_size: 1000
        ],
        'max_sensitivity': [
            canoes_q_some_min: 50, canoes_min_size: 0,
            clamms_q_some_min: 30, clamms_q_exact_del_min: -1.0, clamms_q_exact_dup_min: -1.0,
            xhmm_sq_min: 30, xhmm_ndq_min: 0, xhmm_eq_min: 0, xhmm_min_size: 0,
            cnvkit_min_size: 1000, cnvkit_min_probes: 2, cnvkit_abs_log2_min: 0.35,
            gcnv_qs_del_min: 50, gcnv_qs_dup_min: 20, gcnv_single_interval_qs_min: 50,
            dragen_qual_min: 20, dragen_min_bc: 1, dragen_min_size: 2000,
            dragen_sv_qual_min: 20, svaba_qual_min: 20,
            exomedepth_bf_min: 5.0, exomedepth_min_size: 0
        ]
    ]
    // Alias 'default' to 'balanced' and allow any explicit CLI/config parameter to override the profile
    profile_map['default'] = profile_map['balanced']
    def chosen_profile = profile_map.get(profile, profile_map['balanced'])
    def profile_default = chosen_profile.get(key, default_balanced)
    def val = params.get(key, null)
    return (val != null) ? val : profile_default
}

/**
 * Filters raw CANOES CNV VCFs by Negative Binomial HMM quality (`FMT/Q_SOME >= canoes_q_some_min`)
 * and minimum genomic span (`canoes_min_size`), standardising `INFO/SVTYPE`, promoting passing
 * `LowQual`/`.` records to `PASS`, and normalising single-sample headers.
 * Emits: `filtered_data` tuple `(run_name, vcf_list.txt, *.vcf.gz)` and optional `filtered_indices`.
 */
process FILTER_CANOES_QUALITY {
    label 'bcftools'
    tag { vcfs instanceof Collection ? "${run_name}_${vcfs.size()}vcfs" : "${run_name}:${vcfs.name.tokenize('.')[0]}" }
    publishDir "${params.outdir}/${run_name}/filtered_vcfs", mode: params.get('publish_dir_mode', 'copy'), pattern: '*.vcf.gz*'

    input:
    tuple val(run_name), path(vcfs)

    output:
    tuple val(run_name), path('vcf_list.txt'), path('*.vcf.gz'), emit: filtered_data
    path('*.vcf.gz.tbi'), emit: filtered_indices, optional: true

    script:
    // Resolve active thresholds and embed a signature string so Nextflow -resume invalidates cache on profile changes
    def _nxf_profile = params.filter_profile
    def _p_q_some    = params.canoes_q_some_min
    def _p_min_size  = params.canoes_min_size
    def q_some_min   = (_p_q_some   != null) ? _p_q_some   : get_filter_threshold('canoes_q_some_min', 65)
    def min_size     = (_p_min_size != null) ? _p_min_size : get_filter_threshold('canoes_min_size', 500)
    def filter_sig   = "${_nxf_profile}|q_some=${q_some_min}|size=${min_size}"
    """
    #!/bin/bash
    set -euo pipefail
    # NXF_FILTER_SIGNATURE=${filter_sig}
    # Discover staged VCFs and track processed sample IDs to avoid duplicate outputs
    shopt -s nullglob
    > vcf_list.txt
    input_vcfs=( *.raw.*.vcf.gz *.vcf.gz *.vcf )
    declare -A seen_samples=()

    for vcf in "\${input_vcfs[@]}"; do
        # Skip non-files, tabix/CSI indices, and GATK interval VCFs
        [ -f "\$vcf" ] || continue
        [[ "\$vcf" =~ \\.(tbi|csi)\$ ]] && continue
        [[ "\$vcf" == *genotyped_intervals* ]] && continue
        # Strip caller and stage suffixes to recover a canonical sample identifier
        base=\$(basename "\$vcf" | sed -E 's/\\.(vcf|vcf\\.gz)\$//')
        base_clean=\$(echo "\$base" | sed -E 's/\\.(raw\\.)?(canoes|clamms|xhmm|cnvkit|gcnv|gatk-gcnv|dragen|exomedepth|svaba)(\\..*)?\$//I' | sed -E 's/_(CANOES|CLAMMS|XHMM|CNVKIT|GCNV|DRAGEN|EXOMEDEPTH|SVABA).*//I' | sed -E 's/(\\.(sorted|quality-normalised|normalised|quality-filtered|qs-filtered|filtered|raw|cnv|sv|annotated|genotyped_segments)|_output|_genotyped_segments)*\$//' | sed 's/\\.md\$//')
        if [[ -n "\${seen_samples[\$base_clean]:-}" ]]; then
            continue
        fi
        seen_samples["\$base_clean"]=1
        filtered_gz="\${base_clean}.quality-filtered.raw.canoes.cnv.vcf.gz"

        # Standardise the VCF sample column name on single-sample inputs for consistent downstream joins
        echo "\${base_clean}" > new_sample.txt
        n_samps=\$(bcftools query -l "\$vcf" | wc -l)
        if [ "\${n_samps}" -eq 1 ]; then
            bcftools reheader -s new_sample.txt "\$vcf" -o reheadered.vcf
        else
            cp "\$vcf" reheadered.vcf
        fi

        # Filter CANOES calls strictly on numeric Q_SOME >= ${q_some_min} and size >= ${min_size};
        # ensure INFO/SVTYPE is populated, drop records lacking INFO/END, and promote passing records to PASS.
        bcftools view -i "FMT/Q_SOME >= ${q_some_min}" reheadered.vcf \\
            | awk 'BEGIN{OFS="\\t"; has_svtype_hdr=0}
            /^##INFO=<ID=SVTYPE,/ { has_svtype_hdr=1; print; next }
            /^##/ { print; next }
            /^#CHROM/ {
                if (!has_svtype_hdr) print "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\\"Type of structural variant\\">";
                print; next
            }
            {
                if (\$7 == "." || \$7 == "LowQual" || \$7 == "LowQuality") \$7 = "PASS";
                svtype="CNV";
                if (\$5 == "<DEL>" || \$5 == "DEL") svtype="DEL";
                else if (\$5 == "<DUP>" || \$5 == "DUP") svtype="DUP";
                else {
                    split(\$10, format_values, ":");
                    gt_val = format_values[1];
                    if (gt_val == "1") svtype="DEL";
                    else if (gt_val == "2") svtype="DUP";
                }

                if (\$8 ~ /SVTYPE=/) {
                    sub(/SVTYPE=[^;]+/, "SVTYPE=" svtype, \$8);
                } else {
                    \$8 = \$8 ";SVTYPE=" svtype;
                }
                if (\$8 !~ /END=/) next;

                end_val = "";
                n_fields = split(\$8, info_fields, ";");
                for (i = 1; i <= n_fields; i++) {
                    if (info_fields[i] ~ /^END=/) {
                        split(info_fields[i], end_part, "=");
                        end_val = end_part[2];
                        break;
                    }
                }
                if (end_val != "" && end_val ~ /^[0-9]+\$/) {
                    len = (end_val + 0) - (\$2 + 0) + 1;
                    if (len < ${min_size}) next;
                }

                print;
            }' > temp_filtered.vcf

        # Coordinate-sort, BGZF-compress, tabix-index, register in manifest, and tidy temporary files
        bcftools sort temp_filtered.vcf -o "\${filtered_gz}" -O z
        tabix -f -p vcf "\${filtered_gz}"
        echo "\${filtered_gz}" >> vcf_list.txt
        rm -f temp_filtered.vcf reheadered.vcf new_sample.txt
    done
    """
}

/**
 * Filters raw CLAMMS CNV VCFs using mixture-model `FORMAT/Q_SOME` and SVTYPE-specific
 * boundary confidence (`FORMAT/Q_EXACT` with separate deletion and duplication thresholds),
 * safely handling multi-allelic ALT encodings and skipping uncalled reference records.
 * Emits: `filtered_data` tuple `(run_name, vcf_list.txt, *.vcf.gz)` and optional `filtered_indices`.
 */
process FILTER_CLAMMS_QUALITY {
    label 'bcftools'
    tag { vcfs instanceof Collection ? "${run_name}_${vcfs.size()}vcfs" : "${run_name}:${vcfs.name.tokenize('.')[0]}" }
    publishDir "${params.outdir}/${run_name}/filtered_vcfs", mode: params.get('publish_dir_mode', 'copy'), pattern: '*.vcf.gz*'

    input:
    tuple val(run_name), path(vcfs)

    output:
    tuple val(run_name), path('vcf_list.txt'), path('*.vcf.gz'), emit: filtered_data
    path('*.vcf.gz.tbi'), emit: filtered_indices, optional: true

    script:
    // Resolve CLAMMS profile thresholds and build cache-isolation signature
    def _nxf_profile = params.filter_profile
    def _p_q_some    = params.clamms_q_some_min
    def _p_q_del     = params.clamms_q_exact_del_min
    def _p_q_dup     = params.clamms_q_exact_dup_min
    def q_some_min   = (_p_q_some != null) ? _p_q_some : get_filter_threshold('clamms_q_some_min', 50)
    def q_del_min    = (_p_q_del  != null) ? _p_q_del  : get_filter_threshold('clamms_q_exact_del_min', 0.0)
    def q_dup_min    = (_p_q_dup  != null) ? _p_q_dup  : get_filter_threshold('clamms_q_exact_dup_min', -0.5)
    def filter_sig   = "${_nxf_profile}|q_some=${q_some_min}|q_del=${q_del_min}|q_dup=${q_dup_min}"
    """
    #!/bin/bash
    set -euo pipefail
    # NXF_FILTER_SIGNATURE=${filter_sig}
    # Discover staged VCFs and deduplicate by cleaned sample ID
    shopt -s nullglob
    > vcf_list.txt
    input_vcfs=( *.raw.*.vcf.gz *.vcf.gz *.vcf )
    declare -A seen_samples=()

    for vcf in "\${input_vcfs[@]}"; do
        [ -f "\$vcf" ] || continue
        [[ "\$vcf" =~ \\.(tbi|csi)\$ ]] && continue
        [[ "\$vcf" == *genotyped_intervals* ]] && continue
        # Recover clean sample ID by stripping caller and pipeline stage suffixes
        base=\$(basename "\$vcf" | sed -E 's/\\.(vcf|vcf\\.gz)\$//')
        base_clean=\$(echo "\$base" | sed -E 's/\\.(raw\\.)?(canoes|clamms|xhmm|cnvkit|gcnv|gatk-gcnv|dragen|exomedepth|svaba)(\\..*)?\$//I' | sed -E 's/_(CANOES|CLAMMS|XHMM|CNVKIT|GCNV|DRAGEN|EXOMEDEPTH|SVABA).*//I' | sed -E 's/(\\.(sorted|quality-normalised|normalised|quality-filtered|qs-filtered|filtered|raw|cnv|sv|annotated|genotyped_segments)|_output|_genotyped_segments)*\$//' | sed 's/\\.md\$//')
        if [[ -n "\${seen_samples[\$base_clean]:-}" ]]; then
            continue
        fi
        seen_samples["\$base_clean"]=1
        filtered_gz="\${base_clean}.quality-filtered.raw.clamms.cnv.vcf.gz"

        # Normalise single-sample VCF header name to the cleaned sample ID
        echo "\${base_clean}" > new_sample.txt
        n_samps=\$(bcftools query -l "\$vcf" | wc -l)
        if [ "\${n_samps}" -eq 1 ]; then
            bcftools reheader -s new_sample.txt "\$vcf" -o reheadered.vcf
        else
            cp "\$vcf" reheadered.vcf
        fi

        # Filter CLAMMS calls strictly on numeric Q_SOME and SVTYPE-aware Q_EXACT (multi-allelic safe);
        # reject uncalled/reference genotypes and enforce valid INFO/END plus standardised INFO/SVTYPE.
        bcftools view reheadered.vcf \\
            | awk 'BEGIN{OFS="\\t"; has_svtype_hdr=0}
            /^##INFO=<ID=SVTYPE,/ { has_svtype_hdr=1; print; next }
            /^##/ { print; next }
            /^#CHROM/ {
                if (!has_svtype_hdr) print "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\\"Type of structural variant\\">";
                print; next
            }
            {
                split(\$9, fmt_keys, ":");
                gt_idx=0; qs_idx=0; qe_idx=0;
                for (i=1; i<=length(fmt_keys); i++) {
                    if (fmt_keys[i] == "GT") gt_idx = i;
                    else if (fmt_keys[i] == "Q_SOME") qs_idx = i;
                    else if (fmt_keys[i] == "Q_EXACT") qe_idx = i;
                }
                split(\$10, fmt_vals, ":");
                gt = (gt_idx > 0) ? fmt_vals[gt_idx] : ".";
                if (gt == "." || gt == "./." || gt == "0" || gt == "0/0" || gt == "0|0") next;

                n_alts = split(\$5, alt_arr, ",");
                svtype = "CNV";
                if (n_alts == 1) {
                    if (\$5 == "<DEL>" || \$5 == "DEL") svtype = "DEL";
                    else if (\$5 == "<DUP>" || \$5 == "DUP") svtype = "DUP";
                } else {
                    if (gt ~ /(^|[\\/|])2(\$|[\\/|])/) svtype = (alt_arr[2] ~ /DUP/) ? "DUP" : ((alt_arr[2] ~ /DEL/) ? "DEL" : "DUP");
                    else if (gt ~ /(^|[\\/|])1(\$|[\\/|])/) svtype = (alt_arr[1] ~ /DEL/) ? "DEL" : ((alt_arr[1] ~ /DUP/) ? "DUP" : "DEL");
                }

                qs_str = (qs_idx > 0) ? fmt_vals[qs_idx] : ".";
                qe_str = (qe_idx > 0) ? fmt_vals[qe_idx] : ".";
                if (qs_str !~ /^-?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?\$/) next;
                if ((qs_str + 0) < ${q_some_min}) next;

                min_qe = (svtype == "DEL") ? ${q_del_min} : ${q_dup_min};
                if (qe_str !~ /^-?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?\$/) next;
                if ((qe_str + 0) < min_qe) next;

                if (\$7 == "." || \$7 == "LowQual" || \$7 == "LowQuality") \$7 = "PASS";
                if (\$8 ~ /SVTYPE=/) {
                    sub(/SVTYPE=[^;]+/, "SVTYPE=" svtype, \$8);
                } else {
                    \$8 = \$8 ";SVTYPE=" svtype;
                }
                if (\$8 !~ /END=/) next;
                print;
            }' > temp_filtered.vcf

        # Coordinate-sort, BGZF-compress, tabix-index, and clean up temporary working files
        bcftools sort temp_filtered.vcf -o "\${filtered_gz}" -O z
        tabix -f -p vcf "\${filtered_gz}"
        echo "\${filtered_gz}" >> vcf_list.txt
        rm -f temp_filtered.vcf reheadered.vcf new_sample.txt
    done
    """
}

/**
 * Filters raw XHMM CNV VCFs using `FORMAT/SQ`, `FORMAT/NDQ`, `FORMAT/EQ`, and minimum length
 * (`xhmm_min_size`). Supports both VCFv4.2 single-element `SQ`/`EQ` and legacy two-element
 * multi-allelic encodings so deletions and duplications are evaluated on the called allele.
 * Emits: `filtered_data` tuple `(run_name, vcf_list.txt, *.vcf.gz)` and optional `filtered_indices`.
 */
process FILTER_XHMM_QUALITY {
    label 'bcftools'
    tag { vcfs instanceof Collection ? "${run_name}_${vcfs.size()}vcfs" : "${run_name}:${vcfs.name.tokenize('.')[0]}" }
    publishDir "${params.outdir}/${run_name}/filtered_vcfs", mode: params.get('publish_dir_mode', 'copy'), pattern: '*.vcf.gz*'

    input:
    tuple val(run_name), path(vcfs)

    output:
    tuple val(run_name), path('vcf_list.txt'), path('*.vcf.gz'), emit: filtered_data
    path('*.vcf.gz.tbi'), emit: filtered_indices, optional: true

    script:
    // Resolve XHMM profile thresholds and build cache-isolation signature
    def _nxf_profile = params.filter_profile
    def _p_sq        = params.xhmm_sq_min
    def _p_ndq       = params.xhmm_ndq_min
    def _p_eq        = params.xhmm_eq_min
    def _p_size      = params.xhmm_min_size
    def sq_min       = (_p_sq   != null) ? _p_sq   : get_filter_threshold('xhmm_sq_min', 50)
    def ndq_min      = (_p_ndq  != null) ? _p_ndq  : get_filter_threshold('xhmm_ndq_min', 30)
    def eq_min       = (_p_eq   != null) ? _p_eq   : get_filter_threshold('xhmm_eq_min', 30)
    def min_size     = (_p_size != null) ? _p_size : get_filter_threshold('xhmm_min_size', 500)
    def filter_sig   = "${_nxf_profile}|sq=${sq_min}|ndq=${ndq_min}|eq=${eq_min}|size=${min_size}"
    """
    #!/bin/bash
    set -euo pipefail
    # NXF_FILTER_SIGNATURE=${filter_sig}
    # Discover staged VCFs and deduplicate by cleaned sample ID
    shopt -s nullglob
    > vcf_list.txt
    input_vcfs=( *.raw.*.vcf.gz *.vcf.gz *.vcf )
    declare -A seen_samples=()

    for vcf in "\${input_vcfs[@]}"; do
        [ -f "\$vcf" ] || continue
        [[ "\$vcf" =~ \\.(tbi|csi)\$ ]] && continue
        [[ "\$vcf" == *genotyped_intervals* ]] && continue
        # Recover clean sample ID by stripping caller and stage suffixes
        base=\$(basename "\$vcf" | sed -E 's/\\.(vcf|vcf\\.gz)\$//')
        base_clean=\$(echo "\$base" | sed -E 's/\\.(raw\\.)?(canoes|clamms|xhmm|cnvkit|gcnv|gatk-gcnv|dragen|exomedepth|svaba)(\\..*)?\$//I' | sed -E 's/_(CANOES|CLAMMS|XHMM|CNVKIT|GCNV|DRAGEN|EXOMEDEPTH|SVABA).*//I' | sed -E 's/(\\.(sorted|quality-normalised|normalised|quality-filtered|qs-filtered|filtered|raw|cnv|sv|annotated|genotyped_segments)|_output|_genotyped_segments)*\$//' | sed 's/\\.md\$//')
        if [[ -n "\${seen_samples[\$base_clean]:-}" ]]; then
            continue
        fi
        seen_samples["\$base_clean"]=1
        filtered_gz="\${base_clean}.quality-filtered.raw.xhmm.cnv.vcf.gz"

        # Normalise single-sample VCF header name to the cleaned sample ID
        echo "\${base_clean}" > new_sample.txt
        n_samps=\$(bcftools query -l "\$vcf" | wc -l)
        if [ "\${n_samps}" -eq 1 ]; then
            bcftools reheader -s new_sample.txt "\$vcf" -o reheadered.vcf
        else
            cp "\$vcf" reheadered.vcf
        fi

        # Atomic XHMM Contract: handles BOTH VCF-4.2 compliant 1-element SQ/EQ (single-ALT <DEL>/<DUP>)
        # AND legacy 2-element SQ/EQ (multi-allelic <DEL>,<DUP> or unsliced single-ALT <DUP>),
        # enforcing SQ, NDQ, EQ, and min_size uniformly on ALL branches.
        bcftools view reheadered.vcf \\
            | awk 'BEGIN{OFS="\\t"; has_svtype_hdr=0}
            /^##INFO=<ID=SVTYPE,/ { has_svtype_hdr=1; print; next }
            /^##/ { print; next }
            /^#CHROM/ {
                if (!has_svtype_hdr) print "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\\"Type of structural variant\\">";
                print; next
            }
            {
                split(\$9, fmt_keys, ":");
                gt_idx=0; sq_idx=0; ndq_idx=0; eq_idx=0;
                for (i=1; i<=length(fmt_keys); i++) {
                    if (fmt_keys[i] == "GT") gt_idx = i;
                    else if (fmt_keys[i] == "SQ") sq_idx = i;
                    else if (fmt_keys[i] == "NDQ") ndq_idx = i;
                    else if (fmt_keys[i] == "EQ") eq_idx = i;
                }
                split(\$10, fmt_vals, ":");
                gt = (gt_idx > 0) ? fmt_vals[gt_idx] : ".";
                if (gt == "." || gt == "./." || gt == "0" || gt == "0/0" || gt == "0|0") next;

                n_alts = split(\$5, alt_arr, ",");
                svtype = "CNV";
                allele_idx = 1;
                if (n_alts == 1) {
                    if (\$5 == "<DEL>" || \$5 == "DEL") { svtype = "DEL"; allele_idx = 1; }
                    else if (\$5 == "<DUP>" || \$5 == "DUP") { svtype = "DUP"; allele_idx = 1; }
                } else {
                    if (gt ~ /(^|[\\/|])2(\$|[\\/|])/) {
                        allele_idx = 2;
                        svtype = (alt_arr[2] ~ /DUP/) ? "DUP" : ((alt_arr[2] ~ /DEL/) ? "DEL" : "DUP");
                    } else if (gt ~ /(^|[\\/|])1(\$|[\\/|])/) {
                        allele_idx = 1;
                        svtype = (alt_arr[1] ~ /DEL/) ? "DEL" : ((alt_arr[1] ~ /DUP/) ? "DUP" : "DEL");
                    }
                }
                is_dup_single = (n_alts == 1 && svtype == "DUP");

                # Extract called-allele SQ (1-element compliant OR 2-element legacy)
                sq_str = ".";
                if (sq_idx > 0 && fmt_vals[sq_idx] != "" && fmt_vals[sq_idx] != ".") {
                    n_sq = split(fmt_vals[sq_idx], sq_arr, ",");
                    if (n_sq == 1) sq_str = sq_arr[1];
                    else if (is_dup_single && n_sq >= 2) sq_str = sq_arr[2];
                    else if (allele_idx <= n_sq) sq_str = sq_arr[allele_idx];
                    else sq_str = sq_arr[1];
                }
                if (sq_str !~ /^-?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?\$/) next;
                if ((sq_str + 0) < ${sq_min}) next;

                # Enforce NDQ uniformly on all branches (pass if tag missing or ".", reject if numeric < ndq_min)
                if (ndq_idx > 0 && fmt_vals[ndq_idx] != "" && fmt_vals[ndq_idx] != ".") {
                    if (fmt_vals[ndq_idx] ~ /^-?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?\$/ && (fmt_vals[ndq_idx] + 0) < ${ndq_min}) next;
                }

                # Enforce EQ uniformly on all branches for the called allele
                if (eq_idx > 0 && fmt_vals[eq_idx] != "" && fmt_vals[eq_idx] != ".") {
                    n_eq = split(fmt_vals[eq_idx], eq_arr, ",");
                    if (n_eq == 1) eq_str = eq_arr[1];
                    else if (is_dup_single && n_eq >= 2) eq_str = eq_arr[2];
                    else if (allele_idx <= n_eq) eq_str = eq_arr[allele_idx];
                    else eq_str = eq_arr[1];
                    if (eq_str ~ /^-?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?\$/ && (eq_str + 0) < ${eq_min}) next;
                }

                if (\$8 ~ /SVTYPE=/) {
                    sub(/SVTYPE=[^;]+/, "SVTYPE=" svtype, \$8);
                } else {
                    \$8 = \$8 ";SVTYPE=" svtype;
                }
                if (\$8 !~ /END=/) next;

                end_val = "";
                n_fields = split(\$8, info_fields, ";");
                for (i = 1; i <= n_fields; i++) {
                    if (info_fields[i] ~ /^END=/) {
                        split(info_fields[i], end_part, "=");
                        end_val = end_part[2];
                        break;
                    }
                }
                if (end_val != "" && end_val ~ /^[0-9]+\$/) {
                    len = (end_val + 0) - (\$2 + 0) + 1;
                    if (len < ${min_size}) next;
                }

                print;
            }' > temp_filtered.vcf

        # Coordinate-sort, BGZF-compress, tabix-index, and clean up temporary working files
        bcftools sort temp_filtered.vcf -o "\${filtered_gz}" -O z
        tabix -f -p vcf "\${filtered_gz}"
        echo "\${filtered_gz}" >> vcf_list.txt
        rm -f temp_filtered.vcf reheadered.vcf new_sample.txt
    done
    """
}

/**
 * Filters raw CNVkit segment VCFs on `PASS`/`.` status, minimum segment span (`cnvkit_min_size`),
 * minimum supporting probe count (`INFO/PROBES >= cnvkit_min_probes`, rejecting zero-probe artefacts),
 * and minimum absolute log2 depth ratio (`|INFO/FOLD_CHANGE_LOG| >= cnvkit_abs_log2_min`).
 * Emits: `filtered_data` tuple `(run_name, vcf_list.txt, *.vcf.gz)` and optional `filtered_indices`.
 */
process FILTER_CNVKIT_QUALITY {
    label 'bcftools'
    tag { vcfs instanceof Collection ? "${run_name}_${vcfs.size()}vcfs" : "${run_name}:${vcfs.name.tokenize('.')[0]}" }
    publishDir "${params.outdir}/${run_name}/filtered_vcfs", mode: params.get('publish_dir_mode', 'copy'), pattern: '*.vcf.gz*'

    input:
    tuple val(run_name), path(vcfs)

    output:
    tuple val(run_name), path('vcf_list.txt'), path('*.vcf.gz'), emit: filtered_data
    path('*.vcf.gz.tbi'), emit: filtered_indices, optional: true

    script:
    // Resolve CNVkit profile thresholds and build cache-isolation signature
    def _nxf_profile = params.filter_profile
    def _p_size      = params.cnvkit_min_size
    def _p_probes    = params.cnvkit_min_probes
    def _p_abs_log2  = params.cnvkit_abs_log2_min
    def min_size     = (_p_size     != null) ? _p_size     : get_filter_threshold('cnvkit_min_size', 5000)
    def min_probes   = (_p_probes   != null) ? _p_probes   : get_filter_threshold('cnvkit_min_probes', 3)
    def abs_log2_min = (_p_abs_log2 != null) ? _p_abs_log2 : get_filter_threshold('cnvkit_abs_log2_min', 0.45)
    def filter_sig   = "${_nxf_profile}|size=${min_size}|probes=${min_probes}|abs_log2=${abs_log2_min}"
    """
    #!/bin/bash
    set -euo pipefail
    # NXF_FILTER_SIGNATURE=${filter_sig}
    # Discover staged VCFs and deduplicate by cleaned sample ID
    shopt -s nullglob
    > vcf_list.txt
    input_vcfs=( *.raw.*.vcf.gz *.vcf.gz *.vcf )
    declare -A seen_samples=()

    for vcf in "\${input_vcfs[@]}"; do
        [ -f "\$vcf" ] || continue
        [[ "\$vcf" =~ \\.(tbi|csi)\$ ]] && continue
        [[ "\$vcf" == *genotyped_intervals* ]] && continue
        # Recover clean sample ID by stripping caller and stage suffixes
        base=\$(basename "\$vcf" | sed -E 's/\\.(vcf|vcf\\.gz)\$//')
        base_clean=\$(echo "\$base" | sed -E 's/\\.(raw\\.)?(canoes|clamms|xhmm|cnvkit|gcnv|gatk-gcnv|dragen|exomedepth|svaba)(\\..*)?\$//I' | sed -E 's/_(CANOES|CLAMMS|XHMM|CNVKIT|GCNV|DRAGEN|EXOMEDEPTH|SVABA).*//I' | sed -E 's/(\\.(sorted|quality-normalised|normalised|quality-filtered|qs-filtered|filtered|raw|cnv|sv|annotated|genotyped_segments)|_output|_genotyped_segments)*\$//' | sed 's/\\.md\$//')
        if [[ -n "\${seen_samples[\$base_clean]:-}" ]]; then
            continue
        fi
        seen_samples["\$base_clean"]=1
        filtered_gz="\${base_clean}.quality-filtered.raw.cnvkit.cnv.vcf.gz"

        # Normalise single-sample VCF header name to the cleaned sample ID
        echo "\${base_clean}" > new_sample.txt
        n_samps=\$(bcftools query -l "\$vcf" | wc -l)
        if [ "\${n_samps}" -eq 1 ]; then
            bcftools reheader -s new_sample.txt "\$vcf" -o reheadered.vcf
        else
            cp "\$vcf" reheadered.vcf
        fi

        # Keep PASS/unfiltered CNVkit records, then gate on length, PROBES count, and |FOLD_CHANGE_LOG|
        bcftools view -i 'FILTER="PASS" || FILTER="."' reheadered.vcf \\
            | awk 'BEGIN{OFS="\\t"; has_svtype_hdr=0}
            /^##INFO=<ID=SVTYPE,/ { has_svtype_hdr=1; print; next }
            /^##/ { print; next }
            /^#CHROM/ {
                if (!has_svtype_hdr) print "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\\"Type of structural variant\\">";
                print; next
            }
            {
                svtype="CNV";
                if (\$5 == "<DEL>" || \$5 == "DEL" || \$5 ~ /DEL/) svtype="DEL";
                else if (\$5 == "<DUP>" || \$5 == "DUP" || \$5 ~ /DUP/) svtype="DUP";
                if (\$8 ~ /SVTYPE=/) {
                    sub(/SVTYPE=[^;]+/, "SVTYPE=" svtype, \$8);
                } else {
                    \$8 = \$8 ";SVTYPE=" svtype;
                }
                if (\$8 !~ /END=/) next;

                end_val = "";
                has_probes = 0;
                probes_val = 0;
                has_log2 = 0;
                abs_log2 = 0;
                n_fields = split(\$8, info_fields, ";");
                for (i = 1; i <= n_fields; i++) {
                    if (info_fields[i] ~ /^END=/) {
                        split(info_fields[i], end_part, "=");
                        end_val = end_part[2];
                    } else if (info_fields[i] ~ /^PROBES=/) {
                        split(info_fields[i], probe_part, "=");
                        if (probe_part[2] ~ /^[0-9]+\$/) {
                            probes_val = probe_part[2] + 0;
                            has_probes = 1;
                        }
                    } else if (info_fields[i] ~ /^FOLD_CHANGE_LOG=/) {
                        split(info_fields[i], l2_part, "=");
                        if (l2_part[2] ~ /^-?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?\$/) {
                            l2_val = l2_part[2] + 0;
                            abs_log2 = (l2_val < 0 ? -l2_val : l2_val);
                            has_log2 = 1;
                        }
                    }
                }
                if (end_val != "" && end_val ~ /^[0-9]+\$/) {
                    len = (end_val + 0) - (\$2 + 0) + 1;
                    if (len < ${min_size}) next;
                }
                # Enforce min_probes including PROBES=0 (catches zero-probe noise calls)
                if (has_probes && probes_val < ${min_probes}) next;
                # Enforce |FOLD_CHANGE_LOG| >= abs_log2_min (blocks low-amplitude off-target FP segments)
                if (${abs_log2_min} > 0 && has_log2 && abs_log2 < ${abs_log2_min}) next;

                print;
            }' > temp_filtered.vcf

        # Coordinate-sort, BGZF-compress, tabix-index, and tidy temporary working files
        bcftools sort temp_filtered.vcf -o "\${filtered_gz}" -O z
        tabix -f -p vcf "\${filtered_gz}"
        echo "\${filtered_gz}" >> vcf_list.txt
        rm -f temp_filtered.vcf reheadered.vcf new_sample.txt
    done
    """
}

/**
 * Filters raw GATK-gCNV segment VCFs against exome capture targets (with `--targets-overlap 1`
 * to handle padded interval starts), asymmetric DEL/DUP `FORMAT/QS` thresholds, and a stricter
 * single-interval (`NP < 2`) quality floor, while converting haploid GATK `GT` values into
 * copy-number-consistent diploid genotypes (`0/1` vs `1/1`).
 * Emits: `filtered_data` tuple `(run_name, vcf_list.txt, *.vcf.gz)` and optional `filtered_indices`.
 */
process FILTER_GCNV_QUALITY {
    label 'bcftools'
    tag { vcfs instanceof Collection ? "${run_name}_${vcfs.size()}vcfs" : "${run_name}:${vcfs.name.tokenize('.')[0]}" }
    publishDir "${params.outdir}/${run_name}/filtered_vcfs", mode: params.get('publish_dir_mode', 'copy'), pattern: '*.vcf.gz*'

    input:
    tuple val(run_name), path(vcfs)
    path probes_bed

    output:
    tuple val(run_name), path('vcf_list.txt'), path('*.vcf.gz'), emit: filtered_data
    path('*.vcf.gz.tbi'), emit: filtered_indices, optional: true

    script:
    // Resolve GATK-gCNV profile thresholds and build cache-isolation signature
    def _nxf_profile = params.filter_profile
    def _p_qs_del    = params.gcnv_qs_del_min
    def _p_qs_dup    = params.gcnv_qs_dup_min
    def _p_single_qs = params.gcnv_single_interval_qs_min
    def qs_del_min    = (_p_qs_del    != null) ? _p_qs_del    : get_filter_threshold('gcnv_qs_del_min', 100)
    def qs_dup_min    = (_p_qs_dup    != null) ? _p_qs_dup    : get_filter_threshold('gcnv_qs_dup_min', 50)
    def single_int_qs = (_p_single_qs != null) ? _p_single_qs : get_filter_threshold('gcnv_single_interval_qs_min', 100)
    def filter_sig    = "${_nxf_profile}|qs_del=${qs_del_min}|qs_dup=${qs_dup_min}|single_qs=${single_int_qs}"
    """
    #!/bin/bash
    set -euo pipefail
    # NXF_FILTER_SIGNATURE=${filter_sig}
    # Discover staged VCFs and deduplicate by cleaned sample ID
    shopt -s nullglob
    > vcf_list.txt
    input_vcfs=( *.raw.*.vcf.gz *.vcf.gz *.vcf )
    declare -A seen_samples=()

    # Pre-normalise probes BED once per contig-naming style outside the per-VCF loop
    awk 'BEGIN{FS=OFS="\\t"} !/^#/ && !/^track/ && !/^browser/ && NF>=3 {
        c=\$1;
        if (c !~ /^chr/) c="chr" c;
        print c, \$2, \$3;
    }' "${probes_bed}" > probes_norm_chr.bed
    awk 'BEGIN{FS=OFS="\\t"} !/^#/ && !/^track/ && !/^browser/ && NF>=3 {
        c=\$1;
        sub(/^chr/, "", c);
        print c, \$2, \$3;
    }' "${probes_bed}" > probes_norm_nochr.bed

    for vcf in "\${input_vcfs[@]}"; do
        # Skip non-files, index files, per-interval VCFs, and already-filtered outputs
        [ -f "\$vcf" ] || continue
        [[ "\$vcf" =~ \\.(tbi|csi)\$ ]] && continue
        [[ "\$vcf" == *genotyped_intervals* ]] && continue
        [[ "\$vcf" == *.quality-filtered.* ]] && continue
        base=\$(basename "\$vcf" | sed -E 's/\\.(vcf|vcf\\.gz)\$//')
        base_clean=\$(echo "\$base" | sed -E 's/\\.(raw\\.)?(canoes|clamms|xhmm|cnvkit|gcnv|gatk-gcnv|dragen|exomedepth|svaba)(\\..*)?\$//I' | sed -E 's/_(CANOES|CLAMMS|XHMM|CNVKIT|GCNV|DRAGEN|EXOMEDEPTH|SVABA).*//I' | sed -E 's/(\\.(sorted|quality-normalised|normalised|quality-filtered|qs-filtered|filtered|raw|cnv|sv|annotated|genotyped_segments)|_output|_genotyped_segments)*\$//' | sed 's/\\.md\$//')
        if [[ -n "\${seen_samples[\$base_clean]:-}" ]]; then
            continue
        fi
        seen_samples["\$base_clean"]=1
        filtered_gz="\${base_clean}.quality-filtered.raw.gatk-gcnv.cnv.vcf.gz"

        # Normalise single-sample VCF header name to the cleaned sample ID
        echo "\${base_clean}" > new_sample.txt
        n_samps=\$(bcftools query -l "\$vcf" | wc -l)
        if [ "\${n_samps}" -eq 1 ]; then
            bcftools reheader -s new_sample.txt "\$vcf" -o reheadered.vcf
        else
            cp "\$vcf" reheadered.vcf
        fi

        # Select pre-normalised probes BED matching VCF chr-prefix so GRCh37/GRCh38 prefix mismatches never drop 100% of calls
        vcf_has_chr=\$(bcftools view -h reheadered.vcf | grep -c '^##contig=<ID=chr' || true)
        ln -sf "\$([ "\${vcf_has_chr}" -gt 0 ] && echo probes_norm_chr.bed || echo probes_norm_nochr.bed)" probes_norm.bed

        # Use --targets-overlap 1 so symbolic <DEL>/<DUP> records whose padded POS sits
        # 250 bp upstream of the first capture bait are matched by full [POS, INFO/END]
        # interval overlap rather than point POS overlap (fixes 99.5%-99.95% GATK-gCNV loss).
        bcftools view -T probes_norm.bed --targets-overlap 1 -i '((ALT~"<DEL>" || ALT="DEL") && (FMT/QS>='"${qs_del_min}"' || QUAL>='"${qs_del_min}"')) || ((ALT~"<DUP>" || ALT="DUP") && (FMT/QS>='"${qs_dup_min}"' || QUAL>='"${qs_dup_min}"'))' reheadered.vcf \\
            | awk 'BEGIN{OFS="\\t"; has_svtype_hdr=0}
            /^##INFO=<ID=SVTYPE,/ { has_svtype_hdr=1; print; next }
            /^##/ { print; next }
            /^#CHROM/ {
                if (!has_svtype_hdr) print "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\\"Type of structural variant\\">";
                print; next
            }
            {
                split(\$9, format_keys, ":");
                np_idx = 0; qs_idx = 0; cn_idx = 0;
                for (i=1; i<=length(format_keys); i++) {
                    if (format_keys[i] == "NP") np_idx = i;
                    else if (format_keys[i] == "QS") qs_idx = i;
                    else if (format_keys[i] == "CN") cn_idx = i;
                }

                split(\$10, fields, ":");
                # Compare numeric FORMAT/QS (fallback QUAL column) for NP==1 gate; never compare "." < number!
                qs_val = -1;
                if (qs_idx > 0 && fields[qs_idx] ~ /^-?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?\$/) {
                    qs_val = fields[qs_idx] + 0;
                } else if (\$6 ~ /^-?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?\$/) {
                    qs_val = \$6 + 0;
                }
                if (np_idx > 0 && fields[np_idx] ~ /^[0-9]+\$/) {
                    np = fields[np_idx] + 0;
                    if (np < 2 && qs_val < ${single_int_qs}) next;
                }

                svtype="CNV";
                if (\$5 == "<DEL>" || \$5 == "DEL") svtype="DEL";
                else if (\$5 == "<DUP>" || \$5 == "DUP") svtype="DUP";
                if (\$8 ~ /SVTYPE=/) {
                    sub(/SVTYPE=[^;]+/, "SVTYPE=" svtype, \$8);
                } else {
                    \$8 = \$8 ";SVTYPE=" svtype;
                }
                if (\$8 !~ /END=/) next;

                # Derive biologically accurate diploid GT from CN rather than blind gt "/" gt
                gt = fields[1];
                if (gt !~ /[\\/|]/) {
                    if (gt == "." || gt == "") {
                        fields[1] = "./.";
                    } else if (gt == "0") {
                        fields[1] = "0/0";
                    } else {
                        cn_str = (cn_idx > 0) ? fields[cn_idx] : ".";
                        if (cn_str ~ /^[0-9]+\$/) {
                            cn_num = cn_str + 0;
                            if (cn_num == 0 || cn_num >= 4) fields[1] = "1/1";
                            else fields[1] = "0/1";
                        } else {
                            fields[1] = "0/1";
                        }
                    }
                    s = fields[1];
                    for (i=2; i<=length(fields); i++) {
                        s = s ":" fields[i];
                    }
                    \$10 = s;
                }
                print;
            }' > temp_filtered.vcf

        # Coordinate-sort, BGZF-compress, tabix-index, and clean up temporary working files
        bcftools sort temp_filtered.vcf -o "\${filtered_gz}" -O z
        tabix -f -p vcf "\${filtered_gz}"
        echo "\${filtered_gz}" >> vcf_list.txt
        rm -f temp_filtered.vcf reheadered.vcf new_sample.txt
    done
    """
}

/**
 * Filters raw Illumina DRAGEN Germline CNV VCFs by `QUAL >= dragen_qual_min`, target bin count
 * (`FORMAT/BC >= dragen_min_bc`), and span (`dragen_min_size`). Permits only soft-threshold
 * `FILTER` tokens (`PASS`, `.`, `cnvLength`, `cnvQual`, `cnvBinCount`) so active profiles can
 * override DRAGEN defaults without admitting true technical failure flags.
 * Emits: `filtered_data` tuple `(run_name, vcf_list.txt, *.vcf.gz)` and optional `filtered_indices`.
 */
process FILTER_DRAGEN_QUALITY {
    label 'bcftools'
    tag { vcfs instanceof Collection ? "${run_name}_${vcfs.size()}vcfs" : "${run_name}:${vcfs.name.tokenize('.')[0]}" }
    publishDir "${params.outdir}/${run_name}/filtered_vcfs", mode: params.get('publish_dir_mode', 'copy'), pattern: '*.vcf.gz*'

    input:
    tuple val(run_name), path(vcfs)

    output:
    tuple val(run_name), path('vcf_list.txt'), path('*.vcf.gz'), emit: filtered_data
    path('*.vcf.gz.tbi'), emit: filtered_indices, optional: true

    script:
    // Resolve DRAGEN CNV profile thresholds and build cache-isolation signature
    def _nxf_profile = params.filter_profile
    def _p_qual      = params.dragen_qual_min
    def _p_bc        = params.dragen_min_bc
    def _p_size      = params.dragen_min_size
    def qual_min     = (_p_qual != null) ? _p_qual : get_filter_threshold('dragen_qual_min', 30)
    def min_bc       = (_p_bc   != null) ? _p_bc   : get_filter_threshold('dragen_min_bc', 2)
    def min_size     = (_p_size != null) ? _p_size : get_filter_threshold('dragen_min_size', 5000)
    def filter_sig   = "${_nxf_profile}|qual=${qual_min}|bc=${min_bc}|size=${min_size}"
    """
    #!/bin/bash
    set -euo pipefail
    # NXF_FILTER_SIGNATURE=${filter_sig}
    # Discover staged VCFs and deduplicate by cleaned sample ID
    shopt -s nullglob
    > vcf_list.txt
    input_vcfs=( *.raw.*.vcf.gz *.vcf.gz *.vcf )
    declare -A seen_samples=()

    for vcf in "\${input_vcfs[@]}"; do
        [ -f "\$vcf" ] || continue
        [[ "\$vcf" =~ \\.(tbi|csi)\$ ]] && continue
        [[ "\$vcf" == *genotyped_intervals* ]] && continue
        # Recover clean sample ID by stripping caller and stage suffixes
        base=\$(basename "\$vcf" | sed -E 's/\\.(vcf|vcf\\.gz)\$//')
        base_clean=\$(echo "\$base" | sed -E 's/\\.(raw\\.)?(canoes|clamms|xhmm|cnvkit|gcnv|gatk-gcnv|dragen|exomedepth|svaba)(\\..*)?\$//I' | sed -E 's/_(CANOES|CLAMMS|XHMM|CNVKIT|GCNV|DRAGEN|EXOMEDEPTH|SVABA).*//I' | sed -E 's/(\\.(sorted|quality-normalised|normalised|quality-filtered|qs-filtered|filtered|raw|cnv|sv|annotated|genotyped_segments)|_output|_genotyped_segments)*\$//' | sed 's/\\.md\$//')
        if [[ -n "\${seen_samples[\$base_clean]:-}" ]]; then
            continue
        fi
        seen_samples["\$base_clean"]=1
        filtered_gz="\${base_clean}.quality-filtered.raw.dragen.cnv.vcf.gz"

        # Normalise single-sample VCF header name to the cleaned sample ID
        echo "\${base_clean}" > new_sample.txt
        n_samps=\$(bcftools query -l "\$vcf" | wc -l)
        if [ "\${n_samps}" -eq 1 ]; then
            bcftools reheader -s new_sample.txt "\$vcf" -o reheadered.vcf
        else
            cp "\$vcf" reheadered.vcf
        fi

        # Allow PASS, '.', cnvLength, cnvQual, and cnvBinCount strictly as a token subset so balanced/max_sensitivity
        # thresholds (2-5 kb, QUAL >= 20, BC >= 1/2) are honoured without leaking true technical failure flags.
        bcftools view reheadered.vcf \\
            | awk 'BEGIN{OFS="\\t"; has_svtype_hdr=0}
            /^##INFO=<ID=SVTYPE,/ { has_svtype_hdr=1; print; next }
            /^##/ { print; next }
            /^#CHROM/ {
                if (!has_svtype_hdr) print "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\\"Type of structural variant\\">";
                print; next
            }
            {
                # Strict subset check on FILTER tokens
                n_ft = split(\$7, ft_arr, ";");
                filt_ok = 1;
                for (i=1; i<=n_ft; i++) {
                    tok = ft_arr[i];
                    if (tok != "PASS" && tok != "." && tok != "cnvLength" && tok != "cnvQual" && tok != "cnvBinCount") {
                        filt_ok = 0;
                        break;
                    }
                }
                if (!filt_ok) next;

                # Require numeric QUAL >= qual_min
                if (\$6 !~ /^-?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?\$/) next;
                if ((\$6 + 0) < ${qual_min}) next;

                # Enforce FORMAT/BC >= min_bc when numeric BC is present
                split(\$9, fmt_keys, ":");
                bc_idx = 0;
                for (i=1; i<=length(fmt_keys); i++) {
                    if (fmt_keys[i] == "BC") { bc_idx = i; break; }
                }
                if (bc_idx > 0) {
                    split(\$10, fmt_vals, ":");
                    bc_str = fmt_vals[bc_idx];
                    if (bc_str ~ /^[0-9]+(\\.[0-9]+)?\$/ && (bc_str + 0) < ${min_bc}) next;
                }

                svtype="CNV";
                if (\$5 == "<DEL>" || \$5 == "DEL") svtype="DEL";
                else if (\$5 == "<DUP>" || \$5 == "DUP") svtype="DUP";
                if (\$8 ~ /SVTYPE=/) {
                    sub(/SVTYPE=[^;]+/, "SVTYPE=" svtype, \$8);
                } else {
                    \$8 = \$8 ";SVTYPE=" svtype;
                }
                if (\$8 !~ /END=/) next;

                end_val = "";
                n_fields = split(\$8, info_fields, ";");
                for (i = 1; i <= n_fields; i++) {
                    if (info_fields[i] ~ /^END=/) {
                        split(info_fields[i], end_part, "=");
                        end_val = end_part[2];
                        break;
                    }
                }
                if (end_val != "" && end_val ~ /^[0-9]+\$/) {
                    len = (end_val + 0) - (\$2 + 0) + 1;
                    if (len < ${min_size}) next;
                }

                # Promote profile-passing cnvLength/cnvQual/. records to PASS
                \$7 = "PASS";
                print;
            }' > temp_filtered.vcf

        # Coordinate-sort, BGZF-compress, tabix-index, and clean up temporary working files
        bcftools sort temp_filtered.vcf -o "\${filtered_gz}" -O z
        tabix -f -p vcf "\${filtered_gz}"
        echo "\${filtered_gz}" >> vcf_list.txt
        rm -f temp_filtered.vcf reheadered.vcf new_sample.txt
    done
    """
}

/**
 * Filters raw DRAGEN structural variant (Manta-based) breakend VCFs on `PASS`/`.`/`MaxDepth`
 * status and `QUAL >= dragen_sv_qual_min` (permitting `MaxDepth` because exome capture targets
 * routinely trigger WGS depth caps, and retaining `.` QUAL breakends for breakpoint refinement).
 * Emits: `filtered_data` tuple `(run_name, vcf_list.txt, *.vcf.gz)` and optional `filtered_indices`.
 */
process FILTER_DRAGEN_SV_QUALITY {
    label 'bcftools'
    tag { vcfs instanceof Collection ? "${run_name}_${vcfs.size()}vcfs" : "${run_name}:${vcfs.name.tokenize('.')[0]}" }
    publishDir "${params.outdir}/${run_name}/filtered_vcfs", mode: params.get('publish_dir_mode', 'copy'), pattern: '*.vcf.gz*'

    input:
    tuple val(run_name), path(vcfs)

    output:
    tuple val(run_name), path('vcf_list.txt'), path('*.vcf.gz'), emit: filtered_data
    path('*.vcf.gz.tbi'), emit: filtered_indices, optional: true

    script:
    // Resolve DRAGEN SV quality threshold and build cache-isolation signature
    def _nxf_profile = params.filter_profile
    def _p_sv_qual   = params.dragen_sv_qual_min
    def qual_min     = (_p_sv_qual != null) ? _p_sv_qual : get_filter_threshold('dragen_sv_qual_min', 30)
    def filter_sig   = "${_nxf_profile}|dragen_sv_qual=${qual_min}"
    """
    #!/bin/bash
    set -euo pipefail
    # NXF_FILTER_SIGNATURE=${filter_sig}
    # Discover staged VCFs and deduplicate by cleaned sample ID
    shopt -s nullglob
    > vcf_list.txt
    input_vcfs=( *.raw.*.vcf.gz *.vcf.gz *.vcf )
    declare -A seen_samples=()

    for vcf in "\${input_vcfs[@]}"; do
        [ -f "\$vcf" ] || continue
        [[ "\$vcf" =~ \\.(tbi|csi)\$ ]] && continue
        [[ "\$vcf" == *genotyped_intervals* ]] && continue
        # Recover clean sample ID by stripping caller and stage suffixes
        base=\$(basename "\$vcf" | sed -E 's/\\.(vcf|vcf\\.gz)\$//')
        base_clean=\$(echo "\$base" | sed -E 's/\\.(raw\\.)?(canoes|clamms|xhmm|cnvkit|gcnv|gatk-gcnv|dragen|exomedepth|svaba)(\\..*)?\$//I' | sed -E 's/_(CANOES|CLAMMS|XHMM|CNVKIT|GCNV|DRAGEN|EXOMEDEPTH|SVABA).*//I' | sed -E 's/(\\.(sorted|quality-normalised|normalised|quality-filtered|qs-filtered|filtered|raw|cnv|sv|annotated|genotyped_segments)|_output|_genotyped_segments)*\$//' | sed 's/\\.md\$//')
        if [[ -n "\${seen_samples[\$base_clean]:-}" ]]; then
            continue
        fi
        seen_samples["\$base_clean"]=1
        filtered_gz="\${base_clean}.quality-filtered.raw.dragen.sv.vcf.gz"

        # Normalise single-sample VCF header name to the cleaned sample ID
        echo "\${base_clean}" > new_sample.txt
        n_samps=\$(bcftools query -l "\$vcf" | wc -l)
        if [ "\${n_samps}" -eq 1 ]; then
            bcftools reheader -s new_sample.txt "\$vcf" -o reheadered.vcf
        else
            cp "\$vcf" reheadered.vcf
        fi

        # Retain PASS, unfiltered, or exome MaxDepth SV records meeting the profile QUAL threshold
        bcftools view -i '((FILTER="PASS" || FILTER="." || FILTER="MaxDepth") && (QUAL>='"${qual_min}"' || QUAL="."))' reheadered.vcf \\
            | bcftools sort -O z -o "\${filtered_gz}"
        # Index sorted output, register in manifest, and tidy temporary files
        tabix -f -p vcf "\${filtered_gz}"
        echo "\${filtered_gz}" >> vcf_list.txt
        rm -f reheadered.vcf new_sample.txt
    done
    """
}

/**
 * Filters raw SvABA local-assembly SV breakend VCFs on `PASS`/`.` status and
 * `QUAL >= svaba_qual_min` (retaining `.` QUAL breakends where SvABA omits a Phred score),
 * then sorts and tabix-indexes each sample VCF for downstream breakpoint refinement.
 * Emits: `filtered_data` tuple `(run_name, vcf_list.txt, *.vcf.gz)` and optional `filtered_indices`.
 */
process FILTER_SVABA_QUALITY {
    label 'bcftools'
    tag { vcfs instanceof Collection ? "${run_name}_${vcfs.size()}vcfs" : "${run_name}:${vcfs.name.tokenize('.')[0]}" }
    publishDir "${params.outdir}/${run_name}/filtered_vcfs", mode: params.get('publish_dir_mode', 'copy'), pattern: '*.vcf.gz*'

    input:
    tuple val(run_name), path(vcfs)

    output:
    tuple val(run_name), path('vcf_list.txt'), path('*.vcf.gz'), emit: filtered_data
    path('*.vcf.gz.tbi'), emit: filtered_indices, optional: true

    script:
    // Resolve SvABA quality threshold and build cache-isolation signature
    def _nxf_profile = params.filter_profile
    def _p_svaba_q   = params.svaba_qual_min
    def qual_min     = (_p_svaba_q != null) ? _p_svaba_q : get_filter_threshold('svaba_qual_min', 30)
    def filter_sig   = "${_nxf_profile}|svaba_qual=${qual_min}"
    """
    #!/bin/bash
    set -euo pipefail
    # NXF_FILTER_SIGNATURE=${filter_sig}
    # Discover staged VCFs and deduplicate by cleaned sample ID
    shopt -s nullglob
    > vcf_list.txt
    input_vcfs=( *.raw.*.vcf.gz *.vcf.gz *.vcf )
    declare -A seen_samples=()

    for vcf in "\${input_vcfs[@]}"; do
        [ -f "\$vcf" ] || continue
        [[ "\$vcf" =~ \\.(tbi|csi)\$ ]] && continue
        [[ "\$vcf" == *genotyped_intervals* ]] && continue
        # Recover clean sample ID by stripping caller and stage suffixes
        base=\$(basename "\$vcf" | sed -E 's/\\.(vcf|vcf\\.gz)\$//')
        base_clean=\$(echo "\$base" | sed -E 's/\\.(raw\\.)?(canoes|clamms|xhmm|cnvkit|gcnv|gatk-gcnv|dragen|exomedepth|svaba)(\\..*)?\$//I' | sed -E 's/_(CANOES|CLAMMS|XHMM|CNVKIT|GCNV|DRAGEN|EXOMEDEPTH|SVABA).*//I' | sed -E 's/(\\.(sorted|quality-normalised|normalised|quality-filtered|qs-filtered|filtered|raw|cnv|sv|annotated|genotyped_segments)|_output|_genotyped_segments)*\$//' | sed 's/\\.md\$//')
        if [[ -n "\${seen_samples[\$base_clean]:-}" ]]; then
            continue
        fi
        seen_samples["\$base_clean"]=1
        filtered_gz="\${base_clean}.quality-filtered.raw.svaba.sv.vcf.gz"

        # Normalise single-sample VCF header name to the cleaned sample ID
        echo "\${base_clean}" > new_sample.txt
        n_samps=\$(bcftools query -l "\$vcf" | wc -l)
        if [ "\${n_samps}" -eq 1 ]; then
            bcftools reheader -s new_sample.txt "\$vcf" -o reheadered.vcf
        else
            cp "\$vcf" reheadered.vcf
        fi

        # Retain PASS or unfiltered SvABA SV calls meeting the profile QUAL threshold
        bcftools view -i '((FILTER="PASS" || FILTER=".") && (QUAL>='"${qual_min}"' || QUAL="."))' reheadered.vcf \\
            | bcftools sort -O z -o "\${filtered_gz}"
        # Index sorted output, register in manifest, and tidy temporary files
        tabix -f -p vcf "\${filtered_gz}"
        echo "\${filtered_gz}" >> vcf_list.txt
        rm -f reheadered.vcf new_sample.txt
    done
    """
}

/**
 * Filters raw ExomeDepth CNV VCFs strictly by numeric Bayes Factor (`BF >= exomedepth_bf_min`,
 * resolved in priority order `FORMAT/BF` -> `INFO/BF` -> `QUAL`) and minimum span
 * (`exomedepth_min_size`), without a pre-filter `PASS` gate so `max_sensitivity` (`BF >= 5`)
 * rescues soft-flagged calls. Standardises `INFO/SVTYPE` and promotes passing calls to `PASS`.
 * Emits: `filtered_data` tuple `(run_name, vcf_list.txt, *.vcf.gz)` and optional `filtered_indices`.
 */
process FILTER_EXOMEDEPTH_QUALITY {
    label 'bcftools'
    tag { vcfs instanceof Collection ? "${run_name}_${vcfs.size()}vcfs" : "${run_name}:${vcfs.name.tokenize('.')[0]}" }
    publishDir "${params.outdir}/${run_name}/filtered_vcfs", mode: params.get('publish_dir_mode', 'copy'), pattern: '*.vcf.gz*'

    input:
    tuple val(run_name), path(vcfs)

    output:
    tuple val(run_name), path('vcf_list.txt'), path('*.vcf.gz'), emit: filtered_data
    path('*.vcf.gz.tbi'), emit: filtered_indices, optional: true

    script:
    // Resolve ExomeDepth profile thresholds and build cache-isolation signature
    def _nxf_profile = params.filter_profile
    def _p_bf        = params.exomedepth_bf_min
    def _p_size      = params.exomedepth_min_size
    def bf_min       = (_p_bf   != null) ? _p_bf   : get_filter_threshold('exomedepth_bf_min', 10.0)
    def min_size     = (_p_size != null) ? _p_size : get_filter_threshold('exomedepth_min_size', 500)
    def filter_sig   = "${_nxf_profile}|bf=${bf_min}|size=${min_size}"
    """
    #!/bin/bash
    set -euo pipefail
    # NXF_FILTER_SIGNATURE=${filter_sig}
    # Discover staged VCFs and deduplicate by cleaned sample ID
    shopt -s nullglob
    > vcf_list.txt
    input_vcfs=( *.raw.*.vcf.gz *.vcf.gz *.vcf )
    declare -A seen_samples=()

    for vcf in "\${input_vcfs[@]}"; do
        [ -f "\$vcf" ] || continue
        [[ "\$vcf" =~ \\.(tbi|csi)\$ ]] && continue
        [[ "\$vcf" == *genotyped_intervals* ]] && continue
        # Recover clean sample ID by stripping caller and stage suffixes
        base=\$(basename "\$vcf" | sed -E 's/\\.(vcf|vcf\\.gz)\$//')
        base_clean=\$(echo "\$base" | sed -E 's/\\.(raw\\.)?(canoes|clamms|xhmm|cnvkit|gcnv|gatk-gcnv|dragen|exomedepth|svaba)(\\..*)?\$//I' | sed -E 's/_(CANOES|CLAMMS|XHMM|CNVKIT|GCNV|DRAGEN|EXOMEDEPTH|SVABA).*//I' | sed -E 's/(\\.(sorted|quality-normalised|normalised|quality-filtered|qs-filtered|filtered|raw|cnv|sv|annotated|genotyped_segments)|_output|_genotyped_segments)*\$//' | sed 's/\\.md\$//')
        if [[ -n "\${seen_samples[\$base_clean]:-}" ]]; then
            continue
        fi
        seen_samples["\$base_clean"]=1
        filtered_gz="\${base_clean}.quality-filtered.raw.exomedepth.cnv.vcf.gz"

        # Normalise single-sample VCF header name to the cleaned sample ID
        echo "\${base_clean}" > new_sample.txt
        n_samps=\$(bcftools query -l "\$vcf" | wc -l)
        if [ "\${n_samps}" -eq 1 ]; then
            bcftools reheader -s new_sample.txt "\$vcf" -o reheadered.vcf
        else
            cp "\$vcf" reheadered.vcf
        fi

        # Filter ExomeDepth strictly by numeric BF >= ${bf_min} (FORMAT/BF -> INFO/BF -> QUAL)
        # and size >= ${min_size}; no pre-filter FILTER=PASS gate (honours max_sensitivity BF>=5)
        # and no missing-FMT/BF bypass.
        bcftools view reheadered.vcf \\
            | awk 'BEGIN{OFS="\\t"; has_svtype_hdr=0}
            /^##INFO=<ID=SVTYPE,/ { has_svtype_hdr=1; print; next }
            /^##/ { print; next }
            /^#CHROM/ {
                if (!has_svtype_hdr) print "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\\"Type of structural variant\\">";
                print; next
            }
            {
                # Resolve numeric BF in priority order: FORMAT/BF -> INFO/BF -> QUAL
                bf_val = "";
                has_bf = 0;
                split(\$9, fmt_keys, ":");
                bf_idx = 0;
                for (i=1; i<=length(fmt_keys); i++) {
                    if (fmt_keys[i] == "BF") { bf_idx = i; break; }
                }
                if (bf_idx > 0) {
                    split(\$10, fmt_vals, ":");
                    if (fmt_vals[bf_idx] ~ /^-?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?\$/) {
                        bf_val = fmt_vals[bf_idx] + 0;
                        has_bf = 1;
                    }
                }
                end_val = "";
                n_fields = split(\$8, info_fields, ";");
                for (i = 1; i <= n_fields; i++) {
                    if (info_fields[i] ~ /^END=/) {
                        split(info_fields[i], end_part, "=");
                        end_val = end_part[2];
                    } else if (!has_bf && info_fields[i] ~ /^BF=/) {
                        split(info_fields[i], bf_part, "=");
                        if (bf_part[2] ~ /^-?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?\$/) {
                            bf_val = bf_part[2] + 0;
                            has_bf = 1;
                        }
                    }
                }
                if (!has_bf && \$6 ~ /^-?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?\$/) {
                    bf_val = \$6 + 0;
                    has_bf = 1;
                }
                if (!has_bf || bf_val < ${bf_min}) next;

                if (\$7 == "." || \$7 == "LowQual" || \$7 == "LowQuality") \$7 = "PASS";
                svtype="CNV";
                if (\$5 == "<DEL>" || \$5 == "DEL") svtype="DEL";
                else if (\$5 == "<DUP>" || \$5 == "DUP") svtype="DUP";
                if (\$8 ~ /SVTYPE=/) {
                    sub(/SVTYPE=[^;]+/, "SVTYPE=" svtype, \$8);
                } else {
                    \$8 = \$8 ";SVTYPE=" svtype;
                }
                if (\$8 !~ /END=/) next;

                if (end_val != "" && end_val ~ /^[0-9]+\$/) {
                    len = (end_val + 0) - (\$2 + 0) + 1;
                    if (len < ${min_size}) next;
                }
                print;
            }' > temp_filtered.vcf

        # Coordinate-sort, BGZF-compress, tabix-index, and clean up temporary working files
        bcftools sort temp_filtered.vcf -o "\${filtered_gz}" -O z
        tabix -f -p vcf "\${filtered_gz}"
        echo "\${filtered_gz}" >> vcf_list.txt
        rm -f temp_filtered.vcf reheadered.vcf new_sample.txt
    done
    """
}
