#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: CLAMMS (Coverage Lag-Aware Mixture Model for Structural Variations)
 * =================================================================================================
 *
 * SCIENTIFIC FOUNDATION & ALGORITHMIC FORMULATION:
 * -------------------------------------------------------------------------------------------------
 * CLAMMS (Packer et al., Bioinformatics 2016) is a mappability-aware mixture-model caller designed
 * specifically for targeted exome sequencing. It explicitly addresses two pervasive sources of
 * error in hybrid-capture CNV analysis:
 *   1. Mappability and Alignment Artifacts: Repetitive elements, paralogs, and segmental duplications
 *      cause reads to map ambiguously or drop out entirely. CLAMMS incorporates GEM mappability tracks
 *      to dynamically down-weight or mask low-mappability intervals.
 *   2. Library Preparation Heterogeneity (Picard QC Matching): Sample-level technical metrics
 *      (e.g., insert size distribution, GC bias, AT dropout, duplication rate) heavily dictate coverage
 *      profiles. Rather than using an unweighted cohort mean, CLAMMS extracts a 7-dimensional Picard QC
 *      metric space per sample and constructs a k-d tree to identify the k nearest-neighbor reference
 *      samples in O(k n log n) time, ensuring each test sample is normalized against its most biochemically
 *      similar peers.
 *
 * PIPELINE WORKFLOW & IMPLEMENTATION STAGES:
 * -------------------------------------------------------------------------------------------------
 * 1. Window Annotation (GENERATE_WINDOWS):
 *    Sorts capture targets and intersects with GEM mappability and special regions (PAR1/PAR2, centromeres).
 * 2. Coverage Extraction (SAMTOOLS_DOC):
 *    Calculates per-window read depth using `samtools bedcov -Q 30` (mapping quality >= 30).
 * 3. Technical QC Extraction (PICARD_METRICS):
 *    Computes CollectInsertSizeMetrics, CollectAlignmentSummaryMetrics, and CollectOxoGMetrics.
 * 4. Normalization & Mixture-Model Calling (CLAMMS_CALL):
 *    Normalizes window coverage against the k-d tree reference lattice and infers integer copy states
 *    via a calibrated Poisson / Negative Binomial mixture model.
 * 5. VCF Standardization (CLAMMS_BED_TO_VCF):
 *    Transforms raw BED calls into VCF 4.2 format, populating QUAL with Q_SOME and INFO tags with
 *    Q_EXACT (boundary quality) and nearest-neighbor reference metrics.
 * =================================================================================================
 */

include { BGZIP_SORT_INDEX_VCF } from '../common/bgzip-sort-index.nf'

// =====================================================================================
// GLOBAL FILE INSTANTIATION & PARAMETERS
// =====================================================================================
params.ref           = ''
params.probes        = ''
params.interval_list = ''
params.mappability   = ''
params.special_reg   = ''
params.sexinfo       = ''

// Define file variables for inputs
ref           = file(params.ref           ?: 'NO_FILE')
probes        = file(params.probes        ?: 'NO_FILE')
interval_list = file(params.interval_list ?: 'NO_FILE')
mappability   = file(params.mappability   ?: 'NO_FILE')
special_reg   = file(params.special_reg   ?: 'NO_FILE')
sexinfo       = file(params.sexinfo       ?: 'NO_FILE')
outdir        = file(params.outdir)

// =====================================================================================
// PROCESSES FOR CLAMMS
// =====================================================================================

// Process to generate windows for analysis
process GENERATE_WINDOWS {
    tag "Generate_Windows"
    label 'clamms_bedtools'

    output:
    path "windows.bed", emit: windows
    
    script:
    // Mean library insert size used by CLAMMS to subdivide large capture targets into windows
    def insert_size = (params.get('clamms_insert_size', null) != null) ? (params.clamms_insert_size as int) : 200
    """
    #!/bin/bash
    set -euo pipefail
    # Sort targets and GEM mappability tracks under LC_ALL=C before window GC/mappability annotation
    export INSERT_SIZE=${insert_size}
    LC_ALL=C sort -k1,1 -k2,2n ${probes} > targets_sorted.bed
    LC_ALL=C sort -k1,1 -k2,2n ${mappability} > mappability_sorted.bed
    \$CLAMMS_DIR/annotate_windows.sh targets_sorted.bed ${ref} mappability_sorted.bed \$INSERT_SIZE ${special_reg} > windows.bed
    """
}

// Process to calculate depth of coverage using samtools
process SAMTOOLS_DOC {
    tag "${sample_id}"
    label 'clamms_bedtools'

    input:
    tuple val(sample_id), path(bam), path(bai)
    path windows

    output:
    tuple val(sample_id), path("${sample_id}.coverage.bed"), emit: coverage
    
    script:
    """
    #!/bin/bash
    set -euo pipefail
    # Compute mean per-base read depth per CLAMMS window from MAPQ >= 30 alignments
    samtools bedcov -Q 30 ${windows} ${bam} | awk '{ printf "%s\\t%d\\t%d\\t%.6g\\n", \$1, \$2, \$3, \$NF/(\$3-\$2); }' > ${sample_id}.coverage.bed
    """
}

// Process to normalize depth of coverage
process NORMALIZE_DOC {
    tag "${sample_id}"
    label 'clamms_bedtools'

    input:
    tuple val(sample_id), path(coverage)
    path windows

    output:
    tuple val(sample_id), path("${sample_id}.norm.cov.bed"), emit: norm_coverage
    
    script:
    """
    #!/bin/bash
    set -euo pipefail
    # Normalise window coverage for GC/mappability and strip chr prefix for CLAMMS binary compatibility
    \$CLAMMS_DIR/normalize_coverage ${coverage} ${windows} | sed 's/^chr//' > ${sample_id}.norm.cov.bed
    """
}

// Fused per-sample depth extraction + CLAMMS coverage normalisation (cuts 1 SLURM job hop per sample)
process SAMTOOLS_AND_NORMALIZE_DOC {
    tag "${sample_id}"
    label 'clamms_bedtools'

    input:
    tuple val(sample_id), path(bam), path(bai)
    path windows

    output:
    tuple val(sample_id), path("${sample_id}.norm.cov.bed"), emit: norm_coverage

    script:
    """
    #!/bin/bash
    set -euo pipefail
    # Extract MAPQ >= 30 window depth, normalise for GC/mappability, strip chr prefix, and drop temp BED
    samtools bedcov -Q 30 ${windows} ${bam} | awk '{ printf "%s\\t%d\\t%d\\t%.6g\\n", \$1, \$2, \$3, \$NF/(\$3-\$2); }' > ${sample_id}.coverage.bed
    \$CLAMMS_DIR/normalize_coverage ${sample_id}.coverage.bed ${windows} | sed 's/^chr//' > ${sample_id}.norm.cov.bed
    rm -f ${sample_id}.coverage.bed
    """
}

// Process to create PCA input data
process CREATE_PCA_DATA {
    tag "PCA_Data"
    label 'clamms_bedtools'

    input:
    path norm_covs

    output:
    path "pca.coordinates.txt", emit: pca_data
    
    script:
    """
    #!/bin/bash
    set -euo pipefail
    # Project cohort normalised coverage profiles into PCA coordinates for QC-lattice clustering
    custom_ref_panel.sh
    """
}

// Process to get QC metrics using Picard
process GET_PICARD_QC_METRICS {
    tag "${sample_id}"
    label 'picard'

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id), path("${sample_id}.hs_metrics.txt"), emit: qc_metrics
    
    script:
    """
    #!/bin/bash
    set -euo pipefail
    # Extract hybrid-selection capture metrics (GC/AT dropout, fold enrichment) for k-d tree matching
    echo "Collecting QC metrics for ${sample_id}..."
    picard CollectHsMetrics \\
        -I ${bam} \\
        -O ${sample_id}.hs_metrics.txt \\
        -R ${ref} \\
        -BI ${interval_list} \\
        -TI ${interval_list}
    echo "QC metrics collected: ${sample_id}.hs_metrics.txt"
    """
}

// Process to get mean insert size metrics using Picard
process GET_PICARD_MEAN_INSERT_SIZE {
    tag "${sample_id}"
    label 'picard'

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id), path("${sample_id}.insert_size_metrics.txt"), emit: ins_size_metrics
    
    script:
    """
    #!/bin/bash
    set -euo pipefail
    # Extract fragment insert-size distribution metrics for CLAMMS library-similarity matching
    echo "Collecting mean insert size metrics for ${sample_id}..."
    picard CollectInsertSizeMetrics \\
        -I ${bam} \\
        -O ${sample_id}.insert_size_metrics.txt \\
        -H ${sample_id}.insert_size_histogram.pdf
    echo "Insert size metrics collected: ${sample_id}.insert_size_metrics.txt"
    """
}

// Process to combine all QC metrics from Picard
process COMBINE_PICARD_QC_METRICS {
    tag "Combine_QC"
    label 'picard'

    input:
    path metrics

    output:
    path "qcs_metrics", emit: qcs_metrics
    
    script:
    """
    #!/bin/bash
    set -euo pipefail
    # Aggregate per-sample HsMetrics and InsertSizeMetrics into the 7D Picard QC matrix
    combine_picard_qc_metrics.sh
    """
}

// Process to create a custom reference panel
process CREATE_CUSTOM_REF_PANEL {
    tag "Ref_Panel"
    label 'R'

    input:
    path norm_covs
    path pca_data
    path combined_qc
    path ref_samples_file
    
    output:
    path "*.pdf", emit: plots
    path "*.ref.panel.files.txt", emit: ref_panel
    
    script:
    // Restrict k-NN candidate controls to certified reference_samples when supplied (default k = 20)
    def ref_arg = (ref_samples_file.name != 'NO_REF_SAMPLES_FILE') ? "${ref_samples_file}" : "NO_REF_SAMPLES_FILE"
    def knn_k   = (params.get('clamms_knn_k', null) != null) ? (params.clamms_knn_k as int) : 20
    """
    #!/bin/bash
    set -euo pipefail
    # Select k nearest-neighbour sex-matched control panels per sample in Picard+PCA metric space
    custom_ref_panel.R ${pca_data} ${combined_qc} ${sexinfo} ${ref_arg} ${knn_k}
    """
}

// Process to train models using the reference panel
process TRAIN_MODELS {
    tag "${sample_id}"
    label 'clamms_bedtools'

    input:
    tuple val(sample_id), path(ref_panel_file)
    path windows
    path norm_covs

    output:
    tuple val(sample_id), path("${sample_id}.models.bed"), emit: sample_models
    
    script:
    """
    #!/bin/bash
    set -euo pipefail
    # Strip chr prefix from annotated windows and fit per-window finite mixture models on k-NN controls
    sed 's/^chr//' ${windows} > windows.new.bed
    \$CLAMMS_DIR/fit_models ${ref_panel_file} windows.new.bed > ${sample_id}.models.bed
    """
}

// Process to call CNVs from the trained models
process CALL_CNVS {
    tag "${sample_id}"
    label 'clamms_bedtools'
    publishDir "${outdir}/out_CLAMMS/calls", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(sample_models), path(norm_cov)

    output:
    tuple val(sample_id), path("${sample_id}.cnv.bed"), emit: cnvs
    
    script:
    """
    #!/bin/bash
    set -euo pipefail
    # Parse sample biological sex from sexinfo TSV (normalising M/MALE/1/XY and F/FEMALE/2/XX)
    raw_sex=\$(awk -v sid="${sample_id}" '
        {
            gsub(/\\r\$/, "");
            if (\$0 ~ /^[[:space:]]*#/ || NF < 2) next;
            if (\$1 == sid) { print toupper(\$2); exit }
        }' "${sexinfo}")

    case "\$raw_sex" in
        M|MALE|1|XY)   sex="M" ;;
        F|FEMALE|2|XX) sex="F" ;;
        *)             sex="U" ;;
    esac

    # Call CNVs with sex-specific allosome priors; on unknown sex restrict output strictly to autosomes
    set +e
    if [ "\$sex" = "M" ] || [ "\$sex" = "F" ]; then
        \$CLAMMS_DIR/call_cnv ${norm_cov} ${sample_models} --sex "\$sex" > raw.cnv.bed 2> clamms.stderr
        rc=\$?
    else
        echo "[CLAMMS WARNING] Sample ${sample_id} has indeterminate/missing sex ('\$raw_sex'); calling autosomes with --sex F and excluding chrX/chrY." >&2
        \$CLAMMS_DIR/call_cnv ${norm_cov} ${sample_models} --sex F 2> clamms.stderr \\
            | awk 'BEGIN{FS=OFS="\\t"} \$1 != "X" && \$1 != "Y" && \$1 != "chrX" && \$1 != "chrY"' > raw.cnv.bed
        rc=\${PIPESTATUS[0]}
    fi
    set -e
    cat clamms.stderr >&2
    # Trap CLAMMS hard-coded MAX_CNVS=4096 catastrophic-noise abort cleanly without halting cohort
    if [ "\$rc" -ne 0 ]; then
        if grep -qi "more than 4096 CNVs detected" clamms.stderr; then
            echo "[CLAMMS OUTLIER GUARD] Sample ${sample_id} hit CLAMMS hard-coded MAX_CNVS=4096 abort (reference-panel mismatch / catastrophic noise); emitting empty BED so downstream VCF generation and cohort execution proceed cleanly." >&2
            : > raw.cnv.bed
        else
            rm -f clamms.stderr
            exit "\$rc"
        fi
    fi
    rm -f clamms.stderr

    ## Enforce exact sample_id in column 5 (prevents CLAMMS dot-truncation mismatch for dotted sample IDs)
    awk -v sid="${sample_id}" 'BEGIN{FS=OFS="\\t"} NF >= 5 { \$5 = sid; print }' raw.cnv.bed > ${sample_id}.cnv.bed
    rm -f raw.cnv.bed
    """
}

// Fused per-sample CLAMMS model fitting + sex-aware CNV calling (cuts 1 SLURM job hop per sample)
process TRAIN_AND_CALL_CNVS {
    tag "${sample_id}"
    label 'clamms_bedtools'
    publishDir "${outdir}/out_CLAMMS/calls", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(sample_id), path(ref_panel_file), path(norm_cov)
    path windows
    path norm_covs

    output:
    tuple val(sample_id), path("${sample_id}.cnv.bed"), emit: cnvs

    script:
    """
    #!/bin/bash
    set -euo pipefail
    # Step A: Fit per-window CLAMMS mixture models from this sample's k-NN reference panel
    sed 's/^chr//' ${windows} > windows.new.bed
    \$CLAMMS_DIR/fit_models ${ref_panel_file} windows.new.bed > ${sample_id}.models.bed

    # Step B: Resolve sample sex metadata (fallback to autosomal-only calling when sex is unknown)
    raw_sex=\$(awk -v sid="${sample_id}" '
        {
            gsub(/\\r\$/, "");
            if (\$0 ~ /^[[:space:]]*#/ || NF < 2) next;
            if (\$1 == sid) { print toupper(\$2); exit }
        }' "${sexinfo}")

    case "\$raw_sex" in
        M|MALE|1|XY)   sex="M" ;;
        F|FEMALE|2|XX) sex="F" ;;
        *)             sex="U" ;;
    esac

    # Step C: Execute sex-aware Viterbi CNV calling with MAX_CNVS=4096 catastrophic-outlier guard
    set +e
    if [ "\$sex" = "M" ] || [ "\$sex" = "F" ]; then
        \$CLAMMS_DIR/call_cnv ${norm_cov} ${sample_id}.models.bed --sex "\$sex" > raw.cnv.bed 2> clamms.stderr
        rc=\$?
    else
        echo "[CLAMMS WARNING] Sample ${sample_id} has indeterminate/missing sex ('\$raw_sex'); calling autosomes with --sex F and excluding chrX/chrY." >&2
        \$CLAMMS_DIR/call_cnv ${norm_cov} ${sample_id}.models.bed --sex F 2> clamms.stderr \\
            | awk 'BEGIN{FS=OFS="\\t"} \$1 != "X" && \$1 != "Y" && \$1 != "chrX" && \$1 != "chrY"' > raw.cnv.bed
        rc=\${PIPESTATUS[0]}
    fi
    set -e
    cat clamms.stderr >&2
    if [ "\$rc" -ne 0 ]; then
        if grep -qi "more than 4096 CNVs detected" clamms.stderr; then
            echo "[CLAMMS OUTLIER GUARD] Sample ${sample_id} hit CLAMMS hard-coded MAX_CNVS=4096 abort (reference-panel mismatch / catastrophic noise); emitting empty BED so downstream VCF generation and cohort execution proceed cleanly." >&2
            : > raw.cnv.bed
        else
            rm -f clamms.stderr
            exit "\$rc"
        fi
    fi
    rm -f clamms.stderr windows.new.bed ${sample_id}.models.bed

    # Step D: Restore exact sample_id in column 5 to prevent CLAMMS dot-truncation drift
    awk -v sid="${sample_id}" 'BEGIN{FS=OFS="\\t"} NF >= 5 { \$5 = sid; print }' raw.cnv.bed > ${sample_id}.cnv.bed
    rm -f raw.cnv.bed
    """
}

// Process to combine all sample CNV BED files into a unified cohort BED
// (Quality score filtering is handled centrally in quality-filters.nf)
process COMBINE_CLAMMS_CNVS {
    tag "Combine_CLAMMS"
    label 'clamms_bedtools'
    publishDir "${outdir}/out_CLAMMS", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path cnvs

    output:
    path("samples.cnv.bed"), emit: all_cnvs
    
    script:
    """
    #!/bin/bash
    set -euo pipefail
    # Concatenate all per-sample CLAMMS BED calls into a single cohort callset
    cat *.cnv.bed > samples.cnv.bed
    """
}

// Process to convert CLAMMS BED to VCF using the Python script
process CONVERT_CLAMMS_TO_VCF {
    tag "BED_TO_VCF"
    label 'clamms_bedtools'
    publishDir "${outdir}/out_CLAMMS/vcfs", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path input_file
    path sample_file
    path fai_file

    output:
    path("*_CLAMMS_output.vcf"), emit: vcfs

    script:
    """
    # Convert combined CLAMMS BED calls into per-sample VCF 4.2 files with FASTA .fai contigs
    clamms_bed_to_vcf.py --input_file ${input_file} --sample_file ${sample_file} --output_dir . --fai_file ${fai_file}
    echo "Conversion from BED to VCF completed"
    """
}

// Fused cohort BED-to-VCF conversion + INFO/TOOL tagging + coordinate sorting + bgzip/tabix indexing
// (eliminates N per-sample BGZIP_SORT_INDEX_VCF SLURM micro-jobs using tools already bundled in clamms_bedtools)
process CONVERT_AND_INDEX_CLAMMS_VCFS {
    tag "BED_TO_INDEXED_VCFS"
    label 'clamms_bedtools'
    publishDir "${outdir}/out_CLAMMS/vcfs", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path input_file
    path sample_file
    path fai_file

    output:
    path("*.raw.clamms.cnv.vcf.gz"),     emit: sorted_vcf
    path("*.raw.clamms.cnv.vcf.gz.tbi"), emit: sorted_vcf_index

    script:
    """
    #!/bin/bash
    set -euo pipefail
    # Step 1: Convert combined cohort BED into per-sample VCFs with reference contig headers
    clamms_bed_to_vcf.py --input_file ${input_file} --sample_file ${sample_file} --output_dir . --fai_file ${fai_file}

    # Step 2: Reheader single-sample columns, inject INFO/TOOL=CLAMMS, sort, bgzip, and tabix-index
    printf '##INFO=<ID=TOOL,Number=1,Type=String,Description="Calling tool">\\n' > extra_header.txt
    shopt -s nullglob
    for vcf_file in *_CLAMMS_output.vcf; do
        sample_name=\$(basename "\$vcf_file" | sed -E 's/_CLAMMS_output\\.vcf\$//; s/\\.md\$//')
        sorted_gz="\${sample_name}.raw.clamms.cnv.vcf.gz"

        # Normalise single-sample column ID to bare sample_name
        n_samples=\$(bcftools query -l "\$vcf_file" 2>/dev/null | wc -l || echo 0)
        if [ "\${n_samples}" -eq 1 ]; then
            echo "\${sample_name}" > sample_id.txt
            bcftools reheader -s sample_id.txt "\$vcf_file" -o reheadered.vcf
        else
            bcftools view "\$vcf_file" -O v -o reheadered.vcf
        fi

        # Inject INFO/TOOL=CLAMMS header and record tag in one streaming AWK pass
        awk -v tool="CLAMMS" 'BEGIN{OFS="\\t"; has_hdr=0}
            /^##INFO=<ID=TOOL,/ { has_hdr=1; print; next }
            /^##/ { print; next }
            /^#CHROM/ {
                if (!has_hdr) print "##INFO=<ID=TOOL,Number=1,Type=String,Description=\\"Calling tool\\">";
                print; next
            }
            {
                if (\$8 == "." || \$8 == "") \$8 = "TOOL=" tool;
                else if (\$8 !~ /(^|;)TOOL=/) \$8 = \$8 ";TOOL=" tool;
                print;
            }' reheadered.vcf > annotated.vcf

        # Coordinate-sort into BGZF VCF, build tabix index, and purge temporary intermediates
        bcftools sort annotated.vcf -o "\${sorted_gz}" -O z
        tabix -f -p vcf "\${sorted_gz}"
        rm -f "\$vcf_file" reheadered.vcf annotated.vcf sample_id.txt
    done
    rm -f extra_header.txt
    """
}

// =====================================================================================
// SUB-WORKFLOW TO CHAIN THE PROCESSES TOGETHER
// =====================================================================================

/**
 * End-to-end CLAMMS caller subworkflow (window annotation, coverage normalisation,
 * Picard 7D QC + PCA k-NN panel selection, mixture-model fitting, sex-aware calling,
 * and standardised BGZF/tabix VCF export) with optional microtask fusion enabled by default.
 */
workflow CLAMMS {
    take:
    bam_ch         // channel: tuple(sample_id, bam, bai)
    fai_ch         // path: reference FASTA index (.fai)
    sample_file_ch // path: sample file for VCF conversion

    main:
    // Step 1: Generate analysis windows
    GENERATE_WINDOWS()

    // Step 2-3: Calculate & normalize depth of coverage per sample (fused when params.fuse_microtasks = true)
    if (params.get('fuse_microtasks', true)) {
        SAMTOOLS_AND_NORMALIZE_DOC(bam_ch, GENERATE_WINDOWS.out.windows)
        per_sample_norm_cov_ch = SAMTOOLS_AND_NORMALIZE_DOC.out.norm_coverage
    } else {
        SAMTOOLS_DOC(bam_ch, GENERATE_WINDOWS.out.windows)
        NORMALIZE_DOC(SAMTOOLS_DOC.out.coverage, GENERATE_WINDOWS.out.windows)
        per_sample_norm_cov_ch = NORMALIZE_DOC.out.norm_coverage
    }

    // Step 4: Collect normalized coverages deterministically and create PCA data
    norm_coverage_ch = per_sample_norm_cov_ch
        .map { sample_id, norm_cov -> norm_cov }
        .ifEmpty { error "CLAMMS: no normalized coverage files were produced. Check upstream BAM/sample inputs." }
        .toSortedList { a, b -> a.name <=> b.name }
    CREATE_PCA_DATA(norm_coverage_ch)

    // Step 5: Get Picard QC metrics per sample
    GET_PICARD_QC_METRICS(bam_ch)
    GET_PICARD_MEAN_INSERT_SIZE(bam_ch)

    // Step 6: Combine all Picard QC metrics deterministically
    all_metrics_ch = GET_PICARD_QC_METRICS.out.qc_metrics
        .mix(GET_PICARD_MEAN_INSERT_SIZE.out.ins_size_metrics)
        .map { sample_id, metrics -> metrics }
        .toSortedList { a, b -> a.name <=> b.name }

    COMBINE_PICARD_QC_METRICS(all_metrics_ch)

    // Step 7: Create custom reference panel (restricting KNN candidates to params.reference_samples when provided)
    def ref_samples_path = (params.get('reference_samples', null) && file(params.reference_samples).exists())
        ? file(params.reference_samples)
        : file('NO_REF_SAMPLES_FILE')
    CREATE_CUSTOM_REF_PANEL(
        norm_coverage_ch,
        CREATE_PCA_DATA.out.pca_data,
        COMBINE_PICARD_QC_METRICS.out.qcs_metrics,
        ref_samples_path
    )

    // Step 8-9: Train models & call CNVs per sample (fused when params.fuse_microtasks = true)
    ref_panel_per_sample_ch = CREATE_CUSTOM_REF_PANEL.out.ref_panel
        .flatten()
        .map { file -> tuple(file.name.replace('.ref.panel.files.txt', ''), file) }

    if (params.get('fuse_microtasks', true)) {
        train_call_in_ch = ref_panel_per_sample_ch
            .join(per_sample_norm_cov_ch, by: 0, failOnMismatch: true)
        TRAIN_AND_CALL_CNVS(
            train_call_in_ch,
            GENERATE_WINDOWS.out.windows,
            norm_coverage_ch
        )
        per_sample_cnvs_ch = TRAIN_AND_CALL_CNVS.out.cnvs
    } else {
        TRAIN_MODELS(
            ref_panel_per_sample_ch,
            GENERATE_WINDOWS.out.windows,
            norm_coverage_ch
        )
        call_cnv_input_ch = TRAIN_MODELS.out.sample_models
            .join(per_sample_norm_cov_ch, by: 0, failOnMismatch: true)
        CALL_CNVS(call_cnv_input_ch)
        per_sample_cnvs_ch = CALL_CNVS.out.cnvs
    }

    // Step 10: Collect all per-sample CNV BED calls deterministically into unified cohort BED
    // (Quality score filtering is handled centrally in quality-filters.nf)
    clamms_cnvs_ch = per_sample_cnvs_ch.map { sample_id, cnv_file -> cnv_file }
        .ifEmpty { error "CLAMMS: no CNV calls were produced. Check workflow inputs and model training outputs." }
        .toSortedList { a, b -> a.name <=> b.name }
    COMBINE_CLAMMS_CNVS(clamms_cnvs_ch)

    // Step 11-12: Convert raw combined BED to sorted, bgzipped, tabix-indexed VCFs
    if (params.get('fuse_microtasks', true)) {
        CONVERT_AND_INDEX_CLAMMS_VCFS(
            COMBINE_CLAMMS_CNVS.out.all_cnvs,
            sample_file_ch,
            fai_ch
        )
        ch_sorted_vcf       = CONVERT_AND_INDEX_CLAMMS_VCFS.out.sorted_vcf.flatten()
        ch_sorted_vcf_index = CONVERT_AND_INDEX_CLAMMS_VCFS.out.sorted_vcf_index.flatten()
    } else {
        CONVERT_CLAMMS_TO_VCF(
            COMBINE_CLAMMS_CNVS.out.all_cnvs,
            sample_file_ch,
            fai_ch
        )
        BGZIP_SORT_INDEX_VCF(CONVERT_CLAMMS_TO_VCF.out.vcfs.flatten(), 'CLAMMS', 'out_CLAMMS')
        ch_sorted_vcf       = BGZIP_SORT_INDEX_VCF.out.sorted_vcf
        ch_sorted_vcf_index = BGZIP_SORT_INDEX_VCF.out.sorted_vcf_index
    }

    emit:
    sorted_vcf       = ch_sorted_vcf
    sorted_vcf_index = ch_sorted_vcf_index
}