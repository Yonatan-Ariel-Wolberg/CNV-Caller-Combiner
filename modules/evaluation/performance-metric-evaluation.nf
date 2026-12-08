#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// ================================================================================
//  PERFORMANCE METRIC EVALUATION MODULE
//  Evaluates CNV callsets at different stages against a gold-standard truthset BED
//  in terms of Sensitivity, Precision, F-beta (beta=2), MCC, Specificity, and
//  Confusion Matrix counts (TP, FP, FN, TN).
//
//  Stages & Strata evaluated:
//    1. Raw CNV Callsets (per caller)
//    2. Quality Filtered CNV Callsets
//    3. Normalised CNV Callsets
//    4. Intra-Sample Inter-Tool Merged CNV Callsets
//    5. Breakpoint-Resolved CNV Callsets
//    6. Inter-Sample Cohort-Merged CNV Callsets
//    7. Internal Allele Frequency-Filtered CNV Callsets
//    8. CatBoost in silico Validated CNV Callsets
//    9. Variant Annotated CNV Callsets
//   10. ACMG Pathogenicity Strata: ACMG_{4_5, 5, 4, 3, 2, 1, NA}
// ================================================================================

outdir = file(params.outdir, type: 'dir')

// ---------------------------------------------------------------------------------
// Process 1: Convert a single per-sample VCF to a 5-column BED file
// ---------------------------------------------------------------------------------
process VCF_TO_BED {
    tag "${vcf.simpleName}"
    label 'pysam'
    publishDir "${outdir}/out_EVALUATE", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path vcf

    output:
    path("*.bed"), emit: bed

    script:
    def sample_name = vcf.name
        .replaceAll(/\.(sorted|annotated|normalised)(\.vcf(\.gz)?)?$/, '')
        .replaceAll(/\.vcf(\.gz)?$/, '')
    """
    vcf_to_bed.py --vcf ${vcf} --output ${sample_name}.bed
    """
}

// ---------------------------------------------------------------------------------
// Process 2: Combine all per-sample BED files into one unified call-set BED
// ---------------------------------------------------------------------------------
process COMBINE_BEDS {
    tag "${caller_name}"
    label 'pysam'
    publishDir "${outdir}/out_EVALUATE", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path beds
    val  caller_name

    output:
    path("${caller_name}_callset.bed"), emit: combined_bed

    script:
    """
    cat ${beds} > ${caller_name}_callset.bed
    """
}

// ---------------------------------------------------------------------------------
// Process 3: Run evaluate_caller_performance.py and write metrics to a text file
// ---------------------------------------------------------------------------------
process EVALUATE_CALLER {
    tag "${caller_name}"
    label 'cnvkit'
    publishDir "${outdir}/out_EVALUATE", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path callset_bed
    path truth_bed
    path probes_bed
    val  caller_name
    path map_file

    output:
    path("${caller_name}_performance.txt"), emit: report

    script:
    def has_map = map_file && !(map_file instanceof List && map_file.isEmpty()) && !(map_file.name in ['NO_MAP', 'NO_FILE'])
    def map_arg = has_map ? "--map_file \"${map_file}\"" : ""
    def cohort_src = params.get('cohort_samples', null) ?: params.get('samplesheet_bams', null) ?: params.get('samplesheet_crams', null)
    def cohort_arg = (cohort_src && file(cohort_src).exists()) ? "--cohort_samples \"${file(cohort_src)}\"" : ""
    def restrict_arg = params.get('restrict_combos_to_truth_samples', false) ? "--restrict_to_truth_samples" : ""
    """
    evaluate_caller_performance.py \\
        --truth_bed   "${truth_bed}"   \\
        --callset_bed "${callset_bed}" \\
        --probes_bed  "${probes_bed}"  \\
        ${map_arg} \\
        ${cohort_arg} \\
        ${restrict_arg} \\
        --output      "${caller_name}_performance.txt"
    """
}

// ---------------------------------------------------------------------------------
// Process 4: Evaluate ACMG annotation CSV calls (Sensitivity, Precision, Specificity, F-beta, MCC)
// ---------------------------------------------------------------------------------
process EVALUATE_ACMG_CSV {
    tag "${run_name}-${csv.baseName}"
    publishDir "${params.outdir}/evaluate-results/${run_name}", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(run_name), path(csv), path(probes_bed)
    path map_file
    path truth_bed

    output:
    path "*_performance_report.txt", emit: report

    script:
    def base_name = csv.baseName
    def cohort_src = params.get('cohort_samples', null) ?: params.get('samplesheet_bams', null) ?: params.get('samplesheet_crams', null)
    def cohort_arg = (cohort_src && file(cohort_src).exists()) ? "--cohort-samples \"${file(cohort_src)}\"" : ""
    """
    evaluate_separated_helper.py \\
        --input-csv "${csv}" \\
        --map-file "${map_file}" \\
        --truth-bed "${truth_bed}" \\
        --probes-bed "${probes_bed}" \\
        --workflow-type "${run_name}" \\
        ${cohort_arg} \\
        --output "${run_name}_${base_name}_performance_report.txt"
    """
}

// ---------------------------------------------------------------------------------
// Process 5: Plot performance comparison metrics dynamic visualization
// ---------------------------------------------------------------------------------
process PLOT_EVALUATION_METRICS {
    publishDir "${params.outdir}/evaluate-results", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path reports

    output:
    path 'performance_metrics_comparison.png', emit: comparison_plot

    script:
    """
    shopt -s nullglob
    # Route report files into workflow-specific subdirectories without conflating arbitrary run names (AUD-088)
    for f in *_performance_report.txt; do
        if [[ "\$f" == *"Control"* ]]; then
            wf="Control"
        elif [[ "\$f" == *"Mosdepth"* ]]; then
            wf="Mosdepth"
        else
            wf="\${f%%_ACMG*}"
            if [[ -z "\$wf" || "\$wf" == "\$f" ]]; then
                wf="Other"
            fi
        fi
        mkdir -p "\$wf"
        cp "\$f" "\$wf/"
    done

    plot_evaluation_performance_dynamic.py \\
        --input-dir . \\
        --output-png performance_metrics_comparison.png
    """
}

// ---------------------------------------------------------------------------------
// SUB-WORKFLOW: EVALUATE (Probe-level performance reporting)
// ---------------------------------------------------------------------------------
workflow EVALUATE {
    take:
    vcf_ch      // channel of per-sample VCF paths
    truth_bed   // path: truth set BED
    probes_bed  // path: capture target BED
    caller_name // val:  caller label

    main:
    vcf_ch.ifEmpty { error "EVALUATE received no VCF files." }
    def map_file_in = (params.get('map_file', false) && file(params.map_file).exists()) ? file(params.map_file) : []
    VCF_TO_BED(vcf_ch)
    COMBINE_BEDS(VCF_TO_BED.out.bed.collect(), caller_name)
    EVALUATE_CALLER(
        COMBINE_BEDS.out.combined_bed,
        truth_bed,
        probes_bed,
        caller_name,
        map_file_in
    )

    emit:
    performance_report = EVALUATE_CALLER.out.report
}

// ---------------------------------------------------------------------------------
// SUB-WORKFLOW: CNV_PERFORMANCE_EVALUATION (ACMG-level statistical metrics & plots)
// ---------------------------------------------------------------------------------
workflow CNV_PERFORMANCE_EVALUATION {
    take:
        csv_ch       // Channel: tuple val(run_name), path(csv), path(probes_bed)
        map_file     // Path: Sanger sample ID mapping file
        truth_bed    // Path: Sanger validated truthset BED file

    main:
        EVALUATE_ACMG_CSV(csv_ch, map_file, truth_bed)
        PLOT_EVALUATION_METRICS(EVALUATE_ACMG_CSV.out.report.collect())

    emit:
        performance_reports = EVALUATE_ACMG_CSV.out.report
        comparison_plot     = PLOT_EVALUATION_METRICS.out.comparison_plot
}

// ---------------------------------------------------------------------------------
// Process 1 (Comp): Convert a single per-sample VCF to a 5-column BED file
// ---------------------------------------------------------------------------------
process VCF_TO_BED_COMP {
    tag "${label}-${vcf.simpleName}"
    label 'pysam'
    publishDir "${params.outdir}/evaluate-results/comparative", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(label), path(vcf)

    output:
    tuple val(label), path("*.bed"), emit: bed

    script:
    def sample_name = vcf.name
        .replaceAll(/\.(sorted|annotated|normalised)(\.vcf(\.gz)?)?$/, '')
        .replaceAll(/\.vcf(\.gz)?$/, '')
    """
    vcf_to_bed.py --vcf ${vcf} --output "${label}_${sample_name}.bed"
    """
}

// ---------------------------------------------------------------------------------
// Process 2 (Comp): Combine all per-sample BED files into one unified call-set BED
// ---------------------------------------------------------------------------------
process COMBINE_BEDS_COMP {
    tag "${label}"
    label 'pysam'
    publishDir "${params.outdir}/evaluate-results/comparative", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(label), path(beds)

    output:
    tuple val(label), path("${label}_callset.bed"), emit: combined_bed

    script:
    """
    cat ${beds} > ${label}_callset.bed
    """
}

// ---------------------------------------------------------------------------------
// Process 3 (Comp): Run evaluate_caller_performance.py and write metrics to a text file
// ---------------------------------------------------------------------------------
process EVALUATE_CALLER_COMP {
    tag "${label}"
    label 'cnvkit'
    publishDir "${params.outdir}/evaluate-results/comparative", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(label), path(callset_bed)
    path truth_bed
    path probes_bed
    path map_file

    output:
    tuple val(label), path("${label}_performance.txt"), emit: report

    script:
    def has_map = map_file && !(map_file instanceof List && map_file.isEmpty()) && !(map_file.name in ['NO_MAP', 'NO_FILE'])
    def map_arg = has_map ? "--map_file \"${map_file}\"" : ""
    def cohort_src = params.get('cohort_samples', null) ?: params.get('samplesheet_bams', null) ?: params.get('samplesheet_crams', null)
    def cohort_arg = (cohort_src && file(cohort_src).exists()) ? "--cohort_samples \"${file(cohort_src)}\"" : ""
    def restrict_arg = params.get('restrict_combos_to_truth_samples', false) ? "--restrict_to_truth_samples" : ""
    """
    evaluate_caller_performance.py \\
        --truth_bed   "${truth_bed}"   \\
        --callset_bed "${callset_bed}" \\
        --probes_bed  "${probes_bed}"  \\
        ${map_arg} \\
        ${cohort_arg} \\
        ${restrict_arg} \\
        --output      "${label}_performance.txt"
    """
}

// ---------------------------------------------------------------------------------
// Process 6: Stage-by-Stage x 192-Combination Empirical Analytical Validity Audit
// ---------------------------------------------------------------------------------
process EVALUATE_ANALYTICAL_VALIDITY_COMBOS {
    tag "analytical_validity_192_combos"
    label 'cnvkit'
    publishDir "${params.outdir}/evaluate-results/analytical_validity_combos", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    path stage_done_reports
    path truth_bed
    path probes_bed
    path map_file

    output:
    path "analytical_validity_stages_192_combos.tsv", emit: combos_tsv
    path "analytical_validity_invariants_report.md", emit: invariants_md
    path "analytical_validity_invariants.json", emit: invariants_json

    script:
    def has_map = map_file && !(map_file instanceof List && map_file.isEmpty()) && !(map_file.name in ['NO_MAP', 'NO_FILE'])
    def map_arg = has_map ? "--map-file \"${map_file}\"" : ""
    def restrict_arg = params.get('restrict_combos_to_truth_samples', false) ? "--restrict-to-truth-samples" : ""
    """
    python3 "${projectDir}/bin/evaluate_analytical_validity_stages_by_combo.py" \\
        --results-dir "${params.outdir}" \\
        --truth-bed "${truth_bed}" \\
        --probes-bed "${probes_bed}" \\
        ${map_arg} \\
        ${restrict_arg} \\
        --include-clinical-af \\
        --output-tsv analytical_validity_stages_192_combos.tsv \\
        --output-invariant-md analytical_validity_invariants_report.md \\
        --output-invariant-json analytical_validity_invariants.json
    """
}

// ---------------------------------------------------------------------------------
// SUB-WORKFLOW: EVALUATE_COMPARATIVE (Multi-axis performance reporting)
// ---------------------------------------------------------------------------------
workflow EVALUATE_COMPARATIVE {
    take:
    labeled_vcf_ch  // channel of tuple: [ val(label), path(vcf) ]
    truth_bed
    probes_bed

    main:
    def map_file_in = (params.get('map_file', false) && file(params.map_file).exists()) ? file(params.map_file) : []
    VCF_TO_BED_COMP(labeled_vcf_ch)
    grouped_beds = VCF_TO_BED_COMP.out.bed.groupTuple()
    COMBINE_BEDS_COMP(grouped_beds)
    EVALUATE_CALLER_COMP(COMBINE_BEDS_COMP.out.combined_bed, truth_bed, probes_bed, map_file_in)

    emit:
    performance_reports = EVALUATE_CALLER_COMP.out.report
}
