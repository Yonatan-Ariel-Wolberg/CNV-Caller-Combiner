#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// ================================================================================
//  EVALUATE SCORE SEPARATED MODULE
//  Assess CNV caller performance on AnnotSV ACMG Score-Separated CSV files
//  at the probe level against a truth set and capture target probes.
// ================================================================================

// 1. Declare all parameters with null defaults (must be supplied via -params-file JSON or CLI)
params.control_csv_glob = null
params.mosdepth_csv_glob = null
params.map_file = null
params.truth_bed = null
params.control_probes_bed = null
params.mosdepth_probes_bed = null
params.outdir = null

// 2. Validate input and exit gracefully if requirements are not met
if (!params.map_file || !file(params.map_file).exists()) {
    log.error "Missing or invalid parameter: params.map_file = ${params.map_file}"
    exit 1
}
if (!params.truth_bed || !file(params.truth_bed).exists()) {
    log.error "Missing or invalid parameter: params.truth_bed = ${params.truth_bed}"
    exit 1
}
if (!params.control_probes_bed || !file(params.control_probes_bed).exists()) {
    log.error "Missing or invalid parameter: params.control_probes_bed = ${params.control_probes_bed}"
    exit 1
}
if (!params.mosdepth_probes_bed || !file(params.mosdepth_probes_bed).exists()) {
    log.error "Missing or invalid parameter: params.mosdepth_probes_bed = ${params.mosdepth_probes_bed}"
    exit 1
}

// ---------------------------------------------------------------------------------
// Process: Evaluate performance on a single ACMG score CSV
// ---------------------------------------------------------------------------------
process EVALUATE_ACMG_CSV {
    tag "${workflow_type}-${csv.baseName}"
    publishDir "${params.outdir}/${workflow_type}", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple path(csv), val(workflow_type), path(probes_bed)
    path map_file
    path truth_bed

    output:
    path "*_performance_report.txt", emit: report

    script:
    def base_name = csv.baseName
    """
    #!/bin/bash
    set -euo pipefail
    python3 "${baseDir}/evaluate_separated_helper.py" \\
        --input-csv "${csv}" \\
        --map-file "${map_file}" \\
        --truth-bed "${truth_bed}" \\
        --probes-bed "${probes_bed}" \\
        --workflow-type "${workflow_type}" \\
        --output "${base_name}_performance_report.txt"
    """
    stub:
    """
    #!/bin/bash
    set -euo pipefail
    touch "${csv.baseName}_performance_report.txt"
    """
}

// ---------------------------------------------------------------------------------
// Main workflow execution
// ---------------------------------------------------------------------------------
workflow {
    // Collect all Control CSVs that match the glob pattern and pair with metadata
    control_csvs_ch = Channel.fromPath(params.control_csv_glob)
        .map { csv -> tuple(csv, 'Control', file(params.control_probes_bed)) }

    // Collect all Mosdepth CSVs that match the glob pattern and pair with metadata
    mosdepth_csvs_ch = Channel.fromPath(params.mosdepth_csv_glob)
        .map { csv -> tuple(csv, 'Mosdepth', file(params.mosdepth_probes_bed)) }

    // Merge both channels to process them in parallel
    all_csvs_ch = control_csvs_ch.concat(mosdepth_csvs_ch)

    // Execute evaluation
    EVALUATE_ACMG_CSV(all_csvs_ch, file(params.map_file), file(params.truth_bed))
}
