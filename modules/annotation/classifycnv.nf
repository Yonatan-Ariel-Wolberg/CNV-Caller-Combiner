#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * =================================================================================================
 * MODULE: classifycnv.nf (ClassifyCNV Independent ACMG/ClinGen Pathogenicity Cross-Validation)
 * =================================================================================================
 * Purpose:
 *   Implements Part 2, Phase 6, Stage 15 independent ACMG/ClinGen rubric cross-validation using
 *   ClassifyCNV (Gurbich & Ilinsky, BMC Genomics 2020). Decoupled from modules/annotation/annotsv.nf
 *   under the Single Responsibility Principle (SRP) so ClassifyCNV can be executed, upgraded, or
 *   toggled independently of AnnotSV database downloads.
 *
 * Processes & Subworkflows:
 *   - CLASSIFYCNV_PREP_BED     : Converts annotated rare cohort VCF to 0-based 4-column BED (chrom,
 *                                start, end, DEL/DUP) under `label 'pysam'`.
 *   - CLASSIFYCNV_SCORE        : Executes ClassifyCNV.py without crash masking when configured under
 *                                `label 'annotsv'` (contains Python 3 + bedtools).
 *   - CLASSIFYCNV_ANNOTATE_VCF : Stamps independent ClassifyCNV scores/classifications (or explicit
 *                                Not_Evaluated when disabled/empty) onto the cohort VCF under
 *                                `label 'pysam'`.
 *   - RUN_CLASSIFYCNV          : 2-arg subworkflow orchestrating PREP_BED -> SCORE -> ANNOTATE_VCF
 *                                (preserves exact `take:` / `emit:` contract for callers).
 *   - runClassifyCNV           : 1-arg subworkflow wrapper staging params.classifycnv_path cleanly.
 *
 * Usage:
 *   Included by main.nf and modules/workflows/workflows.nf (Stage 15 downstream of Stage 14 AnnotSV).
 * Author/Context: CNV-Caller-Combiner Nextflow DSL2 Pipeline (Part 2, Phase 6, Stage 15)
 * =================================================================================================
 */

// -----------------------------------------------------------------------------
// Stage 15a: Convert annotated cohort VCF to 0-based 4-column ClassifyCNV BED
// -----------------------------------------------------------------------------
process CLASSIFYCNV_PREP_BED {
    tag "${run_name}"
    label 'pysam'

    input:
    tuple val(run_name), path(annotsv_vcf)

    output:
    tuple val(run_name), path(annotsv_vcf), path('calls.bed'), emit: prepared

    script:
    """
    #!/bin/bash
    set -euo pipefail

    # Convert VCF to strictly 0-based 4-column BED (chrom, start0, end, DEL|DUP only)
    python3 "${projectDir}/bin/vcf_to_classifycnv_bed.py" "${annotsv_vcf}" calls.bed
    """

    stub:
    """
    : > calls.bed
    """
}

// -----------------------------------------------------------------------------
// Stage 15b: Execute ClassifyCNV ACMG/ClinGen rubric scoring (requires bedtools)
// -----------------------------------------------------------------------------
process CLASSIFYCNV_SCORE {
    tag "${run_name}"
    label 'classifycnv'
    publishDir "${params.outdir}/consensus_classifycnv", mode: params.get('publish_dir_mode', 'copy'), overwrite: true, pattern: 'classifycnv_out/Scoresheet.txt'

    input:
    tuple val(run_name), path(annotsv_vcf), path(calls_bed)
    path classifycnv_dir

    output:
    tuple val(run_name), path(annotsv_vcf), path('classifycnv_scoresheet.handoff.txt'), path('classifycnv_mode.flag'), emit: scored_handoff
    path('classifycnv_out/Scoresheet.txt'), emit: scoresheet, optional: true

    script:
    def genome_build = (params.get('genome_build', params.get('build', 'GRCh38')).toLowerCase().contains('38')) ? 'hg38' : 'hg19'
    def classifycnv_name = params.get('classifycnv_path', '') ? file(params.classifycnv_path).name : 'ClassifyCNV.py'
    def classifycnv_staged = classifycnv_dir ? true : false
    """
    #!/bin/bash
    set -euo pipefail
    mkdir -p classifycnv_out

    # Resolve container-bundled ClassifyCNV first (or explicit staged override via params.classifycnv_path).
    # Fail loudly on error (NEVER mask crashes with '|| true').
    CLASSIFY_SCRIPT=""
    if [ "${classifycnv_staged}" = "true" ]; then
        CLASSIFY_SCRIPT="${classifycnv_dir}/${classifycnv_name}"
        if [ ! -f "\${CLASSIFY_SCRIPT}" ]; then
            echo "ERROR: Configured ClassifyCNV script not found inside staged directory: \${CLASSIFY_SCRIPT}" >&2
            exit 1
        fi
    elif [ -f "/opt/ClassifyCNV/ClassifyCNV.py" ]; then
        CLASSIFY_SCRIPT="/opt/ClassifyCNV/ClassifyCNV.py"
    fi

    if [ -n "\${CLASSIFY_SCRIPT}" ]; then
        if [ -s "${calls_bed}" ]; then
            if ! command -v bedtools >/dev/null 2>&1; then
                echo "ERROR: ClassifyCNV requires bedtools on PATH, but bedtools was not found in the active container." >&2
                exit 1
            fi
            CALLS_BED_ABS="\$(pwd)/${calls_bed}"
            OUTDIR_ABS="\$(pwd)/classifycnv_out"
            python3 "\${CLASSIFY_SCRIPT}" \\
                --infile "\${CALLS_BED_ABS}" \\
                --GenomeBuild ${genome_build} \\
                --cores ${task.cpus} \\
                --outdir "\${OUTDIR_ABS}"
            if [ ! -s classifycnv_out/Scoresheet.txt ]; then
                echo "ERROR: ClassifyCNV completed without producing classifycnv_out/Scoresheet.txt for non-empty calls.bed." >&2
                exit 1
            fi
            cp classifycnv_out/Scoresheet.txt classifycnv_scoresheet.handoff.txt
            echo "EVALUATED" > classifycnv_mode.flag
        else
            : > classifycnv_scoresheet.handoff.txt
            echo "NOT_EVALUATED" > classifycnv_mode.flag
        fi
    else
        echo "[CLASSIFYCNV_SCORE] Neither container-bundled /opt/ClassifyCNV/ClassifyCNV.py nor params.classifycnv_path found; stamping CLASSIFYCNV_CLASS=Not_Evaluated." >&2
        : > classifycnv_scoresheet.handoff.txt
        echo "NOT_EVALUATED" > classifycnv_mode.flag
    fi
    """

    stub:
    """
    mkdir -p classifycnv_out
    : > classifycnv_scoresheet.handoff.txt
    echo "NOT_EVALUATED" > classifycnv_mode.flag
    """
}

// -----------------------------------------------------------------------------
// Stage 15c: Stamp ClassifyCNV scores/classifications onto cohort VCF (pysam)
// -----------------------------------------------------------------------------
process CLASSIFYCNV_ANNOTATE_VCF {
    tag "${run_name}"
    label 'pysam'
    publishDir "${params.outdir}/consensus_classifycnv", mode: params.get('publish_dir_mode', 'copy'), overwrite: true

    input:
    tuple val(run_name), path(annotsv_vcf), path(scoresheet_handoff), path(mode_flag)

    output:
    tuple val(run_name), path('cohort.classifycnv-scored.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz'), emit: scored_vcf
    tuple val(run_name), path('cohort.classifycnv-scored.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz.tbi'), emit: scored_tbi

    script:
    def final_output = "cohort.classifycnv-scored.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz"
    """
    #!/bin/bash
    set -euo pipefail

    ANNOT_ARGS=""
    if [ "\$(cat "${mode_flag}")" = "NOT_EVALUATED" ]; then
        ANNOT_ARGS="--not-evaluated"
    fi

    # Annotate VCF with ClassifyCNV results (0-based BED coordinate + SVTYPE join)
    python3 "${projectDir}/bin/classifycnv_annotate_vcf.py" \\
        --input-vcf "${annotsv_vcf}" \\
        --classifycnv-scoresheet "${scoresheet_handoff}" \\
        --output-vcf "${final_output}" \\
        \${ANNOT_ARGS}
    """

    stub:
    def final_output = "cohort.classifycnv-scored.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz"
    """
    : > "${final_output}"
    : > "${final_output}.tbi"
    """
}

// -----------------------------------------------------------------------------
// Stage 15 subworkflow: preserves exact 2-arg take / 3-output emit contract
// -----------------------------------------------------------------------------
workflow RUN_CLASSIFYCNV {
    take:
        annotsv_vcf_ch
        classifycnv_dir
    main:
        CLASSIFYCNV_PREP_BED(annotsv_vcf_ch)
        CLASSIFYCNV_SCORE(CLASSIFYCNV_PREP_BED.out.prepared, classifycnv_dir)
        CLASSIFYCNV_ANNOTATE_VCF(CLASSIFYCNV_SCORE.out.scored_handoff)
    emit:
        scored_vcf = CLASSIFYCNV_ANNOTATE_VCF.out.scored_vcf
        scored_tbi = CLASSIFYCNV_ANNOTATE_VCF.out.scored_tbi
        scoresheet = CLASSIFYCNV_SCORE.out.scoresheet
}

// Subworkflow wrapper for Stage 15 ClassifyCNV execution (preserves 1-arg call signature)
workflow runClassifyCNV {
    take: annotsv_vcf_ch
    main:
        def c_path = params.get('classifycnv_path', '')
        def c_dir_ch = Channel.value(c_path ? file(c_path, checkIfExists: true).parent : [])
        RUN_CLASSIFYCNV(annotsv_vcf_ch, c_dir_ch)
    emit:
        scored_vcf = RUN_CLASSIFYCNV.out.scored_vcf
        scored_tbi = RUN_CLASSIFYCNV.out.scored_tbi
        scoresheet = RUN_CLASSIFYCNV.out.scoresheet
}
