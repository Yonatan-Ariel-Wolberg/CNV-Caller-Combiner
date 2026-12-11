#!/usr/bin/env bash

# =============================================================================
# MASTER SBATCH SCRIPT: 12-SUITE BENCHMARK WITH TARGET-AWARE PROBE-LENGTH HARMONISATION
# =============================================================================
# Implements Hybrid Capture Lander-Waterman Quality Score Normalisation:
#   Phi(N_probes, L) = sqrt(N_probes) * clip(sqrt((L / N_probes) / L_ref), 0.5, 2.0)
#
# Suite Architecture:
# - 2 Target BED Designs (Control Sanger vs. Mosdepth Consensus)
# - 3 Filtering Profiles (Balanced, Max Sensitivity, High Precision)
# - 2 Consensus SV Mergers (Truvari & SURVIVOR)
# - CatBoost In Silico Validation (Pathway B) -> Cohort AF Filtering -> AnnotSV ACMG
# =============================================================================

#SBATCH --job-name=lw-probe-harmonised-12-suites
#SBATCH --output=/spaces/ywolberg/probe-length-harmonised-12-suites/slurm-%x-%j.out
#SBATCH --error=/spaces/ywolberg/probe-length-harmonised-12-suites/slurm-%x-%j.err
#SBATCH --partition=batch
#SBATCH --time=96:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --nodes=1
#SBATCH --exclude=n05,n06,n18,n26,n28,n31
#SBATCH --signal=B:TERM@300
#SBATCH --requeue

set -euo pipefail

# >>> CNV-CALLER-COMBINER CHECKPOINT GUARD >>>
_CKPT_LIB=""
for _cand in \
    "${CNV_PIPELINE_DIR:-}/bin/lib/slurm_checkpoint.sh" \
    "${SLURM_SUBMIT_DIR:-}/bin/lib/slurm_checkpoint.sh" \
    "${SLURM_SUBMIT_DIR:-}/../bin/lib/slurm_checkpoint.sh" \
    "${HOME:-}/CNV-Caller-Combiner/bin/lib/slurm_checkpoint.sh" \
    "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." 2>/dev/null && pwd)/bin/lib/slurm_checkpoint.sh"; do
    if [[ -n "${_cand}" && -f "${_cand}" ]]; then
        _CKPT_LIB="${_cand}"
        break
    fi
done
if [[ -n "${_CKPT_LIB}" ]]; then
    # shellcheck disable=SC1090
    source "${_CKPT_LIB}"
    CKPT_DIR="${CKPT_DIR:-${SLURM_SUBMIT_DIR:-.}/.sbatch_checkpoints}"
CKPT_STAGE="${CKPT_STAGE:-run-workflow-12-suites-probe-length-harmonisation}"
    ckpt_init "${CKPT_DIR}" "${CKPT_STAGE}" "${MAX_RESTARTS:-5}" "${CKPT_GRACE_SEC:-240}"
    CKPT_AUTO_MARK_ON_SUCCESS=1
    ckpt_guard_done
fi
# <<< CNV-CALLER-COMBINER CHECKPOINT GUARD <<<

# -----------------------------------------------------------------------------
# Base Directories & Cache Setup
# -----------------------------------------------------------------------------
BASE_OUTDIR="/spaces/ywolberg/probe-length-harmonised-12-suites"
WORKDIR="/spaces/ywolberg/probe-length-harmonised-12-suites/work"
CACHE_DIR="/spaces/ywolberg/nxf_cache"

mkdir -p "${BASE_OUTDIR}" "${WORKDIR}" "${CACHE_DIR}" "${BASE_OUTDIR}/.nxf_home"
export NXF_HOME="${BASE_OUTDIR}/.nxf_home"
export NXF_SINGULARITY_CACHEDIR="${CACHE_DIR}"
export NXF_ANSI_LOG=false

# -----------------------------------------------------------------------------
# HPC Environment Modules & Virtual Environment
# -----------------------------------------------------------------------------
module load java/21 nextflow/25.10 samtools/1.23 bedtools/2.30.0 SURVIVOR/1.0.7 || true
if [ -f "/home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/.venv/bin/activate" ]; then
    source /home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/.venv/bin/activate
fi

cd /spaces/ywolberg/CNV-Caller-Combiner

# Clean any stale locks in nextflow cache safely
python3 /spaces/ywolberg/CNV-Caller-Combiner/bin/nxf_lock_manager.py clean --force || true

# -----------------------------------------------------------------------------
# Input Samplesheet Verification (Reuses Converted BAMs)
# -----------------------------------------------------------------------------
BAM_SAMPLESHEET="${BASE_OUTDIR}/samplesheet_bams.tsv"
if [ -f "/spaces/ywolberg/qc-gated-cnv-combiner/samplesheet_bams_qc_passed.tsv" ]; then
    cp "/spaces/ywolberg/qc-gated-cnv-combiner/samplesheet_bams_qc_passed.tsv" "${BAM_SAMPLESHEET}"
elif [ -f "/spaces/ywolberg/qc-gated-cnv-combiner/samplesheet_bams_qc_gated.tsv" ]; then
    cp "/spaces/ywolberg/qc-gated-cnv-combiner/samplesheet_bams_qc_gated.tsv" "${BAM_SAMPLESHEET}"
else
    cp "/spaces/ywolberg/2-test-cnv-caller-combiner/samplesheet_bams.tsv" "${BAM_SAMPLESHEET}"
fi
echo "Total samples in samplesheet: $(($(wc -l < "${BAM_SAMPLESHEET}") - 1))"

# =============================================================================
# EXECUTION HELPER FUNCTION
# =============================================================================
run_suite() {
    local phase_name="$1"
    local params_file="$2"
    local merger="$3"
    local out_subdir="$4"
    local profile="$5"
    local extra_args="${6:-}"

    echo "=========================================================================="
    echo " RUNNING: ${phase_name}"
    echo " Merger: ${merger} | Profile: ${profile}"
    echo " Strategy: Target-Aware Probe-Length Harmonisation (Lander-Waterman)"
    echo " Start: $(date)"
    echo "=========================================================================="
    python3 /spaces/ywolberg/CNV-Caller-Combiner/bin/nxf_lock_manager.py clean --force || true

    nextflow run cnv-caller-combiner.nf \
      -profile "wits,medium,${profile}" \
      -params-file "${params_file}" \
      --workflow local \
      --merger_mode "${merger}" \
      --enable_probe_length_harmonisation \
      --consensus_bed "/spaces/ywolberg/DECIPHERING_DD_DATA/DDD_UK_DATA/mosdepth/ddduk_karyotypic_consensus.bed" \
      --samplesheet_bams "${BAM_SAMPLESHEET}" \
      --outdir "${BASE_OUTDIR}/${out_subdir}" \
      -w "${WORKDIR}" \
      ${extra_args} \
      -resume

    # Dynamically compile quality and performance reports directly from empirical run outputs
    if [ -f "/spaces/ywolberg/CNV-Caller-Combiner/bin/render_quality_and_performance_reports.py" ]; then
        python3 /spaces/ywolberg/CNV-Caller-Combiner/bin/render_quality_and_performance_reports.py \
          --results-dir "${BASE_OUTDIR}/${out_subdir}" || true
    fi
}

# =============================================================================
# SUITE A: CONTROL TARGET BED (Sanger Design: probes_sanger.bed)
# =============================================================================
echo "Starting Suite A: Sanger Control Target BED Benchmarks..."

run_suite "Suite A1: Control - Balanced (Truvari)" \
  "params/ddd-uk/params-local-2-test-control-balanced.json" "truvari" "control/balanced_truvari" "balanced"

run_suite "Suite A2: Control - Balanced (SURVIVOR)" \
  "params/ddd-uk/params-local-2-test-control-balanced.json" "survivor" "control/balanced_survivor" "balanced"

run_suite "Suite A3: Control - Max Sensitivity (Truvari)" \
  "params/ddd-uk/params-local-2-test-control-max-sensitivity.json" "truvari" "control/max_sens_truvari" "max_sensitivity"

run_suite "Suite A4: Control - Max Sensitivity (SURVIVOR)" \
  "params/ddd-uk/params-local-2-test-control-max-sensitivity.json" "survivor" "control/max_sens_survivor" "max_sensitivity"

run_suite "Suite A5: Control - High Precision (Truvari)" \
  "params/ddd-uk/params-local-2-test-control-high-precision.json" "truvari" "control/high_prec_truvari" "high_precision"

run_suite "Suite A6: Control - High Precision (SURVIVOR)" \
  "params/ddd-uk/params-local-2-test-control-high-precision.json" "survivor" "control/high_prec_survivor" "high_precision"

# =============================================================================
# SUITE B: MOSDEPTH CONSENSUS TARGET BED (ddduk_karyotypic_consensus.bed)
# =============================================================================
echo "Starting Suite B: Mosdepth Consensus Target BED Benchmarks..."
MOSDEPTH_BED="/spaces/ywolberg/DECIPHERING_DD_DATA/DDD_UK_DATA/mosdepth/ddduk_karyotypic_consensus.bed"
MOSDEPTH_EXTRA_ARGS="--probes ${MOSDEPTH_BED} --probes_bed ${MOSDEPTH_BED} --targets ${MOSDEPTH_BED} --exome_targets ${MOSDEPTH_BED}"

run_suite "Suite B1: Mosdepth - Balanced (Truvari)" \
  "params/ddd-uk/params-local-2-test-mosdepth-balanced.json" "truvari" "mosdepth/balanced_truvari" "balanced" "${MOSDEPTH_EXTRA_ARGS}"

run_suite "Suite B2: Mosdepth - Balanced (SURVIVOR)" \
  "params/ddd-uk/params-local-2-test-mosdepth-balanced.json" "survivor" "mosdepth/balanced_survivor" "balanced" "${MOSDEPTH_EXTRA_ARGS}"

run_suite "Suite B3: Mosdepth - Max Sensitivity (Truvari)" \
  "params/ddd-uk/params-local-2-test-mosdepth-max-sensitivity.json" "truvari" "mosdepth/max_sens_truvari" "max_sensitivity" "${MOSDEPTH_EXTRA_ARGS}"

run_suite "Suite B4: Mosdepth - Max Sensitivity (SURVIVOR)" \
  "params/ddd-uk/params-local-2-test-mosdepth-max-sensitivity.json" "survivor" "mosdepth/max_sens_survivor" "max_sensitivity" "${MOSDEPTH_EXTRA_ARGS}"

run_suite "Suite B5: Mosdepth - High Precision (Truvari)" \
  "params/ddd-uk/params-local-2-test-mosdepth-high-precision.json" "truvari" "mosdepth/high_prec_truvari" "high_precision" "${MOSDEPTH_EXTRA_ARGS}"

run_suite "Suite B6: Mosdepth - High Precision (SURVIVOR)" \
  "params/ddd-uk/params-local-2-test-mosdepth-high-precision.json" "survivor" "mosdepth/high_prec_survivor" "high_precision" "${MOSDEPTH_EXTRA_ARGS}"

# =============================================================================
# COMPARATIVE STATISTICAL SIGNIFICANCE ENGINE
# =============================================================================
echo "Running Comparative Statistical Significance Engine..."
mkdir -p "${BASE_OUTDIR}/benchmarks"
python3 /spaces/ywolberg/CNV-Caller-Combiner/bin/compare_pipeline_benchmarks.py \
    --input-eval-dir "${BASE_OUTDIR}" \
    --output-tsv "${BASE_OUTDIR}/benchmarks/pipeline_statistical_comparisons.tsv" \
    --output-report "${BASE_OUTDIR}/benchmarks/pipeline_statistical_significance_report.md" \
    --bootstrap-iterations 1000 \
    --seed 42 || echo "Warning: Statistical comparison engine encountered an issue, proceeding to completion."

echo "All 12 suites completed with Target-Aware Probe-Length Harmonisation at: $(date)"
