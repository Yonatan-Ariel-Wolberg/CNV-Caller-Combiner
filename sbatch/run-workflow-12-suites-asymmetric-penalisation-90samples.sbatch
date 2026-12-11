#!/usr/bin/env bash

# =============================================================================
# MASTER SBATCH SCRIPT: 12-SUITE BENCHMARK WITH ASYMMETRIC REFERENCE-QUERY
# PENALISATION ACROSS ALL 90 EXOMES (63 CERTIFIED CORE + 27 QUERY LIBRARIES)
# =============================================================================
# Implements:
# 1. Asymmetric Reference Model: Frozen reference controls from certified samples
# 2. Continuous Sample QC Integrity Penalisation: Omega_j in [0.10, 1.00]
# 3. Hybrid Capture Lander-Waterman Target-Aware Probe-Length Harmonisation
# 4. Full 12-Suite Factorial Benchmark:
#    - 2 Target BEDs (Control Sanger vs. Mosdepth Consensus)
#    - 3 Filtering Profiles (Balanced, Max Sensitivity, High Precision)
#    - 2 Consensus SV Mergers (Truvari & SURVIVOR)
#    - Pathway B: 6-Caller Union (k >= 1) + CatBoost ML Prioritisation
# =============================================================================

#SBATCH --job-name=asym-12-suites-90samples
#SBATCH --output=/spaces/ywolberg/asymmetric-penalised-12-suites-90samples/slurm-%x-%j.out
#SBATCH --error=/spaces/ywolberg/asymmetric-penalised-12-suites-90samples/slurm-%x-%j.err
#SBATCH --partition=batch
#SBATCH --time=96:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --nodes=1
#SBATCH --exclude=n18,n26,n28,n31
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
CKPT_STAGE="${CKPT_STAGE:-run-workflow-12-suites-asymmetric-penalisation-90samples}"
    ckpt_init "${CKPT_DIR}" "${CKPT_STAGE}" "${MAX_RESTARTS:-5}" "${CKPT_GRACE_SEC:-240}"
    CKPT_AUTO_MARK_ON_SUCCESS=1
    ckpt_guard_done
fi
# <<< CNV-CALLER-COMBINER CHECKPOINT GUARD <<<

# -----------------------------------------------------------------------------
# Base Directories & Cache Setup
# -----------------------------------------------------------------------------
BASE_OUTDIR="/spaces/ywolberg/asymmetric-penalised-12-suites-90samples"
WORKDIR="/spaces/ywolberg/asymmetric-penalised-12-suites-90samples/work"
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

cd /home/ywolberg/CNV-Caller-Combiner

# Clean any stale locks in nextflow cache safely
python3 /home/ywolberg/CNV-Caller-Combiner/bin/nxf_lock_manager.py clean --force || true

# -----------------------------------------------------------------------------
# Input Samplesheet Verification (All 90 Samples)
# -----------------------------------------------------------------------------
BAM_SAMPLESHEET="/spaces/ywolberg/2-test-cnv-caller-combiner/samplesheet_bams.tsv"
PENALTIES_TSV="/home/ywolberg/CNV-Caller-Combiner/data/sample_qc_penalties.tsv"
CERTIFIED_SAMPLES="/home/ywolberg/CNV-Caller-Combiner/data/certified_reference_samples.txt"

# Re-compute penalties if missing
if [ ! -f "${PENALTIES_TSV}" ]; then
    echo "Generating sample QC penalties mapping..."
    python3 /home/ywolberg/CNV-Caller-Combiner/bin/compute_sample_qc_penalties.py \
      --qc-summary-tsv /home/ywolberg/CNV-Caller-Combiner/qc_results_ddd_uk/summary_report/qc_summary_report.csv \
      --output-tsv "${PENALTIES_TSV}" \
      --certified-samples-out "${CERTIFIED_SAMPLES}"
fi

echo "Total samples in samplesheet: $(($(wc -l < "${BAM_SAMPLESHEET}") - 1))"
echo "Certified Tier 1 reference controls: $(wc -l < "${CERTIFIED_SAMPLES}")"

# Export reference controls for caller scripts
export EXOMEDEPTH_REFERENCE_SAMPLES="${CERTIFIED_SAMPLES}"
export CANOES_REFERENCE_SAMPLES="${CERTIFIED_SAMPLES}"

# Target Tractability Consensus BED for downstream CatBoost soft penalisation
CONSENSUS_BED="/spaces/ywolberg/DECIPHERING_DD_DATA/DDD_UK_DATA/mosdepth/ddduk_karyotypic_consensus.bed"
export CONSENSUS_BED="${CONSENSUS_BED}"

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

    # Skip suites whose final performance report has already been generated
    if [ -s "${BASE_OUTDIR}/${out_subdir}/performance_metrics_comprehensive_report.md" ] && \
       [ -s "${BASE_OUTDIR}/${out_subdir}/quality_metrics_comprehensive_report.md" ]; then
        echo "=========================================================================="
        echo " SKIPPING ALREADY-COMPLETED: ${phase_name} (${out_subdir})"
        echo "=========================================================================="
        return 0
    fi

    echo "=========================================================================="
    echo " RUNNING: ${phase_name}"
    echo " Merger: ${merger} | Profile: ${profile}"
    echo " Strategy: Asymmetric Reference-Query Calling with Sample QC Penalties"
    echo " Start: $(date)"
    echo "=========================================================================="
    python3 /home/ywolberg/CNV-Caller-Combiner/bin/nxf_lock_manager.py clean --force || true

    nextflow run cnv-caller-combiner.nf \
      -profile "wits,medium,${profile}" \
      -params-file "${params_file}" \
      --workflow local \
      --merger_mode "${merger}" \
      --enable_probe_length_harmonisation \
      --sample_qc_penalties "${PENALTIES_TSV}" \
      --reference_samples "${CERTIFIED_SAMPLES}" \
      --consensus_bed "${CONSENSUS_BED}" \
      --samplesheet_bams "${BAM_SAMPLESHEET}" \
      --outdir "${BASE_OUTDIR}/${out_subdir}" \
      -w "${WORKDIR}" \
      ${extra_args} \
      -resume

    # Dynamically compile quality and performance reports directly from empirical run outputs
    if [ -f "/home/ywolberg/CNV-Caller-Combiner/bin/render_quality_and_performance_reports.py" ]; then
        python3 /home/ywolberg/CNV-Caller-Combiner/bin/render_quality_and_performance_reports.py \
          --results-dir "${BASE_OUTDIR}/${out_subdir}" || true
    fi
    # Ingest empirical metrics live into SQLite database
    if [ -f "/home/ywolberg/CNV-Caller-Combiner/bin/ingest_suite_metrics_to_sqlite.py" ]; then
        python3 /home/ywolberg/CNV-Caller-Combiner/bin/ingest_suite_metrics_to_sqlite.py           --suite-dir "${BASE_OUTDIR}/${out_subdir}"           --suite-code "${phase_name%%:*}"           --qc-mode "Cohort QC Penalised"           --db "/home/ywolberg/CNV-Caller-Combiner/data/cnv_benchmark_manifest.sqlite" || true
    fi
}

# =============================================================================
# SUITE A: CONTROL TARGET BED (Sanger Design: probes_sanger.bed)
# =============================================================================
echo "Starting Suite A: Sanger Control Target BED Benchmarks (90 samples)..."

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
echo "Starting Suite B: Mosdepth Consensus Target BED Benchmarks (90 samples)..."

run_suite "Suite B1: Mosdepth - Balanced (Truvari)" \
  "params/ddd-uk/params-local-2-test-mosdepth-balanced.json" "truvari" "mosdepth/balanced_truvari" "balanced"

run_suite "Suite B2: Mosdepth - Balanced (SURVIVOR)" \
  "params/ddd-uk/params-local-2-test-mosdepth-balanced.json" "survivor" "mosdepth/balanced_survivor" "balanced"

run_suite "Suite B3: Mosdepth - Max Sensitivity (Truvari)" \
  "params/ddd-uk/params-local-2-test-mosdepth-max-sensitivity.json" "truvari" "mosdepth/max_sens_truvari" "max_sensitivity"

run_suite "Suite B4: Mosdepth - Max Sensitivity (SURVIVOR)" \
  "params/ddd-uk/params-local-2-test-mosdepth-max-sensitivity.json" "survivor" "mosdepth/max_sens_survivor" "max_sensitivity"

run_suite "Suite B5: Mosdepth - High Precision (Truvari)" \
  "params/ddd-uk/params-local-2-test-mosdepth-high-precision.json" "truvari" "mosdepth/high_prec_truvari" "high_precision"

run_suite "Suite B6: Mosdepth - High Precision (SURVIVOR)" \
  "params/ddd-uk/params-local-2-test-mosdepth-high-precision.json" "survivor" "mosdepth/high_prec_survivor" "high_precision"

echo "=========================================================================="
echo " ALL 12 FACTORIAL SUITES COMPLETED SUCCESSFULLY UNDER ASYMMETRIC CALLING!"
echo " Completed: $(date)"
echo "=========================================================================="
