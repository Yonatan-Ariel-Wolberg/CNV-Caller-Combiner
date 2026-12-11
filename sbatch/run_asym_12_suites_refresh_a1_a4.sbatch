#!/usr/bin/env bash

# =============================================================================
# FOLLOW-UP SBATCH SCRIPT: REFRESH SUITES A1-A4 UNDER POST-WAVES-A-C CODEBASE
# =============================================================================
# Queued via --dependency=afterok:7880737 so it runs automatically once the
# main 12-suite job (7880737) completes Suites A5, A6, and B1-B6.
#
# Why this follow-up is needed:
#   Job 7880737 skipped Suites A1-A4 because legacy pre-Waves-A-C reports from
#   job 7802387 (24 Nov 2026) already existed in control/{balanced,max_sens}_*.
#   This script archives those 4 legacy output directories (preserving full
#   historical provenance without deleting anything), retains the shared
#   Nextflow work cache (-resume), and re-executes Suites A1-A4 under the
#   remediated Waves A-C codebase (Stage 4 GATK-gCNV --targets-overlap 1,
#   Truvari CollapseId concordance, Stage 12 CatBoost VCF writer, Stage 13
#   exact variant-key filter, and Stage 15 ClassifyCNV BCF header).
# =============================================================================

#SBATCH --job-name=asym-refresh-a1-a4
#SBATCH --output=/spaces/ywolberg/asymmetric-penalised-12-suites-90samples/slurm-%x-%j.out
#SBATCH --error=/spaces/ywolberg/asymmetric-penalised-12-suites-90samples/slurm-%x-%j.err
#SBATCH --partition=batch
#SBATCH --time=72:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --nodes=1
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
CKPT_STAGE="${CKPT_STAGE:-run_asym_12_suites_refresh_a1_a4}"
    ckpt_init "${CKPT_DIR}" "${CKPT_STAGE}" "${MAX_RESTARTS:-5}" "${CKPT_GRACE_SEC:-240}"
    CKPT_AUTO_MARK_ON_SUCCESS=1
    ckpt_guard_done
fi
# <<< CNV-CALLER-COMBINER CHECKPOINT GUARD <<<

# -----------------------------------------------------------------------------
# Base Directories & Cache Setup (Shared with 7880737 for -resume Cache Reuse)
# -----------------------------------------------------------------------------
BASE_OUTDIR="/spaces/ywolberg/asymmetric-penalised-12-suites-90samples"
WORKDIR="/spaces/ywolberg/asymmetric-penalised-12-suites-90samples/work"
CACHE_DIR="${HOME}/.apptainer/cache"
ARCHIVE_DIR="${BASE_OUTDIR}/archive_pre_waves_abc_7802387_$(date +%Y%m%d_%H%M%S)"

mkdir -p "${BASE_OUTDIR}" "${WORKDIR}" "${CACHE_DIR}" "${HOME}/.nextflow" "${ARCHIVE_DIR}"
# Keep NXF_HOME and container SIF cache on /home NFS (immune to transient /spaces BeeGFS ECOMM & SquashFS read errors)
export NXF_HOME="${HOME}/.nextflow"
export NXF_SINGULARITY_CACHEDIR="${CACHE_DIR}"
export NXF_APPTAINER_CACHEDIR="${CACHE_DIR}"
export NXF_ANSI_LOG=false

# -----------------------------------------------------------------------------
# HPC Environment Modules & Virtual Environment
# -----------------------------------------------------------------------------
module load java/21 nextflow/25.10 samtools/1.23 bedtools/2.30.0 SURVIVOR/1.0.7 || true
if [ -f "/home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/.venv/bin/activate" ]; then
    source /home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/.venv/bin/activate
fi

cd /home/ywolberg/CNV-Caller-Combiner

# Clean orphaned Nextflow LevelDB locks & stale Apptainer pull locks/partials safely (self-job aware; never clobbers sibling runs)
python3 /home/ywolberg/CNV-Caller-Combiner/bin/nxf_lock_manager.py clean --include-cache --cache-dir "${CACHE_DIR}" || true
# Atomically sync any verified SIF images present in mirror /spaces/$USER/nxf_cache into ${CACHE_DIR}
if [ -d "/spaces/${USER}/nxf_cache" ]; then
    python3 /home/ywolberg/CNV-Caller-Combiner/bin/nxf_lock_manager.py cache-sync --src "/spaces/${USER}/nxf_cache" --dst "${CACHE_DIR}" || true
fi

# -----------------------------------------------------------------------------
# Input Samplesheet & Asymmetric Reference Configuration (All 90 Exomes)
# -----------------------------------------------------------------------------
BAM_SAMPLESHEET="/spaces/ywolberg/2-test-cnv-caller-combiner/samplesheet_bams.tsv"
PENALTIES_TSV="/home/ywolberg/CNV-Caller-Combiner/data/sample_qc_penalties.tsv"
CERTIFIED_SAMPLES="/home/ywolberg/CNV-Caller-Combiner/data/certified_reference_samples.txt"
CONSENSUS_BED="/spaces/ywolberg/DECIPHERING_DD_DATA/DDD_UK_DATA/mosdepth/ddduk_karyotypic_consensus.bed"

if [ ! -f "${PENALTIES_TSV}" ] || [ ! -f "${CERTIFIED_SAMPLES}" ]; then
    echo "ERROR: Missing penalties or certified reference samples file." >&2
    exit 1
fi

export EXOMEDEPTH_REFERENCE_SAMPLES="${CERTIFIED_SAMPLES}"
export CANOES_REFERENCE_SAMPLES="${CERTIFIED_SAMPLES}"
export CONSENSUS_BED="${CONSENSUS_BED}"

# Option 1 (Paired Factorial Design): Reuse verified post-patch Stage 4 raw caller VCFs,
# CNVkit .cnr ratios, and SvABA SV VCFs from completed Suite A5 (control/high_prec_truvari)
# so all 6 Control Suites (A1-A6) start from the exact same Stage 4 callset (zero MCMC jitter).
PREBUILT_STAGE4_DIR="${BASE_OUTDIR}/control/high_prec_truvari"
if [ ! -d "${PREBUILT_STAGE4_DIR}/out_GCNV/vcfs" ] || [ ! -d "${PREBUILT_STAGE4_DIR}/out_CANOES/vcfs" ]; then
    echo "ERROR: Prebuilt Stage 4 directory missing expected caller VCFs: ${PREBUILT_STAGE4_DIR}" >&2
    exit 1
fi

echo "=========================================================================="
echo " ASYMMETRIC PENALISED SUITES A1-A4 POST-WAVES-A-C REFRESH (OPTION 1)"
echo " Start: $(date)"
echo " Reusing frozen Stage 4 raw VCFs from: ${PREBUILT_STAGE4_DIR}"
echo " Archive directory for legacy 7802387 outputs: ${ARCHIVE_DIR}"
echo "=========================================================================="

# =============================================================================
# EXECUTION HELPER FUNCTION
# =============================================================================
refresh_suite() {
    local phase_name="$1"
    local params_file="$2"
    local merger="$3"
    local out_subdir="$4"
    local profile="$5"
    local extra_args="${6:-}"

    local suite_path="${BASE_OUTDIR}/${out_subdir}"

    # Skip if already refreshed under Waves A-C (idempotent on retry)
    if [ -f "${suite_path}/.waves_abc_refreshed" ] && \
       [ -s "${suite_path}/performance_metrics_comprehensive_report.md" ] && \
       [ -s "${suite_path}/quality_metrics_comprehensive_report.md" ]; then
        echo "=========================================================================="
        echo " SKIPPING ALREADY-REFRESHED (Waves A-C): ${phase_name} (${out_subdir})"
        echo "=========================================================================="
        return 0
    fi

    # Safely archive legacy pre-Waves-A-C suite output so published files are clean
    if [ -d "${suite_path}" ]; then
        echo "Archiving legacy ${out_subdir} -> ${ARCHIVE_DIR}/${out_subdir}"
        mkdir -p "$(dirname "${ARCHIVE_DIR}/${out_subdir}")"
        mv "${suite_path}" "${ARCHIVE_DIR}/${out_subdir}"
    fi

    echo "=========================================================================="
    echo " REFRESHING: ${phase_name}"
    echo " Merger: ${merger} | Profile: ${profile}"
    echo " Output: ${suite_path}"
    echo " Start: $(date)"
    echo "=========================================================================="
    python3 /home/ywolberg/CNV-Caller-Combiner/bin/nxf_lock_manager.py clean --include-cache --cache-dir "${CACHE_DIR}" || true

    nextflow run cnv-caller-combiner.nf \
      -profile "wits,medium,${profile}" \
      -params-file "${params_file}" \
      --workflow local \
      --prebuilt_caller_vcfs "${PREBUILT_STAGE4_DIR}" \
      --merger_mode "${merger}" \
      --enable_probe_length_harmonisation \
      --sample_qc_penalties "${PENALTIES_TSV}" \
      --reference_samples "${CERTIFIED_SAMPLES}" \
      --consensus_bed "${CONSENSUS_BED}" \
      --samplesheet_bams "${BAM_SAMPLESHEET}" \
      --outdir "${suite_path}" \
      -w "${WORKDIR}" \
      ${extra_args} \
      -resume

    # Re-render empirical quality and performance reports
    if [ -f "/home/ywolberg/CNV-Caller-Combiner/bin/render_quality_and_performance_reports.py" ]; then
        python3 /home/ywolberg/CNV-Caller-Combiner/bin/render_quality_and_performance_reports.py \
          --results-dir "${suite_path}" || true
    fi

    # Live-ingest refreshed empirical metrics into SQLite manifest
    if [ -f "/home/ywolberg/CNV-Caller-Combiner/bin/ingest_suite_metrics_to_sqlite.py" ]; then
        python3 /home/ywolberg/CNV-Caller-Combiner/bin/ingest_suite_metrics_to_sqlite.py \
          --suite-dir "${suite_path}" \
          --suite-code "${phase_name%%:*}" \
          --qc-mode "Cohort QC Penalised" \
          --db "/home/ywolberg/CNV-Caller-Combiner/data/cnv_benchmark_manifest.sqlite" || true
    fi

    # Mark suite as refreshed under post-Waves-A-C codebase
    date -u +"%Y-%m-%dT%H:%M:%SZ" > "${suite_path}/.waves_abc_refreshed"
}

# =============================================================================
# REFRESH LEGACY CONTROL SUITES A1-A4 ONLY (A5, A6, B1-B6 UNTOUCHED)
# =============================================================================
refresh_suite "Suite A1: Control - Balanced (Truvari)" \
  "params/ddd-uk/params-local-2-test-control-balanced.json" "truvari" "control/balanced_truvari" "balanced"

refresh_suite "Suite A2: Control - Balanced (SURVIVOR)" \
  "params/ddd-uk/params-local-2-test-control-balanced.json" "survivor" "control/balanced_survivor" "balanced"

refresh_suite "Suite A3: Control - Max Sensitivity (Truvari)" \
  "params/ddd-uk/params-local-2-test-control-max-sensitivity.json" "truvari" "control/max_sens_truvari" "max_sensitivity"

refresh_suite "Suite A4: Control - Max Sensitivity (SURVIVOR)" \
  "params/ddd-uk/params-local-2-test-control-max-sensitivity.json" "survivor" "control/max_sens_survivor" "max_sensitivity"

echo "=========================================================================="
echo " SUITES A1-A4 POST-WAVES-A-C REFRESH COMPLETED SUCCESSFULLY!"
echo " Completed: $(date)"
echo "=========================================================================="
