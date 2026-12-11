#!/usr/bin/env bash
#SBATCH --job-name=ddduk-pg-stage2-local
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=96:00:00
#SBATCH --exclude=n05,n06,n11,n18,n26,n31,n43
#SBATCH --output=/spaces/ywolberg/ddduk_pangenome_90/slurm-%x-%j.out
#SBATCH --error=/spaces/ywolberg/ddduk_pangenome_90/slurm-%x-%j.err
#SBATCH --signal=B:TERM@300
#SBATCH --requeue

# ==============================================================================
# DDD-UK 90-Sample HPRC v2.1 Pangenome 6-Caller + CatBoost pg_* Suite — STAGE 2
#   - Chained via --dependency=afterok:<STAGE1_JOBID>
#   - Runs full 6 local callers + SvABA + Truvari + 12 pg_* CatBoost + AnnotSV
#     + split ClassifyCNV on Stage 1's uniformly pangenome-realigned 90 BAMs.
# ==============================================================================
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
CKPT_STAGE="${CKPT_STAGE:-run_ddduk_pangenome_stage2_local}"
    ckpt_init "${CKPT_DIR}" "${CKPT_STAGE}" "${MAX_RESTARTS:-5}" "${CKPT_GRACE_SEC:-240}"
    CKPT_AUTO_MARK_ON_SUCCESS=1
    ckpt_guard_done
fi
# <<< CNV-CALLER-COMBINER CHECKPOINT GUARD <<<

WORKTREE_DIR="/spaces/ywolberg/CNV-Caller-Combiner-pangenome-worktree"
BASE_DIR="/spaces/ywolberg/ddduk_pangenome_90"
OUTDIR="${BASE_DIR}/stage2_local"
WORKDIR="${BASE_DIR}/work_stage2"
PARAMS_FILE="${WORKTREE_DIR}/params/ddd-uk/params-ddduk-pangenome-stage2-local.json"
SAMPLESHEET_IN="${BASE_DIR}/stage1_realign/samplesheet_pangenome_bams.tsv"
CERTIFIED_SAMPLES="${WORKTREE_DIR}/data/certified_reference_samples.txt"
CONSENSUS_BED="/spaces/ywolberg/DECIPHERING_DD_DATA/DDD_UK_DATA/mosdepth/ddduk_karyotypic_consensus.bed"

mkdir -p "${BASE_DIR}" "${OUTDIR}" "${WORKDIR}" "${OUTDIR}/.nxf_home"
cd "${OUTDIR}"

if [ -f /etc/profile.d/modules.sh ]; then
    source /etc/profile.d/modules.sh
fi
module load java/21 nextflow/25.10 samtools/1.23 bedtools/2.30.0 SURVIVOR/1.0.7 || true
export PATH="/opt/exp_soft/bioinf/nextflow/25.10:${PATH}"
if [ -f "/home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/.venv/bin/activate" ]; then
    source /home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/.venv/bin/activate
fi

export NXF_HOME="${OUTDIR}/.nxf_home"
export NXF_OPTS="-Xms4g -Xmx20g -Djdk.lang.Process.launchMechanism=VFORK"
export NXF_APPTAINER_CACHEDIR="/spaces/ywolberg/nxf_cache"
export NXF_SINGULARITY_CACHEDIR="/spaces/ywolberg/nxf_cache"
export NXF_ANSI_LOG=false
export EXOMEDEPTH_REFERENCE_SAMPLES="${CERTIFIED_SAMPLES}"
export CANOES_REFERENCE_SAMPLES="${CERTIFIED_SAMPLES}"
export CONSENSUS_BED="${CONSENSUS_BED}"

for req in "${PARAMS_FILE}" "${SAMPLESHEET_IN}" "${CERTIFIED_SAMPLES}"; do
    [ -s "${req}" ] || { echo "ERROR: Missing required input: ${req}" >&2; exit 2; }
done
N_ROWS=$(($(wc -l < "${SAMPLESHEET_IN}") - 1))
[ "${N_ROWS}" -eq 90 ] || { echo "ERROR: Expected 90 rows in ${SAMPLESHEET_IN}, got ${N_ROWS}" >&2; exit 3; }

echo "========================================================================"
echo "DDD-UK 90-Sample Pangenome Local Benchmark (Stage 2) started: $(date)"
echo "Host: $(hostname) | Worktree: ${WORKTREE_DIR} | Samples: ${N_ROWS}"
echo "========================================================================"

nextflow run "${WORKTREE_DIR}/main.nf" \
    -profile "wits,medium,balanced,denet" \
    -params-file "${PARAMS_FILE}" \
    --max_queue_size 35 \
    -w "${WORKDIR}" \
    -resume

if [ -f "${WORKTREE_DIR}/bin/render_quality_and_performance_reports.py" ]; then
    python3 "${WORKTREE_DIR}/bin/render_quality_and_performance_reports.py" \
        --results-dir "${OUTDIR}" || true
fi

echo "========================================================================"
echo "DDD-UK 90-Sample Pangenome Stage 2 completed cleanly: $(date)"
echo "Outputs: ${OUTDIR}"
echo "========================================================================"
