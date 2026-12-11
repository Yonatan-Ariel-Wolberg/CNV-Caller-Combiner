#!/usr/bin/env bash
#SBATCH --job-name=move-results
#SBATCH --output=slurm-%x-%j.out
#SBATCH --error=slurm-%x-%j.err
#SBATCH --partition=batch
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --requeue
#SBATCH --signal=B:TERM@300
# =============================================================================
# Purpose: Relocate a completed results directory via rsync and prune empty dirs.
# Usage  : SRC_DIR=/src DST_DIR=/dst sbatch sbatch/move_results.sbatch
# Author : CNV-Caller-Combiner SLURM Utilities
# =============================================================================

set -euo pipefail

SRC_DIR="${SRC_DIR:?Set SRC_DIR to the source results directory}"
DST_DIR="${DST_DIR:?Set DST_DIR to the destination results directory}"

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
    CKPT_KEY="$(printf '%s->%s' "${SRC_DIR%/}" "${DST_DIR%/}" | sha256sum | awk '{print substr($1,1,12)}')"
CKPT_DIR="${CKPT_DIR:-${DST_DIR%/}/.sbatch_checkpoints}"
CKPT_STAGE="${CKPT_STAGE:-move_results_${CKPT_KEY}}"
    ckpt_init "${CKPT_DIR}" "${CKPT_STAGE}" "${MAX_RESTARTS:-5}" "${CKPT_GRACE_SEC:-240}"
    CKPT_AUTO_MARK_ON_SUCCESS=1
    ckpt_guard_done
fi
# <<< CNV-CALLER-COMBINER CHECKPOINT GUARD <<<

echo "Starting move of results: ${SRC_DIR} -> ${DST_DIR}"
mkdir -p "${DST_DIR}"

# Move files safely with rsync and remove now-empty source directories
rsync -av --partial --remove-source-files "${SRC_DIR%/}/" "${DST_DIR%/}/"
find "${SRC_DIR}" -type d -empty -delete || true

echo "Move complete!"
