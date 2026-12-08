#!/usr/bin/env bash
#SBATCH --job-name=move-results
#SBATCH --output=slurm-%x-%j.out
#SBATCH --error=slurm-%x-%j.err
#SBATCH --partition=batch
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
# =============================================================================
# Purpose: Relocate a completed results directory via rsync and prune empty dirs.
# Usage  : SRC_DIR=/src DST_DIR=/dst sbatch sbatch/move_results.sbatch
# Author : CNV-Caller-Combiner SLURM Utilities
# =============================================================================

set -euo pipefail

SRC_DIR="${SRC_DIR:?Set SRC_DIR to the source results directory}"
DST_DIR="${DST_DIR:?Set DST_DIR to the destination results directory}"

echo "Starting move of results: ${SRC_DIR} -> ${DST_DIR}"
mkdir -p "${DST_DIR}"

# Move files safely with rsync and remove now-empty source directories
rsync -av --remove-source-files "${SRC_DIR%/}/" "${DST_DIR%/}/"
find "${SRC_DIR}" -type d -empty -delete || true

echo "Move complete!"
