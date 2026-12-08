#!/usr/bin/env bash
#SBATCH --job-name=gcnv_quick_test
#SBATCH --output=run_quick_test.out
#SBATCH --error=run_quick_test.err
#SBATCH --time=12:00:00
#SBATCH --partition=batch
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
# =============================================================================
# Purpose: Quick multi-caller smoke test restricted to chromosomes 20-22.
# Usage  : PARAMS_FILE=... PROBES_BED=... sbatch scripts/run_quick_test.sh
# Author : CNV-Caller-Combiner Utilities
# =============================================================================

set -euo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PROBES_BED="${PROBES_BED:-${REPO_DIR}/scratch/probes_chr20_22.bed}"
PARAMS_FILE="${PARAMS_FILE:-${REPO_DIR}/templates/params-portable.json}"
PROFILE="${PROFILE:-slurm,apptainer,small,balanced}"

echo "Running quick test (Profile=${PROFILE}, Probes=${PROBES_BED})"

nextflow run "${REPO_DIR}/main.nf" -profile "${PROFILE}" -params-file "${PARAMS_FILE}" \
  --workflow local \
  --run_qc true \
  --probes_bed "${PROBES_BED}" \
  --merger truvari \
  -resume
