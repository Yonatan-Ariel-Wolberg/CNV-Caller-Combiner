#!/bin/bash

# =============================================================================
# Detailed documentation: custom_ref_panel.sh
# Purpose: This pipeline helper script builds a custom reference panel for CLAMMS
#   (Copy Number Estimation using Multi-Sample Sequencing data). It aggregates
#   normalized coverage data across all sample-level `.norm.cov.bed` files, structures
#   them into a matrix, runs Singular Value Decomposition (SVD) to perform PCA,
#   and outputs PCA coordinates for nearest-neighbor cohort selection.
#
# Environment Variables Required:
#   - $CLAMMS_DIR: Path to the CLAMMS installation directory containing transpose.gawk.
#
# External Command Dependencies:
#   - svd (from SVDLIBC or CLAMMS package): Performs singular value decomposition.
#   - gawk: GNU awk used for running the transpose scripts.
#
# Inputs:
#   - *.norm.cov.bed: Normalized coverage BED files for all samples in the directory.
#
# Outputs:
#   - matrix.txt: Intermediate file with matrix header and coverage values.
#   - svd-output-*: SVD execution outputs (specifically svd-output-Ut).
#   - sample.names.txt: List of sample names (preserving dotted sample IDs).
#   - pca.coordinates.txt: Tab-separated coordinates of the sample PCA mapping.
# =============================================================================

# --- Shared CNV-Caller-Combiner Bash error trap & CNV_DEBUG=1 trace ---
_CNV_BIN_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ -f "${_CNV_BIN_DIR}/lib/common_debug.sh" ]]; then
    # shellcheck source=lib/common_debug.sh
    source "${_CNV_BIN_DIR}/lib/common_debug.sh"
    cnv_strict_mode
else
    set -Eeuo pipefail
fi
# ----------------------------------------------------------------------

shopt -s nullglob
mapfile -t NORM_FILES < <(LC_ALL=C printf '%s\n' *.norm.cov.bed | LC_ALL=C sort)
NUM_SAMPLES=${#NORM_FILES[@]}

if (( NUM_SAMPLES == 0 )); then
    echo "[ERROR] custom_ref_panel.sh: No *.norm.cov.bed files found in working directory." >&2
    exit 1
fi

# Extract exact sample names by stripping ONLY the `.norm.cov.bed` suffix (preserves dotted IDs)
printf '%s\n' "${NORM_FILES[@]}" | sed 's/\.norm\.cov\.bed$//' > sample.names.txt

# Compute the number of autosome windows (excluding X/Y/M/MT)
FIRST_BED="${NORM_FILES[0]}"
NUM_WINDOWS=$(awk '$1 != "X" && $1 != "Y" && $1 != "chrX" && $1 != "chrY" && $1 != "M" && $1 != "chrM" && $1 != "MT" && $1 != "chrMT" {x++} END {print x+0}' "${FIRST_BED}")

if (( NUM_WINDOWS == 0 )); then
    echo "[ERROR] custom_ref_panel.sh: Zero autosomal windows found in ${FIRST_BED}." >&2
    exit 1
fi

# Handle singleton cohort gracefully (SVD requires >= 2 rows for meaningful decomposition)
if (( NUM_SAMPLES == 1 )); then
    printf '%s\t0\n' "$(cat sample.names.txt)" > pca.coordinates.txt
    exit 0
fi

# Create the matrix.txt header containing the dimensions: (NUM_SAMPLES x NUM_WINDOWS)
printf '%d\t%d\n' "${NUM_SAMPLES}" "${NUM_WINDOWS}" > matrix.txt

# Extract autosomal normalized coverage values per sample in deterministic order
for FILE in "${NORM_FILES[@]}"; do
    awk '$1 != "X" && $1 != "Y" && $1 != "chrX" && $1 != "chrY" && $1 != "M" && $1 != "chrM" && $1 != "MT" && $1 != "chrMT" {
        v = $4;
        if (v !~ /^[-+]?([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][-+]?[0-9]+)?$/) v = "0";
        print v;
    }' "${FILE}" | gawk -f "${CLAMMS_DIR}/transpose.gawk" >> matrix.txt
done

# Cap SVD rank strictly to min(4, NUM_SAMPLES, NUM_WINDOWS) to prevent SVDLIBC crash on small cohorts (N < 4)
SVD_DIM=4
if (( NUM_SAMPLES < SVD_DIM )); then
    SVD_DIM=${NUM_SAMPLES}
fi
if (( NUM_WINDOWS < SVD_DIM )); then
    SVD_DIM=${NUM_WINDOWS}
fi

svd -d "${SVD_DIM}" -o svd-output -r dt matrix.txt

# Transpose Ut matrix and pair with sample.names.txt
tail -n +2 svd-output-Ut | tr ' ' '\t' | gawk -f "${CLAMMS_DIR}/transpose.gawk" | paste sample.names.txt - > pca.coordinates.txt
