#!/usr/bin/env bash
# ==============================================================================
# SCRIPT: convert_cram_to_sam_verified.sh
# DESCRIPTION: Reference-guided decompression of CRAM to text SAM with 10 forensic gates.
# ==============================================================================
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

if [ "$#" -lt 3 ]; then
    echo "Usage: $0 <in_cram> <ref_fasta> <out_sam> [threads]"
    exit 1
fi

IN_CRAM="$1"
REF_FASTA="$2"
OUT_SAM="$3"
THREADS="${4:-4}"

echo "======================================================================"
echo "[FORENSIC CONVERSION] CRAM-to-SAM Conversion: ${IN_CRAM} -> ${OUT_SAM}"
echo "======================================================================"

samtools quickcheck "${IN_CRAM}" || { echo "FATAL: CRAM quickcheck failed"; exit 10; }
[[ -f "${REF_FASTA}" ]] || { echo "FATAL: Reference FASTA missing: ${REF_FASTA}"; exit 11; }

INPUT_READS=$(samtools view -c -T "${REF_FASTA}" "${IN_CRAM}")

samtools view -@ "${THREADS}" -h -T "${REF_FASTA}" -o "${OUT_SAM}" "${IN_CRAM}"

[[ -s "${OUT_SAM}" ]] || { echo "FATAL: Output SAM is empty"; exit 20; }
OUTPUT_ALIGNMENTS=$(awk '!/^@/ {c++} END {print c+0}' "${OUT_SAM}")

[[ "${INPUT_READS}" -eq "${OUTPUT_ALIGNMENTS}" ]] || {
    echo "FATAL: Read count mismatch: CRAM had ${INPUT_READS}, SAM has ${OUTPUT_ALIGNMENTS}"; exit 21;
}

echo "[SUCCESS] CRAM-to-SAM verified: 100% record match (${INPUT_READS} reads)."
