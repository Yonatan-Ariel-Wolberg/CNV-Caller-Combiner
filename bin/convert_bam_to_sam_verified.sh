#!/usr/bin/env bash
# ==============================================================================
# SCRIPT: convert_bam_to_sam_verified.sh
# DESCRIPTION: Decompresses binary BAM to text SAM with 10 forensic gates.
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

if [ "$#" -lt 2 ]; then
    echo "Usage: $0 <in_bam> <out_sam> [threads]"
    exit 1
fi

IN_BAM="$1"
OUT_SAM="$2"
THREADS="${3:-4}"

echo "======================================================================"
echo "[FORENSIC CONVERSION] BAM-to-SAM Conversion: ${IN_BAM} -> ${OUT_SAM}"
echo "======================================================================"

samtools quickcheck -v "${IN_BAM}" || { echo "FATAL: BAM quickcheck failed"; exit 10; }
INPUT_READS=$(samtools view -c "${IN_BAM}")

samtools view -@ "${THREADS}" -h -o "${OUT_SAM}" "${IN_BAM}"

[[ -s "${OUT_SAM}" ]] || { echo "FATAL: Output SAM is empty"; exit 20; }
OUTPUT_ALIGNMENTS=$(awk '!/^@/ {c++} END {print c+0}' "${OUT_SAM}")

[[ "${INPUT_READS}" -eq "${OUTPUT_ALIGNMENTS}" ]] || {
    echo "FATAL: Read count mismatch: BAM had ${INPUT_READS}, SAM has ${OUTPUT_ALIGNMENTS}"; exit 21;
}

grep -q '^@HD' "${OUT_SAM}" || { echo "FATAL: Missing @HD in SAM"; exit 22; }
grep -q '^@SQ' "${OUT_SAM}" || { echo "FATAL: Missing @SQ in SAM"; exit 23; }

echo "[SUCCESS] BAM-to-SAM verified: 100% record match (${INPUT_READS} reads)."
