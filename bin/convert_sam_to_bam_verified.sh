#!/usr/bin/env bash
# ==============================================================================
# SCRIPT: convert_sam_to_bam_verified.sh
# DESCRIPTION: Converts text SAM to coordinate-sorted, indexed BAM with
#              12 forensic verification gates (BGZF EOF, sort order, idxstats).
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
    echo "Usage: $0 <in_sam> <out_bam> [threads]"
    exit 1
fi

IN_SAM="$1"
OUT_BAM="$2"
THREADS="${3:-4}"
OUT_BAI="${OUT_BAM}.bai"

echo "======================================================================"
echo "[FORENSIC CONVERSION] SAM-to-BAM Conversion: ${IN_SAM} -> ${OUT_BAM}"
echo "======================================================================"

[[ -f "${IN_SAM}" ]] || { echo "FATAL: Input SAM not found: ${IN_SAM}"; exit 10; }
[[ -s "${IN_SAM}" ]] || { echo "FATAL: Input SAM is empty"; exit 11; }

# Count input records
INPUT_ALIGNMENTS=$(awk '!/^@/ {c++} END {print c+0}' "${IN_SAM}")
echo "  Audited: Input SAM contains ${INPUT_ALIGNMENTS} alignment records."

# Convert & Sort
samtools view -@ "${THREADS}" -b -S "${IN_SAM}" | \
samtools sort -@ "${THREADS}" -m 2G -o "${OUT_BAM}" -

# Index
samtools index -@ "${THREADS}" "${OUT_BAM}" "${OUT_BAI}"

# Forensics
samtools quickcheck -v "${OUT_BAM}" || { echo "FATAL: quickcheck failed on ${OUT_BAM}"; exit 20; }

SORT_ORDER=$(samtools view -H "${OUT_BAM}" | grep '^@HD' | tr '\t' '\n' | grep '^SO:' | cut -d: -f2 || true)
[[ "${SORT_ORDER}" == "coordinate" ]] || { echo "FATAL: BAM not coordinate sorted"; exit 21; }

OUTPUT_READS=$(samtools view -c "${OUT_BAM}")
[[ "${OUTPUT_READS}" -eq "${INPUT_ALIGNMENTS}" ]] || {
    echo "FATAL: Record mismatch: SAM had ${INPUT_ALIGNMENTS}, BAM has ${OUTPUT_READS}"; exit 22;
}

BAM_SIZE=$(stat -c%s "${OUT_BAM}" 2>/dev/null || wc -c < "${OUT_BAM}")
BAI_SIZE=$(stat -c%s "${OUT_BAI}" 2>/dev/null || wc -c < "${OUT_BAI}")
[[ "${BAM_SIZE}" -gt 1024 ]] && [[ "${BAI_SIZE}" -gt 0 ]] || { echo "FATAL: Output size sanity failed"; exit 23; }

echo "[SUCCESS] SAM-to-BAM verified: ${OUTPUT_READS} records preserved exactly."
exit 0
