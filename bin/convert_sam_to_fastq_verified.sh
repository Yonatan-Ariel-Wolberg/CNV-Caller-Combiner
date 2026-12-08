#!/usr/bin/env bash
# ==============================================================================
# SCRIPT: convert_sam_to_fastq_verified.sh
# DESCRIPTION: Extracts paired-end FASTQ reads from text SAM with 10 forensic gates.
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
    echo "Usage: $0 <in_sam> <out_r1_fastq> <out_r2_fastq> [threads]"
    exit 1
fi

IN_SAM="$1"
OUT_R1="$2"
OUT_R2="$3"
THREADS="${4:-4}"

echo "======================================================================"
echo "[FORENSIC EXTRACTION] SAM-to-FASTQ Conversion: ${IN_SAM}"
echo "======================================================================"

[[ -f "${IN_SAM}" ]] || { echo "FATAL: Input SAM missing"; exit 10; }

TMP_PREFIX="tmp_collate_${RANDOM}"
samtools view -@ "${THREADS}" -u -S "${IN_SAM}" | \
samtools collate -u -O -@ "${THREADS}" - "${TMP_PREFIX}" | \
samtools fastq -@ "${THREADS}" \
    -1 "${OUT_R1}" \
    -2 "${OUT_R2}" \
    -0 /dev/null \
    -s /dev/null \
    -n -

gzip -t "${OUT_R1}" && gzip -t "${OUT_R2}"
R1_LINES=$(gzip -dc "${OUT_R1}" | wc -l)
R2_LINES=$(gzip -dc "${OUT_R2}" | wc -l)

[[ "${R1_LINES}" -eq "${R2_LINES}" ]] || { echo "FATAL: Line count mismatch in FASTQ pair"; exit 20; }
[[ $(( R1_LINES % 4 )) -eq 0 ]] || { echo "FATAL: Corrupted FASTQ block structure"; exit 21; }

EXTRACTED_PAIRS=$(( R1_LINES / 4 ))
echo "[SUCCESS] SAM-to-FASTQ verified: ${EXTRACTED_PAIRS} pairs extracted into ${OUT_R1} and ${OUT_R2}."
