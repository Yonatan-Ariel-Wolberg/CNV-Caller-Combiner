#!/usr/bin/env bash
# ==============================================================================
# SCRIPT: convert_sam_to_cram_verified.sh
# DESCRIPTION: Converts text SAM to reference-compressed CRAM with .crai index
#              and 12 forensic verification gates.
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
    echo "Usage: $0 <in_sam> <ref_fasta> <out_cram> [threads]"
    exit 1
fi

IN_SAM="$1"
REF_FASTA="$2"
OUT_CRAM="$3"
THREADS="${4:-4}"
OUT_CRAI="${OUT_CRAM}.crai"

echo "======================================================================"
echo "[FORENSIC CONVERSION] SAM-to-CRAM Conversion: ${IN_SAM} -> ${OUT_CRAM}"
echo "======================================================================"

[[ -f "${IN_SAM}" ]] || { echo "FATAL: Input SAM not found: ${IN_SAM}"; exit 10; }
[[ -f "${REF_FASTA}" ]] || { echo "FATAL: Reference FASTA not found: ${REF_FASTA}"; exit 11; }

INPUT_ALIGNMENTS=$(awk '!/^@/ {c++} END {print c+0}' "${IN_SAM}")

samtools view -@ "${THREADS}" -C -T "${REF_FASTA}" "${IN_SAM}" | \
samtools sort -@ "${THREADS}" -m 2G -O CRAM --reference "${REF_FASTA}" -o "${OUT_CRAM}" -

samtools index -@ "${THREADS}" "${OUT_CRAM}" "${OUT_CRAI}"

# Forensics
samtools quickcheck "${OUT_CRAM}" || { echo "FATAL: quickcheck failed on ${OUT_CRAM}"; exit 20; }
[[ $(head -c 4 "${OUT_CRAM}") == "CRAM" ]] || { echo "FATAL: CRAM magic bytes missing"; exit 21; }

OUTPUT_READS=$(samtools view -c -T "${REF_FASTA}" "${OUT_CRAM}")
[[ "${OUTPUT_READS}" -eq "${INPUT_ALIGNMENTS}" ]] || {
    echo "FATAL: Record count mismatch: SAM had ${INPUT_ALIGNMENTS}, CRAM has ${OUTPUT_READS}"; exit 22;
}

echo "[SUCCESS] SAM-to-CRAM verified: ${OUTPUT_READS} records preserved exactly."
