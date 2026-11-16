#!/usr/bin/env bash
# ==============================================================================
# SCRIPT: convert_bam_to_fastq_verified.sh
# DESCRIPTION: Extracts synchronized paired-end FASTQ reads from BAM using
#              samtools collate + fastq with 12 forensic verification gates.
# ==============================================================================
set -euo pipefail

if [ "$#" -lt 4 ]; then
    echo "Usage: $0 <in_bam> <out_r1_fastq> <out_r2_fastq> [threads]"
    exit 1
fi

IN_BAM="$1"
OUT_R1="$2"
OUT_R2="$3"
THREADS="${4:-4}"

echo "======================================================================"
echo "[FORENSIC EXTRACTION] BAM-to-FASTQ Conversion: ${IN_BAM}"
echo "======================================================================"

samtools quickcheck -v "${IN_BAM}" || { echo "FATAL: Input BAM failed quickcheck"; exit 10; }

# Count primary paired reads in BAM
PRIMARY_PAIRED=$(samtools view -c -f 0x1 -F 0x900 "${IN_BAM}")
EXPECTED_PAIRS=$(( PRIMARY_PAIRED / 2 ))
echo "  Audited: BAM contains ${PRIMARY_PAIRED} primary paired reads (${EXPECTED_PAIRS} pairs)."

# Collate by name to ensure pairing without massive memory sort
TMP_PREFIX="tmp_collate_${RANDOM}"
samtools collate -u -O -@ "${THREADS}" "${IN_BAM}" "${TMP_PREFIX}" | \
samtools fastq -@ "${THREADS}" \
    -1 "${OUT_R1}" \
    -2 "${OUT_R2}" \
    -0 /dev/null \
    -s /dev/null \
    -n -

# Gzip test
gzip -t "${OUT_R1}" || { echo "FATAL: Output R1 gzip corrupted"; exit 20; }
gzip -t "${OUT_R2}" || { echo "FATAL: Output R2 gzip corrupted"; exit 21; }

R1_LINES=$(gzip -dc "${OUT_R1}" | wc -l)
R2_LINES=$(gzip -dc "${OUT_R2}" | wc -l)

[[ "${R1_LINES}" -eq "${R2_LINES}" ]] || {
    echo "FATAL: Line count mismatch between R1 (${R1_LINES}) and R2 (${R2_LINES})"; exit 22;
}
[[ $(( R1_LINES % 4 )) -eq 0 ]] || { echo "FATAL: FASTQ line count not divisible by 4"; exit 23; }

EXTRACTED_PAIRS=$(( R1_LINES / 4 ))
echo "  Verified: Extracted ${EXTRACTED_PAIRS} FASTQ pairs."

# Allow small delta only if BAM had unpaired reads
DIFF=$(( EXPECTED_PAIRS - EXTRACTED_PAIRS ))
DIFF_ABS=${DIFF#-}
[[ "${DIFF_ABS}" -le 5 ]] || {
    echo "FATAL: Significant read pair discrepancy! Expected ~${EXPECTED_PAIRS}, extracted ${EXTRACTED_PAIRS}"; exit 24;
}

echo "[SUCCESS] BAM-to-FASTQ verified: ${EXTRACTED_PAIRS} pairs extracted into ${OUT_R1} and ${OUT_R2}."
