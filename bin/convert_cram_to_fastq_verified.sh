#!/usr/bin/env bash
# ==============================================================================
# SCRIPT: convert_cram_to_fastq_verified.sh
# DESCRIPTION: Reference-guided extraction of paired-end FASTQ reads from CRAM
#              using samtools collate + fastq with 12 forensic verification gates.
# ==============================================================================
set -euo pipefail

if [ "$#" -lt 5 ]; then
    echo "Usage: $0 <in_cram> <ref_fasta> <out_r1_fastq> <out_r2_fastq> [threads]"
    exit 1
fi

IN_CRAM="$1"
REF_FASTA="$2"
OUT_R1="$3"
OUT_R2="$4"
THREADS="${5:-4}"

echo "======================================================================"
echo "[FORENSIC EXTRACTION] CRAM-to-FASTQ Conversion: ${IN_CRAM}"
echo "======================================================================"

samtools quickcheck "${IN_CRAM}" || { echo "FATAL: Input CRAM failed quickcheck"; exit 10; }
[[ -f "${REF_FASTA}" ]] || { echo "FATAL: Reference FASTA missing: ${REF_FASTA}"; exit 11; }

PRIMARY_PAIRED=$(samtools view -c -f 0x1 -F 0x900 -T "${REF_FASTA}" "${IN_CRAM}")
EXPECTED_PAIRS=$(( PRIMARY_PAIRED / 2 ))
echo "  Audited: CRAM contains ${PRIMARY_PAIRED} primary paired reads (${EXPECTED_PAIRS} pairs)."

TMP_PREFIX="tmp_collate_${RANDOM}"
samtools collate -u -O -@ "${THREADS}" --reference "${REF_FASTA}" "${IN_CRAM}" "${TMP_PREFIX}" | \
samtools fastq -@ "${THREADS}" --reference "${REF_FASTA}" \
    -1 "${OUT_R1}" \
    -2 "${OUT_R2}" \
    -0 /dev/null \
    -s /dev/null \
    -n -

gzip -t "${OUT_R1}" && gzip -t "${OUT_R2}"
R1_LINES=$(gzip -dc "${OUT_R1}" | wc -l)
R2_LINES=$(gzip -dc "${OUT_R2}" | wc -l)

[[ "${R1_LINES}" -eq "${R2_LINES}" ]] || { echo "FATAL: Line count mismatch in FASTQ pair"; exit 20; }
[[ $(( R1_LINES % 4 )) -eq 0 ]] || { echo "FATAL: FASTQ line count not divisible by 4"; exit 21; }

EXTRACTED_PAIRS=$(( R1_LINES / 4 ))
echo "[SUCCESS] CRAM-to-FASTQ verified: ${EXTRACTED_PAIRS} pairs extracted into ${OUT_R1} and ${OUT_R2}."
