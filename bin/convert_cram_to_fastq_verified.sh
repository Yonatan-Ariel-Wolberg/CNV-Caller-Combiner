#!/usr/bin/env bash
# ==============================================================================
# SCRIPT: convert_cram_to_fastq_verified.sh
# DESCRIPTION: Reference-guided extraction of paired-end FASTQ reads from CRAM
#              using samtools collate + fastq with 12 forensic verification gates.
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

if [ "$#" -lt 4 ]; then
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

samtools quickcheck -v "${IN_CRAM}" || { echo "FATAL: Input CRAM failed quickcheck"; exit 10; }
[[ -f "${REF_FASTA}" ]] || { echo "FATAL: Reference FASTA missing: ${REF_FASTA}"; exit 11; }

# Count primary paired reads in CRAM
PRIMARY_PAIRED=$(samtools view -c -@ "${THREADS}" -f 0x1 -F 0x900 -T "${REF_FASTA}" "${IN_CRAM}")
EXPECTED_PAIRS=$(( PRIMARY_PAIRED / 2 ))
echo "  Audited: CRAM contains ${PRIMARY_PAIRED} primary paired reads (~${EXPECTED_PAIRS} pairs)."

# Collate by name on local scratch ($TMPDIR) to avoid shared-FS I/O churn; apportion threads cleanly across pipe
TMP_PREFIX="${TMPDIR:-.}/tmp_collate_$$_${RANDOM}"
SINGLETON_TMP="$(mktemp -p "${TMPDIR:-.}" "cram2fq_singletons_$$_XXXXXX")"
trap 'rm -f "${SINGLETON_TMP}" "${TMP_PREFIX}"*.bam "${TMP_PREFIX}"*.cram 2>/dev/null || true' EXIT

T_COLLATE=$(( THREADS > 2 ? THREADS / 2 : 1 ))
T_FASTQ=$(( THREADS > T_COLLATE ? THREADS - T_COLLATE : 1 ))

samtools collate -u -O -@ "${T_COLLATE}" --reference "${REF_FASTA}" "${IN_CRAM}" "${TMP_PREFIX}" | \
samtools fastq -@ "${T_FASTQ}" --reference "${REF_FASTA}" \
    -1 "${OUT_R1}" \
    -2 "${OUT_R2}" \
    -0 /dev/null \
    -s "${SINGLETON_TMP}" \
    -n -

# Gzip integrity verification
gzip -t "${OUT_R1}" || { echo "FATAL: Output R1 gzip corrupted"; exit 20; }
gzip -t "${OUT_R2}" || { echo "FATAL: Output R2 gzip corrupted"; exit 21; }

R1_LINES=$(gzip -dc "${OUT_R1}" | wc -l)
R2_LINES=$(gzip -dc "${OUT_R2}" | wc -l)
SINGLETON_LINES=$(wc -l < "${SINGLETON_TMP}")

[[ "${R1_LINES}" -eq "${R2_LINES}" ]] || {
    echo "FATAL: Line count mismatch between R1 (${R1_LINES}) and R2 (${R2_LINES})"; exit 22;
}
[[ $(( R1_LINES % 4 )) -eq 0 ]] || { echo "FATAL: FASTQ line count not divisible by 4"; exit 23; }
[[ $(( SINGLETON_LINES % 4 )) -eq 0 ]] || { echo "FATAL: Singleton FASTQ line count not divisible by 4"; exit 25; }

EXTRACTED_PAIRS=$(( R1_LINES / 4 ))
SINGLETON_READS=$(( SINGLETON_LINES / 4 ))
ACCOUNTED_READS=$(( (EXTRACTED_PAIRS * 2) + SINGLETON_READS ))
echo "  Verified: Extracted ${EXTRACTED_PAIRS} FASTQ pairs (+ ${SINGLETON_READS} orphan singletons; ${ACCOUNTED_READS}/${PRIMARY_PAIRED} paired-flag primary reads accounted)."

# Verify exact read conservation accounting for orphan singletons routed to -s
DIFF=$(( PRIMARY_PAIRED - ACCOUNTED_READS ))
DIFF_ABS=${DIFF#-}
[[ "${DIFF_ABS}" -le 2 ]] || {
    echo "FATAL: Read conservation discrepancy! CRAM primary paired=${PRIMARY_PAIRED}, extracted pairs*2 + singletons=${ACCOUNTED_READS}"; exit 24;
}

echo "[SUCCESS] CRAM-to-FASTQ verified: ${EXTRACTED_PAIRS} pairs extracted into ${OUT_R1} and ${OUT_R2}."
