#!/usr/bin/env bash
# ==============================================================================
# SCRIPT: align_fastq_to_cram_sanger_verified.sh
# DESCRIPTION: Production Sanger NPG (DDD Africa Specification) FASTQ-to-CRAM
#              Alignment & Forensic Verification Pipeline.
# ==============================================================================
set -euo pipefail

if [ "$#" -lt 5 ]; then
    echo "Usage: $0 <sample_id> <r1_fastq> <r2_fastq> <ref_fasta> <out_cram> [threads] [target_bed] [phix_fasta]"
    exit 1
fi

SAMPLE_ID="$1"
R1_FASTQ="$2"
R2_FASTQ="$3"
REF_FASTA="$4"
OUT_CRAM="$5"
THREADS="${6:-4}"
TARGET_BED="${7:-}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DEFAULT_PHIX="${SCRIPT_DIR}/../data/references/phix/phix174.fa"
PHIX_FASTA="${8:-${DEFAULT_PHIX}}"

OUT_DIR="$(dirname "${OUT_CRAM}")"
TMP_BAM="${OUT_DIR}/${SAMPLE_ID}_sanger_tmp.bam"
OUT_CRAI="${OUT_CRAM}.crai"

# Step 1: Execute full Sanger NPG alignment pipeline to verified BAM
bash "${SCRIPT_DIR}/align_fastq_to_bam_sanger_verified.sh" \
    "${SAMPLE_ID}" "${R1_FASTQ}" "${R2_FASTQ}" "${REF_FASTA}" "${TMP_BAM}" \
    "${THREADS}" "${TARGET_BED}" "${PHIX_FASTA}"

# Step 2: Convert verified BAM to reference-compressed CRAM with forensic gates
bash "${SCRIPT_DIR}/convert_bam_to_cram_verified.sh" \
    "${TMP_BAM}" "${REF_FASTA}" "${OUT_CRAM}" "${THREADS}"

# Step 3: Preserve Sanger telemetry artifacts under OUT_CRAM prefix & clean up temporary BAM
for suffix in flagstat phix_metrics.tsv fastp.json fastp.html markdup_metrics.txt raw_fastq_qc.json; do
    if [ -f "${TMP_BAM}.${suffix}" ]; then
        mv -f "${TMP_BAM}.${suffix}" "${OUT_CRAM}.${suffix}"
    fi
done
rm -f "${TMP_BAM}" "${TMP_BAM}.bai"

echo "======================================================================"
echo "[SUCCESS] DDD Africa / Sanger NPG FASTQ-to-CRAM Pipeline Complete!"
echo "  Certified Output: ${OUT_CRAM}"
echo "  Certified Index:  ${OUT_CRAI}"
echo "======================================================================"
