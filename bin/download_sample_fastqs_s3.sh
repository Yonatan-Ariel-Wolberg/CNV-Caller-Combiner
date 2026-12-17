#!/usr/bin/env bash
# ==============================================================================
# SCRIPT: download_sample_fastqs_s3.sh
# DESCRIPTION: DSL2 worker script to acquire a single sample FASTQ pair from the
#              AWS S3 1000 Genomes Open Data mirror with ENA fallback and gzip audit.
# USAGE: download_sample_fastqs_s3.sh <SAMPLE_ID> <RUN_ACCESSION> [R1_OUT] [R2_OUT] [R1_FALLBACK_URL] [R2_FALLBACK_URL]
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

# Parse positional sample/run identifiers, output FASTQ filenames, and optional ENA fallback URLs
SAMPLE_ID="${1}"
RUN_ID="${2}"
R1_OUT="${3:-${SAMPLE_ID}_1.fastq.gz}"
R2_OUT="${4:-${SAMPLE_ID}_2.fastq.gz}"
R1_URL="${5:-}"
R2_URL="${6:-}"

# Construct canonical 1000 Genomes Phase 3 AWS Open Data S3 paths for filtered paired-end reads
S3_BASE="s3://1000genomes/phase3/data/${SAMPLE_ID}/sequence_read"
S3_R1="${S3_BASE}/${RUN_ID}_1.filt.fastq.gz"
S3_R2="${S3_BASE}/${RUN_ID}_2.filt.fastq.gz"

# Download a single gzipped FASTQ stream from anonymous AWS S3 (falling back to resumable ENA HTTP
# via curl), verify its gzip CRC-32 integrity, and promote atomically from a .part staging file.
download_and_verify() {
    local s3_src="${1}"
    local fallback_url="${2}"
    local out_dst="${3}"
    local tmp_dst="${out_dst}.part"

    # Clear any leftover partial download before attempting a fresh transfer
    rm -f "${tmp_dst}"

    # Prefer unsigned AWS S3 Open Data mirror; fall back to retrying ENA curl transfer if unavailable
    echo "[ACQUIRE] Attempting AWS S3 fetch: ${s3_src} -> ${out_dst}..."
    if command -v aws >/dev/null 2>&1 && aws s3 cp --no-sign-request "${s3_src}" "${tmp_dst}"; then
        echo "  AWS S3 transfer complete."
    elif [[ -n "${fallback_url}" ]]; then
        echo "  [WARN] S3 transfer failed or aws not available; falling back to ENA: ${fallback_url}..."
        curl -f -C - -sS --retry 5 "${fallback_url}" -o "${tmp_dst}"
    else
        echo "FATAL: Failed to acquire ${out_dst} from S3 and no fallback URL provided."
        exit 10
    fi

    # Reject truncated or corrupted downloads via full gzip CRC decompression verification
    echo "[GATE] Verifying gzip CRC integrity for ${out_dst}..."
    gzip -t "${tmp_dst}" || {
        echo "FATAL: Downloaded file ${tmp_dst} failed gzip CRC integrity check."
        rm -f "${tmp_dst}"
        exit 11
    }

    # Atomically promote the verified staging archive into the final target FASTQ path
    mv -f "${tmp_dst}" "${out_dst}"
    echo "[PASS] Certified stream: ${out_dst} ($(du -h "${out_dst}" | cut -f1))"
}

# Acquire and verify forward read stream (R1)
download_and_verify "${S3_R1}" "${R1_URL}" "${R1_OUT}"

# Acquire and verify reverse read stream (R2)
download_and_verify "${S3_R2}" "${R2_URL}" "${R2_OUT}"

echo "SUCCESS: Certified FASTQ pair ready for sample ${SAMPLE_ID}: ${R1_OUT}, ${R2_OUT}"
