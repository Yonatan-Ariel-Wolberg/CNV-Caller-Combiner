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

SAMPLE_ID="${1}"
RUN_ID="${2}"
R1_OUT="${3:-${SAMPLE_ID}_1.fastq.gz}"
R2_OUT="${4:-${SAMPLE_ID}_2.fastq.gz}"
R1_URL="${5:-}"
R2_URL="${6:-}"

S3_BASE="s3://1000genomes/phase3/data/${SAMPLE_ID}/sequence_read"
S3_R1="${S3_BASE}/${RUN_ID}_1.filt.fastq.gz"
S3_R2="${S3_BASE}/${RUN_ID}_2.filt.fastq.gz"

download_and_verify() {
    local s3_src="${1}"
    local fallback_url="${2}"
    local out_dst="${3}"
    local tmp_dst="${out_dst}.part"

    rm -f "${tmp_dst}"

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

    echo "[GATE] Verifying gzip CRC integrity for ${out_dst}..."
    gzip -t "${tmp_dst}" || {
        echo "FATAL: Downloaded file ${tmp_dst} failed gzip CRC integrity check."
        rm -f "${tmp_dst}"
        exit 11
    }

    mv -f "${tmp_dst}" "${out_dst}"
    echo "[PASS] Certified stream: ${out_dst} ($(du -h "${out_dst}" | cut -f1))"
}

# Acquire R1
download_and_verify "${S3_R1}" "${R1_URL}" "${R1_OUT}"

# Acquire R2
download_and_verify "${S3_R2}" "${R2_URL}" "${R2_OUT}"

echo "SUCCESS: Certified FASTQ pair ready for sample ${SAMPLE_ID}: ${R1_OUT}, ${R2_OUT}"
