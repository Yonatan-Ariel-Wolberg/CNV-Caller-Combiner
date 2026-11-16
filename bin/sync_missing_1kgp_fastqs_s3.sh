#!/usr/bin/env bash
# ==============================================================================
# SCRIPT: sync_missing_1kgp_fastqs_s3.sh
# DESCRIPTION: Rapidly downloads and verifies clean, uncorrupted FASTQs from the
#              public AWS S3 1000 Genomes Open Data mirror for the 12 samples
#              needing alignment in the African Transferability Benchmark.
# ==============================================================================
set -euo pipefail

DEST_DIR="/spaces/ywolberg/1kgp_exomes_fastq"
MANIFEST="${DEST_DIR}/sample_fastq_manifest.tsv"

MISSING_SAMPLES=(
    "NA18486"
    "NA18488"
    "NA18498"
    "NA18510"
    "NA18856"
    "NA18867"
    "NA19334"
    "NA19338"
    "NA19346"
    "NA19347"
    "NA19471"
    "NA19472"
)

echo "======================================================================"
echo "  AWS S3 High-Speed Sync for 12 Missing 1KGP Reference Samples"
echo "  Target Directory: ${DEST_DIR}"
echo "======================================================================"

for sample in "${MISSING_SAMPLES[@]}"; do
    run=$(grep -P "^${sample}\t" "${MANIFEST}" | cut -f5)
    if [ -z "${run}" ]; then
        echo "ERROR: Run ID not found in manifest for sample ${sample}"
        exit 1
    fi

    echo "----------------------------------------------------------------------"
    echo "Processing Sample: ${sample} (Run: ${run})"

    for r in 1 2; do
        target_file="${DEST_DIR}/${sample}_${r}.fastq.gz"
        tmp_file="${DEST_DIR}/${sample}_${r}.fastq.gz.tmp"
        s3_uri="s3://1000genomes/phase3/data/${sample}/sequence_read/${run}_${r}.filt.fastq.gz"

        # Check if local file is already valid
        if [ -f "${target_file}" ] && gzip -t "${target_file}" 2>/dev/null; then
            echo "  [PASS] ${sample}_${r}.fastq.gz is already intact and gzip-verified."
            continue
        fi

        echo "  [SYNC] Downloading ${sample}_${r} from AWS S3: ${s3_uri}..."
        aws s3 cp --no-sign-request "${s3_uri}" "${tmp_file}"

        echo "  [VERIFY] Auditing gzip integrity of ${sample}_${r}..."
        if gzip -t "${tmp_file}"; then
            mv -f "${tmp_file}" "${target_file}"
            echo "  [SUCCESS] ${sample}_${r}.fastq.gz replaced with certified AWS S3 stream."
        else
            echo "  [FATAL] Gzip CRC audit failed for downloaded ${tmp_file}"
            rm -f "${tmp_file}"
            exit 2
        fi
    done
done

echo "======================================================================"
echo "All 12 samples successfully synchronized and 100% gzip-verified!"
echo "======================================================================"
