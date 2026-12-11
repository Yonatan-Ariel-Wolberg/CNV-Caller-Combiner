#!/usr/bin/env bash
#SBATCH --job-name=ddduk-pg-stage1-realign
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=96:00:00
#SBATCH --exclude=n05,n06,n11,n18,n26,n31,n43
#SBATCH --output=/spaces/ywolberg/ddduk_pangenome_90/slurm-%x-%j.out
#SBATCH --error=/spaces/ywolberg/ddduk_pangenome_90/slurm-%x-%j.err
#SBATCH --signal=B:TERM@300
#SBATCH --requeue

# ==============================================================================
# DDD-UK 90-Sample HPRC v2.1 Pangenome Realignment — STAGE 1
#   - Uniformly realigns all 90 GRCh38 DDD-UK exomes (63 certified controls +
#     27 query libraries) via vg giraffe v1.73.0 + --add-graph-aln (GR:Z tags)
#     and completes full 3,366-contig GRCh38 @SQ headers for Picard/GATK parity.
#   - Emits verified samplesheet_pangenome_bams.tsv consumed by chained Stage 2.
# ==============================================================================
set -euo pipefail

# >>> CNV-CALLER-COMBINER CHECKPOINT GUARD >>>
_CKPT_LIB=""
for _cand in \
    "${CNV_PIPELINE_DIR:-}/bin/lib/slurm_checkpoint.sh" \
    "${SLURM_SUBMIT_DIR:-}/bin/lib/slurm_checkpoint.sh" \
    "${SLURM_SUBMIT_DIR:-}/../bin/lib/slurm_checkpoint.sh" \
    "${HOME:-}/CNV-Caller-Combiner/bin/lib/slurm_checkpoint.sh" \
    "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." 2>/dev/null && pwd)/bin/lib/slurm_checkpoint.sh"; do
    if [[ -n "${_cand}" && -f "${_cand}" ]]; then
        _CKPT_LIB="${_cand}"
        break
    fi
done
if [[ -n "${_CKPT_LIB}" ]]; then
    # shellcheck disable=SC1090
    source "${_CKPT_LIB}"
    CKPT_DIR="${CKPT_DIR:-${SLURM_SUBMIT_DIR:-.}/.sbatch_checkpoints}"
CKPT_STAGE="${CKPT_STAGE:-run_ddduk_pangenome_stage1_realign}"
    ckpt_init "${CKPT_DIR}" "${CKPT_STAGE}" "${MAX_RESTARTS:-5}" "${CKPT_GRACE_SEC:-240}"
    CKPT_AUTO_MARK_ON_SUCCESS=1
    ckpt_guard_done
fi
# <<< CNV-CALLER-COMBINER CHECKPOINT GUARD <<<

WORKTREE_DIR="/spaces/ywolberg/CNV-Caller-Combiner-pangenome-worktree"
BASE_DIR="/spaces/ywolberg/ddduk_pangenome_90"
OUTDIR="${BASE_DIR}/stage1_realign"
WORKDIR="${BASE_DIR}/work_stage1"
PARAMS_FILE="${WORKTREE_DIR}/params/ddd-uk/params-ddduk-pangenome-stage1-realign.json"
SAMPLESHEET_OUT="${OUTDIR}/samplesheet_pangenome_bams.tsv"

mkdir -p "${BASE_DIR}" "${OUTDIR}" "${WORKDIR}" "${OUTDIR}/.nxf_home"
cd "${OUTDIR}"

if [ -f /etc/profile.d/modules.sh ]; then
    source /etc/profile.d/modules.sh
fi
module load java/21 nextflow/25.10 samtools/1.23 bedtools/2.30.0 SURVIVOR/1.0.7 || true
export PATH="/opt/exp_soft/bioinf/nextflow/25.10:${PATH}"
if [ -f "/home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/.venv/bin/activate" ]; then
    source /home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/.venv/bin/activate
fi

export NXF_HOME="${OUTDIR}/.nxf_home"
export NXF_OPTS="-Xms4g -Xmx20g -Djdk.lang.Process.launchMechanism=VFORK"
export NXF_APPTAINER_CACHEDIR="/spaces/ywolberg/nxf_cache"
export NXF_SINGULARITY_CACHEDIR="/spaces/ywolberg/nxf_cache"
export NXF_ANSI_LOG=false

echo "========================================================================"
echo "DDD-UK 90-Sample Pangenome Realignment (Stage 1) started: $(date)"
echo "Host: $(hostname) | Worktree: ${WORKTREE_DIR}"
echo "Params: ${PARAMS_FILE} | Outdir: ${OUTDIR}"
echo "========================================================================"

[ -s "${PARAMS_FILE}" ] || { echo "ERROR: Missing params JSON: ${PARAMS_FILE}" >&2; exit 2; }

nextflow run "${WORKTREE_DIR}/main.nf" \
    -profile "wits,medium,balanced,denet" \
    -params-file "${PARAMS_FILE}" \
    --max_queue_size 30 \
    -w "${WORKDIR}" \
    -resume

# ------------------------------------------------------------------------------
# Post-Stage-1 Forensic Verification & Canonical Samplesheet Compilation
# ------------------------------------------------------------------------------
BAM_DIR="${OUTDIR}/pangenome_bams"
BAM_COUNT=$(find "${BAM_DIR}" -maxdepth 1 -name "*.pangenome.bam" -size +0c | wc -l)
echo "Verified non-empty pangenome BAMs: ${BAM_COUNT}/90"
if [ "${BAM_COUNT}" -ne 90 ]; then
    echo "ERROR: Expected 90 pangenome BAMs in ${BAM_DIR}, found ${BAM_COUNT}" >&2
    exit 10
fi

# Verify @SQ count == 3,366, @PG PN:vg, @RG, and GR:Z tag presence on first BAM
# Use mapfile + full sorted stream (never `| head -n 1` or `| grep -q` on large headers under `set -euo pipefail`,
# which triggers SIGPIPE exit 141 when downstream closes the pipe early).
mapfile -t BAM_FILES < <(find "${BAM_DIR}" -maxdepth 1 -name "*.pangenome.bam" | LC_ALL=C sort)
if [ "${#BAM_FILES[@]}" -ne 90 ]; then
    echo "ERROR: Expected 90 pangenome BAM files in sorted array, found ${#BAM_FILES[@]}" >&2
    exit 10
fi
FIRST_BAM="${BAM_FILES[0]}"
TMP_HDR="${OUTDIR}/.first_bam_header.$$.sam"
trap 'rc=$?; rm -f "${TMP_HDR:-}"; type _ckpt_handle_exit >/dev/null 2>&1 && _ckpt_handle_exit "${rc}"' EXIT
samtools view -H "${FIRST_BAM}" > "${TMP_HDR}"
SQ_COUNT=$(grep -c '^@SQ' "${TMP_HDR}" || true)
echo "Header check on $(basename "${FIRST_BAM}"): @SQ=${SQ_COUNT} (expected 3366)"
if [ "${SQ_COUNT}" -ne 3366 ]; then
    echo "ERROR: Sequence dictionary mismatch (@SQ=${SQ_COUNT} != 3366)" >&2
    exit 11
fi
grep -q $'^@PG\t.*PN:vg' "${TMP_HDR}" || { echo "ERROR: Missing @PG PN:vg" >&2; exit 12; }
grep -q '^@RG' "${TMP_HDR}" || { echo "ERROR: Missing @RG" >&2; exit 13; }
rm -f "${TMP_HDR}"
GR_HITS=$( (samtools view -F 4 "${FIRST_BAM}" | awk 'NR<=200 { if (index($0, "\tGR:Z:") > 0) c++ } NR==200 { exit } END { print c+0 }') || true )
echo "Sampled GR:Z tag hits in first 200 mapped reads: ${GR_HITS}/200"
if [ "${GR_HITS}" -eq 0 ]; then
    echo "ERROR: GR:Z graph alignment tags absent (--add-graph-aln failed)" >&2
    exit 14
fi

# Compile canonical SampleID\tBAM\tBAI samplesheet (stripping .pangenome suffix)
TMP_SS="${SAMPLESHEET_OUT}.tmp.$$"
printf "SampleID\tBAM\tBAI\n" > "${TMP_SS}"
for bam in "${BAM_FILES[@]}"; do
    sid=$(basename "${bam}" .pangenome.bam)
    bai="${bam}.bai"
    [ -s "${bai}" ] || { echo "ERROR: Missing BAI for ${bam}" >&2; exit 15; }
    printf "%s\t%s\t%s\n" "${sid}" "${bam}" "${bai}" >> "${TMP_SS}"
done
mv "${TMP_SS}" "${SAMPLESHEET_OUT}"
echo "Compiled verified 90-sample pangenome samplesheet: ${SAMPLESHEET_OUT} ($(($(wc -l < "${SAMPLESHEET_OUT}") - 1)) rows)"

# Optional disk hygiene: once all 90 pangenome BAMs pass forensic gates, remove duplicated extracted_fastqs (~850 GB)
if [ -d "${OUTDIR}/extracted_fastqs" ]; then
    echo "Pruning verified intermediate extracted_fastqs/ to reclaim ~850 GB..."
    rm -rf "${OUTDIR}/extracted_fastqs"
fi

echo "========================================================================"
echo "DDD-UK 90-Sample Pangenome Stage 1 completed cleanly: $(date)"
echo "========================================================================"
