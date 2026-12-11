#!/bin/bash
#SBATCH --job-name=1kgp-transferability-benchmark
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=48:00:00
#SBATCH --exclude=n05,n06,n11,n18,n26,n28,n31,n43
#SBATCH --output=/spaces/ywolberg/1kgp_transferability_%j.out
#SBATCH --error=/spaces/ywolberg/1kgp_transferability_%j.err
#SBATCH --requeue
#SBATCH --signal=B:TERM@300

# ==============================================================================
# 1000 Genomes Project (1KGP) African Transferability Benchmark
# Workflows:
#   1. Optimal Local Quadrumvirate Consensus Ensemble (k >= 2: CANOES + ExomeDepth + CNVkit + GATK-gCNV)
#   2. 6-Caller Union + CatBoost Classifier (Pathway B In Silico Prioritization)
# Cohort: 100 African Reference Exomes (20 each: YRI, ESN, LWK, GWD, MSL)
# Truthset: 1KGP Phase 3 SV Gold Standard (ALL.wgs.mergedSV.v8.20130502.svs.genotypes.vcf.gz)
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
CKPT_STAGE="${CKPT_STAGE:-run_1kgp_transferability_benchmark}"
    ckpt_init "${CKPT_DIR}" "${CKPT_STAGE}" "${MAX_RESTARTS:-5}" "${CKPT_GRACE_SEC:-240}"
    CKPT_AUTO_MARK_ON_SUCCESS=1
    ckpt_guard_done
fi
# <<< CNV-CALLER-COMBINER CHECKPOINT GUARD <<<

WORKSPACE_DIR="/home/ywolberg/CNV-Caller-Combiner"
DATA_DIR="/spaces/ywolberg/1kgp_exomes_fastq"
OUTPUT_DIR="/spaces/ywolberg/1kgp_transferability_results"
TRUTHSET_VCF="${DATA_DIR}/truthset/ALL.wgs.mergedSV.v8.20130502.svs.genotypes.vcf.gz"
TRUTHSET_BED="${DATA_DIR}/truthset/1kgp-100-exome-cnv-truthset.hg38.bed"
TARGET_BED="${DATA_DIR}/20130108.exome.targets.hg38.merged.bed"
MANIFEST="${DATA_DIR}/sample_fastq_manifest.tsv"
WORKDIR="/spaces/ywolberg/1kgp_work"
PARAMS_FILE="${WORKSPACE_DIR}/params/1kgp/params-1kgp-transferability.json"

echo "========================================================================"
echo "Starting 1KGP African Exome Transferability Benchmark at $(date)"
echo "Executing on host: $(hostname)"
echo "Target capture footprint: ${TARGET_BED}"
echo "Truthset SV catalog: ${TRUTHSET_VCF}"
echo "Truthset BED: ${TRUTHSET_BED}"
echo "Output Directory: ${OUTPUT_DIR}"
echo "========================================================================"

mkdir -p "${OUTPUT_DIR}" "${OUTPUT_DIR}/aligned_bams" "${OUTPUT_DIR}/cnv_calling" "${WORKDIR}"
cd "${OUTPUT_DIR}"

# 1. HPC Environment Modules & Virtual Environment
if [ -f /etc/profile.d/modules.sh ]; then
    source /etc/profile.d/modules.sh
fi
module load java/21 nextflow/25.10 samtools/1.23 bedtools/2.30.0 SURVIVOR/1.0.7 || true
export PATH="/opt/exp_soft/bioinf/nextflow/25.10:${PATH}"
if [ -f "/home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/.venv/bin/activate" ]; then
    source /home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/.venv/bin/activate
fi

export NXF_OPTS="-Xms4g -Xmx16g -Djdk.lang.Process.launchMechanism=VFORK"
export NXF_APPTAINER_CACHEDIR="/spaces/ywolberg/nxf_cache"
export NXF_SINGULARITY_CACHEDIR="/spaces/ywolberg/nxf_cache"
export NXF_ANSI_LOG=false

# Isolated launch directory (${OUTPUT_DIR}) prevents .nextflow/cache lock collisions with concurrent jobs in ${WORKSPACE_DIR}

# 2. Check and synchronize FASTQ files
TOTAL_SAMPLES=$(tail -n +2 "${MANIFEST}" | wc -l)
echo "Identified ${TOTAL_SAMPLES} African reference samples across YRI, ESN, LWK, GWD, MSL in manifest."

DOWNLOADED_FASTQS=$(ls -1 "${DATA_DIR}"/*_1.fastq.gz 2>/dev/null | wc -l || echo 0)
echo "Currently downloaded FASTQ pairs: ${DOWNLOADED_FASTQS}/${TOTAL_SAMPLES}"

if [ "${DOWNLOADED_FASTQS}" -lt "${TOTAL_SAMPLES}" ]; then
    echo "Resuming acquisition of missing FASTQs via download_1kgp_50_exomes.sh..."
    bash "${WORKSPACE_DIR}/bin/download_1kgp_50_exomes.sh" "${DATA_DIR}"
fi

DOWNLOADED_FASTQS=$(ls -1 "${DATA_DIR}"/*_1.fastq.gz 2>/dev/null | wc -l || echo 0)
echo "Verified downloaded FASTQ pairs: ${DOWNLOADED_FASTQS}/${TOTAL_SAMPLES}"

# Synchronize ALL multi-run FASTQs per sample from AWS S3 mirror (upgrades partial single-run exomes
# and quarantines stale partial BAMs outside aligned_bams/ while preserving already-complete BAMs)
echo "Running AWS S3 multi-run high-speed sync for all 100 African 1KGP exomes..."
python3 "${WORKSPACE_DIR}/bin/sync_1kgp_multirun_fastqs_s3.py" \
    --sample-manifest "${MANIFEST}" \
    --sequence-index "${DATA_DIR}/20130502.phase3.sequence.index" \
    --write-runs-manifest "${DATA_DIR}/sample_fastq_runs.tsv" \
    --dest-dir "${DATA_DIR}" \
    --invalidate-bams-dir "${OUTPUT_DIR}/aligned_bams" \
    --workers 8

# 3. Align FASTQs to GRCh38 BAMs if needed
BAM_SAMPLESHEET="${OUTPUT_DIR}/samplesheet_bams.tsv"
EXISTING_BAMS=$(find "${OUTPUT_DIR}/aligned_bams" -maxdepth 1 -name "*.bam" 2>/dev/null | wc -l || echo 0)

if [ "${EXISTING_BAMS}" -lt "${DOWNLOADED_FASTQS}" ]; then
    echo "Aligning FASTQs to GRCh38 BAMs via Nextflow fastq_to_bam (${EXISTING_BAMS}/${DOWNLOADED_FASTQS} currently present)..."
    nextflow run "${WORKSPACE_DIR}/main.nf" \
        -profile "wits,medium" \
        --workflow fastq_to_bam \
        --input_dir "${DATA_DIR}" \
        --ref "/dataG/ddd/data/resources/hg38/GRCh38_full_analysis_set_plus_decoy_hla.fa" \
        --probes "${TARGET_BED}" \
        --outdir "${OUTPUT_DIR}" \
        -w "${WORKDIR}/align" \
        -resume
fi

# Compile BAM Samplesheet
echo -e "SampleID\tBAM\tBAI" > "${BAM_SAMPLESHEET}"
find "${OUTPUT_DIR}/aligned_bams" -maxdepth 1 -name "*.bam" | sort | while read -r bam; do
    sname=$(basename "${bam}" .bam)
    bai="${bam}.bai"
    [ ! -f "${bai}" ] && bai="${bam%.bam}.bai"
    echo -e "${sname}\t${bam}\t${bai}" >> "${BAM_SAMPLESHEET}"
done

BAM_COUNT=$(($(wc -l < "${BAM_SAMPLESHEET}") - 1))
echo "Compiled BAM samplesheet with ${BAM_COUNT} certified alignments: ${BAM_SAMPLESHEET}"

# 4. Formulate execution parameters for Optimal Quadrumvirate and 6-Caller + CatBoost
echo "Launching Nextflow CNV-Caller-Combiner for 1KGP transferability..."
echo "Executing: Optimal Consensus Quadrumvirate (k >= 2) + 6-Caller Union + CatBoost Classifier"

nextflow run "${WORKSPACE_DIR}/main.nf" \
    -profile "wits,medium,balanced" \
    -c "/spaces/ywolberg/1kgp_work/1kgp_exclude.config" \
    -params-file "${PARAMS_FILE}" \
    --workflow local \
    --merger_mode truvari \
    --samplesheet_bams "${BAM_SAMPLESHEET}" \
    --target_bed "${TARGET_BED}" \
    --probes "${TARGET_BED}" \
    --probes_bed "${TARGET_BED}" \
    --targets "${TARGET_BED}" \
    --exome_targets "${TARGET_BED}" \
    --truth_bed "${TRUTHSET_BED}" \
    --interval_list "${DATA_DIR}/20130108.exome.targets.hg38.merged.interval_list" \
    --enable_probe_length_harmonisation \
    --min_caller_support 2 \
    --outdir "${OUTPUT_DIR}/cnv_calling" \
    -w "${WORKDIR}/cnv" \
    -resume

# 5. Dynamically compile quality and performance reports & Ingest into dedicated SQLite DB
if [ -f "${WORKSPACE_DIR}/bin/render_quality_and_performance_reports.py" ]; then
    echo "Rendering empirical quality and performance metric reports..."
    python3 "${WORKSPACE_DIR}/bin/render_quality_and_performance_reports.py" \
        --results-dir "${OUTPUT_DIR}/cnv_calling" || true
fi

if [ -f "${WORKSPACE_DIR}/bin/ingest_1kgp_metrics_to_sqlite.py" ]; then
    echo "Compiling and populating dedicated 1KGP benchmark SQLite database..."
    python3 "${WORKSPACE_DIR}/bin/ingest_1kgp_metrics_to_sqlite.py" \
        --results-dir "${OUTPUT_DIR}/cnv_calling" \
        --output-db "${OUTPUT_DIR}/1kgp_benchmark_manifest.sqlite" \
        --sync-home-db "${WORKSPACE_DIR}/data/1kgp_benchmark_manifest.sqlite" || true
fi

echo "========================================================================"
echo "1KGP African Transferability Benchmark execution completed at $(date)"
echo "Results stored in: ${OUTPUT_DIR}/cnv_calling"
echo "========================================================================"
