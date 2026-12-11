#!/bin/bash
#SBATCH --job-name=1kgp-eur-control-20
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=48:00:00
#SBATCH --exclude=n05,n06,n11,n18,n26,n28,n31,n43
#SBATCH --output=/spaces/ywolberg/1kgp_eur_control_%j.out
#SBATCH --error=/spaces/ywolberg/1kgp_eur_control_%j.err
#SBATCH --requeue
#SBATCH --signal=B:TERM@300

# ==============================================================================
# 1000 Genomes Project (1KGP) European (CEU) Control Arm (n = 20)
# Exact 1:1 platform-matched control for the African 1KGP Transferability Arm:
#   Center: Broad Institute (BI) | Platform: Illumina HiSeq 2000 | Kit: Agilent v2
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
CKPT_STAGE="${CKPT_STAGE:-run_1kgp_eur_control}"
    ckpt_init "${CKPT_DIR}" "${CKPT_STAGE}" "${MAX_RESTARTS:-5}" "${CKPT_GRACE_SEC:-240}"
    CKPT_AUTO_MARK_ON_SUCCESS=1
    ckpt_guard_done
fi
# <<< CNV-CALLER-COMBINER CHECKPOINT GUARD <<<

WORKSPACE_DIR="/home/ywolberg/CNV-Caller-Combiner"
DATA_DIR="/spaces/ywolberg/1kgp_eur_control_fastq"
OUTPUT_DIR="/spaces/ywolberg/1kgp_eur_control_results"
WORKDIR="/spaces/ywolberg/1kgp_eur_work"
TARGET_BED="/spaces/ywolberg/1kgp_exomes_fastq/20130108.exome.targets.hg38.merged.bed"
INTERVAL_LIST="/spaces/ywolberg/1kgp_exomes_fastq/20130108.exome.targets.hg38.merged.interval_list"
TRUTHSET_BED="${DATA_DIR}/truthset/1kgp-20-ceu-exome-cnv-truthset.hg38.bed"
MANIFEST="${DATA_DIR}/sample_fastq_manifest.tsv"
PARAMS_FILE="${WORKSPACE_DIR}/params/1kgp/params-1kgp-eur-control.json"

echo "========================================================================"
echo "Starting 1KGP European (CEU) Control Arm (n=20) at $(date)"
echo "Host: $(hostname)"
echo "========================================================================"

mkdir -p "${DATA_DIR}" "${OUTPUT_DIR}" "${OUTPUT_DIR}/aligned_bams" "${OUTPUT_DIR}/cnv_calling" "${WORKDIR}"
cd "${OUTPUT_DIR}"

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

# 1. Prepare manifest, sex info, and GRCh38 truthset BED
python3 "${WORKSPACE_DIR}/bin/prepare_1kgp_eur_control.py"

# 2. Download, MD5/gzip-verify, and losslessly merge ALL SRR runs per CEU sample via AWS S3
#    (Preserves already-complete single-run FASTQs & BAMs; quarantines stale partial BAMs if upgraded)
echo "Syncing ALL paired exome runs for 20 CEU samples from AWS S3 (1000 Genomes Open Data)..."
python3 "${WORKSPACE_DIR}/bin/sync_1kgp_multirun_fastqs_s3.py" \
    --runs-manifest "${DATA_DIR}/sample_fastq_runs.tsv" \
    --dest-dir "${DATA_DIR}" \
    --invalidate-bams-dir "${OUTPUT_DIR}/aligned_bams" \
    --workers 8

# 3. Align FASTQs to GRCh38 BAMs via Nextflow fastq_to_bam
BAM_SAMPLESHEET="${OUTPUT_DIR}/samplesheet_bams.tsv"
EXISTING_BAMS=$(find "${OUTPUT_DIR}/aligned_bams" -maxdepth 1 -name "*.bam" 2>/dev/null | wc -l || echo 0)
if [ "${EXISTING_BAMS}" -lt 20 ]; then
    echo "Aligning CEU FASTQs to GRCh38 BAMs (${EXISTING_BAMS}/20 currently present)..."
    nextflow run "${WORKSPACE_DIR}/main.nf" \
        -profile "wits,medium" \
        -c "/spaces/ywolberg/1kgp_work/1kgp_exclude.config" \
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
echo "Compiled CEU BAM samplesheet ($(($(wc -l < "${BAM_SAMPLESHEET}") - 1)) BAMs): ${BAM_SAMPLESHEET}"

# 4. Run full 6-caller local workflow + Truvari merging + feature extraction
echo "Launching CNV-Caller-Combiner (balanced + truvari) for 20 CEU control exomes..."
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
    --interval_list "${INTERVAL_LIST}" \
    --enable_probe_length_harmonisation \
    --min_caller_support 2 \
    --outdir "${OUTPUT_DIR}/cnv_calling" \
    -w "${WORKDIR}/cnv" \
    -resume

echo "========================================================================"
echo "1KGP European (CEU) Control Arm (n=20) completed at $(date)"
echo "========================================================================"
