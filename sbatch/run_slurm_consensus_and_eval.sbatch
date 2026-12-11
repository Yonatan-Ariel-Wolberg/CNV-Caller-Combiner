#!/usr/bin/env bash
#SBATCH --job-name=consensus-and-eval
#SBATCH --output=slurm-%x-%j.out
#SBATCH --error=slurm-%x-%j.err
#SBATCH --partition=batch
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --requeue
#SBATCH --signal=B:TERM@300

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
CKPT_STAGE="${CKPT_STAGE:-run_slurm_consensus_and_eval}"
    ckpt_init "${CKPT_DIR}" "${CKPT_STAGE}" "${MAX_RESTARTS:-5}" "${CKPT_GRACE_SEC:-240}"
    CKPT_AUTO_MARK_ON_SUCCESS=1
    ckpt_guard_done
fi
# <<< CNV-CALLER-COMBINER CHECKPOINT GUARD <<<

# Load environment modules
module load java/21 nextflow/25.10 samtools/1.23 bedtools/2.30.0 SURVIVOR/1.0.7

# Python Environment Activation (needed for evaluation scripts inside e2e)
source /home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/.venv/bin/activate

export NXF_ANSI_LOG=false

# Clean stale locks in the work directory if any
find /home/ywolberg/cnv-caller-combiner-results/first-test/work/ -name "LOCK" -delete 2>/dev/null || true

cd /home/ywolberg/CNV-Caller-Combiner

# =====================================================================
# 1. Run the consensus workflows (with AnnotSV 3.5.10 auto-download)
# =====================================================================
echo "Running SURVIVOR Control consensus..."
nextflow run cnv-caller-combiner.nf \
  -profile medium \
  --workflow survivor \
  --canoes_dir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_inputs/Control/canoes \
  --clamms_dir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_inputs/Control/clamms \
  --xhmm_dir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_inputs/Control/xhmm \
  --cnvkit_dir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_inputs/Control/cnvkit \
  --gcnv_dir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_inputs/Control/gcnv \
  --outdir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_survivor_control \
  -resume

echo "Running Truvari Control consensus..."
nextflow run cnv-caller-combiner.nf \
  -profile medium \
  --workflow truvari \
  --canoes_dir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_inputs/Control/canoes \
  --clamms_dir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_inputs/Control/clamms \
  --xhmm_dir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_inputs/Control/xhmm \
  --cnvkit_dir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_inputs/Control/cnvkit \
  --gcnv_dir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_inputs/Control/gcnv \
  --outdir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_truvari_control \
  -resume

echo "Running SURVIVOR Mosdepth consensus..."
nextflow run cnv-caller-combiner.nf \
  -profile medium \
  --workflow survivor \
  --canoes_dir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_inputs/Mosdepth/canoes \
  --clamms_dir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_inputs/Mosdepth/clamms \
  --xhmm_dir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_inputs/Mosdepth/xhmm \
  --cnvkit_dir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_inputs/Mosdepth/cnvkit \
  --gcnv_dir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_inputs/Mosdepth/gcnv \
  --outdir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_survivor_mosdepth \
  -resume

echo "Running Truvari Mosdepth consensus..."
nextflow run cnv-caller-combiner.nf \
  -profile medium \
  --workflow truvari \
  --canoes_dir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_inputs/Mosdepth/canoes \
  --clamms_dir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_inputs/Mosdepth/clamms \
  --xhmm_dir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_inputs/Mosdepth/xhmm \
  --cnvkit_dir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_inputs/Mosdepth/cnvkit \
  --gcnv_dir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_inputs/Mosdepth/gcnv \
  --outdir /home/ywolberg/cnv-caller-combiner-results/first-test/CNV-Caller-Combiner-results/consensus_truvari_mosdepth \
  -resume

# =====================================================================
# 2. Run the comprehensive single-caller evaluations
# =====================================================================
echo "Running comprehensive single-caller evaluations..."
python3 bin/evaluate_caller_performance.py

echo "SLURM Batch Job Completed Successfully!"
