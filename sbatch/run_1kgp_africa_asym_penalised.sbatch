#!/bin/bash
#SBATCH --job-name=1kgp-afr-asym-penalised
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=48:00:00
#SBATCH --exclude=n05,n06,n11,n18,n26,n28,n31,n43
#SBATCH --output=/spaces/ywolberg/1kgp_afr_asym_penalised_%j.out
#SBATCH --error=/spaces/ywolberg/1kgp_afr_asym_penalised_%j.err
#SBATCH --requeue
#SBATCH --signal=B:TERM@300

# ==============================================================================
# 1000 Genomes Project (1KGP) African Transferability Benchmark (N = 100)
# WITH BOTH:
#   1. Cohort QC Penalisation (Omega_j in [0.10, 1.00] + Asymmetric Reference Pool)
#   2. Target-BED Soft Penalisation (1KGP-Specific Mosdepth Consensus BED)
# Reuses already-aligned GRCh38 BAMs from /spaces/ywolberg/1kgp_transferability_results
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
CKPT_STAGE="${CKPT_STAGE:-run_1kgp_africa_asym_penalised}"
    ckpt_init "${CKPT_DIR}" "${CKPT_STAGE}" "${MAX_RESTARTS:-5}" "${CKPT_GRACE_SEC:-240}"
    CKPT_AUTO_MARK_ON_SUCCESS=1
    ckpt_guard_done
fi
# <<< CNV-CALLER-COMBINER CHECKPOINT GUARD <<<

WORKSPACE_DIR="/home/ywolberg/CNV-Caller-Combiner"
DATA_DIR="/spaces/ywolberg/1kgp_exomes_fastq"
BAM_DIR="/spaces/ywolberg/1kgp_transferability_results/aligned_bams"
BAM_SAMPLESHEET="/spaces/ywolberg/1kgp_transferability_results/samplesheet_bams.tsv"
OUTPUT_DIR="/spaces/ywolberg/1kgp_africa_asym_penalised_results"
WORKDIR="/spaces/ywolberg/1kgp_africa_asym_work"
TARGET_BED="${DATA_DIR}/20130108.exome.targets.hg38.merged.bed"
INTERVAL_LIST="${DATA_DIR}/20130108.exome.targets.hg38.merged.interval_list"
TRUTHSET_BED="${DATA_DIR}/truthset/1kgp-100-exome-cnv-truthset.hg38.bed"
PARAMS_FILE="${WORKSPACE_DIR}/params/1kgp/params-1kgp-transferability.json"

QC_OUTDIR="${OUTPUT_DIR}/qc_results"
MOSDEPTH_OUTDIR="${OUTPUT_DIR}/mosdepth_consensus"
PENALTIES_TSV="${OUTPUT_DIR}/1kgp_sample_qc_penalties.tsv"
CERTIFIED_SAMPLES="${OUTPUT_DIR}/1kgp_certified_reference_samples.txt"

echo "========================================================================"
echo "Starting 1KGP African Asymmetric-Penalised Rerun (N=100) at $(date)"
echo "Host: $(hostname)"
echo "Output Dir: ${OUTPUT_DIR}"
echo "========================================================================"

mkdir -p "${OUTPUT_DIR}" "${QC_OUTDIR}" "${MOSDEPTH_OUTDIR}" "${OUTPUT_DIR}/cnv_calling" "${WORKDIR}"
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

# ------------------------------------------------------------------------------
# STAGE 1: Target-Aware Cohort QC & Continuous Penalty Computation (Omega_j)
# ------------------------------------------------------------------------------
echo "[Stage 1/4] Running Target-Aware Cohort QC on 100 1KGP African BAMs..."
nextflow run "${WORKSPACE_DIR}/modules/sample-qc/target-aware-exome-sequencing-quality-assess.nf" \
    -c "${WORKSPACE_DIR}/nextflow.config" \
    -c "/spaces/ywolberg/1kgp_work/1kgp_exclude.config" \
    -profile "wits,medium" \
    --input_dir "${BAM_DIR}" \
    --ref_genome "/dataG/ddd/data/resources/hg38/GRCh38_full_analysis_set_plus_decoy_hla.fa" \
    --target_bed "${TARGET_BED}" \
    --output_dir "${QC_OUTDIR}" \
    -w "${WORKDIR}/qc" \
    -resume

MQC_TSV=$(find "${QC_OUTDIR}" -name "multiqc_general_stats.txt" | head -n 1)
QC_MERGED="${OUTPUT_DIR}/1kgp_qc_summary_merged.tsv"
echo "Located MultiQC general stats: ${MQC_TSV}"

python3 - "${MQC_TSV}" "${QC_MERGED}" <<'PYEOF'
import sys, pandas as pd
df = pd.read_csv(sys.argv[1], sep="\t")
df["Sample"] = df["Sample"].astype(str).str.replace("_qualimap$", "", regex=True)
merged = df.groupby("Sample", as_index=False).first()
merged.to_csv(sys.argv[2], sep="\t", index=False)
print(f"Coalesced MultiQC stats to {len(merged)} unique samples -> {sys.argv[2]}")
PYEOF

python3 "${WORKSPACE_DIR}/bin/compute_sample_qc_penalties.py" \
    --qc-summary-tsv "${QC_MERGED}" \
    --output-tsv "${PENALTIES_TSV}" \
    --certified-samples-out "${CERTIFIED_SAMPLES}"

# Safety guard: ensure asymmetric reference pool has >= 20 samples even on lower-depth HiSeq 2000 exomes
CERT_COUNT=$(wc -l < "${CERTIFIED_SAMPLES}" 2>/dev/null || echo 0)
echo "Strict Tier-1 certified reference controls: ${CERT_COUNT}"
if [ "${CERT_COUNT}" -lt 20 ]; then
    echo "Fewer than 20 strict Tier-1 samples (expected on lower-depth 1KGP HiSeq 2000); selecting top 50 samples by Omega_j as asymmetric reference pool..."
    python3 - "${PENALTIES_TSV}" "${CERTIFIED_SAMPLES}" <<'PYEOF'
import sys, pandas as pd
df = pd.read_csv(sys.argv[1], sep="\t")
top = df.sort_values("Omega", ascending=False).head(50)["SampleID"].tolist()
with open(sys.argv[2], "w") as out:
    for s in top:
        out.write(f"{s}\n")
print(f"Wrote {len(top)} highest-Omega reference samples to {sys.argv[2]} (min Omega={df.sort_values('Omega', ascending=False).head(50)['Omega'].min():.4f})")
PYEOF
fi

export EXOMEDEPTH_REFERENCE_SAMPLES="${CERTIFIED_SAMPLES}"
export CANOES_REFERENCE_SAMPLES="${CERTIFIED_SAMPLES}"

# ------------------------------------------------------------------------------
# STAGE 2: Build 1KGP-Specific Empirical Mosdepth Consensus Target BED
# ------------------------------------------------------------------------------
echo "[Stage 2/4] Building 1KGP-specific empirical Mosdepth consensus target BED..."
nextflow run "${WORKSPACE_DIR}/workflows/utilities/build_mosdepth_consensus_bed.nf" \
    -c "${WORKSPACE_DIR}/nextflow.config" \
    -c "/spaces/ywolberg/1kgp_work/1kgp_exclude.config" \
    -profile "wits,medium" \
    -params-file "${PARAMS_FILE}" \
    --samplesheet_bams "${BAM_SAMPLESHEET}" \
    --target_bed "${TARGET_BED}" \
    --outdir "${MOSDEPTH_OUTDIR}" \
    -w "${WORKDIR}/mosdepth" \
    -resume

CONSENSUS_BED=$(find "${MOSDEPTH_OUTDIR}" -name "*karyotypic_consensus.bed" -o -name "*consensus*.bed" | head -n 1)
if [ -z "${CONSENSUS_BED}" ] || [ ! -s "${CONSENSUS_BED}" ]; then
    echo "WARNING: Mosdepth consensus BED empty/not found; falling back to TARGET_BED"
    CONSENSUS_BED="${TARGET_BED}"
fi
echo "Active Target-BED Penalisation Consensus BED: ${CONSENSUS_BED} ($(wc -l < "${CONSENSUS_BED}") intervals)"
export CONSENSUS_BED="${CONSENSUS_BED}"

# ------------------------------------------------------------------------------
# STAGE 3: Asymmetric Penalised 6-Caller + Truvari + Feature Extraction Rerun
# ------------------------------------------------------------------------------
echo "[Stage 3/4] Running Asymmetric Penalised CNV-Caller-Combiner (Cohort QC + Target-BED Penalisation)..."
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
    --sample_qc_penalties "${PENALTIES_TSV}" \
    --reference_samples "${CERTIFIED_SAMPLES}" \
    --consensus_bed "${CONSENSUS_BED}" \
    --skip_ml_training true \
    --min_caller_support 2 \
    --outdir "${OUTPUT_DIR}/cnv_calling" \
    -w "${WORKDIR}/cnv" \
    -resume

# ------------------------------------------------------------------------------
# STAGE 4: Empirical Quality/Performance Reports & SQLite Ingestion
# ------------------------------------------------------------------------------
echo "[Stage 4/4] Rendering reports & ingesting 1KGP Asymmetric Penalised SQLite DB..."
if [ -f "${WORKSPACE_DIR}/bin/render_quality_and_performance_reports.py" ]; then
    python3 "${WORKSPACE_DIR}/bin/render_quality_and_performance_reports.py" \
        --results-dir "${OUTPUT_DIR}/cnv_calling" || true
fi

if [ -f "${WORKSPACE_DIR}/bin/ingest_1kgp_metrics_to_sqlite.py" ]; then
    python3 "${WORKSPACE_DIR}/bin/ingest_1kgp_metrics_to_sqlite.py" \
        --results-dir "${OUTPUT_DIR}/cnv_calling" \
        --db-path "${OUTPUT_DIR}/1kgp_asym_benchmark_manifest.sqlite" \
        --out-dir "${OUTPUT_DIR}/1kgp_asym_benchmark_manifest.sqlite" || true
fi

echo "========================================================================"
echo "1KGP African Asymmetric-Penalised Rerun completed at $(date)"
echo "Results stored in: ${OUTPUT_DIR}/cnv_calling"
echo "========================================================================"
