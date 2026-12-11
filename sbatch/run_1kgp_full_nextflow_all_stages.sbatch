#!/usr/bin/env bash

# =============================================================================
# FULL ALL-STAGES NEXTFLOW RUN: 1KGP (EUR 20 + AFR 100, PANGENOME & LINEAR)
# + NATIVE NEXTFLOW --workflow ablation (DDD-UK 90, 1KGP-EUR 20, 1KGP-AFR 100)
# =============================================================================
# Executes EVERY stage strictly inside Nextflow DSL2 (unified main repo):
#   - Reuses certified Stage 4 raw caller VCFs + CNVkit .cnr via --prebuilt_caller_vcfs
#   - Runs SvABA local de novo assembly + Stage 8 zero-attrition breakpoint refinement
#   - Runs per-sample parallel Path B quality filtering (Stage 5, |log2| >= 0.45)
#   - Runs Lander-Waterman score normalisation (Stage 6)
#   - Runs Truvari intra-sample & inter-sample consensus merging (Stages 7, 9)
#   - Runs Feature Extraction incl. 12 pg_* graph features + Cohort DB (Stages 10-11)
#   - Runs IN-PIPELINE CatBoost CV + prediction using native truth_bed (Stages 12-13)
#   - Runs internal cohort IAF < 1% filtering (Stage 16)
#   - Runs AnnotSV + ClassifyCNV + ACMG 1-5 / 4_5 VCF & CSV stratification (Stages 17-18)
#   - Runs fixed Attrition Funnel + 192-combo analytical validity eval (Stages 14-15)
#   - Runs native Nextflow --workflow ablation (8-arm Linear vs. Pangenome + zero-shot)
#
# Writes to sibling *_full_nf directories so certified baseline stage2_local /
# cnv_calling outputs from Job 8048790 stay 100% preserved for provenance.
# =============================================================================

#SBATCH --job-name=nf-1kgp-allstages-ablat
#SBATCH --output=/spaces/ywolberg/slurm-%x-%j.out
#SBATCH --error=/spaces/ywolberg/slurm-%x-%j.err
#SBATCH --partition=batch
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --nodes=1
#SBATCH --exclude=n05,n06,n11,n18,n26,n28,n31,n43
#SBATCH --signal=B:TERM@300
#SBATCH --requeue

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
CKPT_STAGE="${CKPT_STAGE:-run_1kgp_full_nextflow_all_stages}"
    ckpt_init "${CKPT_DIR}" "${CKPT_STAGE}" "${MAX_RESTARTS:-5}" "${CKPT_GRACE_SEC:-240}"
    CKPT_AUTO_MARK_ON_SUCCESS=1
    ckpt_guard_done
fi
# <<< CNV-CALLER-COMBINER CHECKPOINT GUARD <<<

REPO="/home/ywolberg/CNV-Caller-Combiner"
CACHE_DIR="/spaces/${USER}/nxf_cache"
FAMILY_MAP="${REPO}/data/1kgp_family_map.tsv"
DDDUK_PG_MODEL="/spaces/ywolberg/ddduk_pangenome_90/stage2_local/catboost_prediction/predicted_vcfs/catboost_model.cbm"
ABLATION_ROOT="/spaces/ywolberg/nextflow_catboost_ablation_path_b"

if [ -f /etc/profile.d/modules.sh ]; then
    source /etc/profile.d/modules.sh
fi
module load java/21 nextflow/25.10 samtools/1.23 bedtools/2.30.0 SURVIVOR/1.0.7 || true
export PATH="/opt/exp_soft/bioinf/nextflow/25.10:${PATH}"
if [ -f "/home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/.venv/bin/activate" ]; then
    source /home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/.venv/bin/activate
fi

mkdir -p "${CACHE_DIR}" "${ABLATION_ROOT}"
export NXF_OPTS="-Xms4g -Xmx20g -Djdk.lang.Process.launchMechanism=VFORK"
export NXF_APPTAINER_CACHEDIR="${CACHE_DIR}"
export NXF_SINGULARITY_CACHEDIR="${CACHE_DIR}"
export NXF_ANSI_LOG=false

run_cohort_full_nf() {
    local label="$1"
    local params_json="$2"
    local prebuilt_dir="$3"
    local outdir="$4"
    local workdir="$5"
    local max_q="$6"
    local extra_cfg="$7"

    if [ -f "${outdir}/.full_nf_allstages_done" ]; then
        echo "[SKIP] ${label} already completed (${outdir}/.full_nf_allstages_done)"
        return 0
    fi

    echo "=========================================================================="
    echo " [NEXTFLOW] ${label}"
    echo "   params   : ${params_json}"
    echo "   prebuilt : ${prebuilt_dir}"
    echo "   outdir   : ${outdir}"
    echo "   start    : $(date)"
    echo "=========================================================================="
    mkdir -p "${outdir}" "${workdir}"
    export NXF_HOME="${outdir}/.nxf_home"
    cd "${outdir}"

    local cfg_args=()
    if [ -n "${extra_cfg}" ] && [ -f "${extra_cfg}" ]; then
        cfg_args+=( -c "${extra_cfg}" )
    fi

    nextflow run "${REPO}/main.nf" \
        -profile "wits,medium,balanced,denet" \
        "${cfg_args[@]}" \
        -params-file "${params_json}" \
        --prebuilt_caller_vcfs "${prebuilt_dir}" \
        --outdir "${outdir}" \
        --run_svaba true \
        --run_refinement true \
        --skip_ml_training false \
        --skip_acmg_stratification false \
        --min_caller_support 2 \
        --max_queue_size "${max_q}" \
        -w "${workdir}" \
        -resume

    date -u +"%Y-%m-%dT%H:%M:%SZ" > "${outdir}/.full_nf_allstages_done"
    echo " [OK] Completed ${label} ($(date))"
}

# --- PART A: End-to-End 20-Stage Nextflow Runs (SvABA + In-Pipeline CatBoost + ACMG Strat) ---

run_cohort_full_nf \
    "1/4 1KGP-EUR 20 Pangenome (All Stages)" \
    "${REPO}/params/1kgp/params-1kgp-eur-pangenome-stage2-local.json" \
    "/spaces/ywolberg/1kgp_eur_pangenome_20/stage2_local" \
    "/spaces/ywolberg/1kgp_eur_pangenome_20/stage2_full_nf" \
    "/spaces/ywolberg/1kgp_eur_pangenome_20/work_full_nf" \
    20 \
    "/spaces/ywolberg/1kgp_work/1kgp_exclude.config"

run_cohort_full_nf \
    "2/4 1KGP-EUR 20 Linear (All Stages)" \
    "${REPO}/params/1kgp/params-1kgp-eur-control.json" \
    "/spaces/ywolberg/1kgp_eur_control_results/cnv_calling" \
    "/spaces/ywolberg/1kgp_eur_control_results/cnv_calling_full_nf" \
    "/spaces/ywolberg/1kgp_eur_work/work_full_nf" \
    20 \
    "/spaces/ywolberg/1kgp_work/1kgp_exclude.config"

run_cohort_full_nf \
    "3/4 1KGP-AFR 100 Pangenome (All Stages)" \
    "${REPO}/params/1kgp/params-1kgp-afr-pangenome-stage2-local.json" \
    "/spaces/ywolberg/1kgp_afr_pangenome_100/stage2_local" \
    "/spaces/ywolberg/1kgp_afr_pangenome_100/stage2_full_nf" \
    "/spaces/ywolberg/1kgp_afr_pangenome_100/work_full_nf" \
    25 \
    "/spaces/ywolberg/1kgp_work/1kgp_exclude.config"

run_cohort_full_nf \
    "4/4 1KGP-AFR 100 Linear (All Stages)" \
    "${REPO}/params/1kgp/params-1kgp-transferability.json" \
    "/spaces/ywolberg/1kgp_transferability_results/cnv_calling" \
    "/spaces/ywolberg/1kgp_transferability_results/cnv_calling_full_nf" \
    "/spaces/ywolberg/1kgp_work/work_full_nf_afr_linear" \
    25 \
    "/spaces/ywolberg/1kgp_work/1kgp_exclude.config"

# --- PART B: Native Nextflow --workflow ablation (8-Arm Linear vs. Pangenome + Zero-Shot) ---

run_ablation_nf() {
    local cohort="$1"
    local pg_feat="$2"
    local lin_feat="$3"
    local truth="$4"
    local probes="$5"
    local map_f="$6"
    local fam_f="$7"
    local zs_model="$8"
    local done_flag="${ABLATION_ROOT}/.${cohort}.ablation_done"

    if [ -f "${done_flag}" ]; then
        echo "[SKIP] Ablation ${cohort} already done"
        return 0
    fi
    echo "=========================================================================="
    echo " [NEXTFLOW --workflow ablation] ${cohort} ($(date))"
    echo "=========================================================================="
    mkdir -p "${ABLATION_ROOT}/work_${cohort}"
    export NXF_HOME="${ABLATION_ROOT}/.nxf_home_${cohort}"
    cd "${ABLATION_ROOT}"

    local opt_args=()
    [ -n "${map_f}" ] && [ -f "${map_f}" ] && opt_args+=( --map_file "${map_f}" )
    [ -n "${fam_f}" ] && [ -f "${fam_f}" ] && opt_args+=( --ablation_family_map "${fam_f}" )
    [ -n "${zs_model}" ] && [ -f "${zs_model}" ] && opt_args+=( --ablation_zero_shot_model "${zs_model}" )

    nextflow run "${REPO}/main.nf" \
        -profile "wits,medium,balanced,denet" \
        --workflow ablation \
        --outdir "${ABLATION_ROOT}" \
        --ablation_cohort_name "${cohort}" \
        --ablation_pangenome_features_dir "${pg_feat}" \
        --ablation_linear_features_dir "${lin_feat}" \
        --ablation_truth_bed "${truth}" \
        --probes_bed "${probes}" \
        --ablation_n_folds 5 \
        --ablation_bootstrap_n 1000 \
        --ablation_seed 42 \
        --bind_paths "/spaces,/dataG,/home/ywolberg,/dataB/aux,/dataG/ddd,/dataG/ddd-2023" \
        "${opt_args[@]}" \
        -w "${ABLATION_ROOT}/work_${cohort}" \
        -resume

    date -u +"%Y-%m-%dT%H:%M:%SZ" > "${done_flag}"
    echo " [OK] Ablation ${cohort} complete ($(date))"
}

run_ablation_nf \
    "DDDUK_90_PathB" \
    "/spaces/ywolberg/ddduk_pangenome_90/stage2_local/out_FEATURES" \
    "/spaces/ywolberg/asymmetric-penalised-12-suites-90samples/control/balanced_truvari/out_FEATURES" \
    "/spaces/ywolberg/DECIPHERING_DD_DATA/DDD_UK_DATA/ddduk-truthset-cnvs/truth_labels.tsv" \
    "/dataG/ddd/data/resources/canoes/probes_sanger.bed" \
    "" \
    "" \
    ""

run_ablation_nf \
    "1KGP_EUR_20_PathB_FullNF" \
    "/spaces/ywolberg/1kgp_eur_pangenome_20/stage2_full_nf/out_FEATURES" \
    "/spaces/ywolberg/1kgp_eur_control_results/cnv_calling_full_nf/out_FEATURES" \
    "/spaces/ywolberg/1kgp_eur_control_fastq/truthset/1kgp-20-ceu-exome-cnv-truthset.hg38.bed" \
    "/spaces/ywolberg/1kgp_exomes_fastq/20130108.exome.targets.hg38.merged.bed" \
    "" \
    "${FAMILY_MAP}" \
    "${DDDUK_PG_MODEL}"

run_ablation_nf \
    "1KGP_AFR_100_PathB_FullNF" \
    "/spaces/ywolberg/1kgp_afr_pangenome_100/stage2_full_nf/out_FEATURES" \
    "/spaces/ywolberg/1kgp_transferability_results/cnv_calling_full_nf/out_FEATURES" \
    "/spaces/ywolberg/1kgp_exomes_fastq/truthset/1kgp-100-exome-cnv-truthset.hg38.bed" \
    "/spaces/ywolberg/1kgp_exomes_fastq/20130108.exome.targets.hg38.merged.bed" \
    "" \
    "${FAMILY_MAP}" \
    "${DDDUK_PG_MODEL}"

echo "=========================================================================="
echo " ALL 4 COHORT RUNS + 3 NATIVE NEXTFLOW ABLATIONS COMPLETED ($(date))"
echo "=========================================================================="
