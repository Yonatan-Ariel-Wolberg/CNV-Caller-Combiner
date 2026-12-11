#!/usr/bin/env bash

# =============================================================================
# MASTER PATH B SBATCH SCRIPT: 3-COHORT PANGENOME STAGE 5-20 REFRESH
# =============================================================================
# Refreshes Stages 5-20 across all 3 HPRC v2.1 GRCh38 pangenome-surjected
# cohorts (DDD-UK N=90, 1KGP-EUR N=20, 1KGP-AFR N=100) using -resume over
# existing Stage 4 caches in work_stage2 + .nextflow/cache, applying:
#   1. Calibrated CNVkit |FOLD_CHANGE_LOG| >= 0.45 amplitude gate (Path B),
#      eliminating 73%-92% of low-amplitude off-target CNVkit FP probes that
#      previously accounted for >95% of Pangenome All-6 Union FPs.
#   2. Node-local scratch hardening & exit-104 BeeGFS retry in RUN_ANNOTSV.
#   3. Full preservation of all 12 pg_* pangenome CatBoost features, soft
#      Target BED penalisation (consensus_bed), and Asymmetric Cohort QC
#      penalisation (sample_qc_penalties) in the pangenome worktree.
#
# Expected runtime: ~1.5-2.0 hours total (100% Stage 4 cache hits!).
# =============================================================================

#SBATCH --job-name=pangenome-3cohorts-path-b
#SBATCH --output=/spaces/ywolberg/ddduk_pangenome_90/slurm-%x-%j.out
#SBATCH --error=/spaces/ywolberg/ddduk_pangenome_90/slurm-%x-%j.err
#SBATCH --partition=batch
#SBATCH --time=24:00:00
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
CKPT_STAGE="${CKPT_STAGE:-run_pangenome_3cohorts_path_b}"
    ckpt_init "${CKPT_DIR}" "${CKPT_STAGE}" "${MAX_RESTARTS:-5}" "${CKPT_GRACE_SEC:-240}"
    CKPT_AUTO_MARK_ON_SUCCESS=1
    ckpt_guard_done
fi
# <<< CNV-CALLER-COMBINER CHECKPOINT GUARD <<<

WORKTREE_DIR="/spaces/ywolberg/CNV-Caller-Combiner-pangenome-worktree"
MAIN_REPO="/home/ywolberg/CNV-Caller-Combiner"
# CRITICAL: Match the exact Singularity/Apptainer cache directory used by the original
# Stage 2 runs (high_mclean, distraught_bhaskara, astonishing_yalow) so Nextflow's
# container-path hash preserves 100% of Stage 4 caller caches!
CACHE_DIR="/spaces/${USER}/nxf_cache"
RUN_STAMP="$(date +%Y%m%d_%H%M%S)"

if [ -f /etc/profile.d/modules.sh ]; then
    source /etc/profile.d/modules.sh
fi
module load java/21 nextflow/25.10 samtools/1.23 bedtools/2.30.0 SURVIVOR/1.0.7 || true
export PATH="/opt/exp_soft/bioinf/nextflow/25.10:${PATH}"
if [ -f "/home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/.venv/bin/activate" ]; then
    source /home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/.venv/bin/activate
fi

mkdir -p "${CACHE_DIR}"
export NXF_OPTS="-Xms4g -Xmx20g -Djdk.lang.Process.launchMechanism=VFORK"
export NXF_APPTAINER_CACHEDIR="${CACHE_DIR}"
export NXF_SINGULARITY_CACHEDIR="${CACHE_DIR}"
export NXF_ANSI_LOG=false

# Verify /spaces/${USER}/nxf_cache exists (do NOT rewrite container cache paths)
if [ ! -d "${CACHE_DIR}" ]; then
    echo "ERROR: Expected original container cache dir missing: ${CACHE_DIR}" >&2
    exit 1
fi

snapshot_pre_path_b() {
    local base_dir="$1"
    local outdir="$2"
    local snap_dir="${base_dir}/archive_pre_path_b_reports_${RUN_STAMP}"
    mkdir -p "${snap_dir}"
    for rel in \
        performance_metrics_comprehensive_report.md \
        quality_metrics_comprehensive_report.md \
        evaluate-results/analytical_validity_combos \
        catboost_prediction \
        consensus_acmg_reports \
        stage_specific_reports; do
        if [ -e "${outdir}/${rel}" ]; then
            mkdir -p "$(dirname "${snap_dir}/${rel}")"
            cp -a "${outdir}/${rel}" "${snap_dir}/${rel}"
        fi
    done
    echo "  [Snapshot] Saved pre-Path-B reports -> ${snap_dir}"
}

echo "=========================================================================="
echo " 3-COHORT PANGENOME PATH B STAGE 5-20 REFRESH"
echo " Start: $(date) | Host: $(hostname)"
echo " Worktree: ${WORKTREE_DIR}"
echo "=========================================================================="

# =============================================================================
# COHORT 1: DDD-UK 90-SAMPLE PANGENOME (Control BED + Soft TargetPen + QC Pen)
# =============================================================================
DDDUK_BASE="/spaces/ywolberg/ddduk_pangenome_90"
DDDUK_OUT="${DDDUK_BASE}/stage2_local"
DDDUK_WORK="${DDDUK_BASE}/work_stage2"
DDDUK_PARAMS="${WORKTREE_DIR}/params/ddd-uk/params-ddduk-pangenome-stage2-local.json"
CERTIFIED_SAMPLES="${WORKTREE_DIR}/data/certified_reference_samples.txt"
CONSENSUS_BED="/spaces/ywolberg/DECIPHERING_DD_DATA/DDD_UK_DATA/mosdepth/ddduk_karyotypic_consensus.bed"

if [ -f "${DDDUK_OUT}/.path_b_pg_refreshed" ]; then
    echo "SKIPPING ALREADY-REFRESHED: DDD-UK 90 Pangenome"
else
    echo "=========================================================================="
    echo " [1/3] REFRESHING: DDD-UK 90 Pangenome (Balanced, Truvari, 12 pg_* CatBoost)"
    echo " Start: $(date)"
    echo "=========================================================================="
    snapshot_pre_path_b "${DDDUK_BASE}" "${DDDUK_OUT}"
    export NXF_HOME="${DDDUK_OUT}/.nxf_home"
    export EXOMEDEPTH_REFERENCE_SAMPLES="${CERTIFIED_SAMPLES}"
    export CANOES_REFERENCE_SAMPLES="${CERTIFIED_SAMPLES}"
    export CONSENSUS_BED="${CONSENSUS_BED}"
    cd "${DDDUK_OUT}"

    nextflow run "${WORKTREE_DIR}/main.nf" \
        -profile "wits,medium,balanced,denet" \
        -params-file "${DDDUK_PARAMS}" \
        --max_queue_size 35 \
        -w "${DDDUK_WORK}" \
        -resume high_mclean

    if [ -f "${WORKTREE_DIR}/bin/render_quality_and_performance_reports.py" ]; then
        python3 "${WORKTREE_DIR}/bin/render_quality_and_performance_reports.py" \
            --results-dir "${DDDUK_OUT}"
    fi
    date -u +"%Y-%m-%dT%H:%M:%SZ" > "${DDDUK_OUT}/.path_b_pg_refreshed"
    echo " [OK] Completed DDD-UK 90 Pangenome Path B refresh ($(date))"
fi

# =============================================================================
# COHORT 2: 1KGP-EUR 20-SAMPLE PANGENOME (Balanced, Truvari)
# =============================================================================
EUR_BASE="/spaces/ywolberg/1kgp_eur_pangenome_20"
EUR_OUT="${EUR_BASE}/stage2_local"
EUR_WORK="${EUR_BASE}/work_stage2"
EUR_PARAMS="${EUR_BASE}/params_stage2_local.json"

if [ -f "${EUR_OUT}/.path_b_pg_refreshed" ]; then
    echo "SKIPPING ALREADY-REFRESHED: 1KGP-EUR 20 Pangenome"
else
    echo "=========================================================================="
    echo " [2/3] REFRESHING: 1KGP-EUR 20 Pangenome (Balanced, Truvari)"
    echo " Start: $(date)"
    echo "=========================================================================="
    snapshot_pre_path_b "${EUR_BASE}" "${EUR_OUT}"
    export NXF_HOME="${EUR_OUT}/.nxf_home"
    unset EXOMEDEPTH_REFERENCE_SAMPLES CANOES_REFERENCE_SAMPLES CONSENSUS_BED || true
    cd "${EUR_OUT}"

    nextflow run "${WORKTREE_DIR}/main.nf" \
        -profile "wits,medium,balanced,denet" \
        -c "/spaces/ywolberg/1kgp_work/1kgp_exclude.config" \
        -c "/spaces/ywolberg/1kgp_work/1kgp_exomedepth_override.config" \
        -params-file "${EUR_PARAMS}" \
        --min_caller_support 2 \
        --exomedepth_batch_size 20 \
        --max_queue_size 20 \
        -w "${EUR_WORK}" \
        -resume distraught_bhaskara

    if [ -f "${WORKTREE_DIR}/bin/render_quality_and_performance_reports.py" ]; then
        python3 "${WORKTREE_DIR}/bin/render_quality_and_performance_reports.py" \
            --results-dir "${EUR_OUT}" \
            --target-bed "/spaces/ywolberg/1kgp_exomes_fastq/20130108.exome.targets.hg38.merged.bed" \
            --truth-bed "/spaces/ywolberg/1kgp_eur_control_fastq/truthset/1kgp-20-ceu-exome-cnv-truthset.hg38.bed" \
            --run-name "1KGP_EUR_20_Pangenome_Balanced"
    fi
    date -u +"%Y-%m-%dT%H:%M:%SZ" > "${EUR_OUT}/.path_b_pg_refreshed"
    echo " [OK] Completed 1KGP-EUR 20 Pangenome Path B refresh ($(date))"
fi

# =============================================================================
# COHORT 3: 1KGP-AFR 100-SAMPLE PANGENOME (Balanced, Truvari)
# =============================================================================
AFR_BASE="/spaces/ywolberg/1kgp_afr_pangenome_100"
AFR_OUT="${AFR_BASE}/stage2_local"
AFR_WORK="${AFR_BASE}/work_stage2"
AFR_PARAMS="${AFR_BASE}/params_stage2_local.json"

if [ -f "${AFR_OUT}/.path_b_pg_refreshed" ]; then
    echo "SKIPPING ALREADY-REFRESHED: 1KGP-AFR 100 Pangenome"
else
    echo "=========================================================================="
    echo " [3/3] REFRESHING: 1KGP-AFR 100 Pangenome (Balanced, Truvari)"
    echo " Start: $(date)"
    echo "=========================================================================="
    snapshot_pre_path_b "${AFR_BASE}" "${AFR_OUT}"
    export NXF_HOME="${AFR_OUT}/.nxf_home"
    unset EXOMEDEPTH_REFERENCE_SAMPLES CANOES_REFERENCE_SAMPLES CONSENSUS_BED || true
    cd "${AFR_OUT}"

    nextflow run "${WORKTREE_DIR}/main.nf" \
        -profile "wits,medium,balanced,denet" \
        -c "/spaces/ywolberg/1kgp_work/1kgp_exclude.config" \
        -c "/spaces/ywolberg/1kgp_work/1kgp_exomedepth_override.config" \
        -params-file "${AFR_PARAMS}" \
        --min_caller_support 2 \
        --exomedepth_batch_size 20 \
        --max_queue_size 25 \
        -w "${AFR_WORK}" \
        -resume astonishing_yalow

    if [ -f "${WORKTREE_DIR}/bin/render_quality_and_performance_reports.py" ]; then
        python3 "${WORKTREE_DIR}/bin/render_quality_and_performance_reports.py" \
            --results-dir "${AFR_OUT}" \
            --target-bed "/spaces/ywolberg/1kgp_exomes_fastq/20130108.exome.targets.hg38.merged.bed" \
            --truth-bed "/spaces/ywolberg/1kgp_exomes_fastq/truthset/1kgp-100-exome-cnv-truthset.hg38.bed" \
            --run-name "1KGP_AFR_100_Pangenome_Balanced"
    fi
    date -u +"%Y-%m-%dT%H:%M:%SZ" > "${AFR_OUT}/.path_b_pg_refreshed"
    echo " [OK] Completed 1KGP-AFR 100 Pangenome Path B refresh ($(date))"
fi

# =============================================================================
# POST-RUN PATH B PANGENOME BEFORE/AFTER VERIFICATION SUMMARY
# =============================================================================
echo "=========================================================================="
echo " POST-RUN PATH B PANGENOME CERTIFICATION SUMMARY"
echo "=========================================================================="
python3 - "${RUN_STAMP}" <<'PYEOF'
import glob, os, sys, pandas as pd

stamp = sys.argv[1]
cohorts = [
    ("DDD-UK 90 Pangenome", "/spaces/ywolberg/ddduk_pangenome_90"),
    ("1KGP-EUR 20 Pangenome", "/spaces/ywolberg/1kgp_eur_pangenome_20"),
    ("1KGP-AFR 100 Pangenome", "/spaces/ywolberg/1kgp_afr_pangenome_100"),
]

def cm(tp, fp, fn, tn):
    rec = tp / (tp + fn) if (tp + fn) else 0.0
    prec = tp / (tp + fp) if (tp + fp) else 0.0
    f2 = 5 * prec * rec / (4 * prec + rec) if (4 * prec + rec) else 0.0
    d = ((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)) ** 0.5
    mcc = (tp * tn - fp * fn) / d if d else 0.0
    return rec, prec, f2, mcc

for name, base in cohorts:
    print(f"\n=== {name} ===")
    for tag, root in [
        ("Pre-Path-B", os.path.join(base, f"archive_pre_path_b_reports_{stamp}")),
        ("Path-B    ", os.path.join(base, "stage2_local")),
    ]:
        cands = sorted(glob.glob(os.path.join(root, "evaluate-results", "analytical_validity_combos", "*.tsv")))
        if not cands:
            print(f"  [{tag}] combos TSV missing in {root}")
            continue
        df = pd.read_csv(cands[0], sep="\t")
        for st in ["2_quality_filtered", "4_merged_intrasample", "7_insilico_validated"]:
            sub = df[(df["Stage"] == st) & (df["CNV_Type"] == "Total CNVs") & (df["Size_Stratum"] == "Total CNVs")]
            for _, r in sub.iterrows():
                c = str(r["Callers"]); k = int(r["Min_K"])
                if (c == "CNVkit" and k == 1 and st == "2_quality_filtered") or \
                   (c == "CANOES,CLAMMS,XHMM,CNVkit,GATK-gCNV,ExomeDepth" and k in (1, 2)) or \
                   (c == "CANOES,CNVkit,GATK-gCNV,ExomeDepth" and k == 2):
                    tp, fp, fn, tn = int(r["TP_Probes"]), int(r["FP_Probes"]), int(r["FN_Probes"]), int(r["TN_Probes"])
                    rec, prec, f2, mcc = cm(tp, fp, fn, tn)
                    lbl = "All-6" if c.count(",") == 5 else ("Quad(4)" if c.count(",") == 3 else c)
                    print(f"  [{tag}] {st:20s} | {lbl:7s} k={k} | TP={tp:5d} FP={fp:7d} | Rec={rec:.4f} Prec={prec:.4f} F2={f2:.4f} MCC={mcc:.4f} | Vars={r['Detected_Truth_Variants']}/{r['Total_Truth_Variants']}")
PYEOF

echo "=========================================================================="
echo " ALL 3 PANGENOME COHORTS PATH B REFRESH COMPLETED SUCCESSFULLY!"
echo " Completed: $(date)"
echo "=========================================================================="
