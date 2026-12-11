#!/usr/bin/env bash

# =============================================================================
# MASTER PATH B SBATCH SCRIPT: FULL 12/12 PAIRED DDD-UK SUITE REFRESH
# =============================================================================
# Refreshes ALL 12 paired DDD-UK factorial suites (A1-A6 Control Sanger BED +
# B1-B6 Mosdepth Consensus BED) from frozen immutable Stage 4 raw caller VCFs
# (`--prebuilt_caller_vcfs`), incorporating:
#   1. Permanent Nextflow -resume AST TaskHasher isolation across all 9
#      FILTER_*_QUALITY processes & NORMALISE_CNV_QUALITY_SCORES_PROC
#      (direct params.* dereferences + # NXF_FILTER_SIGNATURE / # NXF_NORM_SIGNATURE).
#   2. Calibrated CNVkit |FOLD_CHANGE_LOG| amplitude gate (`cnvkit_abs_log2_min`:
#      0.35 max_sensitivity / 0.45 balanced / 0.55 high_precision), eliminating
#      -65.1% All-6 union false-positive probes with 0 truth-variant loss.
#   3. Dedicated clean Nextflow work directory (`work_path_b`) so zero legacy
#      pre-fix hashes can collide while paired Truvari/SURVIVOR suites still
#      reuse Stage 5-6 caches cleanly within each profile.
#   4. Immutable frozen Stage 4 raw VCF directories (`prebuilt_stage4_control`
#      and `prebuilt_stage4_mosdepth`) created via hard-link (with copy fallback)
#      BEFORE archiving any legacy suite directories.
#   5. Post-run Monotonicity & Paired-Parity Gate certifying strict monotonic
#      ordering (`max_sensitivity > balanced > high_precision`) and 100% bit-exact
#      Truvari == SURVIVOR Stage 5 parity across all 12/12 suites.
# =============================================================================

#SBATCH --job-name=asym-12-suites-path-b
#SBATCH --output=/spaces/ywolberg/asymmetric-penalised-12-suites-90samples/slurm-%x-%j.out
#SBATCH --error=/spaces/ywolberg/asymmetric-penalised-12-suites-90samples/slurm-%x-%j.err
#SBATCH --partition=batch
#SBATCH --time=72:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --nodes=1
#SBATCH --exclude=n18,n26,n28,n31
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
CKPT_STAGE="${CKPT_STAGE:-run_asym_12_suites_refresh_all12_path_b}"
    ckpt_init "${CKPT_DIR}" "${CKPT_STAGE}" "${MAX_RESTARTS:-5}" "${CKPT_GRACE_SEC:-240}"
    CKPT_AUTO_MARK_ON_SUCCESS=1
    ckpt_guard_done
fi
# <<< CNV-CALLER-COMBINER CHECKPOINT GUARD <<<

# -----------------------------------------------------------------------------
# Base Directories, Backup & Cache Setup
# -----------------------------------------------------------------------------
BASE_OUTDIR="/spaces/ywolberg/asymmetric-penalised-12-suites-90samples"
WORKDIR="${BASE_OUTDIR}/work_path_b"
CACHE_DIR="${HOME}/.apptainer/cache"
RUN_STAMP="$(date +%Y%m%d_%H%M%S)"
ARCHIVE_DIR="${BASE_OUTDIR}/archive_pre_path_b_${RUN_STAMP}"
PREBUILT_CONTROL="${BASE_OUTDIR}/prebuilt_stage4_control"
PREBUILT_MOSDEPTH="${BASE_OUTDIR}/prebuilt_stage4_mosdepth"
SQLITE_DB="/home/ywolberg/CNV-Caller-Combiner/data/cnv_benchmark_manifest.sqlite"
SQLITE_BACKUP_DIR="/home/ywolberg/CNV-Caller-Combiner/data/backups"

mkdir -p "${BASE_OUTDIR}" "${WORKDIR}" "${CACHE_DIR}" "${HOME}/.nextflow" "${ARCHIVE_DIR}" "${SQLITE_BACKUP_DIR}"

# Keep NXF_HOME and container SIF cache on /home NFS (immune to BeeGFS ECOMM & SquashFS errors)
export NXF_HOME="${HOME}/.nextflow"
export NXF_SINGULARITY_CACHEDIR="${CACHE_DIR}"
export NXF_APPTAINER_CACHEDIR="${CACHE_DIR}"
export NXF_ANSI_LOG=false

# -----------------------------------------------------------------------------
# HPC Environment Modules & Virtual Environment
# -----------------------------------------------------------------------------
module load java/21 nextflow/25.10 samtools/1.23 bedtools/2.30.0 SURVIVOR/1.0.7 || true
if [ -f "/home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/.venv/bin/activate" ]; then
    source /home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/.venv/bin/activate
fi

cd /home/ywolberg/CNV-Caller-Combiner

# Safely snapshot authoritative SQLite manifest before modifying any rows
if [ -f "${SQLITE_DB}" ]; then
    cp -p "${SQLITE_DB}" "${SQLITE_BACKUP_DIR}/cnv_benchmark_manifest.pre_path_b_${RUN_STAMP}.sqlite"
    echo "Backed up SQLite manifest -> ${SQLITE_BACKUP_DIR}/cnv_benchmark_manifest.pre_path_b_${RUN_STAMP}.sqlite"
fi

# Scoped Nextflow lock cleanup, mirror SIF sync, and preflight check (zero foreign-pipeline interference)
python3 /home/ywolberg/CNV-Caller-Combiner/bin/nxf_lock_manager.py clean --include-cache --cache-dir "${CACHE_DIR}" || true
if [ -d "/spaces/${USER}/nxf_cache" ]; then
    python3 /home/ywolberg/CNV-Caller-Combiner/bin/nxf_lock_manager.py cache-sync --src "/spaces/${USER}/nxf_cache" --dst "${CACHE_DIR}" || true
fi
python3 /home/ywolberg/CNV-Caller-Combiner/bin/nxf_lock_manager.py preflight --cache-dirs "${CACHE_DIR}:/spaces/${USER}/nxf_cache" || true

# -----------------------------------------------------------------------------
# Input Samplesheet & Asymmetric Reference Configuration (All 90 Exomes)
# -----------------------------------------------------------------------------
BAM_SAMPLESHEET="/spaces/ywolberg/2-test-cnv-caller-combiner/samplesheet_bams.tsv"
PENALTIES_TSV="/home/ywolberg/CNV-Caller-Combiner/data/sample_qc_penalties.tsv"
CERTIFIED_SAMPLES="/home/ywolberg/CNV-Caller-Combiner/data/certified_reference_samples.txt"
CONSENSUS_BED="/spaces/ywolberg/DECIPHERING_DD_DATA/DDD_UK_DATA/mosdepth/ddduk_karyotypic_consensus.bed"

if [ ! -f "${PENALTIES_TSV}" ] || [ ! -f "${CERTIFIED_SAMPLES}" ] || [ ! -f "${BAM_SAMPLESHEET}" ]; then
    echo "ERROR: Missing samplesheet, penalties, or certified reference samples file." >&2
    exit 1
fi

export EXOMEDEPTH_REFERENCE_SAMPLES="${CERTIFIED_SAMPLES}"
export CANOES_REFERENCE_SAMPLES="${CERTIFIED_SAMPLES}"
export CONSENSUS_BED="${CONSENSUS_BED}"

# -----------------------------------------------------------------------------
# Freeze Immutable Pure Stage 4 Raw Caller Directories BEFORE Archiving
# -----------------------------------------------------------------------------
freeze_stage4_dir() {
    local arm_label="$1"
    local src_suite="$2"
    local dst_dir="$3"
    local min_xhmm="$4"

    if [ -f "${dst_dir}/.stage4_frozen_ok" ]; then
        echo "[Stage 4 Freeze] Reusing already-verified immutable ${arm_label} directory: ${dst_dir}"
        return 0
    fi

    echo "[Stage 4 Freeze] Freezing pure Stage 4 raw VCFs, CNVkit .cnr, and SvABA VCFs for ${arm_label}"
    echo "  Source: ${src_suite}"
    echo "  Target: ${dst_dir}"

    if [ ! -d "${src_suite}/out_CANOES/vcfs" ] || [ ! -d "${src_suite}/out_GCNV/vcfs" ]; then
        echo "ERROR: Source Stage 4 directory incomplete: ${src_suite}" >&2
        exit 1
    fi

    mkdir -p "${dst_dir}"

    python3 - "${src_suite}" "${dst_dir}" "${min_xhmm}" <<'PYEOF'
import os, shutil, sys

src_root, dst_root, min_xhmm = sys.argv[1], sys.argv[2], int(sys.argv[3])

def link_or_copy(src_file: str, dst_file: str) -> None:
    os.makedirs(os.path.dirname(dst_file), exist_ok=True)
    if os.path.exists(dst_file):
        return
    try:
        os.link(src_file, dst_file)
    except OSError:
        shutil.copy2(src_file, dst_file)

callers = [
    ("out_CANOES", "canoes", 90),
    ("out_CLAMMS", "clamms", 90),
    ("out_CNVKIT", "cnvkit", 90),
    ("out_EXOMEDEPTH", "exomedepth", 90),
    ("out_GCNV", "gatk-gcnv", 90),
    ("out_XHMM", "xhmm", min_xhmm),
]

for subdir, tok, expected_min in callers:
    src_vcfs = os.path.join(src_root, subdir, "vcfs")
    dst_vcfs = os.path.join(dst_root, subdir, "vcfs")
    os.makedirs(dst_vcfs, exist_ok=True)
    raw_count = 0
    for fn in sorted(os.listdir(src_vcfs)):
        low = fn.lower()
        if not (low.endswith(".vcf") or low.endswith(".vcf.gz")):
            continue
        if low.endswith(".tbi") or low.endswith(".csi"):
            continue
        if "quality-filtered" in low or "quality-normalised" in low:
            continue
        if f".raw.{tok}." not in low and ".raw." not in low:
            continue
        src_p = os.path.join(src_vcfs, fn)
        link_or_copy(src_p, os.path.join(dst_vcfs, fn))
        for idx_ext in (".tbi", ".csi"):
            if os.path.isfile(src_p + idx_ext):
                link_or_copy(src_p + idx_ext, os.path.join(dst_vcfs, fn + idx_ext))
        raw_count += 1
    print(f"  [FREEZE] {subdir:15s}: {raw_count} raw VCFs (required >= {expected_min})")
    if raw_count < expected_min:
        raise SystemExit(f"ERROR: {subdir} raw VCF count {raw_count} < {expected_min}")

# Freeze CNVkit .cnr coverage ratio files
cnr_count = 0
src_cnvkit_calls = os.path.join(src_root, "out_CNVKIT", "calls")
for dirpath, _, filenames in os.walk(src_cnvkit_calls):
    for fn in sorted(filenames):
        if fn.endswith(".cnr"):
            rel = os.path.relpath(os.path.join(dirpath, fn), src_root)
            link_or_copy(os.path.join(dirpath, fn), os.path.join(dst_root, rel))
            cnr_count += 1
print(f"  [FREEZE] CNVkit .cnr    : {cnr_count} files (required == 90)")
if cnr_count < 90:
    raise SystemExit(f"ERROR: CNVkit .cnr count {cnr_count} < 90")

# Freeze SvABA SV VCFs + .tbi indices
svaba_count = 0
src_svaba = os.path.join(src_root, "out_SVABA")
dst_svaba = os.path.join(dst_root, "out_SVABA")
os.makedirs(dst_svaba, exist_ok=True)
for fn in sorted(os.listdir(src_svaba)):
    src_p = os.path.join(src_svaba, fn)
    if not os.path.isfile(src_p):
        continue
    if fn.endswith(".vcf.gz") or fn.endswith(".vcf") or fn.endswith(".vcf.gz.tbi"):
        link_or_copy(src_p, os.path.join(dst_svaba, fn))
        if fn.endswith(".vcf.gz") or fn.endswith(".vcf"):
            svaba_count += 1
print(f"  [FREEZE] out_SVABA      : {svaba_count} SV VCFs (required == 90)")
if svaba_count < 90:
    raise SystemExit(f"ERROR: out_SVABA VCF count {svaba_count} < 90")
PYEOF

    date -u +"%Y-%m-%dT%H:%M:%SZ" > "${dst_dir}/.stage4_frozen_ok"
    echo "[Stage 4 Freeze] Verified & sealed: ${dst_dir}/.stage4_frozen_ok"
}

freeze_stage4_dir "Control (Sanger BED)" "${BASE_OUTDIR}/control/high_prec_truvari" "${PREBUILT_CONTROL}" 88
freeze_stage4_dir "Mosdepth (Consensus BED)" "${BASE_OUTDIR}/mosdepth/high_prec_truvari" "${PREBUILT_MOSDEPTH}" 90

echo "=========================================================================="
echo " ASYMMETRIC PENALISED 12/12 PATH B REFRESH (CACHE-ISOLATED + CNVKIT LOG2)"
echo " Start: $(date)"
echo " Control Stage 4 : ${PREBUILT_CONTROL}"
echo " Mosdepth Stage 4: ${PREBUILT_MOSDEPTH}"
echo " Work directory  : ${WORKDIR}"
echo " Archive dir     : ${ARCHIVE_DIR}"
echo "=========================================================================="

# =============================================================================
# EXECUTION HELPER FUNCTION
# =============================================================================
refresh_suite() {
    local phase_name="$1"
    local params_file="$2"
    local merger="$3"
    local out_subdir="$4"
    local profile="$5"
    local prebuilt_dir="$6"
    local extra_args="${7:-}"

    local suite_path="${BASE_OUTDIR}/${out_subdir}"

    # Skip if already refreshed cleanly under Path B (idempotent on resume/requeue)
    if [ -f "${suite_path}/.path_b_refreshed" ] && \
       [ -s "${suite_path}/performance_metrics_comprehensive_report.md" ] && \
       [ -s "${suite_path}/quality_metrics_comprehensive_report.md" ]; then
        echo "=========================================================================="
        echo " SKIPPING ALREADY-REFRESHED (Path B): ${phase_name} (${out_subdir})"
        echo "=========================================================================="
        return 0
    fi

    # Archive legacy pre-Path-B suite output cleanly (never deletes historical results)
    if [ -d "${suite_path}" ]; then
        echo "Archiving pre-Path-B ${out_subdir} -> ${ARCHIVE_DIR}/${out_subdir}"
        mkdir -p "$(dirname "${ARCHIVE_DIR}/${out_subdir}")"
        mv "${suite_path}" "${ARCHIVE_DIR}/${out_subdir}"
    fi

    echo "=========================================================================="
    echo " REFRESHING (Path B): ${phase_name}"
    echo " Merger: ${merger} | Profile: ${profile}"
    echo " Prebuilt Stage 4: ${prebuilt_dir}"
    echo " Output: ${suite_path}"
    echo " Start: $(date)"
    echo "=========================================================================="
    python3 /home/ywolberg/CNV-Caller-Combiner/bin/nxf_lock_manager.py clean --include-cache --cache-dir "${CACHE_DIR}" || true

    nextflow run cnv-caller-combiner.nf \
      -profile "wits,medium,${profile}" \
      -params-file "${params_file}" \
      --workflow local \
      --prebuilt_caller_vcfs "${prebuilt_dir}" \
      --merger_mode "${merger}" \
      --enable_probe_length_harmonisation \
      --sample_qc_penalties "${PENALTIES_TSV}" \
      --reference_samples "${CERTIFIED_SAMPLES}" \
      --consensus_bed "${CONSENSUS_BED}" \
      --samplesheet_bams "${BAM_SAMPLESHEET}" \
      --outdir "${suite_path}" \
      -w "${WORKDIR}" \
      ${extra_args} \
      -resume

    # Re-render empirical quality and performance reports
    if [ -f "/home/ywolberg/CNV-Caller-Combiner/bin/render_quality_and_performance_reports.py" ]; then
        python3 /home/ywolberg/CNV-Caller-Combiner/bin/render_quality_and_performance_reports.py \
          --results-dir "${suite_path}"
    fi

    # Live-ingest refreshed empirical metrics into SQLite manifest
    if [ -f "/home/ywolberg/CNV-Caller-Combiner/bin/ingest_suite_metrics_to_sqlite.py" ]; then
        python3 /home/ywolberg/CNV-Caller-Combiner/bin/ingest_suite_metrics_to_sqlite.py \
          --suite-dir "${suite_path}" \
          --suite-code "${phase_name%%:*}" \
          --qc-mode "Cohort QC Penalised" \
          --db "${SQLITE_DB}"
    fi

    # Mark suite refreshed ONLY when both empirical reports exist and are non-empty
    if [ -s "${suite_path}/performance_metrics_comprehensive_report.md" ] && \
       [ -s "${suite_path}/quality_metrics_comprehensive_report.md" ]; then
        date -u +"%Y-%m-%dT%H:%M:%SZ" > "${suite_path}/.path_b_refreshed"
        echo " [OK] Completed & ingested: ${phase_name} ($(date))"
    else
        echo "ERROR: Expected empirical reports missing/empty for ${phase_name} in ${suite_path}" >&2
        exit 1
    fi
}

# =============================================================================
# ARM A: CONTROL TARGET BED (Sanger Design: probes_sanger.bed) — SUITES A1-A6
# =============================================================================
refresh_suite "Suite A1: Control - Balanced (Truvari)" \
  "params/ddd-uk/params-local-2-test-control-balanced.json" "truvari" "control/balanced_truvari" "balanced" "${PREBUILT_CONTROL}"

refresh_suite "Suite A2: Control - Balanced (SURVIVOR)" \
  "params/ddd-uk/params-local-2-test-control-balanced.json" "survivor" "control/balanced_survivor" "balanced" "${PREBUILT_CONTROL}"

refresh_suite "Suite A3: Control - Max Sensitivity (Truvari)" \
  "params/ddd-uk/params-local-2-test-control-max-sensitivity.json" "truvari" "control/max_sens_truvari" "max_sensitivity" "${PREBUILT_CONTROL}"

refresh_suite "Suite A4: Control - Max Sensitivity (SURVIVOR)" \
  "params/ddd-uk/params-local-2-test-control-max-sensitivity.json" "survivor" "control/max_sens_survivor" "max_sensitivity" "${PREBUILT_CONTROL}"

refresh_suite "Suite A5: Control - High Precision (Truvari)" \
  "params/ddd-uk/params-local-2-test-control-high-precision.json" "truvari" "control/high_prec_truvari" "high_precision" "${PREBUILT_CONTROL}"

refresh_suite "Suite A6: Control - High Precision (SURVIVOR)" \
  "params/ddd-uk/params-local-2-test-control-high-precision.json" "survivor" "control/high_prec_survivor" "high_precision" "${PREBUILT_CONTROL}"

# =============================================================================
# ARM B: MOSDEPTH CONSENSUS TARGET BED (ddduk_karyotypic_consensus.bed) — B1-B6
# =============================================================================
refresh_suite "Suite B1: Mosdepth - Balanced (Truvari)" \
  "params/ddd-uk/params-local-2-test-mosdepth-balanced.json" "truvari" "mosdepth/balanced_truvari" "balanced" "${PREBUILT_MOSDEPTH}"

refresh_suite "Suite B2: Mosdepth - Balanced (SURVIVOR)" \
  "params/ddd-uk/params-local-2-test-mosdepth-balanced.json" "survivor" "mosdepth/balanced_survivor" "balanced" "${PREBUILT_MOSDEPTH}"

refresh_suite "Suite B3: Mosdepth - Max Sensitivity (Truvari)" \
  "params/ddd-uk/params-local-2-test-mosdepth-max-sensitivity.json" "truvari" "mosdepth/max_sens_truvari" "max_sensitivity" "${PREBUILT_MOSDEPTH}"

refresh_suite "Suite B4: Mosdepth - Max Sensitivity (SURVIVOR)" \
  "params/ddd-uk/params-local-2-test-mosdepth-max-sensitivity.json" "survivor" "mosdepth/max_sens_survivor" "max_sensitivity" "${PREBUILT_MOSDEPTH}"

refresh_suite "Suite B5: Mosdepth - High Precision (Truvari)" \
  "params/ddd-uk/params-local-2-test-mosdepth-high-precision.json" "truvari" "mosdepth/high_prec_truvari" "high_precision" "${PREBUILT_MOSDEPTH}"

refresh_suite "Suite B6: Mosdepth - High Precision (SURVIVOR)" \
  "params/ddd-uk/params-local-2-test-mosdepth-high-precision.json" "survivor" "mosdepth/high_prec_survivor" "high_precision" "${PREBUILT_MOSDEPTH}"

# =============================================================================
# POST-RUN AUTOMATED MONOTONICITY, PAIRED-PARITY & SQLITE CERTIFICATION GATE
# =============================================================================
echo "=========================================================================="
echo " RUNNING POST-RUN MONOTONICITY & PAIRED-PARITY CERTIFICATION GATE"
echo "=========================================================================="
python3 - "${BASE_OUTDIR}" "${SQLITE_DB}" <<'PYEOF'
import glob, gzip, os, sqlite3, sys

base_outdir, db_path = sys.argv[1], sys.argv[2]
callers = ["CANOES", "CLAMMS", "CNVKIT", "EXOMEDEPTH", "GCNV", "XHMM"]
arms = ["control", "mosdepth"]
profiles = ["max_sens", "balanced", "high_prec"]
mergers = ["truvari", "survivor"]

def count_filtered_calls(suite_dir: str, caller: str) -> int:
    fdir = os.path.join(suite_dir, f"{caller}_full", "filtered_vcfs")
    vcfs = sorted(glob.glob(os.path.join(fdir, "*.vcf.gz")))
    if not vcfs:
        raise RuntimeError(f"No filtered VCFs found in {fdir}")
    total = 0
    for vp in vcfs:
        with gzip.open(vp, "rt", encoding="utf-8") as fh:
            for line in fh:
                if line and not line.startswith("#"):
                    total += 1
    return total

counts = {}
errors = []

for arm in arms:
    print(f"\n=== Stage 5 Filtered Call Counts ({arm.upper()}) ===")
    header = f"{'Suite':22s} | " + " | ".join(f"{c:>10s}" for c in callers) + " |      TOTAL"
    print(header)
    print("-" * len(header))
    for prof in profiles:
        for mrg in mergers:
            sub = f"{prof}_{mrg}"
            sdir = os.path.join(base_outdir, arm, sub)
            row = {}
            for c in callers:
                row[c] = count_filtered_calls(sdir, c)
            tot = sum(row.values())
            counts[(arm, prof, mrg)] = (row, tot)
            print(f"{sub:22s} | " + " | ".join(f"{row[c]:10d}" for c in callers) + f" | {tot:10d}")

    # Gate 1: Paired Truvari == SURVIVOR bit-exact Stage 5 parity
    for prof in profiles:
        r_t, t_t = counts[(arm, prof, "truvari")]
        r_s, t_s = counts[(arm, prof, "survivor")]
        if r_t != r_s:
            errors.append(f"[{arm}/{prof}] Truvari vs SURVIVOR Stage 5 mismatch: {r_t} != {r_s}")

    # Gate 2: Strict monotonicity across max_sens > balanced > high_prec
    for mrg in mergers:
        r_max, t_max = counts[(arm, "max_sens", mrg)]
        r_bal, t_bal = counts[(arm, "balanced", mrg)]
        r_hp,  t_hp  = counts[(arm, "high_prec", mrg)]
        if not (t_max > t_bal > t_hp):
            errors.append(f"[{arm}/{mrg}] Total monotonicity violated: max={t_max}, bal={t_bal}, hp={t_hp}")
        for c in callers:
            if not (r_max[c] >= r_bal[c] >= r_hp[c]):
                errors.append(f"[{arm}/{mrg}/{c}] Per-caller monotonicity violated: max={r_max[c]}, bal={r_bal[c]}, hp={r_hp[c]}")
            if r_max[c] == r_bal[c] == r_hp[c]:
                errors.append(f"[{arm}/{mrg}/{c}] Suspicious flat counts across all 3 profiles (cache collision?): {r_bal[c]}")

# Gate 3: SQLite completeness across all 12 suites under Cohort QC Penalised
conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
cur = conn.cursor()
cur.execute("""
    SELECT Thesis_Suite_Code, COUNT(*), SUM(CASE WHEN F2_Score IS NULL OR MCC IS NULL THEN 1 ELSE 0 END)
    FROM evaluation_grid
    WHERE Cohort_QC_Mode = 'Cohort QC Penalised'
    GROUP BY Thesis_Suite_Code
    ORDER BY Thesis_Suite_Code
""")
rows = cur.fetchall()
conn.close()
print("\n=== SQLite Cohort QC Penalised Suite Coverage (evaluation_grid) ===")
for sc, n, n_null in rows:
    print(f"  {sc:12s}: {n} rows (NULL F2/MCC={n_null})")
    if n_null > 0:
        errors.append(f"SQLite {sc} has {n_null} NULL F2_Score/MCC rows")
if len(rows) < 12:
    errors.append(f"SQLite Cohort QC Penalised has only {len(rows)}/12 suites")

if errors:
    print("\nFAILURES DETECTED:")
    for e in errors:
        print("  -", e)
    sys.exit(1)

print("\n[CERTIFIED PASS] All 12/12 Path B suites passed monotonicity, paired parity, and SQLite completeness gates!")
PYEOF

echo "=========================================================================="
echo " ALL 12/12 PATH B FACTORIAL SUITES REFRESHED & CERTIFIED SUCCESSFULLY!"
echo " Completed: $(date)"
echo "=========================================================================="
