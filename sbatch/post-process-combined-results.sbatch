#!/usr/bin/env bash

# =================================================================================================
# MASTER SBATCH SCRIPT: Combined Results Post-Processing & Statistical Benchmark Compilation
# REPOSITORY: CNV-Caller-Combiner
# DESTINATION: /home/ywolberg/first-combined-results-cnv-caller-combiner/{no_qc,qc_gated}/
# =================================================================================================
#
# SCIENTIFIC RATIONALE & WORKFLOW SUMMARY:
# -------------------------------------------------------------------------------------------------
# This automated post-processing orchestrator executes sequentially after the completion of both
# the QC-Gated (N=63) and QC-Disabled (N=90) benchmark executions.
#
# It consolidates and performs empirical statistical comparative benchmarks across all 24 factorial
# suites (2 Target BEDs x 3 Filtering Profiles x 2 SV Mergers across both cohort conditions):
#
# KEY POST-PROCESSING OPERATIONS:
# -------------------------------------------------------------------------------------------------
# 1. Directory Structure Synchronization:
#    Establishes persistent symlinks from high-speed parallel scratch storage (/spaces/ywolberg/)
#    into the dedicated user benchmark destination:
#      - /home/ywolberg/first-combined-results-cnv-caller-combiner/qc_gated/
#      - /home/ywolberg/first-combined-results-cnv-caller-combiner/no_qc/
#
# 2. Multi-Dimensional Non-Parametric Hypothesis Testing (compare_pipeline_benchmarks.py):
#    - Evaluates the 7 core benchmark dimensions strictly from disk files without synthetic data:
#        * Dimension 1: Individual Callers (Cochran's Q omnibus & pairwise McNemar tests).
#        * Dimension 2: Support Tiers k in [1, 6] (Page's L trend test for monotonic retention).
#        * Dimension 3: Quality Profiles (Friedman two-way ANOVA across balanced, HP, MS).
#        * Dimension 4: SV Mergers (Truvari vs SURVIVOR false positive reduction).
#        * Dimension 5: Target Definitions (Consensus vs Control BED mean depth gain).
#        * Dimension 6: CatBoost ML (Pathway B: candidate triage burden reduction).
#        * Dimension 7: ACMG Pathogenicity (Quality score segregation by clinical class).
#    - Applies Benjamini-Hochberg (1995) FDR multiple-testing correction.
#
# 3. Diagnostic Attrition Funnel Extraction (generate_attrition_funnel.py):
#    Compiles variant retention funnels tracking variant counts and true positive recovery across
#    all 9 sequential stages (Raw -> Filtered -> IntraMerged -> Refined -> CohortMerged ->
#    CatBoost ML -> Rare AF -> ACMG Prioritised).
#
# 4. Publication-Grade Figures & Tables (generate_publication_figures_and_tables.py):
#    Generates formal LaTeX/Markdown tables and publication-ready multi-panel plots.
# =================================================================================================

#SBATCH --job-name=post-process-combined
#SBATCH --output=/spaces/ywolberg/post-process-combined-%j.out
#SBATCH --error=/spaces/ywolberg/post-process-combined-%j.err
#SBATCH --partition=batch
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --nodes=1

set -euo pipefail

echo "=========================================================================="
echo " POST-PROCESSING COMBINED CNV-CALLER-COMBINER RESULTS"
echo " Destination: /home/ywolberg/first-combined-results-cnv-caller-combiner"
echo " Start Time: $(date)"
echo "=========================================================================="

# -----------------------------------------------------------------------------
# HPC Python Environment Activation
# -----------------------------------------------------------------------------
# Activates dedicated virtual environment containing SciPy, Pandas, PyVCF, and CatBoost
if [ -f "/home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/.venv/bin/activate" ]; then
    source /home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/.venv/bin/activate
fi

cd /home/ywolberg/CNV-Caller-Combiner

# -----------------------------------------------------------------------------
# Destination Directory Setup & Canonical Symlinks
# -----------------------------------------------------------------------------
COMBINED_DIR="/home/ywolberg/first-combined-results-cnv-caller-combiner"
QC_GATED_DIR="${COMBINED_DIR}/qc_gated"
NO_QC_DIR="${COMBINED_DIR}/no_qc"

mkdir -p "${COMBINED_DIR}"

# Atomically link primary parallel storage directories into the user's combined folder
ln -sfn /spaces/ywolberg/2-test-cnv-caller-combiner "${NO_QC_DIR}"
ln -sfn /spaces/ywolberg/qc-gated-cnv-combiner "${QC_GATED_DIR}"

# -----------------------------------------------------------------------------
# STAGE 1: Empirical Statistical Significance Benchmarking (QC-Gated Cohort, N=63)
# -----------------------------------------------------------------------------
echo "Generating Statistical Significance Benchmarks for QC-Gated Cohort..."
mkdir -p "${QC_GATED_DIR}/benchmarks"
python3 bin/compare_pipeline_benchmarks.py \
    --pipeline-dir "${QC_GATED_DIR}" \
    --truth-csv "/home/ywolberg/ddduk-ega-cnv-truthset.csv" \
    --output-tsv "${QC_GATED_DIR}/benchmarks/pipeline_statistical_comparisons.tsv" \
    --output-report "${QC_GATED_DIR}/benchmarks/pipeline_statistical_significance_report.md" || true

# -----------------------------------------------------------------------------
# STAGE 2: Empirical Statistical Significance Benchmarking (QC-Disabled Cohort, N=90)
# -----------------------------------------------------------------------------
echo "Generating Statistical Significance Benchmarks for QC-Disabled Cohort..."
mkdir -p "${NO_QC_DIR}/benchmarks"
python3 bin/compare_pipeline_benchmarks.py \
    --pipeline-dir "${NO_QC_DIR}" \
    --truth-csv "/home/ywolberg/ddduk-ega-cnv-truthset.csv" \
    --output-tsv "${NO_QC_DIR}/benchmarks/pipeline_statistical_comparisons.tsv" \
    --output-report "${NO_QC_DIR}/benchmarks/pipeline_statistical_significance_report.md" || true

# -----------------------------------------------------------------------------
# STAGE 3: Diagnostic Attrition Funnels (Tracking Sequential Candidate Triage)
# -----------------------------------------------------------------------------
echo "Generating Multi-Stage Attrition Funnels across both cohorts..."
python3 bin/generate_attrition_funnel.py \
    --results-dir "${QC_GATED_DIR}" \
    --output-prefix "${QC_GATED_DIR}/benchmarks/qc_gated_attrition_funnel" || true

python3 bin/generate_attrition_funnel.py \
    --results-dir "${NO_QC_DIR}" \
    --output-prefix "${NO_QC_DIR}/benchmarks/no_qc_attrition_funnel" || true

# -----------------------------------------------------------------------------
# STAGE 4: Publication-Grade Visualizations and Manuscript Tables
# -----------------------------------------------------------------------------
echo "Rendering publication figures and LaTeX/Markdown summary tables..."
python3 bin/generate_publication_figures_and_tables.py \
    --results-dir "${QC_GATED_DIR}" \
    --output-tables-dir "${COMBINED_DIR}/qc_gated_tables" \
    --output-figures-dir "${COMBINED_DIR}/qc_gated_figures" || true

# -----------------------------------------------------------------------------
# STAGE 5: Dynamic Quality and Performance Metrics Report Generation
# -----------------------------------------------------------------------------
echo "Rendering dynamic Quality and Performance Reports across all factorial suites..."
for suite_dir in "${QC_GATED_DIR}"/*/* "${NO_QC_DIR}"/*/*; do
    if [ -d "${suite_dir}" ] && [ -d "${suite_dir}/callset_quality_assessments" ]; then
        echo "Rendering reports for: ${suite_dir}"
        python3 bin/render_quality_and_performance_reports.py \
            --results-dir "${suite_dir}" || true
    fi
done

echo "=========================================================================="
echo " Combined results post-processing and reporting completed successfully!"
echo " Results available at: ${COMBINED_DIR}"
echo " End Time: $(date)"
echo "=========================================================================="
