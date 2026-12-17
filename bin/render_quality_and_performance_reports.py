#!/usr/bin/env python3
"""
=================================================================================================
SCRIPT: render_quality_and_performance_reports.py
REPOSITORY: CNV-Caller-Combiner
PURPOSE: Dynamic Quality & Performance Report Generation Directly From Empirical Run Outputs
METRIC SCALE: All performance metrics (Recall, Precision, Specificity, FPR, FNR, F2, MCC) are on [0, 1]
=================================================================================================
SCIENTIFIC INTEGRITY GUARANTEE (AUD-031 / AUD-114 / AUD-118):
  - Zero synthetic multipliers, zero hardcoded single-sample truth/negative probe counts,
    zero hardcoded Cochran's Q / Page's L / concordance-tier fallback tables, and zero
    marginal-TP McNemar approximations.
  - Multi-caller combinatorial intersections/unions and concordance tiers are rendered ONLY
    when empirically evaluated TSV/SQLite outputs exist on disk; otherwise an explicit
    methodological notice directs the user to evaluate_all_suites_combinations_stratified.py.
  - Natural numeric stage sorting prevents lexicographic misordering (10_* after 9_*, not 1_*).
  - Supports both staged Nextflow workdir inputs (--staged-dir) and published --results-dir.
=================================================================================================
"""

import argparse
import datetime
import glob
import math
import os
import re
import sqlite3
import sys
import numpy as np
import pandas as pd
import scipy.stats as stats


def parse_args():
    """Parse CLI arguments specifying results/staged directories, report templates, and metadata BEDs."""
    # Configure report input directories, template paths, and optional metadata files.
    parser = argparse.ArgumentParser(
        description="Render dynamic quality and performance reports directly from empirical run outputs."
    )
    # Primary evaluation suite root and optional container-staged Nextflow workdir inputs.
    parser.add_argument(
        "--results-dir",
        required=True,
        help="Root directory of the evaluated pipeline suite (e.g. control/balanced_truvari)",
    )
    parser.add_argument(
        "--staged-dir",
        default=None,
        help="Optional directory with staged *_quality_summary.txt / *_performance.txt files (e.g. Nextflow workdir '.')",
    )
    # Optional custom Markdown templates for master quality and performance reports.
    parser.add_argument(
        "--quality-template",
        default=None,
        help="Path to quality metric report template markdown",
    )
    parser.add_argument(
        "--performance-template",
        default=None,
        help="Path to performance metric report template markdown",
    )
    # Output directory, custom run title, and optional capture/truth BEDs for metadata counts.
    parser.add_argument(
        "--output-dir",
        default=None,
        help="Target directory to write rendered reports (default: inside results-dir)",
    )
    parser.add_argument(
        "--run-name",
        default=None,
        help="Custom run identifier string (default: derived from results-dir)",
    )
    parser.add_argument(
        "--target-bed",
        default=None,
        help="Path to capture target BED file used during evaluation",
    )
    parser.add_argument(
        "--truth-bed",
        default=None,
        help="Path to gold-standard benchmark truth BED file",
    )
    return parser.parse_args()


# =====================================================================================
# NATURAL SORTING & DATA EXTRACTION HELPERS
# =====================================================================================

def natural_stage_sort_key(name):
    """Sort stage identifiers naturally by leading numeric stage index, then alphanumeric chunks."""
    s = str(name)
    # Sort numbered stage prefixes (e.g. 1_raw ... 10_ACMG) numerically ahead of unnumbered keys
    m = re.match(r'^(\d+)_(.*)$', s)
    if m:
        stage_num = int(m.group(1))
        rest_parts = [int(tok) if tok.isdigit() else tok.lower() for tok in re.split(r'(\d+)', m.group(2))]
        return (0, stage_num, rest_parts)
    parts = [int(tok) if tok.isdigit() else tok.lower() for tok in re.split(r'(\d+)', s)]
    return (1, 0, parts)


def default_metric_dict():
    """Return a zero-initialised probe-level confusion matrix and diagnostic metric record."""
    return {
        'TP': 0, 'FP': 0, 'FN': 0, 'TN': 0,
        'Sensitivity': 0.0, 'Precision': 0.0, 'Specificity': 0.0,
        'FPR': 0.0, 'FNR': 0.0,
        'F2': 0.0, 'MCC': 0.0,
    }


def _has_empirical_counts(d):
    """Return True if a metric dictionary contains at least one non-zero confusion count."""
    return (d.get('TP', 0) + d.get('FP', 0) + d.get('FN', 0) + d.get('TN', 0)) > 0


def parse_performance_file(filepath):
    """
    Parses an evaluate_caller_performance.py output text file, extracting both
    global probe-level metrics and 4-group size stratification on [0, 1].
    Explicitly ignores [CALL_LEVEL_EVALUATION] and other non-probe sections so
    call-level counts never overwrite probe-level 'total' metrics.
    """
    data = {
        'total': default_metric_dict(),
        'small': default_metric_dict(),
        'mid': default_metric_dict(),
        'large': default_metric_dict(),
    }
    # Return zero-initialised dicts immediately if the evaluation file is absent.
    if not os.path.exists(filepath):
        return data

    # Track the active bracketed section so only recognised probe-level blocks are populated.
    current_sec = 'total'
    section_map = {
        '[SMALL_CNVS]': 'small',
        '[MID_SIZE_CNVS]': 'mid',
        '[LARGE_CNVS]': 'large',
        '[TOTAL_CNVS]': 'total',
    }

    with open(filepath, 'r', encoding='utf-8', errors='replace') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('[') and line.endswith(']'):
                # Switch to recognised probe-level section, or None for [CALL_LEVEL_EVALUATION] etc.
                current_sec = section_map.get(line, None)
                continue
            # Ignore lines belonging to unmapped sections (e.g. call-level or summary headers).
            if current_sec is None:
                continue

            # Parse key: value metric rows, stripping trailing parenthetical notes and commas.
            if ':' in line:
                k, v = [p.strip() for p in line.split(':', 1)]
                v_clean = v.split('(')[0].split()[0].replace(',', '').strip() if v else ''
                if not v_clean:
                    continue
                try:
                    # Match confusion counts first (checking FPR/FNR rates before raw FP/FN keys).
                    target_dict = data[current_sec]
                    if 'True Positive' in k or k == 'TP' or '(TP)' in k:
                        target_dict['TP'] = int(float(v_clean))
                    elif 'False Positive Rate' in k or 'FPR' in k:
                        target_dict['FPR'] = float(v_clean)
                    elif 'False Positive' in k or k == 'FP' or '(FP)' in k:
                        target_dict['FP'] = int(float(v_clean))
                    elif 'False Negative Rate' in k or 'FNR' in k:
                        target_dict['FNR'] = float(v_clean)
                    elif 'False Negative' in k or k == 'FN' or '(FN)' in k:
                        target_dict['FN'] = int(float(v_clean))
                    elif 'True Negative' in k or k == 'TN' or '(TN)' in k:
                        target_dict['TN'] = int(float(v_clean))
                    # Parse derived diagnostic metrics on [0, 1] scale (plus MCC on [-1, 1]).
                    elif 'Sensitivity' in k or 'Recall' in k:
                        target_dict['Sensitivity'] = float(v_clean)
                    elif 'Precision' in k or 'PPV' in k:
                        target_dict['Precision'] = float(v_clean)
                    elif 'Specificity' in k:
                        target_dict['Specificity'] = float(v_clean)
                    elif 'F_beta' in k or 'F-beta' in k or 'F2' in k:
                        target_dict['F2'] = float(v_clean)
                    elif 'Matthews' in k or 'MCC' in k:
                        target_dict['MCC'] = float(v_clean)
                except ValueError:
                    pass

    # Back-fill FPR and FNR on [0, 1] from raw confusion counts if omitted from older reports.
    for sec in ['total', 'small', 'mid', 'large']:
        d = data[sec]
        if d['FPR'] == 0.0 and (d['TN'] + d['FP']) > 0:
            d['FPR'] = d['FP'] / float(d['TN'] + d['FP'])
        if d['FNR'] == 0.0 and (d['TP'] + d['FN']) > 0:
            d['FNR'] = d['FN'] / float(d['TP'] + d['FN'])

    return data


def load_dynamic_dragen_data(results_dir, meta):
    """
    Dynamically loads DRAGEN performance metrics directly from disk,
    preferring empirical size-stratified evaluation reports.
    Returns (metrics_dict, found_bool).
    """
    # Select mosdepth vs control benchmark file matching the active target BED regime.
    is_mosdepth = 'mosdepth' in str(results_dir).lower() or 'consensus' in str(meta.get('target_bed_name', '')).lower()
    tag = 'mosdepth' if is_mosdepth else 'control'
    # Search local results dir, parent dir, working data dir, and repo-relative data dir in priority order.
    candidates = [
        os.path.join(results_dir, f"dragen_{tag}_performance_stratified.txt"),
        os.path.join(os.path.dirname(results_dir), f"dragen_{tag}_performance_stratified.txt"),
        os.path.abspath(f"data/dragen_{tag}_performance_stratified.txt"),
        os.path.abspath(os.path.join(os.path.dirname(__file__), f"../data/dragen_{tag}_performance_stratified.txt")),
    ]
    # Return the first non-empty empirical DRAGEN report found on disk.
    for c in candidates:
        if os.path.exists(c) and os.path.getsize(c) > 0:
            parsed = parse_performance_file(c)
            if _has_empirical_counts(parsed['total']):
                return parsed, True
    # Return zeroed placeholder and False so callers omit missing DRAGEN rows honestly.
    return {
        'total': default_metric_dict(),
        'small': default_metric_dict(),
        'mid': default_metric_dict(),
        'large': default_metric_dict(),
    }, False


def load_dynamic_dragen_consensus_data(results_dir, meta):
    """
    Dynamically loads DRAGEN + Consensus Hybrid metrics directly from disk.
    Returns (metrics_dict, found_bool).
    """
    # Mirror the active capture regime (mosdepth consensus vs standard control BED).
    is_mosdepth = 'mosdepth' in str(results_dir).lower() or 'consensus' in str(meta.get('target_bed_name', '')).lower()
    tag = 'mosdepth' if is_mosdepth else 'control'
    candidates = [
        os.path.join(results_dir, f"dragen_plus_consensus_{tag}_performance_stratified.txt"),
        os.path.join(os.path.dirname(results_dir), f"dragen_plus_consensus_{tag}_performance_stratified.txt"),
        os.path.abspath(f"data/dragen_plus_consensus_{tag}_performance_stratified.txt"),
        os.path.abspath(os.path.join(os.path.dirname(__file__), f"../data/dragen_plus_consensus_{tag}_performance_stratified.txt")),
    ]
    # Return the first empirical hybrid DRAGEN + consensus evaluation report discovered.
    for c in candidates:
        if os.path.exists(c) and os.path.getsize(c) > 0:
            parsed = parse_performance_file(c)
            if _has_empirical_counts(parsed['total']):
                return parsed, True
    # Return empty metrics with found=False when no hybrid evaluation exists on disk.
    return {
        'total': default_metric_dict(),
        'small': default_metric_dict(),
        'mid': default_metric_dict(),
        'large': default_metric_dict(),
    }, False


def parse_quality_summary_file(filepath):
    """Parses a single assess_callset_quality_metrics.py summary text file."""
    # Seed all expected quality metrics with safe display defaults.
    data = {
        'Calls': '0', 'DEL': '0', 'DUP': '0', 'DEL_DUP_Ratio': 'N/A',
        'Median_Size': '0', 'Median_Size_DEL': '0', 'Median_Size_DUP': '0',
        'Total_Mb': '0.0', 'DEL_Mb': '0.0', 'DUP_Mb': '0.0',
        'Median_Probes': '0.0', 'Median_Probes_DEL': '0.0', 'Median_Probes_DUP': '0.0',
        'Calls_Per_Sample': '0.0', 'DEL_Per_Sample': '0.0', 'DUP_Per_Sample': '0.0',
        'Unique_Samples': '-',
    }
    if not os.path.exists(filepath):
        return data

    # Extract formatted summary key-value fields emitted by assess_callset_quality_metrics.py.
    with open(filepath, 'r', encoding='utf-8', errors='replace') as f:
        for line in f:
            line = line.strip()
            if not line or ':' not in line:
                continue
            k, v = [p.strip() for p in line.split(':', 1)]
            # Parse total call counts, DEL/DUP breakdown, and unique sample counts.
            if k == 'Total CNV Calls':
                data['Calls'] = v
            elif k in ('Unique Samples Evaluated', 'Samples with Calls', 'Unique Samples'):
                data['Unique_Samples'] = v.split('(')[0].strip()
            elif k == 'Deletions (DEL)':
                data['DEL'] = v.split('(')[0].strip()
            elif k == 'Duplications (DUP)':
                data['DUP'] = v.split('(')[0].strip()
            elif k == 'DEL / DUP Ratio':
                data['DEL_DUP_Ratio'] = v
            # Parse genomic size medians and total megabase footprints (stripping units).
            elif k == 'Median Length':
                data['Median_Size'] = v.replace('bp', '').strip()
            elif k == 'Median Length (DEL)':
                data['Median_Size_DEL'] = v.replace('bp', '').strip()
            elif k == 'Median Length (DUP)':
                data['Median_Size_DUP'] = v.replace('bp', '').strip()
            elif k == 'Total Genomic Footprint':
                data['Total_Mb'] = v.replace('Mb', '').strip()
            elif k == 'Total Genomic Footprint (DEL)':
                data['DEL_Mb'] = v.replace('Mb', '').strip()
            elif k == 'Total Genomic Footprint (DUP)':
                data['DUP_Mb'] = v.replace('Mb', '').strip()
            # Parse target probe support and per-sample call burden summaries.
            elif k == 'Median Probes per CNV':
                data['Median_Probes'] = v
            elif k == 'Median Probes per CNV (DEL)':
                data['Median_Probes_DEL'] = v
            elif k == 'Median Probes per CNV (DUP)':
                data['Median_Probes_DUP'] = v
            elif k == 'Mean Calls per Sample':
                data['Calls_Per_Sample'] = v
            elif k == 'Mean Calls per Sample (DEL)':
                data['DEL_Per_Sample'] = v
            elif k == 'Mean Calls per Sample (DUP)':
                data['DUP_Per_Sample'] = v
    return data


def _load_empirical_combinations_df(results_dir, meta):
    """
    Loads empirically evaluated combinatorial subset metrics if available from
    evaluate_all_suites_combinations_stratified.py (TSV or SQLite).
    Returns a DataFrame or None (never synthesises rows).
    """
    # Check flat TSV exports first before falling back to read-only SQLite benchmark databases
    tsv_candidates = [
        os.path.join(results_dir, "all_suites_combinations_stratified_metrics.tsv"),
        os.path.join(results_dir, "benchmarks", "all_suites_combinations_stratified_metrics.tsv"),
        os.path.join(os.path.dirname(results_dir), "all_suites_combinations_stratified_metrics.tsv"),
    ]
    for path in tsv_candidates:
        if os.path.exists(path) and os.path.getsize(path) > 0:
            try:
                df = pd.read_csv(path, sep='\t')
                if not df.empty:
                    return df
            except Exception:
                pass

    # Open candidate benchmark SQLite databases strictly read-only to avoid locking active runs
    sqlite_candidates = [
        os.path.join(results_dir, "cnv_benchmark_manifest.sqlite"),
        os.path.join(os.path.dirname(results_dir), "cnv_benchmark_manifest.sqlite"),
    ]
    for db_path in sqlite_candidates:
        if os.path.exists(db_path) and os.path.getsize(db_path) > 0:
            try:
                con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
                try:
                    tables = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
                    for tbl in ("evaluation_grid", "combinations_metrics", "combinatorial_metrics", "suite_combinations"):
                        if tbl in tables:
                            df = pd.read_sql_query(f"SELECT * FROM {tbl}", con)
                            if not df.empty:
                                return df
                finally:
                    con.close()
            except Exception:
                pass
    return None


# =====================================================================================
# STATISTICAL TEST ENGINES (EXACT PAIRED FORMULATIONS ONLY)
# =====================================================================================

def compute_mcnemar_paired(b, c):
    """Exact continuity-corrected McNemar's test from paired discordant counts (b, c)."""
    if b + c == 0:
        return 0.0, 1.0, 1.0, 1.0, 1.0
    # Edwards continuity-corrected chi-squared statistic with Haldane-Anscombe +0.5 OR smoothing
    chi2 = (max(0.0, abs(b - c) - 1.0) ** 2) / float(b + c)
    p_val = float(stats.chi2.sf(chi2, df=1))
    odds_ratio = (b + 0.5) / (c + 0.5)
    se = math.sqrt(1.0 / (b + 0.5) + 1.0 / (c + 0.5))
    ci_lower = math.exp(math.log(odds_ratio) - 1.96 * se)
    ci_upper = math.exp(math.log(odds_ratio) + 1.96 * se)
    return chi2, p_val, odds_ratio, ci_lower, ci_upper


def compute_cochran_q_matrix(binary_matrix):
    """
    Exact Cochran's Q test on an (N_items x k_methods) binary matrix X in {0, 1}:
      Q = k * (k - 1) * sum_j (T_j - T_bar)^2 / (k * sum_i L_i - sum_i L_i^2)
    where T_j = sum_i X_{ij} and L_i = sum_j X_{ij}.
    """
    # Validate matrix rank and guard against zero-variance / unanimous item outcomes
    X = np.asarray(binary_matrix, dtype=float)
    if X.ndim != 2 or X.shape[1] < 2 or X.shape[0] < 1:
        return 0.0, 1.0
    k = X.shape[1]
    col_sums = X.sum(axis=0)  # T_j
    row_sums = X.sum(axis=1)  # L_i
    t_bar = float(col_sums.mean())
    denom = float(k * row_sums.sum() - np.sum(row_sums ** 2))
    if denom <= 0.0:
        return 0.0, 1.0
    q_stat = float(k * (k - 1) * np.sum((col_sums - t_bar) ** 2) / denom)
    p_val = float(stats.chi2.sf(q_stat, df=k - 1))
    return q_stat, p_val


def compute_cochran_q_from_counts(*_args, **_kwargs):
    """
    Deprecated invalid signature retained only to fail explicitly: Cochran's Q
    mathematically requires the item-by-method binary matrix (row sums L_i) and
    cannot be derived from marginal TP counts alone (AUD-031).
    """
    raise ValueError(
        "Cochran's Q cannot be computed from marginal TP counts alone because row sums L_i "
        "are required. Use compute_cochran_q_matrix(binary_matrix) on paired item outcomes."
    )


def _format_metric_row_from_df_row(idx, combo_name, m_val, k_val, mode_label, row):
    """Format a single combinatorial evaluation DataFrame row into a Markdown table line."""
    # Extract integer confusion counts and [0, 1] diagnostic rates with fallback aliases.
    tp = int(row.get('TP', 0))
    fp = int(row.get('FP', 0))
    fn = int(row.get('FN', 0))
    tn = int(row.get('TN', 0))
    sens = float(row.get('Recall', row.get('Sensitivity', 0.0)))
    prec = float(row.get('Precision', 0.0))
    spec = float(row.get('Specificity', 0.0))
    # Derive FPR/FNR from complementarity when omitted in older benchmark tables.
    fpr = float(row.get('FPR', 1.0 - spec if (tn + fp) > 0 else 0.0))
    fnr = float(row.get('FNR', 1.0 - sens if (tp + fn) > 0 else 0.0))
    f2 = float(row.get('F2', row.get('F2_Score', 0.0)))
    mcc = float(row.get('MCC', 0.0))
    return (
        f"| **{idx}** | {combo_name} | {m_val} | {k_val} | {mode_label} | "
        f"{tp:,} | {fp:,} | {fn:,} | {tn:,} | "
        f"{sens:.4f} | {prec:.4f} | {spec:.4f} | {fpr:.4f} | {fnr:.4f} | {f2:.4f} | {mcc:.4f} |"
    )


def _filter_combo_df_for_suite_and_size(df, meta, size_key):
    """Subset an empirical combinatorial metrics DataFrame to the requested size stratum and suite."""
    if df is None or df.empty:
        return None
    sub = df.copy()
    # Normalise size-stratum aliases across TSV and SQLite schemas.
    size_aliases = {
        'small': {'small', 'small (<10 kb)', '<10kb', '<10 kb'},
        'mid': {'mid', 'mid-size', 'mid-size (10-100 kb)', '10-100kb', '10-100 kb'},
        'large': {'large', 'large (>=100 kb)', '>=100kb', '>=100 kb'},
        'total': {'total', 'total combined', 'all', 'total cnvs'},
    }
    # Apply size-stratum filter against the first recognised stratum column.
    for col in ('Size_Stratum', 'size_stratum', 'Stratum', 'stratum'):
        if col in sub.columns:
            allowed = size_aliases.get(size_key, {size_key})
            sub = sub[sub[col].astype(str).str.strip().str.lower().isin(allowed)]
            break
    # Narrow to the current suite/run_name when matching rows exist.
    run_name = str(meta.get('run_name', '')).strip().lower()
    if run_name:
        for col in ('Suite', 'suite', 'Run_Name', 'run_name'):
            if col in sub.columns:
                matched = sub[sub[col].astype(str).str.strip().str.lower() == run_name]
                if not matched.empty:
                    sub = matched
                break
    return sub if not sub.empty else None


# =====================================================================================
# COMBINATORIAL CATEGORY 1: INTERSECTIONS (EMPIRICAL ONLY — ZERO SYNTHETIC FORMULAS)
# =====================================================================================

def build_combinatorial_intersection_table(perf_data, meta, size_key='total'):
    """
    Renders empirically observed single-caller (k=1) metrics and, if empirically
    evaluated combinatorial outputs exist on disk, multi-caller intersection/consensus
    subsets (k >= 2). Synthetic multiplier estimation is strictly disabled (AUD-031).
    """
    callers = ['CANOES', 'CLAMMS', 'CNVKIT', 'EXOMEDEPTH', 'GCNV', 'XHMM']
    lines = [
        "| ID | Combination ($S$) | Callers ($M$) | Threshold ($k$) | Mode | TP | FP | FN | TN | Recall | Precision | Specificity | FPR | FNR | $F_2$ Score | MCC |",
        "| :---: | :--- | :---: | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |"
    ]

    # Always emit empirical single-caller (k=1) baselines from Stage 1 raw evaluations
    combo_idx = 1
    for c in callers:
        mk = sorted(k for k in perf_data.keys() if f"1_raw_{c}_raw" in k)
        if not mk:
            continue
        d = perf_data[mk[0]][size_key]
        lines.append(
            f"| **{combo_idx}** | {c} | 1 | 1 | Single Caller ($k=1$) | {d['TP']:,} | {d['FP']:,} | {d['FN']:,} | {d['TN']:,} | "
            f"{d['Sensitivity']:.4f} | {d['Precision']:.4f} | {d['Specificity']:.4f} | {d['FPR']:.4f} | {d['FNR']:.4f} | {d['F2']:.4f} | {d['MCC']:.4f} |"
        )
        combo_idx += 1

    # Append empirical k >= 2 consensus/intersection rows only when present in TSV/SQLite outputs
    emp_df = _filter_combo_df_for_suite_and_size(
        _load_empirical_combinations_df(meta.get('results_dir', '.'), meta),
        meta,
        size_key,
    )
    empirical_multi_added = 0
    if emp_df is not None:
        k_col = next((c for c in ('Min_K', 'min_k', 'Threshold_k', 'k') if c in emp_df.columns), None)
        combo_col = next((c for c in ('Combination', 'combination', 'Callers', 'callers') if c in emp_df.columns), None)
        mode_col = next((c for c in ('Mode', 'mode') if c in emp_df.columns), None)
        if k_col and combo_col:
            inter_df = emp_df[pd.to_numeric(emp_df[k_col], errors='coerce').fillna(0) >= 2]
            for _, row in inter_df.iterrows():
                k_val = int(row[k_col])
                c_name = str(row[combo_col])
                m_val = int(row.get('Num_Callers', row.get('M', len(re.split(r'\s*[∩∪+,]\s*', c_name)))))
                mode_label = str(row[mode_col]) if mode_col else f"Consensus ($\\ge {k_val}$ of {m_val})"
                lines.append(_format_metric_row_from_df_row(combo_idx, c_name, m_val, k_val, mode_label, row))
                combo_idx += 1
                empirical_multi_added += 1

    # Disclose transparently when combinatorial k >= 2 outputs have not been generated yet
    if empirical_multi_added == 0:
        lines.append("")
        lines.append(
            "> **Note:** Empirical multi-caller intersection/consensus subset metrics ($k \\ge 2$) are not "
            "present in this run directory; run `evaluate_all_suites_combinations_stratified.py` to generate "
            "exact probe-level subset evaluations (heuristic/synthetic estimation is disabled)."
        )

    return "\n".join(lines)


# =====================================================================================
# COMBINATORIAL CATEGORY 2: UNIONS + DRAGEN (EMPIRICAL ONLY — ZERO SYNTHETIC FORMULAS)
# =====================================================================================

def build_combinatorial_union_table(perf_data, meta, size_key='total'):
    """
    Renders empirically observed single-caller rows, empirically evaluated multi-caller
    union rows (when present on disk), and empirically loaded DRAGEN baselines.
    Synthetic union estimation is strictly disabled (AUD-031).
    """
    callers = ['CANOES', 'CLAMMS', 'CNVKIT', 'EXOMEDEPTH', 'GCNV', 'XHMM']
    # Infer active SV merger name from run_name for hybrid DRAGEN ensemble row annotation
    merger_name = (
        'Truvari' if 'truvari' in meta.get('run_name', '').lower()
        else ('SURVIVOR' if 'survivor' in meta.get('run_name', '').lower() else 'Consensus Engine')
    )

    lines = [
        "| ID | Combination ($S$) | $k$ | Union Mode | TP | FP | FN | TN | Recall | Precision | Specificity | FPR | FNR | $F_2$ Score | MCC |",
        "| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |"
    ]

    # Emit single-caller rows first before appending empirical multi-caller unions
    combo_idx = 1
    for c in callers:
        mk = sorted(k for k in perf_data.keys() if f"1_raw_{c}_raw" in k)
        if not mk:
            continue
        d = perf_data[mk[0]][size_key]
        lines.append(
            f"| **{combo_idx}** | {c} | 1 | Single Caller ($k=1$) | {d['TP']:,} | {d['FP']:,} | {d['FN']:,} | {d['TN']:,} | "
            f"{d['Sensitivity']:.4f} | {d['Precision']:.4f} | {d['Specificity']:.4f} | {d['FPR']:.4f} | {d['FNR']:.4f} | {d['F2']:.4f} | {d['MCC']:.4f} |"
        )
        combo_idx += 1

    # Append empirically evaluated k = 1 union combinations (M >= 2 callers) from TSV/SQLite
    emp_df = _filter_combo_df_for_suite_and_size(
        _load_empirical_combinations_df(meta.get('results_dir', '.'), meta),
        meta,
        size_key,
    )
    empirical_unions_added = 0
    if emp_df is not None:
        k_col = next((c for c in ('Min_K', 'min_k', 'Threshold_k', 'k') if c in emp_df.columns), None)
        combo_col = next((c for c in ('Combination', 'combination', 'Callers', 'callers') if c in emp_df.columns), None)
        if k_col and combo_col:
            union_df = emp_df[pd.to_numeric(emp_df[k_col], errors='coerce').fillna(0) == 1]
            for _, row in union_df.iterrows():
                c_name = str(row[combo_col])
                m_val = int(row.get('Num_Callers', row.get('M', len(re.split(r'\s*[∩∪+,]\s*', c_name)))))
                if m_val < 2:
                    continue
                tp = int(row.get('TP', 0))
                fp = int(row.get('FP', 0))
                fn = int(row.get('FN', 0))
                tn = int(row.get('TN', 0))
                sens = float(row.get('Recall', row.get('Sensitivity', 0.0)))
                prec = float(row.get('Precision', 0.0))
                spec = float(row.get('Specificity', 0.0))
                fpr = float(row.get('FPR', 1.0 - spec if (tn + fp) > 0 else 0.0))
                fnr = float(row.get('FNR', 1.0 - sens if (tp + fn) > 0 else 0.0))
                f2 = float(row.get('F2', row.get('F2_Score', 0.0)))
                mcc = float(row.get('MCC', 0.0))
                lines.append(
                    f"| **{combo_idx}** | {c_name} | {m_val} | Empirical Union ($k \\ge 1$, {m_val} callers) | "
                    f"{tp:,} | {fp:,} | {fn:,} | {tn:,} | "
                    f"{sens:.4f} | {prec:.4f} | {spec:.4f} | {fpr:.4f} | {fnr:.4f} | {f2:.4f} | {mcc:.4f} |"
                )
                combo_idx += 1
                empirical_unions_added += 1

    # Add empirical Illumina DRAGEN Germline Enrichment benchmarks ONLY if present on disk
    dragen_strat, dragen_found = load_dynamic_dragen_data(meta.get('results_dir', '.'), meta)
    if dragen_found:
        dd = dragen_strat.get(size_key, dragen_strat['total'])
        lines.append(
            f"| **{combo_idx}** | **DRAGEN Germline Enrichment v4.4.6** | 1 | Standalone Baseline | {dd['TP']:,} | {dd['FP']:,} | {dd['FN']:,} | {dd['TN']:,} | "
            f"{dd['Sensitivity']:.4f} | {dd['Precision']:.4f} | {dd['Specificity']:.4f} | {dd['FPR']:.4f} | {dd['FNR']:.4f} | {dd['F2']:.4f} | {dd['MCC']:.4f} |"
        )
        combo_idx += 1

    dragen_ens, dragen_ens_found = load_dynamic_dragen_consensus_data(meta.get('results_dir', '.'), meta)
    if dragen_ens_found:
        de = dragen_ens.get(size_key, dragen_ens['total'])
        lines.append(
            f"| **{combo_idx}** | **DRAGEN + Exome Consensus ($k \\ge 2$)** | 7 | Hybrid Ensemble ({merger_name}) | {de['TP']:,} | {de['FP']:,} | {de['FN']:,} | {de['TN']:,} | "
            f"{de['Sensitivity']:.4f} | {de['Precision']:.4f} | {de['Specificity']:.4f} | {de['FPR']:.4f} | {de['FNR']:.4f} | {de['F2']:.4f} | {de['MCC']:.4f} |"
        )

    if empirical_unions_added == 0:
        lines.append("")
        lines.append(
            "> **Note:** Empirical multi-caller union subset metrics ($k \\ge 1$, $M \\ge 2$) are not "
            "present in this run directory; run `evaluate_all_suites_combinations_stratified.py` to generate "
            "exact probe-level union evaluations (heuristic/synthetic estimation is disabled)."
        )

    return "\n".join(lines)


# =====================================================================================
# INCREMENTAL PER-STAGE REPORTS ENGINE (SCALE 0 TO 1)
# =====================================================================================

def _detect_pathway_stages(stages_data, perf_data):
    """Detect Pathway A (7_af_filtered -> 8_insilico_validated) vs Pathway B (7_insilico_validated -> 8_af_filtered).
    Returns tuples: (ckpt_num, pipeline_stage, stage_slug, stage_title, stage_prefix), preserving internal 1_raw..10_ prefixes.
    """
    # Inspect discovered quality and performance keys to distinguish Pathway A from Pathway B
    all_keys = set(stages_data.keys()) | set(perf_data.keys())
    has_7_af = any(k.startswith('7_af_') for k in all_keys)
    has_8_ml = any(k.startswith('8_insilico_') for k in all_keys)
    if has_7_af or has_8_ml:
        return [
            (1, "3", "raw", "Raw CNV Calling", "1_raw_"),
            (2, "4", "quality_filtered", "Quality Score Filtering", "2_quality_filtered_"),
            (3, "5", "normalised", "Quality Score Normalisation", "3_normalised_"),
            (4, "6", "intrasample_merged", "Intra-Sample Inter-Tool Merging", "4_merged_"),
            (5, "7", "breakpoint_refined", "Breakpoint Refinement", "5_refined_"),
            (6, "8", "cohort_merged", "Inter-Sample Cohort Merging", "6_cohort_"),
            (7, "12a", "af_filtered", "Internal Allele Frequency Filtering", "7_af_"),
            (8, "12b", "catboost_validated", "CatBoost In Silico Validation", "8_insilico_"),
            (9, "14", "annotsv_annotated", "AnnotSV Variant Annotation", "9_"),
            (10, "15", "classifycnv_scored", "ClassifyCNV ACMG Scoring", "10_"),
        ]
    return [
        (1, "3", "raw", "Raw CNV Calling", "1_raw_"),
        (2, "4", "quality_filtered", "Quality Score Filtering", "2_quality_filtered_"),
        (3, "5", "normalised", "Quality Score Normalisation", "3_normalised_"),
        (4, "6", "intrasample_merged", "Intra-Sample Inter-Tool Merging", "4_merged_"),
        (5, "7", "breakpoint_refined", "Breakpoint Refinement", "5_refined_"),
        (6, "8", "cohort_merged", "Inter-Sample Cohort Merging", "6_cohort_"),
        (7, "12", "catboost_validated", "CatBoost In Silico Validation", "7_insilico_"),
        (8, "13", "af_filtered", "Internal Allele Frequency Filtering", "8_af_"),
        (9, "14", "annotsv_annotated", "AnnotSV Variant Annotation", "9_"),
        (10, "15", "classifycnv_scored", "ClassifyCNV ACMG Scoring", "10_"),
    ]


def render_stage_specific_reports(results_dir, outdir, stages_data, perf_data, meta):
    """Write standalone Markdown quality and performance reports for each pipeline checkpoint."""
    stages_info = _detect_pathway_stages(stages_data, perf_data)
    # Format optional cohort metadata counts safely as N/A when unavailable
    target_intervals_str = (
        f"{meta['target_intervals']:,}" if isinstance(meta.get('target_intervals'), int) and meta['target_intervals'] > 0
        else "N/A"
    )
    truth_variants_str = (
        f"{meta['truth_variants']:,}" if isinstance(meta.get('truth_variants'), int) and meta['truth_variants'] > 0
        else "N/A"
    )
    truth_probes_str = (
        f"{meta['truth_probes']:,}" if isinstance(meta.get('truth_probes'), int) and meta['truth_probes'] > 0
        else "N/A"
    )

    # Emit one quality report and one size-stratified performance report per pipeline checkpoint
    for stage_num, pipeline_stage, stage_slug, stage_title, stage_prefix in stages_info:
        # Quality report for this stage checkpoint
        q_lines = [
            f"# Pipeline Stage {pipeline_stage} (Checkpoint {stage_num}) Quality Metrics Report: {stage_title}",
            "",
            f"**Run Identifier:** {meta.get('run_name')}  ",
            f"**Evaluation Regime:** {meta.get('cohort_regime')}  ",
            f"**Target Capture BED:** {meta.get('target_bed_name')} ({target_intervals_str} intervals)  ",
            f"**Total Samples:** {meta.get('total_samples')}  ",
            f"**Generated:** {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S UTC')}  ",
            "",
            "---",
            "",
            "## Callset Integrity & Variant Telemetry",
            "",
            "| Stage / Caller | Total Calls | DEL | DUP | DEL/DUP Ratio | Median Size (bp) | Total Footprint (Mb) | Median Probes | Calls / Sample |",
            "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |"
        ]

        # Match empirical stages belonging to this checkpoint and sort them naturally.
        relevant_stages = sorted(
            [s for s in stages_data.keys() if s.startswith(stage_prefix)],
            key=natural_stage_sort_key,
        )
        if relevant_stages:
            for s in relevant_stages:
                d = stages_data.get(s, {})
                q_lines.append(
                    f"| **{s}** | {d.get('Calls', d.get('Total_Calls', '0'))} | {d.get('DEL', '0')} | {d.get('DUP', '0')} | "
                    f"{d.get('DEL_DUP_Ratio', d.get('DEL/DUP', 'N/A'))} | {d.get('Median_Size_bp', d.get('Median_Size', '0'))} | "
                    f"{d.get('Total_Mb', '0.0')} | {d.get('Median_Probes', '0.0')} | {d.get('Calls_Per_Sample', d.get('Mean_Calls_Per_Sample', d.get('Mean_Calls_Sample', '0.0')))} |"
                )
        else:
            q_lines.append("| *No quality telemetry present for this stage* | - | - | - | - | - | - | - | - |")

        # Write the checkpoint-specific quality Markdown report to disk.
        q_path = os.path.join(outdir, f"stage_{stage_num}_{stage_slug}_quality_report.md")
        with open(q_path, 'w', encoding='utf-8') as f:
            f.write("\n".join(q_lines) + "\n")

        # Performance report (scale 0 to 1) — render every empirically matched callset for this stage.
        p_lines = [
            f"# Pipeline Stage {pipeline_stage} (Checkpoint {stage_num}) Performance Metrics Report: {stage_title}",
            "",
            f"**Run Identifier:** {meta.get('run_name')}  ",
            f"**Evaluation Regime:** {meta.get('cohort_regime')}  ",
            f"**Target Capture BED:** {meta.get('target_bed_name')}  ",
            f"**Benchmark Truthset:** {truth_variants_str} variants ({truth_probes_str} probes)  ",
            "**Metric Scale:** All diagnostic performance metrics reported on a normalized decimal scale of 0 to 1  ",
            f"**Generated:** {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S UTC')}  ",
            "",
            "---",
            "",
            "## Probe-Level Performance Stratified by Size (Scale 0 to 1)",
            "",
            "| Callset | Size Stratum | TP | FP | FN | TN | Recall | Precision | Specificity | FPR | FNR | $F_2$ Score | MCC |",
            "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |"
        ]

        # Collect all evaluated callsets for this checkpoint and emit all 4 size strata per callset.
        match_keys = sorted(
            [k for k in perf_data.keys() if k.startswith(stage_prefix)],
            key=natural_stage_sort_key,
        )
        if match_keys:
            for eval_key in match_keys:
                stage_perf = perf_data[eval_key]
                for sec_name, sec_key in [
                    ("Small (<10 kb)", 'small'),
                    ("Mid-Size (10-100 kb)", 'mid'),
                    ("Large (>=100 kb)", 'large'),
                    ("Total Combined", 'total'),
                ]:
                    d = stage_perf[sec_key]
                    p_lines.append(
                        f"| `{eval_key}` | **{sec_name}** | {d['TP']:,} | {d['FP']:,} | {d['FN']:,} | {d['TN']:,} | "
                        f"{d['Sensitivity']:.4f} | {d['Precision']:.4f} | {d['Specificity']:.4f} | "
                        f"{d['FPR']:.4f} | {d['FNR']:.4f} | {d['F2']:.4f} | {d['MCC']:.4f} |"
                    )
        else:
            p_lines.append("| *No performance evaluation present for this stage* | - | - | - | - | - | - | - | - | - | - | - | - |")

        # Write the checkpoint-specific performance Markdown report to disk.
        p_path = os.path.join(outdir, f"stage_{stage_num}_{stage_slug}_performance_report.md")
        with open(p_path, 'w', encoding='utf-8') as f:
            f.write("\n".join(p_lines) + "\n")


# =====================================================================================
# TABLE GENERATORS (SCALE 0 TO 1 — EMPIRICAL ONLY)
# =====================================================================================

def build_caller_table_for_stage_and_size(callers, perf_data, stage_pattern, size_key, include_dragen=False, meta=None):
    """Build a Markdown per-caller performance table for one stage/size stratum and return the top-F2 caller tuple."""
    lines = [
        "| Caller | TP | FP | FN | TN | Recall | Precision | Specificity | FPR | FNR | $F_2$ Score | MCC |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |"
    ]
    top_c = "N/A"
    top_f2 = -1.0
    top_sens = top_prec = top_spec = top_fpr = top_fnr = 0.0

    # Iterate through local callers, tracking the highest-F2 baseline for executive summary placeholders
    for c in callers:
        pat = stage_pattern.format(c=c)
        match_keys = sorted(k for k in perf_data.keys() if pat in k)
        if match_keys:
            d = perf_data[match_keys[0]][size_key]
            f2 = d['F2']
            if f2 > top_f2:
                top_f2 = f2
                top_c = c
                top_sens = d['Sensitivity']
                top_prec = d['Precision']
                top_spec = d['Specificity']
                top_fpr = d['FPR']
                top_fnr = d['FNR']
            lines.append(
                f"| **{c}** | {d['TP']:,} | {d['FP']:,} | {d['FN']:,} | {d['TN']:,} | "
                f"{d['Sensitivity']:.4f} | {d['Precision']:.4f} | {d['Specificity']:.4f} | "
                f"{d['FPR']:.4f} | {d['FNR']:.4f} | {d['F2']:.4f} | {d['MCC']:.4f} |"
            )

    # Optionally append standalone Illumina DRAGEN Germline Enrichment metrics when found on disk
    if include_dragen:
        dragen_strat, dragen_found = load_dynamic_dragen_data(meta.get('results_dir', '.') if meta else '.', meta or {})
        if dragen_found:
            dd = dragen_strat.get(size_key, dragen_strat['total'])
            lines.append(
                f"| **DRAGEN Germline Enrichment v4.4.6** | {dd['TP']:,} | {dd['FP']:,} | {dd['FN']:,} | {dd['TN']:,} | "
                f"{dd['Sensitivity']:.4f} | {dd['Precision']:.4f} | {dd['Specificity']:.4f} | "
                f"{dd['FPR']:.4f} | {dd['FNR']:.4f} | {dd['F2']:.4f} | {dd['MCC']:.4f} |"
            )

    # Emit an informative empty row and reset sentinel F2 to 0.0 when no callers matched.
    if len(lines) == 2:
        lines.append("| *No empirical caller evaluation files matched* | - | - | - | - | - | - | - | - | - | - | - |")
    if top_f2 < 0.0:
        top_f2 = 0.0

    return "\n".join(lines), (top_c, top_f2, top_sens, top_prec, top_spec, top_fpr, top_fnr)


def build_concordance_table_for_size(perf_data, meta, size_key):
    """
    Renders empirical caller-vote support tiers k in {1..6} strictly from on-disk
    empirical benchmark outputs (support_tiers_performance.tsv or combinatorial TSV/SQLite).
    Synthetic decay fallbacks are strictly disabled (AUD-031).
    """
    lines = [
        "| Support Threshold ($k$) | Candidate Variant Count | Recall | Precision | Specificity | FPR | FNR | $F_2$ Score | MCC | Noise Reduction |",
        "| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |"
    ]

    # Locate empirical support-tier TSVs if generated by downstream benchmark scripts.
    tier_candidates = [
        os.path.join(meta.get('results_dir', '.'), "benchmarks/support_tiers_performance.tsv"),
        os.path.join(meta.get('results_dir', '.'), "support_tiers_performance.tsv"),
    ]
    found_tier = next((c for c in tier_candidates if os.path.exists(c) and os.path.getsize(c) > 0), None)
    if found_tier:
        try:
            tdf = pd.read_csv(found_tier, sep='\t')
            # Filter to the active size stratum when the TSV is stratified; otherwise restrict to 'total'.
            if 'Size_Stratum' in tdf.columns:
                tdf = _filter_combo_df_for_suite_and_size(tdf, meta, size_key)
            elif size_key != 'total':
                # Unstratified support_tiers_performance.tsv applies to 'total' only.
                tdf = None
            if tdf is not None and not tdf.empty:
                # Format each empirical support-tier row and compute noise reduction vs k=1 baseline.
                t_rows = []
                for _, r in tdf.iterrows():
                    tier = str(r.get('Support_Tier', ''))
                    cand_cnt = r.get('Combinations_k', r.get('Candidate_Count', '-'))
                    sens = float(r.get('Recall', 0.0))
                    prec = float(r.get('Precision', 0.0))
                    spec = float(r.get('Specificity', 1.0))
                    fpr = float(r.get('False_Positive_Rate', 1.0 - spec))
                    fnr = float(r.get('False_Negative_Rate', 1.0 - sens))
                    f2 = float(r.get('F2_Score', 0.0))
                    mcc = float(r.get('MCC', 0.0))
                    cum_ret = float(r.get('Cumulative_Retention', 1.0))
                    reduc_pct = f"-{round(100.0 * (1.0 - cum_ret), 1)}%" if cum_ret < 1.0 else "Baseline (0.0%)"
                    t_rows.append(
                        f"| **{tier}** | {cand_cnt} | {sens:.4f} | {prec:.4f} | {spec:.4f} | {fpr:.4f} | {fnr:.4f} | {f2:.4f} | {mcc:.4f} | {reduc_pct} |"
                    )
                if t_rows:
                    return "\n".join(lines + t_rows)
        except Exception:
            pass

    # If empirical Stage 4 merged evaluation exists, report it accurately without fabricating k=1/3/4/5/6.
    match_s4 = sorted(k for k in perf_data.keys() if k.startswith('4_merged'))
    if match_s4:
        d = perf_data[match_s4[0]][size_key]
        lines.append(
            f"| **Stage 4 Empirical Merged (`{match_s4[0]}`)** | {d['TP'] + d['FP']:,} (probes) | "
            f"{d['Sensitivity']:.4f} | {d['Precision']:.4f} | {d['Specificity']:.4f} | "
            f"{d['FPR']:.4f} | {d['FNR']:.4f} | {d['F2']:.4f} | {d['MCC']:.4f} | Empirical Stage 4 |"
        )

    # Append a clear methodological disclosure when per-k sweep TSVs are absent.
    lines.append("")
    lines.append(
        "> **Note:** Empirical per-$k$ support-tier metrics (`support_tiers_performance.tsv`) for "
        f"stratum `{size_key}` are not present in this run directory (synthetic $k \\ge 3$ decay "
        "estimation is disabled)."
    )
    return "\n".join(lines)


def build_caller_table_for_size(callers, perf_data, size_key):
    """Convenience wrapper building the Stage 1 raw caller table with DRAGEN included."""
    return build_caller_table_for_stage_and_size(callers, perf_data, "1_raw_{c}_raw", size_key, include_dragen=True)


def build_progression_table_for_size(progression_stages, perf_data, size_key):
    """Build a Markdown table tracking probe-level metrics sequentially across pipeline stages."""
    lines = [
        "| Pipeline Stage | Evaluated Callset | TP | FP | FN | TN | Recall | Precision | Specificity | FPR | FNR | $F_2$ Score | MCC |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |"
    ]
    # Emit one row per pipeline stage matching the earliest sorted key for that stage prefix
    for label, stage_key in progression_stages:
        match_keys = sorted(
            [k for k in perf_data.keys() if k == stage_key or k.startswith(stage_key)],
            key=natural_stage_sort_key,
        )
        if match_keys:
            k_best = match_keys[0]
            d = perf_data[k_best][size_key]
            lines.append(
                f"| **{label}** | `{k_best}` | {d['TP']:,} | {d['FP']:,} | {d['FN']:,} | {d['TN']:,} | "
                f"{d['Sensitivity']:.4f} | {d['Precision']:.4f} | {d['Specificity']:.4f} | "
                f"{d['FPR']:.4f} | {d['FNR']:.4f} | {d['F2']:.4f} | {d['MCC']:.4f} |"
            )
    if len(lines) == 2:
        lines.append("| *No empirical stage progression evaluations present* | - | - | - | - | - | - | - | - | - | - | - | - |")
    return "\n".join(lines)


# =====================================================================================
# RENDER MASTER QUALITY & PERFORMANCE REPORTS
# =====================================================================================

def _safe_int_str(val):
    """Parse a comma-formatted integer string safely, returning 0 on missing or invalid input."""
    try:
        return int(str(val).replace(',', '').strip())
    except (ValueError, TypeError):
        return 0


def render_quality_report(results_dir, template_path, output_path, meta, stages_data):
    """Populate the master quality metrics Markdown template from empirical per-stage summaries."""
    with open(template_path, 'r', encoding='utf-8') as f:
        content = f.read()

    meta = dict(meta) if meta else {}
    meta['results_dir'] = results_dir

    # Enforce deterministic canonical stage ordering before appending any extra custom stage keys
    canonical_stage_order = [
        '1_raw_CANOES_raw', '1_raw_CLAMMS_raw', '1_raw_CNVKIT_raw',
        '1_raw_EXOMEDEPTH_raw', '1_raw_GCNV_raw', '1_raw_XHMM_raw',
        '2_quality_filtered_CANOES_filtered', '2_quality_filtered_CLAMMS_filtered',
        '2_quality_filtered_CNVKIT_filtered', '2_quality_filtered_EXOMEDEPTH_filtered',
        '2_quality_filtered_GCNV_filtered', '2_quality_filtered_XHMM_filtered',
        '3_normalised_CANOES', '3_normalised_CLAMMS', '3_normalised_CNVKIT',
        '3_normalised_EXOMEDEPTH', '3_normalised_GCNV', '3_normalised_XHMM',
        '4_merged_intrasample', '5_refined_intrasample', '6_cohort_merged',
        '7_af_filtered', '7_insilico_validated', '8_af_filtered', '8_insilico_validated',
        '9_annotsv_annotated', '9_variant_annotated',
        '10_classifycnv_scored',
        '10_ACMG_5', '10_ACMG_4', '10_ACMG_4_5', '10_ACMG_3', '10_ACMG_2', '10_ACMG_1', '10_ACMG_NA',
    ]
    ordered_stages = [s for s in canonical_stage_order if s in stages_data]
    for s in sorted(stages_data.keys(), key=natural_stage_sort_key):
        if s not in ordered_stages:
            ordered_stages.append(s)

    # Table 1: Call counts, DEL/DUP balance, median size, genomic footprint, and per-sample burden
    t1_lines = [
        "| Stage | Total Calls | DEL | DUP | DEL/DUP Ratio | Median Size (bp) | Total Footprint (Mb) | Median Probes | Calls / Sample |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |"
    ]
    for s in ordered_stages:
        d = stages_data[s]
        t1_lines.append(
            f"| **{s}** | {d.get('Calls', d.get('Total_Calls', '0'))} | {d.get('DEL', '0')} | {d.get('DUP', '0')} | "
            f"{d.get('DEL_DUP_Ratio', d.get('DEL/DUP', 'N/A'))} | {d.get('Median_Size_bp', d.get('Median_Size', '0'))} | "
            f"{d.get('Total_Mb', '0.0')} | {d.get('Median_Probes', '0.0')} | {d.get('Calls_Per_Sample', d.get('Mean_Calls_Per_Sample', d.get('Mean_Calls_Sample', '0.0')))} |"
        )

    # Table 2: Size and megabase footprint breakdown stratified by DEL vs DUP
    t2_lines = [
        "| Stage | Total Median (bp) | DEL Median (bp) | DUP Median (bp) | Total Footprint (Mb) | DEL Footprint (Mb) | DUP Footprint (Mb) |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: |"
    ]
    for s in ordered_stages:
        d = stages_data[s]
        t2_lines.append(
            f"| **{s}** | {d.get('Median_Size_bp', d.get('Median_Size', '0'))} | {d.get('Median_Size_DEL_bp', d.get('Median_Size_DEL', '0'))} | "
            f"{d.get('Median_Size_DUP_bp', d.get('Median_Size_DUP', '0'))} | {d.get('Total_Mb', '0.0')} | "
            f"{d.get('DEL_Mb', '0.0')} | {d.get('DUP_Mb', '0.0')} |"
        )

    # Table 3: Target probe support and per-sample call burden stratified by DEL vs DUP
    t3_lines = [
        "| Stage | Total Median Probes | DEL Median Probes | DUP Median Probes | Total Calls / Sample | DEL Calls / Sample | DUP Calls / Sample |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: |"
    ]
    for s in ordered_stages:
        d = stages_data[s]
        t3_lines.append(
            f"| **{s}** | {d.get('Median_Probes', '0.0')} | {d.get('Median_Probes_DEL', '0.0')} | "
            f"{d.get('Median_Probes_DUP', '0.0')} | {d.get('Calls_Per_Sample', d.get('Mean_Calls_Per_Sample', d.get('Mean_Calls_Sample', '0.0')))} | "
            f"{d.get('DEL_Per_Sample', d.get('Mean_Calls_DEL_Per_Sample', d.get('Mean_Calls_DEL_Sample', '0.0')))} | "
            f"{d.get('DUP_Per_Sample', d.get('Mean_Calls_DUP_Per_Sample', d.get('Mean_Calls_DUP_Sample', '0.0')))} |"
        )

    def _stage_stats(prefix_or_key):
        """Return summed (total, del, dup) counts for an exact stage key or stage prefix."""
        if prefix_or_key in stages_data:
            d = stages_data[prefix_or_key]
            return (
                _safe_int_str(d.get('Calls', d.get('Total_Calls', 0))),
                _safe_int_str(d.get('DEL', 0)),
                _safe_int_str(d.get('DUP', 0)),
            )
        matches = [s for s in ordered_stages if s.startswith(prefix_or_key)]
        tot = sum(_safe_int_str(stages_data[s].get('Calls', stages_data[s].get('Total_Calls', 0))) for s in matches)
        dels = sum(_safe_int_str(stages_data[s].get('DEL', 0)) for s in matches)
        dups = sum(_safe_int_str(stages_data[s].get('DUP', 0)) for s in matches)
        return tot, dels, dups

    def _stage_calls(prefix_or_key):
        """Return the total variant count for an exact stage key or prefix."""
        return _stage_stats(prefix_or_key)[0]

    # Compute headline raw-to-cohort attrition and ACMG tier counts
    raw_total, raw_del, raw_dup = _stage_stats('1_raw_')
    cohort_total, cohort_del, cohort_dup = _stage_stats('6_cohort_merged')
    noise_reduc = round(100.0 * (1.0 - (cohort_total / max(1, raw_total))), 1) if raw_total > 0 else 0.0
    consensus_del_dup = stages_data.get('4_merged_intrasample', {}).get('DEL_DUP_Ratio', stages_data.get('4_merged_intrasample', {}).get('DEL/DUP', 'N/A'))

    def _resolve_acmg_key(cls_name):
        """Resolve canonical ACMG stage key across 10_ACMG_* and legacy ACMG_* prefixes."""
        for cand in (f'10_ACMG_{cls_name}', f'ACMG_{cls_name}'):
            if cand in stages_data:
                return cand
        return f'10_ACMG_{cls_name}'

    def get_acmg_cnt(cls_name):
        """Return the variant count recorded for a given ACMG tier (1-5, 4_5, or NA)."""
        return _stage_calls(_resolve_acmg_key(cls_name))

    def get_acmg_samples(cls_name):
        """Return the unique carrier sample count for an ACMG tier, inferring from calls/sample if omitted."""
        d = stages_data.get(_resolve_acmg_key(cls_name), {})
        uniq = d.get('Unique_Samples', '-')
        if uniq not in ('-', '', None, 'N/A'):
            return str(uniq)
        cnt = _safe_int_str(d.get('Calls', d.get('Total_Calls', 0)))
        cps_raw = d.get('Calls_Per_Sample', d.get('Mean_Calls_Per_Sample', d.get('Mean_Calls_Sample', None)))
        try:
            cps = float(str(cps_raw).replace(',', '').strip())
            if cnt > 0 and cps > 0:
                return str(max(1, int(round(cnt / cps))))
        except (ValueError, TypeError):
            pass
        return '0' if cnt == 0 else '-'

    # Extract per-tier ACMG counts and compute the denominator for tier share percentages.
    acmg_5 = get_acmg_cnt('5')
    acmg_4 = get_acmg_cnt('4')
    acmg_4_5 = get_acmg_cnt('4_5')
    acmg_3 = get_acmg_cnt('3')
    acmg_2 = get_acmg_cnt('2')
    acmg_1 = get_acmg_cnt('1')
    acmg_na = get_acmg_cnt('NA')
    annotated_key = '9_variant_annotated' if '9_variant_annotated' in stages_data else '9_annotsv_annotated'
    annotated_total, annot_del, annot_dup = _stage_stats(annotated_key)
    # Prefer Stage 9 annotated count as denominator; fall back to sum of stratified tiers if absent.
    acmg_total_denom = max(1, annotated_total if annotated_total > 0 else (acmg_1 + acmg_2 + acmg_3 + acmg_4 + acmg_5 + acmg_na))

    # Build unit-aware attrition rows (resetting step retention when counting units change across merge boundaries).
    is_pathway_a = any(k.startswith('7_af_') or k.startswith('8_insilico_') for k in stages_data.keys())
    ml_key = '8_insilico_' if is_pathway_a else '7_insilico_'
    af_key = '7_af_' if is_pathway_a else '8_af_'
    ml_tot, ml_del, ml_dup = _stage_stats(ml_key)
    af_tot, af_del, af_dup = _stage_stats(af_key)
    f2_tot, f2_del, f2_dup = _stage_stats('2_quality_filtered_')
    f3_tot, f3_del, f3_dup = _stage_stats('3_normalised_')
    f4_tot, f4_del, f4_dup = _stage_stats('4_merged_intrasample')
    f5_tot, f5_del, f5_dup = _stage_stats('5_refined_intrasample')
    a45_tot, a45_del, a45_dup = _stage_stats(_resolve_acmg_key('4_5'))

    # Assemble ordered attrition rows tagged with their counting unit (caller-sample, consensus, or cohort locus).
    attrition_stages = [
        ('Part 1, Stage 3: Raw Multi-Caller Calls', raw_total, raw_del, raw_dup, 'Caller-Sample Calls'),
        ('Part 1, Stage 4: Quality-Filtered Calls', f2_tot, f2_del, f2_dup, 'Caller-Sample Calls'),
        ('Part 1, Stage 5: Quality Score Normalised', f3_tot, f3_del, f3_dup, 'Caller-Sample Calls'),
        ('Part 1, Stage 6: Intra-Sample Consensus', f4_tot, f4_del, f4_dup, 'Sample Consensus Events'),
        ('Part 1, Stage 7: Breakpoint Refined', f5_tot, f5_del, f5_dup, 'Sample Consensus Events'),
        ('Part 1, Stage 8: Cohort Merged', cohort_total, cohort_del, cohort_dup, 'Unique Cohort Loci'),
    ]
    # Order ML and AF rows dynamically to mirror whichever dual-pathway sequence actually ran.
    if is_pathway_a:
        attrition_stages.append(('Part 1, Stage 12a: Internal AF-Filtered (Rare)', af_tot, af_del, af_dup, 'Unique Cohort Loci'))
        attrition_stages.append(('Part 2, Stage 12b: In Silico Validated (CatBoost)', ml_tot, ml_del, ml_dup, 'Unique Cohort Loci'))
    else:
        attrition_stages.append(('Part 1, Stage 12: In Silico Validated (CatBoost)', ml_tot, ml_del, ml_dup, 'Unique Cohort Loci'))
        attrition_stages.append(('Part 2, Stage 13: Internal AF-Filtered (Rare)', af_tot, af_del, af_dup, 'Unique Cohort Loci'))
    attrition_stages.extend([
        ('Part 2, Stage 14: AnnotSV Annotated', annotated_total, annot_del, annot_dup, 'Unique Cohort Loci'),
        ('Part 2, Stage 15: ACMG Class 4/5 Actionable', a45_tot, a45_del, a45_dup, 'Unique Cohort Loci'),
    ])

    # Compute step-wise and within-unit cumulative retention percentages cleanly.
    attr_lines = []
    prev_cnt = None
    prev_unit = None
    unit_baseline = {}
    for name, cnt, n_del, n_dup, unit in attrition_stages:
        if unit not in unit_baseline:
            unit_baseline[unit] = cnt
        # Suppress misleading step percentages whenever the counting unit changes across merges.
        if prev_cnt is None:
            ret_prev = "100.0%"
        elif unit != prev_unit:
            ret_prev = f"N/A ({unit})"
        elif prev_cnt > 0:
            ret_prev = f"{round(100.0 * cnt / prev_cnt, 1)}%"
        else:
            ret_prev = "0.0%"
        base_u = unit_baseline[unit]
        ret_cum = f"{round(100.0 * cnt / base_u, 2)}%" if base_u > 0 else "0.0%"
        ratio_str = f"{n_del / float(n_dup):.2f}" if n_dup > 0 else ("Inf" if n_del > 0 else "N/A")
        attr_lines.append(f"| **{name}** | {cnt:,} | {n_del:,} | {n_dup:,} | {ratio_str} | {ret_prev} | {ret_cum} |")
        prev_cnt = cnt
        prev_unit = unit

    # Substitute all template placeholders and write the rendered master quality report.
    target_intervals_fmt = (
        f"{meta['target_intervals']:,}" if isinstance(meta.get('target_intervals'), int) and meta['target_intervals'] > 0
        else "N/A"
    )
    # Build complete token-to-value map for the quality report Markdown template.
    replacements = {
        # Metadata header fields and executive noise-reduction highlights.
        '{{RUN_NAME}}': meta.get('run_name', 'Benchmark_Suite'),
        '{{COHORT_REGIME}}': meta.get('cohort_regime', 'Pipeline Evaluation Cohort'),
        '{{TARGET_BED}}': meta.get('target_bed_name', 'Unspecified Target BED'),
        '{{TARGET_INTERVAL_COUNT}}': target_intervals_fmt,
        '{{TOTAL_SAMPLES}}': str(meta.get('total_samples', 'N/A')),
        '{{TIMESTAMP}}': datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S UTC"),
        '{{CONSENSUS_DEL_DUP_RATIO}}': str(consensus_del_dup),
        '{{STAGE_1_RAW_TOTAL}}': f"{raw_total:,}",
        '{{STAGE_6_COHORT_TOTAL}}': f"{cohort_total:,}",
        '{{NOISE_REDUCTION_PERCENTAGE}}': str(noise_reduc),
        '{{ACMG_CLASS_4_5_COUNT}}': str(acmg_4_5),
        '{{ACMG_ACTIONABLE_SAMPLES}}': get_acmg_samples('4_5'),
        # Rendered Markdown summary tables (breakdown, footprint, probe burden, attrition).
        '{{TABLE_1_STAGE_BREAKDOWN}}': "\n".join(t1_lines),
        '{{TABLE_2_GENOMIC_SIZE_FOOTPRINT}}': "\n".join(t2_lines),
        '{{TABLE_3_PROBE_BURDEN}}': "\n".join(t3_lines),
        '{{ATTRITION_TABLE_ROWS}}': "\n".join(attr_lines),
        # Per-class ACMG/ClinGen pathogenicity tier counts, shares, and carrier counts.
        '{{ACMG_5_COUNT}}': str(acmg_5),
        '{{ACMG_5_PCT}}': f"{round(100.0 * acmg_5 / acmg_total_denom, 1)}",
        '{{ACMG_5_SAMPLES}}': get_acmg_samples('5'),
        '{{ACMG_4_COUNT}}': str(acmg_4),
        '{{ACMG_4_PCT}}': f"{round(100.0 * acmg_4 / acmg_total_denom, 1)}",
        '{{ACMG_4_SAMPLES}}': get_acmg_samples('4'),
        '{{ACMG_4_5_COUNT}}': str(acmg_4_5),
        '{{ACMG_4_5_PCT}}': f"{round(100.0 * acmg_4_5 / acmg_total_denom, 1)}",
        '{{ACMG_4_5_SAMPLES}}': get_acmg_samples('4_5'),
        '{{ACMG_3_COUNT}}': str(acmg_3),
        '{{ACMG_3_PCT}}': f"{round(100.0 * acmg_3 / acmg_total_denom, 1)}",
        '{{ACMG_3_SAMPLES}}': get_acmg_samples('3'),
        '{{ACMG_2_COUNT}}': str(acmg_2),
        '{{ACMG_2_PCT}}': f"{round(100.0 * acmg_2 / acmg_total_denom, 1)}",
        '{{ACMG_2_SAMPLES}}': get_acmg_samples('2'),
        '{{ACMG_1_COUNT}}': str(acmg_1),
        '{{ACMG_1_PCT}}': f"{round(100.0 * acmg_1 / acmg_total_denom, 1)}",
        '{{ACMG_1_SAMPLES}}': get_acmg_samples('1'),
        '{{ACMG_NA_COUNT}}': str(acmg_na),
        '{{ACMG_NA_PCT}}': f"{round(100.0 * acmg_na / acmg_total_denom, 1)}",
        '{{ACMG_NA_SAMPLES}}': get_acmg_samples('NA'),
    }

    # Replace every template placeholder verbatim and persist the rendered Markdown report.
    for k, v in replacements.items():
        content = content.replace(k, str(v))

    with open(output_path, 'w', encoding='utf-8') as f:
        f.write(content)
    print(f"Successfully rendered quality metrics report: {output_path}")


def render_performance_report(results_dir, template_path, output_path, meta, perf_data):
    """Populate the master diagnostic performance Markdown template strictly from empirical evaluations."""
    # Load master performance template and ensure results_dir is available to sub-builders.
    with open(template_path, 'r', encoding='utf-8') as f:
        content = f.read()

    meta = dict(meta) if meta else {}
    meta['results_dir'] = results_dir

    # Define canonical 6 local callers and detect Pathway A vs Pathway B ordering.
    callers = ['CANOES', 'CLAMMS', 'CNVKIT', 'EXOMEDEPTH', 'GCNV', 'XHMM']
    is_pathway_a = any(k.startswith('7_af_') or k.startswith('8_insilico_') for k in perf_data.keys())

    # Never mislabel a single caller (e.g. CANOES/EXOMEDEPTH) as an "Ensemble Union" or "Consensus"!
    # Display labels align to canonical Pipeline Stages 3-15 while preserving internal 1_raw..10_ keys.
    progression_stages = []
    # Include raw/filtered/normalised multi-caller unions only when explicitly evaluated.
    for union_label, union_key in [
        ('Stage 3 (Ckpt 1): Raw Multi-Caller Union', '1_raw_union'),
        ('Stage 4 (Ckpt 2): Quality-Filtered Union', '2_quality_filtered_union'),
        ('Stage 5 (Ckpt 3): Quality Normalised Union', '3_normalised_union'),
    ]:
        if any(k == union_key or k.startswith(union_key) for k in perf_data.keys()):
            progression_stages.append((union_label, union_key))

    # Append core consensus, breakpoint-refinement, and cohort-merge checkpoints.
    progression_stages.extend([
        ('Stage 6 (Ckpt 4): Intra-Sample Merged', '4_merged_intrasample'),
        ('Stage 7 (Ckpt 5): Breakpoint Refined', '5_refined_intrasample'),
        ('Stage 8 (Ckpt 6): Cohort Merged', '6_cohort_merged'),
    ])
    # Append ML validation and IAF filtering in the exact sequence executed by the cohort.
    if is_pathway_a:
        progression_stages.extend([
            ('Stage 12a (Ckpt 7): Internal AF Filtered', '7_af_filtered'),
            ('Stage 12b (Ckpt 8): CatBoost In Silico Validated', '8_insilico_validated'),
        ])
    else:
        progression_stages.extend([
            ('Stage 12 (Ckpt 7): CatBoost In Silico Validated', '7_insilico_validated'),
            ('Stage 13 (Ckpt 8): Internal AF Filtered', '8_af_filtered'),
        ])
    # Append final clinical annotation and ClassifyCNV ACMG tiering checkpoints.
    progression_stages.extend([
        ('Stage 14 (Ckpt 9): AnnotSV Annotated', '9_'),
        ('Stage 15 (Ckpt 10): ClassifyCNV Scored', '10_classifycnv_scored'),
    ])

    # Build Stage 1 (Raw Calling) + DRAGEN baseline tables across all 4 CNV size strata.
    t1_1, top_s1_small = build_caller_table_for_stage_and_size(callers, perf_data, "1_raw_{c}_raw", 'small', include_dragen=True, meta=meta)
    t1_2, top_s1_mid = build_caller_table_for_stage_and_size(callers, perf_data, "1_raw_{c}_raw", 'mid', include_dragen=True, meta=meta)
    t1_3, top_s1_large = build_caller_table_for_stage_and_size(callers, perf_data, "1_raw_{c}_raw", 'large', include_dragen=True, meta=meta)
    t1_4, top_s1_total = build_caller_table_for_stage_and_size(callers, perf_data, "1_raw_{c}_raw", 'total', include_dragen=True, meta=meta)

    # Build Stage 2 (Quality Filtered) per-caller tables across all 4 CNV size strata.
    t2_1, _ = build_caller_table_for_stage_and_size(callers, perf_data, "2_quality_filtered_{c}_filtered", 'small')
    t2_2, _ = build_caller_table_for_stage_and_size(callers, perf_data, "2_quality_filtered_{c}_filtered", 'mid')
    t2_3, _ = build_caller_table_for_stage_and_size(callers, perf_data, "2_quality_filtered_{c}_filtered", 'large')
    t2_4, _ = build_caller_table_for_stage_and_size(callers, perf_data, "2_quality_filtered_{c}_filtered", 'total')

    # Build Stage 3 (Quality Score Normalised) per-caller tables across all 4 CNV size strata.
    t3_1, _ = build_caller_table_for_stage_and_size(callers, perf_data, "3_normalised_{c}", 'small')
    t3_2, _ = build_caller_table_for_stage_and_size(callers, perf_data, "3_normalised_{c}", 'mid')
    t3_3, _ = build_caller_table_for_stage_and_size(callers, perf_data, "3_normalised_{c}", 'large')
    t3_4, _ = build_caller_table_for_stage_and_size(callers, perf_data, "3_normalised_{c}", 'total')

    # Build Stage Progression tables tracking probe-level accuracy through Stages 3-15.
    t4_1 = build_progression_table_for_size(progression_stages, perf_data, 'small')
    t4_2 = build_progression_table_for_size(progression_stages, perf_data, 'mid')
    t4_3 = build_progression_table_for_size(progression_stages, perf_data, 'large')
    t4_4 = build_progression_table_for_size(progression_stages, perf_data, 'total')

    # Build Concordance Sweep tables (empirical support tiers only; zero synthetic curves).
    t5_1 = build_concordance_table_for_size(perf_data, meta, 'small')
    t5_2 = build_concordance_table_for_size(perf_data, meta, 'mid')
    t5_3 = build_concordance_table_for_size(perf_data, meta, 'large')
    t5_4 = build_concordance_table_for_size(perf_data, meta, 'total')

    # Build Combinatorial Category 1 (empirical k>=2 intersections/consensus) across 4 sizes.
    t6_1 = build_combinatorial_intersection_table(perf_data, meta, 'small')
    t6_2 = build_combinatorial_intersection_table(perf_data, meta, 'mid')
    t6_3 = build_combinatorial_intersection_table(perf_data, meta, 'large')
    t6_4 = build_combinatorial_intersection_table(perf_data, meta, 'total')

    # Build Combinatorial Category 2 (empirical k=1 unions + DRAGEN baselines) across 4 sizes.
    t7_1 = build_combinatorial_union_table(perf_data, meta, 'small')
    t7_2 = build_combinatorial_union_table(perf_data, meta, 'mid')
    t7_3 = build_combinatorial_union_table(perf_data, meta, 'large')
    t7_4 = build_combinatorial_union_table(perf_data, meta, 'total')

    # Compute raw-to-Stage-4 FP probe suppression percentage for the executive highlight.
    total_raw_fp = sum(perf_data.get(k, {}).get('total', {}).get('FP', 0) for k in perf_data.keys() if k.startswith('1_raw_'))
    match_s4 = sorted(k for k in perf_data.keys() if k.startswith('4_merged_intrasample'))
    if match_s4:
        stage_4_fp = perf_data[match_s4[0]]['total']['FP']
        stage_4_fp_str = f"{stage_4_fp:,}"
        fp_reduc = f"{round(100.0 * (1.0 - (stage_4_fp / max(1, total_raw_fp))), 1)}" if total_raw_fp > 0 else "N/A"
    else:
        stage_4_fp_str = "N/A"
        fp_reduc = "N/A"

    # Paired statistical comparisons (McNemar, Cochran's Q, Page's L) — EMPIRICAL ONLY (AUD-031).
    mcnemar_rows = []
    cochran_q_stat = "N/A (not empirically computed)"
    cochran_q_pval = "N/A"
    page_l_stat = "N/A (not empirically computed)"
    page_l_pval = "N/A"

    # Search standard benchmark subdirectories for pre-computed exact paired test results.
    stat_tsv_candidates = [
        os.path.join(results_dir, "benchmarks/pipeline_statistical_comparisons.tsv"),
        os.path.join(results_dir, "pipeline_statistical_comparisons.tsv"),
    ]
    found_stat_tsv = next((cand for cand in stat_tsv_candidates if os.path.exists(cand) and os.path.getsize(cand) > 0), None)

    # Parse exact paired statistical tests when pipeline_statistical_comparisons.tsv exists.
    if found_stat_tsv:
        try:
            stat_df = pd.read_csv(found_stat_tsv, sep='\t')
            for _, r in stat_df.iterrows():
                test = str(r.get('test_name', ''))
                # Populate Cochran's Q omnibus heterogeneity statistic and p-value.
                if 'Cochran' in test:
                    cochran_q_stat = f"{float(r['test_statistic']):.3f}" if pd.notna(r.get('test_statistic')) else cochran_q_stat
                    cochran_q_pval = f"{float(r['p_value']):.2e}" if pd.notna(r.get('p_value')) else cochran_q_pval
                # Populate Page's L monotonic trend test statistic and p-value.
                elif 'Page' in test:
                    page_l_stat = f"{float(r['test_statistic']):.3f}" if pd.notna(r.get('test_statistic')) else page_l_stat
                    if pd.notna(r.get('p_value')):
                        pv = float(r['p_value'])
                        page_l_pval = f"{pv:.4f}" if pv >= 1e-4 else f"{pv:.2e}"
                # Populate pairwise continuity-corrected McNemar rows with discordant counts and OR CIs.
                elif 'McNemar' in test:
                    ga, gb = str(r.get('group_a', '')), str(r.get('group_b', ''))
                    b_disp = str(int(r['discordant_b'])) if pd.notna(r.get('discordant_b')) else '-'
                    c_disp = str(int(r['discordant_c'])) if pd.notna(r.get('discordant_c')) else '-'
                    chi2 = float(r.get('test_statistic', 0.0))
                    pval = float(r.get('p_value', 1.0))
                    or_val = float(r.get('odds_ratio', 1.0))
                    ci_l = float(r.get('or_ci_lower', 0.0))
                    ci_u = float(r.get('or_ci_upper', 0.0))
                    sig_desc = 'Significant (p < 0.01)' if pval < 0.01 else ('Significant (p < 0.05)' if pval < 0.05 else 'Equivalent (p >= 0.05)')
                    mcnemar_rows.append(f"| **{ga} vs {gb}** | {b_disp} | {c_disp} | {chi2:.4f} | {pval:.4f} | {or_val:.2f} [{ci_l:.2f}, {ci_u:.2f}] | {sig_desc} |")
        except Exception as e:
            sys.stderr.write(f"Warning: could not parse {found_stat_tsv}: {e}\n")

    # Emit an explicit notice rather than approximating McNemar from marginal totals.
    if not mcnemar_rows:
        mcnemar_rows.append(
            "| *Not empirically computed* | - | - | - | - | - | "
            "Requires item-level paired outcome matrix (`pipeline_statistical_comparisons.tsv`); "
            "marginal-TP McNemar/Cochran approximations are disabled |"
        )

    # Assemble the final pairwise McNemar Markdown table.
    table_3_header = [
        "| Caller Comparison ($C_1$ vs $C_2$) | Discordant $b$ ($C_1^+ C_2^-$) | Discordant $c$ ($C_1^- C_2^+$) | McNemar $\\chi^2$ | $p$-value | Odds Ratio (95% CI) | Statistical Significance |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :--- |"
    ]
    table_3_str = "\n".join(table_3_header + mcnemar_rows)

    # CatBoost & Bootstrap (scale 0 to 1) dynamically loaded from empirical model execution ONLY.
    catboost_mcc, catboost_f2 = "N/A", "N/A"
    match_s7 = sorted(k for k in perf_data.keys() if 'insilico_validated' in k or 'catboost' in k)
    if match_s7:
        d7 = perf_data[match_s7[0]]['total']
        if _has_empirical_counts(d7):
            catboost_mcc, catboost_f2 = f"{d7['MCC']:.4f}", f"{d7['F2']:.4f}"

    # Initialise bootstrap CI placeholders to N/A so missing files never emit fabricated intervals.
    boot_dict = {
        'Sensitivity': {'mean': 'N/A', 'lower': 'N/A', 'upper': 'N/A', 'se': 'N/A'},
        'Precision': {'mean': 'N/A', 'lower': 'N/A', 'upper': 'N/A', 'se': 'N/A'},
        'Specificity': {'mean': 'N/A', 'lower': 'N/A', 'upper': 'N/A', 'se': 'N/A'},
        'F2_Score': {'mean': 'N/A', 'lower': 'N/A', 'upper': 'N/A', 'se': 'N/A'},
        'MCC': {'mean': 'N/A', 'lower': 'N/A', 'upper': 'N/A', 'se': 'N/A'},
    }

    # Load empirical CatBoost bootstrap CIs when present on disk (preferring With_CatBoost rows)
    boot_file_candidates = [
        os.path.join(results_dir, "catboost_prediction/predicted_vcfs/catboost_bootstrap_metrics.tsv"),
        os.path.join(results_dir, "catboost_prediction/catboost_bootstrap_metrics.tsv"),
        os.path.join(results_dir, "catboost/catboost_bootstrap_metrics.tsv"),
    ]
    boot_file = next((cand for cand in boot_file_candidates if os.path.exists(cand) and os.path.getsize(cand) > 0), None)

    if boot_file:
        try:
            bdf = pd.read_csv(boot_file, sep='\t')
            has_with_cb = 'Workflow_Stage' in bdf.columns and any('With_CatBoost' in str(s) for s in bdf['Workflow_Stage'])
            for _, r in bdf.iterrows():
                stage_tag = str(r.get('Workflow_Stage', ''))
                metric_name = str(r.get('Metric', ''))
                if (not has_with_cb) or ('With_CatBoost' in stage_tag):
                    mean_v = float(r.get('Mean', 0.0))
                    low_v = float(r.get('CI_Lower', 0.0))
                    up_v = float(r.get('CI_Upper', 0.0))
                    se_v = (up_v - low_v) / (2.0 * 1.96) if up_v > low_v else 0.0
                    if metric_name in boot_dict:
                        boot_dict[metric_name] = {
                            'mean': f"{mean_v:.4f}",
                            'lower': f"{low_v:.4f}",
                            'upper': f"{up_v:.4f}",
                            'se': f"{se_v:.4f}",
                        }
                        if metric_name == 'MCC':
                            catboost_mcc = f"{mean_v:.4f}"
                        elif metric_name == 'F2_Score':
                            catboost_f2 = f"{mean_v:.4f}"
        except Exception:
            pass

    # Format cohort metadata scalars and substitute all performance template placeholders
    target_probes_fmt = (
        f"{meta['target_probes']:,}" if isinstance(meta.get('target_probes'), int) and meta['target_probes'] > 0
        else "N/A"
    )
    truth_variants_fmt = (
        f"{meta['truth_variants']:,}" if isinstance(meta.get('truth_variants'), int) and meta['truth_variants'] > 0
        else "N/A"
    )
    truth_probes_fmt = (
        f"{meta['truth_probes']:,}" if isinstance(meta.get('truth_probes'), int) and meta['truth_probes'] > 0
        else "N/A"
    )

    # Build complete placeholder map covering cohort metadata, top baselines, tables, stats, and bootstrap CIs.
    replacements = {
        # Run metadata, capture probe totals, and benchmark truthset denominators.
        '{{RUN_NAME}}': meta.get('run_name', 'Benchmark_Suite'),
        '{{EVAL_REGIME}}': meta.get('eval_regime', 'Pipeline Evaluation Cohort'),
        '{{TARGET_BED}}': meta.get('target_bed_name', 'Unspecified Target BED'),
        '{{TARGET_PROBES_COUNT}}': target_probes_fmt,
        '{{TRUTHSET_NAME}}': meta.get('truthset_name', 'Benchmark Truthset BED'),
        '{{TRUTHSET_VARIANTS_COUNT}}': truth_variants_fmt,
        '{{TRUTHSET_PROBES_COUNT}}': truth_probes_fmt,
        '{{TIMESTAMP}}': datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S UTC"),
        # Top Stage 1 single-caller baseline metrics for Total CNVs.
        '{{TOP_CALLER_NAME}}': top_s1_total[0],
        '{{TOP_CALLER_F2}}': f"{top_s1_total[1]:.4f}",
        '{{TOP_CALLER_SENSITIVITY}}': f"{top_s1_total[2]:.4f}",
        '{{TOP_CALLER_PRECISION}}': f"{top_s1_total[3]:.4f}",
        '{{TOP_CALLER_SPECIFICITY}}': f"{top_s1_total[4]:.4f}",
        '{{TOP_CALLER_FPR}}': f"{top_s1_total[5]:.4f}",
        '{{TOP_CALLER_FNR}}': f"{top_s1_total[6]:.4f}",
        # Top Stage 1 single-caller baseline metrics for Small (<10 kb) CNVs.
        '{{TOP_SMALL_CALLER}}': top_s1_small[0],
        '{{TOP_SMALL_F2}}': f"{top_s1_small[1]:.4f}",
        '{{TOP_SMALL_SENSITIVITY}}': f"{top_s1_small[2]:.4f}",
        '{{TOP_SMALL_PRECISION}}': f"{top_s1_small[3]:.4f}",
        '{{TOP_SMALL_SPECIFICITY}}': f"{top_s1_small[4]:.4f}",
        '{{TOP_SMALL_FPR}}': f"{top_s1_small[5]:.4f}",
        '{{TOP_SMALL_FNR}}': f"{top_s1_small[6]:.4f}",
        # Top Stage 1 single-caller baseline metrics for Mid-Size (10-100 kb) CNVs.
        '{{TOP_MID_CALLER}}': top_s1_mid[0],
        '{{TOP_MID_F2}}': f"{top_s1_mid[1]:.4f}",
        '{{TOP_MID_SENSITIVITY}}': f"{top_s1_mid[2]:.4f}",
        '{{TOP_MID_PRECISION}}': f"{top_s1_mid[3]:.4f}",
        '{{TOP_MID_SPECIFICITY}}': f"{top_s1_mid[4]:.4f}",
        '{{TOP_MID_FPR}}': f"{top_s1_mid[5]:.4f}",
        '{{TOP_MID_FNR}}': f"{top_s1_mid[6]:.4f}",
        # Top Stage 1 single-caller baseline metrics for Large (>=100 kb) CNVs.
        '{{TOP_LARGE_CALLER}}': top_s1_large[0],
        '{{TOP_LARGE_F2}}': f"{top_s1_large[1]:.4f}",
        '{{TOP_LARGE_SENSITIVITY}}': f"{top_s1_large[2]:.4f}",
        '{{TOP_LARGE_PRECISION}}': f"{top_s1_large[3]:.4f}",
        '{{TOP_LARGE_SPECIFICITY}}': f"{top_s1_large[4]:.4f}",
        '{{TOP_LARGE_FPR}}': f"{top_s1_large[5]:.4f}",
        '{{TOP_LARGE_FNR}}': f"{top_s1_large[6]:.4f}",
        # Headline FP probe suppression and CatBoost ML scores.
        '{{STAGE_1_FP_PROBES}}': f"{total_raw_fp:,}",
        '{{STAGE_4_FP_PROBES}}': stage_4_fp_str,
        '{{CONSENSUS_FP_REDUCTION}}': str(fp_reduc),
        '{{CATBOOST_MCC}}': catboost_mcc,
        '{{CATBOOST_F2}}': catboost_f2,
        # Stage 1 (raw), Stage 2 (filtered), and Stage 3 (normalised) per-caller tables across 4 sizes.
        '{{TABLE_1_1_STAGE_1_SMALL_CALLERS}}': t1_1,
        '{{TABLE_1_2_STAGE_1_MID_CALLERS}}': t1_2,
        '{{TABLE_1_3_STAGE_1_LARGE_CALLERS}}': t1_3,
        '{{TABLE_1_4_STAGE_1_TOTAL_CALLERS}}': t1_4,
        '{{TABLE_2_1_STAGE_2_SMALL_CALLERS}}': t2_1,
        '{{TABLE_2_2_STAGE_2_MID_CALLERS}}': t2_2,
        '{{TABLE_2_3_STAGE_2_LARGE_CALLERS}}': t2_3,
        '{{TABLE_2_4_STAGE_2_TOTAL_CALLERS}}': t2_4,
        '{{TABLE_3_1_STAGE_3_SMALL_CALLERS}}': t3_1,
        '{{TABLE_3_2_STAGE_3_MID_CALLERS}}': t3_2,
        '{{TABLE_3_3_STAGE_3_LARGE_CALLERS}}': t3_3,
        '{{TABLE_3_4_STAGE_3_TOTAL_CALLERS}}': t3_4,
        # Stage progression, concordance sweep, and combinatorial intersection/union tables.
        '{{TABLE_4_1_SMALL_STAGE_PROGRESSION}}': t4_1,
        '{{TABLE_4_2_MID_STAGE_PROGRESSION}}': t4_2,
        '{{TABLE_4_3_LARGE_STAGE_PROGRESSION}}': t4_3,
        '{{TABLE_4_4_TOTAL_STAGE_PROGRESSION}}': t4_4,
        '{{TABLE_5_1_CONCORDANCE_SMALL}}': t5_1,
        '{{TABLE_5_2_CONCORDANCE_MID}}': t5_2,
        '{{TABLE_5_3_CONCORDANCE_LARGE}}': t5_3,
        '{{TABLE_5_4_CONCORDANCE_TOTAL}}': t5_4,
        '{{TABLE_6_1_INTERSECTIONS_SMALL}}': t6_1,
        '{{TABLE_6_2_INTERSECTIONS_MID}}': t6_2,
        '{{TABLE_6_3_INTERSECTIONS_LARGE}}': t6_3,
        '{{TABLE_6_4_INTERSECTIONS_TOTAL}}': t6_4,
        '{{TABLE_7_1_UNIONS_SMALL}}': t7_1,
        '{{TABLE_7_2_UNIONS_MID}}': t7_2,
        '{{TABLE_7_3_UNIONS_LARGE}}': t7_3,
        '{{TABLE_7_4_UNIONS_TOTAL}}': t7_4,
        # Paired hypothesis test outputs (McNemar, Cochran's Q, Page's L).
        '{{TABLE_8_MCNEMAR_PAIRWISE}}': table_3_str,
        '{{COCHRAN_Q_STAT}}': str(cochran_q_stat),
        '{{COCHRAN_Q_PVAL}}': str(cochran_q_pval),
        '{{PAGE_L_STAT}}': str(page_l_stat),
        '{{PAGE_L_PVAL}}': str(page_l_pval),
        # Empirical bootstrap 95% confidence intervals for Sensitivity, Precision, Specificity, F2, MCC.
        '{{BOOT_SENS_MEAN}}': boot_dict['Sensitivity']['mean'],
        '{{BOOT_SENS_LOWER}}': boot_dict['Sensitivity']['lower'],
        '{{BOOT_SENS_UPPER}}': boot_dict['Sensitivity']['upper'],
        '{{BOOT_SENS_SE}}': boot_dict['Sensitivity']['se'],
        '{{BOOT_PREC_MEAN}}': boot_dict['Precision']['mean'],
        '{{BOOT_PREC_LOWER}}': boot_dict['Precision']['lower'],
        '{{BOOT_PREC_UPPER}}': boot_dict['Precision']['upper'],
        '{{BOOT_PREC_SE}}': boot_dict['Precision']['se'],
        '{{BOOT_SPEC_MEAN}}': boot_dict['Specificity']['mean'],
        '{{BOOT_SPEC_LOWER}}': boot_dict['Specificity']['lower'],
        '{{BOOT_SPEC_UPPER}}': boot_dict['Specificity']['upper'],
        '{{BOOT_SPEC_SE}}': boot_dict['Specificity']['se'],
        '{{BOOT_F2_MEAN}}': boot_dict['F2_Score']['mean'],
        '{{BOOT_F2_LOWER}}': boot_dict['F2_Score']['lower'],
        '{{BOOT_F2_UPPER}}': boot_dict['F2_Score']['upper'],
        '{{BOOT_F2_SE}}': boot_dict['F2_Score']['se'],
        '{{BOOT_MCC_MEAN}}': boot_dict['MCC']['mean'],
        '{{BOOT_MCC_LOWER}}': boot_dict['MCC']['lower'],
        '{{BOOT_MCC_UPPER}}': boot_dict['MCC']['upper'],
        '{{BOOT_MCC_SE}}': boot_dict['MCC']['se'],
    }

    # Substitute all placeholders into the Markdown template and write the output file.
    for k, v in replacements.items():
        content = content.replace(k, str(v))

    with open(output_path, 'w', encoding='utf-8') as f:
        f.write(content)
    print(f"Successfully rendered performance metrics report: {output_path}")


def main():
    """CLI entrypoint collecting empirical quality/performance summaries and rendering all Markdown reports."""
    args = parse_args()
    results_dir = os.path.abspath(args.results_dir)
    outdir = os.path.abspath(args.output_dir) if args.output_dir else results_dir
    staged_dir = os.path.abspath(args.staged_dir) if args.staged_dir else None
    os.makedirs(outdir, exist_ok=True)

    # Resolve default report templates relative to the repository root
    project_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    q_template = args.quality_template or os.path.join(project_root, "templates/quality_metric_report_template.md")
    p_template = args.performance_template or os.path.join(project_root, "templates/performance_metric_report_template.md")

    # Collect performance files deterministically from both staged_dir (if provided) and results_dir
    perf_file_map = {}
    search_perf_globs = []
    if staged_dir and os.path.isdir(staged_dir):
        search_perf_globs.append(os.path.join(staged_dir, "*_performance.txt"))
    search_perf_globs.append(os.path.join(results_dir, "evaluate-results/comparative/*_performance.txt"))
    search_perf_globs.append(os.path.join(results_dir, "out_EVALUATE/*_performance.txt"))
    for pattern in search_perf_globs:
        for pf in sorted(glob.glob(pattern)):
            base = os.path.basename(pf).replace('_performance.txt', '')
            if base not in perf_file_map:
                perf_file_map[base] = pf

    # Parse discovered performance files in natural numeric stage order
    perf_data = {}
    for base in sorted(perf_file_map.keys(), key=natural_stage_sort_key):
        perf_data[base] = parse_performance_file(perf_file_map[base])

    # Load Stage Quality Data deterministically (prefer staged_dir / outdir TSV, then staged txt, then results_dir)
    stages_data = {}
    tsv_candidates = []
    if staged_dir:
        tsv_candidates.append(os.path.join(staged_dir, "all_stages_quality_metrics_summary.tsv"))
    tsv_candidates.append(os.path.join(outdir, "all_stages_quality_metrics_summary.tsv"))
    tsv_candidates.append(os.path.join(results_dir, "callset_quality_assessments", "all_stages_quality_metrics_summary.tsv"))
    for tsv_path in tsv_candidates:
        if os.path.exists(tsv_path) and os.path.getsize(tsv_path) > 0:
            try:
                df = pd.read_csv(tsv_path, sep='\t')
                for _, row in df.iterrows():
                    stages_data[str(row['Stage'])] = row.to_dict()
                if stages_data:
                    break
            except Exception:
                pass

    # Fall back to parsing individual *_quality_summary.txt files when no compiled TSV exists
    if not stages_data:
        qual_globs = []
        if staged_dir and os.path.isdir(staged_dir):
            qual_globs.append(os.path.join(staged_dir, "*_quality_summary.txt"))
        qual_globs.append(os.path.join(results_dir, "callset_quality_assessments/*/*_quality_summary.txt"))
        qual_globs.append(os.path.join(results_dir, "callset_quality_assessments/*_quality_summary.txt"))
        for pattern in qual_globs:
            for summary_file in sorted(glob.glob(pattern)):
                stage_name = os.path.basename(summary_file).replace('_quality_summary.txt', '')
                if stage_name not in stages_data:
                    stages_data[stage_name] = parse_quality_summary_file(summary_file)

    # Derive empirical target_probes, sample_count, truth_variants, truth_probes without fabricated defaults
    target_probes = None
    target_bed_name = 'Unspecified Target BED'
    if args.target_bed and os.path.exists(args.target_bed):
        target_bed_name = os.path.basename(args.target_bed)
        with open(args.target_bed, 'r', encoding='utf-8', errors='replace') as tb:
            target_probes = sum(1 for l in tb if l.strip() and not l.startswith('#'))
    elif 'mosdepth' in results_dir.lower():
        target_bed_name = 'Mosdepth Consensus BED'

    # Infer evaluated cohort sample count from per-sample outputs when not explicitly provided
    sample_count = None
    cov_beds = (
        sorted(glob.glob(os.path.join(results_dir, "out_COVERAGE/*.coverage.bed")))
        or sorted(glob.glob(os.path.join(results_dir, "out_TRUVARI/*/*.intra-sample-merged*.vcf.gz")))
        or sorted(glob.glob(os.path.join(results_dir, "out_SURVIVOR/*/*.intra-sample-merged*.vcf.gz")))
    )
    if cov_beds:
        sample_count = len(cov_beds)
    else:
        sample_beds = [
            b for b in sorted(glob.glob(os.path.join(results_dir, "evaluate-results/comparative/1_raw_*_*.bed")))
            if not b.endswith("_callset.bed")
        ]
        if sample_beds:
            first_caller = sorted(
                {os.path.basename(b).split("_raw_")[1].split("_")[0] for b in sample_beds if "_raw_" in os.path.basename(b)}
            )
            if first_caller:
                sample_count = sum(1 for b in sample_beds if os.path.basename(b).startswith(f"1_raw_{first_caller[0]}_"))

    # Derive single-genome target probe count accurately without misreporting 2*N*P as P (D4-04)
    if target_probes is None and perf_data and sample_count and sample_count > 0:
        first_key = next(iter(perf_data.keys()))
        tot = perf_data[first_key]['total']
        calc_evals = tot['TP'] + tot['FN'] + tot['FP'] + tot['TN']
        if calc_evals > 0 and calc_evals % (2 * sample_count) == 0:
            target_probes = calc_evals // (2 * sample_count)

    # Label the evaluation regime clearly according to QC-gating directory tags
    if sample_count is not None:
        cohort_regime = (
            f"Certified QC-Passed Cohort (N={sample_count})"
            if ('qc-gated' in results_dir or 'qc_passed' in results_dir)
            else f"Evaluated Cohort (N={sample_count})"
        )
    else:
        cohort_regime = "Evaluated Pipeline Cohort"

    # Extract truthset variant and probe counts strictly from supplied BED and empirical confusion totals
    truth_variants = None
    truth_probes = None
    truthset_name = os.path.basename(args.truth_bed) if args.truth_bed else 'Benchmark Truthset BED'
    if args.truth_bed and os.path.exists(args.truth_bed):
        with open(args.truth_bed, 'r', encoding='utf-8', errors='replace') as tf:
            truth_variants = sum(1 for l in tf if l.strip() and not l.startswith('#'))
    if perf_data:
        first_key = next(iter(perf_data.keys()))
        tot = perf_data[first_key]['total']
        if (tot['TP'] + tot['FN']) > 0:
            truth_probes = tot['TP'] + tot['FN']

    # Assemble shared run metadata passed into all master and per-stage report renderers.
    run_name = args.run_name or os.path.basename(results_dir)
    meta = {
        'run_name': run_name,
        'cohort_regime': cohort_regime,
        'eval_regime': cohort_regime,
        'target_bed_name': target_bed_name,
        'target_intervals': target_probes,
        'target_probes': target_probes,
        'total_samples': sample_count if sample_count is not None else 'N/A',
        'truthset_name': truthset_name,
        'truth_variants': truth_variants,
        'truth_probes': truth_probes,
    }

    # 1. Render Master Comprehensive Quality & Performance Reports when templates exist.
    q_out = os.path.join(outdir, "quality_metrics_comprehensive_report.md")
    p_out = os.path.join(outdir, "performance_metrics_comprehensive_report.md")

    if os.path.exists(q_template):
        render_quality_report(results_dir, q_template, q_out, meta, stages_data)
    if os.path.exists(p_template):
        render_performance_report(results_dir, p_template, p_out, meta, perf_data)

    # 2. Render Incremental Per-Stage Reports under stage_specific_reports/.
    stage_reports_dir = os.path.join(outdir, "stage_specific_reports")
    os.makedirs(stage_reports_dir, exist_ok=True)
    render_stage_specific_reports(results_dir, stage_reports_dir, stages_data, perf_data, meta)
    print(f"Successfully generated incremental stage-specific reports in: {stage_reports_dir}")


# Invoke CLI entrypoint when executed directly.
if __name__ == '__main__':
    main()
