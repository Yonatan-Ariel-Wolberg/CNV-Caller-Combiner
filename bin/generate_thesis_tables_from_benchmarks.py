#!/usr/bin/env python3
"""
generate_thesis_tables_from_benchmarks.py

Reads genuine Dual-Track benchmark metrics from `cnv_benchmark_manifest.sqlite`
(`evaluation_grid_dual_track` view; or fallback TSV with current schema
`Thesis_Suite_Code`, `Cohort_QC_Mode`, `Caller_Type`, `Callers`, `Subset_Size`,
`Min_K`, `CNV_Type`, `Size_Stratum`) and generates dynamically calculated LaTeX
tables for:
  1. Appendix B (`appendices/table_b1_suite_a1_combos.tex` .. `table_b6_qc_impact.tex`):
     - Table B.1: Exhaustive 63 ensemble subsets for Total CNVs (Suite A1, Cohort QC Enabled)
     - Table B.2: 4-Strata Size Breakdown for Suite A1 (Small, Mid-Size, Large, Total CNVs)
     - Table B.3: Exhaustive 63 ensemble subsets for Total CNVs (Suite B1, Cohort QC Enabled)
     - Table B.4: 4-Strata Size Breakdown for Suite B1
     - Table B.5: Master Factorial Benchmark across all 12 Cohort QC Enabled suites (A1-A6, B1-B6)
                  strictly for the Optimal Quadrumvirate (CANOES,CNVkit,GATK-gCNV,ExomeDepth, k >= 2)
     - Table B.6: Systematic Comparison of Cohort QC Enabled vs Cohort QC Disabled across 4 strata
  2. Main Text Chapter 4 (`chapters/table_4_1b_caller_size_stratification.tex`):
     - Table 4.1b: Focused size-stratification benchmark table for Chapter 4

STRICT INTEGRITY GUARANTEES (CRIT-05 Remediation):
  - Always filters explicitly on `CNV_Type == 'Total CNVs'` (never leaks DEL-only `.iloc[0]` rows).
  - Never substitutes `Stage4_Intrasample_Merged` (6-caller union) under an Optimal Quadrumvirate caption.
  - Uses current `evaluation_grid_dual_track` / stratified TSV schema with zero defunct column names.
"""

import argparse
import os
import sqlite3
import sys
import numpy as np
import pandas as pd


# Resolve default benchmark database, fallback TSV, and thesis output root relative to the repo.
REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_DB = os.environ.get(
    "CNV_BENCHMARK_DB",
    os.path.join(REPO_ROOT, "data", "cnv_benchmark_manifest.sqlite"),
)
DEFAULT_TSV = os.environ.get(
    "CNV_BENCHMARK_TSV",
    os.path.join(REPO_ROOT, "data", "pipeline_results", "all_suites_combinations_stratified_metrics.tsv"),
)
DEFAULT_THESIS_DIR = os.environ.get(
    "CNV_THESIS_DIR",
    os.path.join(os.path.dirname(REPO_ROOT), "CNV-Caller-Combiner-phd-thesis"),
)

# Canonical caller strings matching evaluation_grid keys for the key benchmarked ensembles.
OPTIMAL_QUADRUMVIRATE_CALLERS = "CANOES,CNVkit,GATK-gCNV,ExomeDepth"
ALL_6_CALLERS = "CANOES,CLAMMS,XHMM,CNVkit,GATK-gCNV,ExomeDepth"
CATBOOST_CALLERS = "6-Caller Union + CatBoost (CANOES, CLAMMS, XHMM, CNVkit, GATK-gCNV, ExomeDepth)"

# Compact display abbreviations used in the 63-subset landscape Appendix B tables.
CALLER_SHORT_NAMES = {
    "CANOES": "CAN",
    "CLAMMS": "CLM",
    "XHMM": "XHM",
    "CNVkit": "CNV",
    "GATK-gCNV": "GATK",
    "ExomeDepth": "ED",
}

# Canonical ordering and LaTeX display labels for the four CNV size strata.
SIZE_STRATA_ORDER = [
    ("Small (<10 kb)", r"Small ($<10$\,kb)"),
    ("Mid-Size (10-100 kb)", r"Mid-size ($10\text{--}100$\,kb)"),
    ("Large (>=100 kb)", r"Large ($\ge 100$\,kb)"),
    ("Total CNVs", r"\textbf{Total CNVs}"),
]


def fmt_f(val, decimals=4):
    """Format a numeric metric to fixed decimal places, rendering missing values as '--'."""
    # Guard against pandas NaN or Python None before casting to float.
    if pd.isna(val) or val is None:
        return "--"
    return f"{float(val):.{decimals}f}"


def fmt_fpr(val):
    """Format False Positive Rate with 5 decimals for ultra-low (<0.0001) values and 4 otherwise."""
    # Use 5 decimal places below 1e-4 so non-zero specificity losses do not round down to 0.0000.
    if pd.isna(val) or val is None:
        return "--"
    v = float(val)
    if v < 0.0001:
        return f"{v:.5f}"
    return f"{v:.4f}"


def format_callers_display(callers_str):
    """Convert a comma-separated caller list into sorted short abbreviations joined by ' + '."""
    # Map standard 6-caller names to compact abbreviations; preserve composite labels verbatim.
    parts = [p.strip() for p in str(callers_str).split(",") if p.strip()]
    if parts and all(p in CALLER_SHORT_NAMES for p in parts):
        return " + ".join(sorted(CALLER_SHORT_NAMES[p] for p in parts))
    return str(callers_str)


def format_rule_from_k(subset_size, min_k):
    """Render a LaTeX consensus-rule label (Single, Union, Consensus, or Unanimous) from |S| and k."""
    # Classify the voting threshold into Single, Union (k>=1), Unanimous (k=|S|), or Consensus.
    sz = int(subset_size)
    k = int(min_k)
    if sz == 1:
        return r"Single ($k = 1$)"
    if k == 1:
        return r"Union ($k \ge 1$)"
    if k == sz:
        return f"Unanimous ($k = {k}$)"
    return f"Consensus ($k \\ge {k}$)"


def load_benchmark_dataframe(db_path=None, tsv_path=None):
    """Load harmonized evaluation dataframe from SQLite `evaluation_grid_dual_track` or TSV."""
    # Prefer the SQLite dual-track view when available; fall back to evaluation_grid or flat TSV.
    if db_path and os.path.exists(db_path):
        conn = sqlite3.connect(db_path)
        try:
            # Query sqlite_master to check whether the dual-track SQL view has been created.
            cur = conn.cursor()
            views = {r[0] for r in cur.execute("SELECT name FROM sqlite_master WHERE type IN ('view','table')").fetchall()}
            if "evaluation_grid_dual_track" in views:
                df = pd.read_sql_query("SELECT * FROM evaluation_grid_dual_track", conn)
            else:
                df = pd.read_sql_query("SELECT * FROM evaluation_grid", conn)
        finally:
            # Always release the SQLite connection handle even if SQL reading raises an error.
            conn.close()
    elif tsv_path and os.path.exists(tsv_path):
        # Load the flat tab-separated benchmark archive when no SQLite manifest is present.
        df = pd.read_csv(tsv_path, sep="\t")
    else:
        raise FileNotFoundError(
            f"Neither SQLite DB ({db_path}) nor stratified TSV ({tsv_path}) exists."
        )

    # Harmonize metric column names between evaluation_grid_dual_track (*_probes) and stratified TSV.
    col_aliases = {
        "Recall": ["Recall_probes", "Recall"],
        "Precision": ["Precision_probes", "Precision"],
        "F2": ["F_2_probes", "F2", "F_2", "F2_Score"],
        "MCC": ["Matthews_Correlation_Coefficient_probes", "MCC", "Matthews_Correlation_Coefficient"],
        "Specificity": ["Specificity_probes", "Specificity"],
        "FPR": ["False_Positive_Rate_probes", "FPR", "False_Positive_Rate"],
        "FNR": ["False_Negative_Rate_probes", "FNR", "False_Negative_Rate"],
    }
    # Populate canonical metric columns from the first matching probe-level alias or NaN.
    for canonical, candidates in col_aliases.items():
        if canonical not in df.columns:
            for c in candidates:
                if c in df.columns:
                    df[canonical] = df[c]
                    break
            else:
                df[canonical] = np.nan

    # Verify required schema keys are present before downstream filtering.
    required_cols = [
        "Thesis_Suite_Code", "Cohort_QC_Mode", "Caller_Type", "Callers",
        "Subset_Size", "Min_K", "CNV_Type", "Size_Stratum",
    ]
    missing = [c for c in required_cols if c not in df.columns]
    if missing:
        raise KeyError(f"Benchmark input is missing required schema columns: {missing}")

    # Enforce integer typing on subset size and minimum consensus threshold columns.
    df["Subset_Size"] = pd.to_numeric(df["Subset_Size"], errors="coerce").fillna(1).astype(int)
    df["Min_K"] = pd.to_numeric(df["Min_K"], errors="coerce").fillna(1).astype(int)
    return df


def _filter_total_cnvs(df, suite_code=None, qc_mode="Cohort QC Enabled"):
    """Slice benchmark records strictly to Total CNVs (preventing accidental DEL/DUP row leakage)."""
    # Always pin CNV_Type to 'Total CNVs' first so stratified DEL/DUP rows can never leak.
    sub = df[df["CNV_Type"] == "Total CNVs"]
    if qc_mode is not None:
        sub = sub[sub["Cohort_QC_Mode"] == qc_mode]
    if suite_code is not None:
        sub = sub[sub["Thesis_Suite_Code"] == suite_code]
    return sub


def generate_63_combo_table(df, suite_code, caption, label, qc_mode="Cohort QC Enabled"):
    """Generate exhaustive 63-subset ensemble table strictly for Total CNVs (k=1 for singles, k>=2 for multi-caller)."""
    # Restrict strictly to Total CNVs across the overall size stratum for ensemble subsets.
    sub = _filter_total_cnvs(df, suite_code=suite_code, qc_mode=qc_mode)
    sub = sub[(sub["Size_Stratum"] == "Total CNVs") & (sub["Caller_Type"] == "Ensemble")].copy()
    # Canonical 63 subsets: k=1 for single callers, k>=2 for multi-caller subsets (fallback to min available k)
    canonical_mask = ((sub["Subset_Size"] == 1) & (sub["Min_K"] == 1)) | ((sub["Subset_Size"] >= 2) & (sub["Min_K"] == 2))
    sub = sub[canonical_mask].copy()
    sub["Display_Callers"] = sub["Callers"].apply(format_callers_display)
    sub = sub.sort_values(by=["Subset_Size", "Display_Callers", "Min_K"])

    # Emit landscape longtable header with repeating column headers across page breaks.
    lines = [
        r"\begin{landscape}",
        r"\footnotesize",
        r"\setlength{\tabcolsep}{4.2pt}",
        r"\begin{longtable}{rllcccccccc}",
        f"\\caption[{caption}]{{\\textbf{{{caption}}}}} \\\\",
        f"\\label{{{label}}} \\\\",
        r"\toprule",
        r"\textbf{\#} & \textbf{Caller Combination} & \textbf{Tier} & \textbf{Rule} & \textbf{Recall} & \textbf{Precision} & \textbf{$F_2$ Score} & \textbf{MCC} & \textbf{Specificity} & \textbf{FPR} & \textbf{FNR} \\",
        r"\midrule",
        r"\endfirsthead",
        f"\\multicolumn{{11}}{{c}}{{\\textit{{Table \\ref{{{label}}} Continued: {caption}}}}} \\\\",
        r"\toprule",
        r"\textbf{\#} & \textbf{Caller Combination} & \textbf{Tier} & \textbf{Rule} & \textbf{Recall} & \textbf{Precision} & \textbf{$F_2$ Score} & \textbf{MCC} & \textbf{Specificity} & \textbf{FPR} & \textbf{FNR} \\",
        r"\midrule",
        r"\endhead",
        r"\midrule",
        r"\multicolumn{11}{r}{\textit{Continued on next page\dots}} \\",
        r"\bottomrule",
        r"\endfoot",
        r"\bottomrule",
        r"\endlastfoot",
    ]

    # Render each subset row and highlight the Optimal Quadrumvirate (k >= 2) in bold tinted style.
    for row_num, (_, r) in enumerate(sub.iterrows(), start=1):
        c_name = r["Display_Callers"]
        sz = int(r["Subset_Size"])
        tier_str = f"{sz}-Caller"
        rule_str = format_rule_from_k(sz, r["Min_K"])
        # Format diagnostic rates to canonical dissertation precision (FNR to 3 dp, FPR adaptive).
        rec = fmt_f(r["Recall"])
        prec = fmt_f(r["Precision"])
        f2 = fmt_f(r["F2"])
        mcc = fmt_f(r["MCC"])
        spec = fmt_f(r["Specificity"])
        fpr = fmt_fpr(r["FPR"])
        fnr = fmt_f(r["FNR"], 3)

        # Apply shaded row highlight exclusively to the primary Optimal Quadrumvirate (k>=2) row.
        is_quad = (r["Callers"] == OPTIMAL_QUADRUMVIRATE_CALLERS and int(r["Min_K"]) == 2)
        if is_quad:
            row_str = f"\\rowcolor{{processfill}} {row_num} & \\textbf{{{c_name}}} & \\textbf{{{tier_str}}} & \\textbf{{{rule_str}}} & \\textbf{{{rec}}} & \\textbf{{{prec}}} & \\textbf{{{f2}}} & \\textbf{{{mcc}}} & \\textbf{{{spec}}} & \\textbf{{{fpr}}} & \\textbf{{{fnr}}} \\\\"
        else:
            row_str = f"{row_num} & {c_name} & {tier_str} & {rule_str} & {rec} & {prec} & {f2} & {mcc} & {spec} & {fpr} & {fnr} \\\\"
        lines.append(row_str)

    # Close the landscape longtable environment and join all lines cleanly.
    lines.append(r"\end{longtable}")
    lines.append(r"\end{landscape}")
    return "\n".join(lines)


def generate_stratified_breakdown_table(df, suite_code, caption, label, qc_mode="Cohort QC Enabled"):
    """Generate a 4-stratum size breakdown LaTeX longtable for key callers, ensembles, DRAGEN, and CatBoost."""
    # Curated roster of single callers, high-performing consensus subsets, DRAGEN, and CatBoost.
    key_entities = [
        ("CANOES", 1, "CANOES (Single, $k=1$)"),
        ("CLAMMS", 1, "CLAMMS (Single, $k=1$)"),
        ("CNVkit", 1, "CNVkit (Single, $k=1$)"),
        ("ExomeDepth", 1, "ExomeDepth (Single, $k=1$)"),
        ("GATK-gCNV", 1, "GATK-gCNV (Single, $k=1$)"),
        ("XHMM", 1, "XHMM (Single, $k=1$)"),
        ("CANOES,ExomeDepth", 2, "CAN + ED ($k \\ge 2$)"),
        ("GATK-gCNV,ExomeDepth", 2, "ED + GATK ($k \\ge 2$)"),
        ("CANOES,CNVkit,ExomeDepth", 2, "CAN + CNV + ED ($k \\ge 2$)"),
        ("CANOES,GATK-gCNV,ExomeDepth", 2, "CAN + ED + GATK ($k \\ge 2$)"),
        ("CNVkit,GATK-gCNV,ExomeDepth", 2, "CNV + ED + GATK ($k \\ge 2$)"),
        (OPTIMAL_QUADRUMVIRATE_CALLERS, 2, "Optimal Quadrumvirate ($k \\ge 2$)"),
        (ALL_6_CALLERS, 1, "6-Caller Union ($k \\ge 1$)"),
        (ALL_6_CALLERS, 2, "6-Caller Consensus ($k \\ge 2$)"),
        (ALL_6_CALLERS, 6, "6-Caller Unanimous ($k = 6$)"),
        ("DRAGEN Germline Enrichment", 1, "DRAGEN Germline Enrichment"),
        (CATBOOST_CALLERS, 1, "6-Caller Union + CatBoost ML"),
    ]

    # Emit landscape longtable preamble with multi-page continuation headers.
    lines = [
        r"\begin{landscape}",
        r"\small",
        r"\setlength{\tabcolsep}{3.8pt}",
        r"\begin{longtable}{llccccccc}",
        f"\\caption[{caption}]{{\\textbf{{{caption}}}}} \\\\",
        f"\\label{{{label}}} \\\\",
        r"\toprule",
        r"\textbf{Callset / Configuration} & \textbf{CNV Size Stratum} & \textbf{Recall} & \textbf{Precision} & \textbf{$F_2$ Score} & \textbf{MCC} & \textbf{Specificity} & \textbf{FPR} & \textbf{FNR} \\",
        r"\midrule",
        r"\endfirsthead",
        f"\\multicolumn{{9}}{{c}}{{\\textit{{Table \\ref{{{label}}} Continued: {caption}}}}} \\\\",
        r"\toprule",
        r"\textbf{Callset / Configuration} & \textbf{CNV Size Stratum} & \textbf{Recall} & \textbf{Precision} & \textbf{$F_2$ Score} & \textbf{MCC} & \textbf{Specificity} & \textbf{FPR} & \textbf{FNR} \\",
        r"\midrule",
        r"\endhead",
        r"\midrule",
        r"\multicolumn{9}{r}{\textit{Continued on next page\dots}} \\",
        r"\bottomrule",
        r"\endfoot",
        r"\bottomrule",
        r"\endlastfoot",
    ]

    # Slice the requested suite once before iterating over the curated entity list.
    suite_df = _filter_total_cnvs(df, suite_code=suite_code, qc_mode=qc_mode)

    # Emit four size-stratum rows per calling configuration, highlighting Quadrumvirate and CatBoost.
    for callers_key, min_k, display_name in key_entities:
        ent_rows = suite_df[(suite_df["Callers"] == callers_key) & (suite_df["Min_K"] == min_k)]
        if ent_rows.empty:
            continue
        # Highlight key doctoral ensemble milestones visually across all four strata.
        is_highlight = (callers_key == OPTIMAL_QUADRUMVIRATE_CALLERS and min_k == 2) or ("CatBoost" in display_name)
        emitted_any = False
        for idx, (sz_key, sz_latex) in enumerate(SIZE_STRATA_ORDER):
            r_sz = ent_rows[ent_rows["Size_Stratum"] == sz_key]
            if r_sz.empty:
                continue
            r = r_sz.iloc[0]
            # Print the configuration label only on its first emitted size stratum to reduce clutter.
            ent_label = f"\\textbf{{{display_name}}}" if not emitted_any else ""
            emitted_any = True
            row_body = (
                f"{ent_label} & {sz_latex} & {fmt_f(r['Recall'])} & {fmt_f(r['Precision'])} & "
                f"{fmt_f(r['F2'])} & {fmt_f(r['MCC'])} & {fmt_f(r['Specificity'])} & "
                f"{fmt_fpr(r['FPR'])} & {fmt_f(r['FNR'], 3)} \\\\"
            )
            lines.append((r"\rowcolor{processfill} " + row_body) if is_highlight else row_body)
        # Separate consecutive calling strategies with a horizontal midrule.
        if emitted_any:
            lines.append(r"\midrule")

    lines.append(r"\end{longtable}")
    lines.append(r"\end{landscape}")
    return "\n".join(lines)


def generate_12_suites_comparison_table(df, caption, label, qc_mode="Cohort QC Enabled"):
    """Strictly evaluates the Optimal Quadrumvirate (CANOES,CNVkit,GATK-gCNV,ExomeDepth; k>=2) on Total CNVs across all 12 suites."""
    # Ordered list of all 12 factorial benchmark suites (A1-A6 Control BED, B1-B6 Mosdepth BED).
    qc_suites = [
        ("A1: Ctrl + Balanced + Truvari", "Suite A1"),
        ("A2: Ctrl + Balanced + SURVIVOR", "Suite A2"),
        ("A3: Ctrl + MaxSens + Truvari", "Suite A3"),
        ("A4: Ctrl + MaxSens + SURVIVOR", "Suite A4"),
        ("A5: Ctrl + HighPrec + Truvari", "Suite A5"),
        ("A6: Ctrl + HighPrec + SURVIVOR", "Suite A6"),
        ("B1: Mosdepth + Balanced + Truvari", "Suite B1"),
        ("B2: Mosdepth + Balanced + SURVIVOR", "Suite B2"),
        ("B3: Mosdepth + MaxSens + Truvari", "Suite B3"),
        ("B4: Mosdepth + MaxSens + SURVIVOR", "Suite B4"),
        ("B5: Mosdepth + HighPrec + Truvari", "Suite B5"),
        ("B6: Mosdepth + HighPrec + SURVIVOR", "Suite B6"),
    ]

    # Build landscape longtable header covering all 12 suites across 4 size strata.
    lines = [
        r"\begin{landscape}",
        r"\small",
        r"\setlength{\tabcolsep}{4pt}",
        r"\begin{longtable}{llccccccc}",
        f"\\caption[{caption}]{{\\textbf{{{caption}}}}} \\\\",
        f"\\label{{{label}}} \\\\",
        r"\toprule",
        r"\textbf{Benchmarking Suite} & \textbf{CNV Size Stratum} & \textbf{Recall} & \textbf{Precision} & \textbf{$F_2$ Score} & \textbf{MCC} & \textbf{Specificity} & \textbf{FPR} & \textbf{FNR} \\",
        r"\midrule",
        r"\endfirsthead",
        f"\\multicolumn{{9}}{{c}}{{\\textit{{Table \\ref{{{label}}} Continued}}}} \\\\",
        r"\toprule",
        r"\textbf{Benchmarking Suite} & \textbf{CNV Size Stratum} & \textbf{Recall} & \textbf{Precision} & \textbf{$F_2$ Score} & \textbf{MCC} & \textbf{Specificity} & \textbf{FPR} & \textbf{FNR} \\",
        r"\midrule",
        r"\endhead",
        r"\midrule",
        r"\multicolumn{9}{r}{\textit{Continued on next page\dots}} \\",
        r"\bottomrule",
        r"\endfoot",
        r"\bottomrule",
        r"\endlastfoot",
    ]

    # Filter strictly to the Optimal Quadrumvirate (k >= 2) on Total CNVs for apples-to-apples suite comparison.
    base = _filter_total_cnvs(df, qc_mode=qc_mode)
    base_quad = base[(base["Callers"] == OPTIMAL_QUADRUMVIRATE_CALLERS) & (base["Min_K"] == 2)]

    # Emit one 4-row size-stratum block per benchmark suite present in the database.
    for label_txt, s_code in qc_suites:
        quad_df = base_quad[base_quad["Thesis_Suite_Code"] == s_code]
        if quad_df.empty:
            continue
        emitted = False
        for sz_key, sz_latex in SIZE_STRATA_ORDER:
            r_sz = quad_df[quad_df["Size_Stratum"] == sz_key]
            if r_sz.empty:
                continue
            r = r_sz.iloc[0]
            # Suppress repeated suite names on rows 2-4 of each suite block.
            suite_lbl = f"\\textbf{{{label_txt}}}" if not emitted else ""
            emitted = True
            lines.append(
                f"{suite_lbl} & {sz_latex} & {fmt_f(r['Recall'])} & {fmt_f(r['Precision'])} & "
                f"{fmt_f(r['F2'])} & {fmt_f(r['MCC'])} & {fmt_f(r['Specificity'])} & "
                f"{fmt_fpr(r['FPR'])} & {fmt_f(r['FNR'], 3)} \\\\"
            )
        # Close each suite block with a visual rule before the next suite.
        if emitted:
            lines.append(r"\midrule")

    lines.append(r"\end{longtable}")
    lines.append(r"\end{landscape}")
    return "\n".join(lines)


def generate_qc_impact_table(df, caption, label):
    """Generate a paired Cohort QC Enabled vs Cohort QC Disabled LaTeX comparison table across balanced suites."""
    # Compare Balanced Truvari and SURVIVOR suites across both Control and Mosdepth target beds.
    pairs = [
        ("Suite A1: Control Balanced Truvari", "Suite A1"),
        ("Suite A2: Control Balanced SURVIVOR", "Suite A2"),
        ("Suite B1: Mosdepth Balanced Truvari", "Suite B1"),
        ("Suite B2: Mosdepth Balanced SURVIVOR", "Suite B2"),
    ]

    lines = [
        r"\begin{landscape}",
        r"\small",
        r"\setlength{\tabcolsep}{3.8pt}",
        r"\begin{longtable}{lllccccccc}",
        f"\\caption[{caption}]{{\\textbf{{{caption}}}}} \\\\",
        f"\\label{{{label}}} \\\\",
        r"\toprule",
        r"\textbf{Suite Pair} & \textbf{QC Status} & \textbf{CNV Stratum} & \textbf{Recall} & \textbf{Precision} & \textbf{$F_2$ Score} & \textbf{MCC} & \textbf{Specificity} & \textbf{FPR} & \textbf{FNR} \\",
        r"\midrule",
        r"\endfirsthead",
        f"\\multicolumn{{10}}{{c}}{{\\textit{{Table \\ref{{{label}}} Continued}}}} \\\\",
        r"\toprule",
        r"\textbf{Suite Pair} & \textbf{QC Status} & \textbf{CNV Stratum} & \textbf{Recall} & \textbf{Precision} & \textbf{$F_2$ Score} & \textbf{MCC} & \textbf{Specificity} & \textbf{FPR} & \textbf{FNR} \\",
        r"\midrule",
        r"\endhead",
        r"\midrule",
        r"\multicolumn{10}{r}{\textit{Continued on next page\dots}} \\",
        r"\bottomrule",
        r"\endfoot",
        r"\bottomrule",
        r"\endlastfoot",
    ]

    # Retain all QC regimes initially so Enabled and Disabled rows can be paired side-by-side.
    base = _filter_total_cnvs(df, qc_mode=None)
    quad_all = base[(base["Callers"] == OPTIMAL_QUADRUMVIRATE_CALLERS) & (base["Min_K"] == 2)]

    # Pair Cohort QC Enabled (N=63) against Cohort QC Disabled (N=90) for each balanced suite.
    for pair_lbl, s_code in pairs:
        q_df = quad_all[(quad_all["Thesis_Suite_Code"] == s_code) & (quad_all["Cohort_QC_Mode"] == "Cohort QC Enabled")]
        noq_df = quad_all[(quad_all["Thesis_Suite_Code"] == s_code) & (quad_all["Cohort_QC_Mode"] == "Cohort QC Disabled")]
        if q_df.empty or noq_df.empty:
            continue
        emitted = False
        # Emit matched QC Enabled / QC Disabled rows separated by a partial rule for each size stratum.
        for sz_key, sz_latex in SIZE_STRATA_ORDER:
            rq_s = q_df[q_df["Size_Stratum"] == sz_key]
            rno_s = noq_df[noq_df["Size_Stratum"] == sz_key]
            if rq_s.empty or rno_s.empty:
                continue
            rq, rno = rq_s.iloc[0], rno_s.iloc[0]
            p_lbl = f"\\textbf{{{pair_lbl}}}" if not emitted else ""
            emitted = True
            # Row 1: QC-gated cohort (N=63); Row 2: ungated full cohort (N=90).
            lines.append(
                f"{p_lbl} & QC Enabled ($N=63$) & {sz_latex} & {fmt_f(rq['Recall'])} & {fmt_f(rq['Precision'])} & "
                f"{fmt_f(rq['F2'])} & {fmt_f(rq['MCC'])} & {fmt_f(rq['Specificity'])} & {fmt_fpr(rq['FPR'])} & {fmt_f(rq['FNR'], 3)} \\\\"
            )
            lines.append(
                f" & QC Disabled ($N=90$) & {sz_latex} & {fmt_f(rno['Recall'])} & {fmt_f(rno['Precision'])} & "
                f"{fmt_f(rno['F2'])} & {fmt_f(rno['MCC'])} & {fmt_f(rno['Specificity'])} & {fmt_fpr(rno['FPR'])} & {fmt_f(rno['FNR'], 3)} \\\\"
            )
            lines.append(r"\cline{2-10}")
        if emitted:
            lines.append(r"\midrule")

    # Finish the paired QC impact landscape table.
    lines.append(r"\end{longtable}")
    lines.append(r"\end{landscape}")
    return "\n".join(lines)


def generate_ch4_summary_table(df, suite_code="Suite A1", qc_mode="Cohort QC Enabled"):
    """Generate the compact portrait Chapter 4 size-stratification summary table (Table 4.1b)."""
    # Restrict to Total CNVs under Suite A1 (Control BED, Balanced, Truvari, QC Enabled).
    sub = _filter_total_cnvs(df, suite_code=suite_code, qc_mode=qc_mode)
    # Pair each single caller with its statistical modelling paradigm alongside the key ensembles.
    entities = [
        ("CANOES", 1, "CANOES (Negative Binomial HMM)"),
        ("CLAMMS", 1, "CLAMMS (Gaussian Lattice Mixture)"),
        ("CNVkit", 1, "CNVkit (CBS + Antitarget)"),
        ("ExomeDepth", 1, "ExomeDepth (Beta-Binomial)"),
        ("GATK-gCNV", 1, "GATK-gCNV (Hierarchical Bayes)"),
        ("XHMM", 1, "XHMM (PCA SVD + HMM)"),
        (OPTIMAL_QUADRUMVIRATE_CALLERS, 2, "Optimal Quadrumvirate ($k \\ge 2$)"),
        (ALL_6_CALLERS, 1, "6-Caller Union ($k \\ge 1$)"),
    ]

    # Build compact portrait tabularx header omitting redundant Specificity to fit page width.
    lines = [
        r"\begin{table}[htbp]",
        r"\centering",
        r"\small",
        r"\setlength{\tabcolsep}{3.6pt}",
        r"\caption[Size-stratified diagnostic performance across callers and ensembles.]{\textbf{Size-stratified diagnostic performance across single callers, the Optimal Local Quadrumvirate, and the 6-Caller Union (Total CNVs).} Evaluated across certified benchmark truthset variants in the QC-passed cohort ($N = 63$) categorized into focal Small ($<10$\,kb), Mid-size ($10\text{--}100$\,kb), Large ($\ge 100$\,kb), and Total events.}",
        r"\label{tab:caller_size_stratification_ch4}",
        r"\begin{tabularx}{\textwidth}{>{\raggedright\arraybackslash}p{4.2cm} >{\centering\arraybackslash}p{2.2cm} *{6}{>{\centering\arraybackslash}X}}",
        r"\toprule",
        r"\textbf{Calling Strategy} & \textbf{CNV Size Stratum} & \textbf{Recall} & \textbf{Precision} & \textbf{$F_2$ Score} & \textbf{MCC} & \textbf{FPR} & \textbf{FNR} \\",
        r"\midrule",
    ]

    # Populate each entity across the four size strata and highlight Quadrumvirate/CatBoost rows.
    for callers_key, min_k, dname in entities:
        ent_rows = sub[(sub["Callers"] == callers_key) & (sub["Min_K"] == min_k)]
        if ent_rows.empty:
            continue
        is_highlight = ("Quadrumvirate" in dname) or ("CatBoost" in dname)
        emitted = False
        for sz_key, sz_latex in SIZE_STRATA_ORDER:
            r_sz = ent_rows[ent_rows["Size_Stratum"] == sz_key]
            if r_sz.empty:
                continue
            r = r_sz.iloc[0]
            # Print strategy label only once per 4-row block for clean visual grouping.
            lbl = f"\\textbf{{{dname}}}" if not emitted else ""
            emitted = True
            row_body = (
                f"{lbl} & {sz_latex} & {fmt_f(r['Recall'])} & {fmt_f(r['Precision'])} & "
                f"{fmt_f(r['F2'])} & {fmt_f(r['MCC'])} & {fmt_fpr(r['FPR'])} & {fmt_f(r['FNR'], 3)} \\\\"
            )
            lines.append((r"\rowcolor{processfill} " + row_body) if is_highlight else row_body)
        if emitted:
            lines.append(r"\midrule")

    # Close the portrait tabularx table environment.
    lines.append(r"\bottomrule")
    lines.append(r"\end{tabularx}")
    lines.append(r"\end{table}")
    return "\n".join(lines)


def parse_args():
    """Parse CLI paths for the benchmark database/TSV and target thesis directory."""
    # Allow overriding default SQLite manifest, fallback TSV, and thesis output tree via CLI.
    p = argparse.ArgumentParser(description="Generate thesis LaTeX tables from dual-track benchmark manifest.")
    p.add_argument("--input-db", default=DEFAULT_DB, help="Path to cnv_benchmark_manifest.sqlite (preferred).")
    p.add_argument("--input-tsv", default=DEFAULT_TSV, help="Fallback path to stratified metrics TSV.")
    p.add_argument("--thesis-dir", default=DEFAULT_THESIS_DIR, help="Root thesis directory for appendices/ & chapters/ outputs.")
    return p.parse_args()


def main():
    """Load dual-track benchmark metrics and write all seven Appendix B and Chapter 4 LaTeX tables."""
    # Load unified benchmark records from SQLite (or TSV fallback).
    args = parse_args()
    df = load_benchmark_dataframe(db_path=args.input_db, tsv_path=args.input_tsv)
    print(f"Loaded {len(df):,} dual-track benchmark records.")

    # Generate Appendix B tables (B.1–B.6) and the Chapter 4 size-stratification summary table.
    # Table B.1 & B.2 cover Suite A1 (Control BED); Table B.3 & B.4 cover Suite B1 (Mosdepth BED).
    t_b1 = generate_63_combo_table(
        df, "Suite A1",
        caption="Diagnostic performance metrics across all 63 local CNV caller combinations for Total CNVs under Suite A1 (Control Capture BED, Balanced Filter Profile, Truvari Merger, Cohort QC Enabled).",
        label="tab:caller_combinations_63_benchmarks",
    )
    t_b2 = generate_stratified_breakdown_table(
        df, "Suite A1",
        caption="Size-stratified diagnostic performance breakdown across 4 CNV categories (Small <10 kb, Mid-size 10-100 kb, Large >=100 kb, and Total CNVs) for Suite A1.",
        label="tab:suite_a1_stratified_breakdown",
    )
    t_b3 = generate_63_combo_table(
        df, "Suite B1",
        caption="Diagnostic performance metrics across all 63 local CNV caller combinations for Total CNVs under Suite B1 (Mosdepth Consensus Target BED, Balanced Filter Profile, Truvari Merger, Cohort QC Enabled).",
        label="tab:caller_combinations_mosdepth_benchmarks",
    )
    t_b4 = generate_stratified_breakdown_table(
        df, "Suite B1",
        caption="Size-stratified diagnostic performance breakdown across 4 CNV categories for Suite B1 (Mosdepth Consensus Target BED).",
        label="tab:suite_b1_stratified_breakdown",
    )
    # Table B.5 compares all 12 factorial suites; Table B.6 quantifies Cohort QC gating impact.
    t_b5 = generate_12_suites_comparison_table(
        df,
        caption="Master factorial performance comparison across all 12 Cohort QC-Enabled suites (Suites A1-A6 and B1-B6) across 4 CNV size strata for the Optimal Quadrumvirate (CANOES, CNVkit, GATK-gCNV, ExomeDepth; k >= 2; Total CNVs).",
        label="tab:master_12_suites_stratified_comparison",
    )
    t_b6 = generate_qc_impact_table(
        df,
        caption="Empirical impact of Cohort Quality Control gating: Systematic comparison of Cohort QC Enabled (N=63) vs. Cohort QC Disabled (N=90) across 4 CNV size strata for the Optimal Quadrumvirate (Total CNVs).",
        label="tab:cohort_qc_impact_stratified_comparison",
    )
    # Table 4.1b provides the focused portrait stratification table for Chapter 4.
    t_ch4 = generate_ch4_summary_table(df)

    # Ensure destination thesis subdirectories exist before writing generated .tex files.
    out_app_dir = os.path.join(args.thesis_dir, "appendices")
    out_ch_dir = os.path.join(args.thesis_dir, "chapters")
    os.makedirs(out_app_dir, exist_ok=True)
    os.makedirs(out_ch_dir, exist_ok=True)

    # Map each generated LaTeX string to its canonical thesis filename and write UTF-8 outputs.
    outputs = {
        os.path.join(out_app_dir, "table_b1_suite_a1_combos.tex"): t_b1,
        os.path.join(out_app_dir, "table_b2_suite_a1_stratified.tex"): t_b2,
        os.path.join(out_app_dir, "table_b3_suite_b1_combos.tex"): t_b3,
        os.path.join(out_app_dir, "table_b4_suite_b1_stratified.tex"): t_b4,
        os.path.join(out_app_dir, "table_b5_12_suites_comparison.tex"): t_b5,
        os.path.join(out_app_dir, "table_b6_qc_impact.tex"): t_b6,
        os.path.join(out_ch_dir, "table_4_1b_caller_size_stratification.tex"): t_ch4,
    }
    for path, content in outputs.items():
        with open(path, "w", encoding="utf-8") as f:
            f.write(content + "\n")

    print("All LaTeX tables generated and saved successfully!")


# Execute CLI entrypoint when run directly.
if __name__ == "__main__":
    main()
