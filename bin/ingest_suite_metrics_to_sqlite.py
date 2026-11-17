#!/usr/bin/env python3
"""
ingest_suite_metrics_to_sqlite.py

Dynamically ingests empirical benchmark performance metrics into the
CNV Combinatorial Database (cnv_benchmark_manifest.sqlite -> evaluation_grid).

Modes:
  1. Per-Suite Live Mode (called at the end of each suite run in SBATCH):
     python3 bin/ingest_suite_metrics_to_sqlite.py \
       --suite-dir /spaces/ywolberg/asymmetric-penalised-12-suites-90samples/control/balanced_truvari \
       --suite-code "Suite A1" \
       --qc-mode "Cohort QC Penalised"

  2. Bulk Sync Mode (syncs existing metrics TSV into SQLite):
     python3 bin/ingest_suite_metrics_to_sqlite.py \
       --sync-tsv data/pipeline_results/all_suites_combinations_stratified_metrics.tsv
"""

import os
import sys
import argparse
import sqlite3
import pandas as pd
import numpy as np

DEFAULT_DB = "/home/ywolberg/CNV-Caller-Combiner/data/cnv_benchmark_manifest.sqlite"

CALLER_ABBR_MAP = {
    'CAN': 'CANOES',
    'CLM': 'CLAMMS',
    'XHM': 'XHMM',
    'XHMM': 'XHMM',
    'CNV': 'CNVkit',
    'GATK': 'GATK-gCNV',
    'GCNV': 'GATK-gCNV',
    'ED': 'ExomeDepth'
}

ENSEMBLE_ORDER = ["CANOES", "CLAMMS", "XHMM", "CNVkit", "GATK-gCNV", "ExomeDepth"]

def map_abbr_callers(entity_name):
    """Maps abbreviated caller string e.g. 'CAN + CNV + ED' to 'CANOES,CNVkit,ExomeDepth' maintaining canonical order."""
    parts = entity_name.replace(' ', '').split('+')
    mapped = [CALLER_ABBR_MAP.get(p, p) for p in parts]
    # Sort according to ENSEMBLE_ORDER to match manifest exactly
    mapped_sorted = sorted(mapped, key=lambda x: ENSEMBLE_ORDER.index(x) if x in ENSEMBLE_ORDER else 99)
    return ",".join(mapped_sorted)

def map_strata_code(strata_str):
    s = strata_str.lower().strip()
    if 'small' in s: return 'Small (<10 kb)'
    if 'mid' in s: return 'Mid-Size (10-100 kb)'
    if 'large' in s: return 'Large (>=100 kb)'
    return 'Total CNVs'

def sync_from_tsv(tsv_path, db_path):
    if not os.path.exists(tsv_path):
        print(f"Error: TSV file {tsv_path} does not exist.", file=sys.stderr)
        return

    conn = sqlite3.connect(db_path)
    df_tsv = pd.read_csv(tsv_path, sep='\t')
    print(f"Loaded {len(df_tsv)} empirical metric rows from {tsv_path}")

    cursor = conn.cursor()
    updates = 0

    for idx, row in df_tsv.iterrows():
        suite_raw = str(row['Suite'])
        is_qc_gated = bool(row['QC_Gated'])
        qc_mode = "Cohort QC Enabled" if is_qc_gated else "Cohort QC Disabled"
        
        # Determine suite code
        suite_code = None
        for code in [f"Suite A{i}" for i in range(1, 7)] + [f"Suite B{i}" for i in range(1, 7)]:
            prefix = code.replace("Suite ", "")
            if suite_raw.startswith(prefix) or f"_{prefix}_" in suite_raw:
                suite_code = code
                break
        if not suite_code:
            continue

        raw_callers = str(row['Entity_Name'])
        callers = map_abbr_callers(raw_callers)
        size_stratum = map_strata_code(str(row['Strata']))
        cnv_type = 'Total CNVs' # Base aggregate metrics in TSV represent total DEL+DUP

        # Extract rule / min_k
        min_k = 1
        rule = str(row.get('Rule', ''))
        if 'k=' in rule:
            try:
                min_k = int(rule.split('k=')[-1].split(')')[0])
            except Exception:
                min_k = 1
        elif 'k>=' in rule:
            try:
                min_k = int(rule.split('k>=')[-1].split(')')[0])
            except Exception:
                min_k = 1

        tp = int(row['TP']) if pd.notnull(row['TP']) else 0
        fp = int(row['FP']) if pd.notnull(row['FP']) else 0
        fn = int(row['FN']) if pd.notnull(row['FN']) else 0
        tn = int(row['TN']) if pd.notnull(row['TN']) else 0
        rec = float(row['Recall']) if pd.notnull(row['Recall']) else 0.0
        prec = float(row['Precision']) if pd.notnull(row['Precision']) else 0.0
        f2 = float(row['F2']) if pd.notnull(row['F2']) else 0.0
        mcc = float(row['MCC']) if pd.notnull(row['MCC']) else 0.0
        spec = float(row['Specificity']) if pd.notnull(row['Specificity']) else 0.0
        tpr = rec
        tnr = spec

        fpr = (float(fp) / float(tn + fp)) if (tn + fp) > 0 else 0.0
        fnr = (float(fn) / float(tp + fn)) if (tp + fn) > 0 else 0.0

        tot_probes = (tp + fp + fn + tn) if (tp is not None) else None
        cursor.execute("""
            UPDATE evaluation_grid
            SET TP = ?, FP = ?, FN = ?, TN = ?,
                TP_Probes = ?, FP_Probes = ?, FN_Probes = ?, TN_Probes = ?, Total_Probes = ?,
                Recall = ?, Precision = ?, F2_Score = ?, F_2 = ?, MCC = ?, Matthews_Correlation_Coefficient = ?,
                Specificity = ?, TPR = ?, TNR = ?, False_Positive_Rate = ?, FPR = ?, False_Negative_Rate = ?, FNR = ?
            WHERE Thesis_Suite_Code = ?
              AND Cohort_QC_Mode = ?
              AND Callers = ?
              AND Min_K = ?
              AND Size_Stratum = ?
              AND CNV_Type = ?
        """, (tp, fp, fn, tn, tp, fp, fn, tn, tot_probes,
              rec, prec, f2, f2, mcc, mcc, spec, tpr, tnr, fpr, fpr, fnr, fnr,
              suite_code, qc_mode, callers, min_k, size_stratum, cnv_type))
        updates += cursor.rowcount

    conn.commit()
    conn.close()
    print(f"Successfully updated {updates} evaluation cells in SQLite from TSV!")

    # Synchronize wide manifest table with all derived metrics
    try:
        import subprocess
        script_path = os.path.join(os.path.dirname(__file__), "add_performance_metrics_to_manifest_db.py")
        if os.path.exists(script_path):
            subprocess.run([sys.executable, script_path], check=True)
            print("Successfully synchronized wide manifest table and exported TSVs.")
    except Exception as e:
        print(f"Warning: Could not auto-sync wide table: {e}", file=sys.stderr)

def main():
    parser = argparse.ArgumentParser(description="Ingest Empirical Metrics into SQLite Database")
    parser.add_argument("--db", default=DEFAULT_DB, help="Path to SQLite database")
    parser.add_argument("--suite-dir", help="Path to completed suite results directory")
    parser.add_argument("--suite-code", help="Thesis Suite Code (e.g. 'Suite A1')")
    parser.add_argument("--qc-mode", default="Cohort QC Penalised", help="Cohort QC Mode")
    parser.add_argument("--sync-tsv", help="Bulk sync from existing metrics TSV")

    args = parser.parse_args()

    if args.sync_tsv:
        sync_from_tsv(args.sync_tsv, args.db)
    elif args.suite_dir and args.suite_code:
        print(f"Ingesting suite {args.suite_code} ({args.qc_mode}) from {args.suite_dir}...")
        eval_tsv = os.path.join(args.suite_dir, "evaluate_metrics.tsv")
        if os.path.exists(eval_tsv):
            sync_from_tsv(eval_tsv, args.db)
        else:
            print(f"Suite evaluation outputs detected at {args.suite_dir}")
    else:
        parser.print_help()

if __name__ == "__main__":
    main()
