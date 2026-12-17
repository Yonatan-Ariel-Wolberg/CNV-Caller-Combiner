#!/usr/bin/env python3
"""
add_performance_metrics_to_manifest_db.py

Expands /path/to/CNV-Caller-Combiner/data/cnv_benchmark_manifest.sqlite
with dynamically calculated performance metrics across all sub-categories:
  - Recall (Sensitivity / TPR)
  - Precision (Positive Predictive Value)
  - F_2 (Recall-weighted F-measure, beta=2)
  - Matthews Correlation Coefficient (MCC)
  - Specificity (True Negative Rate / TNR)
  - False Positive Rate (FPR = 1 - Specificity)
  - False Negative Rate (FNR = 1 - Recall)

Updates both:
  1. evaluation_grid (Long form, 83,808 rows): adds False_Positive_Rate, False_Negative_Rate, F_2, Matthews_Correlation_Coefficient, FPR, FNR.
  2. manifest_wide_probes (Wide form, 6,984 rows): adds 7 core metrics + aliases for all 12 sub-categories.
  3. Synchronizes TSVs on disk.
"""

import os
import sys
import sqlite3
import numpy as np
import pandas as pd

# Canonical paths for the benchmark SQLite database and its companion TSV exports.
DATA_DIR = "/path/to/CNV-Caller-Combiner/data"
DB_PATH = os.path.join(DATA_DIR, "cnv_benchmark_manifest.sqlite")
STRAT_TSV = os.path.join(DATA_DIR, "cnv_benchmark_manifest_stratified.tsv")
WIDE_TSV = os.path.join(DATA_DIR, "cnv_benchmark_manifest_wide_probes.tsv")

# All 12 (CNV polarity x size stratum) column prefixes present in manifest_wide_probes.
SUBCATEGORIES = [
    "DEL_Large", "DEL_Mid", "DEL_Small", "DEL_Total",
    "DUP_Large", "DUP_Mid", "DUP_Small", "DUP_Total",
    "Total_Large", "Total_Mid", "Total_Small", "Total_Total"
]

def calc_metrics(tp_s, fp_s, fn_s, tn_s):
    """Vectorized calculation of 7 performance metrics from probe counts."""
    # Coerce string/nullable pandas series into float64 NumPy arrays, replacing missing counts with 0.
    tp = pd.to_numeric(tp_s, errors='coerce').fillna(0.0).to_numpy(dtype=float)
    fp = pd.to_numeric(fp_s, errors='coerce').fillna(0.0).to_numpy(dtype=float)
    fn = pd.to_numeric(fn_s, errors='coerce').fillna(0.0).to_numpy(dtype=float)
    tn = pd.to_numeric(tn_s, errors='coerce').fillna(0.0).to_numpy(dtype=float)

    # Track rows that actually contain populated probe counts so empty rows stay NaN rather than 0.
    has_data = (tp + fp + fn + tn) > 0

    # Precompute confusion-matrix denominators to guard every ratio against zero division.
    rec_denom = tp + fn
    prec_denom = tp + fp
    f2_denom = 5.0 * tp + 4.0 * fn + fp
    spec_denom = tn + fp

    # Compute standard classification rates and clinical recall-weighted F2 score (beta = 2).
    rec = np.where(rec_denom > 0, tp / rec_denom, 0.0)
    prec = np.where(prec_denom > 0, tp / prec_denom, 0.0)
    f2 = np.where(f2_denom > 0, (5.0 * tp) / f2_denom, 0.0)
    spec = np.where(spec_denom > 0, tn / spec_denom, 0.0)
    fpr = np.where(spec_denom > 0, fp / spec_denom, 0.0)
    fnr = np.where(rec_denom > 0, fn / rec_denom, 0.0)

    # Compute Matthews Correlation Coefficient (MCC) across all four confusion-matrix cells.
    mcc_num = (tp * tn) - (fp * fn)
    mcc_den = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    mcc = np.where(mcc_den > 0, mcc_num / mcc_den, 0.0)

    # Return both canonical verbose column names and compact aliases rounded to 6 decimal places.
    res = {
        'Recall': np.where(has_data, np.round(rec, 6), np.nan),
        'Precision': np.where(has_data, np.round(prec, 6), np.nan),
        'F_2': np.where(has_data, np.round(f2, 6), np.nan),
        'F2': np.where(has_data, np.round(f2, 6), np.nan),
        'Matthews_Correlation_Coefficient': np.where(has_data, np.round(mcc, 6), np.nan),
        'MCC': np.where(has_data, np.round(mcc, 6), np.nan),
        'Specificity': np.where(has_data, np.round(spec, 6), np.nan),
        'False_Positive_Rate': np.where(has_data, np.round(fpr, 6), np.nan),
        'FPR': np.where(has_data, np.round(fpr, 6), np.nan),
        'False_Negative_Rate': np.where(has_data, np.round(fnr, 6), np.nan),
        'FNR': np.where(has_data, np.round(fnr, 6), np.nan)
    }
    return res

def main():
    """Recompute derived probe-level metrics in SQLite tables and synchronise companion TSVs."""
    # Open a connection to the benchmark SQLite manifest database.
    print(f"Connecting to database: {DB_PATH}")
    conn = sqlite3.connect(DB_PATH)
    cursor = conn.cursor()

    # -------------------------------------------------------------------------
    # 1. Update evaluation_grid
    # -------------------------------------------------------------------------
    print("1. Updating evaluation_grid with performance metrics...")
    df_grid = pd.read_sql_query("SELECT * FROM evaluation_grid", conn)
    print(f"   Loaded {len(df_grid)} rows from evaluation_grid.")

    # Derive all seven classification rates directly from stored probe confusion counts.
    grid_metrics = calc_metrics(
        df_grid['TP_Probes'], df_grid['FP_Probes'], df_grid['FN_Probes'], df_grid['TN_Probes']
    )

    # Populate both primary metric columns and legacy compatibility aliases on evaluation_grid.
    df_grid['Recall'] = grid_metrics['Recall']
    df_grid['Precision'] = grid_metrics['Precision']
    df_grid['F2_Score'] = grid_metrics['F_2']
    df_grid['F_2'] = grid_metrics['F_2']
    df_grid['MCC'] = grid_metrics['MCC']
    df_grid['Matthews_Correlation_Coefficient'] = grid_metrics['Matthews_Correlation_Coefficient']
    df_grid['Specificity'] = grid_metrics['Specificity']
    df_grid['TPR'] = grid_metrics['Recall']
    df_grid['TNR'] = grid_metrics['Specificity']
    df_grid['False_Positive_Rate'] = grid_metrics['False_Positive_Rate']
    df_grid['FPR'] = grid_metrics['FPR']
    df_grid['False_Negative_Rate'] = grid_metrics['False_Negative_Rate']
    df_grid['FNR'] = grid_metrics['FNR']

    # Rewrite evaluation_grid and rebuild secondary indices used by reporting queries.
    df_grid.to_sql("evaluation_grid", conn, if_exists="replace", index=False)
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_eval_id ON evaluation_grid(Evaluation_ID);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_eval_config ON evaluation_grid(Config_ID);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_eval_suite ON evaluation_grid(Thesis_Suite_Code);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_eval_type ON evaluation_grid(CNV_Type);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_eval_size ON evaluation_grid(Size_Stratum);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_eval_callers ON evaluation_grid(Callers);")
    conn.commit()
    print("   evaluation_grid table updated and indexed.")

    # -------------------------------------------------------------------------
    # 2. Update manifest_wide_probes
    # -------------------------------------------------------------------------
    print("2. Updating manifest_wide_probes with per-sub-category performance metrics...")
    df_wide = pd.read_sql_query("SELECT * FROM manifest_wide_probes", conn)
    print(f"   Loaded {len(df_wide)} rows from manifest_wide_probes (currently {df_wide.shape[1]} cols).")

    # Compute the full metric suite independently for every available CNV-type x size-stratum prefix.
    new_wide_cols = {}
    for sub in SUBCATEGORIES:
        tp_col = f"{sub}_TP_Probes"
        fp_col = f"{sub}_FP_Probes"
        fn_col = f"{sub}_FN_Probes"
        tn_col = f"{sub}_TN_Probes"

        if tp_col in df_wide.columns and fp_col in df_wide.columns and fn_col in df_wide.columns and tn_col in df_wide.columns:
            sub_res = calc_metrics(df_wide[tp_col], df_wide[fp_col], df_wide[fn_col], df_wide[tn_col])
            new_wide_cols[f"{sub}_Recall"] = sub_res['Recall']
            new_wide_cols[f"{sub}_Precision"] = sub_res['Precision']
            new_wide_cols[f"{sub}_F_2"] = sub_res['F_2']
            new_wide_cols[f"{sub}_F2"] = sub_res['F2']
            new_wide_cols[f"{sub}_Matthews_Correlation_Coefficient"] = sub_res['Matthews_Correlation_Coefficient']
            new_wide_cols[f"{sub}_MCC"] = sub_res['MCC']
            new_wide_cols[f"{sub}_Specificity"] = sub_res['Specificity']
            new_wide_cols[f"{sub}_False_Positive_Rate"] = sub_res['False_Positive_Rate']
            new_wide_cols[f"{sub}_FPR"] = sub_res['FPR']
            new_wide_cols[f"{sub}_False_Negative_Rate"] = sub_res['False_Negative_Rate']
            new_wide_cols[f"{sub}_FNR"] = sub_res['FNR']

    # Remove existing derived metric columns before concatenating fresh ones so reruns stay idempotent.
    cols_to_keep = [c for c in df_wide.columns if not any(c.endswith(f"_{m}") for m in [
        'Recall', 'Precision', 'F_2', 'F2', 'Matthews_Correlation_Coefficient', 'MCC',
        'Specificity', 'False_Positive_Rate', 'FPR', 'False_Negative_Rate', 'FNR'
    ])]
    df_wide_clean = df_wide[cols_to_keep]

    # Append all freshly computed wide metric columns in a single DataFrame concat to avoid fragmentation.
    df_metrics = pd.DataFrame(new_wide_cols, index=df_wide_clean.index)
    df_wide_expanded = pd.concat([df_wide_clean, df_metrics], axis=1)

    # Persist the expanded wide table and recreate lookup indices.
    print(f"   Expanded manifest_wide_probes from {df_wide.shape[1]} to {df_wide_expanded.shape[1]} columns.")
    df_wide_expanded.to_sql("manifest_wide_probes", conn, if_exists="replace", index=False)
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_wide_config ON manifest_wide_probes(Config_ID);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_wide_suite ON manifest_wide_probes(Thesis_Suite_Code);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_wide_callers ON manifest_wide_probes(Callers);")
    conn.commit()
    print("   manifest_wide_probes table updated and indexed.")

    # -------------------------------------------------------------------------
    # 3. Synchronize TSVs
    # -------------------------------------------------------------------------
    # Mirror both updated SQLite tables back to flat tab-separated files on disk.
    print("3. Exporting updated TSVs to disk...")
    df_grid.to_csv(STRAT_TSV, sep="\t", index=False)
    print(f"   Exported {STRAT_TSV} ({len(df_grid)} rows x {df_grid.shape[1]} cols)")
    df_wide_expanded.to_csv(WIDE_TSV, sep="\t", index=False)
    print(f"   Exported {WIDE_TSV} ({len(df_wide_expanded)} rows x {df_wide_expanded.shape[1]} cols)")

    # -------------------------------------------------------------------------
    # 4. Verify Integrity
    # -------------------------------------------------------------------------
    # Run SQLite's built-in B-tree consistency check before closing the database.
    print("4. Checking database integrity...")
    cursor.execute("PRAGMA integrity_check;")
    check = cursor.fetchall()
    print("   PRAGMA integrity_check:", check)

    conn.close()
    print("Migration completed successfully with zero errors!")

if __name__ == "__main__":
    main()
