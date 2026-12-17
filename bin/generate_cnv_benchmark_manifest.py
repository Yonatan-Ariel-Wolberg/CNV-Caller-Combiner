#!/usr/bin/env python3
"""
generate_cnv_benchmark_manifest.py

Generates the exhaustive combinatorial manifest of all CNV caller evaluation configurations
across:
  - 3 Cohort QC Regimes: Cohort QC Enabled (N=63), Cohort QC Disabled (N=90), Cohort QC Penalised (N=90)
  - 12 Factorial Benchmark Suites: Suites A1-A6 (Control) & Suites B1-B6 (Mosdepth)
  - 194 Caller Configurations: 192 Ensemble combinations + DRAGEN + 6-Caller Union + CatBoost
  - 3 Event Categories: DEL, DUP, Total CNVs
  - 4 Size Sub-categories: Small (<10 kb), Mid-Size (10-100 kb), Large (>=100 kb), Total CNVs
  - 5 Probe Metrics per sub-category:
      1) TP Probes
      2) FP Probes
      3) FN Probes
      4) TN Probes
      5) Total Probes

Formats Generated:
  1. data/cnv_benchmark_manifest.tsv (6,984 configuration workflows)
  2. data/cnv_benchmark_manifest_stratified.tsv (83,808 tidy rows x 32 columns)
  3. data/cnv_benchmark_manifest_wide_probes.tsv (6,984 wide rows x 72 columns, 60 probe metrics)
  4. data/cnv_benchmark_manifest.sqlite (Tables: 'manifest', 'evaluation_grid', 'manifest_wide_probes')
"""

import os
import sys
import csv
import sqlite3
import numpy as np
import pandas as pd
from itertools import combinations, product

# Experimental factorial axes: 3 cohort QC regimes x 2 target BEDs x 2 mergers x 3 quality profiles.
qc_modes = ["Cohort QC Enabled", "Cohort QC Disabled", "Cohort QC Penalised"]
target_beds = ["Control", "Mosdepth"]
mergers = ["SURVIVOR", "Truvari"]
filtering_profiles = ["Balanced", "Max Sensitivity", "High Precision"]
# Six open-source local CNV callers plus two standalone/ML comparator configurations.
ensemble_callers = ["CANOES", "CLAMMS", "XHMM", "CNVkit", "GATK-gCNV", "ExomeDepth"]
standalone_callers = [
    ("DRAGEN Germline Enrichment", 1, 1, "Standalone"),
    ("6-Caller Union + CatBoost (CANOES, CLAMMS, XHMM, CNVkit, GATK-gCNV, ExomeDepth)", 6, 1, "ML-Prioritised")
]

# Map each (Target_BED, Filtering_Profile, Merger) factorial cell to its thesis suite code (A1-A6, B1-B6).
THESIS_SUITE_MAP = {
    ("Control", "Balanced", "Truvari"): "Suite A1",
    ("Control", "Balanced", "SURVIVOR"): "Suite A2",
    ("Control", "Max Sensitivity", "Truvari"): "Suite A3",
    ("Control", "Max Sensitivity", "SURVIVOR"): "Suite A4",
    ("Control", "High Precision", "Truvari"): "Suite A5",
    ("Control", "High Precision", "SURVIVOR"): "Suite A6",
    ("Mosdepth", "Balanced", "Truvari"): "Suite B1",
    ("Mosdepth", "Balanced", "SURVIVOR"): "Suite B2",
    ("Mosdepth", "Max Sensitivity", "Truvari"): "Suite B3",
    ("Mosdepth", "Max Sensitivity", "SURVIVOR"): "Suite B4",
    ("Mosdepth", "High Precision", "Truvari"): "Suite B5",
    ("Mosdepth", "High Precision", "SURVIVOR"): "Suite B6",
}

# Enumerate the 12 suites with deterministic 1-based Suite_IDs.
suites = [
    (suite_id, bed, profile, merger, THESIS_SUITE_MAP[(bed, profile, merger)])
    for suite_id, (bed, merger, profile) in enumerate(
        product(target_beds, mergers, filtering_profiles), start=1
    )
]

# Build all 192 local caller (subset, min_k) ensemble combinations followed by DRAGEN and CatBoost.
caller_entries = []
combo_id = 1
for min_k in range(1, len(ensemble_callers) + 1):
    for subset_size in range(min_k, len(ensemble_callers) + 1):
        for subset in combinations(ensemble_callers, subset_size):
            caller_entries.append((combo_id, ",".join(subset), subset_size, min_k, "Ensemble"))
            combo_id += 1

# Append the two non-ensemble comparator entries (Combo_ID 193 and 194).
for caller_name, subset_size, min_k, caller_type in standalone_callers:
    caller_entries.append((combo_id, caller_name, subset_size, min_k, caller_type))
    combo_id += 1

# Define the 3 CNV polarity classes x 4 size strata = 12 evaluation buckets per configuration.
cnv_types = ["DEL", "DUP", "Total CNVs"]
size_strata = ["Small (<10 kb)", "Mid-Size (10-100 kb)", "Large (>=100 kb)", "Total CNVs"]
strata_combinations = list(product(cnv_types, size_strata))

def clean_prefix(c_type, s_stratum):
    """Build a compact column prefix (e.g. DEL_Small, Total_Total) for wide-format metric tables."""
    c = 'Total' if 'Total' in c_type else c_type
    sz = s_stratum.split()[0].replace('-', '')
    if 'Mid' in sz: sz = 'Mid'
    if 'Small' in sz: sz = 'Small'
    if 'Large' in sz: sz = 'Large'
    if 'Total' in sz: sz = 'Total'
    return f'{c}_{sz}'

def main():
    """Generate empty factorial benchmark manifest TSVs and initialise the SQLite schema with indices."""
    # Resolve output locations for the three TSV representations and master SQLite database.
    data_dir = "/path/to/CNV-Caller-Combiner/data"
    manifest_tsv = os.path.join(data_dir, "cnv_benchmark_manifest.tsv")
    stratified_tsv = os.path.join(data_dir, "cnv_benchmark_manifest_stratified.tsv")
    wide_tsv = os.path.join(data_dir, "cnv_benchmark_manifest_wide_probes.tsv")
    db_path = os.path.join(data_dir, "cnv_benchmark_manifest.sqlite")
    os.makedirs(data_dir, exist_ok=True)

    # 1. Build the 6,984-row configuration manifest (3 QC modes x 12 suites x 194 caller configs).
    config_rows = []
    config_id = 1
    for qc_mode in qc_modes:
        for suite_id, bed, profile, merger, thesis_code in suites:
            for c_id, caller_str, subset_size, min_k, caller_type in caller_entries:
                config_rows.append({
                    "Config_ID": config_id,
                    "Cohort_QC_Mode": qc_mode,
                    "Suite_ID": suite_id,
                    "Thesis_Suite_Code": thesis_code,
                    "Target_BED": bed,
                    "Filtering_Profile": profile,
                    "Merger": merger,
                    "Combo_ID": c_id,
                    "Caller_Type": caller_type,
                    "Callers": caller_str,
                    "Subset_Size": subset_size,
                    "Min_K": min_k,
                })
                config_id += 1

    df_manifest = pd.DataFrame(config_rows)
    df_manifest.to_csv(manifest_tsv, sep="\t", index=False)
    print(f"1. Wrote {len(df_manifest)} configurations to: {manifest_tsv}")

    # 2. Expand every configuration across all 12 strata buckets -> 83,808 long-format evaluation rows.
    strat_rows = []
    eval_id = 1
    for c_type, s_stratum in strata_combinations:
        s_code = f"{c_type}_{s_stratum.split()[0]}"
        prefix = clean_prefix(c_type, s_stratum)
        for row in config_rows:
            r = dict(row)
            r["Evaluation_ID"] = eval_id
            r["CNV_Type"] = c_type
            r["Size_Stratum"] = s_stratum
            r["Stratum_Code"] = s_code
            r["Prefix"] = prefix
            strat_rows.append(r)
            eval_id += 1

    # Initialise all probe-count and derived metric columns as NULL until empirical ingestion populates them.
    df_strat = pd.DataFrame(strat_rows)
    metric_cols = ["TP_Probes", "FP_Probes", "FN_Probes", "TN_Probes", "Total_Probes",
                   "TP", "FP", "FN", "TN", "Recall", "Precision", "F2_Score", "F_2", "MCC",
                   "Matthews_Correlation_Coefficient", "Specificity", "TPR", "TNR",
                   "False_Positive_Rate", "FPR", "False_Negative_Rate", "FNR"]
    for mc in metric_cols:
        df_strat[mc] = None

    # Enforce deterministic column ordering before exporting the stratified TSV.
    cols = ["Evaluation_ID", "Config_ID", "Cohort_QC_Mode", "Suite_ID", "Thesis_Suite_Code",
            "Target_BED", "Filtering_Profile", "Merger", "Combo_ID", "Caller_Type",
            "Callers", "Subset_Size", "Min_K", "CNV_Type", "Size_Stratum", "Stratum_Code"] + metric_cols
    df_strat = df_strat[cols]
    df_strat.to_csv(stratified_tsv, sep="\t", index=False)
    print(f"2. Wrote {len(df_strat)} stratified evaluation cells to: {stratified_tsv}")

    # 3. Create Wide Table (6,984 rows x 204 columns) by pivoting probe counts across the 12 prefixes.
    meta_cols = ["Config_ID", "Cohort_QC_Mode", "Suite_ID", "Thesis_Suite_Code",
                 "Target_BED", "Filtering_Profile", "Merger", "Combo_ID",
                 "Caller_Type", "Callers", "Subset_Size", "Min_K"]
    df_meta = df_manifest[meta_cols].set_index("Config_ID")
    
    probe_metrics = ["TP_Probes", "FP_Probes", "FN_Probes", "TN_Probes", "Total_Probes"]
    df_strat_sub = df_strat.copy()
    df_strat_sub["Prefix"] = df_strat_sub.apply(lambda r: clean_prefix(r["CNV_Type"], r["Size_Stratum"]), axis=1)
    
    pivoted = df_strat_sub.pivot(index="Config_ID", columns="Prefix", values=probe_metrics)
    pivoted.columns = [f"{col[1]}_{col[0]}" for col in pivoted.columns]
    df_wide = df_meta.join(pivoted).reset_index()

    # Dynamically pre-allocate/calculate derived performance metric columns for all 12 sub-categories.
    subcategories = [
        "DEL_Large", "DEL_Mid", "DEL_Small", "DEL_Total",
        "DUP_Large", "DUP_Mid", "DUP_Small", "DUP_Total",
        "Total_Large", "Total_Mid", "Total_Small", "Total_Total"
    ]
    new_wide_cols = {}
    for sub in subcategories:
        tp_c = f"{sub}_TP_Probes"
        fp_c = f"{sub}_FP_Probes"
        fn_c = f"{sub}_FN_Probes"
        tn_c = f"{sub}_TN_Probes"
        if tp_c in df_wide.columns:
            # Coerce counts to float64 and leave unpopulated rows as NaN via has_data mask.
            tp = pd.to_numeric(df_wide[tp_c], errors='coerce').fillna(0.0).to_numpy(dtype=float)
            fp = pd.to_numeric(df_wide[fp_c], errors='coerce').fillna(0.0).to_numpy(dtype=float)
            fn = pd.to_numeric(df_wide[fn_c], errors='coerce').fillna(0.0).to_numpy(dtype=float)
            tn = pd.to_numeric(df_wide[tn_c], errors='coerce').fillna(0.0).to_numpy(dtype=float)
            has_data = (tp + fp + fn + tn) > 0
            rec_den = tp + fn
            prec_den = tp + fp
            f2_den = 5.0 * tp + 4.0 * fn + fp
            spec_den = tn + fp
            # Guard every ratio against division by zero on empty confusion-matrix cells.
            rec = np.where(rec_den > 0, tp / rec_den, 0.0)
            prec = np.where(prec_den > 0, tp / prec_den, 0.0)
            f2 = np.where(f2_den > 0, (5.0 * tp) / f2_den, 0.0)
            spec = np.where(spec_den > 0, tn / spec_den, 0.0)
            fpr = np.where(spec_den > 0, fp / spec_den, 0.0)
            fnr = np.where(rec_den > 0, fn / rec_den, 0.0)
            mcc_num = (tp * tn) - (fp * fn)
            mcc_den = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
            mcc = np.where(mcc_den > 0, mcc_num / mcc_den, 0.0)

            # Store canonical and aliased metric column names rounded to 6 decimal places.
            new_wide_cols[f"{sub}_Recall"] = np.where(has_data, np.round(rec, 6), np.nan)
            new_wide_cols[f"{sub}_Precision"] = np.where(has_data, np.round(prec, 6), np.nan)
            new_wide_cols[f"{sub}_F_2"] = np.where(has_data, np.round(f2, 6), np.nan)
            new_wide_cols[f"{sub}_F2"] = new_wide_cols[f"{sub}_F_2"]
            new_wide_cols[f"{sub}_Matthews_Correlation_Coefficient"] = np.where(has_data, np.round(mcc, 6), np.nan)
            new_wide_cols[f"{sub}_MCC"] = new_wide_cols[f"{sub}_Matthews_Correlation_Coefficient"]
            new_wide_cols[f"{sub}_Specificity"] = np.where(has_data, np.round(spec, 6), np.nan)
            new_wide_cols[f"{sub}_False_Positive_Rate"] = np.where(has_data, np.round(fpr, 6), np.nan)
            new_wide_cols[f"{sub}_FPR"] = new_wide_cols[f"{sub}_False_Positive_Rate"]
            new_wide_cols[f"{sub}_False_Negative_Rate"] = np.where(has_data, np.round(fnr, 6), np.nan)
            new_wide_cols[f"{sub}_FNR"] = new_wide_cols[f"{sub}_False_Negative_Rate"]

    # Join wide metric columns cleanly and write the wide TSV to disk.
    df_metrics = pd.DataFrame(new_wide_cols, index=df_wide.index)
    df_wide = pd.concat([df_wide, df_metrics], axis=1)

    df_wide.to_csv(wide_tsv, sep="\t", index=False)
    print(f"3. Wrote wide manifest ({df_wide.shape[0]} rows x {df_wide.shape[1]} cols) to: {wide_tsv}")

    # 4. Save all three tables into SQLite and create indices on common query predicates.
    conn = sqlite3.connect(db_path)
    df_manifest.to_sql("manifest", conn, if_exists="replace", index=False)
    df_strat.to_sql("evaluation_grid", conn, if_exists="replace", index=False)
    df_wide.to_sql("manifest_wide_probes", conn, if_exists="replace", index=False)

    # Index manifest lookup columns.
    cursor = conn.cursor()
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_config_id ON manifest(Config_ID);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_thesis_suite ON manifest(Thesis_Suite_Code);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_qc_mode ON manifest(Cohort_QC_Mode);")
    
    # Index evaluation_grid stratification and caller columns.
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_eval_id ON evaluation_grid(Evaluation_ID);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_eval_config ON evaluation_grid(Config_ID);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_eval_suite ON evaluation_grid(Thesis_Suite_Code);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_eval_type ON evaluation_grid(CNV_Type);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_eval_size ON evaluation_grid(Size_Stratum);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_eval_callers ON evaluation_grid(Callers);")

    # Index manifest_wide_probes keys for wide-table reporting queries.
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_wide_config ON manifest_wide_probes(Config_ID);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_wide_suite ON manifest_wide_probes(Thesis_Suite_Code);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_wide_callers ON manifest_wide_probes(Callers);")

    conn.commit()
    conn.close()
    print(f"4. Successfully updated SQLite database at: {db_path}")

if __name__ == "__main__":
    main()
