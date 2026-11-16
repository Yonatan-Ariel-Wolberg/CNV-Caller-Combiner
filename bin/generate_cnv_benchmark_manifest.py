#!/usr/bin/env python3
"""
generate_cnv_benchmark_manifest.py

Generates the exhaustive combinatorial manifest of all CNV caller evaluation configurations
across:
  - 3 Cohort QC Regimes: Cohort QC Enabled (N=63), Cohort QC Disabled (N=90), Cohort QC Penalised (N=90)
  - 12 Factorial Benchmark Suites:
      - Suites A1-A6 (Control Target BED)
      - Suites B1-B6 (Mosdepth Consensus Target BED)
      - Mergers: Truvari & SURVIVOR
      - Filtering Profiles: Balanced, Max Sensitivity, High Precision
  - 192 Ensemble Configurations: All subsets of size S in {k, ..., 6} across k in {1, ..., 6}
  - 2 Standalone Callers: DRAGEN Germline Enrichment v4.4.6 & 6-Caller Union + CatBoost (Pathway B)
  - 3 CNV Event Categories: DEL, DUP, Total CNVs
  - 4 CNV Size Strata: Small (<10 kb), Mid-Size (10-100 kb), Large (>=100 kb), Total CNVs

Total Configurations: 3 x 12 x 194 = 6,984 workflows.
Total Stratified Evaluation Grid: 6,984 x (3 x 4) = 83,808 evaluation cells.
"""

import os
import sys
import csv
import sqlite3
import pandas as pd
from itertools import combinations, product

qc_modes = ["Cohort QC Enabled", "Cohort QC Disabled", "Cohort QC Penalised"]
target_beds = ["Control", "Mosdepth"]
mergers = ["SURVIVOR", "Truvari"]
filtering_profiles = ["Balanced", "Max Sensitivity", "High Precision"]
ensemble_callers = ["CANOES", "CLAMMS", "XHMM", "CNVkit", "GATK-gCNV", "ExomeDepth"]
standalone_callers = [
    ("DRAGEN Germline Enrichment", 1, 1, "Standalone"),
    ("6-Caller Union + CatBoost", 6, 1, "ML-Prioritised")
]

# Thesis Suite Mapping Dictionary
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

# 12 Suites in product order
suites = [
    (suite_id, bed, profile, merger, THESIS_SUITE_MAP[(bed, profile, merger)])
    for suite_id, (bed, merger, profile) in enumerate(
        product(target_beds, mergers, filtering_profiles), start=1
    )
]

# 194 Caller combinations per suite
caller_entries = []
combo_id = 1
for min_k in range(1, len(ensemble_callers) + 1):
    for subset_size in range(min_k, len(ensemble_callers) + 1):
        for subset in combinations(ensemble_callers, subset_size):
            caller_entries.append((combo_id, ",".join(subset), subset_size, min_k, "Ensemble"))
            combo_id += 1

for caller_name, subset_size, min_k, caller_type in standalone_callers:
    caller_entries.append((combo_id, caller_name, subset_size, min_k, caller_type))
    combo_id += 1

# 3 Event Types x 4 Size Strata = 12 Strata Buckets
cnv_types = ["DEL", "DUP", "Total CNVs"]
size_strata = ["Small (<10 kb)", "Mid-Size (10-100 kb)", "Large (>=100 kb)", "Total CNVs"]
strata_combinations = list(product(cnv_types, size_strata))

def main():
    data_dir = "/home/ywolberg/CNV-Caller-Combiner/data"
    manifest_tsv = os.path.join(data_dir, "cnv_benchmark_manifest.tsv")
    stratified_tsv = os.path.join(data_dir, "cnv_benchmark_manifest_stratified.tsv")
    db_path = os.path.join(data_dir, "cnv_benchmark_manifest.sqlite")
    os.makedirs(data_dir, exist_ok=True)

    # 1. Generate 6,984-row configuration manifest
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

    # 2. Expand across 12 Strata Buckets -> 83,808 rows
    strat_rows = []
    eval_id = 1
    for c_type, s_stratum in strata_combinations:
        s_code = f"{c_type}_{s_stratum.split()[0]}"
        for row in config_rows:
            r = dict(row)
            r["Evaluation_ID"] = eval_id
            r["CNV_Type"] = c_type
            r["Size_Stratum"] = s_stratum
            r["Stratum_Code"] = s_code
            strat_rows.append(r)
            eval_id += 1

    df_strat = pd.DataFrame(strat_rows)
    # Order columns
    cols = ["Evaluation_ID", "Config_ID", "Cohort_QC_Mode", "Suite_ID", "Thesis_Suite_Code",
            "Target_BED", "Filtering_Profile", "Merger", "Combo_ID", "Caller_Type",
            "Callers", "Subset_Size", "Min_K", "CNV_Type", "Size_Stratum", "Stratum_Code"]
    for p_col in ["TP_Probes", "FP_Probes", "FN_Probes", "TN_Probes", "Total_Probes",
                  "TP", "FP", "FN", "TN", "Recall", "Precision", "F2_Score", "MCC", "Specificity", "TPR", "TNR"]:
        df_strat[p_col] = None
        cols.append(p_col)
    df_strat = df_strat[cols]
    df_strat.to_csv(stratified_tsv, sep="\t", index=False)
    print(f"2. Wrote {len(df_strat)} stratified evaluation cells to: {stratified_tsv}")

    # 3. Save both tables into SQLite database with indexes
    conn = sqlite3.connect(db_path)
    df_manifest.to_sql("manifest", conn, if_exists="replace", index=False)
    df_strat.to_sql("evaluation_grid", conn, if_exists="replace", index=False)

    cursor = conn.cursor()
    # Indexes on manifest
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_config_id ON manifest(Config_ID);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_thesis_suite ON manifest(Thesis_Suite_Code);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_qc_mode ON manifest(Cohort_QC_Mode);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_min_k ON manifest(Min_K);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_caller_type ON manifest(Caller_Type);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_callers ON manifest(Callers);")

    # Indexes on evaluation_grid
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_eval_id ON evaluation_grid(Evaluation_ID);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_eval_config ON evaluation_grid(Config_ID);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_eval_suite ON evaluation_grid(Thesis_Suite_Code);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_eval_type ON evaluation_grid(CNV_Type);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_eval_size ON evaluation_grid(Size_Stratum);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_eval_stratum ON evaluation_grid(Stratum_Code);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_eval_callers ON evaluation_grid(Callers);")

    conn.commit()
    conn.close()
    print(f"3. Populated SQLite database at: {db_path} (tables: 'manifest', 'evaluation_grid')")

if __name__ == "__main__":
    main()
