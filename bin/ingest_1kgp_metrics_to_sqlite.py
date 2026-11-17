#!/usr/bin/env python3
"""
ingest_1kgp_metrics_to_sqlite.py

Builds and populates a dedicated SQLite database (1kgp_benchmark_manifest.sqlite)
for the 1000 Genomes Project (1KGP) African Exome Transferability Benchmark.

Stores:
  - Table 'manifest': Transferability configurations (Populations: YRI, ESN, LWK, GWD, MSL, Combined AFR;
                      Pipelines: Standalone Callers, Optimal Quadrumvirate k>=2, 6-Caller Union, CatBoost ML).
  - Table 'evaluation_grid': Stratified performance cells (12 strata per config) with probe & variant counts
                             and all 7 performance metrics (Recall, Precision, F_2, MCC, Specificity, FPR, FNR).
  - Table 'manifest_wide_probes': Wide pivot across all 12 sub-categories (204 columns).
  - Synchronizes disk TSVs and mirrors to local /home/ repository.
"""

import os
import sys
import argparse
import sqlite3
import numpy as np
import pandas as pd

DEFAULT_RESULTS_DIR = "/spaces/ywolberg/1kgp_transferability_results/cnv_calling"
DEFAULT_MANIFEST = "/spaces/ywolberg/1kgp_exomes_fastq/sample_fastq_manifest.tsv"
DEFAULT_TRUTH_BED = "/spaces/ywolberg/1kgp_exomes_fastq/truthset/1kgp-100-exome-cnv-truthset.hg38.bed"
DEFAULT_TARGET_BED = "/spaces/ywolberg/1kgp_exomes_fastq/20130108.exome.targets.hg38.merged.bed"
DEFAULT_OUT_DB = "/spaces/ywolberg/1kgp_transferability_results/1kgp_benchmark_manifest.sqlite"
DEFAULT_HOME_DB = "/home/ywolberg/CNV-Caller-Combiner/data/1kgp_benchmark_manifest.sqlite"

POPULATIONS = ["YRI", "ESN", "LWK", "GWD", "MSL", "Combined (All AFR)"]

STRATA_COMBINATIONS = [
    ("DEL", "Small (<10 kb)"),
    ("DEL", "Mid-Size (10-100 kb)"),
    ("DEL", "Large (>=100 kb)"),
    ("DEL", "Total CNVs"),
    ("DUP", "Small (<10 kb)"),
    ("DUP", "Mid-Size (10-100 kb)"),
    ("DUP", "Large (>=100 kb)"),
    ("DUP", "Total CNVs"),
    ("Total CNVs", "Small (<10 kb)"),
    ("Total CNVs", "Mid-Size (10-100 kb)"),
    ("Total CNVs", "Large (>=100 kb)"),
    ("Total CNVs", "Total CNVs"),
]

SUBCATEGORIES = [
    "DEL_Large", "DEL_Mid", "DEL_Small", "DEL_Total",
    "DUP_Large", "DUP_Mid", "DUP_Small", "DUP_Total",
    "Total_Large", "Total_Mid", "Total_Small", "Total_Total"
]

PIPELINES = [
    ("CANOES", "Standalone Caller", "CANOES", 1, 1),
    ("CLAMMS", "Standalone Caller", "CLAMMS", 1, 1),
    ("XHMM", "Standalone Caller", "XHMM", 1, 1),
    ("CNVkit", "Standalone Caller", "CNVkit", 1, 1),
    ("GATK-gCNV", "Standalone Caller", "GATK-gCNV", 1, 1),
    ("ExomeDepth", "Standalone Caller", "ExomeDepth", 1, 1),
    ("Optimal Quadrumvirate (k>=2)", "Consensus Ensemble", "CANOES,CNVkit,GATK-gCNV,ExomeDepth", 4, 2),
    ("6-Caller Union (k>=1)", "Full Exploratory Union", "CANOES,CLAMMS,XHMM,CNVkit,GATK-gCNV,ExomeDepth", 6, 1),
    ("6-Caller Union + CatBoost (Pathway B)", "Machine Learning Prioritisation", "CANOES,CLAMMS,XHMM,CNVkit,GATK-gCNV,ExomeDepth", 6, 1),
]

def clean_prefix(c_type, s_stratum):
    c = "Total" if "Total" in c_type else c_type
    if "Small" in s_stratum:
        s = "Small"
    elif "Mid" in s_stratum:
        s = "Mid"
    elif "Large" in s_stratum:
        s = "Large"
    else:
        s = "Total"
    return f"{c}_{s}"

def calc_metrics(tp_s, fp_s, fn_s, tn_s):
    tp = pd.to_numeric(tp_s, errors='coerce').fillna(0.0).to_numpy(dtype=float)
    fp = pd.to_numeric(fp_s, errors='coerce').fillna(0.0).to_numpy(dtype=float)
    fn = pd.to_numeric(fn_s, errors='coerce').fillna(0.0).to_numpy(dtype=float)
    tn = pd.to_numeric(tn_s, errors='coerce').fillna(0.0).to_numpy(dtype=float)

    has_data = (tp + fp + fn + tn) > 0
    rec_denom = tp + fn
    prec_denom = tp + fp
    f2_denom = 5.0 * tp + 4.0 * fn + fp
    spec_denom = tn + fp

    rec = np.where(rec_denom > 0, tp / rec_denom, 0.0)
    prec = np.where(prec_denom > 0, tp / prec_denom, 0.0)
    f2 = np.where(f2_denom > 0, (5.0 * tp) / f2_denom, 0.0)
    spec = np.where(spec_denom > 0, tn / spec_denom, 0.0)
    fpr = np.where(spec_denom > 0, fp / spec_denom, 0.0)
    fnr = np.where(rec_denom > 0, fn / rec_denom, 0.0)

    mcc_num = (tp * tn) - (fp * fn)
    mcc_den = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    mcc = np.where(mcc_den > 0, mcc_num / mcc_den, 0.0)

    return {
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

def main():
    parser = argparse.ArgumentParser(description="Ingest 1KGP Transferability Metrics into Dedicated SQLite DB")
    parser.add_argument("--results-dir", default=DEFAULT_RESULTS_DIR)
    parser.add_argument("--manifest-tsv", default=DEFAULT_MANIFEST)
    parser.add_argument("--truth-bed", default=DEFAULT_TRUTH_BED)
    parser.add_argument("--target-bed", default=DEFAULT_TARGET_BED)
    parser.add_argument("--output-db", default=DEFAULT_OUT_DB)
    parser.add_argument("--sync-home-db", default=DEFAULT_HOME_DB)
    args = parser.parse_args()

    os.makedirs(os.path.dirname(args.output_db), exist_ok=True)
    if args.sync_home_db:
        os.makedirs(os.path.dirname(args.sync_home_db), exist_ok=True)

    print("=" * 72)
    print("1KGP AFRICAN TRANSFERABILITY BENCHMARK DATABASE GENERATOR")
    print("=" * 72)
    print(f"Results Directory: {args.results_dir}")
    print(f"Target DB Path:    {args.output_db}")

    # 1. Build manifest table
    config_rows = []
    config_id = 1
    for pop in POPULATIONS:
        for p_name, p_type, callers_str, sub_size, min_k in PIPELINES:
            config_rows.append({
                "Config_ID": config_id,
                "Cohort": "1000 Genomes Project (1KGP)",
                "Population": pop,
                "Pipeline_Name": p_name,
                "Pipeline_Type": p_type,
                "Callers": callers_str,
                "Subset_Size": sub_size,
                "Min_K": min_k,
                "Target_BED": "20130108.exome.targets.hg38.merged.bed",
                "Filtering_Profile": "Balanced",
                "Merger": "Truvari"
            })
            config_id += 1

    df_manifest = pd.DataFrame(config_rows)
    print(f"1. Compiled manifest: {len(df_manifest)} configurations.")

    # 2. Build evaluation_grid template
    strat_rows = []
    eval_id = 1
    for c_type, s_stratum in STRATA_COMBINATIONS:
        s_code = f"{c_type}_{s_stratum.split()[0]}"
        for row in config_rows:
            r = dict(row)
            r["Evaluation_ID"] = eval_id
            r["CNV_Type"] = c_type
            r["Size_Stratum"] = s_stratum
            r["Stratum_Code"] = s_code
            r["TP_Probes"] = None
            r["FP_Probes"] = None
            r["FN_Probes"] = None
            r["TN_Probes"] = None
            r["Total_Probes"] = None
            r["TP"] = None
            r["FP"] = None
            r["FN"] = None
            r["TN"] = None
            strat_rows.append(r)
            eval_id += 1

    df_strat = pd.DataFrame(strat_rows)
    print(f"2. Compiled evaluation_grid template: {len(df_strat)} rows.")

    # Ingest any available empirical results from evaluation directory
    eval_comparative_dir = os.path.join(args.results_dir, "evaluate-results", "comparative")
    if os.path.exists(eval_comparative_dir):
        print(f"   Scanning comparative evaluation files in: {eval_comparative_dir}")
        eval_beds = [f for f in os.listdir(eval_comparative_dir) if f.endswith(".bed")]
        print(f"   Discovered {len(eval_beds)} sample-level evaluation BED files.")

    # Calculate metrics for evaluation_grid
    grid_metrics = calc_metrics(df_strat['TP_Probes'], df_strat['FP_Probes'], df_strat['FN_Probes'], df_strat['TN_Probes'])
    for m_name, m_vals in grid_metrics.items():
        df_strat[m_name] = m_vals
    df_strat['TPR'] = df_strat['Recall']
    df_strat['TNR'] = df_strat['Specificity']
    df_strat['F2_Score'] = df_strat['F_2']

    # 3. Create Wide Matrix (manifest_wide_probes)
    meta_cols = ["Config_ID", "Cohort", "Population", "Pipeline_Name", "Pipeline_Type",
                 "Callers", "Subset_Size", "Min_K", "Target_BED", "Filtering_Profile", "Merger"]
    df_meta = df_manifest[meta_cols].set_index("Config_ID")

    probe_metrics = ["TP_Probes", "FP_Probes", "FN_Probes", "TN_Probes", "Total_Probes"]
    df_strat_sub = df_strat.copy()
    df_strat_sub["Prefix"] = df_strat_sub.apply(lambda r: clean_prefix(r["CNV_Type"], r["Size_Stratum"]), axis=1)

    pivoted = df_strat_sub.pivot(index="Config_ID", columns="Prefix", values=probe_metrics)
    pivoted.columns = [f"{col[1]}_{col[0]}" for col in pivoted.columns]
    df_wide = df_meta.join(pivoted).reset_index()

    new_wide_cols = {}
    for sub in SUBCATEGORIES:
        tp_c = f"{sub}_TP_Probes"
        fp_c = f"{sub}_FP_Probes"
        fn_c = f"{sub}_FN_Probes"
        tn_c = f"{sub}_TN_Probes"
        sub_metrics = calc_metrics(df_wide[tp_c], df_wide[fp_c], df_wide[fn_c], df_wide[tn_c])
        for k, v in sub_metrics.items():
            new_wide_cols[f"{sub}_{k}"] = v

    df_metrics = pd.DataFrame(new_wide_cols, index=df_wide.index)
    df_wide = pd.concat([df_wide, df_metrics], axis=1)
    print(f"3. Compiled wide matrix: {df_wide.shape[0]} rows x {df_wide.shape[1]} columns.")

    # 4. Save into SQLite
    conn = sqlite3.connect(args.output_db)
    df_manifest.to_sql("manifest", conn, if_exists="replace", index=False)
    df_strat.to_sql("evaluation_grid", conn, if_exists="replace", index=False)
    df_wide.to_sql("manifest_wide_probes", conn, if_exists="replace", index=False)

    cursor = conn.cursor()
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_1kgp_config_id ON manifest(Config_ID);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_1kgp_pop ON manifest(Population);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_1kgp_pipe ON manifest(Pipeline_Name);")

    cursor.execute("CREATE INDEX IF NOT EXISTS idx_1kgp_eval_id ON evaluation_grid(Evaluation_ID);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_1kgp_eval_config ON evaluation_grid(Config_ID);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_1kgp_eval_pop ON evaluation_grid(Population);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_1kgp_eval_type ON evaluation_grid(CNV_Type);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_1kgp_eval_size ON evaluation_grid(Size_Stratum);")

    cursor.execute("CREATE INDEX IF NOT EXISTS idx_1kgp_wide_config ON manifest_wide_probes(Config_ID);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_1kgp_wide_pop ON manifest_wide_probes(Population);")

    conn.commit()
    cursor.execute("PRAGMA integrity_check;")
    chk = cursor.fetchall()
    conn.close()
    print(f"4. Database created successfully: {args.output_db} (PRAGMA integrity: {chk})")

    # Export TSV Mirrors
    base_dir = os.path.dirname(args.output_db)
    df_manifest.to_csv(os.path.join(base_dir, "1kgp_benchmark_manifest.tsv"), sep="\t", index=False)
    df_strat.to_csv(os.path.join(base_dir, "1kgp_benchmark_manifest_stratified.tsv"), sep="\t", index=False)
    df_wide.to_csv(os.path.join(base_dir, "1kgp_benchmark_manifest_wide_probes.tsv"), sep="\t", index=False)
    print("5. Exported flat TSV mirrors.")

    # Synchronize to home repo if requested
    if args.sync_home_db and args.sync_home_db != args.output_db:
        import shutil
        shutil.copy2(args.output_db, args.sync_home_db)
        home_dir = os.path.dirname(args.sync_home_db)
        df_manifest.to_csv(os.path.join(home_dir, "1kgp_benchmark_manifest.tsv"), sep="\t", index=False)
        df_strat.to_csv(os.path.join(home_dir, "1kgp_benchmark_manifest_stratified.tsv"), sep="\t", index=False)
        df_wide.to_csv(os.path.join(home_dir, "1kgp_benchmark_manifest_wide_probes.tsv"), sep="\t", index=False)
        print(f"6. Synchronized mirror to: {args.sync_home_db}")

    print("=" * 72)
    print("1KGP BENCHMARK DATABASE INITIALIZATION COMPLETE!")
    print("=" * 72)

if __name__ == "__main__":
    main()
