#!/usr/bin/env python3
"""
create_dual_track_benchmark_views.py

Creates dedicated SQL views in both benchmark manifest databases:
  1. /home/ywolberg/CNV-Caller-Combiner/data/cnv_benchmark_manifest.sqlite
  2. /home/ywolberg/CNV-Caller-Combiner/data/1kgp_benchmark_manifest.sqlite

Views Created:
  - evaluation_grid_track1_probes:
      Probe-level metrics: TP_Probes, FP_Probes, FN_Probes, TN_Probes, Total_Probes,
      Recall_probes, Precision_probes, F_2_probes, Matthews_Correlation_Coefficient_probes,
      Specificity_probes, False_Positive_Rate_probes, False_Negative_Rate_probes.
  - evaluation_grid_track2_variants:
      Variant-level metrics: TP_Variants, FP_Variants, FN_Variants, TN_Variants, Total_Variants,
      Recall_variants, Precision_variants, F_2_variants, Matthews_Correlation_Coefficient_variants,
      Specificity_variants, False_Positive_Rate_variants, False_Negative_Rate_variants.
  - evaluation_grid_dual_track:
      Unified view presenting both tracks side-by-side.
"""

import sqlite3
import os

DB_PATHS = [
    "/home/ywolberg/CNV-Caller-Combiner/data/cnv_benchmark_manifest.sqlite",
    "/home/ywolberg/CNV-Caller-Combiner/data/1kgp_benchmark_manifest.sqlite"
]

def setup_dual_tracks(db_path):
    if not os.path.exists(db_path):
        print(f"Skipping non-existent DB: {db_path}")
        return

    print(f"Processing database: {db_path}")
    conn = sqlite3.connect(db_path)
    c = conn.cursor()

    # Determine metadata columns
    c.execute("PRAGMA table_info(evaluation_grid)")
    cols = [r[1] for r in c.fetchall()]

    is_1kgp = "Population" in cols
    if is_1kgp:
        meta_cols = [
            "Evaluation_ID", "Config_ID", "Cohort", "Population", "Pipeline_Name",
            "Pipeline_Type", "Callers", "Subset_Size", "Min_K", "Target_BED",
            "Filtering_Profile", "Merger", "CNV_Type", "Size_Stratum", "Stratum_Code"
        ]
    else:
        meta_cols = [
            "Evaluation_ID", "Config_ID", "Cohort_QC_Mode", "Suite_ID", "Thesis_Suite_Code",
            "Target_BED", "Filtering_Profile", "Merger", "Combo_ID", "Caller_Type",
            "Callers", "Subset_Size", "Min_K", "CNV_Type", "Size_Stratum", "Stratum_Code"
        ]

    meta_str = ", ".join(meta_cols)

    # 1. View: evaluation_grid_track1_probes
    view_t1_sql = f"""
    CREATE VIEW IF NOT EXISTS evaluation_grid_track1_probes AS
    SELECT 
        {meta_str},
        TP_Probes,
        FP_Probes,
        FN_Probes,
        TN_Probes,
        Total_Probes,
        Recall AS Recall_probes,
        Precision AS Precision_probes,
        F_2 AS F_2_probes,
        Matthews_Correlation_Coefficient AS Matthews_Correlation_Coefficient_probes,
        Specificity AS Specificity_probes,
        False_Positive_Rate AS False_Positive_Rate_probes,
        False_Negative_Rate AS False_Negative_Rate_probes
    FROM evaluation_grid;
    """
    c.execute("DROP VIEW IF EXISTS evaluation_grid_track1_probes;")
    c.execute(view_t1_sql)
    print("  -> Created view: evaluation_grid_track1_probes")

    # 2. View: evaluation_grid_track2_variants
    # In the raw grid, TP, FP, FN, TN, Recall, Precision reflect caller call events
    view_t2_sql = f"""
    CREATE VIEW IF NOT EXISTS evaluation_grid_track2_variants AS
    SELECT 
        {meta_str},
        TP AS TP_Variants,
        FP AS FP_Variants,
        FN AS FN_Variants,
        TN AS TN_Variants,
        (CAST(TP AS INTEGER) + CAST(FP AS INTEGER)) AS Total_Variants,
        Recall AS Recall_variants,
        Precision AS Precision_variants,
        F_2 AS F_2_variants,
        Matthews_Correlation_Coefficient AS Matthews_Correlation_Coefficient_variants,
        Specificity AS Specificity_variants,
        False_Positive_Rate AS False_Positive_Rate_variants,
        False_Negative_Rate AS False_Negative_Rate_variants
    FROM evaluation_grid;
    """
    c.execute("DROP VIEW IF EXISTS evaluation_grid_track2_variants;")
    c.execute(view_t2_sql)
    print("  -> Created view: evaluation_grid_track2_variants")

    # 3. View: evaluation_grid_dual_track
    view_dt_sql = f"""
    CREATE VIEW IF NOT EXISTS evaluation_grid_dual_track AS
    SELECT 
        {meta_str},
        -- Track 1: Probe-Level Metrics
        TP_Probes,
        FP_Probes,
        FN_Probes,
        TN_Probes,
        Total_Probes,
        Recall AS Recall_probes,
        Precision AS Precision_probes,
        F_2 AS F_2_probes,
        Matthews_Correlation_Coefficient AS Matthews_Correlation_Coefficient_probes,
        Specificity AS Specificity_probes,
        False_Positive_Rate AS False_Positive_Rate_probes,
        False_Negative_Rate AS False_Negative_Rate_probes,
        -- Track 2: Variant-Level Metrics
        TP AS TP_Variants,
        FP AS FP_Variants,
        FN AS FN_Variants,
        TN AS TN_Variants,
        (CAST(TP AS INTEGER) + CAST(FP AS INTEGER)) AS Total_Variants,
        Recall AS Recall_variants,
        Precision AS Precision_variants,
        F_2 AS F_2_variants,
        Matthews_Correlation_Coefficient AS Matthews_Correlation_Coefficient_variants,
        Specificity AS Specificity_variants,
        False_Positive_Rate AS False_Positive_Rate_variants,
        False_Negative_Rate AS False_Negative_Rate_variants
    FROM evaluation_grid;
    """
    c.execute("DROP VIEW IF EXISTS evaluation_grid_dual_track;")
    c.execute(view_dt_sql)
    print("  -> Created view: evaluation_grid_dual_track")

    conn.commit()
    conn.close()

if __name__ == "__main__":
    for p in DB_PATHS:
        setup_dual_tracks(p)
    print("All dual-track views successfully configured.")
