#!/usr/bin/env python3
"""
create_dual_track_benchmark_views.py

Creates strictly separated, schema-harmonized Dual-Track SQL views across both benchmark
manifest databases:
  1. data/cnv_benchmark_manifest.sqlite
  2. data/1kgp_benchmark_manifest.sqlite

STRICT INTEGRITY GUARANTEES:
  - Track 1 (evaluation_grid_track1_probes): Probe-level counts & rates ONLY (*_probes).
  - Track 2 (evaluation_grid_track2_variants): Genuine discrete variant-level counts
    (TP_Variants, FP_Variants, FN_Variants, Detected_Truth_Variants, Total_Truth_Variants)
    & genuine variant-level rates (Recall_variants, Precision_variants, F1_variants, F2_variants).
    NEVER aliases probe counts as variants and NEVER reports fake probe-space TN_Variants!
  - Unified Dual-Track View (evaluation_grid_dual_track): Identical column naming across
    both DDD-UK and 1KGP databases (Recall_probes / Precision_probes alongside Recall_variants /
    Precision_variants) for seamless cross-cohort queries.
"""

import sqlite3
import os

# Resolve the two canonical benchmark SQLite databases (DDD-UK and 1KGP) relative to the repo root.
REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DB_PATHS = [
    os.path.join(REPO_ROOT, "data", "cnv_benchmark_manifest.sqlite"),
    os.path.join(REPO_ROOT, "data", "1kgp_benchmark_manifest.sqlite"),
]


def setup_dual_tracks(db_path):
    """Create harmonised Track 1 (probe), Track 2 (variant), and combined dual-track views in SQLite."""
    # Skip databases that have not yet been generated on this host.
    if not os.path.exists(db_path):
        print(f"Skipping non-existent DB: {db_path}")
        return

    print(f"Configuring genuine dual-track SQL views on: {db_path}")
    conn = sqlite3.connect(db_path)
    c = conn.cursor()

    # Inspect evaluation_grid columns to adapt metadata selection between 1KGP and DDD-UK schemas.
    c.execute("PRAGMA table_info(evaluation_grid)")
    cols = {r[1] for r in c.fetchall()}

    # 1KGP databases include a Population column; DDD-UK databases use Cohort_QC_Mode and Suite_ID.
    is_1kgp = "Population" in cols
    if is_1kgp:
        meta_cols = [
            "Evaluation_ID", "Config_ID", "Cohort", "Population", "Pipeline_Name",
            "Pipeline_Type", "Callers", "Subset_Size", "Min_K", "Target_BED",
            "Filtering_Profile", "Merger", "CNV_Type", "Size_Stratum", "Stratum_Code",
        ]
    else:
        meta_cols = [
            "Evaluation_ID", "Config_ID", "Cohort_QC_Mode", "Suite_ID", "Thesis_Suite_Code",
            "Target_BED", "Filtering_Profile", "Merger", "Combo_ID", "Caller_Type",
            "Callers", "Subset_Size", "Min_K", "CNV_Type", "Size_Stratum", "Stratum_Code",
        ]
    # Join selected metadata columns into a reusable SELECT projection clause.
    meta_str = ", ".join(meta_cols)

    # Resolve genuine Track 2 variant columns (falling back to NULL if table not yet populated with Track 2)
    # Never alias probe-level counts into variant columns when Track 2 has not been computed.
    tp_v_expr = "TP_Variants" if "TP_Variants" in cols else "NULL"
    fp_v_expr = "FP_Variants" if "FP_Variants" in cols else "NULL"
    fn_v_expr = "FN_Variants" if "FN_Variants" in cols else "NULL"
    det_v_expr = "Detected_Truth_Variants" if "Detected_Truth_Variants" in cols else "NULL"
    tot_tv_expr = "Total_Truth_Variants" if "Total_Truth_Variants" in cols else "NULL"
    rec_v_expr = "Recall_Variants" if "Recall_Variants" in cols else "NULL"
    prec_v_expr = "Precision_Variants" if "Precision_Variants" in cols else "NULL"
    f1_v_expr = "F1_Variants" if "F1_Variants" in cols else "NULL"
    f2_v_expr = "F2_Variants" if "F2_Variants" in cols else "NULL"

    # 1. Track 1: Probe-Level View exposing integer probe counts and *_probes classification rates.
    # Casting probe counts to INTEGER protects downstream queries against legacy TEXT-typed columns.
    c.execute("DROP VIEW IF EXISTS evaluation_grid_track1_probes")
    c.execute(f"""
        CREATE VIEW evaluation_grid_track1_probes AS
        SELECT
            {meta_str},
            CAST(TP_Probes AS INTEGER) AS TP_Probes,
            CAST(FP_Probes AS INTEGER) AS FP_Probes,
            CAST(FN_Probes AS INTEGER) AS FN_Probes,
            CAST(TN_Probes AS INTEGER) AS TN_Probes,
            CAST(Total_Probes AS INTEGER) AS Total_Probes,
            Recall AS Recall_probes,
            Precision AS Precision_probes,
            F_2 AS F_2_probes,
            Matthews_Correlation_Coefficient AS Matthews_Correlation_Coefficient_probes,
            Specificity AS Specificity_probes,
            False_Positive_Rate AS False_Positive_Rate_probes,
            False_Negative_Rate AS False_Negative_Rate_probes
        FROM evaluation_grid;
    """)

    # 2. Track 2: Genuine Discrete Variant-Level View (strictly distinct from Probe-Level).
    # Total_Called_Variants is derived as TP_Variants + FP_Variants only when both counts are non-NULL.
    c.execute("DROP VIEW IF EXISTS evaluation_grid_track2_variants")
    c.execute(f"""
        CREATE VIEW evaluation_grid_track2_variants AS
        SELECT
            {meta_str},
            CAST({tp_v_expr} AS INTEGER) AS TP_Variants,
            CAST({fp_v_expr} AS INTEGER) AS FP_Variants,
            CAST({fn_v_expr} AS INTEGER) AS FN_Variants,
            CAST({det_v_expr} AS INTEGER) AS Detected_Truth_Variants,
            CAST({tot_tv_expr} AS INTEGER) AS Total_Truth_Variants,
            CASE
                WHEN {tp_v_expr} IS NOT NULL AND {fp_v_expr} IS NOT NULL
                THEN CAST({tp_v_expr} AS INTEGER) + CAST({fp_v_expr} AS INTEGER)
                ELSE NULL
            END AS Total_Called_Variants,
            {rec_v_expr} AS Recall_variants,
            {prec_v_expr} AS Precision_variants,
            {f1_v_expr} AS F1_variants,
            {f2_v_expr} AS F_2_variants
        FROM evaluation_grid;
    """)

    # 3. Unified Side-by-Side Dual-Track View (harmonized column names across DDD-UK and 1KGP).
    # Exposes both Track 1 (*_probes) and Track 2 (*_variants) metrics on each evaluation row.
    c.execute("DROP VIEW IF EXISTS evaluation_grid_dual_track")
    c.execute(f"""
        CREATE VIEW evaluation_grid_dual_track AS
        SELECT
            {meta_str},
            CAST(TP_Probes AS INTEGER) AS TP_Probes,
            CAST(FP_Probes AS INTEGER) AS FP_Probes,
            CAST(FN_Probes AS INTEGER) AS FN_Probes,
            CAST(TN_Probes AS INTEGER) AS TN_Probes,
            CAST(Total_Probes AS INTEGER) AS Total_Probes,
            Recall AS Recall_probes,
            Precision AS Precision_probes,
            F_2 AS F_2_probes,
            Matthews_Correlation_Coefficient AS Matthews_Correlation_Coefficient_probes,
            Specificity AS Specificity_probes,
            False_Positive_Rate AS False_Positive_Rate_probes,
            False_Negative_Rate AS False_Negative_Rate_probes,
            CAST({tp_v_expr} AS INTEGER) AS TP_Variants,
            CAST({fp_v_expr} AS INTEGER) AS FP_Variants,
            CAST({fn_v_expr} AS INTEGER) AS FN_Variants,
            CAST({det_v_expr} AS INTEGER) AS Detected_Truth_Variants,
            CAST({tot_tv_expr} AS INTEGER) AS Total_Truth_Variants,
            {rec_v_expr} AS Recall_variants,
            {prec_v_expr} AS Precision_variants,
            {f1_v_expr} AS F1_variants,
            {f2_v_expr} AS F_2_variants
        FROM evaluation_grid;
    """)

    # Commit view DDL changes and release the SQLite connection cleanly.
    conn.commit()
    conn.close()
    print(f"  -> Configured harmonized dual-track views in {os.path.basename(db_path)}")


# Configure dual-track SQL views across every present benchmark database when run directly.
if __name__ == "__main__":
    for p in DB_PATHS:
        setup_dual_tracks(p)
    print("All dual-track views successfully configured.")
