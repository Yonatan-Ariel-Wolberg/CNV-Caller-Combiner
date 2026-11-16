#!/usr/bin/env python3
"""
query_manifest.py

Interactive and programmatic SQL query interface for the CNV Caller Combinatorial Database.
Supports querying both:
  - 'manifest' (6,984 pipeline configuration workflows)
  - 'evaluation_grid' (83,808 stratified evaluation cells across DEL/DUP/Total and Small/Mid/Large/Total)

Usage:
  # 1. Query evaluation grid for Quadrumvirate across all 12 strata in Suite A1:
  python3 bin/query_manifest.py --grid --suite "Suite A1" --caller "CANOES,CNVkit,GATK-gCNV,ExomeDepth" --min-k 2

  # 2. Filter by CNV Type and Size Stratum:
  python3 bin/query_manifest.py --grid --suite "Suite A1" --cnv-type "DEL" --size "Small"

  # 3. Arbitrary SQL query:
  python3 bin/query_manifest.py --sql "SELECT * FROM evaluation_grid WHERE CNV_Type = 'DEL' AND Size_Stratum LIKE 'Small%' AND Min_K = 2 LIMIT 10"
"""

import os
import sys
import argparse
import sqlite3
import pandas as pd

DEFAULT_DB = "/home/ywolberg/CNV-Caller-Combiner/data/cnv_benchmark_manifest.sqlite"

def main():
    parser = argparse.ArgumentParser(description="Query CNV Benchmark Combinatorial Database")
    parser.add_argument("--db", default=DEFAULT_DB, help="Path to SQLite database")
    parser.add_argument("--grid", action="store_true", help="Query the 83,808-row 'evaluation_grid' table instead of 'manifest'")
    parser.add_argument("--sql", help="Arbitrary SQL query to execute")
    parser.add_argument("--suite", help="Filter by Thesis_Suite_Code (e.g. 'Suite A1')")
    parser.add_argument("--qc-mode", help="Filter by Cohort_QC_Mode")
    parser.add_argument("--bed", help="Filter by Target_BED ('Control' or 'Mosdepth')")
    parser.add_argument("--merger", help="Filter by Merger ('Truvari' or 'SURVIVOR')")
    parser.add_argument("--profile", help="Filter by Filtering_Profile ('Balanced', 'Max Sensitivity', 'High Precision')")
    parser.add_argument("--min-k", type=int, help="Filter by Min_K (1-6)")
    parser.add_argument("--caller", help="Substring match on Callers (e.g. 'CANOES', 'GATK-gCNV')")
    parser.add_argument("--type", help="Filter by Caller_Type ('Ensemble', 'Standalone', 'ML-Prioritised')")
    parser.add_argument("--cnv-type", help="Filter by CNV_Type ('DEL', 'DUP', 'Total CNVs') (Grid only)")
    parser.add_argument("--size", help="Filter by Size_Stratum ('Small', 'Mid-Size', 'Large', 'Total CNVs') (Grid only)")
    parser.add_argument("--limit", type=int, default=50, help="Max rows to display (default: 50)")
    parser.add_argument("--out", help="Path to export results (TSV or CSV)")

    args = parser.parse_args()

    if not os.path.exists(args.db):
        print(f"Error: Database not found at {args.db}", file=sys.stderr)
        sys.exit(1)

    conn = sqlite3.connect(args.db)
    table_name = "evaluation_grid" if args.grid or args.cnv_type or args.size else "manifest"

    if args.sql:
        query = args.sql
    else:
        conditions = []
        if args.suite: conditions.append(f"Thesis_Suite_Code = '{args.suite}'")
        if args.qc_mode: conditions.append(f"Cohort_QC_Mode = '{args.qc_mode}'")
        if args.bed: conditions.append(f"Target_BED = '{args.bed}'")
        if args.merger: conditions.append(f"Merger = '{args.merger}'")
        if args.profile: conditions.append(f"Filtering_Profile = '{args.profile}'")
        if args.min_k is not None: conditions.append(f"Min_K = {args.min_k}")
        if args.caller: conditions.append(f"Callers LIKE '%{args.caller}%'")
        if args.type: conditions.append(f"Caller_Type = '{args.type}'")
        if args.cnv_type: conditions.append(f"CNV_Type = '{args.cnv_type}'")
        if args.size: conditions.append(f"Size_Stratum LIKE '{args.size}%'")

        where_clause = " WHERE " + " AND ".join(conditions) if conditions else ""
        query = f"SELECT * FROM {table_name}{where_clause} LIMIT {args.limit}"

    df = pd.read_sql_query(query, conn)
    conn.close()

    if args.out:
        sep = "\t" if args.out.endswith(".tsv") else ","
        df.to_csv(args.out, sep=sep, index=False)
        print(f"Exported {len(df)} rows to {args.out}")
    else:
        pd.set_option('display.max_columns', None)
        pd.set_option('display.width', 1000)
        print(df.to_string(index=False))
        print(f"\n[Returned {len(df)} row(s) from table '{table_name}']")

if __name__ == "__main__":
    main()
