#!/usr/bin/env python3
"""
query_manifest.py

Interactive and programmatic SQL query interface for the CNV Caller Combinatorial Database.

Usage:
  # 1. Run raw SQL query:
  python3 bin/query_manifest.py --sql "SELECT * FROM manifest WHERE Thesis_Suite_Code = 'Suite A1' AND Min_K = 2 LIMIT 10"

  # 2. Filter by parameters:
  python3 bin/query_manifest.py --suite "Suite A1" --min-k 2 --caller "GATK-gCNV"

  # 3. Export filtered subset to CSV/TSV:
  python3 bin/query_manifest.py --suite "Suite A1" --out filtered.tsv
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
    parser.add_argument("--sql", help="Arbitrary SQL query to execute")
    parser.add_argument("--suite", help="Filter by Thesis_Suite_Code (e.g. 'Suite A1')")
    parser.add_argument("--qc-mode", help="Filter by Cohort_QC_Mode")
    parser.add_argument("--bed", help="Filter by Target_BED ('Control' or 'Mosdepth')")
    parser.add_argument("--merger", help="Filter by Merger ('Truvari' or 'SURVIVOR')")
    parser.add_argument("--profile", help="Filter by Filtering_Profile ('Balanced', 'Max Sensitivity', 'High Precision')")
    parser.add_argument("--min-k", type=int, help="Filter by Min_K (1-6)")
    parser.add_argument("--caller", help="Substring match on Callers (e.g. 'CANOES', 'GATK-gCNV')")
    parser.add_argument("--type", help="Filter by Caller_Type ('Ensemble', 'Standalone', 'ML-Prioritised')")
    parser.add_argument("--limit", type=int, default=50, help="Max rows to display (default: 50)")
    parser.add_argument("--out", help="Path to export results (TSV or CSV)")

    args = parser.parse_args()

    if not os.path.exists(args.db):
        print(f"Error: Database not found at {args.db}", file=sys.stderr)
        sys.exit(1)

    conn = sqlite3.connect(args.db)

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

        where_clause = " WHERE " + " AND ".join(conditions) if conditions else ""
        query = f"SELECT * FROM manifest{where_clause} LIMIT {args.limit}"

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
        print(f"\n[Returned {len(df)} row(s)]")

if __name__ == "__main__":
    main()
