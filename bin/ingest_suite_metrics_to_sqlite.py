#!/usr/bin/env python3
"""
ingest_suite_metrics_to_sqlite.py

Dynamically ingests genuine Dual-Track (Probe-Level + Discrete Variant-Level) empirical
benchmark metrics into cnv_benchmark_manifest.sqlite -> evaluation_grid.

Modes:
  1. Per-Suite Live Mode (called at the end of each suite run in SBATCH):
     python3 bin/ingest_suite_metrics_to_sqlite.py \
       --suite-dir "$CNV_SCRATCH_ROOT/asymmetric-penalised-12-suites-90samples/control/balanced_truvari" \
       --suite-code "Suite A1" \
       --qc-mode "Cohort QC Penalised"

  2. Bulk Sync Mode (syncs stratified dual-track metrics TSV into SQLite):
     python3 bin/ingest_suite_metrics_to_sqlite.py \
       --sync-tsv data/pipeline_results/all_suites_combinations_stratified_metrics.tsv
"""

import os
import sys
import argparse
import itertools
import sqlite3
import pandas as pd

# Import sibling evaluation and dual-track SQL view modules from bin/.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import evaluate_all_suites_combinations_stratified as ev
import create_dual_track_benchmark_views as dtv

# Default path to the master benchmark manifest SQLite database.
REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_DB = os.environ.get(
    "CNV_BENCHMARK_DB",
    os.path.join(REPO_ROOT, "data", "cnv_benchmark_manifest.sqlite"),
)

# Map short caller abbreviations back to canonical database caller names and ordering.
CALLER_ABBR_MAP = {
    "CAN": "CANOES",
    "CLM": "CLAMMS",
    "XHM": "XHMM",
    "XHMM": "XHMM",
    "CNV": "CNVkit",
    "GATK": "GATK-gCNV",
    "GCNV": "GATK-gCNV",
    "ED": "ExomeDepth",
}
# Canonical 6-caller ordering used to normalise ensemble database lookup keys.
ENSEMBLE_ORDER = ["CANOES", "CLAMMS", "XHMM", "CNVkit", "GATK-gCNV", "ExomeDepth"]


def map_abbr_callers(entity_name):
    """Expand abbreviated caller lists (e.g. 'CAN + ED') into canonical comma-separated database keys."""
    # Split either comma- or plus-delimited caller lists and translate short abbreviations.
    parts = [p.strip() for p in entity_name.replace(",", "+").split("+") if p.strip()]
    mapped = [CALLER_ABBR_MAP.get(p, p) for p in parts]
    # Sort local caller combinations in canonical ENSEMBLE_ORDER so SQLite key lookups match exactly.
    if all(m in ENSEMBLE_ORDER for m in mapped):
        mapped = sorted(mapped, key=lambda x: ENSEMBLE_ORDER.index(x))
    return ",".join(mapped)


def map_strata_code(strata_str):
    """Normalise short or lowercase size-stratum strings to canonical SQLite Size_Stratum labels."""
    # Map shorthand TSV stratum tokens onto the exact strings stored in evaluation_grid.
    s = strata_str.lower().strip()
    if "small" in s:
        return "Small (<10 kb)"
    if "mid" in s:
        return "Mid-Size (10-100 kb)"
    if "large" in s:
        return "Large (>=100 kb)"
    # Default unrecognised or aggregate size labels cleanly to Total CNVs.
    return "Total CNVs"


def _val(v, is_int=False):
    """Convert a pandas/NumPy scalar into a native Python int/float or SQL None."""
    # Preserve pandas NaN/None as SQL NULL so missing Track 2 or CatBoost metrics never become 0.
    if v is None or pd.isna(v):
        return None
    # Cast explicitly to Python int or float so sqlite3 never stores raw NumPy blobs.
    return int(v) if is_int else float(v)


def sync_from_tsv(tsv_path, db_path, qc_mode_override=None):
    """Bulk-update evaluation_grid in SQLite from a stratified dual-track TSV and refresh wide views."""
    # Abort early if the source metrics TSV does not exist.
    if not os.path.exists(tsv_path):
        print(f"Error: TSV file {tsv_path} does not exist.", file=sys.stderr)
        sys.exit(1)

    # Ensure evaluation_grid enforces strict INTEGER count affinity before running bulk updates.
    conn = sqlite3.connect(db_path)
    ev.rebuild_sqlite_integer_schema(conn)
    df_tsv = pd.read_csv(tsv_path, sep="\t")
    print(f"Loaded {len(df_tsv):,} empirical metric rows from {tsv_path}")

    # Open cursor and accumulate parameterised UPDATE tuples for a single atomic executemany call.
    cursor = conn.cursor()
    update_rows = []

    # Normalise each TSV row into a parameterised UPDATE tuple matching evaluation_grid's key columns.
    for r in df_tsv.to_dict("records"):
        # Resolve Cohort_QC_Mode from CLI override, explicit column, or legacy QC_Gated boolean flag.
        qc_mode = qc_mode_override or r.get("Cohort_QC_Mode")
        if not qc_mode or pd.isna(qc_mode):
            qc_mode = "Cohort QC Enabled" if bool(r.get("QC_Gated", True)) else "Cohort QC Disabled"

        # Resolve Thesis_Suite_Code (Suite A1..B6) from the explicit column or legacy Suite string.
        suite_code = r.get("Thesis_Suite_Code")
        if not suite_code or pd.isna(suite_code):
            suite_raw = str(r.get("Suite", ""))
            for code in [f"Suite A{i}" for i in range(1, 7)] + [f"Suite B{i}" for i in range(1, 7)]:
                prefix = code.replace("Suite ", "")
                if suite_raw.startswith(prefix) or f"_{prefix}_" in suite_raw:
                    suite_code = code
                    break
        # Skip rows whose suite identifier does not map to any canonical Suite A1..B6 code.
        if not suite_code:
            continue

        # Normalise composite lookup keys (Callers, Size_Stratum, CNV_Type, Min_K) for SQLite matching.
        callers = str(r.get("Callers", "")).strip() or map_abbr_callers(str(r.get("Entity_Name", "")))
        size_stratum = str(r.get("Size_Stratum", "")).strip() or map_strata_code(str(r.get("Strata", "Total")))
        cnv_type = str(r.get("CNV_Type", "Total CNVs")).strip()
        min_k = int(r.get("Min_K", 1))

        # Extract Track 1 probe confusion counts and compute Total_Probes if omitted in legacy exports.
        tp_p = _val(r.get("TP_Probes", r.get("TP")), True)
        fp_p = _val(r.get("FP_Probes", r.get("FP")), True)
        fn_p = _val(r.get("FN_Probes", r.get("FN")), True)
        tn_p = _val(r.get("TN_Probes", r.get("TN")), True)
        tot_p = _val(r.get("Total_Probes"), True)
        if tot_p is None and all(x is not None for x in (tp_p, fp_p, fn_p, tn_p)):
            tot_p = tp_p + fp_p + fn_p + tn_p

        # Extract genuine Track 2 discrete variant counts (remains NULL when absent).
        tp_v = _val(r.get("TP_Variants"), True)
        fp_v = _val(r.get("FP_Variants"), True)
        fn_v = _val(r.get("FN_Variants"), True)
        det_v = _val(r.get("Detected_Truth_Variants"), True)
        tot_tv = _val(r.get("Total_Truth_Variants"), True)

        # Extract derived Track 1 probe rates.
        rec = _val(r.get("Recall"))
        prec = _val(r.get("Precision"))
        f2 = _val(r.get("F2", r.get("F2_Score")))
        mcc = _val(r.get("MCC"))
        spec = _val(r.get("Specificity"))
        fpr = _val(r.get("FPR"))
        fnr = _val(r.get("FNR"))

        # Bind canonical and aliased Track 1/Track 2 fields followed by the 6 WHERE-clause key columns.
        update_rows.append((
            tp_p, fp_p, fn_p, tn_p, tot_p,
            tp_p, fp_p, fn_p, tn_p,
            rec, prec, f2, f2, mcc, mcc, spec, rec, spec, fpr, fpr, fnr, fnr,
            tp_v, fp_v, fn_v, det_v, tot_tv,
            _val(r.get("Recall_Variants")), _val(r.get("Precision_Variants")),
            _val(r.get("F1_Variants")), _val(r.get("F2_Variants")),
            suite_code, qc_mode, callers, min_k, size_stratum, cnv_type,
        ))

    # Apply all metric updates in a single transaction, then rebuild wide tables and dual-track views.
    cursor.executemany("""
        UPDATE evaluation_grid
        SET TP_Probes = ?, FP_Probes = ?, FN_Probes = ?, TN_Probes = ?, Total_Probes = ?,
            TP = ?, FP = ?, FN = ?, TN = ?,
            Recall = ?, Precision = ?, F2_Score = ?, F_2 = ?,
            MCC = ?, Matthews_Correlation_Coefficient = ?, Specificity = ?, TPR = ?, TNR = ?,
            False_Positive_Rate = ?, FPR = ?, False_Negative_Rate = ?, FNR = ?,
            TP_Variants = ?, FP_Variants = ?, FN_Variants = ?,
            Detected_Truth_Variants = ?, Total_Truth_Variants = ?,
            Recall_Variants = ?, Precision_Variants = ?, F1_Variants = ?, F2_Variants = ?
        WHERE Thesis_Suite_Code = ?
          AND Cohort_QC_Mode = ?
          AND Callers = ?
          AND Min_K = ?
          AND Size_Stratum = ?
          AND CNV_Type = ?
    """, update_rows)
    # Commit transaction and refresh derived wide summary tables and SQLite dual-track views.
    conn.commit()
    n_updated = cursor.rowcount
    conn.close()
    ev.rebuild_wide_and_views(db_path)
    print(f"Successfully updated {n_updated:,} evaluation cells in SQLite from TSV!")


def ingest_single_suite(suite_dir, suite_code, qc_mode, db_path, restrict_to_truth_samples=True):
    """Computes genuine Dual-Track metrics directly from a completed suite directory and upserts into SQLite."""
    # Verify that the completed suite contains comparative evaluation BED outputs.
    comp_dir = os.path.join(suite_dir, "evaluate-results", "comparative")
    if not os.path.isdir(comp_dir):
        print(f"Error: comparative results directory not found at {comp_dir}", file=sys.stderr)
        sys.exit(1)

    # Detect whether this suite targets Mosdepth Consensus (Suite B*) or Sanger Control (Suite A*).
    is_mos = suite_code.strip().startswith("Suite B") or ("mosdepth" in suite_dir.lower())
    # Resolve truth set, sample ID map, target probe BED, and matching DRAGEN comparator CSV.
    scratch_root = os.environ.get("CNV_SCRATCH_ROOT", os.path.join(REPO_ROOT, "scratch"))
    ddd_root = os.environ.get("DDD_UK_DATA_ROOT", os.path.join(scratch_root, "DECIPHERING_DD_DATA", "DDD_UK_DATA"))
    dragen_root = os.environ.get(
        "DRAGEN_E2E_DIR",
        os.path.join(os.path.dirname(REPO_ROOT), "external_dragen_eval", "ddd-test", "100x-ddduk-run", "filter-merge-freq", "results_e2e_comparison"),
    )
    # Resolve EGAF->EGAN sample mapping path with fallback to legacy sample_mapping.map.
    map_file = os.environ.get(
        "SAMPLE_MAP_FILE",
        os.path.join(ddd_root, "DDDUK-MAP", "EGAF-EGAN-ddduk.map"),
    )
    if not os.path.exists(map_file):
        map_file = os.path.join(ddd_root, "DDDUK-MAP", "sample_mapping.map")
    # Resolve gold-standard HG38 truth BED coordinates.
    truth_bed = os.environ.get(
        "DDD_TRUTH_BED",
        os.path.join(ddd_root, "ddduk-truthset-cnvs", "hg38-ddduk-ega-cnv-truthset.bed"),
    )
    # Pair Mosdepth Consensus suites with the karyotypic consensus BED and Control suites with Sanger probes.
    probes_bed = (
        os.environ.get(
            "PROBES_MOS_BED",
            os.path.join(scratch_root, "qc-gated-cnv-combiner", "mosdepth_consensus", "consensus_bed", "ddduk_karyotypic_consensus.bed"),
        )
        if is_mos
        else os.environ.get("PROBES_CTRL_BED", "/path/to/references/ddd/data/resources/canoes/probes_sanger.bed")
    )
    # Select the matching commercial DRAGEN comparator callset for Control vs Mosdepth evaluation.
    dragen_csv = (
        os.path.join(dragen_root, "Mosdepth", "cohort_merged", "DDD_Cohort_Rare_CNVs.csv")
        if is_mos
        else os.path.join(dragen_root, "Control", "cohort_merged", "DDD_Cohort_Rare_CNVs.csv")
    )

    # Load capture targets and project gold-standard truth CNVs into probe and discrete-interval caches.
    id_map = ev.load_map_file(map_file)
    total_p, probes_lookup, _ = ev.load_probes(probes_bed)
    truth_df = pd.read_csv(truth_bed, sep="\t", header=None, comment="#", usecols=[0, 1, 2, 3, 4])
    truth_df.columns = ["chr", "start", "end", "type", "sample"]
    truth_df["chr"] = truth_df["chr"].apply(ev.norm_chrom)
    truth_df["type"] = truth_df["type"].apply(ev.norm_type)
    truth_df["sample_norm"] = truth_df["sample"].apply(lambda s: id_map.get(str(s).strip(), str(s).strip()))

    # Index only baited DEL/DUP truth events per sample across size strata and Total CNVs.
    truth_p, truth_iv = {}, {}
    for sample, s_grp in truth_df.groupby("sample_norm"):
        truth_p[sample] = {"DEL": {b: set() for b in ev.STRATA_LIST}, "DUP": {b: set() for b in ev.STRATA_LIST}}
        truth_iv[sample] = {"DEL": [], "DUP": []}
        # Project each DEL/DUP truth event onto capture probes and bin by genomic span.
        for t_idx, r in s_grp.iterrows():
            c_type = r["type"]
            if c_type not in ("DEL", "DUP"):
                continue
            p_set = ev.get_probe_indices(r["chr"], int(r["start"]), int(r["end"]), probes_lookup)
            # Retain strictly baited truth variants so exome recall denominators stay apples-to-apples.
            if p_set:
                sz = ev.size_bin_of(int(r["end"]) - int(r["start"]))
                truth_p[sample][c_type][sz].update(p_set)
                truth_p[sample][c_type]["total"].update(p_set)
                truth_iv[sample][c_type].append((r["chr"], int(r["start"]), int(r["end"]), sz, frozenset(p_set), int(t_idx)))

    # Parse DRAGEN comparator calls and run the full 194-configuration dual-track evaluation.
    drag_p, drag_iv = ev.parse_dragen_csv(dragen_csv, id_map, probes_lookup)
    all_subsets = [c_t for r in range(1, 7) for c_t in itertools.combinations(ev.CANONICAL_CALLERS, r)]

    # Evaluate all 192 local subsets x min_k plus DRAGEN and CatBoost directly from suite BEDs.
    res = ev.evaluate_suite_all_combos(
        suite_dir=suite_dir,
        is_mos=is_mos,
        id_map=id_map,
        probes_lookup=probes_lookup,
        total_p=total_p,
        truth_probe_cache=truth_p,
        truth_iv_cache=truth_iv,
        dragen_p_cache=drag_p,
        dragen_iv_cache=drag_iv,
        all_subsets=all_subsets,
        restrict_to_truth_samples=restrict_to_truth_samples,
    )
    # Exit cleanly without altering SQLite if the suite produced zero caller BED outputs.
    if res is None:
        print(f"Warning: No caller BED records found in {comp_dir}. Skipping SQLite ingestion.")
        return

    # Enumerate the 194 canonical database keys (192 local ensembles + DRAGEN + CatBoost).
    caller_entries = []
    for min_k in range(1, len(ev.CANONICAL_CALLERS) + 1):
        for subset_size in range(min_k, len(ev.CANONICAL_CALLERS) + 1):
            for subset in itertools.combinations(ev.CANONICAL_CALLERS, subset_size):
                caller_entries.append((",".join(subset), min_k, "Ensemble"))
    # Append standalone commercial DRAGEN and Pathway B CatBoost ML database entries.
    caller_entries.append(("DRAGEN Germline Enrichment", 1, "Standalone"))
    caller_entries.append(("6-Caller Union + CatBoost (CANOES, CLAMMS, XHMM, CNVkit, GATK-gCNV, ExomeDepth)", 1, "ML-Prioritised"))

    # Connect to SQLite, verify strict INTEGER schema affinity, and assemble UPDATE rows.
    conn = sqlite3.connect(db_path)
    ev.rebuild_sqlite_integer_schema(conn)
    cur = conn.cursor()

    # Build parameterised UPDATE tuples across all 194 configurations x 3 CNV types x 4 size strata.
    update_rows = []
    for caller_str, min_k, ctype_label in caller_entries:
        for c_type in ("DEL", "DUP", "Total CNVs"):
            for sz in ev.STRATA_LIST:
                # Select the appropriate probe and variant count caches for Ensemble, DRAGEN, or CatBoost.
                if ctype_label == "Ensemble":
                    k_key = (tuple(caller_str.split(",")), min_k, c_type, sz)
                    tp_p, fp_p, fn_p, tn_p = res["ensemble_p"][k_key]
                    tp_v, fp_v, det_v, tot_tv = res["ensemble_v"][k_key]
                elif ctype_label == "Standalone":
                    tp_p, fp_p, fn_p, tn_p = res["dragen_p"][(c_type, sz)]
                    tp_v, fp_v, det_v, tot_tv = res["dragen_v"][(c_type, sz)]
                else:
                    # Leave CatBoost rows untouched/NULL when this suite has no CatBoost predictions.
                    if res["catboost_p"] is None:
                        continue
                    tp_p, fp_p, fn_p, tn_p = res["catboost_p"][(c_type, sz)]
                    tp_v, fp_v, det_v, tot_tv = res["catboost_v"][(c_type, sz)]

                # Compute derived Track 1 and Track 2 rates before binding SQL UPDATE parameters.
                mp = ev.compute_probe_metrics(tp_p, fp_p, fn_p, tn_p)
                mv = ev.compute_variant_metrics(tp_v, fp_v, det_v, tot_tv)
                update_rows.append((
                    int(tp_p), int(fp_p), int(fn_p), int(tn_p), int(tp_p + fp_p + fn_p + tn_p),
                    int(tp_p), int(fp_p), int(fn_p), int(tn_p),
                    round(mp["Recall"], 6), round(mp["Precision"], 6), round(mp["F2"], 6), round(mp["F2"], 6),
                    round(mp["MCC"], 6), round(mp["MCC"], 6), round(mp["Specificity"], 6),
                    round(mp["TPR"], 6), round(mp["TNR"], 6), round(mp["FPR"], 6), round(mp["FPR"], 6),
                    round(mp["FNR"], 6), round(mp["FNR"], 6),
                    mv["TP_Variants"], mv["FP_Variants"], mv["FN_Variants"],
                    mv["Detected_Truth_Variants"], mv["Total_Truth_Variants"],
                    round(mv["Recall_Variants"], 6), round(mv["Precision_Variants"], 6),
                    round(mv["F1_Variants"], 6), round(mv["F2_Variants"], 6),
                    suite_code.strip(), qc_mode.strip(), caller_str, int(min_k), ev.STRATA_MAP[sz], c_type,
                ))

    # Commit the suite's empirical metrics and regenerate wide tables plus dual-track SQL views.
    cur.executemany("""
        UPDATE evaluation_grid
        SET TP_Probes = ?, FP_Probes = ?, FN_Probes = ?, TN_Probes = ?, Total_Probes = ?,
            TP = ?, FP = ?, FN = ?, TN = ?,
            Recall = ?, Precision = ?, F2_Score = ?, F_2 = ?,
            MCC = ?, Matthews_Correlation_Coefficient = ?, Specificity = ?, TPR = ?, TNR = ?,
            False_Positive_Rate = ?, FPR = ?, False_Negative_Rate = ?, FNR = ?,
            TP_Variants = ?, FP_Variants = ?, FN_Variants = ?,
            Detected_Truth_Variants = ?, Total_Truth_Variants = ?,
            Recall_Variants = ?, Precision_Variants = ?, F1_Variants = ?, F2_Variants = ?
        WHERE Thesis_Suite_Code = ?
          AND Cohort_QC_Mode = ?
          AND Callers = ?
          AND Min_K = ?
          AND Size_Stratum = ?
          AND CNV_Type = ?
    """, update_rows)
    # Persist SQLite changes and refresh downstream wide summary tables and dual-track SQL views.
    conn.commit()
    print(f"Ingested {suite_code} ({qc_mode}, N={res['n_samples']}): updated {cur.rowcount:,} rows in {db_path}")
    conn.close()
    ev.rebuild_wide_and_views(db_path)


def main():
    """Parse CLI arguments and dispatch either bulk TSV sync or single-suite live SQLite ingestion."""
    # Register SQLite path, single-suite arguments, bulk TSV sync flag, and cohort-scope toggle.
    parser = argparse.ArgumentParser(description="Ingest Dual-Track Empirical Metrics into SQLite Database")
    parser.add_argument("--db", default=DEFAULT_DB, help="Path to SQLite database")
    parser.add_argument("--suite-dir", help="Path to completed suite results directory")
    parser.add_argument("--suite-code", help="Thesis Suite Code (e.g. 'Suite A1')")
    parser.add_argument("--qc-mode", default="Cohort QC Penalised", help="Cohort QC Mode")
    parser.add_argument("--sync-tsv", help="Bulk sync from existing dual-track metrics TSV")
    parser.add_argument("--all-called-samples", action="store_true", default=False,
                        help="Evaluate all called cohort samples instead of restricting to truth-carrier samples")
    args = parser.parse_args()

    # Dispatch to the selected ingestion mode, or print usage guidance when flags are incomplete.
    if args.sync_tsv:
        sync_from_tsv(args.sync_tsv, args.db)
    # Execute single-suite ingestion when both --suite-dir and --suite-code are provided.
    elif args.suite_dir and args.suite_code:
        ingest_single_suite(
            args.suite_dir, args.suite_code, args.qc_mode, args.db,
            restrict_to_truth_samples=not args.all_called_samples,
        )
    else:
        parser.print_help()


# Invoke CLI ingestion entrypoint when executed directly.
if __name__ == "__main__":
    main()
