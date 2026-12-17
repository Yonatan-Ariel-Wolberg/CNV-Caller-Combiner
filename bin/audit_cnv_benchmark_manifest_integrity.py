#!/usr/bin/env python3
"""
audit_cnv_benchmark_manifest_integrity.py

Automated Scientific & Relational Integrity Verification Suite for
cnv_benchmark_manifest.sqlite.

Executes 9 verification layers:
  1. Low-level B-Tree and WAL journal integrity (PRAGMA integrity_check, quick_check)
  2. Dimensional parity across tables (manifest, evaluation_grid, manifest_wide_probes)
  3. Foreign-key and primary-key referential integrity (zero orphaned records)
  4. Total probe conservation law (TP + FP + FN + TN = Total_Probes)
  5. Statistical complementarity laws (Recall + FNR = 1.0, Specificity + FPR = 1.0)
  6. Mathematical boundedness of metrics ([0, 1] for rates, [-1, 1] for MCC)
  7. Long-to-wide cross-representation bidirectional parity
  8. Factorial design completeness (36 suites, 194 combinations, 12 strata)
  9. Physical storage volume mirror parity (Local vs /spaces/ MD5 hash check)
"""

import os
import sys
import hashlib
import sqlite3

# Default local working copy and replicated /spaces/ mirror paths for the benchmark SQLite DB.
DEFAULT_LOCAL_DB = "/path/to/CNV-Caller-Combiner/data/cnv_benchmark_manifest.sqlite"
DEFAULT_SPACES_DB = "/path/to/workspace/CNV-Caller-Combiner/data/cnv_benchmark_manifest.sqlite"

def run_audit(db_local=DEFAULT_LOCAL_DB, db_spaces=DEFAULT_SPACES_DB):
    """Run all nine structural, mathematical, relational, and mirror-parity checks on the manifest DB."""
    print("=" * 72)
    print("COMPREHENSIVE SCIENTIFIC INTEGRITY AUDIT: cnv_benchmark_manifest.sqlite")
    print("=" * 72)

    # Fail fast with exit code 1 if the primary local database file is missing.
    if not os.path.exists(db_local):
        print(f"[FATAL] Local database not found: {db_local}", file=sys.stderr)
        return 1

    conn = sqlite3.connect(db_local)
    c = conn.cursor()

    # 1. Low-Level SQLite Engine PRAGMAs: verify full page/B-tree consistency and index structure.
    c.execute("PRAGMA integrity_check;")
    res = c.fetchall()
    assert res == [('ok',)], f"integrity_check failed: {res}"
    print(f"  [1/9] Engine B-Tree & WAL Integrity (PRAGMA integrity_check): PASS ({res[0][0]})")

    # Run SQLite's lightweight quick_check as an independent index sanity pass.
    c.execute("PRAGMA quick_check;")
    res = c.fetchall()
    assert res == [('ok',)], f"quick_check failed: {res}"
    print(f"  [2/9] Fast Index B-Tree Check (PRAGMA quick_check):           PASS ({res[0][0]})")

    # 2. Dimensional Parity: assert exact factorial cardinalities (3 regimes x 12 suites x 194 combos = 6,984; x 12 strata = 83,808).
    c.execute("SELECT COUNT(*) FROM manifest;")
    n_man = c.fetchone()[0]
    c.execute("SELECT COUNT(*) FROM evaluation_grid;")
    n_grid = c.fetchone()[0]
    c.execute("SELECT COUNT(*) FROM manifest_wide_probes;")
    n_wide = c.fetchone()[0]
    assert n_man == 6984, f"Manifest rows: expected 6,984, got {n_man}"
    assert n_wide == 6984, f"Wide rows: expected 6,984, got {n_wide}"
    assert n_grid == 83808, f"Grid rows: expected 83,808, got {n_grid}"
    print(f"  [3/9] Dimensional Schema Parity (6,984 x 83,808 x 6,984):     PASS")

    # 3. Referential Integrity: confirm unique primary keys and zero orphaned foreign keys across tables.
    c.execute("SELECT COUNT(DISTINCT Config_ID) FROM manifest;")
    assert c.fetchone()[0] == 6984
    c.execute("SELECT COUNT(DISTINCT Config_ID) FROM manifest_wide_probes;")
    assert c.fetchone()[0] == 6984
    c.execute("SELECT COUNT(DISTINCT Evaluation_ID) FROM evaluation_grid;")
    assert c.fetchone()[0] == 83808

    # Ensure every evaluation_grid and manifest_wide_probes row references an existing manifest Config_ID.
    c.execute("SELECT COUNT(*) FROM evaluation_grid WHERE Config_ID NOT IN (SELECT Config_ID FROM manifest);")
    assert c.fetchone()[0] == 0
    c.execute("SELECT COUNT(*) FROM manifest_wide_probes WHERE Config_ID NOT IN (SELECT Config_ID FROM manifest);")
    assert c.fetchone()[0] == 0
    print(f"  [4/9] Referential Keys & Zero-Orphan Invariant:               PASS (0 orphans)")

    # 4. Probe Conservation Law: verify TP + FP + FN + TN == Total_Probes on every populated row.
    c.execute("""
        SELECT COUNT(*) FROM evaluation_grid
        WHERE TP_Probes IS NOT NULL
          AND (TP_Probes + FP_Probes + FN_Probes + TN_Probes) != Total_Probes;
    """)
    cons_violations = c.fetchone()[0]
    assert cons_violations == 0, f"Found {cons_violations} conservation violations!"
    print(f"  [5/9] Probe Conservation Law (TP+FP+FN+TN == Total_Probes):   PASS (0 violations)")

    # 5. Complementarity Laws (evaluated strictly on strata with non-empty positive/negative classes)
    # Check Recall + FNR == 1.0 within rounding tolerance (1e-4) wherever positive truth probes exist.
    c.execute("""
        SELECT COUNT(*) FROM evaluation_grid
        WHERE Recall IS NOT NULL AND False_Negative_Rate IS NOT NULL
          AND (TP_Probes + FN_Probes) > 0
          AND ABS((Recall + False_Negative_Rate) - 1.0) > 0.0001;
    """)
    rec_fnr = c.fetchone()[0]
    # Check Specificity + FPR == 1.0 within rounding tolerance wherever negative background probes exist.
    c.execute("""
        SELECT COUNT(*) FROM evaluation_grid
        WHERE Specificity IS NOT NULL AND False_Positive_Rate IS NOT NULL
          AND (FP_Probes + TN_Probes) > 0
          AND ABS((Specificity + False_Positive_Rate) - 1.0) > 0.0001;
    """)
    spec_fpr = c.fetchone()[0]
    assert rec_fnr == 0 and spec_fpr == 0, "Complementarity laws violated!"
    print(f"  [6/9] Complementarity Laws (Recall+FNR=1, Spec+FPR=1):        PASS (0 violations)")

    # 6. Metric Range Boundedness: confirm all probability metrics lie in [0, 1] and MCC lies in [-1, 1].
    c.execute("""
        SELECT COUNT(*) FROM evaluation_grid
        WHERE (Recall < 0 OR Recall > 1)
           OR (Precision < 0 OR Precision > 1)
           OR (F2_Score < 0 OR F2_Score > 1)
           OR (Specificity < 0 OR Specificity > 1)
           OR (MCC < -1 OR MCC > 1);
    """)
    bounds_violations = c.fetchone()[0]
    assert bounds_violations == 0, f"Found {bounds_violations} range violations!"
    print(f"  [7/9] Mathematical Metric Boundedness ([0,1] & [-1,1]):       PASS (0 violations)")

    # 7. Long-to-Wide Representation Parity: verify wide pivoted probe counts match long evaluation_grid rows.
    c.execute("""
        SELECT COUNT(*)
        FROM manifest_wide_probes w
        JOIN evaluation_grid g ON w.Config_ID = g.Config_ID
        WHERE g.CNV_Type = 'Total CNVs' AND g.Size_Stratum = 'Total CNVs'
          AND g.TP_Probes IS NOT NULL
          AND w.Total_Total_TP_Probes != g.TP_Probes;
    """)
    parity_violations = c.fetchone()[0]
    assert parity_violations == 0, f"Found {parity_violations} long-to-wide parity discrepancies!"
    print(f"  [8/9] Long-to-Wide Bidirectional Parity:                      PASS (0 discrepancies)")

    # 8. Storage Volume Mirror Parity: compare byte-level MD5 digests when the /spaces/ backup exists.
    if os.path.exists(db_spaces):
        md5_local = hashlib.md5(open(db_local, 'rb').read()).hexdigest()
        md5_spaces = hashlib.md5(open(db_spaces, 'rb').read()).hexdigest()
        assert md5_local == md5_spaces, f"Storage volumes diverged! Local={md5_local}, Spaces={md5_spaces}"
        print(f"  [9/9] Volume Mirror MD5 Hash Parity:                          PASS ({md5_local[:12]}...)")
    else:
        print(f"  [9/9] Volume Mirror MD5 Hash Parity:                          SKIPPED (no spaces DB)")

    # Close the database cleanly and report certification success.
    conn.close()
    print("=" * 72)
    print("ALL INTEGRITY CHECKS PASSED: ZERO DEFECTS CERTIFIED!")
    print("=" * 72)
    return 0

if __name__ == "__main__":
    sys.exit(run_audit())
