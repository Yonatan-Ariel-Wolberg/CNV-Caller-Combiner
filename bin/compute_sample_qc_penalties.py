#!/usr/bin/env python3
"""
bin/compute_sample_qc_penalties.py

Computes the sample-level library integrity penalty factor Omega_j in [0.10, 1.00]
and assigns the diagnostic Quality Tier (Tier 1: Certified, Tier 2: Moderate, Tier 3: Severe).

Mathematical formulation across all 5 Cohort QC Gates:
  Omega_j = min(1.0, D_bar_j / 30.0) * min(1.0, Breadth_j / 0.75) *
            (1.0 - max(0.0, (Dup_j - 0.20) / 0.20)) * min(1.0, MapRate_j / 0.95) *
            min(1.0, r_bar_j / 0.85)
  clipped to [0.10, 1.00]

Outputs a tab-separated scoresheet:
  SampleID, Omega, QualityTier, RecommendedConsensusK, MinProbes, TierDescription,
  MeanDepth, DuplicationRate, MeanCorrelation, TargetBreadth10x, MappingRate
"""

import argparse
import math
import os
import sys
import pandas as pd
import numpy as np

OUTPUT_COLUMNS = [
    'SampleID',
    'Omega',
    'QualityTier',
    'RecommendedConsensusK',
    'MinProbes',
    'TierDescription',
    'MeanDepth',
    'DuplicationRate',
    'MeanCorrelation',
    'TargetBreadth10x',
    'MappingRate',
]


def _to_finite_float(val):
    """Parse val to finite float; return None if unparseable or NaN/Inf/-Inf."""
    if val is None:
        return None
    try:
        fv = float(val)
    except (ValueError, TypeError, OverflowError):
        return None
    return fv if math.isfinite(fv) else None


# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
except Exception:
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        return fn() or 0
# ---------------------------------------------------------------------------

def compute_omega(mean_depth, dup_rate, mean_corr, breadth_10x=None, map_rate=None):
    """Compute continuous degradation penalty Omega_j across all 5 cohort QC gates.

    Any explicitly supplied non-finite (NaN/Inf/-Inf) or unparseable metric is treated
    conservatively as severely degraded (Omega = 0.10) rather than silently passing.
    """
    # 1. Depth penalty (anchored at 30x)
    if mean_depth is not None:
        depth_val = _to_finite_float(mean_depth)
        if depth_val is None:
            return 0.10
        depth_factor = min(1.0, max(0.1, depth_val / 30.0))
    else:
        depth_factor = 1.0

    # 2. Duplication penalty (penalises duplication above 20%)
    if dup_rate is not None:
        dup_val = _to_finite_float(dup_rate)
        if dup_val is None or dup_val < 0.0:
            return 0.10
        if dup_val > 1.0:  # handle percentage format (e.g. 25.0 instead of 0.25)
            dup_val = dup_val / 100.0
        dup_penalty = max(0.0, (dup_val - 0.20) / 0.20)
        dup_factor = max(0.1, 1.0 - dup_penalty)
    else:
        dup_factor = 1.0

    # 3. Correlation penalty (anchored at r = 0.85)
    if mean_corr is not None:
        corr_val = _to_finite_float(mean_corr)
        if corr_val is None:
            return 0.10
        corr_factor = min(1.0, max(0.1, corr_val / 0.85))
    else:
        corr_factor = 1.0

    # 4. Target breadth at >= 10x penalty (anchored at 75%)
    if breadth_10x is not None:
        breadth_val = _to_finite_float(breadth_10x)
        if breadth_val is None:
            return 0.10
        if breadth_val > 1.0:
            breadth_val = breadth_val / 100.0
        breadth_factor = min(1.0, max(0.1, breadth_val / 0.75))
    else:
        breadth_factor = 1.0

    # 5. Mapping rate penalty (anchored at 95%)
    if map_rate is not None:
        map_val = _to_finite_float(map_rate)
        if map_val is None:
            return 0.10
        if map_val > 1.0:
            map_val = map_val / 100.0
        map_factor = min(1.0, max(0.1, map_val / 0.95))
    else:
        map_factor = 1.0

    omega = depth_factor * dup_factor * corr_factor * breadth_factor * map_factor
    if not math.isfinite(omega):
        return 0.10
    return round(float(np.clip(omega, 0.10, 1.00)), 4)


def assign_tier(omega, mean_depth, dup_rate, mean_corr, breadth_10x=None, map_rate=None):
    """Assign Quality Tier and consensus constraints across all 5 QC gates."""
    omega_val = _to_finite_float(omega)
    depth_val = 35.0 if mean_depth is None else _to_finite_float(mean_depth)
    dup_val = 0.10 if dup_rate is None else _to_finite_float(dup_rate)
    corr_val = 0.90 if mean_corr is None else _to_finite_float(mean_corr)
    breadth_val = 0.85 if breadth_10x is None else _to_finite_float(breadth_10x)
    map_val = 0.98 if map_rate is None else _to_finite_float(map_rate)

    if any(v is None for v in (omega_val, depth_val, dup_val, corr_val, breadth_val, map_val)) or dup_val < 0.0:
        return 3, 4, 5, "Severe_Degradation_High_Penalty"

    if dup_val > 1.0:
        dup_val = dup_val / 100.0
    if breadth_val > 1.0:
        breadth_val = breadth_val / 100.0
    if map_val > 1.0:
        map_val = map_val / 100.0

    if (corr_val >= 0.85 and dup_val <= 0.20 and depth_val >= 30.0 and
        breadth_val >= 0.75 and map_val >= 0.95 and omega_val >= 0.85):
        tier = 1
        k_req = 2
        min_probes = 2
        desc = "Certified_Reference_Quality"
    elif (corr_val >= 0.70 and dup_val <= 0.28 and depth_val >= 20.0 and
          breadth_val >= 0.60 and map_val >= 0.90 and omega_val >= 0.50):
        tier = 2
        k_req = 3
        min_probes = 3
        desc = "Moderate_Degradation_Query_Only"
    else:
        tier = 3
        k_req = 4
        min_probes = 5
        desc = "Severe_Degradation_High_Penalty"

    return tier, k_req, min_probes, desc


def main():
    parser = argparse.ArgumentParser(description="Calculate sample-level QC penalties and Quality Tiers.")
    parser.add_argument("--qc-summary-tsv", required=True, help="Path to sample-level QC metrics TSV/CSV.")
    parser.add_argument("--output-tsv", required=True, help="Output path for sample QC penalties TSV.")
    parser.add_argument("--certified-samples-out", default=None, help="Optional text file path to export Tier 1 sample IDs.")
    args = parser.parse_args()

    with open(args.qc_summary_tsv, 'r', encoding='utf-8-sig', errors='replace') as _fh:
        first_line = _fh.readline()
    sep = '\t' if '\t' in first_line else ','
    df = pd.read_csv(args.qc_summary_tsv, sep=sep, encoding='utf-8-sig')
    
    # Identify key columns flexibly across all 5 Cohort QC dimensions
    col_map = {}
    for c in df.columns:
        cl = c.lower()
        if 'sample' in cl or (cl == 'id' and 'sample_id' not in col_map):
            col_map['sample_id'] = c
        elif 'depth' in cl or 'mean_coverage' in cl or 'mean_target' in cl:
            col_map['mean_depth'] = c
        elif 'dup' in cl or 'pct_exc_dupe' in cl:
            col_map['dup_rate'] = c
        elif 'corr' in cl or 'pearson' in cl or 'r_bar' in cl:
            col_map['mean_corr'] = c
        elif any(b_key in cl for b_key in ['breadth', 'target_bases_10x', 'target_10x', 'cov_10x', 'pct_10x', 'pct_target_bases_10x']):
            col_map['breadth_10x'] = c
        elif any(m_key in cl for m_key in ['mapping', 'pct_mapped', 'map_rate', 'mapped_rate', 'mapq30', 'pct_pf_uq_reads']):
            col_map['map_rate'] = c
    if 'sample_id' not in col_map:
        for c in df.columns:
            if 'id' in c.lower():
                col_map['sample_id'] = c
                break

    if 'sample_id' not in col_map:
        sys.exit(f"Could not identify Sample ID column in {df.columns}")

    dedup_by_sid = {}

    for _, row in df.iterrows():
        raw_sid = row[col_map['sample_id']]
        if pd.isna(raw_sid):
            continue
        sid = str(raw_sid).strip()
        if not sid:
            continue
        # Clean sample ID suffix (.md, .bam, .cram) so it matches VCF / BAM sample names exactly
        for suffix in ['.md', '.bam', '.cram']:
            if sid.endswith(suffix):
                sid = sid[:-len(suffix)]

        def _read_col(key, absent_default):
            if key not in col_map:
                return absent_default, False
            parsed = _to_finite_float(row[col_map[key]])
            if parsed is None:
                return float('nan'), True
            return parsed, False

        depth, bad_depth = _read_col('mean_depth', 35.0)
        dup, bad_dup = _read_col('dup_rate', 0.10)
        corr, bad_corr = _read_col('mean_corr', 0.90)
        breadth, bad_breadth = _read_col('breadth_10x', None)
        map_rate, bad_map = _read_col('map_rate', None)

        has_corrupt = bad_depth or bad_dup or bad_corr or bad_breadth or bad_map
        dup_out = (dup / 100.0 if dup > 1.0 else dup) if not bad_dup else float('nan')
        if bad_breadth:
            breadth_out = float('nan')
        else:
            breadth_out = breadth if breadth is not None else 0.85
            if breadth_out > 1.0:
                breadth_out /= 100.0
        if bad_map:
            map_out = float('nan')
        else:
            map_out = map_rate if map_rate is not None else 0.98
            if map_out > 1.0:
                map_out /= 100.0

        if has_corrupt:
            omega = 0.10
            tier, k_req, min_probes, desc = 3, 4, 5, "Severe_Degradation_High_Penalty"
        else:
            omega = compute_omega(depth, dup_out, corr, breadth_10x=breadth, map_rate=map_rate)
            tier, k_req, min_probes, desc = assign_tier(omega, depth, dup_out, corr, breadth_10x=breadth, map_rate=map_rate)

        entry = {
            'SampleID': sid,
            'Omega': omega,
            'QualityTier': tier,
            'RecommendedConsensusK': k_req,
            'MinProbes': min_probes,
            'TierDescription': desc,
            'MeanDepth': round(depth, 2) if math.isfinite(depth) else np.nan,
            'DuplicationRate': round(dup_out, 4) if math.isfinite(dup_out) else np.nan,
            'MeanCorrelation': round(corr, 4) if math.isfinite(corr) else np.nan,
            'TargetBreadth10x': round(breadth_out, 4) if math.isfinite(breadth_out) else np.nan,
            'MappingRate': round(map_out, 4) if math.isfinite(map_out) else np.nan,
        }
        prev = dedup_by_sid.get(sid)
        # Conservative deduplication: retain worst-case row (highest QualityTier, then lowest Omega)
        if prev is None or (entry['QualityTier'], -entry['Omega']) > (prev['QualityTier'], -prev['Omega']):
            dedup_by_sid[sid] = entry

    out_rows = list(dedup_by_sid.values())
    tier1_samples = [r['SampleID'] for r in out_rows if r['QualityTier'] == 1]

    res_df = pd.DataFrame(out_rows, columns=OUTPUT_COLUMNS)
    res_df.to_csv(args.output_tsv, sep='\t', index=False)
    print(f"[compute_sample_qc_penalties] Wrote {len(res_df)} sample penalties to {args.output_tsv}")
    print(f"  Tier 1 (Certified Reference Controls): {len(tier1_samples)}")
    print(f"  Tier 2 (Moderate Degradation Queries): {sum(1 for r in out_rows if r['QualityTier'] == 2)}")
    print(f"  Tier 3 (Severe Degradation Queries):   {sum(1 for r in out_rows if r['QualityTier'] == 3)}")

    if args.certified_samples_out:
        with open(args.certified_samples_out, 'w', encoding='utf-8') as f:
            for s in tier1_samples:
                f.write(f"{s}\n")
        print(f"  Exported {len(tier1_samples)} certified sample IDs to {args.certified_samples_out}")


if __name__ == '__main__':
    __import__("sys").exit(_cnv_run_diag(main, "compute_sample_qc_penalties.py"))