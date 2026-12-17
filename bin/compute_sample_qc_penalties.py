#!/usr/bin/env python3
"""
bin/compute_sample_qc_penalties.py

Computes the continuous Soft-QC sample-level library integrity multiplier
Omega_j in [0.10, 1.00] and assigns each exome library to one of three
diagnostic Quality Tiers:
  - Tier 1 (Certified_Reference_Quality): eligible for pooled CNV reference panels
  - Tier 2 (Moderate_Degradation_Query_Only): query-only calling (k >= 3, >= 3 probes)
  - Tier 3 (Severe_Degradation_High_Penalty): stringent consensus (k >= 4, >= 5 probes)

Why continuous Soft-QC instead of binary Hard-QC sample drop-out:
  Traditional exome CNV pipelines apply rigid pass/fail filters that discard an
  entire patient library whenever a single metric falls marginally below target
  (for example, 26x mean depth or 23% PCR duplication). In paediatric rare-disease
  cohorts, discarding a proband forfeits all diagnostic sensitivity for that child.
  Soft-QC instead attenuates call confidence continuously via Omega_j while keeping
  degraded libraries out of pooled reference panels (Tier 1 only), preventing noise
  from corrupting healthy cohort baselines without losing genuine multi-caller CNVs.

Mathematical formulation across all 5 Cohort QC Gates:
  Omega_j = clip(
      f_depth(D_bar_j) * f_dup(Dup_j) * f_corr(r_bar_j)
      * f_breadth(Breadth_j) * f_map(MapRate_j),
      0.10, 1.00
  )
where:
  - f_depth   = min(1.0, max(0.1, D_bar_j / 30.0))
  - f_dup     = max(0.1, 1.0 - max(0.0, (Dup_j - 0.20) / 0.20))
  - f_corr    = min(1.0, max(0.1, r_bar_j / 0.85))
  - f_breadth = min(1.0, max(0.1, Breadth_j / 0.75))
  - f_map     = min(1.0, max(0.1, MapRate_j / 0.95))

Safety invariants:
  - Singleton / absent-column neutral guard: omitted optional metrics (such as
    cohort Pearson correlation on an N = 1 singleton run) default cleanly to
    neutral passing values rather than unfairly penalising isolated clinical samples.
  - IEEE-754 NaN/Inf conservative clamp: any explicitly provided non-finite or
    unparseable metric (NaN, Inf, -Inf, 'NA', or negative duplication rate)
    triggers immediate fail-closed attenuation to Omega_j = 0.10 and Tier 3.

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

# Fixed column schema emitted to sample_qc_penalties.tsv for downstream ML and quarantine modules.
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
    # Explicit None indicates an absent value and must be handled by the caller's
    # missing-vs-corrupt policy rather than silently coerced to zero.
    if val is None:
        return None
    # Guard against IEEE-754 NaN/Inf/-Inf floats or non-numeric QC tokens like 'NA'.
    # Under IEEE-754 comparisons, NaN < threshold evaluates to False, which would
    # otherwise let corrupt QC rows slip past threshold checks without penalty.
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
        """Fallback suppressed-exception logger when lib.error_handling is unavailable."""
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        """Fallback entrypoint wrapper invoking fn directly when diagnostics are unavailable."""
        return fn() or 0
# ---------------------------------------------------------------------------

# =============================================================================
# CONTINUOUS SOFT-QC RELIABILITY MULTIPLIER (Omega_j in [0.10, 1.00])
# =============================================================================
# Each of the five exome library QC dimensions is mapped to a dimensionless
# factor in [0.10, 1.00] anchored at its clinical reference threshold:
#   1. Mean on-target depth (D_bar_j)   : 30x (adequate Poisson read-depth SNR)
#   2. PCR duplication rate (Dup_j)     : <= 20% (above 20%, effective depth drops
#                                         and coverage variance inflates linearly)
#   3. Cohort depth correlation (r_bar) : r >= 0.85 (poor correlation signals
#                                         batch/kit mismatch against cohort panel)
#   4. 10x target breadth (Breadth_j)   : >= 75% of exome baits covered at >= 10x
#   5. Mapping rate (MapRate_j)         : >= 95% mapped reads (guards contamination)
#
# Because the five factors multiply together, a library that is slightly weak on
# several axes simultaneously incurs compounding attenuation, whereas a healthy
# library meeting all five clinical anchors receives Omega_j = 1.00 (no penalty).
# Any supplied metric that is NaN, +/-Inf, or unparseable immediately triggers
# the conservative fail-closed floor Omega_j = 0.10.
# =============================================================================
def compute_omega(mean_depth, dup_rate, mean_corr, breadth_10x=None, map_rate=None):
    """Compute continuous degradation penalty Omega_j across all 5 cohort QC gates.

    Any explicitly supplied non-finite (NaN/Inf/-Inf) or unparseable metric is treated
    conservatively as severely degraded (Omega = 0.10) rather than silently passing.
    Metrics passed as None (for example, cohort correlation in an N = 1 singleton run
    or optional breadth/mapping columns absent from a legacy QC table) contribute a
    neutral multiplier of 1.0 so they neither reward nor penalise the sample.
    """
    # -------------------------------------------------------------------------
    # Gate 1: Mean on-target sequencing depth (anchor = 30.0x)
    # Linear ramp below 30x floored at 0.10; e.g. 15x -> 0.50, >= 30x -> 1.00.
    # Non-finite input fails closed immediately to Omega_j = 0.10.
    # -------------------------------------------------------------------------
    if mean_depth is not None:
        depth_val = _to_finite_float(mean_depth)
        if depth_val is None:
            return 0.10
        depth_factor = min(1.0, max(0.1, depth_val / 30.0))
    else:
        depth_factor = 1.0

    # -------------------------------------------------------------------------
    # Gate 2: PCR / optical duplication rate (safe ceiling = 20%)
    # Duplication <= 0.20 incurs zero penalty (factor = 1.0). Between 20% and
    # 38% duplication, the factor decays linearly at slope -5 per unit dup rate
    # (1 - (Dup - 0.20) / 0.20), hitting the 0.10 floor at 38% duplication.
    # Negative duplication rates are physically impossible and fail closed.
    # -------------------------------------------------------------------------
    if dup_rate is not None:
        dup_val = _to_finite_float(dup_rate)
        if dup_val is None or dup_val < 0.0:
            return 0.10
        # Normalise percentage-scale inputs (e.g. 25.0 -> 0.25) onto [0, 1].
        if dup_val > 1.0:
            dup_val = dup_val / 100.0
        dup_penalty = max(0.0, (dup_val - 0.20) / 0.20)
        dup_factor = max(0.1, 1.0 - dup_penalty)
    else:
        dup_factor = 1.0

    # -------------------------------------------------------------------------
    # Gate 3: Mean autosomal read-depth correlation with cohort (anchor = 0.85)
    # Captures kit mismatch, severe GC wave distortion, or sample swap/degradation.
    # In N = 1 singleton analyses where pairwise cohort correlation is undefined,
    # passing None keeps corr_factor = 1.0 (singleton neutral-correlation guard).
    # -------------------------------------------------------------------------
    if mean_corr is not None:
        corr_val = _to_finite_float(mean_corr)
        if corr_val is None:
            return 0.10
        corr_factor = min(1.0, max(0.1, corr_val / 0.85))
    else:
        corr_factor = 1.0

    # -------------------------------------------------------------------------
    # Gate 4: Target breadth of coverage at >= 10x depth (anchor = 75%)
    # Distinguishes uniform 30x exomes from libraries where high mean depth is
    # concentrated in a small subset of over-amplified exons while most baits
    # remain under-covered (< 10x), which causes widespread false deletions.
    # -------------------------------------------------------------------------
    if breadth_10x is not None:
        breadth_val = _to_finite_float(breadth_10x)
        if breadth_val is None:
            return 0.10
        # Accept both proportion [0, 1] and percentage [0, 100] encodings.
        if breadth_val > 1.0:
            breadth_val = breadth_val / 100.0
        breadth_factor = min(1.0, max(0.1, breadth_val / 0.75))
    else:
        breadth_factor = 1.0

    # -------------------------------------------------------------------------
    # Gate 5: High-quality read mapping rate (anchor = 95%)
    # Guards against microbial/cross-species DNA contamination, adapter dimers,
    # or severe base-calling failure that degrades on-target alignment yield.
    # -------------------------------------------------------------------------
    if map_rate is not None:
        map_val = _to_finite_float(map_rate)
        if map_val is None:
            return 0.10
        if map_val > 1.0:
            map_val = map_val / 100.0
        map_factor = min(1.0, max(0.1, map_val / 0.95))
    else:
        map_factor = 1.0

    # Multiply all five independent gate factors and clamp strictly to [0.10, 1.00].
    # The lower floor of 0.10 ensures extreme calls retain a finite non-zero score
    # (preventing silent total zeroing) while guaranteeing severe attenuation.
    omega = depth_factor * dup_factor * corr_factor * breadth_factor * map_factor
    if not math.isfinite(omega):
        return 0.10
    return round(float(np.clip(omega, 0.10, 1.00)), 4)


# =============================================================================
# DIAGNOSTIC QUALITY TIER & ADAPTIVE CONSENSUS POLICY
# =============================================================================
# Rather than excluding borderline samples outright, each library is assigned a
# Quality Tier that pairs continuous Omega_j score attenuation with an adaptive
# caller-concordance (k) and minimum-probe floor:
#   - Tier 1 (Certified): meets every clinical anchor and Omega >= 0.85; safe to
#     include in pooled CNVkit / ExomeDepth / GATK-gCNV reference baselines.
#   - Tier 2 (Moderate) : kept for clinical querying (k >= 3 callers, >= 3 probes)
#     but withheld from pooled reference panels so mild noise never spreads.
#   - Tier 3 (Severe)   : retained under stringent high-concordance gating
#     (k >= 4 callers, >= 5 probes) so clear large syndromic CNVs remain callable.
# =============================================================================
def assign_tier(omega, mean_depth, dup_rate, mean_corr, breadth_10x=None, map_rate=None):
    """Assign Quality Tier and consensus constraints across all 5 QC gates."""
    # Distinguish omitted optional metrics (None -> neutral passing default, preserving
    # singleton and minimal-table workflows) from explicitly corrupt/NaN values (which
    # parse to None via _to_finite_float and trigger immediate Tier 3 demotion below).
    omega_val = _to_finite_float(omega)
    depth_val = 35.0 if mean_depth is None else _to_finite_float(mean_depth)
    dup_val = 0.10 if dup_rate is None else _to_finite_float(dup_rate)
    corr_val = 0.90 if mean_corr is None else _to_finite_float(mean_corr)
    breadth_val = 0.85 if breadth_10x is None else _to_finite_float(breadth_10x)
    map_val = 0.98 if map_rate is None else _to_finite_float(map_rate)

    # Fail-closed IEEE-754 guard: demote any sample with missing/non-finite parsed
    # metrics or impossible negative duplication directly to Tier 3.
    if any(v is None for v in (omega_val, depth_val, dup_val, corr_val, breadth_val, map_val)) or dup_val < 0.0:
        return 3, 4, 5, "Severe_Degradation_High_Penalty"

    # Convert percentage-formatted rates (0-100) into proportions (0-1) before threshold comparison.
    if dup_val > 1.0:
        dup_val = dup_val / 100.0
    if breadth_val > 1.0:
        breadth_val = breadth_val / 100.0
    if map_val > 1.0:
        map_val = map_val / 100.0

    # Tier 1: certified reference controls eligible for pooled CNV reference panels (k>=2, >=2 probes).
    # Requires ALL five QC dimensions plus composite Omega >= 0.85 to pass simultaneously.
    if (corr_val >= 0.85 and dup_val <= 0.20 and depth_val >= 30.0 and
        breadth_val >= 0.75 and map_val >= 0.95 and omega_val >= 0.85):
        tier = 1
        k_req = 2
        min_probes = 2
        desc = "Certified_Reference_Quality"
    # Tier 2: moderate degradation restricted to query-only calling with stricter support (k>=3, >=3 probes).
    # Protects pooled cohort models from drift while retaining clinical diagnostic sensitivity.
    elif (corr_val >= 0.70 and dup_val <= 0.28 and depth_val >= 20.0 and
          breadth_val >= 0.60 and map_val >= 0.90 and omega_val >= 0.50):
        tier = 2
        k_req = 3
        min_probes = 3
        desc = "Moderate_Degradation_Query_Only"
    # Tier 3: severe library degradation requiring stringent multi-caller consensus (k>=4, >=5 probes).
    else:
        tier = 3
        k_req = 4
        min_probes = 5
        desc = "Severe_Degradation_High_Penalty"

    return tier, k_req, min_probes, desc


def main():
    """Parse cohort QC summary metrics, compute Omega penalties and tiers, and write output TSVs."""
    parser = argparse.ArgumentParser(description="Calculate sample-level QC penalties and Quality Tiers.")
    parser.add_argument("--qc-summary-tsv", required=True, help="Path to sample-level QC metrics TSV/CSV.")
    parser.add_argument("--output-tsv", required=True, help="Output path for sample QC penalties TSV.")
    parser.add_argument("--certified-samples-out", default=None, help="Optional text file path to export Tier 1 sample IDs.")
    args = parser.parse_args()

    # Sniff tab vs comma delimiter from the header line while tolerating UTF-8 BOMs.
    with open(args.qc_summary_tsv, 'r', encoding='utf-8-sig', errors='replace') as _fh:
        first_line = _fh.readline()
    sep = '\t' if '\t' in first_line else ','
    df = pd.read_csv(args.qc_summary_tsv, sep=sep, encoding='utf-8-sig')
    
    # Identify key columns flexibly across all 5 Cohort QC dimensions (Picard, mosdepth, samtools).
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
    # Fall back to any column containing 'id' if no explicit sample column matched.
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
        # Clean sample ID suffix (.md, .bam, .cram) so it matches VCF / BAM sample names exactly.
        for suffix in ['.md', '.bam', '.cram']:
            if sid.endswith(suffix):
                sid = sid[:-len(suffix)]

        def _read_col(key, absent_default):
            """Read a QC metric column, distinguishing absent columns from corrupt/NaN entries."""
            # Absent column (e.g. mean_corr in an N = 1 singleton cohort where pairwise
            # correlation does not exist) returns the neutral default with bad=False.
            if key not in col_map:
                return absent_default, False
            # Present column whose cell is NaN, Inf, blank, or non-numeric returns
            # bad=True so the sample fails closed to Omega = 0.10 / Tier 3 below.
            parsed = _to_finite_float(row[col_map[key]])
            if parsed is None:
                return float('nan'), True
            return parsed, False

        # Parse all five QC dimensions while tracking whether any present column had a corrupt cell.
        # Absent-column defaults (35.0x depth, 0.10 dup, 0.90 corr) represent neutral Tier 1 values,
        # ensuring single-sample (N = 1) runs are not penalised for lacking peer correlation data.
        depth, bad_depth = _read_col('mean_depth', 35.0)
        dup, bad_dup = _read_col('dup_rate', 0.10)
        corr, bad_corr = _read_col('mean_corr', 0.90)
        breadth, bad_breadth = _read_col('breadth_10x', None)
        map_rate, bad_map = _read_col('map_rate', None)

        # Normalise proportions for clean tabular reporting while preserving NaN on corrupt fields
        # so downstream audit tables make missing/malformed inputs transparently visible.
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

        # IEEE-754 fail-closed safety clamp: penalise samples with any corrupt QC cell directly
        # to Tier 3 (Omega = 0.10) rather than imputing optimistic values or letting NaN pass.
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
        # Conservative worst-case deduplication: if the same sample appears twice after
        # stripping .md/.bam/.cram suffixes (e.g. merged multi-lane QC outputs), retain
        # the more severe entry (higher QualityTier, breaking ties by lower Omega) so a
        # degraded lane can never be silently masked by a passing duplicate row.
        if prev is None or (entry['QualityTier'], -entry['Omega']) > (prev['QualityTier'], -prev['Omega']):
            dedup_by_sid[sid] = entry

    # Emit the deduplicated sample penalties table and log tier counts for cohort monitoring.
    out_rows = list(dedup_by_sid.values())
    tier1_samples = [r['SampleID'] for r in out_rows if r['QualityTier'] == 1]

    res_df = pd.DataFrame(out_rows, columns=OUTPUT_COLUMNS)
    res_df.to_csv(args.output_tsv, sep='\t', index=False)
    print(f"[compute_sample_qc_penalties] Wrote {len(res_df)} sample penalties to {args.output_tsv}")
    print(f"  Tier 1 (Certified Reference Controls): {len(tier1_samples)}")
    print(f"  Tier 2 (Moderate Degradation Queries): {sum(1 for r in out_rows if r['QualityTier'] == 2)}")
    print(f"  Tier 3 (Severe Degradation Queries):   {sum(1 for r in out_rows if r['QualityTier'] == 3)}")

    # Optionally export Tier 1 sample IDs for automated reference-panel curation (CNVkit/ExomeDepth).
    if args.certified_samples_out:
        with open(args.certified_samples_out, 'w', encoding='utf-8') as f:
            for s in tier1_samples:
                f.write(f"{s}\n")
        print(f"  Exported {len(tier1_samples)} certified sample IDs to {args.certified_samples_out}")


if __name__ == '__main__':
    __import__("sys").exit(_cnv_run_diag(main, "compute_sample_qc_penalties.py"))