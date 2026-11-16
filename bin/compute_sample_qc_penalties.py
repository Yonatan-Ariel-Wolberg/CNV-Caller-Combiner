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
import os
import sys
import pandas as pd
import numpy as np


def compute_omega(mean_depth, dup_rate, mean_corr, breadth_10x=None, map_rate=None):
    """Compute continuous degradation penalty Omega_j across all 5 cohort QC gates."""
    # 1. Depth penalty (anchored at 30x)
    depth_factor = min(1.0, max(0.1, float(mean_depth) / 30.0)) if mean_depth is not None else 1.0
    
    # 2. Duplication penalty (penalises duplication above 20%)
    dup_val = float(dup_rate) if dup_rate is not None else 0.10
    if dup_val > 1.0:  # handle percentage format (e.g. 25.0 instead of 0.25)
        dup_val = dup_val / 100.0
    dup_penalty = max(0.0, (dup_val - 0.20) / 0.20)
    dup_factor = max(0.1, 1.0 - dup_penalty)
    
    # 3. Correlation penalty (anchored at r = 0.85)
    corr_val = float(mean_corr) if mean_corr is not None else 0.90
    corr_factor = min(1.0, max(0.1, corr_val / 0.85))
    
    # 4. Target breadth at >= 10x penalty (anchored at 75%)
    if breadth_10x is not None:
        breadth_val = float(breadth_10x)
        if breadth_val > 1.0:
            breadth_val = breadth_val / 100.0
        breadth_factor = min(1.0, max(0.1, breadth_val / 0.75))
    else:
        breadth_factor = 1.0

    # 5. Mapping rate penalty (anchored at 95%)
    if map_rate is not None:
        map_val = float(map_rate)
        if map_val > 1.0:
            map_val = map_val / 100.0
        map_factor = min(1.0, max(0.1, map_val / 0.95))
    else:
        map_factor = 1.0

    omega = depth_factor * dup_factor * corr_factor * breadth_factor * map_factor
    return round(float(np.clip(omega, 0.10, 1.00)), 4)


def assign_tier(omega, mean_depth, dup_rate, mean_corr, breadth_10x=None, map_rate=None):
    """Assign Quality Tier and consensus constraints across all 5 QC gates."""
    dup_val = float(dup_rate) if dup_rate is not None else 0.10
    if dup_val > 1.0:
        dup_val = dup_val / 100.0
    depth_val = float(mean_depth) if mean_depth is not None else 35.0
    corr_val = float(mean_corr) if mean_corr is not None else 0.90
    breadth_val = float(breadth_10x) if breadth_10x is not None else 0.85
    if breadth_val > 1.0:
        breadth_val = breadth_val / 100.0
    map_val = float(map_rate) if map_rate is not None else 0.98
    if map_val > 1.0:
        map_val = map_val / 100.0

    if (corr_val >= 0.85 and dup_val <= 0.20 and depth_val >= 30.0 and 
        breadth_val >= 0.75 and map_val >= 0.95 and omega >= 0.85):
        tier = 1
        k_req = 2
        min_probes = 2
        desc = "Certified_Reference_Quality"
    elif (corr_val >= 0.70 and dup_val <= 0.28 and depth_val >= 20.0 and 
          breadth_val >= 0.60 and map_val >= 0.90 and omega >= 0.50):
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

    df = pd.read_csv(args.qc_summary_tsv, sep='\t' if '\t' in open(args.qc_summary_tsv).readline() else ',')
    
    # Identify key columns flexibly across all 5 Cohort QC dimensions
    col_map = {}
    for c in df.columns:
        cl = c.lower()
        if 'sample' in cl or 'id' in cl:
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
        sys.exit(f"Could not identify Sample ID column in {df.columns}")

    out_rows = []
    tier1_samples = []

    for _, row in df.iterrows():
        sid = str(row[col_map['sample_id']]).strip()
        # Clean sample ID suffix (.md, .bam, .cram) so it matches VCF / BAM sample names exactly
        for suffix in ['.md', '.bam', '.cram']:
            if sid.endswith(suffix):
                sid = sid[:-len(suffix)]
        depth = float(row[col_map['mean_depth']]) if 'mean_depth' in col_map and pd.notnull(row[col_map['mean_depth']]) else 35.0
        dup = float(row[col_map['dup_rate']]) if 'dup_rate' in col_map and pd.notnull(row[col_map['dup_rate']]) else 0.10
        corr = float(row[col_map['mean_corr']]) if 'mean_corr' in col_map and pd.notnull(row[col_map['mean_corr']]) else 0.90
        breadth = float(row[col_map['breadth_10x']]) if 'breadth_10x' in col_map and pd.notnull(row[col_map['breadth_10x']]) else None
        map_rate = float(row[col_map['map_rate']]) if 'map_rate' in col_map and pd.notnull(row[col_map['map_rate']]) else None

        breadth_out = breadth if breadth is not None else 0.85
        if breadth_out > 1.0:
            breadth_out /= 100.0
        map_out = map_rate if map_rate is not None else 0.98
        if map_out > 1.0:
            map_out /= 100.0

        omega = compute_omega(depth, dup, corr, breadth_10x=breadth, map_rate=map_rate)
        tier, k_req, min_probes, desc = assign_tier(omega, depth, dup, corr, breadth_10x=breadth, map_rate=map_rate)

        if tier == 1:
            tier1_samples.append(sid)

        out_rows.append({
            'SampleID': sid,
            'Omega': omega,
            'QualityTier': tier,
            'RecommendedConsensusK': k_req,
            'MinProbes': min_probes,
            'TierDescription': desc,
            'MeanDepth': round(depth, 2),
            'DuplicationRate': round(dup, 4),
            'MeanCorrelation': round(corr, 4),
            'TargetBreadth10x': round(breadth_out, 4),
            'MappingRate': round(map_out, 4)
        })

    res_df = pd.DataFrame(out_rows)
    res_df.to_csv(args.output_tsv, sep='\t', index=False)
    print(f"[compute_sample_qc_penalties] Wrote {len(res_df)} sample penalties to {args.output_tsv}")
    print(f"  Tier 1 (Certified Reference Controls): {len(tier1_samples)}")
    print(f"  Tier 2 (Moderate Degradation Queries): {sum(1 for r in out_rows if r['QualityTier'] == 2)}")
    print(f"  Tier 3 (Severe Degradation Queries):   {sum(1 for r in out_rows if r['QualityTier'] == 3)}")

    if args.certified_samples_out:
        with open(args.certified_samples_out, 'w') as f:
            for s in tier1_samples:
                f.write(f"{s}\n")
        print(f"  Exported {len(tier1_samples)} certified sample IDs to {args.certified_samples_out}")


if __name__ == '__main__':
    main()
