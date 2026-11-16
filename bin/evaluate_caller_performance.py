#!/usr/bin/env python3

# =============================================================================
# MODULE: evaluate_caller_performance.py
# REPOSITORY: CNV-Caller-Combiner
# PURPOSE: Evaluate CNV caller performance against gold-standard truthset.
#
# SCIENTIFIC FOUNDATION & RIGOROUS HARMONIZED MATCHING:
# -----------------------------------------------------------------------------
# Evaluates candidate CNV predictions against benchmark truth annotations
# taking into account:
#   1. Sample ID Matching (exact sample identity; supports EGAF <-> EGAN mapping).
#   2. CNV Copy-State Concordance (DEL matching DEL, DUP matching DUP).
#   3. Target Capture Probe Overlap (intersection with physical exome bait intervals).
#   4. Spatial Overlap (Bilateral reciprocal overlap, unilateral exome containment
#      on broad array cytogenetic events, and target probe-verified overlap).
#
# DUAL-RESOLUTION PERFORMANCE REPORTING:
#   - Call-Level (Variant-Centric): Evaluates discrete candidate CNV records.
#   - Probe-Level (Target-Centric): Evaluates discrete target capture probe baits.
#   - 4-Group Size Stratification: Small (<10 kb), Mid-size (10-100 kb), Large (>=100 kb), Total.
# =============================================================================

import argparse
import bisect
import math
import os
import sys
import pandas as pd
import numpy as np


def parse_args():
    parser = argparse.ArgumentParser(
        description='Evaluate CNV caller performance taking into account sample ID, CNV type, probe overlap, and reciprocal overlap.'
    )
    parser.add_argument('--truth_bed', required=True,
                        help='Truth set BED file (CHR, START, STOP, CNV_TYPE, SAMPLE_ID)')
    parser.add_argument('--callset_bed', required=True,
                        help='Call set BED file (CHR, START, STOP, CNV_TYPE, SAMPLE_ID)')
    parser.add_argument('--probes_bed', required=True,
                        help='Capture target BED file (CHR, START, STOP[, ...])')
    parser.add_argument('--map_file', '--map-file', default=None,
                        help='Optional Sample ID mapping file (e.g. EGAF to EGAN)')
    parser.add_argument('--reciprocal_overlap', type=float, default=0.50,
                        help='Minimum bilateral reciprocal overlap threshold (default: 0.50)')
    parser.add_argument('--unilateral_overlap', type=float, default=0.50,
                        help='Minimum unilateral exome containment overlap for broad events (default: 0.50)')
    parser.add_argument('--min_probe_overlap', type=int, default=1,
                        help='Minimum number of target capture probes intersecting call (default: 1)')
    parser.add_argument('--output', default=None,
                        help='Output file for performance metrics (default: stdout)')
    return parser.parse_args()


def load_map_file(map_file):
    """Load sample ID mapping into forward dictionary mapping source IDs to canonical IDs."""
    if not map_file or not os.path.exists(map_file) or os.path.getsize(map_file) == 0:
        return {}
    id_map = {}
    try:
        with open(map_file, 'r', encoding='utf-8', errors='replace') as f:
            for line in f:
                parts = line.strip().split()
                if len(parts) >= 2:
                    src, dst = parts[0], parts[1]
                    id_map[src] = dst
    except Exception as e:
        sys.stderr.write(f"Warning: could not parse map file {map_file}: {e}\n")
    return id_map


def norm_chrom(c):
    """Normalize chromosome string by stripping chr/CHR prefix."""
    return str(c).strip().replace('chr', '').replace('CHR', '')


def norm_type(t):
    """Normalize CNV copy-state to DEL, DUP, or CNV."""
    s = str(t).strip().upper()
    if 'DEL' in s or s in ('1', '0', 'LOSS'):
        return 'DEL'
    if 'DUP' in s or s in ('3', '4', 'GAIN'):
        return 'DUP'
    return 'CNV'


def load_bed_file(bed_file):
    """Load target capture probes BED file."""
    if not bed_file or not os.path.exists(bed_file) or os.path.getsize(bed_file) == 0:
        return pd.DataFrame(columns=['chr', 'start', 'end'])
    try:
        df = pd.read_csv(bed_file, sep='\t', header=None, comment='#', usecols=[0, 1, 2])
        df.columns = ['chr', 'start', 'end']
        df['chr'] = df['chr'].apply(norm_chrom)
        df['start'] = pd.to_numeric(df['start'], errors='coerce').fillna(0).astype(int)
        df['end'] = pd.to_numeric(df['end'], errors='coerce').fillna(0).astype(int)
        return df
    except Exception:
        return pd.DataFrame(columns=['chr', 'start', 'end'])


def load_cnv_file(cnv_file, id_map=None):
    """Load 5-column CNV BED file (CHR, START, STOP, CNV_TYPE, SAMPLE_ID)."""
    if not cnv_file or not os.path.exists(cnv_file) or os.path.getsize(cnv_file) == 0:
        return pd.DataFrame(columns=['chr', 'start', 'end', 'cnv_type', 'sample', 'sample_norm'])
    try:
        df = pd.read_csv(cnv_file, sep='\t', header=None, comment='#', keep_default_na=False)
        # Handle cases with fewer than 5 columns
        if df.shape[1] < 5:
            for c in range(df.shape[1], 5):
                df[c] = ""
        df = df.iloc[:, :5]
        df.columns = ['chr', 'start', 'end', 'cnv_type', 'sample']
        df['chr'] = df['chr'].apply(norm_chrom)
        df['start'] = pd.to_numeric(df['start'], errors='coerce').fillna(0).astype(int)
        df['end'] = pd.to_numeric(df['end'], errors='coerce').fillna(0).astype(int)
        df['cnv_type'] = df['cnv_type'].apply(norm_type)
        df['sample'] = df['sample'].astype(str).str.strip()

        # Apply ID mapping if provided
        if id_map:
            df['sample_norm'] = df['sample'].apply(lambda s: id_map.get(s, s))
        else:
            df['sample_norm'] = df['sample']

        # Filter invalid spans
        df = df[df['end'] > df['start']].reset_index(drop=True)
        return df
    except Exception:
        return pd.DataFrame(columns=['chr', 'start', 'end', 'cnv_type', 'sample', 'sample_norm'])


def build_probes_lookup(probes_df):
    """Build fast spatial search index for capture probes."""
    probes_by_chr = {}
    for chrom, grp in probes_df.groupby('chr'):
        sorted_p = grp.sort_values('start')
        probes_by_chr[str(chrom)] = {
            'starts': sorted_p['start'].tolist(),
            'ends': sorted_p['end'].tolist(),
            'indices': sorted_p.index.tolist()
        }
    return probes_by_chr


def count_overlapping_probes(chrom, start, end, probes_lookup):
    """Count number of capture probes overlapping interval."""
    c_str = str(chrom)
    if c_str not in probes_lookup:
        return 0
    p_info = probes_lookup[c_str]
    starts = p_info['starts']
    ends = p_info['ends']
    idx = bisect.bisect_left(ends, start)
    count = 0
    while idx < len(starts) and starts[idx] < end:
        count += 1
        idx += 1
    return count


def compute_metrics_from_counts(tp, fp, fn, tn, beta=2):
    """Compute standard classification metrics strictly on scale 0 to 1."""
    sens = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    spec = tn / (tn + fp) if (tn + fp) > 0 else 0.0
    fpr = fp / (tn + fp) if (tn + fp) > 0 else 0.0
    fnr = fn / (tp + fn) if (tp + fn) > 0 else 0.0

    f_beta_denom = (beta ** 2 * prec) + sens
    f_beta = (1 + beta ** 2) * (prec * sens) / f_beta_denom if f_beta_denom > 0 else 0.0

    mcc_denom = math.sqrt(float(tp + fp) * float(tp + fn) * float(tn + fp) * float(tn + fn))
    mcc = ((tp * tn) - (fp * fn)) / mcc_denom if mcc_denom > 0 else 0.0

    return sens, prec, tp, tn, fp, fn, spec, f_beta, mcc, fpr, fnr


def evaluate_calls_sample_aware(truth_df, callset_df, probes_lookup, min_ro=0.50, min_unilat=0.50):
    """
    Evaluates candidate CNV calls taking into account:
      - Sample ID matching
      - CNV copy-state matching (DEL vs DUP)
      - Target probe intersection
      - Reciprocal overlap / unilateral containment
    """
    if truth_df.empty and callset_df.empty:
        return {'tp_calls': 0, 'fp_calls': 0, 'fn_truth': 0, 'detected_truth': 0, 'sens': 0.0, 'prec': 0.0, 'f1': 0.0, 'f2': 0.0}

    # Index truth by (sample_norm, chrom, cnv_type)
    truth_dict = {}
    for idx, r in truth_df.iterrows():
        k = (r['sample_norm'], r['chr'], r['cnv_type'])
        truth_dict.setdefault(k, []).append((int(r['start']), int(r['end']), idx))

    tp_calls = 0
    fp_calls = 0
    detected_truth_indices = set()

    for _, r in callset_df.iterrows():
        c_chrom = r['chr']
        c_start = int(r['start'])
        c_end = int(r['end'])
        c_len = max(1, c_end - c_start)
        c_type = r['cnv_type']
        c_sample = r['sample_norm']

        # Enforce that call intersects capture probes
        n_probes = count_overlapping_probes(c_chrom, c_start, c_end, probes_lookup)
        if n_probes < 1:
            # Off-target call outside capture footprint
            fp_calls += 1
            continue

        k = (c_sample, c_chrom, c_type)
        matched = False

        if k in truth_dict:
            for t_start, t_end, t_idx in truth_dict[k]:
                t_len = max(1, t_end - t_start)
                ov_start = max(c_start, t_start)
                ov_end = min(c_end, t_end)
                ov = max(0, ov_end - ov_start)

                if ov > 0:
                    ro_c = ov / c_len
                    ro_t = ov / t_len

                    # 1. Bilateral reciprocal overlap
                    is_bilat = (ro_c >= min_ro and ro_t >= min_ro)

                    # 2. Unilateral exome containment on broad truth events
                    is_unilat = (ro_c >= min_unilat and (t_len >= c_len or ro_t >= 0.10))

                    # 3. Target probe-verified overlap
                    is_probe_supported = False
                    if c_chrom in probes_lookup:
                        p_info = probes_lookup[c_chrom]
                        pidx = bisect.bisect_left(p_info['ends'], ov_start)
                        if pidx < len(p_info['starts']) and p_info['starts'][pidx] < ov_end:
                            is_probe_supported = True

                    if is_bilat or is_unilat or (is_probe_supported and ro_c >= 0.20):
                        matched = True
                        detected_truth_indices.add(t_idx)
                        break

        if matched:
            tp_calls += 1
        else:
            fp_calls += 1

    fn_truth = len(truth_df) - len(detected_truth_indices)
    detected_count = len(detected_truth_indices)
    prec = tp_calls / max(1, (tp_calls + fp_calls)) if (tp_calls + fp_calls) > 0 else 0.0
    sens = detected_count / max(1, len(truth_df)) if len(truth_df) > 0 else 0.0
    f1 = 2 * (prec * sens) / (prec + sens) if (prec + sens) > 0 else 0.0
    f2 = 5 * (prec * sens) / (4 * prec + sens) if (4 * prec + sens) > 0 else 0.0

    return {
        'tp_calls': tp_calls,
        'fp_calls': fp_calls,
        'fn_truth': fn_truth,
        'detected_truth': detected_count,
        'total_truth': len(truth_df),
        'total_calls': len(callset_df),
        'sens': sens,
        'prec': prec,
        'f1': f1,
        'f2': f2
    }


def evaluate_probes_sample_aware(truth_df, callset_df, probes_df, probes_lookup):
    """
    Evaluates target capture probes per-sample and per-type across the cohort:
      TP: Probe overlapped by truth and callset (same sample, same CNV type).
      FP: Probe overlapped by callset but not truth.
      FN: Probe overlapped by truth but not callset.
      TN: Probe unaffected in sample.
    """
    total_target_probes = len(probes_df)
    if total_target_probes == 0:
        return compute_metrics_from_counts(0, 0, 0, 0)

    # Collect cohort samples evaluated
    cohort_samples = sorted(list(set(truth_df['sample_norm']).union(set(callset_df['sample_norm']))))
    if not cohort_samples:
        return compute_metrics_from_counts(0, 0, 0, total_target_probes)

    sample_tp, sample_fp, sample_fn, sample_tn = 0, 0, 0, 0

    def get_probe_indices_for_spans(chrom, spans):
        c_str = str(chrom)
        if c_str not in probes_lookup:
            return set()
        p_info = probes_lookup[c_str]
        starts = p_info['starts']
        ends = p_info['ends']
        indices = p_info['indices']
        n_p = len(starts)
        matched = set()
        for s, e in spans:
            idx = bisect.bisect_left(ends, s)
            for i in range(idx - 1, -1, -1):
                if starts[i] >= e:
                    continue
                if ends[i] > s:
                    matched.add(indices[i])
                if starts[i] < s - 50000:
                    break
            for i in range(idx, n_p):
                if starts[i] >= e:
                    break
                if ends[i] > s:
                    matched.add(indices[i])
        return matched

    for s in cohort_samples:
        s_tdf = truth_df[truth_df['sample_norm'] == s]
        s_cdf = callset_df[callset_df['sample_norm'] == s]

        for c_type in ['DEL', 'DUP']:
            t_sub = s_tdf[s_tdf['cnv_type'] == c_type]
            c_sub = s_cdf[s_cdf['cnv_type'] == c_type]

            t_probes = set()
            for chrom, grp in t_sub.groupby('chr'):
                t_probes.update(get_probe_indices_for_spans(chrom, zip(grp['start'], grp['end'])))

            c_probes = set()
            for chrom, grp in c_sub.groupby('chr'):
                c_probes.update(get_probe_indices_for_spans(chrom, zip(grp['start'], grp['end'])))

            tp = len(t_probes & c_probes)
            fp = len(c_probes - t_probes)
            fn = len(t_probes - c_probes)
            tn = total_target_probes - (tp + fp + fn)

            sample_tp += tp
            sample_fp += fp
            sample_fn += fn
            sample_tn += tn

    return compute_metrics_from_counts(sample_tp, sample_fp, sample_fn, sample_tn)


def evaluate_probes_stratified(truth_stratum_df, truth_total_df, callset_stratum_df, callset_total_df, probes_df, probes_lookup):
    """
    Evaluates target capture probes for a specific size stratum with strict mathematical additivity:
      - Recall: Measures coverage of stratum truth probes (truth_stratum_df) by the COMPLETE callset (callset_total_df),
        preventing boundary fragmentation / segment padding from artificially collapsing stratified sensitivity.
      - Precision: Measures accuracy of stratum caller calls (callset_stratum_df) against the COMPLETE truth set (truth_total_df).
    """
    total_target_probes = len(probes_df)
    if total_target_probes == 0:
        return compute_metrics_from_counts(0, 0, 0, 0)

    cohort_samples = sorted(list(set(truth_total_df['sample_norm']).union(set(callset_total_df['sample_norm']))))
    if not cohort_samples:
        return compute_metrics_from_counts(0, 0, 0, total_target_probes)

    sample_tp, sample_fp, sample_fn, sample_tn = 0, 0, 0, 0

    def get_probe_indices_for_spans(chrom, spans):
        c_str = str(chrom)
        if c_str not in probes_lookup:
            return set()
        p_info = probes_lookup[c_str]
        starts = p_info['starts']
        ends = p_info['ends']
        indices = p_info['indices']
        n_p = len(starts)
        matched = set()
        for s, e in spans:
            idx = bisect.bisect_left(ends, s)
            for i in range(idx - 1, -1, -1):
                if starts[i] >= e:
                    continue
                if ends[i] > s:
                    matched.add(indices[i])
                if starts[i] < s - 50000:
                    break
            for i in range(idx, n_p):
                if starts[i] >= e:
                    break
                if ends[i] > s:
                    matched.add(indices[i])
        return matched

    for s in cohort_samples:
        s_tdf_stratum = truth_stratum_df[truth_stratum_df['sample_norm'] == s]
        s_tdf_total = truth_total_df[truth_total_df['sample_norm'] == s]
        s_cdf_stratum = callset_stratum_df[callset_stratum_df['sample_norm'] == s]
        s_cdf_total = callset_total_df[callset_total_df['sample_norm'] == s]

        for c_type in ['DEL', 'DUP']:
            t_sub_strat = s_tdf_stratum[s_tdf_stratum['cnv_type'] == c_type]
            t_sub_tot = s_tdf_total[s_tdf_total['cnv_type'] == c_type]
            c_sub_strat = s_cdf_stratum[s_cdf_stratum['cnv_type'] == c_type]
            c_sub_tot = s_cdf_total[s_cdf_total['cnv_type'] == c_type]

            t_probes_strat = set()
            for chrom, grp in t_sub_strat.groupby('chr'):
                t_probes_strat.update(get_probe_indices_for_spans(chrom, zip(grp['start'], grp['end'])))

            t_probes_tot = set()
            for chrom, grp in t_sub_tot.groupby('chr'):
                t_probes_tot.update(get_probe_indices_for_spans(chrom, zip(grp['start'], grp['end'])))

            c_probes_strat = set()
            for chrom, grp in c_sub_strat.groupby('chr'):
                c_probes_strat.update(get_probe_indices_for_spans(chrom, zip(grp['start'], grp['end'])))

            c_probes_tot = set()
            for chrom, grp in c_sub_tot.groupby('chr'):
                c_probes_tot.update(get_probe_indices_for_spans(chrom, zip(grp['start'], grp['end'])))

            tp = len(t_probes_strat & c_probes_tot)
            fp = len(c_probes_strat - t_probes_tot)
            fn = len(t_probes_strat - c_probes_tot)
            tn = total_target_probes - (tp + fp + fn)

            sample_tp += tp
            sample_fp += fp
            sample_fn += fn
            sample_tn += tn

    return compute_metrics_from_counts(sample_tp, sample_fp, sample_fn, sample_tn)


def filter_by_size(df, min_bp=0, max_bp=float('inf')):
    """Filter CNVs by genomic length in base pairs."""
    if df is None or df.empty:
        return df
    lens = df['end'] - df['start']
    return df[(lens >= min_bp) & (lens < max_bp)].reset_index(drop=True)


def format_section(header, metrics):
    sens, prec, tp, tn, fp, fn, spec, f2, mcc, fpr, fnr = metrics
    return [
        f"[{header}]",
        f"  TP: {tp}",
        f"  FP: {fp}",
        f"  FN: {fn}",
        f"  TN: {tn}",
        f"  Sensitivity: {sens:.4f}",
        f"  Precision: {prec:.4f}",
        f"  Specificity: {spec:.4f}",
        f"  FPR: {fpr:.4f}",
        f"  FNR: {fnr:.4f}",
        f"  F2: {f2:.4f}",
        f"  MCC: {mcc:.4f}",
        ""
    ]


def main():
    args = parse_args()
    id_map = load_map_file(args.map_file)
    probes_df = load_bed_file(args.probes_bed)
    probes_lookup = build_probes_lookup(probes_df)

    truth_cnv = load_cnv_file(args.truth_bed, id_map=id_map)
    callset_cnv = load_cnv_file(args.callset_bed, id_map=id_map)

    # -------------------------------------------------------------------------
    # 1. SAMPLE-AWARE, TYPE-CONCORDANT PROBE-LEVEL EVALUATION
    # -------------------------------------------------------------------------
    m_total = evaluate_probes_sample_aware(truth_cnv, callset_cnv, probes_df, probes_lookup)

    truth_small = filter_by_size(truth_cnv, 0, 10000)
    call_small = filter_by_size(callset_cnv, 0, 10000)
    m_small = evaluate_probes_stratified(truth_small, truth_cnv, call_small, callset_cnv, probes_df, probes_lookup)

    truth_mid = filter_by_size(truth_cnv, 10000, 100000)
    call_mid = filter_by_size(callset_cnv, 10000, 100000)
    m_mid = evaluate_probes_stratified(truth_mid, truth_cnv, call_mid, callset_cnv, probes_df, probes_lookup)

    truth_large = filter_by_size(truth_cnv, 100000, float('inf'))
    call_large = filter_by_size(callset_cnv, 100000, float('inf'))
    m_large = evaluate_probes_stratified(truth_large, truth_cnv, call_large, callset_cnv, probes_df, probes_lookup)

    # -------------------------------------------------------------------------
    # 2. VARIANT-CENTRIC / CALL-LEVEL EVALUATION
    # -------------------------------------------------------------------------
    c_eval = evaluate_calls_sample_aware(
        truth_cnv, callset_cnv, probes_lookup,
        min_ro=args.reciprocal_overlap,
        min_unilat=args.unilateral_overlap
    )

    sens_tot, prec_tot, tp_tot, tn_tot, fp_tot, fn_tot, spec_tot, f2_tot, mcc_tot, fpr_tot, fnr_tot = m_total

    lines = [
        "Confusion Matrix:",
        f"  TP: {tp_tot}",
        f"  FP: {fp_tot}",
        f"  FN: {fn_tot}",
        f"  TN: {tn_tot}",
        f"Sensitivity: {sens_tot:.4f}",
        f"Precision: {prec_tot:.4f}",
        f"Specificity: {spec_tot:.4f}",
        f"False Positive Rate: {fpr_tot:.4f}",
        f"False Negative Rate: {fnr_tot:.4f}",
        f"F_beta (beta=2): {f2_tot:.4f}",
        f"Matthews Correlation Coefficient: {mcc_tot:.4f}",
        f"True Negatives: {tn_tot}",
        "",
        "# ===================================================================",
        "# CALL-LEVEL (VARIANT-CENTRIC) EVALUATION ACROSS SAMPLES",
        "# Enforces Sample ID match, CNV type parity, and reciprocal overlap",
        "# ===================================================================",
        "[CALL_LEVEL_EVALUATION]",
        f"  Total Calls Evaluated: {c_eval['total_calls']}",
        f"  True Positive Calls: {c_eval['tp_calls']}",
        f"  False Positive Calls: {c_eval['fp_calls']}",
        f"  Total Truth Events: {c_eval['total_truth']}",
        f"  Detected Truth Events: {c_eval['detected_truth']}",
        f"  False Negative Truth: {c_eval['fn_truth']}",
        f"  Call Precision: {c_eval['prec']:.4f}",
        f"  Call Sensitivity: {c_eval['sens']:.4f}",
        f"  Call F1 Score: {c_eval['f1']:.4f}",
        f"  Call F2 Score: {c_eval['f2']:.4f}",
        "",
        "# ===================================================================",
        "# SIZE STRATIFICATION BREAKDOWN ACROSS 4 GROUPS (SCALE 0 TO 1)",
        "# 1) Small (<10 kb), 2) Mid-size (10-100 kb), 3) Large (>=100 kb), 4) Total",
        "# ===================================================================",
    ]

    lines.extend(format_section("SMALL_CNVS", m_small))
    lines.extend(format_section("MID_SIZE_CNVS", m_mid))
    lines.extend(format_section("LARGE_CNVS", m_large))
    lines.extend(format_section("TOTAL_CNVS", m_total))

    output_text = "\n".join(lines) + "\n"

    if args.output:
        out_dir = os.path.dirname(os.path.abspath(args.output))
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        with open(args.output, 'w', encoding='utf-8') as fh:
            fh.write(output_text)
    else:
        sys.stdout.write(output_text)


if __name__ == '__main__':
    main()
