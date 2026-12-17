#!/usr/bin/env python3
"""
Purpose:
    Offline prototype evaluating probe-level sensitivity, precision, F2, and
    MCC across caller combinations stratified by CNV length (Small/Mid/Large).
Usage:
    python3 benchmarks/model_comparisons/test_stratified_evaluation.py
Inputs:
    Target BED, truthset BED, optional ID map, and per-caller VCF directories.
Outputs:
    Console summary of size-stratified combinatorial benchmark metrics.
Author/Context: CNV-Caller-Combiner Benchmarking Suite
"""

import os
import sys
import glob
import bisect
import time
import math
import itertools
import pandas as pd
import numpy as np

def norm_chrom(c):
    return str(c).strip().replace('chr', '').replace('CHR', '')

def norm_type(t):
    s = str(t).strip().upper()
    if 'DEL' in s or s in ('1', '0', 'LOSS'):
        return 'DEL'
    if 'DUP' in s or s in ('3', '4', 'GAIN'):
        return 'DUP'
    return 'CNV'

def load_map_file(map_file):
    if not map_file or not os.path.exists(map_file):
        return {}
    id_map = {}
    with open(map_file, 'r') as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 2:
                id_map[parts[0]] = parts[1]
                id_map[parts[1]] = parts[0]
    return id_map

def load_bed_file(bed_file):
    df = pd.read_csv(bed_file, sep='\t', header=None, comment='#', usecols=[0, 1, 2])
    df.columns = ['chr', 'start', 'end']
    df['chr'] = df['chr'].apply(norm_chrom)
    df['start'] = pd.to_numeric(df['start'], errors='coerce').fillna(0).astype(int)
    df['end'] = pd.to_numeric(df['end'], errors='coerce').fillna(0).astype(int)
    return df

def build_probes_lookup(probes_df):
    probes_by_chr = {}
    for chrom, grp in probes_df.groupby('chr'):
        sorted_p = grp.sort_values('start').reset_index()
        probes_by_chr[str(chrom)] = {
            'starts': sorted_p['start'].tolist(),
            'ends': sorted_p['end'].tolist(),
            'indices': sorted_p['index'].tolist()
        }
    return probes_by_chr

def get_probe_indices_for_interval(chrom, start, end, probes_lookup):
    c_str = str(chrom)
    if c_str not in probes_lookup:
        return set()
    p = probes_lookup[c_str]
    i_s = bisect.bisect_right(p['ends'], start)
    i_e = bisect.bisect_left(p['starts'], end)
    if i_s < i_e:
        return set(p['indices'][i_s:i_e])
    return set()

def compute_metrics(tp, fp, fn, tn, beta=2):
    sens = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    spec = tn / (tn + fp) if (tn + fp) > 0 else 0.0
    fpr = fp / (tn + fp) if (tn + fp) > 0 else 0.0
    fnr = fn / (tp + fn) if (tp + fn) > 0 else 0.0
    f_beta_denom = (beta ** 2 * prec) + sens
    f_beta = (1 + beta ** 2) * (prec * sens) / f_beta_denom if f_beta_denom > 0 else 0.0
    mcc_denom = math.sqrt(float(tp + fp) * float(tp + fn) * float(tn + fp) * float(tn + fn))
    mcc = ((tp * tn) - (fp * fn)) / mcc_denom if mcc_denom > 0 else 0.0
    return {
        'TP': tp, 'FP': fp, 'FN': fn, 'TN': tn,
        'Recall': sens, 'Precision': prec, 'Specificity': spec,
        'FPR': fpr, 'FNR': fnr, 'F2': f_beta, 'MCC': mcc
    }

def main():
    probes_bed = "/path/to/references/ddd/data/resources/canoes/probes_sanger.bed"
    truth_bed = "/path/to/workspace/DECIPHERING_DD_DATA/DDD_UK_DATA/ddduk-truthset-cnvs/hg38-ddduk-ega-cnv-truthset.bed"
    map_file = os.environ.get("SAMPLE_MAP_FILE", "/path/to/workspace/DECIPHERING_DD_DATA/DDD_UK_DATA/DDDUK-MAP/sample_mapping.map")
    suite_dir = "/path/to/workspace/qc-gated-cnv-combiner/control/balanced_truvari"

    t0 = time.time()
    id_map = load_map_file(map_file)
    probes_df = load_bed_file(probes_bed)
    probes_lookup = build_probes_lookup(probes_df)
    total_target_probes = len(probes_df)
    print(f"Loaded {total_target_probes} probes in {time.time()-t0:.2f}s")

    truth_df = pd.read_csv(truth_bed, sep='\t', header=None, comment='#', usecols=[0, 1, 2, 3, 4])
    truth_df.columns = ['chr', 'start', 'end', 'cnv_type', 'sample']
    truth_df['chr'] = truth_df['chr'].apply(norm_chrom)
    truth_df['cnv_type'] = truth_df['cnv_type'].apply(norm_type)
    truth_df['sample_norm'] = truth_df['sample'].apply(lambda s: id_map.get(s, s))
    truth_df['length'] = truth_df['end'] - truth_df['start']

    size_bins = {
        'small': (0, 10000),
        'mid': (10000, 100000),
        'large': (100000, float('inf')),
        'total': (0, float('inf'))
    }

    # Pre-calculate truth probes
    truth_cache = {}
    for sample, s_grp in truth_df.groupby('sample_norm'):
        truth_cache[sample] = {}
        for c_type in ['DEL', 'DUP']:
            truth_cache[sample][c_type] = {}
            st_sub = s_grp[s_grp['cnv_type'] == c_type]
            for sz_name, (min_l, max_l) in size_bins.items():
                sz_sub = st_sub[(st_sub['length'] >= min_l) & (st_sub['length'] < max_l)]
                p_set = set()
                for _, r in sz_sub.iterrows():
                    p_set.update(get_probe_indices_for_interval(r['chr'], int(r['start']), int(r['end']), probes_lookup))
                truth_cache[sample][c_type][sz_name] = p_set

    callers = ['CANOES', 'CLAMMS', 'CNVKIT', 'EXOMEDEPTH', 'GCNV', 'XHMM']
    caller_cache = {c: {} for c in callers}
    comp_dir = os.path.join(suite_dir, "evaluate-results", "comparative")

    print("Loading caller BED files with fast parsing...")
    t1 = time.time()
    for c in callers:
        pattern = os.path.join(comp_dir, f"1_raw_{c}_*.bed")
        bed_files = [f for f in glob.glob(pattern) if not f.endswith("callset.bed")]
        for bf in bed_files:
            s_raw = os.path.basename(bf).split('_')[-1].split('.')[0]
            s_norm = id_map.get(s_raw, s_raw)
            caller_cache[c][s_norm] = {
                'DEL': {sz: set() for sz in size_bins},
                'DUP': {sz: set() for sz in size_bins}
            }
            if os.path.getsize(bf) == 0:
                continue
            with open(bf, 'r') as fh:
                for line in fh:
                    if line.startswith('#'):
                        continue
                    parts = line.strip().split('\t')
                    if len(parts) < 4:
                        continue
                    chrom = norm_chrom(parts[0])
                    start = int(parts[1])
                    end = int(parts[2])
                    c_type = norm_type(parts[3])
                    if c_type not in ('DEL', 'DUP'):
                        continue
                    c_len = end - start
                    p_overlap = get_probe_indices_for_interval(chrom, start, end, probes_lookup)
                    if not p_overlap:
                        continue
                    # Add to size bins
                    for sz_name, (min_l, max_l) in size_bins.items():
                        if min_l <= c_len < max_l:
                            caller_cache[c][s_norm][c_type][sz_name].update(p_overlap)

    print(f"All callers loaded in {time.time()-t1:.2f}s!")

    cohort_samples = sorted(list(truth_cache.keys()))
    print(f"Cohort samples: {len(cohort_samples)}")

    print("\n--- SINGLE CALLER BENCHMARKS (TOTAL CNVs) ---")
    for c in callers:
        tot_tp, tot_fp, tot_fn, tot_tn = 0, 0, 0, 0
        for s in cohort_samples:
            for c_type in ['DEL', 'DUP']:
                t_probes = truth_cache.get(s, {}).get(c_type, {}).get('total', set())
                c_probes = caller_cache[c].get(s, {}).get(c_type, {}).get('total', set())
                tp = len(t_probes & c_probes)
                fp = len(c_probes - t_probes)
                fn = len(t_probes - c_probes)
                tn = total_target_probes - (tp + fp + fn)
                tot_tp += tp
                tot_fp += fp
                tot_fn += fn
                tot_tn += tn
        res = compute_metrics(tot_tp, tot_fp, tot_fn, tot_tn)
        print(f"{c:12s}: Recall={res['Recall']:.4f}, Prec={res['Precision']:.4f}, F2={res['F2']:.4f}, MCC={res['MCC']:.4f}, Spec={res['Specificity']:.4f}, FPR={res['FPR']:.6f}, FNR={res['FNR']:.4f}")

    # Test Optimal Quadrumvirate (CANOES + CNVKIT + EXOMEDEPTH + GCNV) at k >= 2
    quad = ['CANOES', 'CNVKIT', 'EXOMEDEPTH', 'GCNV']
    print("\n--- OPTIMAL QUADRUMVIRATE (CAN+CNV+ED+GATK, k >= 2) ACROSS 4 SIZE STRATA ---")
    for sz_name in ['small', 'mid', 'large', 'total']:
        tot_tp, tot_fp, tot_fn, tot_tn = 0, 0, 0, 0
        for s in cohort_samples:
            for c_type in ['DEL', 'DUP']:
                t_probes = truth_cache.get(s, {}).get(c_type, {}).get(sz_name, set())
                # k >= 2 intersection/consensus
                probe_counts = {}
                for c in quad:
                    for p in caller_cache[c].get(s, {}).get(c_type, {}).get(sz_name, set()):
                        probe_counts[p] = probe_counts.get(p, 0) + 1
                c_probes = {p for p, cnt in probe_counts.items() if cnt >= 2}
                tp = len(t_probes & c_probes)
                fp = len(c_probes - t_probes)
                fn = len(t_probes - c_probes)
                tn = total_target_probes - (tp + fp + fn)
                tot_tp += tp
                tot_fp += fp
                tot_fn += fn
                tot_tn += tn
        res = compute_metrics(tot_tp, tot_fp, tot_fn, tot_tn)
        print(f"[{sz_name.upper():5s}]: Recall={res['Recall']:.4f}, Prec={res['Precision']:.4f}, F2={res['F2']:.4f}, MCC={res['MCC']:.4f}, Spec={res['Specificity']:.4f}, FPR={res['FPR']:.6f}, FNR={res['FNR']:.4f}")

    print("\nTotal execution time:", f"{time.time()-t0:.2f}s")

if __name__ == '__main__':
    main()
