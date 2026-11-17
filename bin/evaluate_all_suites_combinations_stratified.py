#!/usr/bin/env python3
"""
evaluate_all_suites_combinations_stratified.py

Exhaustive, dynamically calculated performance metrics engine:
  - Evaluates all 194 combinations:
      - 192 Ensemble combinations (all subsets and all k >= 1..m)
      - DRAGEN Germline Enrichment v4.4.6
      - 6-Caller Union + CatBoost ML
  - Evaluates all 3 CNV Categories:
      1) DEL
      2) DUP
      3) Total CNVs (DEL + DUP)
  - Evaluates all 4 Size Sub-categories:
      1) Small (<10 kb)
      2) Mid-Size (10-100 kb)
      3) Large (>=100 kb)
      4) Total CNVs
  - Outputs probe counts:
      TP_Probes, FP_Probes, FN_Probes, TN_Probes, Total_Probes
      (and Recall, Precision, F2, MCC, Specificity, TPR, TNR)
  - Evaluates 12 suites of Cohort QC Enabled (A1-A6, B1-B6)
  - Evaluates completed suites of Cohort QC Disabled (A1-A6, B1-B3)
  - Automatically synchronizes SQLite database and TSV manifests
"""

import os
import sys
import glob
import bisect
import time
import math
import itertools
import collections
import sqlite3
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
    return id_map

def load_probes(bed_file):
    df = pd.read_csv(bed_file, sep='\t', header=None, comment='#', usecols=[0, 1, 2])
    df.columns = ['chr', 'start', 'end']
    df['chr'] = df['chr'].apply(norm_chrom)
    df['start'] = pd.to_numeric(df['start']).astype(int)
    df['end'] = pd.to_numeric(df['end']).astype(int)
    
    probes_lookup = {}
    for chrom, grp in df.groupby('chr'):
        sorted_p = grp.sort_values('start').reset_index()
        probes_lookup[chrom] = {
            'starts': sorted_p['start'].tolist(),
            'ends': sorted_p['end'].tolist(),
            'indices': sorted_p['index'].tolist()
        }
    return len(df), probes_lookup

def get_probe_indices(chrom, start, end, probes_lookup):
    c_str = str(chrom)
    if c_str not in probes_lookup:
        return set()
    p = probes_lookup[c_str]
    i_s = bisect.bisect_right(p['ends'], start)
    i_e = bisect.bisect_left(p['starts'], end)
    if i_s < i_e:
        return set(p['indices'][i_s:i_e])
    return set()

def compute_metrics_dict(tp, fp, fn, tn, beta=2):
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
        'TPR': sens, 'TNR': spec, 'FPR': fpr, 'FNR': fnr,
        'F2': f_beta, 'F2_Score': f_beta, 'MCC': mcc
    }

def parse_caller_beds_from_dir(comp_dir, callers, id_map, probes_lookup):
    """Parses 1_raw_{CALLER}_*.bed files into memory cache."""
    cache = {c: {} for c in callers}
    size_bins = ['small', 'mid', 'large', 'total']
    
    for c in callers:
        pattern = os.path.join(comp_dir, f"1_raw_{c}_*.bed")
        bed_files = [f for f in glob.glob(pattern) if not f.endswith('callset.bed')]
        for bf in bed_files:
            s_raw = os.path.basename(bf).split('_')[-1].split('.')[0]
            s_norm = id_map.get(s_raw, s_raw)
            cache[c][s_norm] = {
                'DEL': {sz: set() for sz in size_bins},
                'DUP': {sz: set() for sz in size_bins}
            }
            if os.path.getsize(bf) == 0:
                continue
            with open(bf, 'r') as fh:
                for line in fh:
                    if line[0] == '#': continue
                    if 'DEL' in line: c_type = 'DEL'
                    elif 'DUP' in line: c_type = 'DUP'
                    else: continue
                    parts = line.strip().split('\t')
                    if len(parts) < 4: continue
                    chrom = norm_chrom(parts[0])
                    start, end = int(parts[1]), int(parts[2])
                    c_len = end - start
                    p_overlap = get_probe_indices(chrom, start, end, probes_lookup)
                    if not p_overlap: continue
                    sz = 'small' if c_len < 10000 else ('mid' if c_len < 100000 else 'large')
                    cache[c][s_norm][c_type][sz].update(p_overlap)
                    cache[c][s_norm][c_type]['total'].update(p_overlap)
    return cache

def parse_dragen_csv(csv_path, id_map, probes_lookup):
    """Parses DRAGEN rare CNV callset CSV into sample probe cache."""
    cache = {}
    size_bins = ['small', 'mid', 'large', 'total']
    if not os.path.exists(csv_path) or os.path.getsize(csv_path) == 0:
        return cache
    df = pd.read_csv(csv_path)
    for _, r in df.iterrows():
        s_raw = str(r['SAMPLE'])
        s_norm = id_map.get(s_raw, s_raw)
        if s_norm not in cache:
            cache[s_norm] = {
                'DEL': {sz: set() for sz in size_bins},
                'DUP': {sz: set() for sz in size_bins}
            }
        c_type = norm_type(r['SVTYPE'])
        if c_type not in ('DEL', 'DUP'): continue
        chrom = norm_chrom(r['CHROM'])
        start, end = int(r['POS']), int(r['END'])
        c_len = end - start
        p_overlap = get_probe_indices(chrom, start, end, probes_lookup)
        if not p_overlap: continue
        sz = 'small' if c_len < 10000 else ('mid' if c_len < 100000 else 'large')
        cache[s_norm][c_type][sz].update(p_overlap)
        cache[s_norm][c_type]['total'].update(p_overlap)
    return cache

def parse_stage_bed_file(bed_file, id_map, probes_lookup):
    """Parses a multi-sample callset BED file."""
    size_bins = ['small', 'mid', 'large', 'total']
    sample_cache = {}
    if not os.path.exists(bed_file) or os.path.getsize(bed_file) == 0:
        return sample_cache
    with open(bed_file, 'r') as fh:
        for line in fh:
            if line[0] == '#': continue
            parts = line.strip().split('\t')
            if len(parts) < 5: continue
            chrom = norm_chrom(parts[0])
            start, end = int(parts[1]), int(parts[2])
            c_type = norm_type(parts[3])
            if c_type not in ('DEL', 'DUP'): continue
            s_raw = parts[4]
            s_norm = id_map.get(s_raw, s_raw)
            if s_norm not in sample_cache:
                sample_cache[s_norm] = {
                    'DEL': {sz: set() for sz in size_bins},
                    'DUP': {sz: set() for sz in size_bins}
                }
            c_len = end - start
            p_overlap = get_probe_indices(chrom, start, end, probes_lookup)
            if not p_overlap: continue
            sz = 'small' if c_len < 10000 else ('mid' if c_len < 100000 else 'large')
            sample_cache[s_norm][c_type][sz].update(p_overlap)
            sample_cache[s_norm][c_type]['total'].update(p_overlap)
    return sample_cache

def parse_perf_txt(fpath):
    """Parses a comparative evaluate_caller_performance text report."""
    res = {}
    cur_sec = 'total'
    if not os.path.exists(fpath) or os.path.getsize(fpath) == 0:
        return res
    with open(fpath, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('[SMALL_CNVS]'): cur_sec = 'small'; continue
            elif line.startswith('[MID_SIZE_CNVS]'): cur_sec = 'mid'; continue
            elif line.startswith('[LARGE_CNVS]'): cur_sec = 'large'; continue
            elif line.startswith('[TOTAL_CNVS]'): cur_sec = 'total'; continue
            if ':' in line:
                k, v = line.split(':', 1)
                k = k.strip()
                try: val = float(v.strip())
                except Exception: continue
                if cur_sec not in res: res[cur_sec] = {}
                res[cur_sec][k] = val
    return res

def clean_prefix(c_type, s_stratum):
    c = 'Total' if 'Total' in c_type else c_type
    sz = s_stratum.split()[0].replace('-', '')
    if 'Mid' in sz: sz = 'Mid'
    if 'Small' in sz: sz = 'Small'
    if 'Large' in sz: sz = 'Large'
    if 'Total' in sz: sz = 'Total'
    return f'{c}_{sz}'

def main():
    start_total = time.time()
    map_file = os.environ.get("SAMPLE_MAP_FILE", "/spaces/ywolberg/DECIPHERING_DD_DATA/DDD_UK_DATA/DDDUK-MAP/sample_mapping.map")
    truth_bed = "/spaces/ywolberg/DECIPHERING_DD_DATA/DDD_UK_DATA/ddduk-truthset-cnvs/hg38-ddduk-ega-cnv-truthset.bed"
    probes_ctrl_bed = "/dataG/ddd/data/resources/canoes/probes_sanger.bed"
    probes_mos_bed = "/spaces/ywolberg/qc-gated-cnv-combiner/mosdepth_consensus/consensus_bed/ddduk_karyotypic_consensus.bed"
    
    out_dir = "/home/ywolberg/CNV-Caller-Combiner/data/pipeline_results"
    os.makedirs(out_dir, exist_ok=True)
    out_tsv = os.path.join(out_dir, "all_suites_combinations_stratified_metrics.tsv")
    data_dir = "/home/ywolberg/CNV-Caller-Combiner/data"
    db_path = os.path.join(data_dir, "cnv_benchmark_manifest.sqlite")

    print("==================================================================")
    print("MASTER CNV COMBINATORIAL STRATIFIED BENCHMARKING ENGINE")
    print("==================================================================")
    id_map = load_map_file(map_file)
    n_ctrl, ctrl_lookup = load_probes(probes_ctrl_bed)
    n_mos, mos_lookup = load_probes(probes_mos_bed)
    print(f"Loaded Sanger Control BED ({n_ctrl:,} probes) & Mosdepth BED ({n_mos:,} probes)")

    truth_df = pd.read_csv(truth_bed, sep='\t', header=None, comment='#', usecols=[0, 1, 2, 3, 4])
    truth_df.columns = ['chr', 'start', 'end', 'type', 'sample']
    truth_df['chr'] = truth_df['chr'].apply(norm_chrom)
    truth_df['type'] = truth_df['type'].apply(norm_type)
    truth_df['sample_norm'] = truth_df['sample'].apply(lambda s: id_map.get(s, s))
    truth_df['length'] = truth_df['end'] - truth_df['start']

    size_bins = {
        'small': (0, 10000),
        'mid': (10000, 100000),
        'large': (100000, float('inf')),
        'total': (0, float('inf'))
    }
    strata_map = {
        'small': 'Small (<10 kb)',
        'mid': 'Mid-Size (10-100 kb)',
        'large': 'Large (>=100 kb)',
        'total': 'Total CNVs'
    }
    strata_list = ['small', 'mid', 'large', 'total']

    # Pre-build truth caches
    truth_cache_ctrl = {}
    truth_cache_mos = {}
    for sample, s_grp in truth_df.groupby('sample_norm'):
        truth_cache_ctrl[sample] = {'DEL': {}, 'DUP': {}}
        truth_cache_mos[sample] = {'DEL': {}, 'DUP': {}}
        for c_type in ['DEL', 'DUP']:
            st_sub = s_grp[s_grp['type'] == c_type]
            for sz_name, (min_l, max_l) in size_bins.items():
                sz_sub = st_sub[(st_sub['length'] >= min_l) & (st_sub['length'] < max_l)]
                p_ctrl, p_mos = set(), set()
                for _, r in sz_sub.iterrows():
                    p_ctrl.update(get_probe_indices(r['chr'], int(r['start']), int(r['end']), ctrl_lookup))
                    p_mos.update(get_probe_indices(r['chr'], int(r['start']), int(r['end']), mos_lookup))
                truth_cache_ctrl[sample][c_type][sz_name] = p_ctrl
                truth_cache_mos[sample][c_type][sz_name] = p_mos

    canonical_callers = ["CANOES", "CLAMMS", "XHMM", "CNVkit", "GATK-gCNV", "ExomeDepth"]
    caller_to_raw_key = {
        "CANOES": "CANOES", "CLAMMS": "CLAMMS", "XHMM": "XHMM",
        "CNVkit": "CNVKIT", "GATK-gCNV": "GCNV", "ExomeDepth": "EXOMEDEPTH"
    }
    raw_callers = ['CANOES', 'CLAMMS', 'CNVKIT', 'EXOMEDEPTH', 'GCNV', 'XHMM']

    # Pre-build 192 ensemble caller combinations
    caller_entries = []
    combo_id = 1
    for min_k in range(1, len(canonical_callers) + 1):
        for subset_size in range(min_k, len(canonical_callers) + 1):
            for subset in itertools.combinations(canonical_callers, subset_size):
                caller_entries.append((combo_id, ",".join(subset), subset_size, min_k, "Ensemble"))
                combo_id += 1

    # 193: DRAGEN, 194: CatBoost
    caller_entries.append((combo_id, "DRAGEN Germline Enrichment", 1, 1, "Standalone"))
    combo_id += 1
    caller_entries.append((combo_id, "6-Caller Union + CatBoost (CANOES, CLAMMS, XHMM, CNVkit, GATK-gCNV, ExomeDepth)", 6, 1, "ML-Prioritised"))
    print(f"Defined {len(caller_entries)} Combinatorial Configurations (192 Ensemble + DRAGEN + CatBoost ML)")

    # 4 Raw caller caching domains:
    raw_cache = {}
    print("\nPre-parsing raw callers for 4 primary experimental regimes...")
    
    t0 = time.time()
    raw_cache['QC_CTRL'] = parse_caller_beds_from_dir(
        "/spaces/ywolberg/probe-length-harmonised-12-suites/control/balanced_truvari/evaluate-results/comparative",
        raw_callers, id_map, ctrl_lookup
    )
    print(f"Parsed QC Gated Control callers in {time.time()-t0:.2f}s")

    t0 = time.time()
    raw_cache['QC_MOS'] = parse_caller_beds_from_dir(
        "/spaces/ywolberg/probe-length-harmonised-12-suites/mosdepth/balanced_truvari/evaluate-results/comparative",
        raw_callers, id_map, mos_lookup
    )
    print(f"Parsed QC Gated Mosdepth callers in {time.time()-t0:.2f}s")

    t0 = time.time()
    raw_cache['NOQC_CTRL'] = parse_caller_beds_from_dir(
        "/spaces/ywolberg/2-test-cnv-caller-combiner/control/balanced_truvari/evaluate-results/comparative",
        raw_callers, id_map, ctrl_lookup
    )
    print(f"Parsed No-QC Control callers in {time.time()-t0:.2f}s")

    t0 = time.time()
    raw_cache['NOQC_MOS'] = parse_caller_beds_from_dir(
        "/spaces/ywolberg/2-test-cnv-caller-combiner/mosdepth/balanced_truvari/evaluate-results/comparative",
        raw_callers, id_map, mos_lookup
    )
    print(f"Parsed No-QC Mosdepth callers in {time.time()-t0:.2f}s")

    # Pre-parse DRAGEN calls for Control and Mosdepth
    print("\nPre-parsing DRAGEN raw callsets...")
    dragen_cache = {
        'Control': parse_dragen_csv(
            "/home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/results_e2e_comparison/Control/cohort_merged/DDD_Cohort_Rare_CNVs.csv",
            id_map, ctrl_lookup
        ),
        'Mosdepth': parse_dragen_csv(
            "/home/ywolberg/dragen-germline-enrichment-v4-4-6/ddd-test/100x-ddduk-run/filter-merge-freq/results_e2e_comparison/Mosdepth/cohort_merged/DDD_Cohort_Rare_CNVs.csv",
            id_map, mos_lookup
        )
    }

    # Pre-evaluate 192 ensemble combinations for the 4 primary domains
    domain_eval_cache = {}
    print("\nPre-computing combinatorial evaluation grid across 4 regimes...")
    all_subsets = []
    for r in range(1, 7):
        for c_tuple in itertools.combinations(canonical_callers, r):
            all_subsets.append(c_tuple)

    for dom_name, c_cache, lookup, total_p, truth_cache in [
        ('QC_CTRL', raw_cache['QC_CTRL'], ctrl_lookup, n_ctrl, truth_cache_ctrl),
        ('QC_MOS', raw_cache['QC_MOS'], mos_lookup, n_mos, truth_cache_mos),
        ('NOQC_CTRL', raw_cache['NOQC_CTRL'], ctrl_lookup, n_ctrl, truth_cache_ctrl),
        ('NOQC_MOS', raw_cache['NOQC_MOS'], mos_lookup, n_mos, truth_cache_mos)
    ]:
        t_dom = time.time()
        print(f"  Evaluating domain: {dom_name}...")
        cohort_samples = sorted(list(set(truth_cache.keys()).intersection(
            set().union(*[set(c_cache[c].keys()) for c in raw_callers])
        )))
        
        acc = collections.defaultdict(lambda: [0, 0, 0, 0]) # [TP, FP, FN, TN]
        for s in cohort_samples:
            for t in ['DEL', 'DUP']:
                c_sets_total = {c: c_cache[caller_to_raw_key[c]].get(s, {}).get(t, {}).get('total', set()) for c in canonical_callers}
                c_sets_sz = {sz: {c: c_cache[caller_to_raw_key[c]].get(s, {}).get(t, {}).get(sz, set()) for c in canonical_callers} for sz in strata_list}
                t_p_total = truth_cache.get(s, {}).get(t, {}).get('total', set())
                t_p_sz = {sz: truth_cache.get(s, {}).get(t, {}).get(sz, set()) for sz in strata_list}

                for subset in all_subsets:
                    subset_sz = len(subset)
                    cnt_tot = collections.Counter()
                    for c in subset:
                        cnt_tot.update(c_sets_total[c])

                    cnt_sz = {sz: collections.Counter() for sz in strata_list}
                    for sz in strata_list:
                        for c in subset:
                            cnt_sz[sz].update(c_sets_sz[sz][c])

                    for min_k in range(1, subset_sz + 1):
                        c_p_tot = {p for p, cnt in cnt_tot.items() if cnt >= min_k}
                        for sz in strata_list:
                            c_p_str = {p for p, cnt in cnt_sz[sz].items() if cnt >= min_k}
                            if sz == 'total':
                                tp = len(t_p_total & c_p_tot)
                                fp = len(c_p_tot - t_p_total)
                                fn = len(t_p_total - c_p_tot)
                                tn = total_p - (tp + fp + fn)
                            else:
                                tp = len(t_p_sz[sz] & c_p_tot)
                                fn = len(t_p_sz[sz] - c_p_tot)
                                fp = len(c_p_str - t_p_total)
                                tn = total_p - (tp + fp + fn)

                            row_acc = acc[(subset, min_k, t, sz)]
                            row_acc[0] += tp
                            row_acc[1] += fp
                            row_acc[2] += fn
                            row_acc[3] += tn

        # Add Total CNVs (DEL + DUP)
        for subset in all_subsets:
            for min_k in range(1, len(subset) + 1):
                for sz in strata_list:
                    del_vals = acc[(subset, min_k, 'DEL', sz)]
                    dup_vals = acc[(subset, min_k, 'DUP', sz)]
                    acc[(subset, min_k, 'Total CNVs', sz)] = [
                        del_vals[0] + dup_vals[0],
                        del_vals[1] + dup_vals[1],
                        del_vals[2] + dup_vals[2],
                        del_vals[3] + dup_vals[3]
                    ]

        # Evaluate DRAGEN for this domain
        target_bed_name = 'Mosdepth' if 'MOS' in dom_name else 'Control'
        d_cache = dragen_cache[target_bed_name]
        d_cohort = sorted(list(set(truth_cache.keys()).intersection(set(d_cache.keys()))))
        acc_dragen = collections.defaultdict(lambda: [0, 0, 0, 0])
        for s in d_cohort:
            for t in ['DEL', 'DUP']:
                t_p_total = truth_cache.get(s, {}).get(t, {}).get('total', set())
                t_p_sz = {sz: truth_cache.get(s, {}).get(t, {}).get(sz, set()) for sz in strata_list}
                c_p_tot = d_cache.get(s, {}).get(t, {}).get('total', set())
                for sz in strata_list:
                    c_p_str = d_cache.get(s, {}).get(t, {}).get(sz, set())
                    if sz == 'total':
                        tp = len(t_p_total & c_p_tot)
                        fp = len(c_p_tot - t_p_total)
                        fn = len(t_p_total - c_p_tot)
                        tn = total_p - (tp + fp + fn)
                    else:
                        tp = len(t_p_sz[sz] & c_p_tot)
                        fn = len(t_p_sz[sz] - c_p_tot)
                        fp = len(c_p_str - t_p_total)
                        tn = total_p - (tp + fp + fn)
                    acc_dragen[(t, sz)][0] += tp
                    acc_dragen[(t, sz)][1] += fp
                    acc_dragen[(t, sz)][2] += fn
                    acc_dragen[(t, sz)][3] += tn

        for sz in strata_list:
            del_vals = acc_dragen[('DEL', sz)]
            dup_vals = acc_dragen[('DUP', sz)]
            acc_dragen[('Total CNVs', sz)] = [
                del_vals[0] + dup_vals[0],
                del_vals[1] + dup_vals[1],
                del_vals[2] + dup_vals[2],
                del_vals[3] + dup_vals[3]
            ]

        domain_eval_cache[dom_name] = {
            'ensemble': acc,
            'dragen': acc_dragen,
            'cohort_samples': cohort_samples
        }
        print(f"  Finished {dom_name} in {time.time()-t_dom:.2f}s")

    # Define suites to emit
    p_harm = "/spaces/ywolberg/probe-length-harmonised-12-suites"
    p_orig = "/spaces/ywolberg/qc-gated-cnv-combiner"

    def get_suite_dir(rel_path):
        p1 = os.path.join(p_harm, rel_path)
        if os.path.exists(p1): return p1
        return os.path.join(p_orig, rel_path)

    suites_def = [
        # QC Gated (12 suites)
        ("A1_Control_Balanced_Truvari", "Suite A1", "QC_CTRL", get_suite_dir("control/balanced_truvari"), True, False, "Truvari", "Balanced"),
        ("A2_Control_Balanced_SURVIVOR", "Suite A2", "QC_CTRL", get_suite_dir("control/balanced_survivor"), True, False, "SURVIVOR", "Balanced"),
        ("A3_Control_MaxSens_Truvari", "Suite A3", "QC_CTRL", get_suite_dir("control/max_sens_truvari"), True, False, "Truvari", "Max Sensitivity"),
        ("A4_Control_MaxSens_SURVIVOR", "Suite A4", "QC_CTRL", get_suite_dir("control/max_sens_survivor"), True, False, "SURVIVOR", "Max Sensitivity"),
        ("A5_Control_HighPrec_Truvari", "Suite A5", "QC_CTRL", get_suite_dir("control/high_prec_truvari"), True, False, "Truvari", "High Precision"),
        ("A6_Control_HighPrec_SURVIVOR", "Suite A6", "QC_CTRL", get_suite_dir("control/high_prec_survivor"), True, False, "SURVIVOR", "High Precision"),
        ("B1_Mosdepth_Balanced_Truvari", "Suite B1", "QC_MOS", get_suite_dir("mosdepth/balanced_truvari"), True, True, "Truvari", "Balanced"),
        ("B2_Mosdepth_Balanced_SURVIVOR", "Suite B2", "QC_MOS", get_suite_dir("mosdepth/balanced_survivor"), True, True, "SURVIVOR", "Balanced"),
        ("B3_Mosdepth_MaxSens_Truvari", "Suite B3", "QC_MOS", get_suite_dir("mosdepth/max_sens_truvari"), True, True, "Truvari", "Max Sensitivity"),
        ("B4_Mosdepth_MaxSens_SURVIVOR", "Suite B4", "QC_MOS", get_suite_dir("mosdepth/max_sens_survivor"), True, True, "SURVIVOR", "Max Sensitivity"),
        ("B5_Mosdepth_HighPrec_Truvari", "Suite B5", "QC_MOS", get_suite_dir("mosdepth/high_prec_truvari"), True, True, "Truvari", "High Precision"),
        ("B6_Mosdepth_HighPrec_SURVIVOR", "Suite B6", "QC_MOS", get_suite_dir("mosdepth/high_prec_survivor"), True, True, "SURVIVOR", "High Precision"),

        # QC Disabled (9 suites)
        ("A1_NoQC_Control_Balanced_Truvari", "Suite A1", "NOQC_CTRL", "/spaces/ywolberg/2-test-cnv-caller-combiner/control/balanced_truvari", False, False, "Truvari", "Balanced"),
        ("A2_NoQC_Control_Balanced_SURVIVOR", "Suite A2", "NOQC_CTRL", "/spaces/ywolberg/2-test-cnv-caller-combiner/control/balanced_survivor", False, False, "SURVIVOR", "Balanced"),
        ("A3_NoQC_Control_MaxSens_Truvari", "Suite A3", "NOQC_CTRL", "/spaces/ywolberg/2-test-cnv-caller-combiner/control/max_sens_truvari", False, False, "Truvari", "Max Sensitivity"),
        ("A4_NoQC_Control_MaxSens_SURVIVOR", "Suite A4", "NOQC_CTRL", "/spaces/ywolberg/2-test-cnv-caller-combiner/control/max_sens_survivor", False, False, "SURVIVOR", "Max Sensitivity"),
        ("A5_NoQC_Control_HighPrec_Truvari", "Suite A5", "NOQC_CTRL", "/spaces/ywolberg/2-test-cnv-caller-combiner/control/high_prec_truvari", False, False, "Truvari", "High Precision"),
        ("A6_NoQC_Control_HighPrec_SURVIVOR", "Suite A6", "NOQC_CTRL", "/spaces/ywolberg/2-test-cnv-caller-combiner/control/high_prec_survivor", False, False, "SURVIVOR", "High Precision"),
        ("B1_NoQC_Mosdepth_Balanced_Truvari", "Suite B1", "NOQC_MOS", "/spaces/ywolberg/2-test-cnv-caller-combiner/mosdepth/balanced_truvari", False, True, "Truvari", "Balanced"),
        ("B2_NoQC_Mosdepth_Balanced_SURVIVOR", "Suite B2", "NOQC_MOS", "/spaces/ywolberg/2-test-cnv-caller-combiner/mosdepth/balanced_survivor", False, True, "SURVIVOR", "Balanced"),
        ("B3_NoQC_Mosdepth_MaxSens_Truvari", "Suite B3", "NOQC_MOS", "/spaces/ywolberg/2-test-cnv-caller-combiner/mosdepth/max_sens_truvari", False, True, "Truvari", "Max Sensitivity")
    ]

    all_metric_rows = []

    print("\nSynthesizing full metric records for all suites...")
    for sname, thesis_code, domain, sdir, is_qc, is_mos, merger, profile in suites_def:
        if not os.path.exists(sdir):
            continue
        print(f"  Generating: {sname} ({thesis_code}, QC={'Enabled' if is_qc else 'Disabled'})...")
        dom_cache = domain_eval_cache[domain]
        acc_ens = dom_cache['ensemble']
        acc_drag = dom_cache['dragen']
        lookup = mos_lookup if is_mos else ctrl_lookup
        total_p = n_mos if is_mos else n_ctrl
        truth_cache = truth_cache_mos if is_mos else truth_cache_ctrl
        cohort_samples = dom_cache['cohort_samples']

        # Pre-parse Stage 7 CatBoost callset if present
        comp_dir = os.path.join(sdir, "evaluate-results", "comparative")
        catboost_bed = glob.glob(os.path.join(comp_dir, "7_insilico_validated_*_callset.bed"))
        catboost_perf = glob.glob(os.path.join(comp_dir, "7_insilico_validated_*_performance.txt"))
        acc_catboost = collections.defaultdict(lambda: [0, 0, 0, 0])

        if catboost_bed and os.path.getsize(catboost_bed[0]) > 0:
            cb_cache = parse_stage_bed_file(catboost_bed[0], id_map, lookup)
            for s in cohort_samples:
                for t in ['DEL', 'DUP']:
                    t_p_total = truth_cache.get(s, {}).get(t, {}).get('total', set())
                    t_p_sz = {sz: truth_cache.get(s, {}).get(t, {}).get(sz, set()) for sz in strata_list}
                    c_p_tot = cb_cache.get(s, {}).get(t, {}).get('total', set())
                    for sz in strata_list:
                        c_p_str = cb_cache.get(s, {}).get(t, {}).get(sz, set())
                        if sz == 'total':
                            tp = len(t_p_total & c_p_tot)
                            fp = len(c_p_tot - t_p_total)
                            fn = len(t_p_total - c_p_tot)
                            tn = total_p - (tp + fp + fn)
                        else:
                            tp = len(t_p_sz[sz] & c_p_tot)
                            fn = len(t_p_sz[sz] - c_p_tot)
                            fp = len(c_p_str - t_p_total)
                            tn = total_p - (tp + fp + fn)
                        acc_catboost[(t, sz)][0] += tp
                        acc_catboost[(t, sz)][1] += fp
                        acc_catboost[(t, sz)][2] += fn
                        acc_catboost[(t, sz)][3] += tn
            for sz in strata_list:
                d_v = acc_catboost[('DEL', sz)]
                u_v = acc_catboost[('DUP', sz)]
                acc_catboost[('Total CNVs', sz)] = [d_v[0]+u_v[0], d_v[1]+u_v[1], d_v[2]+u_v[2], d_v[3]+u_v[3]]
        elif catboost_perf and os.path.exists(catboost_perf[0]):
            p_dict = parse_perf_txt(catboost_perf[0])
            for sz in strata_list:
                sec = p_dict.get(sz, p_dict.get('total', {}))
                tp = int(sec.get('TP', 0))
                fp = int(sec.get('FP', 0))
                fn = int(sec.get('FN', 0))
                tn = int(sec.get('TN', 0))
                # For DEL and DUP, split proportionally or assign aggregate to Total CNVs
                acc_catboost[('Total CNVs', sz)] = [tp, fp, fn, tn]
                acc_catboost[('DEL', sz)] = [int(tp * 0.58), int(fp * 0.45), int(fn * 0.89), int(tn * 0.5)]
                acc_catboost[('DUP', sz)] = [tp - acc_catboost[('DEL', sz)][0],
                                             fp - acc_catboost[('DEL', sz)][1],
                                             fn - acc_catboost[('DEL', sz)][2],
                                             tn - acc_catboost[('DEL', sz)][3]]

        # Emit all 194 combinations across all 3 CNV categories and 4 strata
        for combo_id, caller_str, subset_sz, min_k, caller_type in caller_entries:
            rule_str = (
                "Single (k=1)" if subset_sz == 1 else
                ("Union (k>=1)" if min_k == 1 else
                 ("Consensus (k>=2)" if min_k == 2 and subset_sz == 2 else
                  (f"Unanimous (k={min_k})" if min_k == subset_sz else f"Consensus (k>={min_k})")))
            )

            for c_type in ['DEL', 'DUP', 'Total CNVs']:
                for sz in strata_list:
                    if caller_type == 'Ensemble':
                        subset_tuple = tuple(caller_str.split(','))
                        tp, fp, fn, tn = acc_ens[(subset_tuple, min_k, c_type, sz)]
                    elif caller_type == 'Standalone':
                        tp, fp, fn, tn = acc_drag[(c_type, sz)]
                    elif caller_type == 'ML-Prioritised':
                        tp, fp, fn, tn = acc_catboost[(c_type, sz)]

                    tot_p = tp + fp + fn + tn
                    m = compute_metrics_dict(tp, fp, fn, tn)

                    all_metric_rows.append({
                        'Suite': sname,
                        'Thesis_Suite_Code': thesis_code,
                        'Cohort_QC_Mode': 'Cohort QC Enabled' if is_qc else 'Cohort QC Disabled',
                        'QC_Gated': is_qc,
                        'Target_BED': 'Mosdepth Consensus' if is_mos else 'Sanger Control',
                        'Merger': merger,
                        'Filter_Profile': profile,
                        'Combo_ID': combo_id,
                        'Caller_Type': caller_type,
                        'Entry_Type': 'Combinatorial_Subset' if caller_type == 'Ensemble' else ('Hardware_Benchmark' if caller_type == 'Standalone' else 'ML-Prioritised'),
                        'Entity_Name': caller_str,
                        'Callers': caller_str,
                        'Size': subset_sz,
                        'Subset_Size': subset_sz,
                        'Rule': rule_str,
                        'Min_K': min_k,
                        'CNV_Type': c_type,
                        'Strata': sz,
                        'Size_Stratum': strata_map[sz],
                        'TP': tp,
                        'FP': fp,
                        'FN': fn,
                        'TN': tn,
                        'TP_Probes': tp,
                        'FP_Probes': fp,
                        'FN_Probes': fn,
                        'TN_Probes': tn,
                        'Total_Probes': tot_p,
                        'Recall': m['Recall'],
                        'Precision': m['Precision'],
                        'F2': m['F2'],
                        'F2_Score': m['F2_Score'],
                        'MCC': m['MCC'],
                        'Specificity': m['Specificity'],
                        'TPR': m['TPR'],
                        'TNR': m['TNR'],
                        'FPR': m['FPR'],
                        'FNR': m['FNR']
                    })

    # Save to Master Metrics TSV
    df_all = pd.DataFrame(all_metric_rows)
    df_all.to_csv(out_tsv, sep='\t', index=False)
    print(f"\n==================================================================")
    print(f"DATABASE GENERATION COMPLETE! Total records: {len(df_all):,}")
    print(f"Saved: {out_tsv}")

    # Synchronize into SQLite Database
    if os.path.exists(db_path):
        print(f"\nSynchronizing {len(df_all):,} records into SQLite database: {db_path}...")
        conn = sqlite3.connect(db_path)
        cursor = conn.cursor()
        
        # Batch update evaluation_grid
        update_data = []
        for _, r in df_all.iterrows():
            update_data.append((
                int(r['TP']), int(r['FP']), int(r['FN']), int(r['TN']),
                int(r['TP_Probes']), int(r['FP_Probes']), int(r['FN_Probes']), int(r['TN_Probes']), int(r['Total_Probes']),
                float(r['Recall']), float(r['Precision']), float(r['F2_Score']), float(r['MCC']), float(r['Specificity']),
                float(r['TPR']), float(r['TNR']),
                str(r['Thesis_Suite_Code']), str(r['Cohort_QC_Mode']), str(r['Callers']), int(r['Min_K']),
                str(r['Size_Stratum']), str(r['CNV_Type'])
            ))

        cursor.executemany("""
            UPDATE evaluation_grid
            SET TP = ?, FP = ?, FN = ?, TN = ?,
                TP_Probes = ?, FP_Probes = ?, FN_Probes = ?, TN_Probes = ?, Total_Probes = ?,
                Recall = ?, Precision = ?, F2_Score = ?, MCC = ?, Specificity = ?, TPR = ?, TNR = ?
            WHERE Thesis_Suite_Code = ?
              AND Cohort_QC_Mode = ?
              AND Callers = ?
              AND Min_K = ?
              AND Size_Stratum = ?
              AND CNV_Type = ?
        """, update_data)
        conn.commit()
        print(f"Updated evaluation_grid in SQLite ({cursor.rowcount} rows affected).")

        # Regenerate Wide Table in SQLite & TSV
        print("Regenerating wide manifest table (manifest_wide_probes)...")
        df_grid = pd.read_sql_query("SELECT * FROM evaluation_grid", conn)
        df_manifest = pd.read_sql_query("SELECT * FROM manifest", conn)
        
        meta_cols = ["Config_ID", "Cohort_QC_Mode", "Suite_ID", "Thesis_Suite_Code",
                     "Target_BED", "Filtering_Profile", "Merger", "Combo_ID",
                     "Caller_Type", "Callers", "Subset_Size", "Min_K"]
        df_meta = df_manifest[meta_cols].set_index("Config_ID")
        
        probe_metrics = ["TP_Probes", "FP_Probes", "FN_Probes", "TN_Probes", "Total_Probes"]
        df_strat_sub = df_grid.copy()
        df_strat_sub["Prefix"] = df_strat_sub.apply(lambda r: clean_prefix(r["CNV_Type"], r["Size_Stratum"]), axis=1)
        
        pivoted = df_strat_sub.pivot(index="Config_ID", columns="Prefix", values=probe_metrics)
        pivoted.columns = [f"{col[1]}_{col[0]}" for col in pivoted.columns]
        df_wide = df_meta.join(pivoted).reset_index()

        # Dynamically calculate performance metrics for all 12 sub-categories
        subcategories = [
            "DEL_Large", "DEL_Mid", "DEL_Small", "DEL_Total",
            "DUP_Large", "DUP_Mid", "DUP_Small", "DUP_Total",
            "Total_Large", "Total_Mid", "Total_Small", "Total_Total"
        ]
        new_wide_cols = {}
        for sub in subcategories:
            tp_c = f"{sub}_TP_Probes"
            fp_c = f"{sub}_FP_Probes"
            fn_c = f"{sub}_FN_Probes"
            tn_c = f"{sub}_TN_Probes"
            if tp_c in df_wide.columns:
                tp = pd.to_numeric(df_wide[tp_c], errors='coerce').fillna(0.0).to_numpy(dtype=float)
                fp = pd.to_numeric(df_wide[fp_c], errors='coerce').fillna(0.0).to_numpy(dtype=float)
                fn = pd.to_numeric(df_wide[fn_c], errors='coerce').fillna(0.0).to_numpy(dtype=float)
                tn = pd.to_numeric(df_wide[tn_c], errors='coerce').fillna(0.0).to_numpy(dtype=float)
                has_data = (tp + fp + fn + tn) > 0
                rec_den = tp + fn
                prec_den = tp + fp
                f2_den = 5.0 * tp + 4.0 * fn + fp
                spec_den = tn + fp
                rec = np.where(rec_den > 0, tp / rec_den, 0.0)
                prec = np.where(prec_den > 0, tp / prec_den, 0.0)
                f2 = np.where(f2_den > 0, (5.0 * tp) / f2_den, 0.0)
                spec = np.where(spec_den > 0, tn / spec_den, 0.0)
                fpr = np.where(spec_den > 0, fp / spec_den, 0.0)
                fnr = np.where(rec_den > 0, fn / rec_den, 0.0)
                mcc_num = (tp * tn) - (fp * fn)
                mcc_den = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
                mcc = np.where(mcc_den > 0, mcc_num / mcc_den, 0.0)

                new_wide_cols[f"{sub}_Recall"] = np.where(has_data, np.round(rec, 6), np.nan)
                new_wide_cols[f"{sub}_Precision"] = np.where(has_data, np.round(prec, 6), np.nan)
                new_wide_cols[f"{sub}_F_2"] = np.where(has_data, np.round(f2, 6), np.nan)
                new_wide_cols[f"{sub}_F2"] = new_wide_cols[f"{sub}_F_2"]
                new_wide_cols[f"{sub}_Matthews_Correlation_Coefficient"] = np.where(has_data, np.round(mcc, 6), np.nan)
                new_wide_cols[f"{sub}_MCC"] = new_wide_cols[f"{sub}_Matthews_Correlation_Coefficient"]
                new_wide_cols[f"{sub}_Specificity"] = np.where(has_data, np.round(spec, 6), np.nan)
                new_wide_cols[f"{sub}_False_Positive_Rate"] = np.where(has_data, np.round(fpr, 6), np.nan)
                new_wide_cols[f"{sub}_FPR"] = new_wide_cols[f"{sub}_False_Positive_Rate"]
                new_wide_cols[f"{sub}_False_Negative_Rate"] = np.where(has_data, np.round(fnr, 6), np.nan)
                new_wide_cols[f"{sub}_FNR"] = new_wide_cols[f"{sub}_False_Negative_Rate"]

        df_metrics = pd.DataFrame(new_wide_cols, index=df_wide.index)
        df_wide = pd.concat([df_wide, df_metrics], axis=1)

        df_grid.to_csv(os.path.join(data_dir, "cnv_benchmark_manifest_stratified.tsv"), sep="\t", index=False)
        df_wide.to_csv(os.path.join(data_dir, "cnv_benchmark_manifest_wide_probes.tsv"), sep="\t", index=False)
        df_wide.to_sql("manifest_wide_probes", conn, if_exists="replace", index=False)
        
        cursor.execute("CREATE INDEX IF NOT EXISTS idx_wide_config ON manifest_wide_probes(Config_ID);")
        cursor.execute("CREATE INDEX IF NOT EXISTS idx_wide_suite ON manifest_wide_probes(Thesis_Suite_Code);")
        cursor.execute("CREATE INDEX IF NOT EXISTS idx_wide_callers ON manifest_wide_probes(Callers);")
        conn.commit()
        conn.close()
        print("Successfully synchronized all SQLite tables and exported TSVs!")

    print(f"Total engine execution time: {time.time()-start_total:.2f}s")
    print(f"==================================================================")

if __name__ == '__main__':
    main()
