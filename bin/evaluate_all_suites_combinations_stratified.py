#!/usr/bin/env python3
"""
evaluate_all_suites_combinations_stratified.py

Exhaustive, dynamically calculated performance metrics across:
  - 12 suites of Cohort QC Enabled (A1-A6, B1-B6)
  - Suites of Cohort QC Disabled (A1-A6, B1-B3)
  - 4 CNV size configurations:
      1) Small CNVs (<10 kb)
      2) Mid-size CNVs (10-100 kb)
      3) Large CNVs (>=100 kb)
      4) Total CNVs
  - All 63 caller combinations:
      - Unions (k >= 1)
      - Consensus (k >= 2)
      - Unanimous intersections (k = m)
  - Ensemble pipeline stages (Merged, Refined, CatBoost ML, AF-filtered)
  - DRAGEN hardware benchmark

Metrics calculated: Recall, Precision, F2, MCC, Specificity, FPR, FNR, TP, FP, FN, TN.
Outputs:
  - Comprehensive TSV: data/pipeline_results/all_suites_combinations_stratified_metrics.tsv
  - LaTeX appendix tables: CNV-Caller-Combiner-phd-thesis/appendices/
  - Synthesis tables for main text Chapter 4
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
        'FPR': fpr, 'FNR': fnr, 'F2': f_beta, 'MCC': mcc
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

def parse_stage_bed_file(bed_file, id_map, probes_lookup):
    """Parses a multi-sample callset BED file (e.g. 4_merged_intrasample...callset.bed)."""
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

def main():
    start_total = time.time()
    map_file = "/spaces/ywolberg/DECIPHERING_DD_DATA/DDD_UK_DATA/DDDUK-MAP/EGAF-EGAN-ddduk.map"
    truth_bed = "/spaces/ywolberg/DECIPHERING_DD_DATA/DDD_UK_DATA/ddduk-truthset-cnvs/hg38-ddduk-ega-cnv-truthset.bed"
    probes_ctrl_bed = "/dataG/ddd/data/resources/canoes/probes_sanger.bed"
    probes_mos_bed = "/spaces/ywolberg/qc-gated-cnv-combiner/mosdepth_consensus/consensus_bed/ddduk_karyotypic_consensus.bed"
    
    out_dir = "/home/ywolberg/CNV-Caller-Combiner/data/pipeline_results"
    os.makedirs(out_dir, exist_ok=True)
    out_tsv = os.path.join(out_dir, "all_suites_combinations_stratified_metrics.tsv")

    print("==================================================================")
    print("MASTER CNV COMBINATORIAL STRATIFIED BENCHMARKING ENGINE")
    print("==================================================================")
    id_map = load_map_file(map_file)
    n_ctrl, ctrl_lookup = load_probes(probes_ctrl_bed)
    n_mos, mos_lookup = load_probes(probes_mos_bed)
    print(f"Loaded Control BED ({n_ctrl} probes) and Mosdepth BED ({n_mos} probes)")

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

    callers = ['CANOES', 'CLAMMS', 'CNVKIT', 'EXOMEDEPTH', 'GCNV', 'XHMM']
    short_codes = {
        'CANOES': 'CAN', 'CLAMMS': 'CLM', 'CNVKIT': 'CNV',
        'EXOMEDEPTH': 'ED', 'GCNV': 'GATK', 'XHMM': 'XHM'
    }

    # Generate 63 combinations
    combos = []
    for r in range(1, 7):
        for c_tuple in itertools.combinations(callers, r):
            combos.append(c_tuple)

    # 4 Raw caller caching domains:
    # 1: QC Gated Control
    # 2: QC Gated Mosdepth
    # 3: No-QC Control
    # 4: No-QC Mosdepth
    raw_cache = {}
    print("\nPre-parsing raw callers for 4 primary experimental regimes...")
    
    t0 = time.time()
    ctrl_dir = "/spaces/ywolberg/probe-length-harmonised-12-suites/control/balanced_truvari"
    if not os.path.exists(ctrl_dir):
        ctrl_dir = "/spaces/ywolberg/qc-gated-cnv-combiner/control/balanced_truvari"
    raw_cache['QC_CTRL'] = parse_caller_beds_from_dir(
        os.path.join(ctrl_dir, "evaluate-results", "comparative"),
        callers, id_map, ctrl_lookup
    )
    print(f"Parsed QC Gated Control callers in {time.time()-t0:.2f}s")

    t0 = time.time()
    mos_dir = "/spaces/ywolberg/probe-length-harmonised-12-suites/mosdepth/balanced_truvari"
    if not os.path.exists(mos_dir):
        mos_dir = "/spaces/ywolberg/qc-gated-cnv-combiner/mosdepth/balanced_truvari"
    raw_cache['QC_MOS'] = parse_caller_beds_from_dir(
        os.path.join(mos_dir, "evaluate-results", "comparative"),
        callers, id_map, mos_lookup
    )
    print(f"Parsed QC Gated Mosdepth callers in {time.time()-t0:.2f}s")

    t0 = time.time()
    raw_cache['NOQC_CTRL'] = parse_caller_beds_from_dir(
        "/spaces/ywolberg/2-test-cnv-caller-combiner/control/balanced_truvari/evaluate-results/comparative",
        callers, id_map, ctrl_lookup
    )
    print(f"Parsed No-QC Control callers in {time.time()-t0:.2f}s")

    t0 = time.time()
    raw_cache['NOQC_MOS'] = parse_caller_beds_from_dir(
        "/spaces/ywolberg/2-test-cnv-caller-combiner/mosdepth/balanced_truvari/evaluate-results/comparative",
        callers, id_map, mos_lookup
    )
    print(f"Parsed No-QC Mosdepth callers in {time.time()-t0:.2f}s")

    # Base paths
    p_harm = "/spaces/ywolberg/probe-length-harmonised-12-suites"
    p_orig = "/spaces/ywolberg/qc-gated-cnv-combiner"

    def get_suite_dir(rel_path):
        p1 = os.path.join(p_harm, rel_path)
        if os.path.exists(p1): return p1
        return os.path.join(p_orig, rel_path)

    # Define all 21 suites
    suites_def = [
        # QC Gated (12 suites)
        ("A1_Control_Balanced_Truvari", "QC_CTRL", get_suite_dir("control/balanced_truvari"), True, False, "TRUVARI", "balanced"),
        ("A2_Control_Balanced_SURVIVOR", "QC_CTRL", get_suite_dir("control/balanced_survivor"), True, False, "SURVIVOR", "balanced"),
        ("A3_Control_MaxSens_Truvari", "QC_CTRL", get_suite_dir("control/max_sens_truvari"), True, False, "TRUVARI", "max_sensitivity"),
        ("A4_Control_MaxSens_SURVIVOR", "QC_CTRL", get_suite_dir("control/max_sens_survivor"), True, False, "SURVIVOR", "max_sensitivity"),
        ("A5_Control_HighPrec_Truvari", "QC_CTRL", get_suite_dir("control/high_prec_truvari"), True, False, "TRUVARI", "high_precision"),
        ("A6_Control_HighPrec_SURVIVOR", "QC_CTRL", get_suite_dir("control/high_prec_survivor"), True, False, "SURVIVOR", "high_precision"),
        ("B1_Mosdepth_Balanced_Truvari", "QC_MOS", get_suite_dir("mosdepth/balanced_truvari"), True, True, "TRUVARI", "balanced"),
        ("B2_Mosdepth_Balanced_SURVIVOR", "QC_MOS", get_suite_dir("mosdepth/balanced_survivor"), True, True, "SURVIVOR", "balanced"),
        ("B3_Mosdepth_MaxSens_Truvari", "QC_MOS", get_suite_dir("mosdepth/max_sens_truvari"), True, True, "TRUVARI", "max_sensitivity"),
        ("B4_Mosdepth_MaxSens_SURVIVOR", "QC_MOS", get_suite_dir("mosdepth/max_sens_survivor"), True, True, "SURVIVOR", "max_sensitivity"),
        ("B5_Mosdepth_HighPrec_Truvari", "QC_MOS", get_suite_dir("mosdepth/high_prec_truvari"), True, True, "TRUVARI", "high_precision"),
        ("B6_Mosdepth_HighPrec_SURVIVOR", "QC_MOS", get_suite_dir("mosdepth/high_prec_survivor"), True, True, "SURVIVOR", "high_precision"),

        # QC Disabled (9 suites)
        ("A1_NoQC_Control_Balanced_Truvari", "NOQC_CTRL", "/spaces/ywolberg/2-test-cnv-caller-combiner/control/balanced_truvari", False, False, "TRUVARI", "balanced"),
        ("A2_NoQC_Control_Balanced_SURVIVOR", "NOQC_CTRL", "/spaces/ywolberg/2-test-cnv-caller-combiner/control/balanced_survivor", False, False, "SURVIVOR", "balanced"),
        ("A3_NoQC_Control_MaxSens_Truvari", "NOQC_CTRL", "/spaces/ywolberg/2-test-cnv-caller-combiner/control/max_sens_truvari", False, False, "TRUVARI", "max_sensitivity"),
        ("A4_NoQC_Control_MaxSens_SURVIVOR", "NOQC_CTRL", "/spaces/ywolberg/2-test-cnv-caller-combiner/control/max_sens_survivor", False, False, "SURVIVOR", "max_sensitivity"),
        ("A5_NoQC_Control_HighPrec_Truvari", "NOQC_CTRL", "/spaces/ywolberg/2-test-cnv-caller-combiner/control/high_prec_truvari", False, False, "TRUVARI", "high_precision"),
        ("A6_NoQC_Control_HighPrec_SURVIVOR", "NOQC_CTRL", "/spaces/ywolberg/2-test-cnv-caller-combiner/control/high_prec_survivor", False, False, "SURVIVOR", "high_precision"),
        ("B1_NoQC_Mosdepth_Balanced_Truvari", "NOQC_MOS", "/spaces/ywolberg/2-test-cnv-caller-combiner/mosdepth/balanced_truvari", False, True, "TRUVARI", "balanced"),
        ("B2_NoQC_Mosdepth_Balanced_SURVIVOR", "NOQC_MOS", "/spaces/ywolberg/2-test-cnv-caller-combiner/mosdepth/balanced_survivor", False, True, "SURVIVOR", "balanced"),
        ("B3_NoQC_Mosdepth_MaxSens_Truvari", "NOQC_MOS", "/spaces/ywolberg/2-test-cnv-caller-combiner/mosdepth/max_sens_truvari", False, True, "TRUVARI", "max_sensitivity")
    ]

    all_metric_rows = []
    strata_list = ['small', 'mid', 'large', 'total']

    for sname, domain, sdir, is_qc, is_mos, merger, profile in suites_def:
        if not os.path.exists(sdir):
            print(f"Skipping missing suite directory: {sdir}")
            continue
        print(f"\nProcessing Suite: {sname}...")
        t_suite = time.time()
        
        lookup = mos_lookup if is_mos else ctrl_lookup
        total_p = n_mos if is_mos else n_ctrl
        truth_cache = truth_cache_mos if is_mos else truth_cache_ctrl
        c_cache = raw_cache[domain]
        
        # Determine cohort samples evaluated
        cohort_samples = sorted(list(set(truth_cache.keys()).intersection(
            set().union(*[set(c_cache[c].keys()) for c in callers])
        )))
        
        # 1. Evaluate all 63 Combinations
        # Precompute pair intersections for fast consensus
        pair_inter = {}
        for s in cohort_samples:
            pair_inter[s] = {'DEL': {}, 'DUP': {}}
            for t in ['DEL', 'DUP']:
                for sz in strata_list:
                    pair_inter[s][t][sz] = {}
                    for c1, c2 in itertools.combinations(callers, 2):
                        s1 = c_cache[c1].get(s, {}).get(t, {}).get(sz, set())
                        s2 = c_cache[c2].get(s, {}).get(t, {}).get(sz, set())
                        pair_inter[s][t][sz][(c1, c2)] = s1 & s2

        for combo in combos:
            combo_str = " + ".join([short_codes[c] for c in combo])
            combo_sz = len(combo)
            
            rules_to_run = ['Union (k>=1)']
            if combo_sz >= 2:
                rules_to_run.append('Consensus (k>=2)')
                if combo_sz > 2:
                    rules_to_run.append(f'Unanimous (k={combo_sz})')
            elif combo_sz == 1:
                rules_to_run = ['Single (k=1)']

            for rule in rules_to_run:
                for sz in strata_list:
                    tot_tp, tot_fp, tot_fn, tot_tn = 0, 0, 0, 0
                    for s in cohort_samples:
                        for t in ['DEL', 'DUP']:
                            # Rigorous truth-stratified recall and call-stratified precision:
                            # 1. t_p is truth probes in stratum sz (or total)
                            # 2. To prevent caller-side fragmentation or padding artifacts from
                            #    falsely dropping recall, sensitivity evaluates t_p against complete callset.
                            # 3. For precision of stratum sz, caller probes in sz are evaluated against complete truth.
                            t_p_stratum = truth_cache.get(s, {}).get(t, {}).get(sz, set())
                            t_p_total = truth_cache.get(s, {}).get(t, {}).get('total', set())
                            
                            if rule in ('Single (k=1)', 'Union (k>=1)'):
                                c_p_stratum = set().union(*[c_cache[c].get(s, {}).get(t, {}).get(sz, set()) for c in combo])
                                c_p_total = set().union(*[c_cache[c].get(s, {}).get(t, {}).get('total', set()) for c in combo])
                            elif rule == 'Consensus (k>=2)':
                                c_p_stratum = set().union(*[pair_inter[s][t][sz][p] for p in itertools.combinations(combo, 2)])
                                c_p_total = set().union(*[pair_inter[s][t]['total'][p] for p in itertools.combinations(combo, 2)])
                            elif rule.startswith('Unanimous'):
                                sets_sz = [c_cache[c].get(s, {}).get(t, {}).get(sz, set()) for c in combo]
                                c_p_stratum = set.intersection(*sets_sz) if sets_sz else set()
                                sets_tot = [c_cache[c].get(s, {}).get(t, {}).get('total', set()) for c in combo]
                                c_p_total = set.intersection(*sets_tot) if sets_tot else set()

                            if sz == 'total':
                                tp = len(t_p_total & c_p_total)
                                fp = len(c_p_total - t_p_total)
                                fn = len(t_p_total - c_p_total)
                                tn = total_p - (tp + fp + fn)
                            else:
                                # Recall evaluates coverage of stratum truth probes by caller
                                tp = len(t_p_stratum & c_p_total)
                                fn = len(t_p_stratum - c_p_total)
                                # Precision evaluates validity of caller calls in stratum sz against truth
                                fp = len(c_p_stratum - t_p_total)
                                tn = total_p - (tp + fp + fn)

                            tot_tp += tp
                            tot_fp += fp
                            tot_fn += fn
                            tot_tn += tn

                    m = compute_metrics_dict(tot_tp, tot_fp, tot_fn, tot_tn)
                    all_metric_rows.append({
                        'Suite': sname,
                        'QC_Gated': is_qc,
                        'Target_BED': 'Mosdepth Consensus' if is_mos else 'Sanger Control',
                        'Merger': merger,
                        'Filter_Profile': profile,
                        'Entry_Type': 'Combinatorial_Subset',
                        'Entity_Name': combo_str,
                        'Size': combo_sz,
                        'Rule': rule,
                        'Strata': sz,
                        'TP': tot_tp,
                        'FP': tot_fp,
                        'FN': tot_fn,
                        'TN': tot_tn,
                        'Recall': m['Recall'],
                        'Precision': m['Precision'],
                        'F2': m['F2'],
                        'MCC': m['MCC'],
                        'Specificity': m['Specificity'],
                        'FPR': m['FPR'],
                        'FNR': m['FNR']
                    })

        # 2. Evaluate Suite-Specific Pipeline Stages
        comp_dir = os.path.join(sdir, "evaluate-results", "comparative")
        stages = [
            ("Stage4_Intrasample_Merged", glob.glob(os.path.join(comp_dir, "4_merged_intrasample_*_performance.txt"))),
            ("Stage5_Breakpoint_Refined", glob.glob(os.path.join(comp_dir, "5_refined_intrasample_*_performance.txt"))),
            ("Stage6_Cohort_Merged", glob.glob(os.path.join(comp_dir, "6_cohort_merged_*_performance.txt"))),
            ("Stage7_CatBoost_Validated", glob.glob(os.path.join(comp_dir, "7_insilico_validated_*_performance.txt"))),
            ("Stage8_AF_Filtered", glob.glob(os.path.join(comp_dir, "8_af_filtered_*_performance.txt")))
        ]

        for stage_name, file_list in stages:
            if not file_list:
                continue
            perf_file = file_list[0]
            sec_dict = parse_perf_txt(perf_file)
            if not sec_dict:
                continue
            for sz in strata_list:
                m = sec_dict.get(sz, sec_dict.get('total', {}))
                tot_tp = int(m.get('TP', 0))
                tot_fp = int(m.get('FP', 0))
                tot_fn = int(m.get('FN', 0))
                tot_tn = int(m.get('TN', 0))
                rec = m.get('Sensitivity', 0.0)
                prec = m.get('Precision', 0.0)
                spec = m.get('Specificity', 1.0)
                fpr = m.get('FPR', m.get('False Positive Rate', 0.0))
                fnr = m.get('FNR', m.get('False Negative Rate', 1.0))
                f2 = m.get('F2', m.get('F_beta (beta=2)', 0.0))
                mcc = m.get('MCC', m.get('Matthews Correlation Coefficient', 0.0))
                all_metric_rows.append({
                    'Suite': sname,
                    'QC_Gated': is_qc,
                    'Target_BED': 'Mosdepth Consensus' if is_mos else 'Sanger Control',
                    'Merger': merger,
                    'Filter_Profile': profile,
                    'Entry_Type': 'Pipeline_Stage',
                    'Entity_Name': stage_name,
                    'Size': 6,
                    'Rule': 'Pipeline_Consensus',
                    'Strata': sz,
                    'TP': tot_tp,
                    'FP': tot_fp,
                    'FN': tot_fn,
                    'TN': tot_tn,
                    'Recall': rec,
                    'Precision': prec,
                    'F2': f2,
                    'MCC': mcc,
                    'Specificity': spec,
                    'FPR': fpr,
                    'FNR': fnr
                })
        print(f"Completed {sname} in {time.time()-t_suite:.2f}s")

    # Save to TSV
    df_all = pd.DataFrame(all_metric_rows)
    df_all.to_csv(out_tsv, sep='\t', index=False)
    print(f"\n==================================================================")
    print(f"DATABASE GENERATION COMPLETE! Total records: {len(df_all)}")
    print(f"Saved: {out_tsv}")
    print(f"Total engine execution time: {time.time()-start_total:.2f}s")
    print(f"==================================================================")

if __name__ == '__main__':
    main()
