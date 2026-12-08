#!/usr/bin/env python3
import os
import re
import sys
import glob
import gzip
import itertools
import argparse
import pandas as pd
from pathlib import Path
from bisect import bisect_left

_REPO_BIN = str(Path(__file__).resolve().parents[2] / "bin")
if _REPO_BIN not in sys.path:
    sys.path.insert(0, _REPO_BIN)
try:
    from lib.interval_utils import IntervalIndex
except Exception:
    IntervalIndex = None


def norm_chrom(c):
    s = str(c).strip()
    if s.lower().startswith("chr"):
        s = s[3:]
    return s


def norm_svtype(t):
    s = str(t or "").strip().upper().replace("<", "").replace(">", "")
    if "DEL" in s or s in ("LOSS", "0", "0.0", "DELETION"):
        return "DEL"
    if "DUP" in s or s in ("GAIN", "1", "1.0", "DUPLICATION"):
        return "DUP"
    return None


def load_bed_file(bed_file):
    return pd.read_csv(bed_file, sep='\t', header=None, comment='#',
                       names=['chr', 'start', 'end'],
                       usecols=[0, 1, 2])


def load_truth_bed(truth_file):
    # truth bed columns: chr, start, end, cnv_type, sample
    return pd.read_csv(truth_file, sep='\t', header=None, comment='#',
                       names=['chr', 'start', 'end', 'cnv_type', 'sample'],
                       usecols=[0, 1, 2, 3, 4])


def build_probe_index(probes_df):
    """Build exact half-open interval index per chromosome (no arbitrary 50 kb cutoff)."""
    probes_df = probes_df.copy()
    probes_df['chr_str'] = probes_df['chr'].apply(norm_chrom)
    probes_by_chrom = {}
    for chrom, group in probes_df.groupby('chr_str'):
        sorted_probes = sorted(
            [(int(row.Index), int(row.start), int(row.end)) for row in group.itertuples() if int(row.end) > int(row.start)],
            key=lambda x: (x[1], x[2]),
        )
        if not sorted_probes:
            continue
        if IntervalIndex is not None:
            probes_by_chrom[chrom] = IntervalIndex(
                [(p[1], p[2]) for p in sorted_probes],
                payloads=[p[0] for p in sorted_probes],
            )
        else:
            max_ends = []
            cur_max = -1
            for _, _, pe in sorted_probes:
                if pe > cur_max:
                    cur_max = pe
                max_ends.append(cur_max)
            probes_by_chrom[chrom] = (sorted_probes, [p[1] for p in sorted_probes], max_ends)
    return probes_by_chrom


def parse_vcf_to_intervals(vcf_path):
    """
    Parses a single VCF/VCF.gz file into polarity-separated (chr, start0, end, svtype)
    intervals, strictly skipping uncalled/reference GT (0/0, 0|0, 0, ./., .) and
    non-DEL/DUP records.
    """
    open_func = gzip.open if vcf_path.endswith('.gz') else open
    intervals = []
    sample_id = None
    try:
        with open_func(vcf_path, 'rt', encoding='utf-8', errors='replace') as fh:
            for line in fh:
                if line.startswith('##'):
                    continue
                if line.startswith('#CHROM'):
                    cols = line.strip().split('\t')
                    if len(cols) > 9:
                        sample_id = cols[9]
                    continue
                cols = line.strip().split('\t')
                if len(cols) < 8:
                    continue
                alt = cols[4]
                if not alt or alt == '.':
                    continue

                # Enforce GT filtering when sample genotypes are present
                called_allele_idx = None
                if len(cols) >= 10:
                    fmt_keys = cols[8].split(':')
                    gt_idx = fmt_keys.index('GT') if 'GT' in fmt_keys else 0
                    s_vals = cols[9].split(':')
                    gt = s_vals[gt_idx].strip() if gt_idx < len(s_vals) else '.'
                    if not gt or gt in ('.', './.', '.|.', '0', '0/0', '0|0'):
                        continue
                    called_alleles = [int(a) for a in re.split(r'[/|]', gt) if a.isdigit() and int(a) > 0]
                    if not called_alleles:
                        continue
                    called_allele_idx = called_alleles[0]

                chrom = norm_chrom(cols[0])
                try:
                    pos = int(cols[1])
                except ValueError:
                    continue
                start = max(0, pos - 1)
                info = cols[7]

                end = start + 1
                info_svtype = None
                svlen_val = None
                for item in info.split(';'):
                    if item.startswith('END='):
                        try:
                            end = int(item.split('=', 1)[1].split(',')[0])
                        except ValueError:
                            pass
                    elif item.startswith('SVTYPE='):
                        info_svtype = item.split('=', 1)[1].split(',')[0]
                    elif item.startswith('SVLEN='):
                        try:
                            svlen_val = abs(int(float(item.split('=', 1)[1].split(',')[0])))
                        except ValueError:
                            pass
                if end <= start and svlen_val:
                    end = start + svlen_val
                if end <= start:
                    continue

                svtype = norm_svtype(info_svtype)
                if svtype is None:
                    alt_parts = alt.split(',')
                    if called_allele_idx is not None and 1 <= called_allele_idx <= len(alt_parts):
                        svtype = norm_svtype(alt_parts[called_allele_idx - 1])
                    elif len(alt_parts) == 1:
                        svtype = norm_svtype(alt_parts[0])
                if svtype not in ('DEL', 'DUP'):
                    continue

                intervals.append((chrom, start, end, svtype))
    except Exception as e:
        print(f"Warning: Failed to parse VCF {vcf_path}: {e}")

    if sample_id is None:
        sample_id = os.path.basename(vcf_path).split('.')[0]
    return sample_id, intervals


def find_overlapped_probe_indices_by_type(probes_by_chrom, intervals):
    """
    Finds overlapping target probe indices separated strictly by polarity ('DEL' vs 'DUP')
    with exact half-open interval search (zero hardcoded distance cutoff).
    """
    overlapped = {'DEL': set(), 'DUP': set()}
    for chrom_raw, c_start, c_end, svtype in intervals:
        if svtype not in overlapped or c_end <= c_start:
            continue
        chrom = norm_chrom(chrom_raw)
        if chrom not in probes_by_chrom:
            continue
        idx_obj = probes_by_chrom[chrom]
        if IntervalIndex is not None and isinstance(idx_obj, IntervalIndex):
            overlapped[svtype].update(idx_obj.query_payloads(c_start, c_end))
        else:
            p_list, p_starts, max_ends = idx_obj
            n_probes = len(p_list)
            pos = bisect_left(p_starts, c_start)
            # Exact prefix-max backward scan (never stops early on >50 kb intervals)
            for i in range(pos - 1, -1, -1):
                if max_ends[i] <= c_start:
                    break
                p_idx, p_start, p_end = p_list[i]
                if p_start < c_end and p_end > c_start:
                    overlapped[svtype].add(p_idx)
            for i in range(pos, n_probes):
                p_idx, p_start, p_end = p_list[i]
                if p_start >= c_end:
                    break
                if p_end > c_start:
                    overlapped[svtype].add(p_idx)
    return overlapped


def main():
    parser = argparse.ArgumentParser(description="Evaluate all sub-combinations of CNV callers at probe level (polarity-aware).")
    parser.add_argument("--probes_bed", required=True, help="Target probes BED file")
    parser.add_argument("--truth_bed", required=True, help="Truth set BED file")
    parser.add_argument("--sample_map", help="Sample mapping file")
    parser.add_argument("--results_dir", default="results", help="Nextflow results output directory")
    parser.add_argument("--output_report", default="results/comparative_combinations_report.md", help="Output markdown file path")
    parser.add_argument("--all-called-samples", action="store_true", default=False,
                        help="Include samples absent from truth_bed (default: restrict strictly to truth-annotated samples)")
    args = parser.parse_args()

    # Load sample map if provided
    sample_map = {}
    if args.sample_map and os.path.exists(args.sample_map):
        print(f"Loading sample map from {args.sample_map}...")
        with open(args.sample_map, 'r') as fh:
            for line in fh:
                parts = line.strip().split()
                if len(parts) >= 2:
                    sample_map[parts[0]] = parts[1]

    print("Loading probes and truth sets...")
    probes_df = load_bed_file(args.probes_bed)
    probes_by_chrom = build_probe_index(probes_df)
    truth_df = load_truth_bed(args.truth_bed)
    truth_df['sample_norm'] = truth_df['sample'].astype(str).str.strip().map(lambda s: sample_map.get(s, s))

    callers = {
        'CANOES': f"{args.results_dir}/out_CANOES/vcfs/*.vcf*",
        'CLAMMS': f"{args.results_dir}/out_CLAMMS/vcfs/*.vcf*",
        'XHMM': f"{args.results_dir}/out_XHMM/vcfs/*.vcf*",
        'CNVKIT': f"{args.results_dir}/out_CNVKIT/vcfs/*.vcf*",
        'GCNV': f"{args.results_dir}/out_GCNV/vcfs/*.vcf*",
        'EXOMEDEPTH': f"{args.results_dir}/out_EXOMEDEPTH/vcfs/*.vcf*",
        'DRAGEN': f"{args.results_dir}/out_DRAGEN/vcfs/*.vcf*",
    }

    # sample -> caller -> {'DEL': set, 'DUP': set}
    sample_caller_probes = {}
    print("Parsing VCFs for each caller...")
    all_called_samples = set()
    for caller_name, pattern in callers.items():
        vcf_files = glob.glob(pattern)
        if not vcf_files:
            alt_pattern = pattern.replace('vcfs/*.vcf*', '*.vcf*')
            vcf_files = glob.glob(alt_pattern)

        print(f"  {caller_name}: found {len(vcf_files)} files")
        for vcf_path in vcf_files:
            if vcf_path.endswith(('.tbi', '.csi')):
                continue
            sample_id, intervals = parse_vcf_to_intervals(vcf_path)
            sample_id = sample_id.split('_')[0].split('.')[0]
            mapped_sample_id = sample_map.get(sample_id, sample_id)
            all_called_samples.add(mapped_sample_id)

            overlapped_by_type = find_overlapped_probe_indices_by_type(probes_by_chrom, intervals)
            sample_caller_probes.setdefault(mapped_sample_id, {})[caller_name] = overlapped_by_type

    # Map truth CNVs to target probes per sample & polarity
    print("Mapping truth set to target probes...")
    sample_truth_probes = {}
    for sample_id, group in truth_df.groupby('sample_norm'):
        intervals = []
        for row in group.itertuples():
            svt = norm_svtype(row.cnv_type)
            if svt in ('DEL', 'DUP'):
                intervals.append((row.chr, int(row.start), int(row.end), svt))
        sample_truth_probes[sample_id] = find_overlapped_probe_indices_by_type(probes_by_chrom, intervals)

    if args.all_called_samples:
        eval_samples = sorted(all_called_samples)
    else:
        eval_samples = sorted(all_called_samples & set(sample_truth_probes.keys()))
    print(f"Total called samples: {len(all_called_samples)} | Evaluated truth-matched samples: {len(eval_samples)}")

    active_callers = sorted(set(c for s in eval_samples for c in sample_caller_probes.get(s, {}).keys()))
    print(f"Active callers: {active_callers}")

    results = []
    for r in range(1, len(active_callers) + 1):
        for combo in itertools.combinations(active_callers, r):
            combo_name = "+".join(combo)
            tp_union = fp_union = fn_union = 0
            tp_cons = fp_cons = fn_cons = 0

            for sample_id in eval_samples:
                t_map = sample_truth_probes.get(sample_id, {'DEL': set(), 'DUP': set()})
                s_callers = sample_caller_probes.get(sample_id, {})

                # Strict polarity-separated evaluation (DEL and DUP evaluated independently, then summed)
                for svt in ('DEL', 'DUP'):
                    truth_set = t_map.get(svt, set())
                    caller_sets = [s_callers.get(c, {}).get(svt, set()) for c in combo]
                    union_set = set().union(*caller_sets) if caller_sets else set()

                    tp_union += len(union_set & truth_set)
                    fp_union += len(union_set - truth_set)
                    fn_union += len(truth_set - union_set)

                    if len(combo) >= 2:
                        counts = {}
                        for cs in caller_sets:
                            for idx in cs:
                                counts[idx] = counts.get(idx, 0) + 1
                        consensus_set = {idx for idx, count in counts.items() if count >= 2}
                        tp_cons += len(consensus_set & truth_set)
                        fp_cons += len(consensus_set - truth_set)
                        fn_cons += len(truth_set - consensus_set)

            def calc_metrics(tp, fp, fn):
                prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
                sens = tp / (tp + fn) if (tp + fn) > 0 else 0.0
                f1 = 2 * prec * sens / (prec + sens) if (prec + sens) > 0 else 0.0
                f2 = 5 * prec * sens / (4 * prec + sens) if (4 * prec + sens) > 0 else 0.0
                return prec, sens, f1, f2

            p_u, s_u, f1_u, f2_u = calc_metrics(tp_union, fp_union, fn_union)
            results.append({
                'Combination': combo_name,
                'Mode': 'Union (>=1)',
                'Size': len(combo),
                'TP': tp_union,
                'FP': fp_union,
                'FN': fn_union,
                'Precision': p_u,
                'Sensitivity': s_u,
                'F1-Score': f1_u,
                'F2-Score': f2_u,
            })

            if len(combo) >= 2:
                p_c, s_c, f1_c, f2_c = calc_metrics(tp_cons, fp_cons, fn_cons)
                results.append({
                    'Combination': combo_name,
                    'Mode': 'Consensus (>=2)',
                    'Size': len(combo),
                    'TP': tp_cons,
                    'FP': fp_cons,
                    'FN': fn_cons,
                    'Precision': p_c,
                    'Sensitivity': s_c,
                    'F1-Score': f1_c,
                    'F2-Score': f2_c,
                })

    df_res = pd.DataFrame(results)
    if not df_res.empty:
        df_res = df_res.sort_values(by='F2-Score', ascending=False)
        for col in ('Precision', 'Sensitivity', 'F1-Score', 'F2-Score'):
            df_res[col] = (df_res[col] * 100).round(2).astype(str) + '%'

    out_dir = os.path.dirname(os.path.abspath(args.output_report))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(args.output_report, 'w') as f:
        f.write("# Comprehensive Caller Combinations Performance Report (Polarity-Separated)\n\n")
        f.write("Evaluates all caller combinations (union and consensus >=2) strictly separated by CNV polarity (DEL vs DUP) across truth-annotated samples.\n\n")
        f.write("## Performance Summary Table\n\n")
        headers = list(df_res.columns)
        f.write("| " + " | ".join(map(str, headers)) + " |\n")
        f.write("| " + " | ".join(["---"] * len(headers)) + " |\n")
        for row in df_res.itertuples(index=False):
            f.write("| " + " | ".join(map(str, row)) + " |\n")
        f.write("\n")

    print(f"Report written to {args.output_report}")


if __name__ == '__main__':
    main()
