#!/usr/bin/env python3

# =============================================================================
# Detailed documentation: evaluate_separated_helper.py
# Purpose: This pipeline helper script supports CNV calling and/or post-processing tasks in
#   this project, with parameters and I/O conventions aligned to repository workflows.
# Scope: General utility execution.
# Inputs: CLI arguments, repository config/params files, and sample-level CNV data.
# Outputs: Generated intermediate artifacts, final result files, and/or run metadata.
# Operational notes: Keep parameter names synchronized with related workflow/process
#   definitions and update this file alongside upstream interface changes.
# =============================================================================
"""Evaluate ACMG-stratified rare CNV CSVs against gold-standard truth BEDs across size strata."""

import argparse
import bisect
import math
import os
import sys
import logging
import pandas as pd

# Ensure sibling bin/ directory is on sys.path for shared IntervalIndex utilities
_BIN_DIR = os.path.dirname(os.path.abspath(__file__))
if _BIN_DIR not in sys.path:
    sys.path.insert(0, _BIN_DIR)
# Prefer the shared O(log N + k) IntervalIndex helper; fall back gracefully when run standalone.
try:
    from lib.interval_utils import IntervalIndex
except Exception:
    IntervalIndex = None

# Configure timestamped operational logging for Nextflow task stderr output.
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')


def norm_chrom(c):
    """Strip 'chr'/'CHR' prefixes so BED and CSV chromosome names align consistently."""
    # Remove UCSC prefixes so GRCh38 and bare Ensembl contigs compare identically.
    return str(c).strip().replace('chr', '').replace('CHR', '')


def norm_type(t):
    """Map caller or AnnotSV CNV type annotations to canonical DEL, DUP, or CNV labels."""
    # Recognise text aliases, numeric encodings, and copy-number labels for gains and losses.
    s = str(t).strip().upper()
    if 'DUP' in s or s in ('1', '1.0', '3', '4', 'GAIN', 'DUPLICATION'):
        return 'DUP'
    if 'DEL' in s or s in ('0', '0.0', 'LOSS', 'DELETION'):
        return 'DEL'
    return 'CNV'


def parse_args():
    """Parse CLI arguments for ACMG-stratified CSV evaluation against benchmark truth BEDs."""
    # Register callset CSV, sample map, truth BED, capture probes BED, cohort filter, and report output.
    parser = argparse.ArgumentParser(description="Evaluate CNV caller performance on AnnotSV ACMG score-separated CSVs.")
    parser.add_argument('--input-csv', required=True, help="Path to the score-separated CNVs CSV file.")
    parser.add_argument('--map-file', required=True, help="Path to the Sample ID .map file (sample ID map).")
    parser.add_argument('--truth-bed', required=True, help="Path to the truthset BED file.")
    parser.add_argument('--probes-bed', required=True, help="Path to the target probes BED file.")
    parser.add_argument('--workflow-type', required=True, help="Workflow type (e.g. Control or Mosdepth).")
    parser.add_argument('--cohort-samples', default=None, help="Optional file or comma-separated list restricting evaluation to active cohort samples (prevents inflating TN across out-of-cohort map entries).")
    parser.add_argument('--output', required=True, help="Path to write the performance report.")
    return parser.parse_args()


def load_cohort_samples(cohort_arg, id_map=None):
    """Load an optional active cohort sample universe from a file path or comma-separated string."""
    # Return None when no explicit cohort restriction was passed on the command line.
    if not cohort_arg:
        return None
    raw_ids = []
    # Support file manifests (TSV/CSV/whitespace with optional header) as well as inline lists
    if os.path.exists(cohort_arg) and os.path.isfile(cohort_arg):
        header_tokens = {'sample', 'sample_id', 'sampleid', 'id', 'bam', 'cram'}
        with open(cohort_arg, 'r', encoding='utf-8', errors='replace') as fh:
            for idx, line in enumerate(fh):
                s = line.strip()
                if not s or s.startswith('#'):
                    continue
                # Extract the first delimited token per row and skip recognised header labels.
                tok = s.split('\t')[0].strip() if '\t' in s else (s.split(',')[0].strip() if ',' in s else s.split()[0].strip())
                if idx == 0 and tok.lower() in header_tokens:
                    continue
                if tok:
                    raw_ids.append(tok)
    else:
        # Parse comma-separated inline sample IDs directly when cohort_arg is not a file path.
        raw_ids = [t.strip() for t in str(cohort_arg).split(',') if t.strip()]
    if not raw_ids:
        return None
    # Translate loaded sample IDs through id_map when supplied
    if id_map:
        return sorted({id_map.get(s, s) for s in raw_ids})
    return sorted(set(raw_ids))

def load_map_file(map_file):
    """Load sample ID mapping."""
    # Return an empty mapping cleanly if the map file path is absent or missing on disk.
    id_map = {}
    if not map_file or not os.path.exists(map_file):
        return id_map
    # Read two-column source -> canonical sample ID pairs
    with open(map_file, 'r', encoding='utf-8', errors='replace') as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 2:
                id_map[parts[0]] = parts[1]
    return id_map

def load_probes_bed(probes_file):
    """Load target probes BED file (CHR, START, STOP) with chr-prefix normalisation (AUD-035)."""
    # Extract first three BED columns, normalise chromosome names, and drop degenerate intervals
    df = pd.read_csv(probes_file, sep='\t', header=None, comment='#')
    df = df.iloc[:, [0, 1, 2]]
    df.columns = ['chr', 'start', 'end']
    df['start'] = df['start'].astype(int)
    df['end'] = df['end'].astype(int)
    df['chr'] = df['chr'].apply(norm_chrom)
    # Retain strictly positive-width target intervals and reset sequential probe indices.
    df = df[df['end'] > df['start']].reset_index(drop=True)
    return df

def build_probes_index(probes):
    """Build per-chromosome IntervalIndex for exact nested-interval overlap (AUD-082)."""
    by_chr = {}
    # Index each chromosome's target intervals once so per-sample queries stay fast
    for chrom, grp in probes.groupby('chr'):
        ivs = list(zip(grp['start'].tolist(), grp['end'].tolist()))
        pids = grp.index.tolist()
        # Construct an IntervalIndex when available, else store sorted parallel coordinate lists.
        if IntervalIndex is not None:
            by_chr[str(chrom)] = IntervalIndex(ivs, payloads=pids)
        else:
            sorted_p = grp.sort_values(['start', 'end'])
            by_chr[str(chrom)] = (
                sorted_p['start'].tolist(),
                sorted_p['end'].tolist(),
                sorted_p.index.tolist(),
            )
    return by_chr

def load_truth_bed(truth_file, id_map=None):
    """Load 5-column truth BED file (CHR, START, STOP, CNV_TYPE, SAMPLE_ID) with normalisation."""
    # Pad short BEDs defensively before selecting the canonical 5 truth columns
    df = pd.read_csv(truth_file, sep='\t', header=None, comment='#', keep_default_na=False)
    if df.shape[1] < 5:
        for col_idx in range(df.shape[1], 5):
            df[col_idx] = ""
    df = df.iloc[:, [0, 1, 2, 3, 4]]
    df.columns = ['chr', 'start', 'end', 'cnv_type', 'sample']
    # Coerce coordinates to integers and standardise chromosome, CNV type, and sample IDs
    df['start'] = pd.to_numeric(df['start'], errors='coerce')
    df['end'] = pd.to_numeric(df['end'], errors='coerce')
    df = df.dropna(subset=['start', 'end'])
    df['start'] = df['start'].astype(int)
    df['end'] = df['end'].astype(int)
    df['chr'] = df['chr'].apply(norm_chrom)
    df['cnv_type'] = df['cnv_type'].apply(norm_type)
    df['sample'] = df['sample'].astype(str).str.strip()
    # Apply optional sample ID translation and drop empty-sample or inverted intervals.
    if id_map:
        df['sample'] = df['sample'].apply(lambda s: id_map.get(s, s))
    df = df[(df['sample'] != "") & (df['end'] > df['start'])].reset_index(drop=True)
    return df

def find_overlapping_probe_indices(probes_index, cnvs):
    """Find exact indices of capture probes overlapping CNVs via IntervalIndex (AUD-082)."""
    # Return empty set cleanly when a sample or stratum carries zero CNVs.
    if cnvs is None or cnvs.empty:
        return set()
    overlapping_indices = set()
    # Query per-chromosome probe indices for every CNV span
    for chrom, grp in cnvs.groupby('chr'):
        entry = probes_index.get(str(chrom))
        if entry is None:
            continue
        # Use O(log N + k) IntervalIndex lookup when present, else sorted early-exit linear scan.
        if IntervalIndex is not None and isinstance(entry, IntervalIndex):
            for s, e in zip(grp['start'].tolist(), grp['end'].tolist()):
                overlapping_indices.update(entry.query_payloads(int(s), int(e)))
        else:
            p_starts, p_ends, p_indices = entry
            for s, e in zip(grp['start'].tolist(), grp['end'].tolist()):
                si, ei = int(s), int(e)
                for ps, pe, pid in zip(p_starts, p_ends, p_indices):
                    if ps >= ei:
                        break
                    if pe > si:
                        overlapping_indices.add(pid)
    return overlapping_indices

def compute_metrics(tp, fn, fp, tn, beta=2):
    """Compute sensitivity, precision, specificity, F_beta, MCC, FPR, and FNR strictly on decimal scale 0 to 1."""
    # Guard every ratio against zero denominators on sparse or empty ACMG tiers
    sensitivity = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    precision   = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    specificity = tn / (tn + fp) if (tn + fp) > 0 else 0.0
    fpr         = fp / (tn + fp) if (tn + fp) > 0 else 0.0
    fnr         = fn / (tp + fn) if (tp + fn) > 0 else 0.0

    # Recall-weighted F2 score and float-safe Matthews Correlation Coefficient
    f_beta_denom = (beta ** 2 * precision) + sensitivity
    f_beta = (1 + beta ** 2) * (precision * sensitivity) / f_beta_denom if f_beta_denom > 0 else 0.0

    # Evaluate MCC denominator in float64 to prevent 64-bit integer overflow on large cohorts.
    mcc_denom = math.sqrt(float(tp + fp) * float(tp + fn) * float(tn + fp) * float(tn + fn))
    mcc = ((tp * tn) - (fp * fn)) / mcc_denom if mcc_denom > 0 else 0.0

    return sensitivity, precision, specificity, f_beta, mcc, fpr, fnr

def filter_by_size(df, min_bp=0, max_bp=float('inf')):
    """Filter CNVs by genomic length in base pairs."""
    # Preserve empty DataFrames untouched and filter half-open [min_bp, max_bp) lengths otherwise.
    if df is None or df.empty:
        return df
    lens = df['end'] - df['start']
    return df[(lens >= min_bp) & (lens < max_bp)]

def evaluate_probes_for_cohort(
    probes,
    truth_stratum,
    callset_stratum,
    cohort_samples,
    truth_total=None,
    callset_total=None,
    probes_index=None,
):
    """
    Evaluate DEL/DUP polarity-concordant probe-level overlap across cohort_samples (2*N*P; AUD-035).
    Uses cross-stratum evaluation when truth_total/callset_total are supplied (eliminating
    size-bin boundary FP+FN artifacts).
    """
    # Build probe spatial index lazily and default total references to the stratum when omitted.
    if probes_index is None:
        probes_index = build_probes_index(probes)
    if truth_total is None:
        truth_total = truth_stratum
    if callset_total is None:
        callset_total = callset_stratum

    # Accumulate confusion counts across all (sample, DEL/DUP) pairs in the active cohort.
    n_probes = len(probes)
    sample_tp = 0
    sample_fn = 0
    sample_fp = 0
    sample_tn = 0

    def _grp(df):
        """Partition a CNV DataFrame into a {(sample, cnv_type): sub_df} lookup dictionary."""
        # Return empty lookup cleanly on zero-row DataFrames.
        if df is None or df.empty:
            return {}
        return {(s, ct): g for (s, ct), g in df.groupby(['sample', 'cnv_type'])}

    # Pre-group stratum and total DataFrames once to avoid repeated DataFrame filtering inside loops
    t_strat_map = _grp(truth_stratum)
    t_tot_map = _grp(truth_total)
    c_strat_map = _grp(callset_stratum)
    c_tot_map = _grp(callset_total)
    empty_df = pd.DataFrame(columns=['chr', 'start', 'end', 'cnv_type', 'sample'])

    # Accumulate DEL and DUP probe-level TP/FN/FP/TN counts across every cohort sample
    for sample_id in cohort_samples:
        for c_type in ('DEL', 'DUP'):
            t_strat_ov = find_overlapping_probe_indices(probes_index, t_strat_map.get((sample_id, c_type), empty_df))
            t_tot_ov = find_overlapping_probe_indices(probes_index, t_tot_map.get((sample_id, c_type), empty_df))
            c_strat_ov = find_overlapping_probe_indices(probes_index, c_strat_map.get((sample_id, c_type), empty_df))
            c_tot_ov = find_overlapping_probe_indices(probes_index, c_tot_map.get((sample_id, c_type), empty_df))

            # Cross-stratum intersection maintains strict probe conservation without bin-edge double penalties
            tp = len(t_strat_ov & c_tot_ov)
            fn = len(t_strat_ov - c_tot_ov)
            fp = len(c_strat_ov - t_tot_ov)
            tn = max(0, n_probes - (tp + fn + fp))

            sample_tp += tp
            sample_fn += fn
            sample_fp += fp
            sample_tn += tn

    # Derive final decimal-scale summary rates from the aggregated cohort contingency counts.
    sens, prec, spec, f2, mcc, fpr, fnr = compute_metrics(sample_tp, sample_fn, sample_fp, sample_tn, beta=2)
    return {
        'tp': sample_tp, 'fp': sample_fp, 'fn': sample_fn, 'tn': sample_tn,
        'sens': sens, 'prec': prec, 'spec': spec, 'f2': f2, 'mcc': mcc,
        'fpr': fpr, 'fnr': fnr
    }

def format_metric_section(name, m):
    """Format an evaluation metric block on a 0 to 1 scale."""
    # Emit a labelled text section compatible with downstream regex report parsers.
    lines = [
        f"[{name}]",
        f"  TP: {m['tp']}",
        f"  FP: {m['fp']}",
        f"  FN: {m['fn']}",
        f"  TN: {m['tn']}",
        f"  Sensitivity (Recall): {m['sens']:.4f}",
        f"  Precision (PPV): {m['prec']:.4f}",
        f"  Specificity: {m['spec']:.4f}",
        f"  False Positive Rate: {m['fpr']:.4f}",
        f"  False Negative Rate: {m['fnr']:.4f}",
        f"  F_beta (beta=2): {m['f2']:.4f}",
        f"  Matthews Corr Coeff: {m['mcc']:.4f}",
        ""
    ]
    return "\n".join(lines)

def main():
    """CLI entrypoint evaluating ACMG-stratified rare CNVs across total and size-binned probe metrics."""
    args = parse_args()

    # 1. Load Sample ID mapping and resolve active cohort sample universe (AUD-035, D4-02)
    id_map = load_map_file(args.map_file)
    explicit_cohort = load_cohort_samples(args.cohort_samples, id_map=id_map)
    cohort_samples = explicit_cohort if explicit_cohort else sorted(set(id_map.values()))

    # 2. Load truth BED and probes BED ALWAYS (so empty CSV reports true cohort FN & TN; AUD-035)
    truth_all = load_truth_bed(args.truth_bed, id_map=id_map)
    probes = load_probes_bed(args.probes_bed)
    probes_index = build_probes_index(probes)

    # 3. Load callset CNVs cleanly even when the ACMG tier CSV has zero variant rows
    try:
        callset_csv = pd.read_csv(args.input_csv, keep_default_na=False)
    except pd.errors.EmptyDataError:
        callset_csv = pd.DataFrame(columns=['CHROM', 'POS', 'END', 'SVTYPE', 'SAMPLE'])
    except Exception as e:
        logging.error(f"Failed to read input CSV: {e}")
        sys.exit(1)

    # Normalise callset sample IDs, 0-based BED start coordinates, and DEL/DUP labels
    if not callset_csv.empty and all(c in callset_csv.columns for c in ('CHROM', 'POS', 'END', 'SVTYPE', 'SAMPLE')):
        callset_csv['SAMPLE_clean'] = callset_csv['SAMPLE'].astype(str).str.strip().str.replace(
            r'\.(md|bam|sorted|normalised).*$', '', regex=True
        )
        # Preserve already-canonical sample IDs via id_map.get(s, s) instead of .map().dropna() (AUD-035)
        callset_csv['sample'] = callset_csv['SAMPLE_clean'].apply(lambda s: id_map.get(s, s))
        if not cohort_samples:
            cohort_samples = sorted(set(truth_all['sample'].unique()) | set(callset_csv['sample'].unique()))
        callset_mapped = callset_csv[callset_csv['sample'].isin(cohort_samples)].copy() if cohort_samples else callset_csv.copy()

        # Rename canonical callset columns and coerce genomic bounds cleanly to integers.
        callset_cnvs = callset_mapped[['CHROM', 'POS', 'END', 'SVTYPE', 'sample']].rename(
            columns={'CHROM': 'chr', 'POS': 'start', 'END': 'end', 'SVTYPE': 'cnv_type'}
        )
        callset_cnvs['start'] = pd.to_numeric(callset_cnvs['start'], errors='coerce')
        callset_cnvs['end'] = pd.to_numeric(callset_cnvs['end'], errors='coerce')
        callset_cnvs = callset_cnvs.dropna(subset=['start', 'end']).copy()
        # Convert 1-based VCF POS to 0-based half-open BED start (AUD-035)
        callset_cnvs['start'] = callset_cnvs['start'].astype(int).apply(lambda p: max(0, p - 1))
        callset_cnvs['end'] = callset_cnvs['end'].astype(int)
        callset_cnvs['chr'] = callset_cnvs['chr'].apply(norm_chrom)
        callset_cnvs['cnv_type'] = callset_cnvs['cnv_type'].apply(norm_type)
        callset_cnvs['sample'] = callset_cnvs['sample'].astype(str).str.strip()
        # Keep only positive-width DEL and DUP calls for polarity-concordant probe evaluation.
        callset_cnvs = callset_cnvs[(callset_cnvs['end'] > callset_cnvs['start']) & (callset_cnvs['cnv_type'].isin(['DEL', 'DUP']))].reset_index(drop=True)
    else:
        # Handle empty ACMG-tier CSVs while retaining full truth-cohort denominators.
        if not cohort_samples:
            cohort_samples = sorted(set(truth_all['sample'].unique()))
        callset_cnvs = pd.DataFrame(columns=['chr', 'start', 'end', 'cnv_type', 'sample'])

    # Restrict truthset records to the resolved active cohort sample universe
    truth_cnvs = truth_all[truth_all['sample'].isin(cohort_samples)].copy() if cohort_samples else truth_all.copy()

    # 4. Evaluate polarity-concordant cross-stratum probe metrics across all 4 size groups (AUD-035)
    res_tot = evaluate_probes_for_cohort(
        probes, truth_cnvs, callset_cnvs, cohort_samples,
        truth_total=truth_cnvs, callset_total=callset_cnvs, probes_index=probes_index,
    )

    # Small (<10 kb), Mid-size (10-100 kb), and Large (>=100 kb) strata
    truth_small = filter_by_size(truth_cnvs, 0, 10000)
    call_small  = filter_by_size(callset_cnvs, 0, 10000)
    res_s = evaluate_probes_for_cohort(
        probes, truth_small, call_small, cohort_samples,
        truth_total=truth_cnvs, callset_total=callset_cnvs, probes_index=probes_index,
    )

    # Mid-size (10-100 kb) stratum evaluated against full-callset/full-truth cross-stratum context.
    truth_mid = filter_by_size(truth_cnvs, 10000, 100000)
    call_mid  = filter_by_size(callset_cnvs, 10000, 100000)
    res_m = evaluate_probes_for_cohort(
        probes, truth_mid, call_mid, cohort_samples,
        truth_total=truth_cnvs, callset_total=callset_cnvs, probes_index=probes_index,
    )

    # Large (>=100 kb) stratum evaluated against full-callset/full-truth cross-stratum context.
    truth_large = filter_by_size(truth_cnvs, 100000, float('inf'))
    call_large  = filter_by_size(callset_cnvs, 100000, float('inf'))
    res_l = evaluate_probes_for_cohort(
        probes, truth_large, call_large, cohort_samples,
        truth_total=truth_cnvs, callset_total=callset_cnvs, probes_index=probes_index,
    )

    # 5. Write standard performance report on decimal scale 0 to 1 matching evaluate_caller_performance.py
    with open(args.output, 'w') as fh:
        # Emit header provenance block documenting source files, cohort size, and call counts.
        fh.write("========================================================================\n")
        fh.write(f" CNV Caller Performance Evaluation Report - {args.workflow_type}\n")
        fh.write("========================================================================\n")
        fh.write(f"Source Callset CSV  : {args.input_csv}\n")
        fh.write(f"Truthset BED File   : {args.truth_bed}\n")
        fh.write(f"Probes Target BED   : {args.probes_bed}\n")
        fh.write(f"Sample Map File     : {args.map_file}\n")
        fh.write(f"Cohort Size         : {len(cohort_samples)} Samples (mapped successfully)\n")
        fh.write(f"Called Rare CNVs    : {len(callset_cnvs)} (inside this class)\n")
        fh.write(f"Truth set rare CNVs : {len(truth_cnvs)} (within cohort)\n")
        fh.write("------------------------------------------------------------------------\n\n")

        # Emit top-level overall confusion matrix and headline discrimination rates.
        fh.write("Confusion Matrix:\n")
        fh.write(f"  TP: {res_tot['tp']}\n")
        fh.write(f"  FP: {res_tot['fp']}\n")
        fh.write(f"  FN: {res_tot['fn']}\n")
        fh.write(f"  TN: {res_tot['tn']}\n")
        fh.write(f"Sensitivity: {res_tot['sens']:.4f}\n")
        fh.write(f"Precision: {res_tot['prec']:.4f}\n")
        fh.write(f"Specificity: {res_tot['spec']:.4f}\n")
        fh.write(f"False Positive Rate: {res_tot['fpr']:.4f}\n")
        fh.write(f"False Negative Rate: {res_tot['fnr']:.4f}\n")
        fh.write(f"F_beta (beta=2): {res_tot['f2']:.4f}\n")
        fh.write(f"Matthews Correlation Coefficient: {res_tot['mcc']:.4f}\n")
        fh.write(f"True Negatives: {res_tot['tn']}\n\n")

        # Emit per-stratum metric blocks covering Total, Small, Mid-size, and Large CNVs.
        fh.write("# ===================================================================\n")
        fh.write("# SIZE STRATIFICATION BREAKDOWN ACROSS 4 GROUPS (SCALE 0 TO 1)\n")
        fh.write("# ===================================================================\n\n")
        fh.write(format_metric_section("TOTAL_CNVS", res_tot))
        fh.write(format_metric_section("SMALL_CNVS", res_s))
        fh.write(format_metric_section("MID_SIZE_CNVS", res_m))
        fh.write(format_metric_section("LARGE_CNVS", res_l))
        fh.write("========================================================================\n")

    logging.info(f"Successfully wrote performance report to {args.output}")

if __name__ == '__main__':
    main()
