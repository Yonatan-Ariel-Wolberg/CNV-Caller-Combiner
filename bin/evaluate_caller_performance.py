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
#   1. Sample ID Matching (exact sample identity; supports sample ID translation mapping).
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
"""Dual-track exome CNV caller and ensemble performance evaluation engine.

Computes both Track 1 (probe-level baited overlap across all evaluated samples and
DEL/DUP copy-states, preserving exact 2*N*P confusion-matrix conservation) and
Track 2 (discrete call-level variant-centric reciprocal-overlap matching), stratified
across four genomic size regimes (<10 kb, 10-100 kb, >=100 kb, and Total).
"""

import argparse
import bisect
import math
import os
import sys
import pandas as pd
import numpy as np

# Add sibling bin/ directory to sys.path so shared IntervalIndex utilities load cleanly
_BIN_DIR = os.path.dirname(os.path.abspath(__file__))
if _BIN_DIR not in sys.path:
    sys.path.insert(0, _BIN_DIR)
try:
    from lib.interval_utils import IntervalIndex
except Exception:
    IntervalIndex = None


def parse_args():
    """Parse CLI arguments specifying truth/callset/probe BEDs, sample universe, and overlap thresholds."""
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
                        help='Optional Sample ID mapping file')
    parser.add_argument('--cohort_samples', '--cohort-samples', default=None,
                        help='Optional file (1 sample ID per line, TSV/CSV first column, or samplesheet) or comma-separated list defining the evaluated cohort sample universe')
    parser.add_argument('--restrict_to_truth_samples', '--restrict-to-truth-samples', action='store_true', default=False,
                        help='Restrict evaluated sample universe strictly to samples present in truth_bed (or cohort_samples & truth_bed when both provided)')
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
    # Return empty map gracefully when no mapping file is configured or file is empty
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
    """Normalize CNV copy-state to DEL, DUP, or CNV (0=DEL, 1=DUP)."""
    s = str(t).strip().upper()
    # Map both numeric encodings (0/1 or diploid CN 3/4) and text synonyms to canonical DEL/DUP
    if 'DUP' in s or s in ('1', '1.0', '3', '4', 'GAIN', 'DUPLICATION'):
        return 'DUP'
    if 'DEL' in s or s in ('0', '0.0', 'LOSS', 'DELETION'):
        return 'DEL'
    return 'CNV'


def load_cohort_samples(cohort_arg, id_map=None):
    """Load an explicit evaluated cohort sample universe from a file or comma-separated list."""
    if not cohort_arg:
        return None
    raw_ids = []
    # Accept either a samplesheet/manifest file on disk or an inline comma-separated sample list
    if os.path.exists(cohort_arg) and os.path.isfile(cohort_arg):
        header_tokens = {'sample', 'sample_id', 'sampleid', 'id', 'bam', 'cram'}
        with open(cohort_arg, 'r', encoding='utf-8', errors='replace') as fh:
            for line_idx, line in enumerate(fh):
                s = line.strip()
                if not s or s.startswith('#'):
                    continue
                if '\t' in s:
                    tok = s.split('\t')[0].strip()
                elif ',' in s:
                    tok = s.split(',')[0].strip()
                else:
                    tok = s.split()[0].strip()
                # Skip column header rows on line 0
                if line_idx == 0 and tok.lower() in header_tokens:
                    continue
                if tok:
                    raw_ids.append(tok)
    else:
        for tok in str(cohort_arg).split(','):
            t = tok.strip()
            if t:
                raw_ids.append(t)
    if not raw_ids:
        return None
    # Translate loaded sample IDs through id_map when a crosswalk file was provided
    if id_map:
        return sorted({id_map.get(s, s) for s in raw_ids})
    return sorted(set(raw_ids))


def _is_ucsc_meta_line(stripped_line):
    """Return True for comments, blank lines, and UCSC BED browser/track directives."""
    if not stripped_line or stripped_line.startswith('#'):
        return True
    first_tok = stripped_line.split(None, 1)[0].lower()
    return first_tok in ('browser', 'track')


def load_bed_file(bed_file):
    """Load target capture probes BED file, skipping UTF-8 BOM, UCSC track/browser headers,
    and rows with negative, non-integer, or inverted coordinates."""
    if not bed_file or not os.path.exists(bed_file) or os.path.getsize(bed_file) == 0:
        return pd.DataFrame(columns=['chr', 'start', 'end'])
    rows = []
    # Stream line-by-line with utf-8-sig to tolerate Excel BOMs and malformed BED lines cleanly
    try:
        with open(bed_file, 'r', encoding='utf-8-sig', errors='replace') as fh:
            for raw_line in fh:
                line = raw_line.rstrip('\r\n').lstrip('\ufeff')
                if _is_ucsc_meta_line(line.strip()):
                    continue
                parts = line.split('\t')
                if len(parts) < 3:
                    continue
                chrom = norm_chrom(parts[0])
                if not chrom:
                    continue
                try:
                    start = int(parts[1].strip())
                    end = int(parts[2].strip())
                except ValueError:
                    continue
                # Reject negative or zero/negative-width intervals
                if start < 0 or end <= start:
                    continue
                rows.append((chrom, start, end))
        if not rows:
            return pd.DataFrame(columns=['chr', 'start', 'end'])
        return pd.DataFrame(rows, columns=['chr', 'start', 'end'])
    except Exception:
        return pd.DataFrame(columns=['chr', 'start', 'end'])


def load_cnv_file(cnv_file, id_map=None):
    """Load 5-column CNV BED file (CHR, START, STOP, CNV_TYPE, SAMPLE_ID)."""
    empty_cols = ['chr', 'start', 'end', 'cnv_type', 'sample', 'sample_norm']
    if not cnv_file or not os.path.exists(cnv_file) or os.path.getsize(cnv_file) == 0:
        return pd.DataFrame(columns=empty_cols)
    rows = []
    # Parse 5-column BED entries, normalising chromosome names, CNV types, and sample IDs
    try:
        with open(cnv_file, 'r', encoding='utf-8-sig', errors='replace') as fh:
            for raw_line in fh:
                line = raw_line.rstrip('\r\n').lstrip('\ufeff')
                if _is_ucsc_meta_line(line.strip()):
                    continue
                parts = line.split('\t')
                if len(parts) < 3:
                    continue
                chrom = norm_chrom(parts[0])
                if not chrom:
                    continue
                try:
                    start = int(parts[1].strip())
                    end = int(parts[2].strip())
                except ValueError:
                    continue
                if start < 0 or end <= start:
                    continue
                raw_type = parts[3] if len(parts) > 3 else ""
                sample = parts[4].strip() if len(parts) > 4 else ""
                sample_norm = id_map.get(sample, sample) if id_map else sample
                rows.append((chrom, start, end, norm_type(raw_type), sample, sample_norm))
        if not rows:
            return pd.DataFrame(columns=empty_cols)
        return pd.DataFrame(rows, columns=empty_cols)
    except Exception:
        return pd.DataFrame(columns=empty_cols)


def build_probes_lookup(probes_df):
    """Build exact per-chromosome IntervalIndex for capture probes (AUD-082)."""
    probes_by_chr = {}
    # Sort probes per chromosome and index them via IntervalIndex (or sorted lists fallback)
    for chrom, grp in probes_df.groupby('chr'):
        sorted_p = grp.sort_values(['start', 'end'])
        starts = sorted_p['start'].tolist()
        ends = sorted_p['end'].tolist()
        indices = sorted_p.index.tolist()
        if IntervalIndex is not None:
            probes_by_chr[str(chrom)] = IntervalIndex(list(zip(starts, ends)), payloads=indices)
        else:
            probes_by_chr[str(chrom)] = {'starts': starts, 'ends': ends, 'indices': indices}
    return probes_by_chr


def _query_probe_indices(chrom, start, end, probes_lookup):
    """Return exact set of probe indices strictly overlapping half-open [start, end) (AUD-082)."""
    c_str = str(chrom)
    if c_str not in probes_lookup or end <= start:
        return set()
    entry = probes_lookup[c_str]
    # Prefer O(log N + k) IntervalIndex payload queries when available
    if IntervalIndex is not None and isinstance(entry, IntervalIndex):
        return set(entry.query_payloads(start, end))
    matched = set()
    for s, e, pid in zip(entry['starts'], entry['ends'], entry['indices']):
        if s >= end:
            break
        if e > start:
            matched.add(pid)
    return matched


def count_overlapping_probes(chrom, start, end, probes_lookup):
    """Count number of capture probes strictly overlapping half-open [start, end) (AUD-082)."""
    c_str = str(chrom)
    if c_str not in probes_lookup or end <= start:
        return 0
    entry = probes_lookup[c_str]
    if IntervalIndex is not None and isinstance(entry, IntervalIndex):
        return entry.count_overlaps(start, end)
    return len(_query_probe_indices(chrom, start, end, probes_lookup))


# =============================================================================
# EVALUATED SAMPLE-UNIVERSE RESOLUTION (UNBIASED RECALL & SPECIFICITY GUARD)
# =============================================================================
# A classic hidden trap in multi-sample CNV benchmarking is taking the set
# intersection (truth_samples & callset_samples). Whenever a conservative caller
# or strict quality filter emits zero calls for a sample carrying a real truth
# CNV, intersecting the two sets silently drops that patient from the evaluation
# — erasing their false negatives and artificially inflating reported Sensitivity!
#
# Similarly, dropping non-carrier cohort samples that carry false-positive calls
# artificially inflates Precision. The 3-tier precedence below guarantees that
# every evaluated patient (including 0-call truth carriers and FP-only controls)
# stays in the denominator with zero silent attrition.
# =============================================================================
def resolve_evaluated_samples(truth_df, callset_df, cohort_samples=None, restrict_to_truth_samples=False):
    """
    Resolve the evaluated sample universe without silently dropping zero-call truth-carrier
    samples (which previously biased sensitivity upward via `t_samps & c_samps`, D4-01).

    Precedence:
      1. If `cohort_samples` is explicitly provided:
           - restrict_to_truth_samples=True & truth non-empty -> cohort_samples & truth_samples
           - otherwise -> exact `cohort_samples`
      2. Else if `restrict_to_truth_samples=True` & truth non-empty:
           - exact `truth_samples` (preserving every truth carrier even with 0 calls)
      3. Default (no explicit cohort manifest):
           - `truth_samples | callset_samples` (never drops 0-call truth carriers or
             false-positive-only non-carrier cohort samples)
    """
    t_samps = set(truth_df['sample_norm'].unique()) if (truth_df is not None and not truth_df.empty) else set()
    c_samps = set(callset_df['sample_norm'].unique()) if (callset_df is not None and not callset_df.empty) else set()

    # Precedence 1: Explicit cohort manifest (optionally intersected with truth carriers)
    if cohort_samples:
        cohort_set = set(cohort_samples)
        if restrict_to_truth_samples and t_samps:
            inter = cohort_set & t_samps
            return sorted(inter) if inter else sorted(cohort_set)
        return sorted(cohort_set)

    # Precedence 2: Restrict strictly to truth-annotated samples when requested
    if restrict_to_truth_samples and t_samps:
        return sorted(t_samps)

    # Precedence 3: Union of truth and callset samples so neither FNs nor FPs vanish
    return sorted(t_samps | c_samps)


def categorize_probes(probes_df, truth_df, callset_df, cohort_samples=None, restrict_to_truth_samples=False):
    """
    Backward-compatible public probe classification helper (delegating exact interval
    overlap lookup to build_probes_lookup / bin/lib/interval_utils.py; AUD-082).

    Classifies each (sample, probe) pair across evaluated cohort samples as
    'TP', 'FP', 'FN', or 'TN' with CNV copy-state concordance (DEL vs DUP).
    Returns a list of category labels consumable by compute_metrics(categories).
    """
    if probes_df is None or probes_df.empty:
        return []

    probes_lookup = build_probes_lookup(probes_df)
    probe_indices = list(probes_df.index)
    eval_samples = resolve_evaluated_samples(
        truth_df, callset_df,
        cohort_samples=cohort_samples,
        restrict_to_truth_samples=restrict_to_truth_samples,
    )
    if not eval_samples:
        return ['TN'] * len(probe_indices)

    # For each sample, record truth and called CNV types per probe then assign TP/FN/FP/TN
    categories = []
    for s in eval_samples:
        s_tdf = truth_df[truth_df['sample_norm'] == s] if (truth_df is not None and not truth_df.empty) else pd.DataFrame()
        s_cdf = callset_df[callset_df['sample_norm'] == s] if (callset_df is not None and not callset_df.empty) else pd.DataFrame()

        t_types_by_probe = {}
        if not s_tdf.empty:
            for _, row in s_tdf.iterrows():
                matched = _query_probe_indices(row['chr'], int(row['start']), int(row['end']), probes_lookup)
                for pid in matched:
                    t_types_by_probe.setdefault(pid, set()).add(row['cnv_type'])

        c_types_by_probe = {}
        if not s_cdf.empty:
            for _, row in s_cdf.iterrows():
                matched = _query_probe_indices(row['chr'], int(row['start']), int(row['end']), probes_lookup)
                for pid in matched:
                    c_types_by_probe.setdefault(pid, set()).add(row['cnv_type'])

        # Require matching copy-state (DEL with DEL, DUP with DUP) for a probe to count as TP
        for pid in probe_indices:
            t_set = t_types_by_probe.get(pid)
            c_set = c_types_by_probe.get(pid)
            if t_set:
                if c_set and (t_set & c_set):
                    categories.append('TP')
                else:
                    categories.append('FN')
            elif c_set:
                categories.append('FP')
            else:
                categories.append('TN')

    return categories


def compute_metrics(categories, beta=2):
    """
    Backward-compatible public wrapper computing classification metrics from a
    sequence of 'TP'/'FP'/'FN'/'TN' probe category labels.
    Returns (sens, prec, tp, tn, fp, fn, spec, f_beta, mcc).
    """
    if isinstance(categories, pd.Series):
        vals = categories.tolist()
    else:
        vals = list(categories)
    # Count discrete confusion categories and delegate formulas to compute_metrics_from_counts
    tp = sum(1 for x in vals if x == 'TP')
    fp = sum(1 for x in vals if x == 'FP')
    fn = sum(1 for x in vals if x == 'FN')
    tn = sum(1 for x in vals if x == 'TN')
    sens, prec, tp, tn, fp, fn, spec, f_beta, mcc, _, _ = compute_metrics_from_counts(
        tp, fp, fn, tn, beta=beta
    )
    return sens, prec, tp, tn, fp, fn, spec, f_beta, mcc


# =============================================================================
# CLINICAL CLASSIFICATION METRICS, F2-SCORE & MCC (WITH ZERO-DENOMINATOR GUARDS)
# =============================================================================
# Given discrete confusion-matrix counts (TP, FP, FN, TN), all rates are computed
# strictly on [0, 1] (MCC on [-1, 1]) obeying exact complementarity invariants:
#   - Sensitivity (Recall) = TP / (TP + FN)      ;  FNR = FN / (TP + FN) = 1 - Recall
#   - Precision (PPV)      = TP / (TP + FP)      ;  FDR = FP / (TP + FP) = 1 - Precision
#   - Specificity (TNR)    = TN / (TN + FP)      ;  FPR = FP / (TN + FP) = 1 - Specificity
#
# Why clinical CNV triage optimises F2-score (beta = 2) rather than F1:
#   The general F_beta harmonic mean is:
#       F_beta = (1 + beta^2) * (Precision * Recall) / (beta^2 * Precision + Recall)
#   Setting beta = 2 gives beta^2 = 4, weighting Recall four times as heavily as
#   Precision: F_2 = 5 * P * R / (4 * P + R). In paediatric clinical diagnostics,
#   missing a genuine pathogenic deletion/duplication (false negative) can deny a
#   child a diagnosis, whereas a modest number of false positives can be rapidly
#   triaged downstream via CatBoost, internal AF filtering, and IGV inspection.
#
# Why Matthews Correlation Coefficient (MCC) complements F2 on imbalanced probes:
#   In exome probe benchmarking, TN >> TP (diploid probes outnumber CNV probes by
#   > 1,000:1). MCC incorporates all four confusion cells symmetrically:
#       MCC = (TP*TN - FP*FN) / sqrt((TP+FP)*(TP+FN)*(TN+FP)*(TN+FN))
#   and only approaches +1 when BOTH positive and negative classes perform well.
#   Every denominator is explicitly guarded against 0 (empty callset / single-class
#   stratum -> 0.0 instead of NaN or ZeroDivisionError), and all four marginal sums
#   are cast to Python float64 before multiplication to prevent 32-bit integer
#   overflow across multi-million-probe cohorts.
# =============================================================================
def compute_metrics_from_counts(tp, fp, fn, tn, beta=2):
    """Compute standard classification metrics strictly on scale 0 to 1."""
    # Guard every marginal denominator against zero division so empty callsets or
    # zero-truth strata return clean finite 0.0 values instead of NaN / exceptions.
    sens = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    spec = tn / (tn + fp) if (tn + fp) > 0 else 0.0
    fpr = fp / (tn + fp) if (tn + fp) > 0 else 0.0
    fnr = fn / (tp + fn) if (tp + fn) > 0 else 0.0

    # Recall-weighted F-beta score: at beta = 2, (1 + beta^2) = 5 and beta^2 = 4,
    # prioritising clinical sensitivity 4x over precision in diagnostic screening.
    f_beta_denom = (beta ** 2 * prec) + sens
    f_beta = (1 + beta ** 2) * (prec * sens) / f_beta_denom if f_beta_denom > 0 else 0.0

    # Cast marginal sums to float64 before taking the product so large TN counts
    # across thousands of exomes x hundreds of thousands of probes never overflow.
    mcc_denom = math.sqrt(float(tp + fp) * float(tp + fn) * float(tn + fp) * float(tn + fn))
    mcc = ((tp * tn) - (fp * fn)) / mcc_denom if mcc_denom > 0 else 0.0

    return sens, prec, tp, tn, fp, fn, spec, f_beta, mcc, fpr, fnr


# =============================================================================
# TRACK 2: DISCRETE CALL-LEVEL (VARIANT-CENTRIC) MATCHING ENGINE
# =============================================================================
# Why Dual-Track evaluation pairs Track 2 (discrete calls) with Track 1 (probes):
#   - On the probe track alone, a single 5 Mb deletion covering 1,500 probes carries
#     1,500x more weight than a single-exon pathogenic deletion covering 1 probe.
#   - Track 2 gives every distinct biological CNV event equal unit weight (1 vote
#     per truth CNV and 1 vote per predicted call) while preserving exact discrete
#     confusion-matrix conservation:
#       * TP_calls + FP_calls       == Total Calls Evaluated
#       * Detected_Truth + FN_Truth == Total Target-Overlapping Truth Events
#
# Matching criteria (within identical sample ID, chromosome, and DEL/DUP type):
#   1. Bilateral reciprocal overlap: overlap / L_call >= min_ro AND
#      overlap / L_truth >= min_ro (default 50%) for size-matched calls.
#   2. Unilateral exome containment: overlap / L_call >= min_unilat (50%) when
#      a broad microarray/cytogenetic truth call spans unsequenced introns or
#      extends beyond captured exons (t_len >= c_len or ro_t >= 10%).
#   3. Target probe-verified overlap: the intersection spans >= min_probe_overlap
#      physical capture baits with >= 20% call containment.
#   Crucially, the inner loop evaluates ALL overlapping truth intervals without a
#   premature 'break' so a single broad call spanning two adjacent truth intervals
#   credits every truth event it genuinely recovers.
# =============================================================================
def evaluate_calls_sample_aware(
    truth_df,
    callset_df,
    probes_lookup,
    min_ro=0.50,
    min_unilat=0.50,
    min_probe_overlap=1,
    cohort_samples=None,
    restrict_to_truth_samples=False,
):
    """
    Evaluates candidate CNV calls taking into account:
      - Evaluated cohort sample universe & target-overlapping truth filtering (AUD-085, D4-01)
      - CNV copy-state matching (DEL vs DUP)
      - --min_probe_overlap enforcement (AUD-085)
      - Evaluating ALL overlapping truth intervals without premature break (AUD-085)
    """
    if truth_df.empty and callset_df.empty:
        return {'tp_calls': 0, 'fp_calls': 0, 'fn_truth': 0, 'detected_truth': 0, 'total_truth': 0, 'total_calls': 0, 'sens': 0.0, 'prec': 0.0, 'f1': 0.0, 'f2': 0.0}

    min_p = max(1, int(min_probe_overlap))
    eval_samples = set(resolve_evaluated_samples(
        truth_df, callset_df,
        cohort_samples=cohort_samples,
        restrict_to_truth_samples=restrict_to_truth_samples,
    ))

    # Restrict benchmark truth events strictly to evaluated cohort samples AND
    # intervals overlapping >= min_p physical exome capture probes (off-target
    # intronic/intergenic CNVs are physically invisible to exome sequencing).
    truth_eval_rows = []
    for idx, r in truth_df.iterrows():
        if r['sample_norm'] not in eval_samples:
            continue
        if count_overlapping_probes(r['chr'], int(r['start']), int(r['end']), probes_lookup) >= min_p:
            truth_eval_rows.append((idx, r))

    # Bucket truth intervals by (sample, chromosome, DEL/DUP) for O(1) lookup per call.
    truth_dict = {}
    for idx, r in truth_eval_rows:
        k = (r['sample_norm'], r['chr'], r['cnv_type'])
        truth_dict.setdefault(k, []).append((int(r['start']), int(r['end']), idx))

    call_eval_df = callset_df[callset_df['sample_norm'].isin(eval_samples)] if not callset_df.empty else callset_df

    tp_calls = 0
    fp_calls = 0
    detected_truth_indices = set()

    # Classify every candidate call strictly into TP_calls or FP_calls (conserving
    # TP_calls + FP_calls == len(call_eval_df)) while recording every unique truth
    # index recovered so fragmented calls never double-count sensitivity > 1.0.
    for _, r in call_eval_df.iterrows():
        c_chrom = r['chr']
        c_start = int(r['start'])
        c_end = int(r['end'])
        c_len = max(1, c_end - c_start)
        c_type = r['cnv_type']
        c_sample = r['sample_norm']

        # Calls failing the minimum exome probe overlap floor are counted as off-target FPs.
        n_probes = count_overlapping_probes(c_chrom, c_start, c_end, probes_lookup)
        if n_probes < min_p:
            fp_calls += 1
            continue

        k = (c_sample, c_chrom, c_type)
        matched = False

        if k in truth_dict:
            # Evaluate ALL overlapping truth intervals (no premature break; AUD-085)
            # so a composite call intersecting two truth segments credits both.
            for t_start, t_end, t_idx in truth_dict[k]:
                t_len = max(1, t_end - t_start)
                ov_start = max(c_start, t_start)
                ov_end = min(c_end, t_end)
                ov = max(0, ov_end - ov_start)

                if ov > 0:
                    ro_c = ov / c_len
                    ro_t = ov / t_len

                    # Three harmonised overlap paths bridging exon-bounded WES calls
                    # with broad array-CGH / WGS gold-standard truth coordinates.
                    is_bilat = (ro_c >= min_ro and ro_t >= min_ro)
                    is_unilat = (ro_c >= min_unilat and (t_len >= c_len or ro_t >= 0.10))
                    is_probe_supported = count_overlapping_probes(c_chrom, ov_start, ov_end, probes_lookup) >= min_p

                    if is_bilat or is_unilat or (is_probe_supported and ro_c >= 0.20):
                        matched = True
                        detected_truth_indices.add(t_idx)

        if matched:
            tp_calls += 1
        else:
            fp_calls += 1

    # Discrete confusion conservation:
    #   - Precision is call-centric:  TP_calls / (TP_calls + FP_calls)
    #   - Sensitivity is truth-centric: Detected_Truth / Total_Truth (bounded in [0, 1])
    #   - FN_Truth = Total_Truth - Detected_Truth (exact conservation: Detected + FN = Total)
    total_truth_n = len(truth_eval_rows)
    detected_count = len(detected_truth_indices)
    fn_truth = max(0, total_truth_n - detected_count)
    prec = tp_calls / max(1, (tp_calls + fp_calls)) if (tp_calls + fp_calls) > 0 else 0.0
    sens = detected_count / max(1, total_truth_n) if total_truth_n > 0 else 0.0
    f1 = 2 * (prec * sens) / (prec + sens) if (prec + sens) > 0 else 0.0
    f2 = 5 * (prec * sens) / (4 * prec + sens) if (4 * prec + sens) > 0 else 0.0

    return {
        'tp_calls': tp_calls,
        'fp_calls': fp_calls,
        'fn_truth': fn_truth,
        'detected_truth': detected_count,
        'total_truth': total_truth_n,
        'total_calls': len(call_eval_df),
        'sens': sens,
        'prec': prec,
        'f1': f1,
        'f2': f2
    }


# =============================================================================
# TRACK 1: TARGET-CENTRIC PROBE-LEVEL EVALUATION (EXACT 2*N*P CONSERVATION)
# =============================================================================
# Unlike discrete call-level evaluation (where True Negatives are mathematically
# undefined because an arbitrary number of diploid intervals could be drawn),
# projecting both truth and candidate CNVs onto the fixed set of P exome capture
# probes yields a closed finite universe of 2 * N * P binary decisions (N evaluated
# samples x 2 copy-state polarities {DEL, DUP} x P probes).
#
# For every (sample, copy-state) pair:
#   - TP = |T_probes & C_probes|  (truth probes accurately called with matching polarity)
#   - FP = |C_probes - T_probes|  (called probes lacking matching truth)
#   - FN = |T_probes - C_probes|  (truth probes missed by the caller)
#   - TN = P - (TP + FP + FN)     (diploid probes accurately left uncalled)
# Guaranteeing exact conservation: TP + FP + FN + TN == P per stratum, and
# sum(TP + FP + FN + TN) == 2 * N * P across the entire cohort!
#
# Probe-level scoring also immunises benchmarking against caller segmentation
# fragmentation (splitting one 50 kb deletion into two 25 kb segments still yields
# identical probe-level TP/FP/FN counts).
# =============================================================================
def evaluate_probes_sample_aware(
    truth_df, callset_df, probes_df, probes_lookup,
    cohort_samples=None, restrict_to_truth_samples=False,
):
    """
    Evaluates target capture probes per-sample and per-type across evaluated cohort samples (AUD-082, AUD-085, D4-01).
    """
    total_target_probes = len(probes_df)
    if total_target_probes == 0:
        return compute_metrics_from_counts(0, 0, 0, 0)

    eval_samples = resolve_evaluated_samples(
        truth_df, callset_df,
        cohort_samples=cohort_samples,
        restrict_to_truth_samples=restrict_to_truth_samples,
    )
    if not eval_samples:
        return compute_metrics_from_counts(0, 0, 0, total_target_probes)

    sample_tp, sample_fp, sample_fn, sample_tn = 0, 0, 0, 0

    def get_probe_indices_for_spans(chrom, spans):
        """Return the union of target probe indices overlapped by a list of (start, end) spans."""
        matched = set()
        for s, e in spans:
            matched.update(_query_probe_indices(chrom, int(s), int(e), probes_lookup))
        return matched

    # Accumulate confusion counts across all (sample, DEL/DUP) strata preserving exact 2*N*P conservation
    for s in eval_samples:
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

            # Disjoint set algebra guarantees exact per-sample probe conservation: TP + FP + FN + TN = P
            tp = len(t_probes & c_probes)
            fp = len(c_probes - t_probes)
            fn = len(t_probes - c_probes)
            tn = max(0, total_target_probes - (tp + fp + fn))

            sample_tp += tp
            sample_fp += fp
            sample_fn += fn
            sample_tn += tn

    return compute_metrics_from_counts(sample_tp, sample_fp, sample_fn, sample_tn)


# =============================================================================
# SIZE-STRATIFIED PROBE EVALUATION (BOUNDARY-SAFE CROSS-STRATUM MATCHING)
# =============================================================================
# Exome CNV callers behave very differently across size scales (<10 kb focal,
# 10-100 kb mid-size, and >=100 kb macro CNVs). However, naive stratification
# (comparing Small truth strictly against Small calls) introduces a severe bin-
# edge artefact: if a true 9.8 kb deletion is called by an algorithm as 10.3 kb,
# naive binning marks it as an FN in Small AND an FP in Mid-size simultaneously!
#
# To eliminate boundary double-penalisation while preserving exact additivity:
#   - TP_stratum = |T_probes_stratum & C_probes_total|  (truth in bin hit by ANY call)
#   - FP_stratum = |C_probes_stratum - T_probes_total|  (call in bin lacking ANY truth)
#   - FN_stratum = |T_probes_stratum - C_probes_total|  (truth in bin missed by ALL calls)
# Additionally, eval_samples is resolved from the UNSTRATIFIED total tables so an
# empty size bin retains the identical cohort sample denominator N.
# =============================================================================
def evaluate_probes_stratified(
    truth_stratum_df, truth_total_df, callset_stratum_df, callset_total_df,
    probes_df, probes_lookup, cohort_samples=None, restrict_to_truth_samples=False,
):
    """
    Evaluates target capture probes for a specific size stratum with strict mathematical additivity (AUD-082, AUD-085, D4-01).
    """
    total_target_probes = len(probes_df)
    if total_target_probes == 0:
        return compute_metrics_from_counts(0, 0, 0, 0)

    # Always resolve the sample universe from total (unstratified) tables so empty strata keep exact N
    eval_samples = resolve_evaluated_samples(
        truth_total_df, callset_total_df,
        cohort_samples=cohort_samples,
        restrict_to_truth_samples=restrict_to_truth_samples,
    )
    if not eval_samples:
        return compute_metrics_from_counts(0, 0, 0, total_target_probes)

    sample_tp, sample_fp, sample_fn, sample_tn = 0, 0, 0, 0

    def get_probe_indices_for_spans(chrom, spans):
        """Return the union of target probe indices overlapped by a list of (start, end) spans."""
        matched = set()
        for s, e in spans:
            matched.update(_query_probe_indices(chrom, int(s), int(e), probes_lookup))
        return matched

    # Cross-check stratum truth against total calls (and stratum calls against total truth) to prevent boundary double penalties
    for s in eval_samples:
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

            # Cross-stratum match avoids penalising a caller whose valid CNV slightly crosses a 10 kb / 100 kb bin edge
            tp = len(t_probes_strat & c_probes_tot)
            fp = len(c_probes_strat - t_probes_tot)
            fn = len(t_probes_strat - c_probes_tot)
            tn = max(0, total_target_probes - (tp + fp + fn))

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
    """Format a bracketed size-stratum performance block for downstream text parsers."""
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
    """CLI entrypoint orchestrating probe-level, size-stratified, and call-level CNV benchmarking."""
    # Load mapping, target capture probes, truth/callset BEDs, and cohort sample universe
    args = parse_args()
    id_map = load_map_file(args.map_file)
    probes_df = load_bed_file(args.probes_bed)
    probes_lookup = build_probes_lookup(probes_df)

    truth_cnv = load_cnv_file(args.truth_bed, id_map=id_map)
    callset_cnv = load_cnv_file(args.callset_bed, id_map=id_map)
    cohort_samples = load_cohort_samples(args.cohort_samples, id_map=id_map)
    restrict_truth = bool(args.restrict_to_truth_samples)

    # -------------------------------------------------------------------------
    # 1. SAMPLE-AWARE, TYPE-CONCORDANT PROBE-LEVEL EVALUATION (TOTAL + 3 SIZE BINS)
    # -------------------------------------------------------------------------
    m_total = evaluate_probes_sample_aware(
        truth_cnv, callset_cnv, probes_df, probes_lookup,
        cohort_samples=cohort_samples, restrict_to_truth_samples=restrict_truth,
    )

    # Small CNVs (<10 kb)
    truth_small = filter_by_size(truth_cnv, 0, 10000)
    call_small = filter_by_size(callset_cnv, 0, 10000)
    m_small = evaluate_probes_stratified(
        truth_small, truth_cnv, call_small, callset_cnv, probes_df, probes_lookup,
        cohort_samples=cohort_samples, restrict_to_truth_samples=restrict_truth,
    )

    # Mid-size CNVs (10-100 kb)
    truth_mid = filter_by_size(truth_cnv, 10000, 100000)
    call_mid = filter_by_size(callset_cnv, 10000, 100000)
    m_mid = evaluate_probes_stratified(
        truth_mid, truth_cnv, call_mid, callset_cnv, probes_df, probes_lookup,
        cohort_samples=cohort_samples, restrict_to_truth_samples=restrict_truth,
    )

    # Large CNVs (>=100 kb)
    truth_large = filter_by_size(truth_cnv, 100000, float('inf'))
    call_large = filter_by_size(callset_cnv, 100000, float('inf'))
    m_large = evaluate_probes_stratified(
        truth_large, truth_cnv, call_large, callset_cnv, probes_df, probes_lookup,
        cohort_samples=cohort_samples, restrict_to_truth_samples=restrict_truth,
    )

    # -------------------------------------------------------------------------
    # 2. VARIANT-CENTRIC / CALL-LEVEL EVALUATION
    # -------------------------------------------------------------------------
    c_eval = evaluate_calls_sample_aware(
        truth_cnv, callset_cnv, probes_lookup,
        min_ro=args.reciprocal_overlap,
        min_unilat=args.unilateral_overlap,
        min_probe_overlap=args.min_probe_overlap,
        cohort_samples=cohort_samples,
        restrict_to_truth_samples=restrict_truth,
    )

    # Format combined global, call-level, and size-stratified evaluation report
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

    # Write report to the requested file path or stream to stdout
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
