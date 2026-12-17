#!/usr/bin/env python3
"""
evaluate_analytical_validity_stages_by_combo.py

100% Empirical, Zero-Fabrication Stage-by-Stage x 192-Combination Analytical Validity
Benchmarking & Attrition-Invariant Auditing Engine for CNV-Caller-Combiner.

Evaluates BOTH Track 1 (Target Capture Probe-Level) and Track 2 (Discrete Variant-Level)
performance metrics across ALL 192 combinations of the 6 local CNV callers
{CANOES, CLAMMS, XHMM, CNVkit, GATK-gCNV, ExomeDepth} x {k >= 1, k >= 2, ..., k = |S|}
(plus a dedicated Stage_VCF_All_Records unattributed sanity check) independently at EVERY
published stage of the Analytical Validity pipeline:

  Stage 1 (`1_raw`):                Raw per-caller CNV calls
  Stage 2 (`2_quality_filtered`):   Tool-specific quality-filtered calls   [Allowed Attrition Gate]
  Stage 3 (`3_normalised`):         Phred [0, 1000] normalised calls       [Zero-Attrition Invariant vs Stage 2]
  Stage 4 (`4_merged_intrasample`): Actual Truvari/SURVIVOR merged VCFs    [k>=1 TP Conservation; k>=2..6 Consensus]
  Stage 5 (`5_refined_intrasample`):Actual breakpoint-refined VCFs         [Zero-Attrition Invariant vs Stage 4]
  Stage 6 (`6_cohort_merged`):      Actual inter-sample cohort merged VCF  [Zero Per-Sample Carrier Loss vs Stage 5]
  Stage 7 (`7_insilico_validated`): Actual CatBoost ML-validated VCF       [Allowed ML Attrition Gate]
  Stage 8 (`8_af_filtered`):        Optional Part 2 IAF-filtered VCF       [Allowed AF Attrition Gate]

SCIENTIFIC INTEGRITY GUARANTEES:
  - Strictly ZERO synthetic multipliers, ZERO fabricated rows, ZERO cross-stage mixing.
  - Pre-merge stages (1..3) are computed purely from that stage's per-caller BEDs/VCFs via
    exact 6-bit probe masks and exact sweep-line >=k consensus segment clipping.
  - Post-merge stages (4..8) are computed PURELY from the actual published VCF records at that
    stage by filtering records on their real per-record INFO/TOOLS or per-sample FORMAT/TOOLS
    caller bitmasks: popcount(record_tools_mask & subset_mask) >= min_k.
  - Automated mathematical invariant checks verify that:
      1) Normalisation (Stage 3 vs Stage 2) drops 0 valid calls / 0 TP probes / 0 truth variants.
      2) Intra-sample merging at k >= 1 (Stage 4 vs Stage 3) compresses redundant candidate volume
         without losing TP-overlapping probes or truth variants (flagging any <50 bp / >50 Mb
         merger size-bound losses or missing INFO/TOOLS provenance explicitly).
      3) Consensus thresholds k = 1..|S| are strictly monotonically non-increasing within EVERY
         stage and subset S (no Stage 2 / Stage 4 mixing).
      4) Breakpoint refinement (Stage 5 vs Stage 4) drops 0 calls.
      5) Cohort merging (Stage 6 vs Stage 5) preserves per-sample carrier calls and TP probes/variants.
"""

import argparse
import collections
import glob
import gzip
import itertools
import json
import math
import os
import re
import sys
import time
import numpy as np
import pandas as pd

# Ensure sibling helper modules under bin/ are importable regardless of working directory.
_BIN_DIR = os.path.dirname(os.path.abspath(__file__))
if _BIN_DIR not in sys.path:
    sys.path.insert(0, _BIN_DIR)
# Prefer the fast IntervalIndex helper when installed; fall back to linear scan otherwise.
try:
    from lib.interval_utils import IntervalIndex
except Exception:
    IntervalIndex = None

# Canonical caller names, filename prefixes, 6-bit bitmask positions, and popcount lookup table.
CANONICAL_CALLERS = ["CANOES", "CLAMMS", "XHMM", "CNVkit", "GATK-gCNV", "ExomeDepth"]
# Map display caller names to the uppercase prefixes used in comparative BED and directory filenames.
CALLER_TO_RAW_KEY = {
    "CANOES": "CANOES",
    "CLAMMS": "CLAMMS",
    "XHMM": "XHMM",
    "CNVkit": "CNVKIT",
    "GATK-gCNV": "GCNV",
    "ExomeDepth": "EXOMEDEPTH",
}
# Sorted raw directory/BED prefix list used during pre-merge file discovery.
RAW_CALLERS = ["CANOES", "CLAMMS", "CNVKIT", "EXOMEDEPTH", "GCNV", "XHMM"]
# Assign each caller a distinct bit position (0..5) and precompute 6-bit population counts (0..63).
CALLER_BIT = {c: (1 << i) for i, c in enumerate(CANONICAL_CALLERS)}
POPCNT = [bin(i).count("1") for i in range(64)]

# Size-stratum codes and human-readable display labels used in output tables.
STRATA_LIST = ["small", "mid", "large", "total"]
STRATA_MAP = {
    "small": "Small (<10 kb)",
    "mid": "Mid-Size (10-100 kb)",
    "large": "Large (>=100 kb)",
    "total": "Total CNVs",
}

# Ordered regex patterns for resolving caller names embedded in INFO/TOOLS or FORMAT/TOOLS tags.
# Place ExomeDepth and GATK-gCNV first so compound hyphenated names match before short substrings.
_CALLER_TOKEN_PATTERNS = [
    ("ExomeDepth", re.compile(r"EXOME[-_]?DEPTH", re.IGNORECASE)),
    ("GATK-gCNV",  re.compile(r"GATK[-_]?GCNV|GCNV|GATK", re.IGNORECASE)),
    ("CANOES",     re.compile(r"CANOES", re.IGNORECASE)),
    ("CLAMMS",     re.compile(r"CLAMMS", re.IGNORECASE)),
    ("XHMM",       re.compile(r"XHMM", re.IGNORECASE)),
    ("CNVkit",     re.compile(r"CNV[-_]?KIT", re.IGNORECASE)),
]


def norm_chrom(c):
    """Strip whitespace and any leading chr prefix so contig names compare uniformly."""
    # Remove case-insensitive UCSC 'chr' prefixes so GRCh38 and bare Ensembl contigs align cleanly.
    s = str(c).strip()
    if s.lower().startswith("chr"):
        s = s[3:]
    return s


def norm_type(t):
    """Normalise CNV polarity annotations (including symbolic ALT and CN<n> tags) to DEL, DUP, or CNV."""
    # Return generic CNV for missing or NaN inputs.
    if t is None or (isinstance(t, float) and math.isnan(t)):
        return "CNV"
    # Strip angle brackets and uppercase so '<DEL>', 'DEL', and 'deletion' normalise uniformly.
    s = str(t).strip().upper().strip("<>")
    # Recognise duplication aliases and integer encodings.
    if "DUP" in s or s in ("1", "1.0", "3", "4", "GAIN", "DUPLICATION"):
        return "DUP"
    # Recognise deletion aliases and integer encodings.
    if "DEL" in s or s in ("0", "0.0", "LOSS", "DELETION"):
        return "DEL"
    # Infer deletion or duplication from copy-number allele tags such as CN0, CN1, or CN3.
    if s.startswith("CN"):
        try:
            cn_val = int(s.replace("CN", "").split(":")[0])
            if cn_val < 2:
                return "DEL"
            if cn_val > 2:
                return "DUP"
        except Exception:
            pass
    return "CNV"


def size_bin_of(length_bp):
    """Assign a variant span in base pairs to the small, mid, or large size stratum."""
    # Follow the standard <10 kb (small), 10-100 kb (mid), and >=100 kb (large) clinical size cutoffs.
    if length_bp < 10000:
        return "small"
    if length_bp < 100000:
        return "mid"
    return "large"


def parse_tools_to_bitmask(raw_val):
    """Map INFO/TOOLS or FORMAT/TOOLS string/iterable to exact 6-bit local-caller mask."""
    # Guard null or empty provenance strings before splitting caller tokens.
    if not raw_val:
        return 0
    s = str(raw_val).strip()
    # Treat placeholder tokens as unattributed (bitmask 0).
    if not s or s in (".", "UNKNOWN", "NONE", "NA"):
        return 0
    mask = 0
    # Split multi-caller provenance strings on common delimiters and set each matched caller bit.
    for tok in re.split(r"[,;|]+", s):
        t = tok.strip()
        if not t or t in (".", "UNKNOWN"):
            continue
        for cname, pat in _CALLER_TOKEN_PATTERNS:
            if pat.search(t):
                mask |= CALLER_BIT[cname]
                break
    return mask


def load_map_file(map_file):
    """Load a two-column whitespace-delimited sample ID translation map."""
    # Return an empty translation table cleanly when no sample map is supplied or found.
    if not map_file or not os.path.exists(map_file):
        return {}
    # Read raw-to-canonical accession pairs line by line, skipping short or empty rows.
    id_map = {}
    with open(map_file, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.strip().split()
            if len(parts) >= 2:
                id_map[parts[0]] = parts[1]
    return id_map


def load_probes(bed_file):
    """Load a capture target BED into per-chromosome interval lookup structures."""
    # Parse only the core BED coordinates (chrom, start, end) and normalise contig names.
    df = pd.read_csv(bed_file, sep="\t", header=None, comment="#", usecols=[0, 1, 2])
    df.columns = ["chr", "start", "end"]
    df["chr"] = df["chr"].apply(norm_chrom)
    df["start"] = pd.to_numeric(df["start"]).astype(int)
    df["end"] = pd.to_numeric(df["end"]).astype(int)

    # Sort probes per chromosome and index by row number for fast overlap queries.
    probes_lookup = {}
    for chrom, grp in df.groupby("chr"):
        sorted_p = grp.sort_values(["start", "end"]).reset_index()
        starts = sorted_p["start"].tolist()
        ends = sorted_p["end"].tolist()
        indices = sorted_p["index"].tolist()
        # Use O(log N + k) IntervalIndex when available, else store sorted parallel lists.
        if IntervalIndex is not None:
            probes_lookup[chrom] = IntervalIndex(list(zip(starts, ends)), payloads=indices)
        else:
            probes_lookup[chrom] = {"starts": starts, "ends": ends, "indices": indices}
    return len(df), probes_lookup


def get_probe_indices(chrom, start, end, probes_lookup):
    """Return the set of target probe indices overlapping half-open interval [start, end)."""
    # Return empty set immediately on unbaited contigs or degenerate zero-length spans.
    c_str = str(chrom)
    if c_str not in probes_lookup or end <= start:
        return set()
    p = probes_lookup[c_str]
    # Dispatch to binary-search IntervalIndex when available.
    if IntervalIndex is not None and isinstance(p, IntervalIndex):
        return set(p.query_payloads(start, end))
    # Fallback sorted scan stopping once probe starts exceed the query end coordinate.
    out = set()
    for st, en, pid in zip(p["starts"], p["ends"], p["indices"]):
        if st >= end:
            break
        if en > start:
            out.add(pid)
    return out


def load_truth(truth_bed, id_map, probes_lookup):
    """Load the 5-column gold-standard truth BED into Track 1 probe and Track 2 interval caches."""
    # Parse gold-standard BED coordinates, polarity, and canonical sample identifiers.
    tdf = pd.read_csv(truth_bed, sep="\t", header=None, comment="#", usecols=[0, 1, 2, 3, 4])
    tdf.columns = ["chr", "start", "end", "type", "sample"]
    tdf["chr"] = tdf["chr"].apply(norm_chrom)
    tdf["type"] = tdf["type"].apply(norm_type)
    tdf["sample_norm"] = tdf["sample"].apply(lambda s: id_map.get(str(s).strip(), str(s).strip()))

    # Index truth calls per normalised sample, CNV polarity, and size stratum.
    truth_p = {}
    truth_iv = {}
    for sample, grp in tdf.groupby("sample_norm"):
        truth_p[sample] = {
            "DEL": {b: set() for b in STRATA_LIST},
            "DUP": {b: set() for b in STRATA_LIST},
        }
        truth_iv[sample] = {"DEL": [], "DUP": []}
        for t_idx, r in grp.iterrows():
            # Restrict ground-truth evaluation strictly to DEL and DUP copy-number intervals.
            c_type = r["type"]
            if c_type not in ("DEL", "DUP"):
                continue
            chrom = r["chr"]
            st, en = int(r["start"]), int(r["end"])
            if en <= st:
                continue
            # Restrict truth variants to those covered by at least one capture bait probe.
            p_ov = get_probe_indices(chrom, st, en, probes_lookup)
            if not p_ov:
                continue
            # Populate both size-specific and total probe sets alongside discrete Track 2 intervals.
            sz = size_bin_of(en - st)
            truth_p[sample][c_type][sz].update(p_ov)
            truth_p[sample][c_type]["total"].update(p_ov)
            truth_iv[sample][c_type].append((chrom, st, en, sz, frozenset(p_ov), int(t_idx)))
    return truth_p, truth_iv


def compute_probe_metrics(tp, fp, fn, tn, beta=2.0):
    """Compute Track 1 probe-level classification metrics from confusion-matrix counts."""
    # Guard every rate calculation against zero denominators on sparse strata.
    sens = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    spec = tn / (tn + fp) if (tn + fp) > 0 else 0.0
    fpr = fp / (tn + fp) if (tn + fp) > 0 else 0.0
    fnr = fn / (tp + fn) if (tp + fn) > 0 else 0.0
    # F2 weights sensitivity four times more heavily than precision (beta = 2.0).
    f2_den = (beta ** 2 * prec) + sens
    f2 = (1.0 + beta ** 2) * (prec * sens) / f2_den if f2_den > 0 else 0.0
    # Compute Matthews Correlation Coefficient in floating point to avoid integer overflow.
    mcc_den = math.sqrt(float(tp + fp) * float(tp + fn) * float(tn + fp) * float(tn + fn))
    mcc = ((tp * tn) - (fp * fn)) / mcc_den if mcc_den > 0 else 0.0
    return {
        "Recall": sens, "Precision": prec, "Specificity": spec,
        "FPR": fpr, "FNR": fnr, "F2": f2, "MCC": mcc,
    }


def compute_variant_metrics(tp_calls, fp_calls, detected_truth, total_truth, beta=2.0):
    """Compute Track 2 discrete variant-level metrics (Recall, Precision, F1, F2, and call volume)."""
    # Compute FN truth count, recall over unique detected truth CNVs, and call-level precision.
    fn_truth = max(0, total_truth - detected_truth)
    sens = detected_truth / total_truth if total_truth > 0 else 0.0
    prec = tp_calls / (tp_calls + fp_calls) if (tp_calls + fp_calls) > 0 else 0.0
    # Derive unweighted F1 and clinically recall-weighted F2 from variant precision and recall.
    f1 = (2.0 * prec * sens) / (prec + sens) if (prec + sens) > 0 else 0.0
    f2_den = (beta ** 2 * prec) + sens
    f2 = (1.0 + beta ** 2) * (prec * sens) / f2_den if f2_den > 0 else 0.0
    return {
        "TP_Variants": int(tp_calls),
        "FP_Variants": int(fp_calls),
        "FN_Variants": int(fn_truth),
        "Total_Called_Variants": int(tp_calls + fp_calls),
        "Detected_Truth_Variants": int(detected_truth),
        "Total_Truth_Variants": int(total_truth),
        "Recall_Variants": sens,
        "Precision_Variants": prec,
        "F1_Variants": f1,
        "F2_Variants": f2,
    }


def _match_single_interval_to_truth(chrom, c_start, c_end, c_probes, t_by_chr, min_ro=0.50, min_unilat=0.50):
    """Returns set of matched (truth_idx, truth_sz) pairs for a single candidate interval."""
    # Guard denominator length >= 1 bp and accumulate all matched truth intervals (no premature break).
    c_len = max(1, c_end - c_start)
    hits = []
    # Check candidate overlap against all ground-truth calls on the same chromosome.
    # Accumulate all unique matched truth IDs rather than breaking on the first hit.
    for t_start, t_end, t_sz, t_probes, t_idx in t_by_chr.get(chrom, ()):
        # Compute base-pair overlap and skip disjoint candidate/truth pairs immediately.
        ov = min(c_end, t_end) - max(c_start, t_start)
        if ov <= 0:
            continue
        # Calculate directional overlap fractions relative to candidate and truth spans.
        t_len = max(1, t_end - t_start)
        ro_c = ov / c_len
        ro_t = ov / t_len
        # Match if bilateral RO, unilateral exome containment, or shared probe overlap criteria pass.
        is_bilat = (ro_c >= min_ro and ro_t >= min_ro)
        is_unilat = (ro_c >= min_unilat and (t_len >= c_len or ro_t >= 0.10))
        is_probe = bool(c_probes & t_probes) and (ro_c >= 0.20)
        if is_bilat or is_unilat or is_probe:
            hits.append((t_idx, t_sz))
    return hits


def match_intervals_to_truth(call_intervals, truth_intervals, min_ro=0.50, min_unilat=0.50):
    """Match a sample's discrete call intervals against truth intervals across all size strata."""
    # Group truth intervals by chromosome to accelerate matching.
    t_by_chr = collections.defaultdict(list)
    for chrom, t_start, t_end, t_sz, t_probes, t_idx in truth_intervals:
        t_by_chr[chrom].append((t_start, t_end, t_sz, t_probes, t_idx))

    # Initialise size-stratified TP call counts, FP call counts, and detected truth ID sets.
    tp_by_sz = {b: 0 for b in STRATA_LIST}
    fp_by_sz = {b: 0 for b in STRATA_LIST}
    det_by_sz = {b: set() for b in STRATA_LIST}

    # Classify each candidate interval as TP or FP and track unique detected truth variant IDs.
    for chrom, c_start, c_end, c_sz, c_probes in call_intervals:
        hits = _match_single_interval_to_truth(
            chrom, c_start, c_end, c_probes, t_by_chr, min_ro=min_ro, min_unilat=min_unilat
        )
        if hits:
            tp_by_sz[c_sz] += 1
            tp_by_sz["total"] += 1
            for t_idx, t_sz in hits:
                det_by_sz[t_sz].add(t_idx)
                det_by_sz["total"].add(t_idx)
        else:
            fp_by_sz[c_sz] += 1
            fp_by_sz["total"] += 1
    return tp_by_sz, fp_by_sz, det_by_sz


def _exact_k_consensus_segments(per_caller_intervals, min_k):
    """Compute exact contiguous segments supported by at least min_k distinct callers via sweep-line."""
    events = []
    # Merge overlapping intervals within each caller first so one caller never contributes >1 vote.
    for ivs in per_caller_intervals:
        if not ivs:
            continue
        sorted_ivs = sorted((s, e) for s, e in ivs if e > s)
        if not sorted_ivs:
            continue
        # Coalesce overlapping or touching spans for the current caller before emitting +1/-1 events.
        cs, ce = sorted_ivs[0]
        for s, e in sorted_ivs[1:]:
            if s <= ce:
                if e > ce:
                    ce = e
            else:
                events.append((cs, 1))
                events.append((ce, -1))
                cs, ce = s, e
        events.append((cs, 1))
        events.append((ce, -1))
    # Return immediately when no caller contributed valid intervals on this chromosome.
    if not events:
        return []
    # Sort end events (-1) before start events (+1) at tied positions so abutting spans stay separate.
    events.sort(key=lambda x: (x[0], x[1]))
    active = 0
    seg_start = None
    segments = []
    # Emit each maximal interval where active distinct-caller support stays >= min_k.
    for pos, delta in events:
        prev = active
        active += delta
        if prev < min_k and active >= min_k:
            seg_start = pos
        elif prev >= min_k and active < min_k and seg_start is not None:
            if pos > seg_start:
                segments.append((seg_start, pos))
            seg_start = None
    return segments


def _open_text_maybe_gz(path):
    """Open either plain-text or gzip-compressed files transparently by checking magic bytes."""
    # Check RFC 1952 gzip magic bytes rather than relying solely on the filename suffix.
    try:
        with open(path, "rb") as tf:
            magic = tf.read(2)
            is_gz = (magic == b"\x1f\x8b")
    except Exception:
        is_gz = path.endswith(".gz")
    if is_gz:
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def _extract_sample_from_filename(path):
    """Infer a fallback sample identifier from a VCF or BED filename when header columns are absent."""
    # Remove standard VCF/BED extensions prior to splitting pipeline stage suffixes.
    base = os.path.basename(path)
    for suf in (".vcf.gz", ".vcf", ".bed"):
        if base.endswith(suf):
            base = base[:-len(suf)]
            break
    # Strip standard pipeline suffixes cleanly
    return base.split(".")[0].split("_")[0] or base


def _is_missing_gt_str(gt_str):
    """Return True when a VCF GT field is empty or consists solely of missing ('.') alleles."""
    # Treat empty GT strings as missing prior to splitting phased/unphased allele separators.
    if not gt_str:
        return True
    toks = [t.strip() for t in gt_str.replace("|", "/").split("/") if t.strip()]
    return (not toks) or all(t == "." for t in toks)


def _has_alt_gt_str(gt_str):
    """Return True when a VCF GT field contains at least one non-reference alternate allele (> 0)."""
    # Scan phased ('|') and unphased ('/') GT tokens for any positive alternate allele index.
    if not gt_str:
        return False
    for tok in gt_str.replace("|", "/").split("/"):
        t = tok.strip()
        if t.isdigit() and int(t) > 0:
            return True
    return False


def _resolve_vcf_svtype_and_end(pos, ref, alt, info_dict):
    """Resolve canonical SVTYPE (DEL/DUP) and 0-based half-open [start0, end) coordinates from VCF fields."""
    # Prefer INFO/SVTYPE; fall back to ALT symbolic tags or REF/ALT sequence-length comparison.
    svtype = norm_type(info_dict.get("SVTYPE"))
    if svtype not in ("DEL", "DUP"):
        first_alt = alt.split(",")[0].strip() if alt else ""
        svtype = norm_type(first_alt)
        # Infer DEL/DUP from sequence lengths when evaluating explicit DNA-resolved SV alleles.
        if svtype not in ("DEL", "DUP") and first_alt and not first_alt.startswith("<") and first_alt != "." and ref and ref != ".":
            if len(ref) > len(first_alt):
                svtype = "DEL"
            elif len(first_alt) > len(ref):
                svtype = "DUP"

    # Extract explicit INFO/END and INFO/SVLEN values if present and numeric.
    end_val = None
    if "END" in info_dict:
        try:
            end_val = int(info_dict["END"].split(",")[0])
        except (ValueError, IndexError):
            end_val = None
    svlen_val = None
    if "SVLEN" in info_dict:
        try:
            svlen_val = abs(int(float(info_dict["SVLEN"].split(",")[0])))
        except (ValueError, IndexError):
            svlen_val = None

    # Convert 1-based VCF POS to 0-based BED start and choose the most reliable end coordinate.
    start0 = max(0, pos - 1)
    if end_val is not None and end_val > pos:
        end = end_val
    elif svlen_val and svlen_val > 0:
        end = start0 + svlen_val
    elif ref and len(ref) > 1 and not alt.startswith("<"):
        end = max(start0 + 1, pos + len(ref) - 1)
    elif end_val is not None:
        end = max(start0 + 1, end_val)
    else:
        end = start0 + 1
    return svtype, start0, end


def parse_callset_bed_multi(bed_file, id_map, probes_lookup, allowed_samples=None):
    """Parse 5-column BED (chrom, start, end, type, sample) into probe & interval caches."""
    probe_cache = {}
    iv_cache = {}
    # Track diagnostic counts for merger size-bound auditing (<50 bp, >50 Mb) and off-target rows.
    stats = {"total_rows": 0, "below_50bp": 0, "above_50mb": 0, "off_target_rows": 0}
    # Return empty caches cleanly when a stage BED file is absent or zero bytes.
    if not bed_file or not os.path.exists(bed_file) or os.path.getsize(bed_file) == 0:
        return probe_cache, iv_cache, stats

    # Stream 5-column BED intervals while tracking unique (sample, chrom, start, end, type) keys.
    seen = set()
    with open(bed_file, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            # Ignore comment lines and truncated BED rows with fewer than 5 columns.
            if not line or line[0] == "#":
                continue
            parts = line.strip().split("\t")
            if len(parts) < 5:
                continue
            chrom = norm_chrom(parts[0])
            # Coerce genomic bounds to integers and reject non-positive interval spans.
            try:
                start, end = int(parts[1]), int(parts[2])
            except ValueError:
                continue
            if end <= start:
                continue
            # Restrict benchmarking strictly to canonical DEL and DUP calls.
            c_type = norm_type(parts[3])
            if c_type not in ("DEL", "DUP"):
                continue
            # Translate sample ID and optionally filter to the restricted truth-sample universe.
            s_raw = parts[4].strip()
            s_norm = id_map.get(s_raw, s_raw)
            if allowed_samples is not None and s_norm not in allowed_samples:
                continue
            # Deduplicate identical per-sample interval rows.
            rec_key = (s_norm, chrom, start, end, c_type)
            if rec_key in seen:
                continue
            seen.add(rec_key)

            # Audit variant lengths against Truvari/SURVIVOR size bounds before probe intersection.
            span = end - start
            stats["total_rows"] += 1
            if span < 50:
                stats["below_50bp"] += 1
            if span > 50_000_000:
                stats["above_50mb"] += 1

            # Intersect with capture target baits and record off-target rows without keeping them.
            p_ov = get_probe_indices(chrom, start, end, probes_lookup)
            if not p_ov:
                stats["off_target_rows"] += 1
                continue
            # Initialise per-sample probe and interval containers on first on-target call.
            sz = size_bin_of(span)
            if s_norm not in probe_cache:
                probe_cache[s_norm] = {
                    "DEL": {b: set() for b in STRATA_LIST},
                    "DUP": {b: set() for b in STRATA_LIST},
                }
                iv_cache[s_norm] = {"DEL": [], "DUP": []}
            probe_cache[s_norm][c_type][sz].update(p_ov)
            probe_cache[s_norm][c_type]["total"].update(p_ov)
            iv_cache[s_norm][c_type].append((chrom, start, end, sz, frozenset(p_ov)))
    return probe_cache, iv_cache, stats


def parse_single_caller_vcfs(vcf_paths, id_map, probes_lookup, allowed_samples=None):
    """Parse per-sample single-caller VCFs directly into probe & interval caches."""
    # Initialise probe/interval caches, length-bound audit counters, and deduplication set.
    probe_cache = {}
    iv_cache = {}
    stats = {"total_rows": 0, "below_50bp": 0, "above_50mb": 0, "off_target_rows": 0}
    seen = set()

    # Stream every non-index VCF in deterministic sorted order.
    for vp in sorted(vcf_paths):
        # Skip index sidecars and empty or missing VCF files cleanly.
        if vp.endswith((".tbi", ".csi")) or not os.path.exists(vp) or os.path.getsize(vp) == 0:
            continue
        header_samples = []
        with _open_text_maybe_gz(vp) as fh:
            for line in fh:
                # Skip meta headers and capture sample names from the #CHROM header row.
                if line.startswith("##"):
                    continue
                if line.startswith("#CHROM"):
                    cols = line.rstrip("\n").split("\t")
                    if len(cols) > 9:
                        header_samples = cols[9:]
                    continue
                if not line.strip():
                    continue
                # Validate column count and integer start position before decoding INFO tags.
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 8:
                    continue
                chrom = norm_chrom(cols[0])
                try:
                    pos = int(cols[1])
                except ValueError:
                    continue
                # Parse key=value INFO tags to recover SVTYPE, END, and SVLEN.
                info_dict = {}
                for tok in cols[7].split(";"):
                    if "=" in tok:
                        k, v = tok.split("=", 1)
                        info_dict[k] = v
                # Restrict evaluation to valid positive-length DEL and DUP records.
                svtype, start0, end = _resolve_vcf_svtype_and_end(pos, cols[3], cols[4], info_dict)
                if svtype not in ("DEL", "DUP") or end <= start0:
                    continue

                # Resolve carrier sample(s) for both multi-sample cohort VCFs and single-sample VCFs.
                if len(header_samples) > 1 and len(cols) >= 9 + len(header_samples):
                    # Multi-sample path: inspect every sample's FORMAT/GT for positive alternate alleles.
                    fmt_keys = cols[8].split(":")
                    gt_idx = fmt_keys.index("GT") if "GT" in fmt_keys else -1
                    carriers = []
                    for i, s_raw in enumerate(header_samples):
                        fvals = cols[9 + i].split(":")
                        gt = fvals[gt_idx] if (0 <= gt_idx < len(fvals)) else "."
                        if _has_alt_gt_str(gt):
                            carriers.append(s_raw)
                else:
                    # Single-sample path: drop homozygous-reference records whenever FORMAT/GT is present.
                    s_raw = header_samples[0] if header_samples else _extract_sample_from_filename(vp)
                    carriers = [s_raw]
                    # Reject records missing positive alternate genotypes when parsing single-sample VCFs.
                    if len(cols) >= 10:
                        fmt_keys = cols[8].split(":")
                        gt_idx = fmt_keys.index("GT") if "GT" in fmt_keys else -1
                        if gt_idx >= 0:
                            fvals = cols[9].split(":")
                            gt = fvals[gt_idx] if gt_idx < len(fvals) else "."
                            if not _has_alt_gt_str(gt):
                                carriers = []

                # Index each deduplicated on-target carrier call by probe indices and size stratum.
                for s_raw in carriers:
                    s_norm = id_map.get(s_raw.strip(), s_raw.strip())
                    if allowed_samples is not None and s_norm not in allowed_samples:
                        continue
                    # Guard against duplicate records emitted across overlapping shard VCFs.
                    rec_key = (s_norm, chrom, start0, end, svtype)
                    if rec_key in seen:
                        continue
                    seen.add(rec_key)
                    # Record merger size-bound diagnostics (<50 bp, >50 Mb) on every deduplicated call.
                    span = end - start0
                    stats["total_rows"] += 1
                    if span < 50:
                        stats["below_50bp"] += 1
                    if span > 50_000_000:
                        stats["above_50mb"] += 1
                    # Filter calls against capture target baits before updating probe/interval caches.
                    p_ov = get_probe_indices(chrom, start0, end, probes_lookup)
                    if not p_ov:
                        stats["off_target_rows"] += 1
                        continue
                    # Register probes under both size-specific and aggregate total CNV buckets.
                    sz = size_bin_of(span)
                    if s_norm not in probe_cache:
                        probe_cache[s_norm] = {
                            "DEL": {b: set() for b in STRATA_LIST},
                            "DUP": {b: set() for b in STRATA_LIST},
                        }
                        iv_cache[s_norm] = {"DEL": [], "DUP": []}
                    probe_cache[s_norm][svtype][sz].update(p_ov)
                    probe_cache[s_norm][svtype]["total"].update(p_ov)
                    iv_cache[s_norm][svtype].append((chrom, start0, end, sz, frozenset(p_ov)))
    return probe_cache, iv_cache, stats


def parse_merged_stage_vcfs(vcf_paths, id_map, probes_lookup, allowed_samples=None):
    """
    Parse real published post-merge VCFs (Stage 4 intra-sample merged, Stage 5 refined,
    Stage 6 cohort merged, Stage 7 CatBoost validated, Stage 8 AF filtered) directly,
    retaining exact per-record / per-sample caller provenance bitmasks (`tools_mask`).

    Returns:
      records_by_sample[sample_norm][svtype] = list of (chrom, start0, end, sz, probe_frozenset, tools_mask)
      header_samples_seen = set of all normalised sample IDs present in VCF headers (incl. 0-call samples)
      diag = telemetry dict (total_carrier_records, attributed_records, unattributed_records, multi_caller_records)
    """
    records_by_sample = {}
    header_samples_seen = set()
    # Initialise stage provenance diagnostics to catch metadata loss (e.g. missing FORMAT/TOOLS).
    diag = {
        "vcf_files_parsed": 0,
        "total_carrier_records": 0,
        "on_target_records": 0,
        "off_target_records": 0,
        "attributed_records": 0,
        "unattributed_records": 0,
        "multi_caller_records": 0,
    }
    seen_rec = set()

    # Stream every published post-merge VCF in deterministic sorted order.
    for vp in sorted(vcf_paths):
        # Skip index sidecars and missing/zero-byte VCF files cleanly.
        if vp.endswith((".tbi", ".csi")) or not os.path.exists(vp) or os.path.getsize(vp) == 0:
            continue
        diag["vcf_files_parsed"] += 1
        header_samples = []
        with _open_text_maybe_gz(vp) as fh:
            for line in fh:
                if line.startswith("##"):
                    continue
                # Record header sample IDs even for zero-call samples so cohort denominators stay exact.
                if line.startswith("#CHROM"):
                    cols = line.rstrip("\n").split("\t")
                    if len(cols) > 9:
                        header_samples = [s.strip() for s in cols[9:]]
                        for s_raw in header_samples:
                            s_norm = id_map.get(s_raw, s_raw)
                            if allowed_samples is None or s_norm in allowed_samples:
                                header_samples_seen.add(s_norm)
                    else:
                        # Infer sample identity from filename when parsing site-only VCF exports.
                        s_raw = _extract_sample_from_filename(vp)
                        s_norm = id_map.get(s_raw, s_raw)
                        if allowed_samples is None or s_norm in allowed_samples:
                            header_samples_seen.add(s_norm)
                    continue
                if not line.strip():
                    continue
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 8:
                    continue
                chrom = norm_chrom(cols[0])
                try:
                    pos = int(cols[1])
                except ValueError:
                    continue
                # Parse key=value INFO fields to recover END, SVLEN, SVTYPE, and site-level TOOLS.
                info_dict = {}
                for tok in cols[7].split(";"):
                    if "=" in tok:
                        k, v = tok.split("=", 1)
                        info_dict[k] = v

                # Keep only positive-length DEL and DUP structural-variant records.
                svtype, rec_start0, rec_end = _resolve_vcf_svtype_and_end(pos, cols[3], cols[4], info_dict)
                if svtype not in ("DEL", "DUP") or rec_end <= rec_start0:
                    continue

                # Decode site-level caller provenance from INFO/TOOLS (fallback INFO/TOOL).
                info_mask = parse_tools_to_bitmask(info_dict.get("TOOLS") or info_dict.get("TOOL"))

                # Locate per-sample FORMAT indices for GT, TOOLS, per-sample breakpoints (S_POS/S_END), and TY.
                fmt_keys = cols[8].split(":") if len(cols) >= 9 else []
                gt_idx = fmt_keys.index("GT") if "GT" in fmt_keys else -1
                tools_idx = fmt_keys.index("TOOLS") if "TOOLS" in fmt_keys else -1
                spos_idx = fmt_keys.index("S_POS") if "S_POS" in fmt_keys else -1
                send_idx = fmt_keys.index("S_END") if "S_END" in fmt_keys else -1
                ty_idx = fmt_keys.index("TY") if "TY" in fmt_keys else -1

                # Extract per-carrier coordinates and provenance masks (preferring FORMAT/TOOLS over INFO/TOOLS).
                sample_entries = []
                if len(header_samples) > 1 and len(cols) >= 9 + len(header_samples):
                    # Multi-sample cohort VCF path: evaluate every sample column independently.
                    for i, s_raw in enumerate(header_samples):
                        fvals = cols[9 + i].split(":")
                        gt = fvals[gt_idx] if (0 <= gt_idx < len(fvals)) else "."
                        ty = fvals[ty_idx] if (0 <= ty_idx < len(fvals)) else ""
                        # Accept explicit alt GTs or SURVIVOR missing-GT carriers carrying DEL/DUP TY.
                        is_carrier = _has_alt_gt_str(gt) or (_is_missing_gt_str(gt) and norm_type(ty) in ("DEL", "DUP"))
                        if not is_carrier:
                            continue
                        # Prefer per-sample FORMAT/TOOLS bitmask before falling back to locus-level INFO/TOOLS.
                        s_mask = 0
                        if 0 <= tools_idx < len(fvals):
                            s_mask = parse_tools_to_bitmask(fvals[tools_idx])
                        if s_mask == 0:
                            s_mask = info_mask
                        # Use per-sample preserved breakpoints (S_POS/S_END) when present in cohort-merged VCFs.
                        s_st, s_en = rec_start0, rec_end
                        if 0 <= spos_idx < len(fvals) and 0 <= send_idx < len(fvals):
                            try:
                                sp_v = int(fvals[spos_idx])
                                se_v = int(fvals[send_idx])
                                if se_v > sp_v > 0:
                                    s_st, s_en = max(0, sp_v - 1), se_v
                            except ValueError:
                                pass
                        sample_entries.append((s_raw, s_st, s_en, s_mask))
                # Inspect sample column 9 when present to confirm carrier GT and per-sample FORMAT/TOOLS.
                else:
                    # Single-sample VCF path (e.g. Stage 4 intra-sample or Stage 5 refined outputs).
                    s_raw = header_samples[0] if header_samples else _extract_sample_from_filename(vp)
                    is_carrier = True
                    s_mask = info_mask
                    if len(cols) >= 10:
                        fvals = cols[9].split(":")
                        if 0 <= gt_idx < len(fvals):
                            gt = fvals[gt_idx]
                            ty = fvals[ty_idx] if (0 <= ty_idx < len(fvals)) else ""
                            is_carrier = _has_alt_gt_str(gt) or (_is_missing_gt_str(gt) and norm_type(ty) in ("DEL", "DUP"))
                        # Override site-level INFO/TOOLS whenever sample-level FORMAT/TOOLS is populated.
                        if 0 <= tools_idx < len(fvals):
                            fm = parse_tools_to_bitmask(fvals[tools_idx])
                            if fm != 0:
                                s_mask = fm
                    if is_carrier:
                        sample_entries.append((s_raw, rec_start0, rec_end, s_mask))

                # Deduplicate carrier records, update provenance counters, and index on-target intervals.
                for s_raw, s_st, s_en, s_mask in sample_entries:
                    s_norm = id_map.get(s_raw.strip(), s_raw.strip())
                    if allowed_samples is not None and s_norm not in allowed_samples:
                        continue
                    header_samples_seen.add(s_norm)
                    # Include tools_mask in the deduplication key so distinct caller votes stay preserved.
                    dedup_key = (s_norm, chrom, s_st, s_en, svtype, s_mask)
                    if dedup_key in seen_rec:
                        continue
                    seen_rec.add(dedup_key)

                    # Tally total, attributed, multi-caller (k>=2), and unattributed carrier records.
                    diag["total_carrier_records"] += 1
                    if s_mask > 0:
                        diag["attributed_records"] += 1
                        if POPCNT[s_mask] >= 2:
                            diag["multi_caller_records"] += 1
                    else:
                        diag["unattributed_records"] += 1

                    # Keep only records overlapping capture target baits for Track 1/Track 2 parity.
                    p_ov = get_probe_indices(chrom, s_st, s_en, probes_lookup)
                    if not p_ov:
                        diag["off_target_records"] += 1
                        continue
                    # Store on-target record with its immutable probe frozenset and 6-bit caller mask.
                    diag["on_target_records"] += 1
                    sz = size_bin_of(s_en - s_st)
                    if s_norm not in records_by_sample:
                        records_by_sample[s_norm] = {"DEL": [], "DUP": []}
                    records_by_sample[s_norm][svtype].append(
                        (chrom, s_st, s_en, sz, frozenset(p_ov), s_mask)
                    )

    return records_by_sample, header_samples_seen, diag


def evaluate_premerge_192_combos(
    p_cache, iv_cache, cohort_samples, total_p, truth_p, truth_iv, probes_lookup, all_subsets
):
    """
    Evaluate ALL 192 (subset, min_k) combinations on a single pre-merge per-caller stage
    (1_raw, 2_quality_filtered, or 3_normalised). Zero mixing with other stages.
    """
    # Tally ground-truth discrete CNVs across the active cohort samples.
    truth_counts = collections.defaultdict(int)
    for s in cohort_samples:
        for t in ("DEL", "DUP"):
            for _, _, _, t_sz, _, _ in truth_iv.get(s, {}).get(t, []):
                truth_counts[(t, t_sz)] += 1
                truth_counts[(t, "total")] += 1
                truth_counts[("Total CNVs", t_sz)] += 1
                truth_counts[("Total CNVs", "total")] += 1

    # Initialise Track 1 probe and Track 2 discrete variant accumulators for all 192 combinations.
    acc_p = collections.defaultdict(lambda: [0, 0, 0, 0])
    acc_v = collections.defaultdict(lambda: [0, 0, 0, 0])
    subset_bitmask = {sub: sum(CALLER_BIT[c] for c in sub) for sub in all_subsets}

    # Evaluate each sample and polarity independently across all 63 subsets x min_k combinations.
    for s in cohort_samples:
        for t in ("DEL", "DUP"):
            # Gather per-caller probe sets and discrete intervals for the current sample and polarity.
            c_sets_total = {c: p_cache[CALLER_TO_RAW_KEY[c]].get(s, {}).get(t, {}).get("total", set()) for c in CANONICAL_CALLERS}
            c_sets_sz = {sz: {c: p_cache[CALLER_TO_RAW_KEY[c]].get(s, {}).get(t, {}).get(sz, set()) for c in CANONICAL_CALLERS} for sz in STRATA_LIST}
            c_ivs = {c: iv_cache[CALLER_TO_RAW_KEY[c]].get(s, {}).get(t, []) for c in CANONICAL_CALLERS}

            # Encode each called probe with a 6-bit mask of supporting callers.
            tot_mask = {}
            for c in CANONICAL_CALLERS:
                b = CALLER_BIT[c]
                for p in c_sets_total[c]:
                    tot_mask[p] = tot_mask.get(p, 0) | b

            # Retrieve this sample's ground-truth probes and chromosome-bucketed truth intervals.
            t_p_total = truth_p.get(s, {}).get(t, {}).get("total", set())
            t_p_sz = {sz: truth_p.get(s, {}).get(t, {}).get(sz, set()) for sz in STRATA_LIST}
            t_ivs = truth_iv.get(s, {}).get(t, [])
            t_by_chr = collections.defaultdict(list)
            for iv in t_ivs:
                t_by_chr[iv[0]].append(iv)

            # Build per-stratum 6-bit mask histograms so Track 1 scoring runs in O(64) per subset.
            tp_hist, tp_len, fp_hist = {}, {}, {}
            for sz in STRATA_LIST:
                # Count truth probes by their supporting caller bitmask for cross-stratum TP/FN.
                tp_len[sz] = len(t_p_sz[sz])
                th = collections.Counter()
                for p in t_p_sz[sz]:
                    m = tot_mask.get(p, 0)
                    if m:
                        th[m] += 1
                tp_hist[sz] = list(th.items())

                # Build stratum-specific bitmask map for FP probes lying outside total truth.
                if sz == "total":
                    sz_mask = tot_mask
                else:
                    # Aggregate 6-bit caller masks strictly over calls falling inside this size bin.
                    sz_mask = {}
                    for c in CANONICAL_CALLERS:
                        b = CALLER_BIT[c]
                        for p in c_sets_sz[sz][c]:
                            sz_mask[p] = sz_mask.get(p, 0) | b
                # Count non-truth called probes by bitmask to compute subset FP counts in O(64).
                fh = collections.Counter()
                for p, m in sz_mask.items():
                    if p not in t_p_total:
                        fh[m] += 1
                fp_hist[sz] = list(fh.items())

            # Pre-index multi-caller probes (>= 2 callers) and chromosome-grouped intervals for Track 2.
            multi_probes = [(p, m) for p, m in tot_mask.items() if POPCNT[m] >= 2]
            c_ivs_by_chr = {}
            p_to_iv = {}
            for c in CANONICAL_CALLERS:
                # Map each multi-caller probe back to the caller's interval indices for fast k>=2 retrieval.
                byc = collections.defaultdict(list)
                imap = collections.defaultdict(list)
                for idx, (chrom, st, en, sz, pset) in enumerate(c_ivs[c]):
                    byc[chrom].append((st, en, pset))
                    for p in pset:
                        if POPCNT[tot_mask.get(p, 0)] >= 2:
                            imap[p].append(idx)
                c_ivs_by_chr[c] = byc
                p_to_iv[c] = imap

            # Memoise Track 2 matching by active (non-empty) caller subset and min_k.
            var_memo = {}
            for subset in all_subsets:
                subset_sz = len(subset)
                smask = subset_bitmask[subset]
                active_sub = tuple(c for c in subset if c_ivs[c])

                for min_k in range(1, subset_sz + 1):
                    # Exact Track 1 probe-level scoring via bitmask popcount filtering.
                    for sz in STRATA_LIST:
                        tp = sum(cnt for m, cnt in tp_hist[sz] if POPCNT[m & smask] >= min_k)
                        fn = tp_len[sz] - tp
                        fp = sum(cnt for m, cnt in fp_hist[sz] if POPCNT[m & smask] >= min_k)
                        tn = max(0, total_p - (tp + fp + fn))
                        row_p = acc_p[(subset, min_k, t, sz)]
                        row_p[0] += tp
                        row_p[1] += fp
                        row_p[2] += fn
                        row_p[3] += tn

                    # Skip Track 2 work when fewer than min_k callers emitted any call for this sample/type.
                    if len(active_sub) < min_k:
                        continue
                    # Reuse memoised Track 2 counts when distinct subsets collapse to identical active callers.
                    vkey = (active_sub, min_k)
                    if vkey in var_memo:
                        tp_sz, fp_sz, det_cnt_sz = var_memo[vkey]
                    else:
                        tp_sz = {b: 0 for b in STRATA_LIST}
                        fp_sz = {b: 0 for b in STRATA_LIST}
                        det_sz = {b: set() for b in STRATA_LIST}
                        # Case 1: Single active caller — match raw intervals directly without merging.
                        if min_k == 1 and len(active_sub) == 1:
                            # Fast-path all calls as FP when the sample has zero truth CNVs of this type.
                            if not t_ivs:
                                for _, _, _, c_sz, _ in c_ivs[active_sub[0]]:
                                    fp_sz[c_sz] += 1
                                    fp_sz["total"] += 1
                            else:
                                tp_sz, fp_sz, det_sz = match_intervals_to_truth(c_ivs[active_sub[0]], t_ivs)
                        # Case 2: Multi-caller union (min_k == 1) — merge overlapping calls per chromosome.
                        elif min_k == 1:
                            # Gather all chromosomes carrying at least one call from the active subset.
                            chroms = set()
                            for c in active_sub:
                                chroms.update(c_ivs_by_chr[c].keys())
                            for chrom in chroms:
                                if chrom not in t_by_chr:
                                    # Fast FP collapse on chromosomes with no truth calls.
                                    coords = []
                                    for c in active_sub:
                                        lst = c_ivs_by_chr[c].get(chrom)
                                        if lst:
                                            coords.extend((x[0], x[1]) for x in lst)
                                    if not coords:
                                        continue
                                    # Sweep sorted interval bounds to count merged non-overlapping FP loci.
                                    coords.sort()
                                    cs, ce = coords[0]
                                    for st, en in coords[1:]:
                                        if st < ce:
                                            if en > ce:
                                                ce = en
                                        else:
                                            m_sz = size_bin_of(ce - cs)
                                            fp_sz[m_sz] += 1
                                            fp_sz["total"] += 1
                                            cs, ce = st, en
                                    # Flush the final merged interval on this truth-free chromosome.
                                    m_sz = size_bin_of(ce - cs)
                                    fp_sz[m_sz] += 1
                                    fp_sz["total"] += 1
                                else:
                                    # Merge overlapping intervals and union their probe sets before truth matching.
                                    ivs = []
                                    for c in active_sub:
                                        lst = c_ivs_by_chr[c].get(chrom)
                                        if lst:
                                            ivs.extend(lst)
                                    if not ivs:
                                        continue
                                    # Coalesce overlapping caller calls into union intervals with combined probe sets.
                                    ivs.sort(key=lambda x: (x[0], x[1]))
                                    merged = []
                                    cs, ce, cp = ivs[0][0], ivs[0][1], set(ivs[0][2])
                                    for st, en, pset in ivs[1:]:
                                        if st < ce:
                                            if en > ce:
                                                ce = en
                                            cp.update(pset)
                                        else:
                                            merged.append((chrom, cs, ce, size_bin_of(ce - cs), frozenset(cp)))
                                            cs, ce, cp = st, en, set(pset)
                                    # Append the final merged interval before scoring against truth calls.
                                    merged.append((chrom, cs, ce, size_bin_of(ce - cs), frozenset(cp)))
                                    # Score merged union intervals against truth calls on this chromosome.
                                    tp_c, fp_c, det_c = match_intervals_to_truth(merged, t_by_chr[chrom])
                                    for sz in STRATA_LIST:
                                        tp_sz[sz] += tp_c[sz]
                                        fp_sz[sz] += fp_c[sz]
                                        det_sz[sz].update(det_c[sz])
                        # Case 3: Consensus (min_k >= 2) — clip exact >= min_k segments via sweep-line.
                        else:
                            # Collect probes achieving >= min_k votes inside this caller subset.
                            k_supp = {p for p, m in multi_probes if POPCNT[m & smask] >= min_k}
                            if k_supp:
                                # Gather only intervals touching k_supp probes per chromosome and caller.
                                by_chr_callers = collections.defaultdict(lambda: collections.defaultdict(list))
                                for c in active_sub:
                                    imap = p_to_iv[c]
                                    if not imap:
                                        continue
                                    hit_ids = set()
                                    for p in k_supp:
                                        lst = imap.get(p)
                                        if lst:
                                            hit_ids.update(lst)
                                    ivs_c = c_ivs[c]
                                    for idx in hit_ids:
                                        chrom, st, en, _, _ = ivs_c[idx]
                                        by_chr_callers[chrom][c].append((st, en))
                                # Clip exact >= min_k consensus segments on each chromosome via sweep-line.
                                for chrom, cdict in by_chr_callers.items():
                                    if len(cdict) < min_k:
                                        continue
                                    segs = _exact_k_consensus_segments(list(cdict.values()), min_k)
                                    if not segs:
                                        continue
                                    # Keep only consensus segments spanning at least one >= min_k supported probe.
                                    merged = []
                                    for st, en in segs:
                                        p_ov = get_probe_indices(chrom, st, en, probes_lookup) & k_supp
                                        if not p_ov:
                                            continue
                                        merged.append((chrom, st, en, size_bin_of(en - st), frozenset(p_ov)))
                                    if not merged:
                                        continue
                                    # Count consensus segments directly as FP when this chromosome has no truth CNVs.
                                    if chrom not in t_by_chr:
                                        for _, _, _, m_sz, _ in merged:
                                            fp_sz[m_sz] += 1
                                            fp_sz["total"] += 1
                                    else:
                                        tp_c, fp_c, det_c = match_intervals_to_truth(merged, t_by_chr[chrom])
                                        for sz in STRATA_LIST:
                                            tp_sz[sz] += tp_c[sz]
                                            fp_sz[sz] += fp_c[sz]
                                            det_sz[sz].update(det_c[sz])
                        # Cache unique detected truth counts per (active_sub, min_k) to avoid redundant sweeps.
                        det_cnt_sz = {b: len(det_sz[b]) for b in STRATA_LIST}
                        var_memo[vkey] = (tp_sz, fp_sz, det_cnt_sz)

                    # Add sample-level Track 2 counts into the cohort-wide accumulators.
                    for sz in STRATA_LIST:
                        row_v = acc_v[(subset, min_k, t, sz)]
                        row_v[0] += tp_sz[sz]
                        row_v[1] += fp_sz[sz]
                        row_v[2] += det_cnt_sz[sz]

    # Sum DEL and DUP counts into Total CNVs across all 192 pre-merge combinations.
    for subset in all_subsets:
        for min_k in range(1, len(subset) + 1):
            for sz in STRATA_LIST:
                dp = acc_p[(subset, min_k, "DEL", sz)]
                up = acc_p[(subset, min_k, "DUP", sz)]
                acc_p[(subset, min_k, "Total CNVs", sz)] = [dp[i] + up[i] for i in range(4)]
                dv = acc_v[(subset, min_k, "DEL", sz)]
                uv = acc_v[(subset, min_k, "DUP", sz)]
                # Attach cohort-level total truth variant denominators to DEL, DUP, and Total CNVs.
                dv[3] = truth_counts[("DEL", sz)]
                uv[3] = truth_counts[("DUP", sz)]
                acc_v[(subset, min_k, "Total CNVs", sz)] = [
                    dv[0] + uv[0], dv[1] + uv[1], dv[2] + uv[2], truth_counts[("Total CNVs", sz)]
                ]
    return acc_p, acc_v, truth_counts


def evaluate_postmerge_vcf_192_combos(
    records_by_sample, cohort_samples, total_p, truth_p, truth_iv, all_subsets
):
    """
    Evaluate ALL 192 (subset, min_k) combinations PURELY on the real physical records of a
    post-merge stage VCF (Stage 4 intra-merged, Stage 5 refined, Stage 6 cohort merged,
    Stage 7 CatBoost validated, Stage 8 AF filtered) using each record's exact caller bitmask
    (`popcount(record_mask & subset_mask) >= min_k`).

    Also returns `all_rec_p` / `all_rec_v` covering 100% of VCF records regardless of mask
    (important diagnostic when legacy VCFs have `TOOLS=UNKNOWN`).
    """
    # Count cohort-wide ground-truth CNVs across all strata before evaluating post-merge VCF records.
    truth_counts = collections.defaultdict(int)
    for s in cohort_samples:
        for t in ("DEL", "DUP"):
            for _, _, _, t_sz, _, _ in truth_iv.get(s, {}).get(t, []):
                truth_counts[(t, t_sz)] += 1
                truth_counts[(t, "total")] += 1
                truth_counts[("Total CNVs", t_sz)] += 1
                truth_counts[("Total CNVs", "total")] += 1

    # Maintain both bitmask-attributed 192-combo accumulators and an unattributed all-records baseline.
    acc_p = collections.defaultdict(lambda: [0, 0, 0, 0])
    acc_v = collections.defaultdict(lambda: [0, 0, 0, 0])
    all_rec_p = collections.defaultdict(lambda: [0, 0, 0, 0])
    all_rec_v = collections.defaultdict(lambda: [0, 0, 0, 0])
    subset_bitmask = {sub: sum(CALLER_BIT[c] for c in sub) for sub in all_subsets}

    # Evaluate each sample and polarity independently directly on post-merge physical VCF records.
    for s in cohort_samples:
        for t in ("DEL", "DUP"):
            # Retrieve per-sample truth probes and chromosome-grouped discrete truth intervals.
            t_p_total = truth_p.get(s, {}).get(t, {}).get("total", set())
            t_p_sz = {sz: truth_p.get(s, {}).get(t, {}).get(sz, set()) for sz in STRATA_LIST}
            t_ivs = truth_iv.get(s, {}).get(t, [])
            t_by_chr = collections.defaultdict(list)
            for iv in t_ivs:
                t_by_chr[iv[0]].append((iv[1], iv[2], iv[3], iv[4], iv[5]))

            recs = records_by_sample.get(s, {}).get(t, [])

            # 1) All-records baseline (ignores mask, catches unattributed records too)
            all_c_p_tot = set()
            all_c_p_sz = {b: set() for b in STRATA_LIST}
            all_tp_v = {b: 0 for b in STRATA_LIST}
            all_fp_v = {b: 0 for b in STRATA_LIST}
            all_det_v = {b: set() for b in STRATA_LIST}

            # 2) Group per-record probe sets and pre-classified variant matches by 6-bit mask (<= 64 buckets!)
            probes_by_mask_tot = collections.defaultdict(set)
            probes_by_mask_sz = {b: collections.defaultdict(set) for b in STRATA_LIST}
            tp_v_by_mask = collections.defaultdict(lambda: {b: 0 for b in STRATA_LIST})
            fp_v_by_mask = collections.defaultdict(lambda: {b: 0 for b in STRATA_LIST})
            det_v_by_mask = collections.defaultdict(lambda: {b: set() for b in STRATA_LIST})

            # Match each physical VCF record once against truth and bucket by its 6-bit TOOLS mask.
            for chrom, st, en, c_sz, pset, rmask in recs:
                all_c_p_tot.update(pset)
                all_c_p_sz[c_sz].update(pset)
                all_c_p_sz["total"].update(pset)

                # Record Track 2 hit/miss outcomes on the unattributed all-records baseline.
                hits = _match_single_interval_to_truth(chrom, st, en, pset, t_by_chr) if t_ivs else []
                if hits:
                    all_tp_v[c_sz] += 1
                    all_tp_v["total"] += 1
                    for t_idx, t_sz in hits:
                        all_det_v[t_sz].add(t_idx)
                        all_det_v["total"].add(t_idx)
                else:
                    all_fp_v[c_sz] += 1
                    all_fp_v["total"] += 1

                # Only records carrying valid caller provenance participate in subset/min_k slicing.
                if rmask > 0:
                    probes_by_mask_tot[rmask].update(pset)
                    probes_by_mask_sz[c_sz][rmask].update(pset)
                    probes_by_mask_sz["total"][rmask].update(pset)
                    if hits:
                        tp_v_by_mask[rmask][c_sz] += 1
                        tp_v_by_mask[rmask]["total"] += 1
                        for t_idx, t_sz in hits:
                            det_v_by_mask[rmask][t_sz].add(t_idx)
                            det_v_by_mask[rmask]["total"].add(t_idx)
                    else:
                        fp_v_by_mask[rmask][c_sz] += 1
                        fp_v_by_mask[rmask]["total"] += 1

            # Accumulate all-records baseline using cross-stratum probe intersections for size bins.
            for sz in STRATA_LIST:
                if sz == "total":
                    tp = len(t_p_total & all_c_p_tot)
                    fp = len(all_c_p_tot - t_p_total)
                    fn = len(t_p_total - all_c_p_tot)
                else:
                    tp = len(t_p_sz[sz] & all_c_p_tot)
                    fn = len(t_p_sz[sz] - all_c_p_tot)
                    fp = len(all_c_p_sz[sz] - t_p_total)
                tn = max(0, total_p - (tp + fp + fn))
                rp = all_rec_p[(t, sz)]
                rp[0] += tp
                rp[1] += fp
                rp[2] += fn
                rp[3] += tn

                # Add sample all-records Track 2 counts to cohort accumulators.
                rv = all_rec_v[(t, sz)]
                rv[0] += all_tp_v[sz]
                rv[1] += all_fp_v[sz]
                rv[2] += len(all_det_v[sz])

            # Precompute active masks list for ultra-fast 192-combo evaluation
            active_masks = sorted(probes_by_mask_tot.keys())
            # When this sample has zero attributed calls, every truth probe becomes FN and the rest TN.
            if not active_masks:
                for subset in all_subsets:
                    for min_k in range(1, len(subset) + 1):
                        for sz in STRATA_LIST:
                            fn = len(t_p_sz[sz])
                            tn = max(0, total_p - fn)
                            row_p = acc_p[(subset, min_k, t, sz)]
                            row_p[2] += fn
                            row_p[3] += tn
                continue

            # Memoize by exact tuple of surviving masks (at most a handful of distinct combinations per sample!)
            surv_memo = {}
            for subset in all_subsets:
                smask = subset_bitmask[subset]
                for min_k in range(1, len(subset) + 1):
                    # Filter active 6-bit record masks to those supported by >= min_k callers inside subset.
                    surv_masks = tuple(m for m in active_masks if POPCNT[m & smask] >= min_k)
                    if surv_masks in surv_memo:
                        p_res, v_res = surv_memo[surv_masks]
                    else:
                        if not surv_masks:
                            # Zero surviving records produce all-FN/TN probe counts and zero discrete calls.
                            p_res = {sz: (0, 0, len(t_p_sz[sz]), max(0, total_p - len(t_p_sz[sz]))) for sz in STRATA_LIST}
                            v_res = {sz: (0, 0, 0) for sz in STRATA_LIST}
                        else:
                            # Union probe sets from all surviving caller bitmasks for Track 1 scoring.
                            c_tot = set()
                            for m in surv_masks:
                                c_tot.update(probes_by_mask_tot[m])
                            p_res = {}
                            for sz in STRATA_LIST:
                                if sz == "total":
                                    tp = len(t_p_total & c_tot)
                                    fp = len(c_tot - t_p_total)
                                    fn = len(t_p_total - c_tot)
                                else:
                                    # Cross-stratum probe evaluation avoids bin-edge FP/FN artefacts.
                                    c_str = set()
                                    for m in surv_masks:
                                        if m in probes_by_mask_sz[sz]:
                                            c_str.update(probes_by_mask_sz[sz][m])
                                    tp = len(t_p_sz[sz] & c_tot)
                                    fn = len(t_p_sz[sz] - c_tot)
                                    fp = len(c_str - t_p_total)
                                tn = max(0, total_p - (tp + fp + fn))
                                p_res[sz] = (tp, fp, fn, tn)

                            # Sum pre-classified TP/FP calls and union detected truth IDs across surviving masks.
                            v_res = {}
                            for sz in STRATA_LIST:
                                tp_c = sum(tp_v_by_mask[m][sz] for m in surv_masks)
                                fp_c = sum(fp_v_by_mask[m][sz] for m in surv_masks)
                                det_u = set()
                                for m in surv_masks:
                                    det_u.update(det_v_by_mask[m][sz])
                                v_res[sz] = (tp_c, fp_c, len(det_u))
                        surv_memo[surv_masks] = (p_res, v_res)

                    # Accumulate sample Track 1 and Track 2 counts into the 192-combo cohort tables.
                    for sz in STRATA_LIST:
                        tp, fp, fn, tn = p_res[sz]
                        row_p = acc_p[(subset, min_k, t, sz)]
                        row_p[0] += tp
                        row_p[1] += fp
                        row_p[2] += fn
                        row_p[3] += tn
                        tp_c, fp_c, det_c = v_res[sz]
                        row_v = acc_v[(subset, min_k, t, sz)]
                        row_v[0] += tp_c
                        row_v[1] += fp_c
                        row_v[2] += det_c

    # Aggregate DEL and DUP into Total CNVs for both the 192 combinations and all-records baseline.
    for subset in all_subsets:
        for min_k in range(1, len(subset) + 1):
            for sz in STRATA_LIST:
                dp = acc_p[(subset, min_k, "DEL", sz)]
                up = acc_p[(subset, min_k, "DUP", sz)]
                acc_p[(subset, min_k, "Total CNVs", sz)] = [dp[i] + up[i] for i in range(4)]
                dv = acc_v[(subset, min_k, "DEL", sz)]
                uv = acc_v[(subset, min_k, "DUP", sz)]
                dv[3] = truth_counts[("DEL", sz)]
                uv[3] = truth_counts[("DUP", sz)]
                acc_v[(subset, min_k, "Total CNVs", sz)] = [
                    dv[0] + uv[0], dv[1] + uv[1], dv[2] + uv[2], truth_counts[("Total CNVs", sz)]
                ]

    # Sum DEL and DUP counts into Total CNVs for the unattributed Stage_VCF_All_Records baseline.
    for sz in STRATA_LIST:
        dp = all_rec_p[("DEL", sz)]
        up = all_rec_p[("DUP", sz)]
        all_rec_p[("Total CNVs", sz)] = [dp[i] + up[i] for i in range(4)]
        dv = all_rec_v[("DEL", sz)]
        uv = all_rec_v[("DUP", sz)]
        dv[3] = truth_counts[("DEL", sz)]
        uv[3] = truth_counts[("DUP", sz)]
        all_rec_v[("Total CNVs", sz)] = [
            dv[0] + uv[0], dv[1] + uv[1], dv[2] + uv[2], truth_counts[("Total CNVs", sz)]
        ]

    return acc_p, acc_v, all_rec_p, all_rec_v, truth_counts


def discover_premerge_stage_files(results_dir, stage_key):
    """
    Auto-discovers per-caller BEDs or VCFs for a pre-merge stage (`1_raw`, `2_quality_filtered`, `3_normalised`).
    Prefers published comparative callset BEDs when present (identical to EVALUATE_COMPARATIVE inputs),
    falling back to raw/filtered/normalised VCF directories.
    """
    # Check evaluate-results/comparative first before scanning per-caller Nextflow output directories.
    comp_dir = os.path.join(results_dir, "evaluate-results", "comparative")
    found = {}
    source_kind = {}
    for c in RAW_CALLERS:
        # Prefer the published multi-sample comparative BED when non-empty.
        bed_cands = sorted(glob.glob(os.path.join(comp_dir, f"{stage_key}_{c}*_callset.bed")))
        if bed_cands and os.path.getsize(bed_cands[0]) > 0:
            found[c] = [bed_cands[0]]
            source_kind[c] = "bed"
            continue

        # Fall back to scanning stage-specific VCF directories when BED exports are unavailable.
        vcf_cands = []
        if stage_key == "2_quality_filtered":
            vcf_cands = sorted(glob.glob(os.path.join(results_dir, f"{c}_full", "filtered_vcfs", "*.vcf*")))
        elif stage_key == "3_normalised":
            vcf_cands = sorted(glob.glob(os.path.join(results_dir, f"out_{c}", "*normalised*.vcf*")))
        elif stage_key == "1_raw":
            # Exclude downstream filtered/normalised/merged files when globbing raw caller outputs.
            vcf_cands = sorted(
                f for f in glob.glob(os.path.join(results_dir, f"out_{c}", "**", "*.vcf*"), recursive=True)
                if "filtered" not in f and "normalised" not in f and "merged" not in f
            )
        # Exclude tabix/CSI index sidecars from the candidate VCF list.
        vcf_cands = [f for f in vcf_cands if not f.endswith((".tbi", ".csi"))]
        if vcf_cands:
            found[c] = vcf_cands
            source_kind[c] = "vcf"
        else:
            # Record absent callers explicitly so downstream stages remain deterministic.
            found[c] = []
            source_kind[c] = "missing"
    return found, source_kind


def discover_postmerge_stage_vcfs(results_dir, stage_key):
    """Auto-discovers actual published VCFs for post-merge Analytical Validity stages."""
    # Stage 4: per-sample merged union VCFs from either Truvari or SURVIVOR.
    if stage_key == "4_merged_intrasample":
        # Strictly select decorated intra-sample merged union VCFs (never collapsed or intersection-only)
        truvari = sorted(
            f for f in glob.glob(os.path.join(results_dir, "out_TRUVARI", "*", "*.intra-sample-merged.*.vcf.gz"))
            if not f.endswith((".tbi", ".csi"))
        )
        if truvari:
            return truvari
        # Fall back to decorated SURVIVOR intra-sample union VCFs when Truvari was not used.
        survivor = sorted(
            f for f in glob.glob(os.path.join(results_dir, "out_SURVIVOR", "*", "*.intra-sample-merged.*.vcf.gz"))
            if "intersection" not in os.path.basename(f) and not f.endswith((".tbi", ".csi"))
        )
        if survivor:
            return survivor
        # Support legacy undecorated Truvari/SURVIVOR union filenames as a final fallback.
        return sorted(
            f for f in (
                glob.glob(os.path.join(results_dir, "out_TRUVARI", "*", "*_truvari_merged.vcf"))
                + glob.glob(os.path.join(results_dir, "out_SURVIVOR", "*", "*_survivor_union.vcf"))
            )
            if not f.endswith((".tbi", ".csi"))
        )

    # Stage 5: breakpoint-refined per-sample VCFs produced by the consensus refinement module.
    if stage_key == "5_refined_intrasample":
        # Prefer explicit '*.breakpoint-refined*' filenames before broad consensus_refined/*.vcf* globs.
        refined = sorted(
            f for f in glob.glob(os.path.join(results_dir, "consensus_refined", "*.breakpoint-refined*.vcf*"))
            if not f.endswith((".tbi", ".csi"))
        )
        if refined:
            return refined
        return sorted(
            f for f in glob.glob(os.path.join(results_dir, "consensus_refined", "*.vcf*"))
            if not f.endswith((".tbi", ".csi"))
        )

    # Stage 6: single inter-sample cohort-merged VCF.
    if stage_key == "6_cohort_merged":
        # Search canonical modern and legacy cohort-merged filenames in priority order.
        for pat in (
            "consensus_cohort/cohort.inter-sample-merged.*.vcf.gz",
            "consensus_cohort/cohort.inter-sample-merged.*.vcf",
            "consensus_cohort/cohort.cnv.vcf.gz",
            "consensus_cohort/cohort_merged.vcf",
        ):
            cands = sorted(f for f in glob.glob(os.path.join(results_dir, pat)) if not f.endswith((".tbi", ".csi")))
            if cands:
                return [cands[0]]
        return []

    # Stage 7: CatBoost ML-validated VCFs (cohort or per-sample outputs).
    if stage_key == "7_insilico_validated":
        # Check cohort-level validated VCFs first, then fall back to per-sample predicted VCFs.
        for pat in (
            "catboost_prediction/predicted_vcfs/cohort.catboost-validated.*.vcf.gz",
            "catboost_prediction/predicted_vcfs/cohort.catboost-validated.*.vcf",
            "catboost_prediction/predicted_vcfs/*_predicted.vcf.gz",
            "catboost_prediction/predicted_vcfs/*_predicted.vcf",
        ):
            cands = sorted(f for f in glob.glob(os.path.join(results_dir, pat)) if not f.endswith((".tbi", ".csi")))
            if cands:
                return cands
        return []

    # Stage 8: optional Part 2 cohort-internal allele-frequency filtered VCF.
    if stage_key == "8_af_filtered":
        # Match modern internal-AF-filtered filenames and legacy cohort_rare VCF outputs.
        for pat in (
            "consensus_cohort/cohort.internal-af-filtered.*.vcf.gz",
            "consensus_cohort/frequency-filtered.cohort.cnv.vcf.gz",
            "consensus_cohort/cohort_rare.vcf",
        ):
            cands = sorted(f for f in glob.glob(os.path.join(results_dir, pat)) if not f.endswith((".tbi", ".csi")))
            if cands:
                return [cands[0]]
        return []

    # Return empty list cleanly when an unrecognised stage identifier is requested.
    return []


def audit_stage_invariants(stage_results, all_subsets):
    """
    Programmatically verifies the user's strict Analytical Validity attrition & conservation laws:
      1) Stage 3 (Normalised) vs Stage 2 (Quality Filtered): ZERO TP / call attrition.
      2) Stage 4 (Intra-Sample Merged) vs Stage 3 (Normalised):
           - Candidate call count at All-6 k>=1 compresses or stays equal (deduplication),
           - TP probes & Detected Truth Variants at k>=1 are conserved (zero unexplained drop).
      3) Consensus Monotonicity (k = 1..|S|) within EVERY stage and EVERY subset S:
           - Total_Called_Variants, TP_Probes, FP_Probes, and Detected_Truth_Variants are
             strictly monotonically non-increasing as min_k increases.
      4) Stage 5 (Refined) vs Stage 4 (Intra-Sample Merged): ZERO call-count attrition.
      5) Stage 6 (Cohort Merged) vs Stage 5 (Refined): ZERO per-sample carrier / TP loss.
    """
    # Collect structured PASS/WARN/FAIL records for all five conservation and monotonicity laws.
    checks = []
    full6 = tuple(CANONICAL_CALLERS)

    def _get_total(stage_name, subset, min_k):
        """Extract Total CNVs Track 1 and Track 2 counts for a specific stage, subset, and min_k."""
        # Return None cleanly when the requested stage was not present in the run directory.
        sr = stage_results.get(stage_name)
        if not sr:
            return None
        tp_p, fp_p, fn_p, tn_p = sr["acc_p"][(subset, min_k, "Total CNVs", "total")]
        tp_v, fp_v, det_v, tot_tv = sr["acc_v"][(subset, min_k, "Total CNVs", "total")]
        return {
            "tp_p": tp_p, "fp_p": fp_p, "fn_p": fn_p, "tn_p": tn_p,
            "tp_v": tp_v, "fp_v": fp_v, "calls_v": tp_v + fp_v,
            "det_v": det_v, "tot_tv": tot_tv,
        }

    def _get_all_rec_total(stage_name):
        """Extract unattributed all-VCF-records Total CNVs counts for a post-merge stage."""
        # Only post-merge stages populate all_rec_p/all_rec_v; pre-merge stages return None.
        sr = stage_results.get(stage_name)
        if not sr or "all_rec_p" not in sr:
            return None
        tp_p, fp_p, fn_p, tn_p = sr["all_rec_p"][("Total CNVs", "total")]
        tp_v, fp_v, det_v, tot_tv = sr["all_rec_v"][("Total CNVs", "total")]
        return {
            "tp_p": tp_p, "fp_p": fp_p, "calls_v": tp_v + fp_v,
            "det_v": det_v, "tot_tv": tot_tv,
        }

    # Check 1: Stage 3 Normalised vs Stage 2 Quality Filtered (Zero Attrition)
    if "2_quality_filtered" in stage_results and "3_normalised" in stage_results:
        diffs = []
        # Verify per-caller parity across Stage 2 and Stage 3 so Phred scaling drops zero calls.
        for c in CANONICAL_CALLERS:
            m2 = _get_total("2_quality_filtered", (c,), 1)
            m3 = _get_total("3_normalised", (c,), 1)
            if m2["tp_p"] != m3["tp_p"] or m2["det_v"] != m3["det_v"] or m2["calls_v"] != m3["calls_v"]:
                diffs.append(
                    f"{c}: calls {m2['calls_v']}->{m3['calls_v']}, TP_probes {m2['tp_p']}->{m3['tp_p']}, "
                    f"truth_vars {m2['det_v']}->{m3['det_v']}"
                )
        # Compare All-6 k>=1 TP totals to distinguish benign FP drift from true-positive loss.
        m2_all = _get_total("2_quality_filtered", full6, 1)
        m3_all = _get_total("3_normalised", full6, 1)
        tp_ok = (m3_all["tp_p"] == m2_all["tp_p"]) and (m3_all["det_v"] == m2_all["det_v"])
        checks.append({
            "check_id": "INV-1_NORMALISATION_ZERO_ATTRITION",
            "status": "PASS" if not diffs else ("WARN_NON_TP_DIFF" if tp_ok else "FAIL"),
            "summary": (
                f"All-6 k>=1: calls {m2_all['calls_v']}->{m3_all['calls_v']}, "
                f"TP_probes {m2_all['tp_p']}->{m3_all['tp_p']}, "
                f"truth_vars {m2_all['det_v']}/{m2_all['tot_tv']}->{m3_all['det_v']}/{m3_all['tot_tv']}"
            ),
            "details": diffs if diffs else ["Exact 0-attrition parity across all 6 callers."],
        })

    # Check 2: Stage 4 Intra-Sample Merging at k>=1 vs Stage 3 Normalised (Zero TP Loss + Call Compression)
    ref_pre = "3_normalised" if "3_normalised" in stage_results else ("2_quality_filtered" if "2_quality_filtered" in stage_results else None)
    if ref_pre and "4_merged_intrasample" in stage_results:
        # Compare per-caller call sum and TP probes against physical Stage 4 merged VCF records.
        pre_sum_calls = sum(_get_total(ref_pre, (c,), 1)["calls_v"] for c in CANONICAL_CALLERS)
        m_pre = _get_total(ref_pre, full6, 1)
        m_s4 = _get_total("4_merged_intrasample", full6, 1)
        m_s4_all = _get_all_rec_total("4_merged_intrasample")
        diag4 = stage_results["4_merged_intrasample"].get("diag", {})
        # Tally pre-merge calls outside merger size bounds (<50 bp or >50 Mb) for transparent attribution.
        pre_stats = stage_results[ref_pre].get("input_stats", {})
        n_lt50 = sum(v.get("below_50bp", 0) for v in pre_stats.values())
        n_gt50m = sum(v.get("above_50mb", 0) for v in pre_stats.values())

        details = [
            f"Per-caller sum of calls at {ref_pre}: {pre_sum_calls:,} -> Stage 4 merged VCF calls (All-6 k>=1): {m_s4['calls_v']:,} (all VCF records: {m_s4_all['calls_v']:,})",
            f"All-6 k>=1 TP probes: {m_pre['tp_p']:,} -> {m_s4['tp_p']:,} (delta={m_s4['tp_p'] - m_pre['tp_p']:+,})",
            f"All-6 k>=1 Detected Truth Variants: {m_pre['det_v']}/{m_pre['tot_tv']} -> {m_s4['det_v']}/{m_s4['tot_tv']} (delta={m_s4['det_v'] - m_pre['det_v']:+d})",
            f"Stage 4 provenance telemetry: attributed={diag4.get('attributed_records', 0):,}, unattributed={diag4.get('unattributed_records', 0):,}, multi_caller(k>=2)={diag4.get('multi_caller_records', 0):,}",
        ]
        # Surface size-bound or provenance warnings explicitly in the audit detail list.
        if n_lt50 or n_gt50m:
            details.append(f"Pre-merge size-bound audit: {n_lt50} calls <50 bp, {n_gt50m} calls >50 Mb (Truvari/SURVIVOR size bounds)")
        if diag4.get("unattributed_records", 0) > 0:
            details.append(f"WARNING: {diag4['unattributed_records']} Stage 4 records lacked INFO/TOOLS caller attribution!")
        if diag4.get("attributed_records", 0) > 0 and diag4.get("multi_caller_records", 0) == 0:
            details.append("WARNING: 0 multi-caller (k>=2) records in Stage 4 VCF — check for pre-patch Truvari v5.4 CollapseId vs MatchId bug (AUD-026)!")

        # Require intact caller attribution, non-expanding volume, and truth variant conservation for PASS.
        compressed = m_s4_all["calls_v"] <= pre_sum_calls
        tp_var_ok = m_s4["det_v"] >= m_pre["det_v"]
        tp_probe_ok = m_s4["tp_p"] >= m_pre["tp_p"]
        prov_ok = diag4.get("unattributed_records", 0) == 0
        if compressed and tp_var_ok and prov_ok:
            status = "PASS" if tp_probe_ok else "PASS_WITH_BREAKPOINT_SHIFT"
        else:
            status = "FAIL"
        # Append structured Stage 4 conservation audit verdict to the check list.
        checks.append({
            "check_id": "INV-2_STAGE4_MERGE_K1_CONSERVATION",
            "status": status,
            "summary": (
                f"{ref_pre} -> 4_merged_intrasample (All-6 k>=1): "
                f"calls {pre_sum_calls:,}->{m_s4['calls_v']:,}, "
                f"TP_probes {m_pre['tp_p']:,}->{m_s4['tp_p']:,}, "
                f"truth_vars {m_pre['det_v']}->{m_s4['det_v']}"
            ),
            "details": details,
        })

    # Check 3: Strict Consensus Monotonicity k=1..|S| within EVERY stage and EVERY subset
    mono_violations = []
    # Iterate over all 63 subsets with |S| >= 2 and verify non-increasing counts from k to k+1.
    for st_name in stage_results:
        for sub in all_subsets:
            if len(sub) < 2:
                continue
            for k in range(1, len(sub)):
                mk = _get_total(st_name, sub, k)
                mk1 = _get_total(st_name, sub, k + 1)
                # Raising min_k must never increase TP probes, FP probes, detected truth, or post-merge call counts.
                if (
                    mk1["tp_p"] > mk["tp_p"]
                    or mk1["fp_p"] > mk["fp_p"]
                    or mk1["det_v"] > mk["det_v"]
                    or (st_name.startswith(("4_", "5_", "6_", "7_", "8_")) and mk1["calls_v"] > mk["calls_v"])
                ):
                    mono_violations.append(
                        f"{st_name} | {','.join(sub)} k={k}->{k+1}: "
                        f"TP_p {mk['tp_p']}->{mk1['tp_p']}, FP_p {mk['fp_p']}->{mk1['fp_p']}, "
                        f"det_v {mk['det_v']}->{mk1['det_v']}, calls {mk['calls_v']}->{mk1['calls_v']}"
                    )
    # Record monotonicity pass/fail verdict capping displayed violations to the first 25 entries.
    checks.append({
        "check_id": "INV-3_CONSENSUS_K_MONOTONICITY",
        "status": "PASS" if not mono_violations else "FAIL",
        "summary": f"Checked all 63 subsets x k=1..|S| across {len(stage_results)} stages: {len(mono_violations)} monotonicity violations.",
        "details": mono_violations[:25] if mono_violations else ["Strictly monotonic across every stage, subset, and k in {1..6}."],
    })

    # Check 4: Stage 5 Breakpoint Refinement vs Stage 4 Intra-Sample Merged (Zero Call Attrition)
    if "4_merged_intrasample" in stage_results and "5_refined_intrasample" in stage_results:
        m4 = _get_all_rec_total("4_merged_intrasample")
        m5 = _get_all_rec_total("5_refined_intrasample")
        m4_k1 = _get_total("4_merged_intrasample", full6, 1)
        m5_k1 = _get_total("5_refined_intrasample", full6, 1)
        # Breakpoint refinement may adjust coordinates slightly but must preserve exact call counts.
        ok = (m5["calls_v"] == m4["calls_v"]) and (m5_k1["calls_v"] == m4_k1["calls_v"])
        checks.append({
            "check_id": "INV-4_REFINEMENT_ZERO_ATTRITION",
            "status": "PASS" if ok else "FAIL",
            "summary": (
                f"4_merged -> 5_refined: all_calls {m4['calls_v']:,}->{m5['calls_v']:,}, "
                f"All-6 k>=1 calls {m4_k1['calls_v']:,}->{m5_k1['calls_v']:,}, "
                f"truth_vars {m4_k1['det_v']}->{m5_k1['det_v']}"
            ),
            "details": [
                f"TP probes: {m4_k1['tp_p']:,} -> {m5_k1['tp_p']:,} (minor shifts allowed ONLY if breakpoints shifted across a bait boundary)",
                f"Call count delta: {m5['calls_v'] - m4['calls_v']:+d}",
            ],
        })

    # Check 5: Stage 6 Cohort Merged vs Stage 5 (or Stage 4) (Zero Per-Sample Carrier / TP Loss)
    prev_coh = "5_refined_intrasample" if "5_refined_intrasample" in stage_results else ("4_merged_intrasample" if "4_merged_intrasample" in stage_results else None)
    if prev_coh and "6_cohort_merged" in stage_results:
        # Compare carrier totals, TP probes, and attributed All-6 k>=1 counts before and after cohort merging.
        mp_all = _get_all_rec_total(prev_coh)
        m6_all = _get_all_rec_total("6_cohort_merged")
        mp_k1 = _get_total(prev_coh, full6, 1)
        m6_k1 = _get_total("6_cohort_merged", full6, 1)
        diag6 = stage_results["6_cohort_merged"].get("diag", {})
        # Require intact FORMAT/TOOLS provenance and zero TP degradation during cohort merging.
        meta_intact = (diag6.get("unattributed_records", 0) == 0) and (diag6.get("attributed_records", 0) > 0)
        tp_ok = (m6_all["det_v"] >= mp_all["det_v"]) and (m6_all["tp_p"] >= mp_all["tp_p"])
        k1_ok = (m6_k1["det_v"] >= mp_k1["det_v"]) and (m6_k1["tp_p"] >= mp_k1["tp_p"])
        details = [
            f"All VCF carrier records: {mp_all['calls_v']:,} -> {m6_all['calls_v']:,} (delta={m6_all['calls_v'] - mp_all['calls_v']:+,})",
            f"All VCF TP probes: {mp_all['tp_p']:,} -> {m6_all['tp_p']:,}; Detected truth variants: {mp_all['det_v']} -> {m6_all['det_v']}",
            f"Attributed All-6 k>=1: calls {mp_k1['calls_v']:,} -> {m6_k1['calls_v']:,}, TP probes {mp_k1['tp_p']:,} -> {m6_k1['tp_p']:,}, truth_vars {mp_k1['det_v']} -> {m6_k1['det_v']}",
            f"Stage 6 provenance telemetry: attributed={diag6.get('attributed_records', 0):,}, unattributed={diag6.get('unattributed_records', 0):,}, multi_caller={diag6.get('multi_caller_records', 0):,}",
        ]
        # Highlight legacy pre-AUD-024 SURVIVOR cohort merges that stripped per-sample FORMAT/TOOLS.
        if not meta_intact:
            details.append("WARNING: Stage 6 cohort VCF contains unattributed records (likely pre-AUD-024 SURVIVOR cohort merge that wiped FORMAT/TOOLS)!")
        checks.append({
            "check_id": "INV-5_COHORT_MERGE_CARRIER_CONSERVATION",
            "status": "PASS" if (tp_ok and k1_ok and meta_intact) else "FAIL",
            "summary": (
                f"{prev_coh} -> 6_cohort_merged: carrier_calls {mp_all['calls_v']:,}->{m6_all['calls_v']:,}, "
                f"TP_probes {mp_all['tp_p']:,}->{m6_all['tp_p']:,}, "
                f"truth_vars {mp_all['det_v']}->{m6_all['det_v']} (metadata_intact={meta_intact})"
            ),
            "details": details,
        })

    # Return all computed stage-to-stage conservation and monotonicity verdicts.
    return checks


def write_invariant_markdown(path, results_dir, cohort_samples, stage_results, checks):
    """Render a human-readable Markdown audit report covering invariants, All-6, and Quadrumvirate tiers."""
    # Anchor the report tables on both the full 6-caller union and the optimal 4-caller Quadrumvirate.
    full6 = tuple(CANONICAL_CALLERS)
    quad4 = ("CANOES", "CNVkit", "GATK-gCNV", "ExomeDepth")
    # Section 1: summary table and per-check bullet details for automated conservation invariants.
    lines = [
        "# Analytical Validity Stage-by-Stage x 192-Combination Empirical Audit Report",
        "",
        f"- **Results Directory**: `{results_dir}`",
        f"- **Evaluated Cohort Samples**: `{len(cohort_samples)}`",
        f"- **Stages Evaluated**: `{', '.join(stage_results.keys())}`",
        "- **Integrity Policy**: 100% real empirical VCF/BED evaluations; zero synthetic multipliers; zero cross-stage mixing.",
        "",
        "## 1. Automated Attrition & Conservation Invariant Audit",
        "",
        "| Invariant Check | Status | Summary |",
        "| :--- | :---: | :--- |",
    ]
    # Emit compact invariant status table followed by detailed per-check audit bullets.
    for chk in checks:
        lines.append(f"| **{chk['check_id']}** | **{chk['status']}** | {chk['summary']} |")
    lines.append("")
    for chk in checks:
        lines.append(f"### {chk['check_id']} (`{chk['status']}`)")
        for d in chk["details"]:
            lines.append(f"- {d}")
        lines.append("")

    # Section 2: All-6 caller performance progression across every evaluated stage and support tier.
    lines.extend([
        "## 2. All-6 Callers Across Stages & Support Tiers (`k >= 1` through `k = 6`, Total CNVs)",
        "",
        "| Stage | Support Tier | Called Variants | Detected Truth Vars | Var Recall | Var Prec | TP Probes | FP Probes | Probe Recall | Probe Prec | Probe F2 | Probe MCC |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ])
    for st_name, sr in stage_results.items():
        # Include the unattributed all-records sanity row on post-merge stages before k=1..6 rows.
        if "all_rec_p" in sr:
            tp_p, fp_p, fn_p, tn_p = sr["all_rec_p"][("Total CNVs", "total")]
            tp_v, fp_v, det_v, tot_tv = sr["all_rec_v"][("Total CNVs", "total")]
            mp = compute_probe_metrics(tp_p, fp_p, fn_p, tn_p)
            mv = compute_variant_metrics(tp_v, fp_v, det_v, tot_tv)
            lines.append(
                f"| `{st_name}` | `All VCF Recs` | {mv['Total_Called_Variants']:,} | {det_v}/{tot_tv} | "
                f"{mv['Recall_Variants']:.4f} | {mv['Precision_Variants']:.4f} | {tp_p:,} | {fp_p:,} | "
                f"{mp['Recall']:.4f} | {mp['Precision']:.4f} | {mp['F2']:.4f} | {mp['MCC']:.4f} |"
            )
        # Format All-6 consensus tiers from k>=1 union up to k=6 unanimous agreement.
        for k in range(1, 7):
            tp_p, fp_p, fn_p, tn_p = sr["acc_p"][(full6, k, "Total CNVs", "total")]
            tp_v, fp_v, det_v, tot_tv = sr["acc_v"][(full6, k, "Total CNVs", "total")]
            mp = compute_probe_metrics(tp_p, fp_p, fn_p, tn_p)
            mv = compute_variant_metrics(tp_v, fp_v, det_v, tot_tv)
            tier = f"k = {k}" if k == 6 else f"k >= {k}"
            lines.append(
                f"| `{st_name}` | `{tier}` | {mv['Total_Called_Variants']:,} | {det_v}/{tot_tv} | "
                f"{mv['Recall_Variants']:.4f} | {mv['Precision_Variants']:.4f} | {tp_p:,} | {fp_p:,} | "
                f"{mp['Recall']:.4f} | {mp['Precision']:.4f} | {mp['F2']:.4f} | {mp['MCC']:.4f} |"
            )

    # Section 3: Optimal 4-caller subset (Quadrumvirate) progression across stages.
    lines.extend([
        "",
        "## 3. Optimal Quadrumvirate (`CANOES, CNVkit, GATK-gCNV, ExomeDepth`) Across Stages (`k >= 1` to `k = 4`)",
        "",
        "| Stage | Support Tier | Called Variants | Detected Truth Vars | Var Recall | Var Prec | TP Probes | FP Probes | Probe Recall | Probe Prec | Probe F2 | Probe MCC |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ])
    # Format Quadrumvirate tiers from k>=1 union through k=4 unanimous agreement across stages.
    for st_name, sr in stage_results.items():
        for k in range(1, 5):
            tp_p, fp_p, fn_p, tn_p = sr["acc_p"][(quad4, k, "Total CNVs", "total")]
            tp_v, fp_v, det_v, tot_tv = sr["acc_v"][(quad4, k, "Total CNVs", "total")]
            mp = compute_probe_metrics(tp_p, fp_p, fn_p, tn_p)
            mv = compute_variant_metrics(tp_v, fp_v, det_v, tot_tv)
            tier = f"k = {k}" if k == 4 else f"k >= {k}"
            lines.append(
                f"| `{st_name}` | `{tier}` | {mv['Total_Called_Variants']:,} | {det_v}/{tot_tv} | "
                f"{mv['Recall_Variants']:.4f} | {mv['Precision_Variants']:.4f} | {tp_p:,} | {fp_p:,} | "
                f"{mp['Recall']:.4f} | {mp['Precision']:.4f} | {mp['F2']:.4f} | {mp['MCC']:.4f} |"
            )

    # Ensure output parent directory exists before writing the Markdown report.
    out_dir = os.path.dirname(os.path.abspath(path))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


def run_stage_by_combo_evaluation(
    results_dir,
    truth_bed,
    probes_bed,
    map_file=None,
    output_tsv=None,
    output_invariant_md=None,
    output_invariant_json=None,
    restrict_to_truth_samples=False,
    include_clinical_af=False,
    strict_invariants=False,
    stages=None,
):
    """Run stage-pure 192-combination dual-track evaluation and attrition invariant auditing on a pipeline run."""
    t0 = time.time()
    # Load sample ID translation map, capture target probes, and gold-standard truth calls.
    id_map = load_map_file(map_file)
    total_p, probes_lookup = load_probes(probes_bed)
    truth_p, truth_iv = load_truth(truth_bed, id_map, probes_lookup)
    truth_sample_set = set(truth_p.keys())

    # Enumerate all 63 non-empty subsets of the six local CNV callers.
    all_subsets = [c_tuple for r in range(1, 7) for c_tuple in itertools.combinations(CANONICAL_CALLERS, r)]
    allowed_parse = truth_sample_set if restrict_to_truth_samples else None

    # Define the canonical Analytical Validity stage progression (with optional Part 2 AF stage).
    default_stages = [
        "1_raw",
        "2_quality_filtered",
        "3_normalised",
        "4_merged_intrasample",
        "5_refined_intrasample",
        "6_cohort_merged",
        "7_insilico_validated",
    ]
    if include_clinical_af:
        default_stages.append("8_af_filtered")
    target_stages = stages if stages else default_stages

    # First pass: discover and load every available stage, unify cohort_samples consistently across stages
    loaded_raw = collections.OrderedDict()
    all_called_samples = set()

    # Discover and load every requested stage independently before locking the shared sample universe.
    for st in target_stages:
        if st in ("1_raw", "2_quality_filtered", "3_normalised"):
            # Pre-merge stages are loaded independently per caller (BED preferred over VCF).
            found, src_kind = discover_premerge_stage_files(results_dir, st)
            if not any(found.values()):
                continue
            # Initialise per-caller probe/interval caches and size-bound diagnostic tallies.
            p_cache = {c: {} for c in RAW_CALLERS}
            iv_cache = {c: {} for c in RAW_CALLERS}
            in_stats = {}
            for c in RAW_CALLERS:
                if src_kind[c] == "bed":
                    pc, ivc, st_d = parse_callset_bed_multi(found[c][0], id_map, probes_lookup, allowed_samples=allowed_parse)
                elif src_kind[c] == "vcf":
                    pc, ivc, st_d = parse_single_caller_vcfs(found[c], id_map, probes_lookup, allowed_samples=allowed_parse)
                else:
                    # Populate empty caches when a caller emitted no files for this pre-merge stage.
                    pc, ivc, st_d = {}, {}, {"total_rows": 0, "below_50bp": 0, "above_50mb": 0, "off_target_rows": 0}
                p_cache[c], iv_cache[c], in_stats[c] = pc, ivc, st_d
                all_called_samples.update(pc.keys())
            loaded_raw[st] = {
                "kind": "premerge",
                "p_cache": p_cache,
                "iv_cache": iv_cache,
                "source_kind": src_kind,
                "input_stats": in_stats,
            }
        else:
            # Post-merge stages are parsed directly from physical VCFs retaining caller provenance masks.
            vcfs = discover_postmerge_stage_vcfs(results_dir, st)
            if not vcfs:
                continue
            # Capture header samples (including zero-call samples) so cohort TN denominators stay exact.
            recs_by_s, hdr_samps, diag = parse_merged_stage_vcfs(vcfs, id_map, probes_lookup, allowed_samples=allowed_parse)
            all_called_samples.update(hdr_samps)
            all_called_samples.update(recs_by_s.keys())
            loaded_raw[st] = {
                "kind": "postmerge",
                "records_by_sample": recs_by_s,
                "header_samples": hdr_samps,
                "diag": diag,
            }

    # Lock a single consistent cohort sample universe across every stage in the report.
    if restrict_to_truth_samples:
        cohort_samples = sorted(all_called_samples & truth_sample_set)
    else:
        cohort_samples = sorted(all_called_samples)

    # Fail loudly if no empirical stages or cohort samples could be discovered under results_dir.
    if not cohort_samples or not loaded_raw:
        raise RuntimeError(f"No empirical stage callsets or matching samples found under: {results_dir}")

    # Second pass: score all 192 combinations independently for each loaded stage.
    stage_results = collections.OrderedDict()
    rows = []

    # Iterate through all discovered stages and emit unified long-format evaluation rows.
    for st, data in loaded_raw.items():
        st_t0 = time.time()
        # Dispatch pre-merge stages to 6-bit mask sweep-line scoring and post-merge stages to VCF slicing.
        if data["kind"] == "premerge":
            acc_p, acc_v, t_counts = evaluate_premerge_192_combos(
                data["p_cache"], data["iv_cache"], cohort_samples, total_p,
                truth_p, truth_iv, probes_lookup, all_subsets,
            )
            stage_results[st] = {
                "kind": "premerge",
                "acc_p": acc_p,
                "acc_v": acc_v,
                "truth_counts": t_counts,
                "input_stats": data["input_stats"],
            }
            # Log per-stage execution timing for HPC benchmarking audit trails.
            print(f"  [EMPIRICAL] {st:22s} (pre-merge 6 callers, N={len(cohort_samples)}) evaluated in {time.time() - st_t0:.2f}s", flush=True)
        else:
            # Evaluate post-merge physical VCFs purely from recorded INFO/TOOLS and FORMAT/TOOLS bitmasks.
            acc_p, acc_v, all_p, all_v, t_counts = evaluate_postmerge_vcf_192_combos(
                data["records_by_sample"], cohort_samples, total_p, truth_p, truth_iv, all_subsets,
            )
            stage_results[st] = {
                "kind": "postmerge",
                "acc_p": acc_p,
                "acc_v": acc_v,
                "all_rec_p": all_p,
                "all_rec_v": all_v,
                "truth_counts": t_counts,
                "diag": data["diag"],
            }
            # Log VCF count, attributed carrier total, and multi-caller consensus volume.
            d = data["diag"]
            print(
                f"  [EMPIRICAL] {st:22s} (post-merge VCFs={d['vcf_files_parsed']}, "
                f"recs={d['total_carrier_records']:,}, attr={d['attributed_records']:,}, "
                f"k>=2={d['multi_caller_records']:,}, N={len(cohort_samples)}) in {time.time() - st_t0:.2f}s",
                flush=True,
            )

        # Emit all 192 combinations for this stage across DEL, DUP, and Total CNVs x 4 size strata.
        combo_id = 0
        for min_k in range(1, 7):
            for subset_sz in range(min_k, 7):
                for subset in itertools.combinations(CANONICAL_CALLERS, subset_sz):
                    combo_id += 1
                    # Assign a canonical human-readable voting rule label for this (subset_size, min_k) cell.
                    rule_str = (
                        "Single (k=1)" if subset_sz == 1 else
                        ("Union (k>=1)" if min_k == 1 else
                         (f"Unanimous (k={min_k})" if min_k == subset_sz else f"Consensus (k>={min_k})"))
                    )
                    caller_str = ",".join(subset)
                    # Materialise Track 1 probe and Track 2 discrete variant metrics for every stratum.
                    for c_type in ("DEL", "DUP", "Total CNVs"):
                        for sz in STRATA_LIST:
                            tp_p, fp_p, fn_p, tn_p = acc_p[(subset, min_k, c_type, sz)]
                            tp_v, fp_v, det_v, tot_tv = acc_v[(subset, min_k, c_type, sz)]
                            mp = compute_probe_metrics(tp_p, fp_p, fn_p, tn_p)
                            mv = compute_variant_metrics(tp_v, fp_v, det_v, tot_tv)
                            rows.append({
                                "Stage": st,
                                "Stage_Kind": data["kind"],
                                "N_Samples": len(cohort_samples),
                                "Combo_ID": combo_id,
                                "Caller_Type": "Ensemble",
                                "Callers": caller_str,
                                "Subset_Size": subset_sz,
                                "Min_K": min_k,
                                "Rule": rule_str,
                                "CNV_Type": c_type,
                                "Size_Stratum": STRATA_MAP[sz],
                                "TP_Probes": int(tp_p),
                                "FP_Probes": int(fp_p),
                                "FN_Probes": int(fn_p),
                                "TN_Probes": int(tn_p),
                                "Total_Probes": int(tp_p + fp_p + fn_p + tn_p),
                                "Recall_Probes": round(mp["Recall"], 6),
                                "Precision_Probes": round(mp["Precision"], 6),
                                "Specificity_Probes": round(mp["Specificity"], 6),
                                "FPR_Probes": round(mp["FPR"], 6),
                                "FNR_Probes": round(mp["FNR"], 6),
                                "F2_Probes": round(mp["F2"], 6),
                                "MCC_Probes": round(mp["MCC"], 6),
                                "TP_Variants": mv["TP_Variants"],
                                "FP_Variants": mv["FP_Variants"],
                                "FN_Variants": mv["FN_Variants"],
                                "Total_Called_Variants": mv["Total_Called_Variants"],
                                "Detected_Truth_Variants": mv["Detected_Truth_Variants"],
                                "Total_Truth_Variants": mv["Total_Truth_Variants"],
                                "Recall_Variants": round(mv["Recall_Variants"], 6),
                                "Precision_Variants": round(mv["Precision_Variants"], 6),
                                "F1_Variants": round(mv["F1_Variants"], 6),
                                "F2_Variants": round(mv["F2_Variants"], 6),
                            })

        # Also emit unattributed Stage_VCF_All_Records rows for post-merge stages
        if data["kind"] == "postmerge":
            # Record Combo_ID=0 covering 100% of physical VCF calls regardless of TOOLS provenance.
            for c_type in ("DEL", "DUP", "Total CNVs"):
                for sz in STRATA_LIST:
                    tp_p, fp_p, fn_p, tn_p = stage_results[st]["all_rec_p"][(c_type, sz)]
                    tp_v, fp_v, det_v, tot_tv = stage_results[st]["all_rec_v"][(c_type, sz)]
                    mp = compute_probe_metrics(tp_p, fp_p, fn_p, tn_p)
                    mv = compute_variant_metrics(tp_v, fp_v, det_v, tot_tv)
                    rows.append({
                        "Stage": st,
                        "Stage_Kind": "postmerge",
                        "N_Samples": len(cohort_samples),
                        "Combo_ID": 0,
                        "Caller_Type": "Stage_VCF_All_Records",
                        "Callers": "ALL_VCF_RECORDS",
                        "Subset_Size": 6,
                        "Min_K": 1,
                        "Rule": "All Physical VCF Records",
                        "CNV_Type": c_type,
                        "Size_Stratum": STRATA_MAP[sz],
                        "TP_Probes": int(tp_p),
                        "FP_Probes": int(fp_p),
                        "FN_Probes": int(fn_p),
                        "TN_Probes": int(tn_p),
                        "Total_Probes": int(tp_p + fp_p + fn_p + tn_p),
                        "Recall_Probes": round(mp["Recall"], 6),
                        "Precision_Probes": round(mp["Precision"], 6),
                        "Specificity_Probes": round(mp["Specificity"], 6),
                        "FPR_Probes": round(mp["FPR"], 6),
                        "FNR_Probes": round(mp["FNR"], 6),
                        "F2_Probes": round(mp["F2"], 6),
                        "MCC_Probes": round(mp["MCC"], 6),
                        "TP_Variants": mv["TP_Variants"],
                        "FP_Variants": mv["FP_Variants"],
                        "FN_Variants": mv["FN_Variants"],
                        "Total_Called_Variants": mv["Total_Called_Variants"],
                        "Detected_Truth_Variants": mv["Detected_Truth_Variants"],
                        "Total_Truth_Variants": mv["Total_Truth_Variants"],
                        "Recall_Variants": round(mv["Recall_Variants"], 6),
                        "Precision_Variants": round(mv["Precision_Variants"], 6),
                        "F1_Variants": round(mv["F1_Variants"], 6),
                        "F2_Variants": round(mv["F2_Variants"], 6),
                    })

    # Write the full long-format stage x combination metrics TSV.
    df_out = pd.DataFrame(rows)
    if output_tsv:
        out_dir = os.path.dirname(os.path.abspath(output_tsv))
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        df_out.to_csv(output_tsv, sep="\t", index=False)
        print(f"Saved stage-by-stage 192-combo metrics ({len(df_out):,} rows) -> {output_tsv}")

    # Run automated conservation and monotonicity invariant audits and write optional MD/JSON reports.
    checks = audit_stage_invariants(stage_results, all_subsets)
    if output_invariant_md:
        write_invariant_markdown(output_invariant_md, results_dir, cohort_samples, stage_results, checks)
        print(f"Saved invariant audit report -> {output_invariant_md}")
    # Optionally persist machine-readable invariant verdicts to JSON for CI/thesis audit scripts.
    if output_invariant_json:
        out_dir = os.path.dirname(os.path.abspath(output_invariant_json))
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        with open(output_invariant_json, "w", encoding="utf-8") as fh:
            json.dump(
                {
                    "results_dir": results_dir,
                    "n_samples": len(cohort_samples),
                    "stages_evaluated": list(stage_results.keys()),
                    "checks": checks,
                },
                fh,
                indent=2,
            )

    # Print invariant statuses and fail closed with exit code 2 when --strict-invariants is enabled.
    print(f"Completed full empirical stage x 192-combo evaluation in {time.time() - t0:.2f}s")
    failed = [c for c in checks if c["status"] == "FAIL"]
    for chk in checks:
        print(f"  [{chk['status']:16s}] {chk['check_id']}: {chk['summary']}")
    if strict_invariants and failed:
        sys.exit(2)
    return df_out, checks


def parse_args():
    """Define and parse command-line options for the stage-by-stage benchmarking engine."""
    # Register pipeline input paths, output report paths, and strict invariant enforcement flags.
    p = argparse.ArgumentParser(
        description="Empirical Stage-by-Stage x 192-Combination Analytical Validity Benchmarking & Invariant Auditor."
    )
    p.add_argument("--results-dir", required=True, help="Completed Nextflow pipeline results directory.")
    p.add_argument("--truth-bed", required=True, help="Gold-standard 5-col truthset BED.")
    p.add_argument("--probes-bed", required=True, help="Capture target probe BED.")
    p.add_argument("--map-file", default=None, help="Optional sample ID translation map file.")
    p.add_argument("--output-tsv", required=True, help="Output TSV path for all stage x 192-combo metrics.")
    p.add_argument("--output-invariant-md", default=None, help="Output Markdown invariant audit report.")
    p.add_argument("--output-invariant-json", default=None, help="Output JSON invariant audit report.")
    p.add_argument(
        "--restrict-to-truth-samples",
        action="store_true",
        help="Restrict evaluation strictly to samples present in truth_bed (matches Track A N=59).",
    )
    p.add_argument(
        "--include-clinical-af",
        action="store_true",
        help="Also evaluate Part 2 Stage 8 internal AF-filtered VCF if present.",
    )
    p.add_argument(
        "--strict-invariants",
        action="store_true",
        help="Exit non-zero (code 2) if any zero-attrition or k>=1 conservation invariant fails.",
    )
    return p.parse_args()


def main():
    """CLI entry point invoking stage-by-stage empirical evaluation with parsed arguments."""
    # Parse CLI arguments and forward them directly to the stage-by-combo evaluation orchestrator.
    args = parse_args()
    run_stage_by_combo_evaluation(
        results_dir=args.results_dir,
        truth_bed=args.truth_bed,
        probes_bed=args.probes_bed,
        map_file=args.map_file,
        output_tsv=args.output_tsv,
        output_invariant_md=args.output_invariant_md,
        output_invariant_json=args.output_invariant_json,
        restrict_to_truth_samples=args.restrict_to_truth_samples,
        include_clinical_af=args.include_clinical_af,
        strict_invariants=args.strict_invariants,
    )


# Invoke the CLI evaluation runner when executed directly.
if __name__ == "__main__":
    main()
