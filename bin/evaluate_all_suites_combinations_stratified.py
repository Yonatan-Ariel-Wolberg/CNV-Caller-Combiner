#!/usr/bin/env python3
"""
evaluate_all_suites_combinations_stratified.py

Exhaustive, empirically grounded Dual-Track (Track 1 Probe-Level + Track 2 Discrete Variant-Level)
performance metrics engine across all completed suites and QC regimes:
  - Evaluates all 194 configurations per suite:
      - 192 Ensemble combinations (all subsets of the 6 local callers and all k >= 1..m)
      - DRAGEN Germline Enrichment v4.4.6 (aligned strictly to identical cohort samples & 0-based BED)
      - 6-Caller Union + CatBoost ML (from actual CatBoost outputs; NULL if absent — zero synthetic splits)
  - Evaluates all 3 CNV Categories (DEL, DUP, Total CNVs) x 4 Size Strata (Small, Mid-Size, Large, Total)
  - Parses each suite's OWN Stage 2 quality-filtered callsets (`2_quality_filtered_*_callset.bed`,
    falling back to `1_raw_*_callset.bed` only if Stage 2 is absent) AND actual Stage 4 pipeline-merged
    callsets (`4_merged_intrasample_*_callset.bed`, differentiating Truvari vs SURVIVOR!)
  - Computes genuine Track 1 Probe-Level counts (INTEGER) and genuine Track 2 Discrete Variant-Level
    counts (INTEGER: TP_Variants, FP_Variants, FN_Variants, Detected_Truth_Variants, Total_Truth_Variants)
    using exact sample-aware interval matching (bilateral RO >= 0.50, unilateral containment >= 0.50,
    or target-probe-verified RO >= 0.20).
  - Enforces strict SQLite INTEGER/REAL schema types (never TEXT strings) and synchronizes
    `evaluation_grid`, `manifest_wide_probes`, `manifest_wide_variants`, dual-track views, and TSVs.
"""

import os
import sys
import glob
import gzip
import hashlib
import bisect
import time
import math
import itertools
import collections
import sqlite3
import pandas as pd
import numpy as np

# Add the sibling bin/ directory to sys.path so shared helper libraries can be imported reliably.
_BIN_DIR = os.path.dirname(os.path.abspath(__file__))
if _BIN_DIR not in sys.path:
    sys.path.insert(0, _BIN_DIR)
# Use the accelerated IntervalIndex when present; fall back gracefully to linear scanning if unavailable.
try:
    from lib.interval_utils import IntervalIndex
except Exception:
    IntervalIndex = None

# Canonical display names and filename tokens for the six local exome CNV callers.
CANONICAL_CALLERS = ["CANOES", "CLAMMS", "XHMM", "CNVkit", "GATK-gCNV", "ExomeDepth"]
CALLER_TO_RAW_KEY = {
    "CANOES": "CANOES",
    "CLAMMS": "CLAMMS",
    "XHMM": "XHMM",
    "CNVkit": "CNVKIT",
    "GATK-gCNV": "GCNV",
    "ExomeDepth": "EXOMEDEPTH",
}
RAW_CALLERS = ["CANOES", "CLAMMS", "CNVKIT", "EXOMEDEPTH", "GCNV", "XHMM"]
# Size-bin boundaries (in base pairs) and corresponding human-readable report labels.
SIZE_BINS = {
    "small": (0, 10000),
    "mid": (10000, 100000),
    "large": (100000, float("inf")),
    "total": (0, float("inf")),
}
STRATA_MAP = {
    "small": "Small (<10 kb)",
    "mid": "Mid-Size (10-100 kb)",
    "large": "Large (>=100 kb)",
    "total": "Total CNVs",
}
STRATA_LIST = ["small", "mid", "large", "total"]


def norm_chrom(c):
    """Strip whitespace and leading chr/CHR prefixes for uniform contig matching."""
    return str(c).strip().replace("chr", "").replace("CHR", "")


def norm_type(t):
    """Normalise CNV polarity consistently with feature_extraction.py (0=DEL, 1=DUP; AUD-027)."""
    # Treat missing or NaN annotations as ambiguous generic CNV records.
    if t is None or (isinstance(t, float) and math.isnan(t)):
        return "CNV"
    s = str(t).strip().upper()
    # Map gain/duplication aliases and numeric encodings to canonical DUP.
    if "DUP" in s or s in ("1", "1.0", "3", "4", "GAIN", "DUPLICATION"):
        return "DUP"
    # Map loss/deletion aliases and numeric encodings to canonical DEL.
    if "DEL" in s or s in ("0", "0.0", "LOSS", "DELETION"):
        return "DEL"
    return "CNV"


def size_bin_of(length_bp):
    """Classify a CNV span in base pairs into small, mid, or large size strata."""
    # Events shorter than 10 kb fall in the small-CNV stratum.
    if length_bp < 10000:
        return "small"
    # Events from 10 kb up to 100 kb fall in the mid-size stratum.
    if length_bp < 100000:
        return "mid"
    # Events of 100 kb or longer fall in the large-CNV stratum.
    return "large"


def load_map_file(map_file):
    """Load a whitespace-delimited sample ID translation map (raw ID to canonical ID)."""
    # Return an empty mapping when no file path is provided or the file is absent.
    if not map_file or not os.path.exists(map_file):
        return {}
    id_map = {}
    # Read two-column mappings tolerantly while ignoring malformed short lines.
    with open(map_file, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 2:
                id_map[parts[0]] = parts[1]
    return id_map


def load_probes(bed_file):
    """Load capture target BED into exact IntervalIndex structures (AUD-082)."""
    # Read the first three BED columns (chrom, start, end), ignoring comment headers.
    df = pd.read_csv(bed_file, sep="\t", header=None, comment="#", usecols=[0, 1, 2])
    df.columns = ["chr", "start", "end"]
    df["chr"] = df["chr"].apply(norm_chrom)
    df["start"] = pd.to_numeric(df["start"]).astype(int)
    df["end"] = pd.to_numeric(df["end"]).astype(int)

    # Index target probes per chromosome for fast interval overlap queries.
    probes_lookup = {}
    idx_to_coord = {}
    for chrom, grp in df.groupby("chr"):
        sorted_p = grp.sort_values(["start", "end"]).reset_index()
        starts = sorted_p["start"].tolist()
        ends = sorted_p["end"].tolist()
        indices = sorted_p["index"].tolist()
        ivs = list(zip(starts, ends))
        # Prefer the binary-search IntervalIndex; fall back to sorted parallel lists if unavailable.
        if IntervalIndex is not None:
            probes_lookup[chrom] = IntervalIndex(ivs, payloads=indices)
        else:
            probes_lookup[chrom] = {"starts": starts, "ends": ends, "indices": indices}
        # Record a reverse lookup from integer probe index back to genomic coordinates.
        for p_idx, st, en in zip(indices, starts, ends):
            idx_to_coord[p_idx] = (chrom, st, en)
    return len(df), probes_lookup, idx_to_coord


def get_probe_indices(chrom, start, end, probes_lookup):
    """Return the set of capture probe indices overlapping [start, end) on chrom."""
    c_str = str(chrom)
    # Short-circuit unknown contigs or degenerate zero/negative-width intervals.
    if c_str not in probes_lookup or end <= start:
        return set()
    p = probes_lookup[c_str]
    # Use O(log N + k) IntervalIndex queries when available.
    if IntervalIndex is not None and isinstance(p, IntervalIndex):
        return set(p.query_payloads(start, end))
    # Fallback sorted linear scan: break as soon as probe starts pass the query end.
    out = set()
    for st, en, pid in zip(p["starts"], p["ends"], p["indices"]):
        if st >= end:
            break
        if en > start:
            out.add(pid)
    return out


def compute_probe_metrics(tp, fp, fn, tn, beta=2.0):
    """Compute Track 1 probe-level classification metrics (Recall, Precision, F2, MCC, Specificity)."""
    # Guard every ratio against zero denominators to avoid ZeroDivisionError on empty strata.
    sens = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    spec = tn / (tn + fp) if (tn + fp) > 0 else 0.0
    fpr = fp / (tn + fp) if (tn + fp) > 0 else 0.0
    fnr = fn / (tp + fn) if (tp + fn) > 0 else 0.0
    # F-beta emphasises recall over precision when beta = 2.0 (clinical screening priority).
    f_beta_denom = (beta ** 2 * prec) + sens
    f_beta = (1.0 + beta ** 2) * (prec * sens) / f_beta_denom if f_beta_denom > 0 else 0.0
    # Cast confusion-matrix margins to float before multiplying to prevent integer overflow.
    mcc_denom = math.sqrt(float(tp + fp) * float(tp + fn) * float(tn + fp) * float(tn + fn))
    mcc = ((tp * tn) - (fp * fn)) / mcc_denom if mcc_denom > 0 else 0.0
    return {
        "Recall": sens,
        "Precision": prec,
        "Specificity": spec,
        "TPR": sens,
        "TNR": spec,
        "FPR": fpr,
        "FNR": fnr,
        "F2": f_beta,
        "MCC": mcc,
    }


def compute_variant_metrics(tp_calls, fp_calls, detected_truth, total_truth, beta=2.0):
    """Compute Track 2 discrete variant-level recall, precision, F1, and F2 metrics."""
    # False negatives equal the number of truth variants missed by every called interval.
    fn_truth = max(0, total_truth - detected_truth)
    # Variant recall is measured over truth variants; precision is measured over called intervals.
    sens = detected_truth / total_truth if total_truth > 0 else 0.0
    prec = tp_calls / (tp_calls + fp_calls) if (tp_calls + fp_calls) > 0 else 0.0
    f1 = (2.0 * prec * sens) / (prec + sens) if (prec + sens) > 0 else 0.0
    f2_den = (beta ** 2 * prec) + sens
    f2 = (1.0 + beta ** 2) * (prec * sens) / f2_den if f2_den > 0 else 0.0
    return {
        "TP_Variants": int(tp_calls),
        "FP_Variants": int(fp_calls),
        "FN_Variants": int(fn_truth),
        "Detected_Truth_Variants": int(detected_truth),
        "Total_Truth_Variants": int(total_truth),
        "Recall_Variants": sens,
        "Precision_Variants": prec,
        "F1_Variants": f1,
        "F2_Variants": f2,
    }


def parse_callset_bed_multi(bed_file, id_map, probes_lookup):
    """
    Parses a multi-sample 5-column BED callset (chrom, start, end, type, sample) into:
      - probe_cache[sample][type][sz] = set of probe indices
      - call_intervals[sample][type] = deduplicated list of (chrom, start, end, sz, probe_set)
    """
    probe_cache = {}
    call_intervals = {}
    # Return empty caches immediately when the BED file is missing or zero-byte.
    if not bed_file or not os.path.exists(bed_file) or os.path.getsize(bed_file) == 0:
        return probe_cache, call_intervals

    # Track exact (sample, chrom, start, end, type) keys to deduplicate repeated BED rows.
    seen = set()
    with open(bed_file, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            parts = line.strip().split("\t")
            if len(parts) < 5:
                continue
            chrom = norm_chrom(parts[0])
            # Skip malformed coordinate lines and zero/negative-length intervals.
            try:
                start, end = int(parts[1]), int(parts[2])
            except ValueError:
                continue
            if end <= start:
                continue
            # Retain strictly canonical DEL/DUP calls.
            c_type = norm_type(parts[3])
            if c_type not in ("DEL", "DUP"):
                continue
            # Normalise the sample identifier through the EGA/cohort ID map.
            s_raw = parts[4].strip()
            s_norm = id_map.get(s_raw, s_raw)
            rec_key = (s_norm, chrom, start, end, c_type)
            if rec_key in seen:
                continue
            seen.add(rec_key)

            # Restrict evaluation to calls intersecting at least one capture target probe.
            p_ov = get_probe_indices(chrom, start, end, probes_lookup)
            if not p_ov:
                continue
            sz = size_bin_of(end - start)

            # Initialise per-sample probe and interval containers on first sight.
            if s_norm not in probe_cache:
                probe_cache[s_norm] = {
                    "DEL": {b: set() for b in STRATA_LIST},
                    "DUP": {b: set() for b in STRATA_LIST},
                }
                call_intervals[s_norm] = {"DEL": [], "DUP": []}
            # Populate both the specific size stratum and the aggregate total bin.
            probe_cache[s_norm][c_type][sz].update(p_ov)
            probe_cache[s_norm][c_type]["total"].update(p_ov)
            call_intervals[s_norm][c_type].append((chrom, start, end, sz, frozenset(p_ov)))
    return probe_cache, call_intervals


def parse_per_sample_raw_beds(comp_dir, id_map, probes_lookup, allowed_samples=None):
    """
    Parses canonical Track A Stage-1 per-sample raw caller BEDs (`1_raw_{CALLER}_*.bed`,
    excluding `*_callset.bed`) into both Track 1 probe sets and Track 2 discrete intervals.
    Skips files outside `allowed_samples` early and prefers newer `.raw.` files when duplicate
    per-sample files exist for the same sample.
    """
    p_cache = {c: {} for c in RAW_CALLERS}
    iv_cache = {c: {} for c in RAW_CALLERS}
    stage_used = {}
    # Discover and load raw BED callsets independently for each of the six callers.
    for c in RAW_CALLERS:
        pattern = os.path.join(comp_dir, f"1_raw_{c}_*.bed")
        bed_files = sorted(f for f in glob.glob(pattern) if not f.endswith("callset.bed"))
        # Fall back to the combined multi-sample callset BED if per-sample files are absent.
        if not bed_files:
            cand = sorted(glob.glob(os.path.join(comp_dir, f"1_raw_{c}_*_callset.bed")))
            if cand and os.path.getsize(cand[0]) > 0:
                p_c, iv_c = parse_callset_bed_multi(cand[0], id_map, probes_lookup)
                p_cache[c], iv_cache[c] = p_c, iv_c
                stage_used[c] = "1_raw_callset"
            else:
                stage_used[c] = "missing"
            continue
        stage_used[c] = "1_raw_persample"
        # Keep the coherent full-cohort baseline run (non-.raw. files sort first),
        # preventing mixed-run chimeras where a partial 63-sample .raw. rerun overwrites 43/59 samples.
        by_sample = {}
        for bf in bed_files:
            s_raw = os.path.basename(bf).split("_")[-1].split(".")[0]
            s_norm = id_map.get(s_raw, s_raw)
            if allowed_samples is not None and s_norm not in allowed_samples:
                continue
            if s_norm not in by_sample:
                by_sample[s_norm] = bf

        # Parse each selected per-sample BED file into Track 1 probe sets and Track 2 intervals.
        for s_norm, bf in by_sample.items():
            p_cache[c][s_norm] = {
                "DEL": {b: set() for b in STRATA_LIST},
                "DUP": {b: set() for b in STRATA_LIST},
            }
            iv_cache[c][s_norm] = {"DEL": [], "DUP": []}
            # Preserve empty-file samples in the dict so 0-call samples stay in the cohort denominator.
            if os.path.getsize(bf) == 0:
                continue
            seen = set()
            with open(bf, "r", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    if not line or line[0] == "#":
                        continue
                    parts = line.strip().split("\t")
                    if len(parts) < 4:
                        continue
                    # Parse SVTYPE strictly from column 4 (never substring 'DEL' in raw line; AUD-090)
                    c_type = norm_type(parts[3])
                    if c_type not in ("DEL", "DUP"):
                        continue
                    chrom = norm_chrom(parts[0])
                    try:
                        start, end = int(parts[1]), int(parts[2])
                    except ValueError:
                        continue
                    if end <= start:
                        continue
                    # Deduplicate identical calls within the same sample file.
                    rec_key = (chrom, start, end, c_type)
                    if rec_key in seen:
                        continue
                    seen.add(rec_key)
                    # Ignore off-target intervals that do not overlap any capture probe.
                    p_ov = get_probe_indices(chrom, start, end, probes_lookup)
                    if not p_ov:
                        continue
                    sz = size_bin_of(end - start)
                    p_cache[c][s_norm][c_type][sz].update(p_ov)
                    p_cache[c][s_norm][c_type]["total"].update(p_ov)
                    iv_cache[c][s_norm][c_type].append((chrom, start, end, sz, frozenset(p_ov)))
    return p_cache, iv_cache, stage_used


def parse_pipeline_merged_bed(comp_dir, id_map, probes_lookup):
    """
    Loads the suite's actual Stage 4/6 pipeline-merged callset (`4_merged_intrasample_*_callset.bed`)
    so Truvari vs SURVIVOR suites reflect true algorithmic merger differences (AUD-032).
    """
    # Select the first non-empty Stage 4 intra-sample merged callset BED in lexicographic order.
    cand = sorted(glob.glob(os.path.join(comp_dir, "4_merged_intrasample*_callset.bed")))
    if cand and os.path.getsize(cand[0]) > 0:
        p_m, iv_m = parse_callset_bed_multi(cand[0], id_map, probes_lookup)
        if p_m:
            return p_m, iv_m, cand[0]
    return {}, {}, None


def parse_suite_callers(comp_dir, id_map, probes_lookup, prefer_stage2=True, allowed_samples=None):
    """
    Loads each caller's callset from the suite's own comparative evaluation directory.
    When prefer_stage2=True, uses Stage 2 (`2_quality_filtered_{CALLER}_*_callset.bed`)
    only if it covers >= 10 samples (preventing crashed 1-sample Stage-2 artefacts from
    truncating the cohort). When prefer_stage2=False, uses canonical Track A Stage-1
    per-sample raw BEDs.
    """
    # Route Track A Stage-1 requests straight to the per-sample raw BED loader.
    if not prefer_stage2:
        return parse_per_sample_raw_beds(comp_dir, id_map, probes_lookup, allowed_samples=allowed_samples)

    p_cache = {c: {} for c in RAW_CALLERS}
    iv_cache = {c: {} for c in RAW_CALLERS}
    stage_used = {}
    for c in RAW_CALLERS:
        cand2 = sorted(glob.glob(os.path.join(comp_dir, f"2_quality_filtered_{c}_*_callset.bed")))
        cand1 = sorted(glob.glob(os.path.join(comp_dir, f"1_raw_{c}_*_callset.bed")))
        chosen = None
        if cand2 and os.path.getsize(cand2[0]) > 0:
            p2, iv2 = parse_callset_bed_multi(cand2[0], id_map, probes_lookup)
            # Guard against crashed partial Stage-2 outputs (< 10 samples)
            if len(p2) >= 10 or not cand1:
                p_cache[c], iv_cache[c] = p2, iv2
                stage_used[c] = "2_quality_filtered"
                continue
        # Fall back to Stage 1 raw multi-sample callset BED when Stage 2 is missing or incomplete.
        if cand1 and os.path.getsize(cand1[0]) > 0:
            p_c, iv_c = parse_callset_bed_multi(cand1[0], id_map, probes_lookup)
            p_cache[c], iv_cache[c] = p_c, iv_c
            stage_used[c] = "1_raw_callset"
        else:
            stage_used[c] = "missing"
    return p_cache, iv_cache, stage_used


def parse_dragen_csv(csv_path, id_map, probes_lookup):
    """
    Parses DRAGEN rare CNV callset CSV into Track 1 probe sets and Track 2 discrete intervals.
    Converts 1-based VCF POS to 0-based BED start (start = max(0, POS - 1)).
    """
    p_cache = {}
    iv_cache = {}
    # Return empty structures cleanly if the DRAGEN benchmark CSV is absent or empty.
    if not csv_path or not os.path.exists(csv_path) or os.path.getsize(csv_path) == 0:
        return p_cache, iv_cache
    df = pd.read_csv(csv_path)
    seen = set()
    # Convert each rare DRAGEN call to 0-based half-open coordinates and index by target probes.
    for _, r in df.iterrows():
        s_raw = str(r["SAMPLE"]).strip()
        s_norm = id_map.get(s_raw, s_raw)
        c_type = norm_type(r["SVTYPE"])
        if c_type not in ("DEL", "DUP"):
            continue
        chrom = norm_chrom(r["CHROM"])
        start = max(0, int(r["POS"]) - 1)  # 1-based VCF POS -> 0-based BED start
        end = int(r["END"])
        if end <= start:
            continue
        # Deduplicate repeated sample/coordinate entries from cohort-merged exports.
        rec_key = (s_norm, chrom, start, end, c_type)
        if rec_key in seen:
            continue
        seen.add(rec_key)

        # Keep only calls overlapping at least one bait target in the evaluated BED.
        p_ov = get_probe_indices(chrom, start, end, probes_lookup)
        if not p_ov:
            continue
        sz = size_bin_of(end - start)
        if s_norm not in p_cache:
            p_cache[s_norm] = {
                "DEL": {b: set() for b in STRATA_LIST},
                "DUP": {b: set() for b in STRATA_LIST},
            }
            iv_cache[s_norm] = {"DEL": [], "DUP": []}
        p_cache[s_norm][c_type][sz].update(p_ov)
        p_cache[s_norm][c_type]["total"].update(p_ov)
        iv_cache[s_norm][c_type].append((chrom, start, end, sz, frozenset(p_ov)))
    return p_cache, iv_cache


def parse_catboost_outputs(suite_dir, id_map, probes_lookup):
    """
    Parses genuine CatBoost-validated predictions for a suite from (in priority order):
      1. catboost_prediction/predicted_vcfs/catboost_scored_candidates.tsv (pred_label == 1)
      2. evaluate-results/comparative/7_insilico_validated_*_callset.bed (non-empty)
      3. catboost_prediction/predicted_vcfs/cohort.catboost-validated.*.vcf.gz (if non-empty)
    Returns (probe_cache, iv_cache, has_data). Never synthesizes fake DEL/DUP splits.
    """
    # Priority 1: scored candidate TSV retaining positive CatBoost predictions (pred_label == 1).
    cb_dir = os.path.join(suite_dir, "catboost_prediction", "predicted_vcfs")
    scored_tsv = os.path.join(cb_dir, "catboost_scored_candidates.tsv")
    if os.path.exists(scored_tsv) and os.path.getsize(scored_tsv) > 0:
        df = pd.read_csv(scored_tsv, sep="\t")
        if "pred_label" in df.columns:
            df = df[df["pred_label"] == 1]
        p_cache, iv_cache = {}, {}
        seen = set()
        for _, r in df.iterrows():
            s_norm = id_map.get(str(r["sample_id"]).strip(), str(r["sample_id"]).strip())
            # Prefer explicit string cnv_type_norm before numeric cnv_type (AUD-027)
            raw_t = r.get("cnv_type_norm")
            if raw_t is None or (isinstance(raw_t, float) and math.isnan(raw_t)) or str(raw_t).strip() == "":
                raw_t = r.get("cnv_type", "CNV")
            c_type = norm_type(raw_t)
            if c_type not in ("DEL", "DUP"):
                continue
            chrom = norm_chrom(r["chrom"])
            # Shift 1-based VCF feature start to 0-based half-open BED start (AUD-090)
            start, end = max(0, int(r["start"]) - 1), int(r["end"])
            if end <= start:
                continue
            rec_key = (s_norm, chrom, start, end, c_type)
            if rec_key in seen:
                continue
            seen.add(rec_key)
            p_ov = get_probe_indices(chrom, start, end, probes_lookup)
            if not p_ov:
                continue
            sz = size_bin_of(end - start)
            if s_norm not in p_cache:
                p_cache[s_norm] = {"DEL": {b: set() for b in STRATA_LIST}, "DUP": {b: set() for b in STRATA_LIST}}
                iv_cache[s_norm] = {"DEL": [], "DUP": []}
            p_cache[s_norm][c_type][sz].update(p_ov)
            p_cache[s_norm][c_type]["total"].update(p_ov)
            iv_cache[s_norm][c_type].append((chrom, start, end, sz, frozenset(p_ov)))
        if p_cache:
            return p_cache, iv_cache, True

    # Priority 2: pre-exported Stage 7 multi-sample BED from comparative evaluation.
    comp_dir = os.path.join(suite_dir, "evaluate-results", "comparative")
    cb_beds = sorted(glob.glob(os.path.join(comp_dir, "7_insilico_validated_*_callset.bed")))
    if cb_beds and os.path.getsize(cb_beds[0]) > 0:
        p_c, iv_c = parse_callset_bed_multi(cb_beds[0], id_map, probes_lookup)
        if p_c:
            return p_c, iv_c, True

    # Priority 3: Check non-empty CatBoost validated VCFs: accumulate across ALL matching VCFs before returning (AUD-090)
    for pat in ("cohort.catboost-validated.*.vcf.gz", "*_predicted.vcf.gz"):
        p_c, iv_c = {}, {}
        seen = set()
        for vf in sorted(glob.glob(os.path.join(cb_dir, pat))):
            try:
                with gzip.open(vf, "rt", encoding="utf-8", errors="replace") as fh:
                    samples = []
                    for line in fh:
                        if line.startswith("##"):
                            continue
                        if line.startswith("#CHROM"):
                            samples = line.strip().split("\t")[9:]
                            continue
                        parts = line.strip().split("\t")
                        if len(parts) < 8:
                            continue
                        chrom = norm_chrom(parts[0])
                        start = max(0, int(parts[1]) - 1)
                        # Extract END and SVTYPE from key=value INFO fields.
                        info = dict(kv.split("=", 1) for kv in parts[7].split(";") if "=" in kv)
                        end = int(info.get("END", start + 1))
                        svtype = norm_type(info.get("SVTYPE", parts[4]))
                        if svtype not in ("DEL", "DUP") or end <= start:
                            continue
                        p_ov = get_probe_indices(chrom, start, end, probes_lookup)
                        if not p_ov:
                            continue
                        sz = size_bin_of(end - start)
                        # Identify carrier samples via non-reference GT, or fallback TY when GT is missing.
                        called_samples = []
                        if len(parts) > 9 and samples:
                            fmt_keys = parts[8].split(":") if len(parts) > 8 else []
                            gt_idx = fmt_keys.index("GT") if "GT" in fmt_keys else 0
                            ty_idx = fmt_keys.index("TY") if "TY" in fmt_keys else -1
                            for s_name, fmt_val in zip(samples, parts[9:]):
                                fparts = fmt_val.split(":")
                                gt = fparts[gt_idx] if gt_idx < len(fparts) else "."
                                if gt not in (".", "./.", ".|.", "0", "0/0", "0|0"):
                                    called_samples.append(id_map.get(s_name, s_name))
                                elif gt in (".", "./.", ".|.") and ty_idx >= 0 and ty_idx < len(fparts):
                                    if norm_type(fparts[ty_idx]) in ("DEL", "DUP"):
                                        called_samples.append(id_map.get(s_name, s_name))
                        # Record each deduplicated carrier call across both Track 1 and Track 2 caches.
                        for s_norm in called_samples:
                            rec_key = (s_norm, chrom, start, end, svtype)
                            if rec_key in seen:
                                continue
                            seen.add(rec_key)
                            if s_norm not in p_c:
                                p_c[s_norm] = {"DEL": {b: set() for b in STRATA_LIST}, "DUP": {b: set() for b in STRATA_LIST}}
                                iv_c[s_norm] = {"DEL": [], "DUP": []}
                            p_c[s_norm][svtype][sz].update(p_ov)
                            p_c[s_norm][svtype]["total"].update(p_ov)
                            iv_c[s_norm][svtype].append((chrom, start, end, sz, frozenset(p_ov)))
            except Exception:
                # Skip corrupt or truncated gzipped VCFs without aborting sibling files.
                continue
        if p_c:
            return p_c, iv_c, True

    # Signal absence explicitly so downstream SQLite fields remain NULL rather than fabricated.
    return {}, {}, False


def match_intervals_to_truth(call_intervals, truth_intervals, min_ro=0.50, min_unilat=0.50):
    """
    Exact discrete variant-level matching mirroring evaluate_caller_performance.py:
      - Bilateral reciprocal overlap >= min_ro
      - Unilateral exome containment >= min_unilat (when t_len >= c_len or ro_t >= 0.10)
      - Probe-supported overlap (shares >= 1 target probe AND ro_c >= 0.20)
    call_intervals: list of (chrom, start, end, sz, probe_frozenset)
    truth_intervals: list of (chrom, start, end, sz, probe_frozenset, truth_idx)
    Returns dict by stratum -> (tp_calls, fp_calls, detected_truth_set)
    """
    # Partition truth intervals by chromosome to avoid cross-chromosome comparisons.
    t_by_chr = collections.defaultdict(list)
    for chrom, t_start, t_end, t_sz, t_probes, t_idx in truth_intervals:
        t_by_chr[chrom].append((t_start, t_end, t_sz, t_probes, t_idx))

    tp_by_sz = {b: 0 for b in STRATA_LIST}
    fp_by_sz = {b: 0 for b in STRATA_LIST}
    det_by_sz = {b: set() for b in STRATA_LIST}

    # Evaluate every called interval against truth intervals on the same chromosome.
    for chrom, c_start, c_end, c_sz, c_probes in call_intervals:
        c_len = max(1, c_end - c_start)
        matched = False
        for t_start, t_end, t_sz, t_probes, t_idx in t_by_chr.get(chrom, ()):
            ov = min(c_end, t_end) - max(c_start, t_start)
            if ov <= 0:
                continue
            t_len = max(1, t_end - t_start)
            ro_c = ov / c_len
            ro_t = ov / t_len
            # Accept a match via bilateral RO, unilateral exome containment, or shared target probes.
            is_bilat = (ro_c >= min_ro and ro_t >= min_ro)
            is_unilat = (ro_c >= min_unilat and (t_len >= c_len or ro_t >= 0.10))
            is_probe = bool(c_probes & t_probes) and (ro_c >= 0.20)
            if is_bilat or is_unilat or is_probe:
                matched = True
                # Attribute detected truth IDs to the truth variant's own size stratum.
                det_by_sz[t_sz].add(t_idx)
                det_by_sz["total"].add(t_idx)
        # Attribute TP/FP call counts to the called interval's size stratum.
        if matched:
            tp_by_sz[c_sz] += 1
            tp_by_sz["total"] += 1
        else:
            fp_by_sz[c_sz] += 1
            fp_by_sz["total"] += 1

    return tp_by_sz, fp_by_sz, det_by_sz


# Precomputed popcount lookup table for all 6-bit caller subset bitmasks (0..63).
POPCNT = [bin(i).count("1") for i in range(64)]


def _exact_k_consensus_segments(per_caller_intervals, min_k):
    """
    Exact sweep-line consensus over per-caller intervals on a single chromosome (AUD-032).
    Merges each caller's own intervals first so no caller double-counts itself, then emits
    strictly the contiguous sub-intervals supported by >= min_k distinct callers.
    """
    events = []
    # Step 1: Collapse overlapping or abutting intervals within each individual caller.
    for ivs in per_caller_intervals:
        if not ivs:
            continue
        sorted_ivs = sorted((s, e) for s, e in ivs if e > s)
        if not sorted_ivs:
            continue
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
    if not events:
        return []
    # Process end (-1) before start (+1) at equal coordinates so abutting [a,b) and [b,c) do not fuse
    events.sort(key=lambda x: (x[0], x[1]))
    # Step 2: Sweep across coordinates and open/close segments when active caller count crosses min_k.
    active = 0
    seg_start = None
    segments = []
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


def eval_discrete_fast(subset, min_k, c_ivs_by_chr, c_ivs_flat, p_to_iv, k_supported_probes, t_by_chr, probes_lookup=None):
    """
    Exact discrete variant-level evaluation using sweep-line >= min_k intersection (AUD-032):
      - Never emits unclipped single-caller spans for min_k >= 2.
      - Computes exact sub-intervals where >= min_k distinct callers overlap, filtered to
        segments intersecting k_supported_probes.
    """
    tp_by_sz = {b: 0 for b in STRATA_LIST}
    fp_by_sz = {b: 0 for b in STRATA_LIST}
    det_by_sz = {b: set() for b in STRATA_LIST}

    # Fast path for union consensus (min_k == 1): merge overlapping calls per chromosome.
    if min_k == 1:
        chroms = set()
        for c in subset:
            chroms.update(c_ivs_by_chr[c].keys())
        for chrom in chroms:
            has_truth = chrom in t_by_chr
            # On chromosomes with no truth variants, every merged union interval is a false positive.
            if not has_truth:
                coords = []
                for c in subset:
                    lst = c_ivs_by_chr[c].get(chrom)
                    if lst:
                        coords.extend((x[0], x[1]) for x in lst)
                if not coords:
                    continue
                coords.sort()
                cur_s, cur_e = coords[0]
                for st, en in coords[1:]:
                    if st < cur_e:
                        if en > cur_e:
                            cur_e = en
                    else:
                        sz = size_bin_of(cur_e - cur_s)
                        fp_by_sz[sz] += 1
                        fp_by_sz["total"] += 1
                        cur_s, cur_e = st, en
                sz = size_bin_of(cur_e - cur_s)
                fp_by_sz[sz] += 1
                fp_by_sz["total"] += 1
            else:
                # Merge overlapping intervals alongside their unioned target probe sets before truth matching.
                ivs = []
                for c in subset:
                    lst = c_ivs_by_chr[c].get(chrom)
                    if lst:
                        ivs.extend(lst)
                if not ivs:
                    continue
                ivs.sort(key=lambda x: (x[0], x[1]))
                merged = []
                cur_s, cur_e, cur_p = ivs[0][0], ivs[0][1], set(ivs[0][2])
                for st, en, pset in ivs[1:]:
                    if st < cur_e:
                        if en > cur_e:
                            cur_e = en
                        cur_p.update(pset)
                    else:
                        merged.append((chrom, cur_s, cur_e, size_bin_of(cur_e - cur_s), frozenset(cur_p)))
                        cur_s, cur_e, cur_p = st, en, set(pset)
                merged.append((chrom, cur_s, cur_e, size_bin_of(cur_e - cur_s), frozenset(cur_p)))
                # Score merged union intervals against chromosome-local truth calls.
                tp_c, fp_c, det_c = match_intervals_to_truth(merged, t_by_chr[chrom])
                for sz in STRATA_LIST:
                    tp_by_sz[sz] += tp_c[sz]
                    fp_by_sz[sz] += fp_c[sz]
                    det_by_sz[sz].update(det_c[sz])
        return tp_by_sz, fp_by_sz, {sz: len(det_by_sz[sz]) for sz in STRATA_LIST}

    # min_k >= 2: exact >= min_k clipped consensus segments via sweep-line (AUD-032)
    if not k_supported_probes:
        return tp_by_sz, fp_by_sz, {sz: 0 for sz in STRATA_LIST}
    # Gather only caller intervals touching at least one probe supported by >= min_k callers.
    by_chr_callers = collections.defaultdict(lambda: collections.defaultdict(list))
    for c in subset:
        idx_map = p_to_iv[c]
        if not idx_map:
            continue
        hit_ids = set()
        for p in k_supported_probes:
            lst = idx_map.get(p)
            if lst:
                hit_ids.update(lst)
        ivs_c = c_ivs_flat[c]
        for idx in hit_ids:
            chrom, st, en, sz, pset = ivs_c[idx]
            by_chr_callers[chrom][c].append((st, en))

    # Run the per-chromosome sweep-line consensus and score resulting clipped segments.
    for chrom, caller_dict in by_chr_callers.items():
        if len(caller_dict) < min_k:
            continue
        segs = _exact_k_consensus_segments(list(caller_dict.values()), min_k)
        if not segs:
            continue
        # Fast FP accounting when the chromosome carries no truth calls.
        if chrom not in t_by_chr:
            for st, en in segs:
                if probes_lookup is not None:
                    p_ov = get_probe_indices(chrom, st, en, probes_lookup) & k_supported_probes
                    if not p_ov:
                        continue
                sz = size_bin_of(en - st)
                fp_by_sz[sz] += 1
                fp_by_sz["total"] += 1
        else:
            # Retain only consensus segments backed by at least one k-supported capture probe.
            merged = []
            for st, en in segs:
                p_ov = (
                    (get_probe_indices(chrom, st, en, probes_lookup) & k_supported_probes)
                    if probes_lookup is not None else k_supported_probes
                )
                if not p_ov:
                    continue
                merged.append((chrom, st, en, size_bin_of(en - st), frozenset(p_ov)))
            if merged:
                tp_c, fp_c, det_c = match_intervals_to_truth(merged, t_by_chr[chrom])
                for sz in STRATA_LIST:
                    tp_by_sz[sz] += tp_c[sz]
                    fp_by_sz[sz] += fp_c[sz]
                    det_by_sz[sz].update(det_c[sz])

    return tp_by_sz, fp_by_sz, {sz: len(det_by_sz[sz]) for sz in STRATA_LIST}


def _hash_full_file(h, path):
    """Stream an entire file into a hashlib digest object in 1 MiB chunks."""
    with open(path, "rb") as fh:
        while True:
            blk = fh.read(1 << 20)
            if not blk:
                break
            h.update(blk)


def suite_stage2_fingerprint(comp_dir, is_mos, id_map=None, allowed_samples=None, prefer_stage2=True, merger=""):
    """Computes an exact full-file SHA-256 content fingerprint of a suite's caller + Stage 4 merged BEDs (AUD-032)."""
    h = hashlib.sha256()
    # Salt the digest with target-BED mode, stage preference, and merger name to avoid cache collisions.
    h.update((b"MOS:" if is_mos else b"CTRL:") + (b"S2:" if prefer_stage2 else b"S1:") + f"M={merger}:".encode())
    for c in RAW_CALLERS:
        if prefer_stage2:
            cand2 = sorted(glob.glob(os.path.join(comp_dir, f"2_quality_filtered_{c}_*_callset.bed")))
            cand1 = sorted(glob.glob(os.path.join(comp_dir, f"1_raw_{c}_*_callset.bed")))
            chosen = None
            tag = "MISSING"
            if cand2 and os.path.getsize(cand2[0]) > 0:
                # Mirror parse_suite_callers >= 10 sample guard
                s_seen = set()
                with open(cand2[0], "r", encoding="utf-8", errors="replace") as fh:
                    for ln in fh:
                        if ln and ln[0] != "#":
                            parts = ln.rstrip("\n").split("\t")
                            if len(parts) >= 5:
                                s_seen.add(parts[4].strip())
                                if len(s_seen) >= 10:
                                    break
                if len(s_seen) >= 10 or not cand1:
                    chosen = cand2[0]
                    tag = "S2"
            # Fall back to Stage 1 multi-sample BED when Stage 2 failed the sample-coverage guard.
            if chosen is None and cand1 and os.path.getsize(cand1[0]) > 0:
                chosen = cand1[0]
                tag = "S1"
            if chosen is not None:
                h.update(f"{c}:{tag}:".encode())
                _hash_full_file(h, chosen)
            else:
                h.update(f"{c}:MISSING".encode())
        else:
            # Stage-1 mode: hash every selected per-sample BED file in deterministic sample order.
            cand = sorted(f for f in glob.glob(os.path.join(comp_dir, f"1_raw_{c}_*.bed")) if not f.endswith("callset.bed"))
            if cand:
                by_sample = {}
                for bf in cand:
                    s_raw = os.path.basename(bf).split("_")[-1].split(".")[0]
                    s_norm = id_map.get(s_raw, s_raw) if id_map else s_raw
                    if allowed_samples is not None and s_norm not in allowed_samples:
                        continue
                    if s_norm not in by_sample:
                        by_sample[s_norm] = bf
                h.update(f"{c}:PS:{len(by_sample)}:".encode())
                for s_norm in sorted(by_sample.keys()):
                    bf = by_sample[s_norm]
                    h.update(f"{s_norm}:{os.path.getsize(bf)}:".encode())
                    if os.path.getsize(bf) > 0:
                        _hash_full_file(h, bf)
            else:
                # Fallback when only a combined Stage-1 multi-sample callset BED exists.
                cand = sorted(glob.glob(os.path.join(comp_dir, f"1_raw_{c}_*_callset.bed")))
                if cand and os.path.exists(cand[0]):
                    h.update(f"{c}:CS:{os.path.getsize(cand[0])}:".encode())
                    _hash_full_file(h, cand[0])
                else:
                    h.update(f"{c}:MISSING".encode())

    # Include Stage 4/6 intra-sample merged BED so Truvari vs SURVIVOR suites never collide (AUD-032)
    merged_cand = sorted(glob.glob(os.path.join(comp_dir, "4_merged_intrasample*_callset.bed")))
    if merged_cand and os.path.getsize(merged_cand[0]) > 0:
        h.update(b"STAGE4_MERGED:")
        _hash_full_file(h, merged_cand[0])
    else:
        h.update(b"STAGE4_MERGED:MISSING")
    return h.hexdigest()


def evaluate_suite_all_combos(
    suite_dir,
    is_mos,
    id_map,
    probes_lookup,
    total_p,
    truth_probe_cache,
    truth_iv_cache,
    dragen_p_cache,
    dragen_iv_cache,
    all_subsets,
    ensemble_memo=None,
    prefer_stage2=True,
    restrict_to_truth_samples=False,
    merger="",
):
    """
    Evaluates a single suite's caller BEDs across all 194 configurations for BOTH Track 1 (Probes)
    and Track 2 (Discrete Variants). Uses exact full-file SHA-256 memoization including
    Stage 4 `4_merged_intrasample` callsets so Truvari vs SURVIVOR suites reflect true merger output.
    """
    comp_dir = os.path.join(suite_dir, "evaluate-results", "comparative")
    # Build a content-addressed cache key so suites with byte-identical caller inputs skip recomputation.
    allowed_fp = set(truth_probe_cache.keys()) if restrict_to_truth_samples else None
    fp_key = (
        suite_stage2_fingerprint(
            comp_dir, is_mos, id_map=id_map, allowed_samples=allowed_fp,
            prefer_stage2=prefer_stage2, merger=merger,
        ),
        restrict_to_truth_samples,
    ) if ensemble_memo is not None else None

    if fp_key is not None and fp_key in ensemble_memo:
        # Reuse cached ensemble, DRAGEN, and Stage 4 metrics; CatBoost is still parsed per suite below.
        cached = ensemble_memo[fp_key]
        acc_p = cached["ensemble_p"]
        acc_v = cached["ensemble_v"]
        acc_drag_p = cached["dragen_p"]
        acc_drag_v = cached["dragen_v"]
        acc_stage4_p = cached.get("stage4_merged_p")
        acc_stage4_v = cached.get("stage4_merged_v")
        cohort_samples = cached["cohort_samples"]
        truth_counts = cached["truth_counts"]
        stage_used = cached["stage_used"]
    else:
        # Parse all six callers and determine the exact evaluated sample universe for this suite.
        allowed = set(truth_probe_cache.keys()) if restrict_to_truth_samples else None
        p_cache, iv_cache, stage_used = parse_suite_callers(comp_dir, id_map, probes_lookup, prefer_stage2=prefer_stage2, allowed_samples=allowed)
        called_samples = set().union(*[set(p_cache[c].keys()) for c in RAW_CALLERS])
        if not called_samples:
            return None
        if restrict_to_truth_samples:
            cohort_samples = sorted(called_samples.intersection(set(truth_probe_cache.keys())))
        else:
            cohort_samples = sorted(called_samples)
        if not cohort_samples:
            return None

        # Count ground-truth discrete CNVs across the active cohort samples for every (type, stratum).
        truth_counts = collections.defaultdict(int)
        for s in cohort_samples:
            for t in ("DEL", "DUP"):
                for _, _, _, t_sz, _, _ in truth_iv_cache.get(s, {}).get(t, []):
                    truth_counts[(t, t_sz)] += 1
                    truth_counts[(t, "total")] += 1
                    truth_counts[("Total CNVs", t_sz)] += 1
                    truth_counts[("Total CNVs", "total")] += 1

        # Accumulators hold [TP, FP, FN, TN] for Track 1 probes and [TP_calls, FP_calls, Det_truth, Tot_truth] for Track 2.
        acc_p = collections.defaultdict(lambda: [0, 0, 0, 0])
        acc_v = collections.defaultdict(lambda: [0, 0, 0, 0])

        # Assign one bit per canonical caller and precompute each subset's 6-bit mask.
        caller_bit = {c: (1 << i) for i, c in enumerate(CANONICAL_CALLERS)}
        subset_bitmask = {sub: sum(caller_bit[c] for c in sub) for sub in all_subsets}

        # Evaluate every sample and CNV polarity (DEL, DUP) independently across all 192 combinations.
        for s in cohort_samples:
            for t in ("DEL", "DUP"):
                c_sets_total = {c: p_cache[CALLER_TO_RAW_KEY[c]].get(s, {}).get(t, {}).get("total", set()) for c in CANONICAL_CALLERS}
                c_sets_sz = {sz: {c: p_cache[CALLER_TO_RAW_KEY[c]].get(s, {}).get(t, {}).get(sz, set()) for c in CANONICAL_CALLERS} for sz in STRATA_LIST}
                c_ivs = {c: iv_cache[CALLER_TO_RAW_KEY[c]].get(s, {}).get(t, []) for c in CANONICAL_CALLERS}

                # Build 6-bit caller bitmask per probe ONCE (1,000x faster exact Track 1 histogram)
                tot_mask = {}
                for c in CANONICAL_CALLERS:
                    b = caller_bit[c]
                    for p in c_sets_total[c]:
                        tot_mask[p] = tot_mask.get(p, 0) | b

                # Fetch ground-truth probes and discrete truth intervals indexed by chromosome.
                t_p_total = truth_probe_cache.get(s, {}).get(t, {}).get("total", set())
                t_p_sz = {sz: truth_probe_cache.get(s, {}).get(t, {}).get(sz, set()) for sz in STRATA_LIST}
                t_ivs = truth_iv_cache.get(s, {}).get(t, [])
                t_by_chr = collections.defaultdict(list)
                for iv in t_ivs:
                    t_by_chr[iv[0]].append(iv)

                # Compress probe bitmasks into compact histograms for instant Track 1 TP/FP aggregation.
                tp_hist = {}
                tp_len = {}
                fp_hist = {}
                for sz in STRATA_LIST:
                    tp_len[sz] = len(t_p_sz[sz])
                    th = collections.Counter()
                    for p in t_p_sz[sz]:
                        m = tot_mask.get(p, 0)
                        if m:
                            th[m] += 1
                    tp_hist[sz] = list(th.items())

                    # False-positive probes are counted per call size stratum excluding any truth-covered probe.
                    if sz == "total":
                        sz_mask = tot_mask
                    else:
                        sz_mask = {}
                        for c in CANONICAL_CALLERS:
                            b = caller_bit[c]
                            for p in c_sets_sz[sz][c]:
                                sz_mask[p] = sz_mask.get(p, 0) | b
                    fh = collections.Counter()
                    for p, m in sz_mask.items():
                        if p not in t_p_total:
                            fh[m] += 1
                    fp_hist[sz] = list(fh.items())

                # Probes called by >=2 callers (typically <2% of tot_mask) for fast min_k >= 2 Track 2
                multi_probes = [(p, m) for p, m in tot_mask.items() if POPCNT[m] >= 2]

                # Pre-index caller intervals by chromosome and inverted probe -> idx map
                c_ivs_by_chr = {}
                p_to_iv = {}
                for c in CANONICAL_CALLERS:
                    byc = collections.defaultdict(list)
                    imap = collections.defaultdict(list)
                    for idx, (chrom, st, en, sz, pset) in enumerate(c_ivs[c]):
                        byc[chrom].append((st, en, pset))
                        for p in pset:
                            if POPCNT[tot_mask.get(p, 0)] >= 2:
                                imap[p].append(idx)
                    c_ivs_by_chr[c] = byc
                    p_to_iv[c] = imap

                # Memoise Track 2 results by active (non-empty) caller tuple to skip redundant merges.
                var_memo = {}

                for subset in all_subsets:
                    subset_sz = len(subset)
                    smask = subset_bitmask[subset]
                    active_sub = tuple(c for c in subset if c_ivs[c])

                    for min_k in range(1, subset_sz + 1):
                        # Exact Track 1 via 6-bit mask histograms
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

                        # Exact Track 2 (Discrete Variants): skip when fewer than min_k callers made any call.
                        if len(active_sub) < min_k:
                            continue
                        vkey = (active_sub, min_k)
                        if vkey in var_memo:
                            tp_sz, fp_sz, det_cnt_sz = var_memo[vkey]
                        else:
                            if min_k == 1:
                                if len(active_sub) == 1:
                                    # Fast single-caller path: no merging needed
                                    if not t_ivs:
                                        tp_sz = {b: 0 for b in STRATA_LIST}
                                        fp_sz = {b: 0 for b in STRATA_LIST}
                                        for _, _, _, c_sz, _ in c_ivs[active_sub[0]]:
                                            fp_sz[c_sz] += 1
                                            fp_sz["total"] += 1
                                        det_cnt_sz = {b: 0 for b in STRATA_LIST}
                                    else:
                                        tp_sz, fp_sz, det_sz = match_intervals_to_truth(c_ivs[active_sub[0]], t_ivs)
                                        det_cnt_sz = {b: len(det_sz[b]) for b in STRATA_LIST}
                                else:
                                    # Multi-caller union path: collapse overlapping calls across active callers.
                                    tp_sz, fp_sz, det_cnt_sz = eval_discrete_fast(
                                        active_sub, 1, c_ivs_by_chr, c_ivs, p_to_iv, None, t_by_chr, probes_lookup=probes_lookup
                                    )
                            else:
                                # Consensus path (min_k >= 2): restrict to probes supported by >= min_k callers.
                                k_supp = {p for p, m in multi_probes if POPCNT[m & smask] >= min_k}
                                tp_sz, fp_sz, det_cnt_sz = eval_discrete_fast(
                                    active_sub, min_k, c_ivs_by_chr, c_ivs, p_to_iv, k_supp, t_by_chr, probes_lookup=probes_lookup
                                )
                            var_memo[vkey] = (tp_sz, fp_sz, det_cnt_sz)
                        for sz in STRATA_LIST:
                            row_v = acc_v[(subset, min_k, t, sz)]
                            row_v[0] += tp_sz[sz]
                            row_v[1] += fp_sz[sz]
                            row_v[2] += det_cnt_sz[sz]

        # Evaluate the suite's genuine Stage 4/6 merged BED (`4_merged_intrasample*_callset.bed`)
        # as a dedicated stage-pure telemetry entry WITHOUT overwriting only (All-6, k>=1) inside
        # the Stage 2 192-combination sweep (prevents Stage 2 / Stage 4 cross-stage mixing that
        # can break k=1..6 monotonicity; full stage-by-stage x 192-combo VCF slicing lives in
        # evaluate_analytical_validity_stages_by_combo.py).
        merged_p_cache, merged_iv_cache, merged_bed_path = parse_pipeline_merged_bed(comp_dir, id_map, probes_lookup)
        acc_stage4_p = None
        acc_stage4_v = None
        # Only score Stage 4 merged BEDs that cover the active cohort adequately.
        if merged_p_cache and len(set(merged_p_cache.keys()) & set(cohort_samples)) >= min(10, len(cohort_samples)):
            acc_stage4_p = collections.defaultdict(lambda: [0, 0, 0, 0])
            acc_stage4_v = collections.defaultdict(lambda: [0, 0, 0, 0])
            for s in cohort_samples:
                for t in ("DEL", "DUP"):
                    t_p_total = truth_probe_cache.get(s, {}).get(t, {}).get("total", set())
                    t_p_sz = {sz: truth_probe_cache.get(s, {}).get(t, {}).get(sz, set()) for sz in STRATA_LIST}
                    c_p_tot = merged_p_cache.get(s, {}).get(t, {}).get("total", set())
                    for sz in STRATA_LIST:
                        c_p_str = merged_p_cache.get(s, {}).get(t, {}).get(sz, set())
                        if sz == "total":
                            tp = len(t_p_total & c_p_tot)
                            fp = len(c_p_tot - t_p_total)
                            fn = len(t_p_total - c_p_tot)
                        else:
                            tp = len(t_p_sz[sz] & c_p_tot)
                            fn = len(t_p_sz[sz] - c_p_tot)
                            fp = len(c_p_str - t_p_total)
                        tn = max(0, total_p - (tp + fp + fn))
                        row_p = acc_stage4_p[(t, sz)]
                        row_p[0] += tp
                        row_p[1] += fp
                        row_p[2] += fn
                        row_p[3] += tn
                    # Score Stage 4 discrete merged calls against sample truth intervals.
                    tp_sz, fp_sz, det_sz = match_intervals_to_truth(
                        merged_iv_cache.get(s, {}).get(t, []),
                        truth_iv_cache.get(s, {}).get(t, []),
                    )
                    for sz in STRATA_LIST:
                        row_v = acc_stage4_v[(t, sz)]
                        row_v[0] += tp_sz[sz]
                        row_v[1] += fp_sz[sz]
                        row_v[2] += len(det_sz[sz])
            # Combine DEL and DUP accumulators into Total CNVs for Stage 4 telemetry.
            for sz in STRATA_LIST:
                dp, up = acc_stage4_p[("DEL", sz)], acc_stage4_p[("DUP", sz)]
                acc_stage4_p[("Total CNVs", sz)] = [dp[i] + up[i] for i in range(4)]
                dv, uv = acc_stage4_v[("DEL", sz)], acc_stage4_v[("DUP", sz)]
                dv[3] = truth_counts[("DEL", sz)]
                uv[3] = truth_counts[("DUP", sz)]
                acc_stage4_v[("Total CNVs", sz)] = [dv[0] + uv[0], dv[1] + uv[1], dv[2] + uv[2], truth_counts[("Total CNVs", sz)]]
            stage_used["4_merged_intrasample"] = os.path.basename(merged_bed_path)

        # Sum DEL and DUP counts into Total CNVs across all 192 ensemble configurations.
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

        # Evaluate DRAGEN Germline Enrichment strictly on the exact same cohort samples and probes.
        acc_drag_p = collections.defaultdict(lambda: [0, 0, 0, 0])
        acc_drag_v = collections.defaultdict(lambda: [0, 0, 0, 0])
        for s in cohort_samples:
            for t in ("DEL", "DUP"):
                t_p_total = truth_probe_cache.get(s, {}).get(t, {}).get("total", set())
                t_p_sz = {sz: truth_probe_cache.get(s, {}).get(t, {}).get(sz, set()) for sz in STRATA_LIST}
                c_p_tot = dragen_p_cache.get(s, {}).get(t, {}).get("total", set())
                for sz in STRATA_LIST:
                    c_p_str = dragen_p_cache.get(s, {}).get(t, {}).get(sz, set())
                    if sz == "total":
                        tp = len(t_p_total & c_p_tot)
                        fp = len(c_p_tot - t_p_total)
                        fn = len(t_p_total - c_p_tot)
                    else:
                        tp = len(t_p_sz[sz] & c_p_tot)
                        fn = len(t_p_sz[sz] - c_p_tot)
                        fp = len(c_p_str - t_p_total)
                    tn = max(0, total_p - (tp + fp + fn))
                    acc_drag_p[(t, sz)][0] += tp
                    acc_drag_p[(t, sz)][1] += fp
                    acc_drag_p[(t, sz)][2] += fn
                    acc_drag_p[(t, sz)][3] += tn
                # Evaluate DRAGEN discrete variant overlap against ground truth.
                tp_sz, fp_sz, det_sz = match_intervals_to_truth(
                    dragen_iv_cache.get(s, {}).get(t, []),
                    truth_iv_cache.get(s, {}).get(t, []),
                )
                for sz in STRATA_LIST:
                    acc_drag_v[(t, sz)][0] += tp_sz[sz]
                    acc_drag_v[(t, sz)][1] += fp_sz[sz]
                    acc_drag_v[(t, sz)][2] += len(det_sz[sz])

        # Roll up DRAGEN DEL and DUP results into Total CNVs.
        for sz in STRATA_LIST:
            dp, up = acc_drag_p[("DEL", sz)], acc_drag_p[("DUP", sz)]
            acc_drag_p[("Total CNVs", sz)] = [dp[i] + up[i] for i in range(4)]
            dv, uv = acc_drag_v[("DEL", sz)], acc_drag_v[("DUP", sz)]
            dv[3] = truth_counts[("DEL", sz)]
            uv[3] = truth_counts[("DUP", sz)]
            acc_drag_v[("Total CNVs", sz)] = [dv[0] + uv[0], dv[1] + uv[1], dv[2] + uv[2], truth_counts[("Total CNVs", sz)]]

        # Store computed cohort-level accumulators in the memo table for identical sibling suites.
        if fp_key is not None:
            ensemble_memo[fp_key] = {
                "ensemble_p": acc_p,
                "ensemble_v": acc_v,
                "dragen_p": acc_drag_p,
                "dragen_v": acc_drag_v,
                "stage4_merged_p": acc_stage4_p,
                "stage4_merged_v": acc_stage4_v,
                "cohort_samples": cohort_samples,
                "truth_counts": truth_counts,
                "stage_used": stage_used,
            }

    # Evaluate genuine CatBoost outputs (NULL if empty/absent — zero synthetic fallbacks)
    cb_p_cache, cb_iv_cache, has_cb = parse_catboost_outputs(suite_dir, id_map, probes_lookup)
    acc_cb_p = None
    acc_cb_v = None
    if has_cb:
        acc_cb_p = collections.defaultdict(lambda: [0, 0, 0, 0])
        acc_cb_v = collections.defaultdict(lambda: [0, 0, 0, 0])
        for s in cohort_samples:
            for t in ("DEL", "DUP"):
                t_p_total = truth_probe_cache.get(s, {}).get(t, {}).get("total", set())
                t_p_sz = {sz: truth_probe_cache.get(s, {}).get(t, {}).get(sz, set()) for sz in STRATA_LIST}
                c_p_tot = cb_p_cache.get(s, {}).get(t, {}).get("total", set())
                for sz in STRATA_LIST:
                    c_p_str = cb_p_cache.get(s, {}).get(t, {}).get(sz, set())
                    if sz == "total":
                        tp = len(t_p_total & c_p_tot)
                        fp = len(c_p_tot - t_p_total)
                        fn = len(t_p_total - c_p_tot)
                    else:
                        tp = len(t_p_sz[sz] & c_p_tot)
                        fn = len(t_p_sz[sz] - c_p_tot)
                        fp = len(c_p_str - t_p_total)
                    tn = max(0, total_p - (tp + fp + fn))
                    acc_cb_p[(t, sz)][0] += tp
                    acc_cb_p[(t, sz)][1] += fp
                    acc_cb_p[(t, sz)][2] += fn
                    acc_cb_p[(t, sz)][3] += tn
                # Evaluate discrete CatBoost calls against sample ground truth.
                tp_sz, fp_sz, det_sz = match_intervals_to_truth(
                    cb_iv_cache.get(s, {}).get(t, []),
                    truth_iv_cache.get(s, {}).get(t, []),
                )
                for sz in STRATA_LIST:
                    acc_cb_v[(t, sz)][0] += tp_sz[sz]
                    acc_cb_v[(t, sz)][1] += fp_sz[sz]
                    acc_cb_v[(t, sz)][2] += len(det_sz[sz])
        # Combine DEL and DUP CatBoost metrics into Total CNVs.
        for sz in STRATA_LIST:
            dp, up = acc_cb_p[("DEL", sz)], acc_cb_p[("DUP", sz)]
            acc_cb_p[("Total CNVs", sz)] = [dp[i] + up[i] for i in range(4)]
            dv, uv = acc_cb_v[("DEL", sz)], acc_cb_v[("DUP", sz)]
            dv[3] = truth_counts[("DEL", sz)]
            uv[3] = truth_counts[("DUP", sz)]
            acc_cb_v[("Total CNVs", sz)] = [dv[0] + uv[0], dv[1] + uv[1], dv[2] + uv[2], truth_counts[("Total CNVs", sz)]]

    return {
        "ensemble_p": acc_p,
        "ensemble_v": acc_v,
        "dragen_p": acc_drag_p,
        "dragen_v": acc_drag_v,
        "stage4_merged_p": acc_stage4_p,
        "stage4_merged_v": acc_stage4_v,
        "catboost_p": acc_cb_p,
        "catboost_v": acc_cb_v,
        "n_samples": len(cohort_samples),
        "stage_used": stage_used,
    }


def clean_prefix(c_type, s_stratum):
    """Build a compact SQL column prefix from CNV category and size stratum labels."""
    c = "Total" if "Total" in c_type else c_type
    sz = s_stratum.split()[0].replace("-", "")
    if "Mid" in sz:
        sz = "Mid"
    elif "Small" in sz:
        sz = "Small"
    elif "Large" in sz:
        sz = "Large"
    elif "Total" in sz:
        sz = "Total"
    return f"{c}_{sz}"


def rebuild_sqlite_integer_schema(conn):
    """
    Rebuilds evaluation_grid with strict SQLite INTEGER affinity for all count columns
    (eliminating legacy TEXT-typed count strings) and dedicated Track 2 discrete variant columns.
    """
    cur = conn.cursor()
    # Inspect existing evaluation_grid column affinities to see whether migration is required.
    cur.execute("PRAGMA table_info(evaluation_grid)")
    existing_cols = {r[1]: r[2] for r in cur.fetchall()}

    needs_rebuild = (
        existing_cols.get("TP_Probes", "").upper() != "INTEGER"
        or "TP_Variants" not in existing_cols
        or "Recall_Variants" not in existing_cols
    )
    if not needs_rebuild:
        return

    # Snapshot all existing rows before dropping and recreating evaluation_grid.
    print("Migrating evaluation_grid schema to strict INTEGER counts + Track 2 Variant columns...")
    df_old = pd.read_sql_query("SELECT * FROM evaluation_grid", conn)

    # Cast legacy count columns to nullable Int64
    int_cols = ["TP_Probes", "FP_Probes", "FN_Probes", "TN_Probes", "Total_Probes", "TP", "FP", "FN", "TN"]
    for col in int_cols:
        if col in df_old.columns:
            df_old[col] = pd.to_numeric(df_old[col], errors="coerce").astype("Int64")

    # Add genuine Track 2 Variant columns initialized to NULL (to be populated by empirical evaluator)
    for col in ["TP_Variants", "FP_Variants", "FN_Variants", "Detected_Truth_Variants", "Total_Truth_Variants"]:
        if col not in df_old.columns:
            df_old[col] = pd.Series([pd.NA] * len(df_old), dtype="Int64")
    for col in ["Recall_Variants", "Precision_Variants", "F1_Variants", "F2_Variants"]:
        if col not in df_old.columns:
            df_old[col] = np.nan

    # Drop dependent views before replacing evaluation_grid
    for v in (
        "evaluation_grid_track1_probes",
        "evaluation_grid_track2_variants",
        "evaluation_grid_dual_track",
        "manifest_wide_variants",
    ):
        cur.execute(f"DROP VIEW IF EXISTS {v}")

    # Recreate evaluation_grid with explicit INTEGER/REAL SQLite column affinities.
    cur.execute("DROP TABLE IF EXISTS evaluation_grid")
    cur.execute("""
        CREATE TABLE evaluation_grid (
            Evaluation_ID INTEGER PRIMARY KEY,
            Config_ID INTEGER,
            Cohort_QC_Mode TEXT,
            Suite_ID INTEGER,
            Thesis_Suite_Code TEXT,
            Target_BED TEXT,
            Filtering_Profile TEXT,
            Merger TEXT,
            Combo_ID INTEGER,
            Caller_Type TEXT,
            Callers TEXT,
            Subset_Size INTEGER,
            Min_K INTEGER,
            CNV_Type TEXT,
            Size_Stratum TEXT,
            Stratum_Code TEXT,
            TP_Probes INTEGER,
            FP_Probes INTEGER,
            FN_Probes INTEGER,
            TN_Probes INTEGER,
            Total_Probes INTEGER,
            TP INTEGER,
            FP INTEGER,
            FN INTEGER,
            TN INTEGER,
            Recall REAL,
            Precision REAL,
            F2_Score REAL,
            MCC REAL,
            Specificity REAL,
            TPR REAL,
            TNR REAL,
            F_2 REAL,
            Matthews_Correlation_Coefficient REAL,
            False_Positive_Rate REAL,
            FPR REAL,
            False_Negative_Rate REAL,
            FNR REAL,
            TP_Variants INTEGER,
            FP_Variants INTEGER,
            FN_Variants INTEGER,
            Detected_Truth_Variants INTEGER,
            Total_Truth_Variants INTEGER,
            Recall_Variants REAL,
            Precision_Variants REAL,
            F1_Variants REAL,
            F2_Variants REAL
        )
    """)

    # Align old DataFrame columns with the newly created schema order and convert NaN/NA to SQL NULL.
    target_cols = [r[1] for r in cur.execute("PRAGMA table_info(evaluation_grid)").fetchall()]
    for col in target_cols:
        if col not in df_old.columns:
            df_old[col] = None

    df_old = df_old[target_cols]
    rows = []
    for tup in df_old.itertuples(index=False, name=None):
        rows.append(tuple(None if pd.isna(v) else (int(v) if isinstance(v, (np.integer,)) else (float(v) if isinstance(v, (np.floating,)) else v)) for v in tup))

    # Bulk-reinsert rows and recreate lookup indices for fast stratified queries.
    placeholders = ",".join(["?"] * len(target_cols))
    cur.executemany(f"INSERT INTO evaluation_grid ({','.join(target_cols)}) VALUES ({placeholders})", rows)
    cur.execute("CREATE INDEX IF NOT EXISTS idx_eval_lookup ON evaluation_grid(Thesis_Suite_Code, Cohort_QC_Mode, Callers, Min_K, Size_Stratum, CNV_Type)")
    cur.execute("CREATE INDEX IF NOT EXISTS idx_eval_config ON evaluation_grid(Config_ID)")
    conn.commit()
    print(f"Schema migration complete ({len(rows):,} rows preserved with strict INTEGER affinity).")


def _drop_object(cur, name: str):
    """Drop an existing SQLite table or view by name, regardless of object type."""
    row = cur.execute("SELECT type FROM sqlite_master WHERE name = ?", (name,)).fetchone()
    if row:
        if row[0] == "view":
            cur.execute(f"DROP VIEW {name}")
        elif row[0] == "table":
            cur.execute(f"DROP TABLE {name}")


def rebuild_wide_and_views(db_path: str):
    """Regenerates manifest_wide_probes, genuine manifest_wide_variants, and dual-track SQL views."""
    conn = sqlite3.connect(db_path)
    cur = conn.cursor()
    # Load long-format evaluation metrics and configuration metadata for pivoting.
    df_grid = pd.read_sql_query("SELECT * FROM evaluation_grid", conn)
    df_manifest = pd.read_sql_query("SELECT * FROM manifest", conn)
    meta_cols = [
        "Config_ID", "Cohort_QC_Mode", "Suite_ID", "Thesis_Suite_Code",
        "Target_BED", "Filtering_Profile", "Merger", "Combo_ID",
        "Caller_Type", "Callers", "Subset_Size", "Min_K",
    ]
    df_meta = df_manifest[meta_cols].set_index("Config_ID")
    df_grid["Prefix"] = df_grid.apply(lambda r: clean_prefix(r["CNV_Type"], r["Size_Stratum"]), axis=1)

    # Wide probes: pivot Track 1 probe counts across all 12 (CNV_Type x Size_Stratum) prefixes.
    piv_p = df_grid.pivot(index="Config_ID", columns="Prefix", values=["TP_Probes", "FP_Probes", "FN_Probes", "TN_Probes", "Total_Probes"])
    piv_p.columns = [f"{col[1]}_{col[0]}" for col in piv_p.columns]
    df_wide_p = df_meta.join(piv_p).reset_index()

    # Recompute derived probe-level rates vectorially from pivoted confusion-matrix counts.
    subcategories = [
        "DEL_Large", "DEL_Mid", "DEL_Small", "DEL_Total",
        "DUP_Large", "DUP_Mid", "DUP_Small", "DUP_Total",
        "Total_Large", "Total_Mid", "Total_Small", "Total_Total",
    ]
    extra_p = {}
    with np.errstate(divide="ignore", invalid="ignore"):
        for sub in subcategories:
            tp_c = f"{sub}_TP_Probes"
            if tp_c in df_wide_p.columns:
                tp = pd.to_numeric(df_wide_p[tp_c], errors="coerce").to_numpy(dtype=float)
                fp = pd.to_numeric(df_wide_p[f"{sub}_FP_Probes"], errors="coerce").to_numpy(dtype=float)
                fn = pd.to_numeric(df_wide_p[f"{sub}_FN_Probes"], errors="coerce").to_numpy(dtype=float)
                tn = pd.to_numeric(df_wide_p[f"{sub}_TN_Probes"], errors="coerce").to_numpy(dtype=float)
                # Preserve NaN/NULL for unevaluated configurations (e.g. suites without CatBoost output).
                has_d = np.isfinite(tp) & np.isfinite(fp) & np.isfinite(fn) & np.isfinite(tn) & ((tp + fp + fn + tn) > 0)
                tp0, fp0, fn0, tn0 = np.nan_to_num(tp), np.nan_to_num(fp), np.nan_to_num(fn), np.nan_to_num(tn)
                rec = np.where((tp0 + fn0) > 0, tp0 / (tp0 + fn0), 0.0)
                prec = np.where((tp0 + fp0) > 0, tp0 / (tp0 + fp0), 0.0)
                f2_den = 5.0 * tp0 + 4.0 * fn0 + fp0
                f2 = np.where(f2_den > 0, (5.0 * tp0) / f2_den, 0.0)
                spec = np.where((tn0 + fp0) > 0, tn0 / (tn0 + fp0), 0.0)
                fpr = np.where((tn0 + fp0) > 0, fp0 / (tn0 + fp0), 0.0)
                fnr = np.where((tp0 + fn0) > 0, fn0 / (tp0 + fn0), 0.0)
                mcc_den = np.sqrt((tp0 + fp0) * (tp0 + fn0) * (tn0 + fp0) * (tn0 + fn0))
                mcc = np.where(mcc_den > 0, ((tp0 * tn0) - (fp0 * fn0)) / mcc_den, 0.0)
                # Populate both verbose and shorthand metric column names for backward query compatibility.
                extra_p[f"{sub}_Recall"] = np.where(has_d, np.round(rec, 6), np.nan)
                extra_p[f"{sub}_Precision"] = np.where(has_d, np.round(prec, 6), np.nan)
                extra_p[f"{sub}_F_2"] = np.where(has_d, np.round(f2, 6), np.nan)
                extra_p[f"{sub}_F2"] = extra_p[f"{sub}_F_2"]
                extra_p[f"{sub}_Matthews_Correlation_Coefficient"] = np.where(has_d, np.round(mcc, 6), np.nan)
                extra_p[f"{sub}_MCC"] = extra_p[f"{sub}_Matthews_Correlation_Coefficient"]
                extra_p[f"{sub}_Specificity"] = np.where(has_d, np.round(spec, 6), np.nan)
                extra_p[f"{sub}_False_Positive_Rate"] = np.where(has_d, np.round(fpr, 6), np.nan)
                extra_p[f"{sub}_FPR"] = extra_p[f"{sub}_False_Positive_Rate"]
                extra_p[f"{sub}_False_Negative_Rate"] = np.where(has_d, np.round(fnr, 6), np.nan)
                extra_p[f"{sub}_FNR"] = extra_p[f"{sub}_False_Negative_Rate"]

    def _write_strict_wide(df_in, tbl_name):
        """Materialise a wide DataFrame into SQLite with explicit INTEGER/REAL/TEXT DDL."""
        int_exact = {"Config_ID", "Suite_ID", "Combo_ID", "Subset_Size", "Min_K"}
        int_suffixes = (
            "_TP_Probes", "_FP_Probes", "_FN_Probes", "_TN_Probes", "_Total_Probes",
            "_TP_Variants", "_FP_Variants", "_FN_Variants",
            "_Detected_Truth_Variants", "_Total_Truth_Variants",
        )
        # Classify each column into INTEGER, REAL, or TEXT affinity before creating the table.
        col_defs = []
        col_is_int = []
        for col in df_in.columns:
            if col in int_exact or col.endswith(int_suffixes):
                col_defs.append(f'"{col}" INTEGER')
                col_is_int.append(True)
            elif pd.api.types.is_numeric_dtype(df_in[col]):
                col_defs.append(f'"{col}" REAL')
                col_is_int.append(False)
            else:
                col_defs.append(f'"{col}" TEXT')
                col_is_int.append(False)
        _drop_object(cur, tbl_name)
        cur.execute(f'CREATE TABLE "{tbl_name}" ({", ".join(col_defs)})')
        # Normalise NumPy scalars and NaN values into pure Python SQLite types.
        rows = []
        for tup in df_in.itertuples(index=False, name=None):
            clean = []
            for is_i, val in zip(col_is_int, tup):
                if val is None or (isinstance(val, float) and math.isnan(val)) or pd.isna(val):
                    clean.append(None)
                elif is_i:
                    clean.append(int(round(float(val))))
                elif isinstance(val, (np.integer,)):
                    clean.append(int(val))
                elif isinstance(val, (np.floating,)):
                    clean.append(float(val))
                else:
                    clean.append(val)
            rows.append(tuple(clean))
        qcols = ",".join(f'"{c}"' for c in df_in.columns)
        ph = ",".join(["?"] * len(df_in.columns))
        cur.executemany(f'INSERT INTO "{tbl_name}" ({qcols}) VALUES ({ph})', rows)

    df_wide_p = pd.concat([df_wide_p, pd.DataFrame(extra_p, index=df_wide_p.index)], axis=1)
    _write_strict_wide(df_wide_p, "manifest_wide_probes")

    # Genuine Wide Variants Table (strict INTEGER DDL; AUD-090)
    piv_v = df_grid.pivot(
        index="Config_ID",
        columns="Prefix",
        values=["TP_Variants", "FP_Variants", "FN_Variants", "Detected_Truth_Variants", "Total_Truth_Variants", "Recall_Variants", "Precision_Variants", "F1_Variants", "F2_Variants"],
    )
    piv_v.columns = [f"{col[1]}_{col[0]}" for col in piv_v.columns]
    df_wide_v = df_meta.join(piv_v).reset_index()
    _write_strict_wide(df_wide_v, "manifest_wide_variants")

    # Index wide tables by Config_ID and Thesis_Suite_Code for downstream thesis reporting queries.
    cur.execute("CREATE INDEX IF NOT EXISTS idx_wide_config ON manifest_wide_probes(Config_ID)")
    cur.execute("CREATE INDEX IF NOT EXISTS idx_wide_suite ON manifest_wide_probes(Thesis_Suite_Code)")
    cur.execute("CREATE INDEX IF NOT EXISTS idx_wide_v_config ON manifest_wide_variants(Config_ID)")
    conn.commit()
    conn.close()

    # Re-create unified dual-track views
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import create_dual_track_benchmark_views as dtv
    dtv.setup_dual_tracks(db_path)


def main():
    """Run the dual-track stratified evaluation across all suites and synchronise SQLite + TSV outputs."""
    start_total = time.time()
    # Resolve repository, data, and benchmark SQLite paths with environment overrides.
    repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    data_dir = os.environ.get("CNV_DATA_DIR", os.path.join(repo_root, "data"))
    db_path = os.path.join(data_dir, "cnv_benchmark_manifest.sqlite")
    # Support a fast maintenance mode that rebuilds wide tables and SQL views without re-evaluating BEDs.
    if "--rebuild-views-only" in sys.argv:
        rebuild_wide_and_views(db_path)
        print(f"Rebuilt wide tables & dual-track views in {time.time() - start_total:.2f}s")
        return

    # Locate DDD-UK truth set, sample ID map, and both Sanger Control and Mosdepth capture probe BEDs.
    scratch_root = os.environ.get("CNV_SCRATCH_ROOT", os.path.join(repo_root, "scratch"))
    ddd_root = os.environ.get("DDD_UK_DATA_ROOT", os.path.join(scratch_root, "DECIPHERING_DD_DATA", "DDD_UK_DATA"))
    map_file = os.environ.get(
        "SAMPLE_MAP_FILE",
        os.path.join(ddd_root, "DDDUK-MAP", "EGAF-EGAN-ddduk.map"),
    )
    if not os.path.exists(map_file):
        map_file = os.path.join(ddd_root, "DDDUK-MAP", "sample_mapping.map")
    truth_bed = os.environ.get(
        "DDD_TRUTH_BED",
        os.path.join(ddd_root, "ddduk-truthset-cnvs", "hg38-ddduk-ega-cnv-truthset.bed"),
    )
    probes_ctrl_bed = os.environ.get("PROBES_CTRL_BED", "/path/to/references/ddd/data/resources/canoes/probes_sanger.bed")
    probes_mos_bed = os.environ.get(
        "PROBES_MOS_BED",
        os.path.join(scratch_root, "qc-gated-cnv-combiner", "mosdepth_consensus", "consensus_bed", "ddduk_karyotypic_consensus.bed"),
    )

    # Prepare the output directory for the master stratified dual-track TSV.
    out_dir = os.path.join(data_dir, "pipeline_results")
    os.makedirs(out_dir, exist_ok=True)
    out_tsv = os.path.join(out_dir, "all_suites_combinations_stratified_metrics.tsv")

    print("==================================================================")
    print("MASTER CNV DUAL-TRACK COMBINATORIAL STRATIFIED BENCHMARKING ENGINE")
    print("==================================================================")
    id_map = load_map_file(map_file)
    n_ctrl, ctrl_lookup, _ = load_probes(probes_ctrl_bed)
    n_mos, mos_lookup, _ = load_probes(probes_mos_bed)
    print(f"Loaded Sanger Control BED ({n_ctrl:,} probes) & Mosdepth BED ({n_mos:,} probes)")

    # Load and normalise the gold-standard DDD-UK truth set BED.
    truth_df = pd.read_csv(truth_bed, sep="\t", header=None, comment="#", usecols=[0, 1, 2, 3, 4])
    truth_df.columns = ["chr", "start", "end", "type", "sample"]
    truth_df["chr"] = truth_df["chr"].apply(norm_chrom)
    truth_df["type"] = truth_df["type"].apply(norm_type)
    truth_df["sample_norm"] = truth_df["sample"].apply(lambda s: id_map.get(str(s).strip(), str(s).strip()))
    truth_df["length"] = truth_df["end"] - truth_df["start"]

    # Pre-build Track 1 probe truth caches and Track 2 discrete interval truth caches
    truth_p_ctrl, truth_p_mos = {}, {}
    truth_iv_ctrl, truth_iv_mos = {}, {}
    for sample, s_grp in truth_df.groupby("sample_norm"):
        truth_p_ctrl[sample] = {"DEL": {b: set() for b in STRATA_LIST}, "DUP": {b: set() for b in STRATA_LIST}}
        truth_p_mos[sample] = {"DEL": {b: set() for b in STRATA_LIST}, "DUP": {b: set() for b in STRATA_LIST}}
        truth_iv_ctrl[sample] = {"DEL": [], "DUP": []}
        truth_iv_mos[sample] = {"DEL": [], "DUP": []}
        for t_idx, r in s_grp.iterrows():
            c_type = r["type"]
            if c_type not in ("DEL", "DUP"):
                continue
            chrom = r["chr"]
            st, en = int(r["start"]), int(r["end"])
            sz = size_bin_of(en - st)
            # Project each truth CNV independently onto Control and Mosdepth target beds.
            p_c = get_probe_indices(chrom, st, en, ctrl_lookup)
            p_m = get_probe_indices(chrom, st, en, mos_lookup)
            if p_c:
                truth_p_ctrl[sample][c_type][sz].update(p_c)
                truth_p_ctrl[sample][c_type]["total"].update(p_c)
                truth_iv_ctrl[sample][c_type].append((chrom, st, en, sz, frozenset(p_c), int(t_idx)))
            if p_m:
                truth_p_mos[sample][c_type][sz].update(p_m)
                truth_p_mos[sample][c_type]["total"].update(p_m)
                truth_iv_mos[sample][c_type].append((chrom, st, en, sz, frozenset(p_m), int(t_idx)))

    # Enumerate the 194 canonical configurations: 192 local ensembles + DRAGEN + 6-Caller Union + CatBoost.
    caller_entries = []
    combo_id = 1
    for min_k in range(1, len(CANONICAL_CALLERS) + 1):
        for subset_size in range(min_k, len(CANONICAL_CALLERS) + 1):
            for subset in itertools.combinations(CANONICAL_CALLERS, subset_size):
                caller_entries.append((combo_id, ",".join(subset), subset_size, min_k, "Ensemble"))
                combo_id += 1
    caller_entries.append((combo_id, "DRAGEN Germline Enrichment", 1, 1, "Standalone"))
    combo_id += 1
    caller_entries.append((combo_id, "6-Caller Union + CatBoost (CANOES, CLAMMS, XHMM, CNVkit, GATK-gCNV, ExomeDepth)", 6, 1, "ML-Prioritised"))

    # Pre-enumerate all 63 non-empty subsets of the six local callers.
    all_subsets = [c_tuple for r in range(1, 7) for c_tuple in itertools.combinations(CANONICAL_CALLERS, r)]

    # Pre-parse DRAGEN calls (0-based converted!)
    dragen_root = os.environ.get(
        "DRAGEN_E2E_DIR",
        os.path.join(os.path.dirname(repo_root), "external_dragen_eval", "ddd-test", "100x-ddduk-run", "filter-merge-freq", "results_e2e_comparison"),
    )
    dragen_ctrl_p, dragen_ctrl_iv = parse_dragen_csv(
        os.path.join(dragen_root, "Control", "cohort_merged", "DDD_Cohort_Rare_CNVs.csv"),
        id_map, ctrl_lookup,
    )
    dragen_mos_p, dragen_mos_iv = parse_dragen_csv(
        os.path.join(dragen_root, "Mosdepth", "cohort_merged", "DDD_Cohort_Rare_CNVs.csv"),
        id_map, mos_lookup,
    )

    # Root result directories for the harmonised, original QC-gated, penalised, and un-gated regimes.
    p_harm = os.path.join(scratch_root, "probe-length-harmonised-12-suites")
    p_orig = os.path.join(scratch_root, "qc-gated-cnv-combiner")
    p_asym = os.path.join(scratch_root, "asymmetric-penalised-12-suites-90samples")
    p_noqc = os.path.join(scratch_root, "2-test-cnv-caller-combiner")

    def resolve_dir(base_primary, base_fallback, rel_path):
        """Return the primary suite directory when comparative outputs exist, else try the fallback root."""
        p1 = os.path.join(base_primary, rel_path)
        if os.path.isdir(os.path.join(p1, "evaluate-results", "comparative")):
            return p1
        if base_fallback:
            p2 = os.path.join(base_fallback, rel_path)
            if os.path.isdir(os.path.join(p2, "evaluate-results", "comparative")):
                return p2
        return p1

    # Define the 12 experimental suites: 2 BED targets x 3 filter profiles x 2 merging engines.
    suite_specs = [
        ("Suite A1", "control/balanced_truvari", False, "Truvari", "Balanced"),
        ("Suite A2", "control/balanced_survivor", False, "SURVIVOR", "Balanced"),
        ("Suite A3", "control/max_sens_truvari", False, "Truvari", "Max Sensitivity"),
        ("Suite A4", "control/max_sens_survivor", False, "SURVIVOR", "Max Sensitivity"),
        ("Suite A5", "control/high_prec_truvari", False, "Truvari", "High Precision"),
        ("Suite A6", "control/high_prec_survivor", False, "SURVIVOR", "High Precision"),
        ("Suite B1", "mosdepth/balanced_truvari", True, "Truvari", "Balanced"),
        ("Suite B2", "mosdepth/balanced_survivor", True, "SURVIVOR", "Balanced"),
        ("Suite B3", "mosdepth/max_sens_truvari", True, "Truvari", "Max Sensitivity"),
        ("Suite B4", "mosdepth/max_sens_survivor", True, "SURVIVOR", "Max Sensitivity"),
        ("Suite B5", "mosdepth/high_prec_truvari", True, "Truvari", "High Precision"),
        ("Suite B6", "mosdepth/high_prec_survivor", True, "SURVIVOR", "High Precision"),
    ]

    # Restrict to truth-set samples by default so cohort denominators stay apples-to-apples across regimes.
    restrict_default = "--all-called-samples" not in sys.argv
    regimes = [
        # (qc_mode, primary_dir, fallback_dir, prefer_stage2, restrict_to_truth_samples)
        # Harmonised across all 3 regimes (D4-03 / D4-08) so Cohort QC Enabled, Penalised,
        # and Disabled share identical sample-universe semantics (pass --all-called-samples to disable).
        ("Cohort QC Enabled", p_harm, p_orig, True, restrict_default),
        ("Cohort QC Penalised", p_asym, None, True, restrict_default),
        ("Cohort QC Disabled", p_noqc, None, True, restrict_default),
    ]

    # Evaluate every available (regime x suite) pair and collect long-format dual-track rows.
    all_metric_rows = []
    ensemble_memo = {}
    for qc_mode, base_pri, base_fb, use_s2, only_truth_samps in regimes:
        for thesis_code, rel_path, is_mos, merger, profile in suite_specs:
            sdir = resolve_dir(base_pri, base_fb, rel_path)
            comp_dir = os.path.join(sdir, "evaluate-results", "comparative")
            if not os.path.isdir(comp_dir):
                continue
            t0 = time.time()
            res = evaluate_suite_all_combos(
                suite_dir=sdir,
                is_mos=is_mos,
                id_map=id_map,
                probes_lookup=mos_lookup if is_mos else ctrl_lookup,
                total_p=n_mos if is_mos else n_ctrl,
                truth_probe_cache=truth_p_mos if is_mos else truth_p_ctrl,
                truth_iv_cache=truth_iv_mos if is_mos else truth_iv_ctrl,
                dragen_p_cache=dragen_mos_p if is_mos else dragen_ctrl_p,
                dragen_iv_cache=dragen_mos_iv if is_mos else dragen_ctrl_iv,
                all_subsets=all_subsets,
                ensemble_memo=ensemble_memo,
                prefer_stage2=use_s2,
                restrict_to_truth_samples=only_truth_samps,
                merger=merger,
            )
            if res is None:
                continue
            print(f"  Evaluated {qc_mode:20s} | {thesis_code} (N={res['n_samples']}, CB={'YES' if res['catboost_p'] else 'NULL'}) in {time.time()-t0:.2f}s")

            # Format rows for all 194 configurations across all 3 CNV types and 4 size strata.
            for combo_id, caller_str, subset_sz, min_k, caller_type in caller_entries:
                rule_str = (
                    "Single (k=1)" if subset_sz == 1 else
                    ("Union (k>=1)" if min_k == 1 else
                     (f"Unanimous (k={min_k})" if min_k == subset_sz else f"Consensus (k>={min_k})"))
                )
                for c_type in ("DEL", "DUP", "Total CNVs"):
                    for sz in STRATA_LIST:
                        if caller_type == "Ensemble":
                            st_key = (tuple(caller_str.split(",")), min_k, c_type, sz)
                            tp_p, fp_p, fn_p, tn_p = res["ensemble_p"][st_key]
                            tp_v, fp_v, det_v, tot_tv = res["ensemble_v"][st_key]
                        elif caller_type == "Standalone":
                            tp_p, fp_p, fn_p, tn_p = res["dragen_p"][(c_type, sz)]
                            tp_v, fp_v, det_v, tot_tv = res["dragen_v"][(c_type, sz)]
                        else:
                            # Emit explicit None/NULL rows whenever genuine CatBoost predictions are absent.
                            if res["catboost_p"] is None:
                                all_metric_rows.append({
                                    "Thesis_Suite_Code": thesis_code,
                                    "Cohort_QC_Mode": qc_mode,
                                    "Target_BED": "Mosdepth Consensus" if is_mos else "Sanger Control",
                                    "Merger": merger,
                                    "Filter_Profile": profile,
                                    "Combo_ID": combo_id,
                                    "Caller_Type": caller_type,
                                    "Callers": caller_str,
                                    "Subset_Size": subset_sz,
                                    "Min_K": min_k,
                                    "Rule": rule_str,
                                    "CNV_Type": c_type,
                                    "Size_Stratum": STRATA_MAP[sz],
                                    "TP_Probes": None, "FP_Probes": None, "FN_Probes": None, "TN_Probes": None, "Total_Probes": None,
                                    "Recall": None, "Precision": None, "F2": None, "MCC": None, "Specificity": None,
                                    "TPR": None, "TNR": None, "FPR": None, "FNR": None,
                                    "TP_Variants": None, "FP_Variants": None, "FN_Variants": None,
                                    "Detected_Truth_Variants": None, "Total_Truth_Variants": None,
                                    "Recall_Variants": None, "Precision_Variants": None, "F1_Variants": None, "F2_Variants": None,
                                })
                                continue
                            tp_p, fp_p, fn_p, tn_p = res["catboost_p"][(c_type, sz)]
                            tp_v, fp_v, det_v, tot_tv = res["catboost_v"][(c_type, sz)]

                        # Compute Track 1 and Track 2 derived metrics and append the unified row.
                        mp = compute_probe_metrics(tp_p, fp_p, fn_p, tn_p)
                        mv = compute_variant_metrics(tp_v, fp_v, det_v, tot_tv)
                        all_metric_rows.append({
                            "Thesis_Suite_Code": thesis_code,
                            "Cohort_QC_Mode": qc_mode,
                            "Target_BED": "Mosdepth Consensus" if is_mos else "Sanger Control",
                            "Merger": merger,
                            "Filter_Profile": profile,
                            "Combo_ID": combo_id,
                            "Caller_Type": caller_type,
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
                            "Recall": round(mp["Recall"], 6),
                            "Precision": round(mp["Precision"], 6),
                            "F2": round(mp["F2"], 6),
                            "MCC": round(mp["MCC"], 6),
                            "Specificity": round(mp["Specificity"], 6),
                            "TPR": round(mp["TPR"], 6),
                            "TNR": round(mp["TNR"], 6),
                            "FPR": round(mp["FPR"], 6),
                            "FNR": round(mp["FNR"], 6),
                            "TP_Variants": mv["TP_Variants"],
                            "FP_Variants": mv["FP_Variants"],
                            "FN_Variants": mv["FN_Variants"],
                            "Detected_Truth_Variants": mv["Detected_Truth_Variants"],
                            "Total_Truth_Variants": mv["Total_Truth_Variants"],
                            "Recall_Variants": round(mv["Recall_Variants"], 6),
                            "Precision_Variants": round(mv["Precision_Variants"], 6),
                            "F1_Variants": round(mv["F1_Variants"], 6),
                            "F2_Variants": round(mv["F2_Variants"], 6),
                        })

            # Emit dedicated Stage 4 Pipeline-Merged empirical rows so Truvari vs SURVIVOR
            # merger differences are preserved transparently (D4-03) without breaking Stage 2 monotonicity.
            if res.get("stage4_merged_p") is not None and res.get("stage4_merged_v") is not None:
                for c_type in ("DEL", "DUP", "Total CNVs"):
                    for sz in STRATA_LIST:
                        tp_p, fp_p, fn_p, tn_p = res["stage4_merged_p"][(c_type, sz)]
                        tp_v, fp_v, det_v, tot_tv = res["stage4_merged_v"][(c_type, sz)]
                        mp = compute_probe_metrics(tp_p, fp_p, fn_p, tn_p)
                        mv = compute_variant_metrics(tp_v, fp_v, det_v, tot_tv)
                        all_metric_rows.append({
                            "Thesis_Suite_Code": thesis_code,
                            "Cohort_QC_Mode": qc_mode,
                            "Target_BED": "Mosdepth Consensus" if is_mos else "Sanger Control",
                            "Merger": merger,
                            "Filter_Profile": profile,
                            "Combo_ID": 195,
                            "Caller_Type": "Stage4_Merged",
                            "Callers": f"Stage4_Merged ({merger})",
                            "Subset_Size": 6,
                            "Min_K": 1,
                            "Rule": f"Pipeline Stage 4 ({merger})",
                            "CNV_Type": c_type,
                            "Size_Stratum": STRATA_MAP[sz],
                            "TP_Probes": int(tp_p),
                            "FP_Probes": int(fp_p),
                            "FN_Probes": int(fn_p),
                            "TN_Probes": int(tn_p),
                            "Total_Probes": int(tp_p + fp_p + fn_p + tn_p),
                            "Recall": round(mp["Recall"], 6),
                            "Precision": round(mp["Precision"], 6),
                            "F2": round(mp["F2"], 6),
                            "MCC": round(mp["MCC"], 6),
                            "Specificity": round(mp["Specificity"], 6),
                            "TPR": round(mp["TPR"], 6),
                            "TNR": round(mp["TNR"], 6),
                            "FPR": round(mp["FPR"], 6),
                            "FNR": round(mp["FNR"], 6),
                            "TP_Variants": mv["TP_Variants"],
                            "FP_Variants": mv["FP_Variants"],
                            "FN_Variants": mv["FN_Variants"],
                            "Detected_Truth_Variants": mv["Detected_Truth_Variants"],
                            "Total_Truth_Variants": mv["Total_Truth_Variants"],
                            "Recall_Variants": round(mv["Recall_Variants"], 6),
                            "Precision_Variants": round(mv["Precision_Variants"], 6),
                            "F1_Variants": round(mv["F1_Variants"], 6),
                            "F2_Variants": round(mv["F2_Variants"], 6),
                        })

    # Write the full stratified benchmark metrics table to TSV.
    df_all = pd.DataFrame(all_metric_rows)
    df_all.to_csv(out_tsv, sep="\t", index=False)
    print(f"\nSaved master stratified dual-track TSV ({len(df_all):,} rows): {out_tsv}")

    # Synchronise the SQLite benchmark manifest when present, enforcing strict INTEGER schema types.
    if os.path.exists(db_path):
        conn = sqlite3.connect(db_path)
        rebuild_sqlite_integer_schema(conn)
        cur = conn.cursor()

        def _val(v, is_int=False):
            """Convert pandas/NumPy scalars to native Python int/float or SQL None."""
            if v is None or pd.isna(v):
                return None
            return int(v) if is_int else float(v)

        # Build parameterised UPDATE tuples keyed by suite, regime, callers, min_k, stratum, and CNV type.
        update_rows = []
        for r in df_all.to_dict("records"):
            update_rows.append((
                _val(r["TP_Probes"], True), _val(r["FP_Probes"], True), _val(r["FN_Probes"], True), _val(r["TN_Probes"], True), _val(r["Total_Probes"], True),
                # Store probe-level counts in legacy TP/FP/FN/TN so they stay 100% consistent with
                # probe-level Recall..FNR on the same row (while discrete variant counts stay in *_Variants).
                _val(r["TP_Probes"], True), _val(r["FP_Probes"], True), _val(r["FN_Probes"], True), _val(r["TN_Probes"], True),
                _val(r["Recall"]), _val(r["Precision"]), _val(r["F2"]), _val(r["F2"]),
                _val(r["MCC"]), _val(r["MCC"]), _val(r["Specificity"]), _val(r["TPR"]), _val(r["TNR"]),
                _val(r["FPR"]), _val(r["FPR"]), _val(r["FNR"]), _val(r["FNR"]),
                _val(r["TP_Variants"], True), _val(r["FP_Variants"], True), _val(r["FN_Variants"], True),
                _val(r["Detected_Truth_Variants"], True), _val(r["Total_Truth_Variants"], True),
                _val(r["Recall_Variants"]), _val(r["Precision_Variants"]), _val(r["F1_Variants"]), _val(r["F2_Variants"]),
                str(r["Thesis_Suite_Code"]), str(r["Cohort_QC_Mode"]), str(r["Callers"]), int(r["Min_K"]),
                str(r["Size_Stratum"]), str(r["CNV_Type"]),
            ))

        # Apply bulk UPDATE into evaluation_grid and rebuild downstream wide tables and views.
        cur.executemany("""
            UPDATE evaluation_grid
            SET TP_Probes = ?, FP_Probes = ?, FN_Probes = ?, TN_Probes = ?, Total_Probes = ?,
                TP = ?, FP = ?, FN = ?, TN = ?,
                Recall = ?, Precision = ?, F2_Score = ?, F_2 = ?,
                MCC = ?, Matthews_Correlation_Coefficient = ?, Specificity = ?, TPR = ?, TNR = ?,
                False_Positive_Rate = ?, FPR = ?, False_Negative_Rate = ?, FNR = ?,
                TP_Variants = ?, FP_Variants = ?, FN_Variants = ?,
                Detected_Truth_Variants = ?, Total_Truth_Variants = ?,
                Recall_Variants = ?, Precision_Variants = ?, F1_Variants = ?, F2_Variants = ?
            WHERE Thesis_Suite_Code = ?
              AND Cohort_QC_Mode = ?
              AND Callers = ?
              AND Min_K = ?
              AND Size_Stratum = ?
              AND CNV_Type = ?
        """, update_rows)
        conn.commit()
        print(f"Updated evaluation_grid in SQLite ({cur.rowcount:,} rows matched).")
        conn.close()
        rebuild_wide_and_views(db_path)

    print(f"Total dual-track evaluation engine runtime: {time.time() - start_total:.2f}s")


if __name__ == "__main__":
    main()
