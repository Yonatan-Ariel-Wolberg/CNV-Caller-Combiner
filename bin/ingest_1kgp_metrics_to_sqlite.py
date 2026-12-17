#!/usr/bin/env python3
"""
ingest_1kgp_metrics_to_sqlite.py

Builds and dynamically populates the dedicated 1000 Genomes Project (1KGP)
African Exome Transferability Benchmark Database (1kgp_benchmark_manifest.sqlite).

STRICT INVARIANT:
This database strictly represents the Analytical Validity stages of the workflow:
  - Stage 3: Raw CNV Calling (1_raw)
  - Stage 4: Tool-Specific Quality Filtering (2_quality_filtered)
  - Stage 5: Quality Normalisation (3_normalised)
  - Stage 6: Consensus Ensembles / Merging (4_merged_intrasample; Optimal Quadrumvirate k>=2 and 6-Caller Union k>=1)
  - Stage 12: In Silico Validated ML Prioritisation (6-Caller Union + CatBoost Pathway B)

It EXPLICITLY EXCLUDES all Clinical Utility stages (Stages 13-17):
  - Stage 13: Internal Allele Frequency Filtering (8_af_filtered)
  - Stage 14: AnnotSV Gene/Variant Annotation (9_annotsv_annotated)
  - Stage 15: ClassifyCNV ACMG Pathogenicity Scoring (10_classifycnv_scored)
  - Stages 16-17: SeeNV & IGV Visualisation Reports
"""

import os
import sys
import glob
import bisect
import math
import argparse
import collections
import sqlite3
import numpy as np
import pandas as pd

# Add sibling bin/ directory to sys.path so shared interval-index helpers can be imported.
_BIN_DIR = os.path.dirname(os.path.abspath(__file__))
if _BIN_DIR not in sys.path:
    sys.path.insert(0, _BIN_DIR)
# Prefer the exact IntervalIndex binary-search helper when available.
try:
    from lib.interval_utils import IntervalIndex
except Exception:
    IntervalIndex = None

# Default input and output paths for the 1KGP African exome transferability benchmark.
DEFAULT_RESULTS_DIR = "/path/to/workspace/1kgp_transferability_results/cnv_calling"
DEFAULT_MANIFEST = "/path/to/workspace/1kgp_exomes_fastq/sample_fastq_manifest.tsv"
DEFAULT_TRUTH_BED = "/path/to/workspace/1kgp_exomes_fastq/truthset/1kgp-100-exome-cnv-truthset.hg38.bed"
DEFAULT_TARGET_BED = "/path/to/workspace/1kgp_exomes_fastq/20130108.exome.targets.hg38.merged.bed"
DEFAULT_OUT_DB = "/path/to/workspace/1kgp_transferability_results/1kgp_benchmark_manifest.sqlite"
DEFAULT_HOME_DB = "/path/to/CNV-Caller-Combiner/data/1kgp_benchmark_manifest.sqlite"

# Five 1KGP African sub-populations plus the pooled Combined (All AFR) cohort stratum.
POPULATIONS = ["YRI", "ESN", "LWK", "GWD", "MSL", "Combined (All AFR)"]

# All 12 canonical (CNV polarity x size stratum) evaluation buckets.
STRATA_COMBINATIONS = [
    ("DEL", "Small (<10 kb)"),
    ("DEL", "Mid-Size (10-100 kb)"),
    ("DEL", "Large (>=100 kb)"),
    ("DEL", "Total CNVs"),
    ("DUP", "Small (<10 kb)"),
    ("DUP", "Mid-Size (10-100 kb)"),
    ("DUP", "Large (>=100 kb)"),
    ("DUP", "Total CNVs"),
    ("Total CNVs", "Small (<10 kb)"),
    ("Total CNVs", "Mid-Size (10-100 kb)"),
    ("Total CNVs", "Large (>=100 kb)"),
    ("Total CNVs", "Total CNVs"),
]

# Wide-table prefix labels corresponding to each (CNV polarity x size stratum) cell.
SUBCATEGORIES = [
    "DEL_Large", "DEL_Mid", "DEL_Small", "DEL_Total",
    "DUP_Large", "DUP_Mid", "DUP_Small", "DUP_Total",
    "Total_Large", "Total_Mid", "Total_Small", "Total_Total"
]

# Nine evaluated calling configurations: six standalone callers plus three ensemble/ML pipelines.
PIPELINES = [
    ("CANOES", "Standalone Caller", "CANOES", 1, 1),
    ("CLAMMS", "Standalone Caller", "CLAMMS", 1, 1),
    ("XHMM", "Standalone Caller", "XHMM", 1, 1),
    ("CNVkit", "Standalone Caller", "CNVkit", 1, 1),
    ("GATK-gCNV", "Standalone Caller", "GATK-gCNV", 1, 1),
    ("ExomeDepth", "Standalone Caller", "ExomeDepth", 1, 1),
    ("Optimal Quadrumvirate (k>=2)", "Consensus Ensemble", "CANOES,CNVkit,GATK-gCNV,ExomeDepth", 4, 2),
    ("6-Caller Union (k>=1)", "Full Exploratory Union", "CANOES,CLAMMS,XHMM,CNVkit,GATK-gCNV,ExomeDepth", 6, 1),
    ("6-Caller Union + CatBoost (Pathway B)", "Machine Learning Prioritisation", "CANOES,CLAMMS,XHMM,CNVkit,GATK-gCNV,ExomeDepth", 6, 1),
]

# Strictly Analytical Validity stages tracked in this database (Stages 3, 4, 5, 6, and 12).
STAGE_INFO = {
    3: ("Stage 3: Raw CNV Calling", "1_raw"),
    4: ("Stage 4: Tool-Specific Quality Filtering", "2_quality_filtered"),
    5: ("Stage 5: Quality Normalisation", "3_normalised"),
    6: ("Stage 6: Intra-Sample Merging", "4_merged_intrasample"),
    12: ("Stage 12: In Silico Validation", "7_insilico_validated"),
}

# Prefixes belonging to Clinical Utility stages that must never leak into Analytical Validity tables.
FORBIDDEN_CLINICAL_PREFIXES = ["8_af_filtered", "9_annotsv_annotated", "10_classifycnv_scored", "ACMG"]

def norm_chrom(c):
    """Strip whitespace and leading chr/CHR prefixes for uniform contig comparison."""
    # Remove UCSC prefixes so BED and VCF chromosome strings align cleanly.
    return str(c).strip().replace("chr", "").replace("CHR", "")

def norm_type(t):
    """Normalise CNV polarity consistently with feature_extraction.py (0=DEL, 1=DUP)."""
    # Recognise symbolic, prose, and numeric polarity encodings for gains and losses.
    s = str(t).strip().upper()
    if "DUP" in s or s in ("1", "1.0", "3", "4", "GAIN", "DUPLICATION"):
        return "DUP"
    if "DEL" in s or s in ("0", "0.0", "LOSS", "DELETION"):
        return "DEL"
    return "CNV"

def get_size_bin(length):
    """Map a CNV span in base pairs into Small, Mid-Size, or Large size stratum labels."""
    # Partition spans at the canonical 10 kb and 100 kb clinical size boundaries.
    if length < 10000:
        return "Small (<10 kb)"
    elif length < 100000:
        return "Mid-Size (10-100 kb)"
    else:
        return "Large (>=100 kb)"

def clean_prefix(c_type, s_stratum):
    """Build a concise wide-table column prefix from CNV polarity and size stratum labels."""
    # Shorten full display names into stable SQLite wide-table prefix tokens (e.g. DEL_Small).
    c = "Total" if "Total" in c_type else c_type
    if "Small" in s_stratum:
        s = "Small"
    elif "Mid" in s_stratum:
        s = "Mid"
    elif "Large" in s_stratum:
        s = "Large"
    else:
        s = "Total"
    return f"{c}_{s}"

def build_probes_index(target_bed):
    """Build sorted exact IntervalIndex over target BED probes (AUD-033, AUD-082)."""
    print(f"Building fast spatial search index for capture targets: {target_bed}")
    raw_by_chrom = collections.defaultdict(list)
    total_count = 0
    # Parse capture bait coordinates and assign a unique integer ID to every valid target interval.
    with open(target_bed, 'r') as fh:
        for line in fh:
            # Ignore blank lines and UCSC track/comment header directives.
            if not line.strip() or line.startswith(('#', 'track', 'browser')):
                continue
            parts = line.strip().split('\t')
            if len(parts) < 3:
                continue
            chrom = norm_chrom(parts[0])
            start = int(parts[1])
            end = int(parts[2])
            if end <= start:
                continue
            raw_by_chrom[chrom].append((start, end, total_count))
            total_count += 1
    # Sort probes per chromosome and wrap in IntervalIndex (or fallback parallel lists).
    probes_lookup = {}
    for chrom, items in raw_by_chrom.items():
        items.sort(key=lambda x: (x[0], x[1]))
        if IntervalIndex is not None:
            probes_lookup[chrom] = IntervalIndex([(x[0], x[1]) for x in items], payloads=[x[2] for x in items])
        else:
            probes_lookup[chrom] = {
                "starts": [x[0] for x in items],
                "ends": [x[1] for x in items],
                "indices": [x[2] for x in items],
            }
    print(f"  Indexed {total_count:,} target bait intervals across {len(probes_lookup)} chromosomes.")
    return probes_lookup, total_count

def get_probe_indices(chrom, start, end, probes_lookup):
    """Return the set of capture probe indices overlapping half-open interval [start, end)."""
    # Return empty set immediately on unbaited contigs or invalid zero-width intervals.
    if chrom not in probes_lookup or end <= start:
        return set()
    p_info = probes_lookup[chrom]
    # Dispatch to O(log N + k) IntervalIndex query when available.
    if IntervalIndex is not None and isinstance(p_info, IntervalIndex):
        return set(p_info.query_payloads(start, end))
    # Fallback sorted scan stopping once probe start passes query end.
    res = set()
    for st, en, pid in zip(p_info["starts"], p_info["ends"], p_info["indices"]):
        if st >= end:
            break
        if en > start:
            res.add(pid)
    return res

def parse_args():
    """Parse CLI arguments configuring 1KGP results, manifest, truth BED, and SQLite output paths."""
    # Register input directories, cohort metadata, truth/target BEDs, and SQLite mirror destinations.
    parser = argparse.ArgumentParser(description="Ingest 1KGP benchmark metrics into SQLite database.")
    parser.add_argument("--results-dir", default=DEFAULT_RESULTS_DIR)
    parser.add_argument("--manifest", default=DEFAULT_MANIFEST)
    parser.add_argument("--truth-bed", default=DEFAULT_TRUTH_BED)
    parser.add_argument("--target-bed", default=DEFAULT_TARGET_BED)
    parser.add_argument("--db-path", "--sync-home-db", dest="db_path", default=DEFAULT_HOME_DB)
    parser.add_argument("--out-dir", "--output-db", dest="out_dir", default=DEFAULT_OUT_DB)
    return parser.parse_args()

def main():
    """Ingest empirical 1KGP African exome stage metrics into SQLite tables, dual-track views, and TSV."""
    args = parse_args()
    print("=" * 80)
    print("1000 GENOMES PROJECT (1KGP) BENCHMARK MANIFEST & STAGE INGESTION")
    print("=" * 80)

    # 1. Parse Population Metadata from the authoritative sample manifest (never synthesise cohorts).
    print("\n[1/6] Ingesting Sample Metadata & Population Strata...")
    pop_to_samples = collections.defaultdict(list)
    sample_to_pop = {}
    all_samples = set()

    if os.path.exists(args.manifest):
        # Read sample-to-population assignments strictly from the verified manifest table.
        with open(args.manifest, 'r') as fh:
            for line in fh:
                if line[0] == '#': continue
                parts = line.strip().split('\t')
                if len(parts) >= 2:
                    sid = parts[0].strip()
                    pop = parts[1].strip()
                    if pop in POPULATIONS:
                        pop_to_samples[pop].append(sid)
                        sample_to_pop[sid] = pop
                        all_samples.add(sid)
        # Pool every verified AFR sample into the aggregate Combined (All AFR) population stratum.
        pop_to_samples["Combined (All AFR)"] = sorted(list(all_samples))
        for p in POPULATIONS:
            print(f"  Population {p}: {len(pop_to_samples[p])} samples")
    else:
        # Fail closed when the manifest is absent rather than generating synthetic sample lists.
        raise FileNotFoundError(
            f"1KGP sample manifest not found at {args.manifest}. Refusing to synthesize placeholder cohorts."
        )

    # 2. Build 54 Configurations (6 Populations x 9 Pipelines) for the manifest table.
    print("\n[2/6] Assembling Factorial Configuration Grid (54 Workflows)...")
    config_rows = []
    config_id = 1
    # Assign deterministic sequential Config_IDs across the full population x pipeline factorial grid.
    for pop in POPULATIONS:
        for p_name, p_type, callers, subset_size, min_k in PIPELINES:
            config_rows.append({
                "Config_ID": config_id,
                "Cohort": "1000 Genomes Project (1KGP)",
                "Population": pop,
                "Pipeline_Name": p_name,
                "Pipeline_Type": p_type,
                "Callers": callers,
                "Subset_Size": subset_size,
                "Min_K": min_k,
                "Target_BED": os.path.basename(args.target_bed),
                "Filtering_Profile": "Balanced",
                "Merger": "Truvari"
            })
            config_id += 1
    df_manifest = pd.DataFrame(config_rows)
    print(f"  Generated {len(df_manifest)} distinct configuration workflows.")

    # 3. Spatial Target Probe Indexing & Truth Set Mapping onto the 1KGP Agilent SureSelect v2 BED.
    print("\n[3/6] Indexing Truth Set & Genomic Baits...")
    probes_lookup, total_probes_count = build_probes_index(args.target_bed)

    truth_cache = collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(set)))
    truth_intervals = collections.defaultdict(lambda: collections.defaultdict(list))
    truth_events_count = 0
    # Load baited truth CNVs into both Track 1 probe sets and Track 2 discrete interval lists.
    # Inspect every row of the gold-standard truth BED, skipping comments and malformed lines.
    if os.path.exists(args.truth_bed):
        with open(args.truth_bed, 'r') as fh:
            for t_idx, line in enumerate(fh):
                if line[0] == '#': continue
                parts = line.strip().split('\t')
                if len(parts) < 5: continue
                # Normalise chromosome, coordinates, CNV polarity, sample ID, and size stratum.
                chrom = norm_chrom(parts[0])
                start = int(parts[1])
                end = int(parts[2])
                c_type = norm_type(parts[3])
                sample_id = parts[4].strip()
                c_len = end - start
                s_bin = get_size_bin(c_len)

                # Index only truth CNVs hitting >= 1 exome capture bait into size and total buckets.
                p_idx = get_probe_indices(chrom, start, end, probes_lookup)
                if p_idx:
                    truth_cache[sample_id][c_type][s_bin].update(p_idx)
                    truth_cache[sample_id][c_type]["Total CNVs"].update(p_idx)
                    truth_cache[sample_id]["Total CNVs"][s_bin].update(p_idx)
                    truth_cache[sample_id]["Total CNVs"]["Total CNVs"].update(p_idx)
                    truth_intervals[sample_id][c_type].append((chrom, start, end, s_bin, frozenset(p_idx), t_idx))
                    truth_events_count += 1
        print(f"  Indexed {truth_events_count:,} target-overlapping truth events across {len(truth_cache)} samples.")

    # 4. Ingest Empirical Stage BEDs (sorted & deduplicated; ingests real Stage 6 4_merged_intrasample; AUD-033)
    print("\n[4/6] Ingesting Stage BED Callsets across Samples...")
    comp_dir = os.path.join(args.results_dir, "evaluate-results", "comparative")
    # Allocate nested per-stage probe and discrete-interval caches with duplicate-call guards.
    stage_caller_probes = collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(set)))))
    stage_caller_intervals = collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(list))))
    seen_stage_calls = set()
    ingested_stage_keys = set()

    if os.path.exists(comp_dir):
        all_bed_files = sorted(f for f in os.listdir(comp_dir) if f.endswith('.bed'))
        print(f"  Found {len(all_bed_files)} callset BED files in {comp_dir}")

        # Prefer combined *_callset.bed files first if present, else per-sample BEDs (no double-ingestion)
        callset_beds = [f for f in all_bed_files if f.endswith('_callset.bed')]
        persample_beds = [f for f in all_bed_files if not f.endswith('_callset.bed')]
        ordered_beds = callset_beds + persample_beds

        for f in ordered_beds:
            # STRICT PURGE: Never ingest Clinical Utility stages (Stages 13-17).
            if any(f.startswith(pfx) for pfx in FORBIDDEN_CLINICAL_PREFIXES):
                continue

            # Map comparative filename prefixes to canonical Analytical Validity stage numbers.
            stage_id = None
            if f.startswith("1_raw_"): stage_id = 3
            elif f.startswith("2_quality_filtered_"): stage_id = 4
            elif f.startswith("3_normalised_"): stage_id = 5
            elif f.startswith("4_merged_"): stage_id = 6
            elif f.startswith("7_insilico_"): stage_id = 12
            else:
                continue

            # Identify Caller (including actual Stage 6 4_merged_intrasample BEDs; AUD-033)
            caller_key = None
            f_upper = f.upper()
            if "CANOES" in f_upper: caller_key = "CANOES"
            elif "CLAMMS" in f_upper: caller_key = "CLAMMS"
            elif "XHMM" in f_upper: caller_key = "XHMM"
            elif "CNVKIT" in f_upper: caller_key = "CNVkit"
            elif "GCNV" in f_upper or "GATK" in f_upper: caller_key = "GATK-gCNV"
            elif "EXOMEDEPTH" in f_upper: caller_key = "ExomeDepth"
            elif "CATBOOST" in f_upper or "INSILICO" in f_upper: caller_key = "CatBoost"
            elif "QUAD" in f_upper: caller_key = "QUAD_K2"
            elif "UNION" in f_upper: caller_key = "UNION_K1"
            elif stage_id == 6 and "4_MERGED_" in f_upper: caller_key = "UNION_K1"

            if not caller_key:
                continue

            fpath = os.path.join(comp_dir, f)
            is_multi_callset = f.endswith("_callset.bed")

            # Resolve the sample ID from the filename for single-sample BED exports.
            file_sample_id = None
            if not is_multi_callset:
                for s in sorted(all_samples, key=len, reverse=True):
                    if s in f:
                        file_sample_id = s
                        break
                if not file_sample_id:
                    sample_candidate = f.split('_')[-1].split('.')[0]
                    if sample_candidate in all_samples:
                        file_sample_id = sample_candidate
                if not file_sample_id:
                    continue

            # Parse every valid on-target DEL/DUP call while deduplicating overlapping files.
            ingested_stage_keys.add((stage_id, caller_key))
            with open(fpath, 'r', encoding='utf-8', errors='replace') as fh:
                for line in fh:
                    # Skip blank lines, comment banners, and malformed BED rows with < 4 columns.
                    if not line.strip() or line[0] == '#':
                        continue
                    fields = line.strip().split('\t')
                    if len(fields) < 4:
                        continue
                    # For multi-sample callset BEDs, read the sample ID from column 5 and check cohort membership.
                    sample_id = file_sample_id
                    if sample_id is None:
                        if len(fields) < 5:
                            continue
                        s_cand = fields[4].strip()
                        if s_cand not in all_samples:
                            continue
                        sample_id = s_cand
                    # Coerce interval bounds to integers and discard non-positive or non-DEL/DUP rows.
                    chrom = norm_chrom(fields[0])
                    try:
                        start = int(fields[1])
                        end = int(fields[2])
                    except ValueError:
                        continue
                    if end <= start:
                        continue
                    c_type = norm_type(fields[3])
                    if c_type not in ("DEL", "DUP"):
                        continue
                    # Deduplicate identical calls across combined and per-sample BEDs cleanly.
                    dedup_key = (stage_id, caller_key, sample_id, chrom, start, end, c_type)
                    if dedup_key in seen_stage_calls:
                        continue
                    seen_stage_calls.add(dedup_key)
                    # Store overlapping target probes and discrete intervals for Track 1 and Track 2 scoring.
                    s_bin = get_size_bin(end - start)
                    p_idx = get_probe_indices(chrom, start, end, probes_lookup)
                    if p_idx:
                        stage_caller_probes[stage_id][caller_key][sample_id][c_type][s_bin].update(p_idx)
                        stage_caller_probes[stage_id][caller_key][sample_id][c_type]["Total CNVs"].update(p_idx)
                        stage_caller_intervals[stage_id][caller_key][sample_id][c_type].append((chrom, start, end, s_bin, frozenset(p_idx)))

    # 5. Genuine Dual-Track Sample-Level Confusion Matrix Precomputation
    print("\n[5/6] Precomputing Dual-Track (Probe + Discrete Variant) Confusion Matrices across Stages 3 to 12...")
    quad_callers = ["CANOES", "CNVkit", "GATK-gCNV", "ExomeDepth"]
    all_6_callers = ["CANOES", "CLAMMS", "XHMM", "CNVkit", "GATK-gCNV", "ExomeDepth"]
    all_ckey_list = ["CANOES", "CLAMMS", "XHMM", "CNVkit", "GATK-gCNV", "ExomeDepth", "QUAD_K2", "UNION_K1", "CatBoost"]

    # Detect whether real empirical Stage 12 CatBoost or Stage 6 merged BEDs were found on disk.
    has_real_catboost_stage12 = (12, "CatBoost") in ingested_stage_keys and any(
        bool(stage_caller_probes[12]["CatBoost"][s]["DEL"]["Total CNVs"]) or bool(stage_caller_probes[12]["CatBoost"][s]["DUP"]["Total CNVs"])
        for s in all_samples
    )
    has_real_stage6_union = (6, "UNION_K1") in ingested_stage_keys and any(
        bool(stage_caller_probes[6]["UNION_K1"][s]["DEL"]["Total CNVs"]) or bool(stage_caller_probes[6]["UNION_K1"][s]["DUP"]["Total CNVs"])
        for s in all_samples
    )
    has_real_stage6_quad = (6, "QUAD_K2") in ingested_stage_keys and any(
        bool(stage_caller_probes[6]["QUAD_K2"][s]["DEL"]["Total CNVs"]) or bool(stage_caller_probes[6]["QUAD_K2"][s]["DUP"]["Total CNVs"])
        for s in all_samples
    )

    def _merge_intervals_by_probes(iv_lists, valid_probes, min_k=1):
        """Exact sweep-line consensus clipping to >= min_k caller overlap spans (AUD-033)."""
        # Short-circuit immediately when no probes satisfy the k-caller voting threshold.
        if not valid_probes:
            return []
        # Collapse each caller's own intervals first so no single tool double-counts support.
        by_chr_callers = collections.defaultdict(list)
        for ivs in iv_lists:
            per_chr = collections.defaultdict(list)
            for ch, st, en, sb, ps in ivs:
                if ps & valid_probes:
                    per_chr[ch].append((st, en))
            for ch, coords in per_chr.items():
                coords.sort()
                merged_c = [list(coords[0])]
                for st, en in coords[1:]:
                    if st <= merged_c[-1][1]:
                        if en > merged_c[-1][1]:
                            merged_c[-1][1] = en
                    else:
                        merged_c.append([st, en])
                by_chr_callers[ch].append(merged_c)

        # Sweep across endpoints per chromosome and keep segments supported by >= min_k callers.
        out = []
        for ch, caller_segs in by_chr_callers.items():
            events = []
            for segs in caller_segs:
                for st, en in segs:
                    events.append((st, 1))
                    events.append((en, -1))
            # Process end events (-1) before start events (+1) at tied endpoints.
            events.sort(key=lambda x: (x[0], x[1]))
            active = 0
            seg_start = None
            for pos, delta in events:
                prev = active
                active += delta
                if prev < min_k and active >= min_k:
                    seg_start = pos
                elif prev >= min_k and active < min_k and seg_start is not None:
                    # Emit each >= min_k span overlapping at least one valid voted capture probe.
                    if pos > seg_start:
                        p_ov = get_probe_indices(ch, seg_start, pos, probes_lookup) & valid_probes
                        if p_ov:
                            out.append((ch, seg_start, pos, get_size_bin(pos - seg_start), frozenset(p_ov)))
                    seg_start = None
        return out

    def _match_discrete_variants(calls, truths):
        """Match called intervals against truth CNVs using bilateral RO, containment, or shared probes."""
        # Bucket truth intervals by chromosome for rapid per-call lookup.
        t_by_chr = collections.defaultdict(list)
        for ch, ts, te, tsb, tp_s, tidx in truths:
            t_by_chr[ch].append((ts, te, tsb, tp_s, tidx))
        tp_s = collections.Counter()
        fp_s = collections.Counter()
        det_s = collections.defaultdict(set)
        for ch, cs, ce, csb, cp_s in calls:
            clen = max(1, ce - cs)
            matched = False
            # Evaluate ALL overlapping truth intervals (no premature break; AUD-085)
            for ts, te, tsb, tp_s_set, tidx in t_by_chr.get(ch, ()):
                ov = min(ce, te) - max(cs, ts)
                if ov <= 0:
                    continue
                tlen = max(1, te - ts)
                ro_c, ro_t = ov / clen, ov / tlen
                # Accept bilateral >=50% RO, unilateral exome containment, or shared-probe >=20% overlap.
                if (ro_c >= 0.5 and ro_t >= 0.5) or (ro_c >= 0.5 and (tlen >= clen or ro_t >= 0.10)) or (bool(cp_s & tp_s_set) and ro_c >= 0.20):
                    matched = True
                    det_s[tsb].add(tidx)
                    det_s["Total CNVs"].add(tidx)
            # Increment size-specific and Total CNVs TP/FP counters for this discrete call.
            if matched:
                tp_s[csb] += 1
                tp_s["Total CNVs"] += 1
            else:
                fp_s[csb] += 1
                fp_s["Total CNVs"] += 1
        return tp_s, fp_s, det_s

    # Pre-count discrete truth variants per sample, type, stratum
    sample_truth_v_counts = collections.defaultdict(lambda: collections.Counter())
    for s in all_samples:
        for ct in ("DEL", "DUP"):
            for _, _, _, tsb, _, _ in truth_intervals[s][ct]:
                sample_truth_v_counts[s][(ct, tsb)] += 1
                sample_truth_v_counts[s][(ct, "Total CNVs")] += 1
                sample_truth_v_counts[s][("Total CNVs", tsb)] += 1
                sample_truth_v_counts[s][("Total CNVs", "Total CNVs")] += 1

    # Helper to check whether empirical data was ingested for a (stage_id, ckey) pair (AUD-115)
    def _stage_has_data(stg_id, ckey):
        """Return True only when real empirical calls exist for the given stage and caller/ensemble key."""
        # Require genuine Stage 12 CatBoost files before scoring Pathway B terminal predictions.
        if ckey == "CatBoost" and stg_id == 12:
            return has_real_catboost_stage12
        if ckey in all_6_callers:
            return (stg_id, ckey) in ingested_stage_keys
        # Accept either physical Stage 6 merged BEDs or upstream Stage 3-5 inputs for union/consensus.
        if ckey == "UNION_K1":
            if stg_id == 6 and has_real_stage6_union:
                return True
            stg_use = stg_id if stg_id in [3, 4, 5] else 5
            return any((stg_use, c) in ingested_stage_keys for c in all_6_callers)
        if ckey == "QUAD_K2":
            if stg_id == 6 and has_real_stage6_quad:
                return True
            stg_use = stg_id if stg_id in [3, 4, 5] else 5
            return any((stg_use, c) in ingested_stage_keys for c in quad_callers)
        return False

    # sample_metrics[stg_id][ckey][s][(c_type, s_stratum)] = (tp_p, fp_p, fn_p, tp_v, fp_v, det_v, tot_tv)
    sample_metrics = collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(dict)))
    SIZE_STRATA_ONLY = ["Small (<10 kb)", "Mid-Size (10-100 kb)", "Large (>=100 kb)", "Total CNVs"]

    # Evaluate every sample independently across all Analytical Validity stages and pipelines.
    for stg_id in [3, 4, 5, 6, 12]:
        for s in all_samples:
            var_cache = {}
            probe_sets_by_key = {}
            for ckey in all_ckey_list:
                # Emit None placeholders when a stage has no empirical data so SQLite records stay NULL.
                if not _stage_has_data(stg_id, ckey):
                    var_cache[ckey] = None
                    probe_sets_by_key[ckey] = None
                    continue
                var_cache[ckey] = {}
                probe_sets_by_key[ckey] = {}
                for ct in ("DEL", "DUP"):
                    # Resolve Track 1 probe sets and Track 2 call intervals for standalone vs ensemble keys.
                    if ckey in all_6_callers:
                        calls_iv = stage_caller_intervals[stg_id][ckey][s][ct]
                        c_p_map = {sb: stage_caller_probes[stg_id][ckey][s][ct][sb] for sb in SIZE_STRATA_ONLY}
                    elif ckey == "QUAD_K2":
                        # Use physical Stage 6 QUAD_K2 BED if published; else compute exact k>=2 consensus.
                        if stg_id == 6 and has_real_stage6_quad:
                            calls_iv = stage_caller_intervals[6]["QUAD_K2"][s][ct]
                            c_p_map = {sb: stage_caller_probes[6]["QUAD_K2"][s][ct][sb] for sb in SIZE_STRATA_ONLY}
                        else:
                            stg_use = stg_id if stg_id in [3, 4, 5] else 5
                            # Enforce true k >= 2 consensus across all evaluated stages for QUAD_K2
                            thresh = 2
                            votes_tot = collections.Counter()
                            for qc in quad_callers:
                                votes_tot.update(stage_caller_probes[stg_use][qc][s][ct]["Total CNVs"])
                            valid_p = {p for p, v in votes_tot.items() if v >= thresh}
                            # Clip discrete consensus segments strictly to >=2 caller overlap spans.
                            calls_iv = _merge_intervals_by_probes(
                                [stage_caller_intervals[stg_use][qc][s][ct] for qc in quad_callers],
                                valid_p,
                                min_k=thresh,
                            )
                            c_p_map = {sb: set() for sb in SIZE_STRATA_ONLY}
                            c_p_map["Total CNVs"] = valid_p
                            for _, _, _, iv_sb, iv_ps in calls_iv:
                                c_p_map[iv_sb].update(iv_ps)
                    elif ckey == "UNION_K1":
                        # Prefer published Stage 6 merged union BED before synthesising k>=1 union from Stage 5.
                        if stg_id == 6 and has_real_stage6_union:
                            calls_iv = stage_caller_intervals[6]["UNION_K1"][s][ct]
                            c_p_map = {sb: stage_caller_probes[6]["UNION_K1"][s][ct][sb] for sb in SIZE_STRATA_ONLY}
                        else:
                            # Combine all six local callers under k >= 1 union semantics.
                            stg_use = stg_id if stg_id in [3, 4, 5] else 5
                            valid_p = set().union(*[stage_caller_probes[stg_use][ac][s][ct]["Total CNVs"] for ac in all_6_callers])
                            calls_iv = _merge_intervals_by_probes(
                                [stage_caller_intervals[stg_use][ac][s][ct] for ac in all_6_callers],
                                valid_p,
                                min_k=1,
                            )
                            c_p_map = {sb: set() for sb in SIZE_STRATA_ONLY}
                            c_p_map["Total CNVs"] = valid_p
                            for _, _, _, iv_sb, iv_ps in calls_iv:
                                c_p_map[iv_sb].update(iv_ps)
                    else:  # Real Stage 12 CatBoost
                        calls_iv = stage_caller_intervals[12]["CatBoost"][s][ct]
                        c_p_map = {sb: stage_caller_probes[12]["CatBoost"][s][ct][sb] for sb in SIZE_STRATA_ONLY}

                    # Match discrete calls against sample truth intervals and store Track 1 probe sets.
                    var_cache[ckey][ct] = _match_discrete_variants(calls_iv, truth_intervals[s][ct])
                    probe_sets_by_key[ckey][ct] = c_p_map

            # Compute polarity-concordant cross-stratum probe & variant metrics for DEL and DUP,
            # then sum DEL + DUP for Total CNVs (preventing cross-polarity phantom matches; AUD-033).
            for ckey in all_ckey_list:
                # Propagate None entries when empirical stage data is unavailable for ckey.
                if var_cache[ckey] is None:
                    for c_type, s_stratum in STRATA_COMBINATIONS:
                        sample_metrics[stg_id][ckey][s][(c_type, s_stratum)] = None
                    continue

                for ct in ("DEL", "DUP"):
                    t_probes_tot = truth_cache[s][ct]["Total CNVs"]
                    c_probes_tot = probe_sets_by_key[ckey][ct]["Total CNVs"]
                    tp_s, fp_s, det_s = var_cache[ckey][ct]
                    for s_stratum in SIZE_STRATA_ONLY:
                        t_probes_sz = truth_cache[s][ct][s_stratum]
                        c_probes_sz = probe_sets_by_key[ckey][ct][s_stratum]
                        # Evaluate Total CNVs directly and size strata via cross-stratum intersections.
                        if s_stratum == "Total CNVs":
                            cur_tp_p = len(t_probes_tot & c_probes_tot)
                            cur_fp_p = len(c_probes_tot - t_probes_tot)
                            cur_fn_p = len(t_probes_tot - c_probes_tot)
                        else:
                            # Cross-stratum size evaluation (avoids bin-boundary FP+FN artifacts; AUD-033)
                            cur_tp_p = len(t_probes_sz & c_probes_tot)
                            cur_fn_p = len(t_probes_sz - c_probes_tot)
                            cur_fp_p = len(c_probes_sz - t_probes_tot)
                        tp_v, fp_v, det_v = tp_s[s_stratum], fp_s[s_stratum], len(det_s[s_stratum])
                        tot_tv = sample_truth_v_counts[s][(ct, s_stratum)]
                        sample_metrics[stg_id][ckey][s][(ct, s_stratum)] = (cur_tp_p, cur_fp_p, cur_fn_p, tp_v, fp_v, det_v, tot_tv)

                # Sum DEL and DUP tuples elementwise into Total CNVs for each size stratum.
                for s_stratum in SIZE_STRATA_ONLY:
                    d_m = sample_metrics[stg_id][ckey][s][("DEL", s_stratum)]
                    u_m = sample_metrics[stg_id][ckey][s][("DUP", s_stratum)]
                    sample_metrics[stg_id][ckey][s][("Total CNVs", s_stratum)] = tuple(d_m[i] + u_m[i] for i in range(7))

    # 6. Assemble Final Grids & Relational Database
    print("\n[6/6] Assembling Stage Evaluation Grid and Writing to SQLite...")
    stage_eval_rows = []
    terminal_eval_rows = []
    eval_id = 1
    term_eval_id = 1

    # Define which Analytical Validity stages apply to each pipeline architecture.
    pipeline_stages = {
        "Standalone Caller": [3, 4, 5],
        "Consensus Ensemble": [3, 4, 5, 6],
        "Full Exploratory Union": [3, 4, 5, 6],
        "Machine Learning Prioritisation": [3, 4, 5, 6, 12]
    }

    # Cache Stage 3 baseline metrics per (Config_ID, Stratum_Code) to compute stage-over-stage deltas.
    stage3_baseline = {}

    # Walk all 54 (Population x Pipeline) configurations across applicable Analytical Validity stages.
    for row in config_rows:
        cfg_id = row["Config_ID"]
        pop = row["Population"]
        pipe = row["Pipeline_Name"]
        p_type = row["Pipeline_Type"]
        pop_samples = pop_to_samples[pop]
        applicable_stages = pipeline_stages.get(p_type, [3, 4, 5])
        terminal_stage_id = max(applicable_stages)

        # Map each pipeline display name to its internal caller/ensemble cache key.
        if pipe in ["CANOES", "CLAMMS", "XHMM", "CNVkit", "GATK-gCNV", "ExomeDepth"]:
            ckey = pipe
        elif pipe == "6-Caller Union + CatBoost (Pathway B)":
            ckey = "CatBoost"
        elif pipe == "Optimal Quadrumvirate (k>=2)":
            ckey = "QUAD_K2"
        else: # 6-Caller Union
            ckey = "UNION_K1"

        # Evaluate each stage applicable to this workflow architecture in ascending pipeline order.
        for stg_id in applicable_stages:
            stg_name, stg_tag = STAGE_INFO[stg_id]
            # Pathway B uses the 6-caller union pre-CatBoost (Stages 3-6) and CatBoost at Stage 12.
            stg_key = ckey if (ckey != "CatBoost" or stg_id == 12) else "UNION_K1"

            # Emit one evaluation row per (CNV_Type x Size_Stratum) combination (12 strata per stage).
            for c_type, s_stratum in STRATA_COMBINATIONS:
                s_code = f"{c_type}_{s_stratum.split()[0]}"
                r = dict(row)
                r["Evaluation_ID"] = eval_id
                r["Stage_ID"] = stg_id
                r["Stage_Name"] = stg_name
                r["Stage_Tag"] = stg_tag
                r["CNV_Type"] = c_type
                r["Size_Stratum"] = s_stratum
                r["Stratum_Code"] = s_code

                # Fast integer summation over population samples.
                # Distinguish genuine 0-event strata (integer 0 counts; None for 0/0 rates)
                # from absent stage outputs (all NULL; AUD-115) and use 2*N*P for Total CNVs (AUD-033).
                sample_tuples = [sample_metrics[stg_id][stg_key][s].get((c_type, s_stratum)) for s in pop_samples]
                if not sample_tuples or any(t is None for t in sample_tuples):
                    # Leave metrics NULL when any sample lacks empirical output for this stage.
                    has_results = False
                    tp_p = fp_p = fn_p = tn_p = 0
                    tp_v = fp_v = det_v = tot_tv = fn_v = 0
                else:
                    # Aggregate population-wide probe and discrete variant counts and exact 2*N*P TN space.
                    has_results = True
                    tp_p = sum(t[0] for t in sample_tuples)
                    fp_p = sum(t[1] for t in sample_tuples)
                    fn_p = sum(t[2] for t in sample_tuples)
                    tp_v = sum(t[3] for t in sample_tuples)
                    fp_v = sum(t[4] for t in sample_tuples)
                    det_v = sum(t[5] for t in sample_tuples)
                    tot_tv = sum(t[6] for t in sample_tuples)
                    fn_v = max(0, tot_tv - det_v)
                    # Total CNVs spans both DEL and DUP probe grids (2*N*P), whereas single polarities span N*P.
                    polarity_mult = 2 if c_type == "Total CNVs" else 1
                    total_sample_probes = total_probes_count * polarity_mult * len(pop_samples)
                    tn_p = max(0, total_sample_probes - (tp_p + fp_p + fn_p))

                # Populate Track 1 probe confusion counts (NULL when stage data is absent).
                r["TP_Probes"] = tp_p if has_results else None
                r["FP_Probes"] = fp_p if has_results else None
                r["FN_Probes"] = fn_p if has_results else None
                r["TN_Probes"] = tn_p if has_results else None
                r["Total_Probes"] = (tp_p + fp_p + fn_p + tn_p) if has_results else None

                # Populate Track 2 discrete variant counts (TN is intentionally NULL in variant space).
                r["TP"] = tp_v if has_results else None
                r["FP"] = fp_v if has_results else None
                r["FN"] = fn_v if has_results else None
                r["TN"] = None
                r["TP_Variants"] = tp_v if has_results else None
                r["FP_Variants"] = fp_v if has_results else None
                r["FN_Variants"] = fn_v if has_results else None
                r["Detected_Truth_Variants"] = det_v if has_results else None
                r["Total_Truth_Variants"] = tot_tv if has_results else None

                # Compute Track 2 discrete variant Recall, Precision, F1, and F2 (None for 0/0).
                rec_v = (det_v / tot_tv) if (has_results and tot_tv > 0) else None
                prec_v = (tp_v / (tp_v + fp_v)) if (has_results and (tp_v + fp_v) > 0) else None
                # Emit F1/F2 strictly when both recall and precision are defined.
                if rec_v is not None and prec_v is not None:
                    f1_v = (2.0 * prec_v * rec_v / (prec_v + rec_v)) if (prec_v + rec_v) > 0 else 0.0
                    f2_v = (5.0 * prec_v * rec_v / (4.0 * prec_v + rec_v)) if (4.0 * prec_v + rec_v) > 0 else 0.0
                else:
                    f1_v = None
                    f2_v = None
                # Round Track 2 discrete variant metrics to 6 decimal places while preserving NULLs.
                r["Recall_Variants"] = round(rec_v, 6) if rec_v is not None else None
                r["Precision_Variants"] = round(prec_v, 6) if prec_v is not None else None
                r["F1_Variants"] = round(f1_v, 6) if f1_v is not None else None
                r["F2_Variants"] = round(f2_v, 6) if f2_v is not None else None

                # Compute probe-level performance metrics (distinguishing undefined 0/0 rates as None; AUD-115)
                rec = (tp_p / (tp_p + fn_p)) if (has_results and (tp_p + fn_p) > 0) else None
                prec = (tp_p / (tp_p + fp_p)) if (has_results and (tp_p + fp_p) > 0) else None
                f2_denom = 5.0 * tp_p + 4.0 * fn_p + fp_p
                f2 = (5.0 * tp_p / f2_denom) if (has_results and f2_denom > 0) else (0.0 if has_results and (tp_p + fn_p + fp_p) > 0 else None)

                # Compute specificity, FPR, FNR, and float-safe MCC from probe contingency totals.
                spec_denom = tn_p + fp_p
                spec = (tn_p / spec_denom) if (has_results and spec_denom > 0) else None
                fpr = (fp_p / spec_denom) if (has_results and spec_denom > 0) else None
                fnr = (fn_p / (tp_p + fn_p)) if (has_results and (tp_p + fn_p) > 0) else None

                # Compute MCC numerator and sqrt denominator with zero-denominator guard.
                mcc_num = (tp_p * tn_p) - (fp_p * fn_p)
                mcc_den = math.sqrt((tp_p + fp_p) * (tp_p + fn_p) * (tn_p + fp_p) * (tn_p + fn_p)) if has_results else 0.0
                mcc = (mcc_num / mcc_den) if (has_results and mcc_den > 0) else (0.0 if has_results else None)

                # Store canonical and aliased Track 1 probe metrics rounded to 6 decimal places.
                r["Recall"] = round(rec, 6) if rec is not None else None
                r["Precision"] = round(prec, 6) if prec is not None else None
                r["F_2"] = round(f2, 6) if f2 is not None else None
                r["F2"] = round(f2, 6) if f2 is not None else None
                r["F2_Score"] = round(f2, 6) if f2 is not None else None
                r["MCC"] = round(mcc, 6) if mcc is not None else None
                r["Matthews_Correlation_Coefficient"] = round(mcc, 6) if mcc is not None else None
                r["Specificity"] = round(spec, 6) if spec is not None else None
                r["False_Positive_Rate"] = round(fpr, 6) if fpr is not None else None
                r["FPR"] = round(fpr, 6) if fpr is not None else None
                r["False_Negative_Rate"] = round(fnr, 6) if fnr is not None else None
                r["FNR"] = round(fnr, 6) if fnr is not None else None
                r["TPR"] = round(rec, 6) if rec is not None else None
                r["TNR"] = round(spec, 6) if spec is not None else None

                # Compute Deltas relative to Stage 3 raw calling baseline.
                key_base = (cfg_id, s_code)
                if stg_id == 3:
                    # Anchor Stage 3 raw metrics as the zero-delta baseline for subsequent stages.
                    stage3_baseline[key_base] = {
                        "Recall": rec, "Precision": prec, "FP_Probes": fp_p
                    }
                    r["Delta_Recall"] = 0.0 if rec is not None else None
                    r["Delta_Precision"] = 0.0 if prec is not None else None
                    r["Delta_FP"] = 0 if has_results else None
                else:
                    # Measure stage-over-stage recall/precision/FP shifts relative to Stage 3 raw calling.
                    b = stage3_baseline.get(key_base, {"Recall": rec, "Precision": prec, "FP_Probes": fp_p})
                    r["Delta_Recall"] = round(rec - b["Recall"], 6) if (has_results and rec is not None and b["Recall"] is not None) else None
                    r["Delta_Precision"] = round(prec - b["Precision"], 6) if (has_results and prec is not None and b["Precision"] is not None) else None
                    r["Delta_FP"] = (fp_p - b["FP_Probes"]) if has_results else None

                stage_eval_rows.append(r)
                eval_id += 1

                # Mirror each pipeline's terminal Analytical Validity stage into evaluation_grid.
                if stg_id == terminal_stage_id:
                    r_term = dict(r)
                    r_term["Evaluation_ID"] = term_eval_id
                    terminal_eval_rows.append(r_term)
                    term_eval_id += 1

    # Convert accumulated stage and terminal row lists into pandas DataFrames for SQLite ingestion.
    df_stage_eval = pd.DataFrame(stage_eval_rows)
    df_term_eval = pd.DataFrame(terminal_eval_rows)
    print(f"  Generated {len(df_stage_eval):,} stage-stratified evaluation records (Stages 3 to 12).")
    print(f"  Generated {len(df_term_eval):,} terminal analytical evaluation records.")

    # Write identical SQLite databases to both the primary home data path and optional /spaces/ mirror.
    out_paths = [args.db_path]
    if args.out_dir and os.path.dirname(args.out_dir) and os.path.exists(os.path.dirname(args.out_dir)):
        out_paths.append(args.out_dir)

    # Deduplicate destination paths and rebuild each SQLite mirror transactionally.
    for dbp in set(out_paths):
        # Ensure the destination directory exists before opening the SQLite connection.
        os.makedirs(os.path.dirname(os.path.abspath(dbp)), exist_ok=True)
        print(f"  Populating database: {dbp}")
        conn = sqlite3.connect(dbp)
        cursor = conn.cursor()

        # Write core tables with strict SQLite INTEGER affinity on count columns (never REAL)
        int_count_cols = [
            "Evaluation_ID", "Config_ID", "Stage_ID", "Subset_Size", "Min_K",
            "TP_Probes", "FP_Probes", "FN_Probes", "TN_Probes", "Total_Probes",
            "TP", "FP", "FN", "TN", "TP_Variants", "FP_Variants", "FN_Variants",
            "Detected_Truth_Variants", "Total_Truth_Variants", "Delta_FP",
        ]
        def write_strict_table(df_in, tbl_name):
            """Materialise a DataFrame into SQLite with explicit INTEGER/REAL/TEXT column affinities."""
            # Copy input DataFrame so type inspection never mutates caller-owned tables.
            df_out = df_in.copy()
            col_defs = []
            # Assign explicit SQLite DDL types so integer counts never degrade into REAL or TEXT.
            for col in df_out.columns:
                if col in int_count_cols or col.endswith(("_TP_Probes", "_FP_Probes", "_FN_Probes", "_TN_Probes", "_Total_Probes", "_TP_Variants", "_FP_Variants", "_FN_Variants", "_Detected_Truth_Variants", "_Total_Truth_Variants")):
                    col_defs.append(f'"{col}" INTEGER')
                elif pd.api.types.is_numeric_dtype(df_out[col]):
                    col_defs.append(f'"{col}" REAL')
                else:
                    col_defs.append(f'"{col}" TEXT')
            # Drop any pre-existing table or view with the same name before recreating it cleanly.
            existing = cursor.execute("SELECT type FROM sqlite_master WHERE name = ?", (tbl_name,)).fetchone()
            if existing:
                if existing[0] == "view":
                    cursor.execute(f'DROP VIEW "{tbl_name}"')
                else:
                    cursor.execute(f'DROP TABLE "{tbl_name}"')
            # Create the schema-locked table and compute integer-column lookup flags once.
            cursor.execute(f'CREATE TABLE "{tbl_name}" ({", ".join(col_defs)})')
            int_set = {c for c in df_out.columns if c in int_count_cols or c.endswith(("_TP_Probes", "_FP_Probes", "_FN_Probes", "_TN_Probes", "_Total_Probes", "_TP_Variants", "_FP_Variants", "_FN_Variants", "_Detected_Truth_Variants", "_Total_Truth_Variants"))}
            cols = list(df_out.columns)
            col_is_int = [c in int_set for c in cols]
            # Convert pandas NA/NaN values to SQL NULL and NumPy scalars to native Python types.
            rows = []
            for tup in df_out.itertuples(index=False, name=None):
                clean = []
                for is_i, val in zip(col_is_int, tup):
                    if val is None or (isinstance(val, float) and np.isnan(val)) or pd.isna(val):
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
            # Bulk-insert all cleaned rows using parameterised placeholders for safety and speed.
            ph = ",".join(["?"] * len(cols))
            quoted_cols = ",".join([f'"{c}"' for c in cols])
            cursor.executemany(f'INSERT INTO "{tbl_name}" ({quoted_cols}) VALUES ({ph})', rows)

        # Persist manifest, terminal evaluation_grid, and full stage_evaluation_grid tables.
        df_manifest.to_sql("manifest", conn, if_exists="replace", index=False)
        write_strict_table(df_term_eval, "evaluation_grid")
        write_strict_table(df_stage_eval, "stage_evaluation_grid")

        # Build Wide Probes Table for manifest (concat new cols in one shot to avoid fragmentation)
        print("    Building manifest_wide_probes table...")
        meta_cols = ["Config_ID", "Cohort", "Population", "Pipeline_Name", "Pipeline_Type",
                     "Callers", "Subset_Size", "Min_K", "Target_BED", "Filtering_Profile", "Merger"]
        df_meta = df_manifest[meta_cols].set_index("Config_ID")
        # Pivot terminal probe counts across all 12 (CNV_Type x Size_Stratum) column prefixes.
        df_strat_sub = df_term_eval.copy()
        df_strat_sub["Prefix"] = df_strat_sub.apply(lambda r: clean_prefix(r["CNV_Type"], r["Size_Stratum"]), axis=1)
        probe_metrics = ["TP_Probes", "FP_Probes", "FN_Probes", "TN_Probes", "Total_Probes"]
        pivoted = df_strat_sub.pivot(index="Config_ID", columns="Prefix", values=probe_metrics)
        pivoted.columns = [f"{col[1]}_{col[0]}" for col in pivoted.columns]
        df_wide = df_meta.join(pivoted).reset_index()

        # Recompute wide-format probe rates vectorially across all 12 CNV-type x size-stratum prefixes.
        extra_wide = {}
        with np.errstate(divide="ignore", invalid="ignore"):
            for sub in SUBCATEGORIES:
                tp_c = f"{sub}_TP_Probes"
                fp_c = f"{sub}_FP_Probes"
                fn_c = f"{sub}_FN_Probes"
                tn_c = f"{sub}_TN_Probes"
                if tp_c in df_wide.columns:
                    # Extract float64 arrays and mask empty strata (sum == 0) to NaN -> SQL NULL.
                    tp = pd.to_numeric(df_wide[tp_c], errors='coerce').fillna(0.0).to_numpy(dtype=float)
                    fp = pd.to_numeric(df_wide[fp_c], errors='coerce').fillna(0.0).to_numpy(dtype=float)
                    fn = pd.to_numeric(df_wide[fn_c], errors='coerce').fillna(0.0).to_numpy(dtype=float)
                    tn = pd.to_numeric(df_wide[tn_c], errors='coerce').fillna(0.0).to_numpy(dtype=float)
                    has_d = (tp + fp + fn + tn) > 0
                    # Evaluate Recall, Precision, F2, Specificity, FPR, FNR, and MCC with zero guards.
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

                    # Attach rounded rates alongside thesis-compatible alias column names.
                    extra_wide[f"{sub}_Recall"] = np.where(has_d, np.round(rec, 6), np.nan)
                    extra_wide[f"{sub}_Precision"] = np.where(has_d, np.round(prec, 6), np.nan)
                    extra_wide[f"{sub}_F_2"] = np.where(has_d, np.round(f2, 6), np.nan)
                    extra_wide[f"{sub}_F2"] = np.where(has_d, np.round(f2, 6), np.nan)
                    extra_wide[f"{sub}_Matthews_Correlation_Coefficient"] = np.where(has_d, np.round(mcc, 6), np.nan)
                    extra_wide[f"{sub}_MCC"] = np.where(has_d, np.round(mcc, 6), np.nan)
                    extra_wide[f"{sub}_Specificity"] = np.where(has_d, np.round(spec, 6), np.nan)
                    extra_wide[f"{sub}_False_Positive_Rate"] = np.where(has_d, np.round(fpr, 6), np.nan)
                    extra_wide[f"{sub}_FPR"] = np.where(has_d, np.round(fpr, 6), np.nan)
                    extra_wide[f"{sub}_False_Negative_Rate"] = np.where(has_d, np.round(fnr, 6), np.nan)
                    extra_wide[f"{sub}_FNR"] = np.where(has_d, np.round(fnr, 6), np.nan)

        # Concatenate all derived rate columns in one pass and persist manifest_wide_probes.
        if extra_wide:
            df_wide = pd.concat([df_wide, pd.DataFrame(extra_wide, index=df_wide.index)], axis=1)
        write_strict_table(df_wide, "manifest_wide_probes")

        # Build genuine manifest_wide_variants table (never aliases probe counts)
        print("    Building genuine manifest_wide_variants table...")
        var_cols = ["TP_Variants", "FP_Variants", "FN_Variants", "Detected_Truth_Variants", "Total_Truth_Variants", "Recall_Variants", "Precision_Variants", "F2_Variants"]
        piv_v = df_strat_sub.pivot(index="Config_ID", columns="Prefix", values=var_cols)
        piv_v.columns = [f"{col[1]}_{col[0]}" for col in piv_v.columns]
        df_wide_v = df_meta.join(piv_v).reset_index()
        write_strict_table(df_wide_v, "manifest_wide_variants")

        # Create harmonised stage-trajectory and dual-track SQL views matching the DDD-UK schema.
        print("    Creating SQL Views...")
        # View 1: direct alias over the full stage-by-stage evaluation grid.
        cursor.execute("DROP VIEW IF EXISTS evaluation_grid_stage_stratified")
        cursor.execute("""
            CREATE VIEW evaluation_grid_stage_stratified AS
            SELECT * FROM stage_evaluation_grid
        """)

        # View 2: stage-level dual-track summary pairing probe metrics alongside variant counts and deltas.
        cursor.execute("DROP VIEW IF EXISTS stage_evaluation_grid_dual_track")
        cursor.execute("""
            CREATE VIEW stage_evaluation_grid_dual_track AS
            SELECT
                Evaluation_ID, Config_ID, Stage_ID, Stage_Name, Stage_Tag,
                Cohort, Population, Pipeline_Name, Pipeline_Type,
                Callers, Subset_Size, Min_K, Target_BED, Filtering_Profile, Merger,
                CNV_Type, Size_Stratum, Stratum_Code,
                TP_Probes, FP_Probes, FN_Probes, TN_Probes, Total_Probes,
                Recall AS Probe_Recall, Precision AS Probe_Precision, F2 AS Probe_F2, MCC AS Probe_MCC, Specificity AS Probe_Specificity,
                TP AS TP_Variants, FP AS FP_Variants, FN AS FN_Variants, TN AS TN_Variants,
                Delta_Recall, Delta_Precision, Delta_FP
            FROM stage_evaluation_grid
        """)

        # View 3: pivoted wide stage trajectory (Stage 3 -> 4 -> 5 -> 6 -> 12) for attrition analysis.
        cursor.execute("DROP VIEW IF EXISTS view_stage_trajectory")
        cursor.execute("""
            CREATE VIEW view_stage_trajectory AS
            SELECT
                Config_ID, Population, Pipeline_Name, Pipeline_Type, Stratum_Code,
                MAX(CASE WHEN Stage_ID = 3 THEN Recall END) AS Stage3_Recall,
                MAX(CASE WHEN Stage_ID = 3 THEN Precision END) AS Stage3_Precision,
                MAX(CASE WHEN Stage_ID = 3 THEN FP_Probes END) AS Stage3_FP,
                MAX(CASE WHEN Stage_ID = 4 THEN Recall END) AS Stage4_Recall,
                MAX(CASE WHEN Stage_ID = 4 THEN Precision END) AS Stage4_Precision,
                MAX(CASE WHEN Stage_ID = 4 THEN FP_Probes END) AS Stage4_FP,
                MAX(CASE WHEN Stage_ID = 5 THEN Recall END) AS Stage5_Recall,
                MAX(CASE WHEN Stage_ID = 5 THEN Precision END) AS Stage5_Precision,
                MAX(CASE WHEN Stage_ID = 5 THEN FP_Probes END) AS Stage5_FP,
                MAX(CASE WHEN Stage_ID = 6 THEN Recall END) AS Stage6_Recall,
                MAX(CASE WHEN Stage_ID = 6 THEN Precision END) AS Stage6_Precision,
                MAX(CASE WHEN Stage_ID = 6 THEN FP_Probes END) AS Stage6_FP,
                MAX(CASE WHEN Stage_ID = 12 THEN Recall END) AS Stage12_Recall,
                MAX(CASE WHEN Stage_ID = 12 THEN Precision END) AS Stage12_Precision,
                MAX(CASE WHEN Stage_ID = 12 THEN FP_Probes END) AS Stage12_FP
            FROM stage_evaluation_grid
            GROUP BY Config_ID, Population, Pipeline_Name, Pipeline_Type, Stratum_Code
        """)

        # View 4: Track 1 probe-level terminal view harmonised with DDD-UK column names.
        cursor.execute("DROP VIEW IF EXISTS evaluation_grid_track1_probes")
        cursor.execute("""
            CREATE VIEW evaluation_grid_track1_probes AS
            SELECT
                Evaluation_ID, Config_ID, Cohort, Population, Pipeline_Name, Pipeline_Type,
                Callers, Subset_Size, Min_K, Target_BED, Filtering_Profile, Merger,
                CNV_Type, Size_Stratum, Stratum_Code,
                TP_Probes, FP_Probes, FN_Probes, TN_Probes, Total_Probes,
                Recall AS Recall_probes, Precision AS Precision_probes, F_2 AS F_2_probes,
                Matthews_Correlation_Coefficient AS Matthews_Correlation_Coefficient_probes,
                Specificity AS Specificity_probes,
                False_Positive_Rate AS False_Positive_Rate_probes,
                False_Negative_Rate AS False_Negative_Rate_probes
            FROM evaluation_grid
        """)

        # View 5: Track 2 discrete variant-level terminal view (strictly distinct from probe counts).
        cursor.execute("DROP VIEW IF EXISTS evaluation_grid_track2_variants")
        cursor.execute("""
            CREATE VIEW evaluation_grid_track2_variants AS
            SELECT
                Evaluation_ID, Config_ID, Cohort, Population, Pipeline_Name, Pipeline_Type,
                Callers, Subset_Size, Min_K, Target_BED, Filtering_Profile, Merger,
                CNV_Type, Size_Stratum, Stratum_Code,
                TP_Variants, FP_Variants, FN_Variants, Detected_Truth_Variants, Total_Truth_Variants,
                CASE WHEN TP_Variants IS NOT NULL AND FP_Variants IS NOT NULL THEN TP_Variants + FP_Variants ELSE NULL END AS Total_Called_Variants,
                Recall_Variants AS Recall_variants, Precision_Variants AS Precision_variants,
                F1_Variants AS F1_variants, F2_Variants AS F_2_variants
            FROM evaluation_grid
        """)

        # View 6: unified side-by-side dual-track view across terminal metrics.
        cursor.execute("DROP VIEW IF EXISTS evaluation_grid_dual_track")
        cursor.execute("""
            CREATE VIEW evaluation_grid_dual_track AS
            SELECT
                Evaluation_ID, Config_ID, Cohort, Population, Pipeline_Name, Pipeline_Type,
                Callers, Subset_Size, Min_K, Target_BED, Filtering_Profile, Merger,
                CNV_Type, Size_Stratum, Stratum_Code,
                TP_Probes, FP_Probes, FN_Probes, TN_Probes, Total_Probes,
                Recall AS Recall_probes, Precision AS Precision_probes, F_2 AS F_2_probes,
                Matthews_Correlation_Coefficient AS Matthews_Correlation_Coefficient_probes,
                Specificity AS Specificity_probes,
                False_Positive_Rate AS False_Positive_Rate_probes,
                False_Negative_Rate AS False_Negative_Rate_probes,
                TP_Variants, FP_Variants, FN_Variants, Detected_Truth_Variants, Total_Truth_Variants,
                Recall_Variants AS Recall_variants, Precision_Variants AS Precision_variants,
                F1_Variants AS F1_variants, F2_Variants AS F_2_variants
            FROM evaluation_grid
        """)

        # Commit all tables and views atomically before closing the SQLite connection.
        conn.commit()
        conn.close()

    # Synchronize flat stage-stratified TSV alongside the primary SQLite database.
    stage_tsv = os.path.join(os.path.dirname(args.db_path), "1kgp_benchmark_stage_stratified.tsv")
    df_stage_eval.to_csv(stage_tsv, sep="\t", index=False)
    print(f"  Synchronized flat TSV mirror: {stage_tsv}")

    # Print final completion banner for SLURM batch job log auditing.
    print("\n" + "=" * 80)
    print("SUCCESS: 1KGP Stage-Stratified Analytical Validity Benchmark Database Ready.")
    print("=" * 80)

# Execute CLI database builder when invoked directly.
if __name__ == "__main__":
    main()
