#!/usr/bin/env python3
"""
=================================================================================================
MODULE: build_cohort_feature_database.py
REPOSITORY: CNV-Caller-Combiner
PURPOSE: Compilation of Multidimensional SQLite, Parquet, and TSV Cohort Feature Databases
=================================================================================================

SCIENTIFIC RATIONALE & HIGH-PERFORMANCE DATA WAREHOUSING:
-------------------------------------------------------------------------------------------------
Downstream machine learning model training (CatBoost GBDT), cohort-wide allele frequency auditing,
and population genetics research require rapid tabular querying across thousands of genomic events
and millions of probe observations. Parsing flat VCF files iteratively introduces extreme I/O
bottlenecks on cluster filesystems.

This module synthesizes all pipeline evidence into structured, performant analytical stores:
  1. Cohort-Level Genomic Attributes:
     AF, AC, AN, carrier spectrum, breakpoint refinement status (PRECISE vs IMPRECISE), and SV match ID.
  2. Biophysical & Capture Context:
     Target interval and flanking GC percentage, probe density, and segmental duplication overlap.
  3. Per-Sample Carrier Event Details:
     Genotypes, multi-caller concordance, caller-specific normalized quality scores (QUAL_norm),
     raw caller scores (FORMAT/OQ), read-depth ratios, and probe-level log2 ratios (L2R).

OUTPUT ARCHITECTURES GENERATED:
-------------------------------------------------------------------------------------------------
  - SQLite Database (.db): Fully relational schema with indexes on chrom, start, end, and sample_id,
    plus a denormalized carrier matrix view for zero-overhead SQL queries.
  - Apache Parquet (.parquet): Columnar storage optimized for zero-copy vectorized analytics via Polars/Pandas.
  - Compressed TSVs (.tsv.gz): Standard genomic files for downstream inspection and indexing.
=================================================================================================
"""

import argparse
from collections import defaultdict
import gzip
import logging
import math
import os
import sqlite3
import sys
import numpy as np
import pandas as pd
import pysam

logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")

# Canonical uppercase caller identifiers and alias normalisation table for GATK-gCNV variants
SUPPORTED_CALLERS = ["CANOES", "CLAMMS", "XHMM", "CNVKIT", "GATK_GCNV", "DRAGEN", "EXOMEDEPTH"]
_CALLER_ALIASES = {
    "GCNV": "GATK_GCNV",
    "GATK": "GATK_GCNV",
    "GATK-GCNV": "GATK_GCNV",
    "GATK_GCNV": "GATK_GCNV",
}


# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    # Add sibling bin/ directory to sys.path so shared lib helpers resolve when invoked directly
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
    from lib.interval_utils import IntervalIndex, reciprocal_overlap as _reciprocal_overlap
except Exception:
    # Minimal standalone fallbacks so unit tests and isolated invocations still run without lib/
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        """Emit suppressed exception diagnostics to stderr when CNV_DEBUG is enabled."""
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        """Execute the target entrypoint directly when shared diagnostics are unavailable."""
        return fn() or 0
    IntervalIndex = None
    def _reciprocal_overlap(s1, e1, s2, e2):
        """Compute bilateral reciprocal overlap min(ov/len1, ov/len2) for two half-open intervals."""
        # Reject empty or inverted intervals to prevent division by zero
        if e1 <= s1 or e2 <= s2:
            return 0.0
        ov = min(e1, e2) - max(s1, s2)
        return min(ov / float(e1 - s1), ov / float(e2 - s2)) if ov > 0 else 0.0
# ---------------------------------------------------------------------------

# Fixed relational table schemas so empty cohorts still emit consistent SQLite/TSV columns
VARIANT_COLUMNS = [
    "variant_id", "chrom", "start", "end", "svtype", "svlen",
    "cohort_af", "cohort_ac", "cohort_an", "n_carriers", "carrier_sample_ids",
    "is_precise", "slack_dist", "sv_refined_caller", "orig_start", "orig_end",
    "homlen", "homseq", "inslen", "insertion", "mutational_mechanism",
    "size_aware_delta", "refined_recip_overlap", "refined_size_sim",
]
# Variant-level biophysical and genomic-context columns stored in genomic_features
GENOMIC_COLUMNS = [
    "variant_id", "gc_content", "gc_flank_upstream_500bp", "gc_flank_downstream_500bp",
    "n_target_probes", "probe_density_per_kb", "segdup_overlap_pct",
    "pg_refgap_overlap_pct",
]
# Eleven orthogonal pangenome graph alignment columns propagated from sample feature TSVs
PANGENOME_CARRIER_COLUMNS = [
    "pg_alt_hap_frac", "pg_score_rescue_norm", "pg_alt_hap_flank_diff",
    "pg_graph_as_norm", "pg_unrescued_clip_frac", "pg_cigar_rescue_frac",
    "pg_mapq_mean", "pg_low_mapq_frac", "pg_mapq_flank_diff",
    "pg_discordant_pair_frac", "pg_dup_rate",
]
# Core carrier-level evidence columns shared across all supported callers
CARRIER_BASE_COLUMNS = [
    "variant_id", "sample_id", "genotype", "concordance", "number_of_callers",
    "supporting_callers", "qual_norm", "mean_qual_norm", "best_tool",
    "best_tool_raw_score", "best_tool_metric", "rd_ratio", "l2r_mean",
    "log2_ratio", "depth_ratio", "polarity_consistent_l2r", "bin_weight", "l2r_dev", "l2r_flank_diff",
    "n_probes_flank", "gc_dev", "is_extreme_gc", "is_low_mappability",
    "probe_density", "overhang_ratio", "n_probes_consensus", "poor_target_fraction",
    "is_all_poor_targets", "is_consensus_anchored", "strvctvre_score",
] + PANGENOME_CARRIER_COLUMNS
# Append per-caller support flag, normalised score, raw score, and metric name columns
CARRIER_COLUMNS = list(CARRIER_BASE_COLUMNS)
for _cn in SUPPORTED_CALLERS:
    _cl = _cn.lower()
    CARRIER_COLUMNS.extend([f"is_{_cl}", f"qs_{_cl}", f"oq_{_cl}", f"oas_{_cl}"])
# Retain legacy is_gcnv alias alongside is_gatk_gcnv for downstream schema compatibility
CARRIER_COLUMNS.append("is_gcnv")

def parse_args():
    """Parse CLI arguments for cohort VCF, per-sample feature TSVs, and genomic tracks."""
    parser = argparse.ArgumentParser(
        description="Build a unified cohort feature database from cohort VCF and genomic context."
    )
    # Required cohort VCF and optional per-sample feature TSV sources
    parser.add_argument(
        "--cohort-vcf",
        required=True,
        help="Path to cohort-merged VCF file (.vcf or .vcf.gz).",
    )
    parser.add_argument(
        "--sample-features-dir",
        default=None,
        help="Directory containing per-sample feature TSVs (*_features.tsv).",
    )
    parser.add_argument(
        "--sample-features-list",
        nargs="*",
        default=[],
        help="List of per-sample feature TSV files.",
    )
    # Optional reference genome and genomic-context annotation tracks
    parser.add_argument(
        "--target-bed",
        default=None,
        help="Optional capture target probes BED file.",
    )
    parser.add_argument(
        "--fasta",
        default=None,
        help="Optional indexed reference genome FASTA file.",
    )
    parser.add_argument(
        "--mappability-bw",
        default=None,
        help="Optional mappability BigWig file (e.g. Umap / ENCODE 100mer).",
    )
    parser.add_argument(
        "--segdup-bed",
        default=None,
        help="Optional segmental duplications BED file (e.g. UCSC genomicSuperDups).",
    )
    parser.add_argument(
        "--pangenome-refgaps-bed",
        "--pangenome_refgaps_bed",
        dest="pangenome_refgaps_bed",
        default=None,
        help="Optional HPRC pangenome reference-gaps BED file (supports PanSN GRCh38#0#chr* prefixes).",
    )
    # Output directory and shared file prefix for .db, .tsv.gz, and .parquet exports
    parser.add_argument(
        "--output-prefix",
        default="cohort_cnv_features",
        help="Output file prefix (default: 'cohort_cnv_features').",
    )
    parser.add_argument(
        "--outdir",
        default=".",
        help="Output directory (default: current directory).",
    )
    return parser.parse_args()


def open_vcf_read(filepath):
    """Open a plain or bgzipped VCF file for reading via pysam."""
    return pysam.VariantFile(filepath)


def standardize_chrom(chrom_str):
    """Strip UTF-8 BOM, PanSN haplotype prefixes, and leading 'chr' from a contig name."""
    c = str(chrom_str).lstrip("\ufeff").strip()
    # Unwrap PanSN coordinates such as GRCh38#0#chr1 to their base contig name
    if "#" in c:
        parts = c.split("#")
        if len(parts) >= 3 and parts[2]:
            c = parts[2]
    return c[3:] if c.lower().startswith("chr") else c


def _safe_finite_int(val, default):
    """Safely coerce a VCF scalar/tuple INFO field to int, guarding None, NaN, and Inf (CRIT-08)."""
    if val is None:
        return default
    # Unpack single-element or multi-valued pysam INFO tuples to their first non-null entry
    if isinstance(val, (tuple, list)):
        val = next((x for x in val if x is not None), None)
        if val is None:
            return default
    try:
        fv = float(val)
        # Reject NaN/Inf before rounding so malformed INFO values never raise OverflowError
        if not math.isfinite(fv):
            return default
        return int(round(fv))
    except (ValueError, TypeError, OverflowError):
        return default


def calc_gc_content(fasta_obj, chrom, start, end):
    """Calculate GC content in 1-based [start, end] interval."""
    if fasta_obj is None or start >= end:
        return np.nan
    try:
        # Match either exact, chr-prefixed, or bare contig naming against the indexed FASTA
        ref_chrom = chrom
        if ref_chrom not in fasta_obj.references:
            if f"chr{chrom}" in fasta_obj.references:
                ref_chrom = f"chr{chrom}"
            elif chrom.replace("chr", "") in fasta_obj.references:
                ref_chrom = chrom.replace("chr", "")
            else:
                return np.nan

        # Convert 1-based inclusive start to 0-based half-open pysam.FastaFile.fetch coordinates
        seq = fasta_obj.fetch(ref_chrom, max(0, start - 1), end).upper()
        if not seq:
            return np.nan
        g = seq.count("G")
        c = seq.count("C")
        # Exclude masked N bases from the denominator so assembly gaps do not depress GC%
        valid_bases = len(seq) - seq.count("N")
        return (g + c) / valid_bases if valid_bases > 0 else np.nan
    except Exception:
        return np.nan


def _merge_intervals(intervals):
    """Collapse overlapping or abutting 0-based [start, end) intervals into disjoint spans."""
    if not intervals:
        return []
    ivs = sorted(intervals)
    merged = [list(ivs[0])]
    # Sweep in start order and extend the active span whenever intervals touch or overlap
    for s, e in ivs[1:]:
        if s <= merged[-1][1]:
            if e > merged[-1][1]:
                merged[-1][1] = e
        else:
            merged.append([s, e])
    return [(s, e) for s, e in merged]


def load_bed_intervals(bed_path, merge_overlaps=False):
    """Load BED file into IntervalIndex (or sorted tuple list) indexed by standardized chrom."""
    raw_by_chrom = {}
    if not bed_path or not os.path.exists(bed_path):
        return raw_by_chrom

    # Transparently handle both gzipped and plain-text BED annotation tracks
    open_fn = gzip.open if bed_path.endswith(".gz") else open
    mode = "rt" if bed_path.endswith(".gz") else "r"
    with open_fn(bed_path, mode, encoding="utf-8-sig", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            # Skip blank lines and UCSC/BED header directives
            if not line or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            chrom = standardize_chrom(parts[0])
            try:
                s = int(parts[1])
                e = int(parts[2])
            except ValueError:
                continue
            # Discard negative or zero-length intervals before indexing
            if s < 0 or e <= s:
                continue
            raw_by_chrom.setdefault(chrom, []).append((s, e))

    # Build per-chromosome interval indexes; merge overlaps for base-coverage tracks (segdups/refgaps)
    intervals_by_chrom = {}
    for c, ivs in raw_by_chrom.items():
        if merge_overlaps:
            ivs = _merge_intervals(ivs)
        else:
            ivs.sort(key=lambda x: (x[0], x[1]))
        intervals_by_chrom[c] = IntervalIndex(ivs) if IntervalIndex is not None else ivs
    return intervals_by_chrom


def count_bed_overlaps(intervals_by_chrom, chrom, start, end):
    """Count overlapping BED intervals and compute overlapped bases for 0-based [start, end)."""
    entry = intervals_by_chrom.get(chrom)
    if not entry or end <= start:
        return 0, 0

    # Use O(log N + k) IntervalIndex queries when lib.interval_utils is available
    if IntervalIndex is not None and isinstance(entry, IntervalIndex):
        return entry.count_overlaps(start, end), entry.total_overlap_bp(start, end)

    # Sorted-list fallback scan terminating early once interval starts pass query end
    count = 0
    total_bp = 0
    for s, e in entry:
        if s >= end:
            break
        if e <= start:
            continue
        count += 1
        overlap = min(end, e) - max(start, s)
        if overlap > 0:
            total_bp += overlap
    return count, total_bp


def _norm_feature_svtype(row):
    """Normalise SVTYPE from a feature TSV row ('DEL', 'DUP', or 'CNV')."""
    # Check canonical string and binary-encoded (1=DUP, 0=DEL) SVTYPE columns in priority order
    for col in ("cnv_type_norm", "svtype", "SVTYPE", "cnv_type"):
        val = row.get(col)
        if val is None or (isinstance(val, float) and math.isnan(val)):
            continue
        s = str(val).strip().upper()
        if s in ("1", "1.0", "DUP", "<DUP>", "GAIN", "DUPLICATION"):
            return "DUP"
        if s in ("0", "0.0", "DEL", "<DEL>", "LOSS", "DELETION"):
            return "DEL"
        if "DUP" in s:
            return "DUP"
        if "DEL" in s:
            return "DEL"
    return "CNV"


def load_sample_features(features_dir, features_list):
    """Load and index all per-sample feature TSVs deterministically by (sample, chrom, svtype)."""
    all_files = []
    if features_list:
        all_files.extend(features_list)
    # Scan optional directory for standard per-sample feature TSV naming patterns
    if features_dir and os.path.isdir(features_dir):
        for fname in sorted(os.listdir(features_dir)):
            if fname.endswith("_features.tsv") or fname.endswith(".features.tsv"):
                all_files.append(os.path.join(features_dir, fname))

    # Deduplicate deterministically preserving sorted order
    all_files = sorted(set(all_files))

    exact_dict = {}
    bucket_dict = defaultdict(list)
    if not all_files:
        logging.info("No per-sample feature TSVs found or supplied.")
        return exact_dict, bucket_dict

    logging.info(f"Loading {len(all_files)} per-sample feature TSVs...")
    for fpath in all_files:
        try:
            df = pd.read_csv(fpath, sep="\t")
            if df.empty:
                continue
            for _, row in df.iterrows():
                # Fall back to the filename stem when sample_id is blank or missing in the TSV
                s_id = str(row.get("sample_id", "")).strip()
                if not s_id or s_id.lower() == "nan":
                    bname = os.path.basename(fpath)
                    s_id = bname.replace("_features.tsv", "").replace(".features.tsv", "")
                chrom = standardize_chrom(row.get("chrom", ""))
                try:
                    start = int(row.get("start", 0))
                    end = int(row.get("end", 0))
                except (ValueError, TypeError):
                    continue
                rdict = row.to_dict()
                svt = _norm_feature_svtype(rdict)
                # Populate both exact-coordinate lookup and per-(sample, chrom, svtype) overlap buckets
                exact_dict[(s_id, chrom, svt, start, end)] = rdict
                bucket_dict[(s_id, chrom, svt)].append((start, end, rdict))
        except Exception as e:
            logging.warning(f"Could not load {fpath}: {e}")

    logging.info(f"Loaded {len(exact_dict)} per-sample event feature entries.")
    return exact_dict, bucket_dict


def _lookup_carrier_feature_row(exact_map, bucket_map, sname, chrom_std, svtype, pos, end, orig_pos, orig_end):
    """Match a carrier VCF call to its sample-level feature row strictly requiring SVTYPE concordance."""
    # Fast path: try exact match on current (possibly refined) coordinates, then pre-refinement coords
    for st, en in ((pos, end), (orig_pos, orig_end)):
        hit = exact_map.get((sname, chrom_std, svtype, st, en))
        if hit is not None:
            return hit

    # Fall back to SVTYPE-concordant overlap search (with generic CNV bucket only when exact type absent)
    candidates = bucket_map.get((sname, chrom_std, svtype), [])
    if not candidates and svtype != "CNV":
        candidates = bucket_map.get((sname, chrom_std, "CNV"), [])
    if not candidates:
        return {}

    # Convert 1-based VCF coordinates to 0-based half-open spans for reciprocal overlap scoring
    q_s0, q_e0 = max(0, pos - 1), max(pos, end)
    oq_s0, oq_e0 = max(0, orig_pos - 1), max(orig_pos, orig_end)
    best_row = {}
    best_score = (-1.0, -10**12)
    for st, en, rdict in candidates:
        c_s0, c_e0 = max(0, st - 1), max(st, en)
        ro_curr = _reciprocal_overlap(q_s0, q_e0, c_s0, c_e0)
        ro_orig = _reciprocal_overlap(oq_s0, oq_e0, c_s0, c_e0)
        ro = max(ro_curr, ro_orig)
        dist = min(abs(st - pos) + abs(en - end), abs(st - orig_pos) + abs(en - orig_end))
        # Accept partners meeting >= 50% bilateral RO or overlapping within 2 kb total breakpoint shift
        if ro >= 0.50 or (ro > 0.0 and dist <= 2000):
            score = (ro, -dist)
            if score > best_score:
                best_score = score
                best_row = rdict
    return best_row


def main():
    """Compile the cohort VCF, genomic context tracks, and sample features into SQLite, TSV, and Parquet."""
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    # 1. Initialize optional reference FASTA and genomic-context BED tracks
    fasta_obj = None
    if args.fasta and os.path.exists(args.fasta):
        try:
            fasta_obj = pysam.FastaFile(args.fasta)
            logging.info(f"Opened reference FASTA: {args.fasta}")
        except Exception as e:
            logging.warning(f"Could not open FASTA {args.fasta}: {e}")

    # Warn if legacy --mappability-bw flag is passed; mappability is extracted per-sample upstream
    if args.mappability_bw:
        logging.warning("--mappability-bw was supplied but BigWig mappability extraction is handled upstream in feature_extraction.py; ignoring flag.")

    # Preserve distinct target probes (unmerged) while merging overlapping segdup and refgap tracks
    target_probes = load_bed_intervals(args.target_bed, merge_overlaps=False) if args.target_bed else {}
    segdups = load_bed_intervals(args.segdup_bed, merge_overlaps=True) if args.segdup_bed else {}
    pg_refgaps = load_bed_intervals(args.pangenome_refgaps_bed, merge_overlaps=True) if args.pangenome_refgaps_bed else {}

    # 2. Ingest per-sample feature TSVs for carrier-level metric reconciliation
    sample_feature_exact, sample_feature_buckets = load_sample_features(args.sample_features_dir, args.sample_features_list)

    # 3. Parse Cohort VCF and determine sample denominator for fallback AN computation
    logging.info(f"Parsing cohort VCF: {args.cohort_vcf}")
    vcf = open_vcf_read(args.cohort_vcf)
    sample_names = list(vcf.header.samples)
    total_cohort_samples = len(sample_names) if len(sample_names) > 0 else 1

    cohort_variant_records = []
    genomic_feature_records = []
    carrier_call_records = []
    seen_variant_ids = defaultdict(int)

    def safe_info_get(info_obj, key, default=None):
        """Fetch an INFO tag safely without crashing on missing or undeclared VCF header keys."""
        try:
            if key in info_obj:
                val = info_obj.get(key)
                return val if val is not None else default
            return default
        except Exception:
            return default

    try:
      for record in vcf:
        # Resolve canonical contig name, 1-based start/end bounds, and normalised SVTYPE
        chrom_raw = record.chrom
        chrom_std = standardize_chrom(chrom_raw)
        pos = record.pos
        info = record.info
        end = _safe_finite_int(safe_info_get(info, "END", record.stop), record.stop)
        # Guard against malformed INFO/END values smaller than POS
        if end < pos:
            end = max(pos, record.stop)
        svtype = str(safe_info_get(info, "SVTYPE", "CNV")).upper()
        if svtype == "CNV" and record.alts:
            # Multi-allelic guard: inspect all ALT alleles cleanly rather than assuming alts[0] alone
            alt_tokens = [str(a).upper() for a in record.alts if a is not None]
            has_del = any("DEL" in a for a in alt_tokens)
            has_dup = any("DUP" in a for a in alt_tokens)
            if has_del and not has_dup:
                svtype = "DEL"
            elif has_dup and not has_del:
                svtype = "DUP"
            elif alt_tokens:
                svtype = "CNV"

        # Disambiguate duplicate (chrom, pos, end, svtype) primary keys with a deterministic #N suffix
        svlen_raw = safe_info_get(info, "SVLEN", end - pos + 1)
        svlen = abs(_safe_finite_int(svlen_raw, end - pos + 1))
        base_variant_id = f"{chrom_std}:{pos}-{end}:{svtype}"
        seen_variant_ids[base_variant_id] += 1
        variant_id = (
            base_variant_id
            if seen_variant_ids[base_variant_id] == 1
            else f"{base_variant_id}#{seen_variant_ids[base_variant_id]}"
        )

        # Parse cohort-level AF, AC, and AN INFO tags (handling both scalar and tuple representations)
        af_val = safe_info_get(info, "AF")
        if af_val is not None:
            if isinstance(af_val, (tuple, list)):
                try:
                    af = float(af_val[0]) if len(af_val) > 0 else np.nan
                except (ValueError, TypeError):
                    af = np.nan
            else:
                try:
                    af = float(af_val)
                except (ValueError, TypeError):
                    af = np.nan
        else:
            af = np.nan

        # Extract alternate allele count AC (defaults to 0 when absent; backfilled from GTs below)
        ac_val = info.get("AC") if "AC" in info else None
        if ac_val is not None:
            if isinstance(ac_val, (tuple, list)):
                try:
                    ac = int(ac_val[0]) if len(ac_val) > 0 else 0
                except (ValueError, TypeError):
                    ac = 0
            else:
                try:
                    ac = int(ac_val)
                except (ValueError, TypeError):
                    ac = 0
        else:
            ac = 0

        # Extract total evaluated allele number AN (defaults to diploid 2 * N_cohort when absent)
        an_val = info.get("AN") if "AN" in info else None
        if an_val is not None:
            if isinstance(an_val, (tuple, list)):
                try:
                    an = int(an_val[0]) if len(an_val) > 0 else 2 * total_cohort_samples
                except (ValueError, TypeError):
                    an = 2 * total_cohort_samples
            else:
                try:
                    an = int(an_val)
                except (ValueError, TypeError):
                    an = 2 * total_cohort_samples
        else:
            an = 2 * total_cohort_samples

        # Extract breakpoint refinement, microhomology, and mutational mechanism annotations
        is_precise = bool("PRECISE" in info)
        slack_dist = _safe_finite_int(safe_info_get(info, "SLACK_DIST", 0), 0)
        sv_refined = str(safe_info_get(info, "SV_REFINED", "NONE"))
        orig_pos = _safe_finite_int(safe_info_get(info, "ORIG_POS", pos), pos)
        orig_end = _safe_finite_int(safe_info_get(info, "ORIG_END", end), end)

        # Resolve homopolymer/microhomology and insertion sequence tags from SvABA refinement
        homlen = _safe_finite_int(safe_info_get(info, "HOMLEN", 0), 0)
        homseq = str(safe_info_get(info, "HOMSEQ", ""))

        inslen = _safe_finite_int(safe_info_get(info, "INSLEN", 0), 0)
        insertion = str(safe_info_get(info, "INSERTION", ""))

        # Default mutational mechanism to UNREFINED for exon-bounded calls and UNKNOWN for refined calls
        mutational_mechanism = str(safe_info_get(info, "MECH", "UNREFINED" if not is_precise else "UNKNOWN"))

        # Parse refinement quality metrics (reciprocal overlap, size similarity, and size delta)
        recip_overlap_val = safe_info_get(info, "REFINED_RECIP_OVERLAP")
        try:
            _ro_f = float(recip_overlap_val) if recip_overlap_val is not None else np.nan
            recip_overlap = round(_ro_f, 4) if math.isfinite(_ro_f) else np.nan
        except (ValueError, TypeError):
            recip_overlap = np.nan

        size_sim_val = safe_info_get(info, "REFINED_SIZE_SIM")
        try:
            _ss_f = float(size_sim_val) if size_sim_val is not None else np.nan
            size_sim = round(_ss_f, 4) if math.isfinite(_ss_f) else np.nan
        except (ValueError, TypeError):
            size_sim = np.nan

        # Record signed size-aware breakpoint shift from Stage 9 refinement (NaN if unrefined)
        size_aware_delta = _safe_finite_int(safe_info_get(info, "SIZE_AWARE_DELTA"), np.nan)

        # Identify carrier samples, genotypes, and exact alternate allele count (AUD-083)
        carrier_samples = []
        alt_allele_count = 0
        for sname in sample_names:
            call = record.samples[sname]
            gt = call.get("GT", (None, None))
            # Count any sample carrying at least one non-reference, non-missing allele
            if gt and any(a not in (0, None) for a in gt):
                gt_str = "/".join(str(a) if a is not None else "." for a in gt)
                carrier_samples.append((sname, gt_str, call))
                alt_allele_count += sum(1 for a in gt if a not in (0, None))

        # Backfill missing INFO AC/AN/AF from observed carrier genotypes so SQLite fields stay complete
        n_carriers = len(carrier_samples)
        cohort_ac = ac if ac > 0 else alt_allele_count
        cohort_an = an if an > 0 else (2 * total_cohort_samples)
        if math.isnan(af):
            af = (cohort_ac / float(cohort_an)) if cohort_an > 0 else 0.0

        # Append the variant-level summary row for the cohort_variants table
        cohort_variant_records.append({
            "variant_id": variant_id,
            "chrom": chrom_std,
            "start": pos,
            "end": end,
            "svtype": svtype,
            "svlen": svlen,
            "cohort_af": round(af, 6) if not math.isnan(af) else 0.0,
            "cohort_ac": cohort_ac,
            "cohort_an": cohort_an,
            "n_carriers": n_carriers,
            "carrier_sample_ids": ",".join(s[0] for s in carrier_samples) if carrier_samples else "",
            "is_precise": 1 if is_precise else 0,
            "slack_dist": slack_dist,
            "sv_refined_caller": sv_refined,
            "orig_start": orig_pos,
            "orig_end": orig_end,
            "homlen": homlen,
            "homseq": homseq,
            "inslen": inslen,
            "insertion": insertion,
            "mutational_mechanism": mutational_mechanism,
            "size_aware_delta": size_aware_delta,
            "refined_recip_overlap": recip_overlap,
            "refined_size_sim": size_sim,
        })

        # Caller/Merger-Independent Genomic Context Features (0-based BED query; AUD-083)
        # Non-overlapping flanking windows: upstream [pos-500, pos-1], downstream [end+1, end+500]
        gc_interval = calc_gc_content(fasta_obj, chrom_raw, pos, end)
        gc_flank_up = calc_gc_content(fasta_obj, chrom_raw, max(1, pos - 500), max(1, pos - 1)) if pos > 1 else np.nan
        gc_flank_dn = calc_gc_content(fasta_obj, chrom_raw, end + 1, end + 500)

        # Convert 1-based VCF span to 0-based half-open coordinates for BED intersection
        bed_start = max(0, pos - 1)
        bed_end = max(bed_start + 1, end)
        if target_probes:
            n_probes, probe_overlap_bp = count_bed_overlaps(target_probes, chrom_std, bed_start, bed_end)
            probe_density = round((n_probes / (svlen / 1000.0)), 3) if svlen > 0 else 0.0
        else:
            n_probes = np.nan
            probe_density = np.nan

        # Clamp segmental duplication and pangenome refgap overlap fractions to [0.0, 1.0]
        if segdups:
            n_segdup, segdup_overlap_bp = count_bed_overlaps(segdups, chrom_std, bed_start, bed_end)
            segdup_pct = round(min(1.0, (segdup_overlap_bp / float(svlen))), 4) if svlen > 0 else 0.0
        else:
            segdup_pct = np.nan

        if pg_refgaps:
            _, refgap_overlap_bp = count_bed_overlaps(pg_refgaps, chrom_std, bed_start, bed_end)
            refgap_pct = round(min(1.0, (refgap_overlap_bp / float(svlen))), 4) if svlen > 0 else 0.0
        else:
            refgap_pct = np.nan

        # Stage the genomic context row matching GENOMIC_COLUMNS
        genomic_rec = {
            "variant_id": variant_id,
            "gc_content": round(gc_interval, 4) if not math.isnan(gc_interval) else np.nan,
            "gc_flank_upstream_500bp": round(gc_flank_up, 4) if not math.isnan(gc_flank_up) else np.nan,
            "gc_flank_downstream_500bp": round(gc_flank_dn, 4) if not math.isnan(gc_flank_dn) else np.nan,
            "n_target_probes": n_probes,
            "probe_density_per_kb": probe_density,
            "segdup_overlap_pct": segdup_pct,
            "pg_refgap_overlap_pct": refgap_pct,
        }
        genomic_feature_records.append(genomic_rec)

        # Carrier Calls: connect each carrier sample to sample-level feature extraction metrics
        for sname, gt_str, sample_call in carrier_samples:
            feat_row = _lookup_carrier_feature_row(
                sample_feature_exact, sample_feature_buckets,
                sname, chrom_std, svtype, pos, end, orig_pos, orig_end,
            )

            # 1. Resolve supporting callers from VCF FORMAT/TOOLS or feat_row (normalising GCNV -> GATK_GCNV)
            supporting_callers = []
            vcf_tools = sample_call.get("TOOLS")
            if vcf_tools:
                raw_list = list(vcf_tools) if isinstance(vcf_tools, (tuple, list)) else [t.strip() for t in str(vcf_tools).split(",") if t.strip()]
                for tok in raw_list:
                    cu = _CALLER_ALIASES.get(str(tok).strip().upper(), str(tok).strip().upper())
                    if cu and cu not in supporting_callers:
                        supporting_callers.append(cu)

            # Fall back to binary is_<caller> flags in the sample feature TSV if FORMAT/TOOLS is absent
            if not supporting_callers:
                for c_name in SUPPORTED_CALLERS:
                    c_low = c_name.lower()
                    is_hit = feat_row.get(f"is_{c_low}", 0) == 1
                    if not is_hit and c_name == "GATK_GCNV":
                        is_hit = feat_row.get("is_gcnv", 0) == 1
                    if is_hit:
                        supporting_callers.append(c_name)

            # 2. Resolve concordance and maximum normalised quality score across callers
            concordance = sample_call.get("CONCORDANCE", feat_row.get("concordance", len(supporting_callers)))
            try:
                concordance = int(concordance)
            except (ValueError, TypeError):
                concordance = len(supporting_callers)

            qual_norm = sample_call.get("QUAL_NORM", feat_row.get("max_qual_norm", np.nan))
            try:
                qual_norm = round(float(qual_norm), 2)
            except (ValueError, TypeError):
                qual_norm = np.nan

            # Pull biophysical and probe-level depth/L2R features from the matched sample feature row
            rd_ratio = feat_row.get("rd_ratio", np.nan)
            l2r_mean = feat_row.get("l2r_mean", np.nan)
            log2_ratio = feat_row.get("log2_ratio", l2r_mean)
            depth_ratio = feat_row.get("depth_ratio", rd_ratio)
            bin_weight = feat_row.get("bin_weight", feat_row.get("cnvkit_weight", np.nan))
            l2r_dev = feat_row.get("l2r_dev", np.nan)
            l2r_flank_diff = feat_row.get("l2r_flank_diff", np.nan)
            n_probes_flank = feat_row.get("n_probes_flank", np.nan)
            gc_dev = feat_row.get("gc_dev", np.nan)
            is_extreme_gc = feat_row.get("is_extreme_gc", np.nan)
            is_low_mappability = feat_row.get("is_low_mappability", np.nan)
            p_density = feat_row.get("probe_density", np.nan)
            overhang_ratio = feat_row.get("overhang_ratio", np.nan)

            # Parse mean normalised quality and top-scoring caller metadata from FORMAT tags
            mean_qual_norm = sample_call.get("MEAN_QUAL_NORM")
            try:
                mean_qual_norm = round(float(mean_qual_norm), 2) if mean_qual_norm is not None else np.nan
            except (ValueError, TypeError):
                mean_qual_norm = np.nan

            best_tool = sample_call.get("BEST_TOOL", "")
            best_tool_raw = sample_call.get("BEST_TOOL_RAW_SCORE")
            try:
                best_tool_raw = round(float(best_tool_raw), 2) if best_tool_raw is not None else np.nan
            except (ValueError, TypeError):
                best_tool_raw = np.nan
            best_tool_metric = sample_call.get("BEST_TOOL_METRIC", "")

            # Cross-derive log2_ratio <-> depth_ratio when only one scale was populated upstream
            try:
                if (log2_ratio is None or math.isnan(float(log2_ratio))) and (depth_ratio is not None and not math.isnan(float(depth_ratio))):
                    dr_val = float(depth_ratio)
                    # Clamp 0x homozygous deletions to -10.0 to avoid -inf in SQLite/Parquet exports
                    log2_ratio = float(np.log2(dr_val)) if dr_val > 0 else -10.0
                elif (depth_ratio is None or math.isnan(float(depth_ratio))) and (log2_ratio is not None and not math.isnan(float(log2_ratio))):
                    lr_val = float(log2_ratio)
                    depth_ratio = float(2.0 ** lr_val)
            except (ValueError, TypeError) as _exc:
                _cnv_log_suppressed("build_cohort_feature_database.py:523", _exc)

            def _safe_float(v, ndigits=4):
                """Coerce a scalar to a rounded finite float, returning NaN on missing or invalid values."""
                if v is None:
                    return np.nan
                try:
                    fv = float(v)
                    return np.nan if math.isnan(fv) else round(fv, ndigits)
                except (ValueError, TypeError):
                    return np.nan

            def _safe_int(v):
                """Coerce a scalar to a rounded integer, returning NaN on missing or invalid values."""
                if v is None:
                    return np.nan
                try:
                    fv = float(v)
                    return np.nan if math.isnan(fv) else int(round(fv))
                except (ValueError, TypeError):
                    return np.nan

            # Assemble the denormalised carrier call dictionary matching CARRIER_COLUMNS
            carrier_dict = {
                "variant_id": variant_id,
                "sample_id": sname,
                "genotype": gt_str,
                "concordance": concordance,
                "number_of_callers": concordance,
                "supporting_callers": ",".join(supporting_callers),
                "qual_norm": qual_norm,
                "mean_qual_norm": mean_qual_norm,
                "best_tool": str(best_tool) if best_tool else "",
                "best_tool_raw_score": best_tool_raw,
                "best_tool_metric": str(best_tool_metric) if best_tool_metric else "",
                "rd_ratio": _safe_float(rd_ratio, 4),
                "l2r_mean": _safe_float(l2r_mean, 4),
                "log2_ratio": _safe_float(log2_ratio, 4),
                "depth_ratio": _safe_float(depth_ratio, 4),
                "polarity_consistent_l2r": _safe_float(
                    feat_row.get("polarity_consistent_l2r"),
                    4,
                ),
                "bin_weight": _safe_float(bin_weight, 4),
                "l2r_dev": _safe_float(l2r_dev, 4),
                "l2r_flank_diff": _safe_float(l2r_flank_diff, 4),
                "n_probes_flank": _safe_int(n_probes_flank),
                "gc_dev": _safe_float(gc_dev, 4),
                "is_extreme_gc": _safe_int(is_extreme_gc),
                "is_low_mappability": _safe_int(is_low_mappability),
                "probe_density": _safe_float(p_density, 4),
                "overhang_ratio": _safe_float(overhang_ratio, 4),
                "n_probes_consensus": _safe_int(feat_row.get("n_probes_consensus")),
                "poor_target_fraction": _safe_float(feat_row.get("poor_target_fraction"), 4),
                "is_all_poor_targets": _safe_int(feat_row.get("is_all_poor_targets")),
                "is_consensus_anchored": _safe_int(feat_row.get("is_consensus_anchored")),
                "strvctvre_score": _safe_float(feat_row.get("strvctvre_score"), 4),
            }
            # Propagate all 11 pangenome graph alignment columns (NaN for linear BWA-MEM cohorts)
            for _pg_col in PANGENOME_CARRIER_COLUMNS:
                carrier_dict[_pg_col] = _safe_float(feat_row.get(_pg_col), 4)

            # Backfill variant-level pg_refgap_overlap_pct from carrier TSV if --pangenome-refgaps-bed was not passed
            if math.isnan(genomic_rec["pg_refgap_overlap_pct"]):
                _rg_val = _safe_float(feat_row.get("pg_refgap_overlap_pct"), 4)
                if not math.isnan(_rg_val):
                    genomic_rec["pg_refgap_overlap_pct"] = _rg_val

            # 3. Add tool-specific normalized quality scores and raw metrics (handling GCNV/GATK_GCNV aliases)
            for c_name in SUPPORTED_CALLERS:
                c_lower = c_name.lower()
                is_feat_hit = feat_row.get(f"is_{c_lower}", 0) == 1
                if not is_feat_hit and c_name == "GATK_GCNV":
                    is_feat_hit = feat_row.get("is_gcnv", 0) == 1
                is_caller = 1 if (c_name in supporting_callers or is_feat_hit) else 0
                carrier_dict[f"is_{c_lower}"] = is_caller

                # Prefer VCF FORMAT/QS_<CALLER> and fall back to per-sample feature TSV qual_norm_<caller>
                val_qs = sample_call.get(f"QS_{c_name}")
                if val_qs is None and c_name == "GATK_GCNV":
                    val_qs = sample_call.get("QS_GCNV")
                if val_qs is None:
                    val_qs = feat_row.get(f"qual_norm_{c_lower}")
                    if val_qs is None and c_name == "GATK_GCNV":
                        val_qs = feat_row.get("qual_norm_gcnv")
                try:
                    carrier_dict[f"qs_{c_lower}"] = round(float(val_qs), 2) if val_qs is not None else np.nan
                except (ValueError, TypeError):
                    carrier_dict[f"qs_{c_lower}"] = np.nan

                # Retain caller-native raw quality (OQ) and score metric label (OAS) for provenance auditing
                val_oq = sample_call.get(f"OQ_{c_name}")
                if val_oq is None and c_name == "GATK_GCNV":
                    val_oq = sample_call.get("OQ_GCNV")
                try:
                    carrier_dict[f"oq_{c_lower}"] = round(float(val_oq), 2) if val_oq is not None else np.nan
                except (ValueError, TypeError):
                    carrier_dict[f"oq_{c_lower}"] = np.nan

                val_oas = sample_call.get(f"OAS_{c_name}")
                if val_oas is None and c_name == "GATK_GCNV":
                    val_oas = sample_call.get("OAS_GCNV", "")
                carrier_dict[f"oas_{c_lower}"] = str(val_oas) if val_oas is not None else ""

            # Mirror GATK-gCNV indicator into the legacy is_gcnv column
            carrier_dict["is_gcnv"] = carrier_dict.get("is_gatk_gcnv", 0)

            # Backfill mean normalised quality from available per-caller scores when FORMAT tag is missing
            if math.isnan(carrier_dict["mean_qual_norm"]):
                available_qs = [carrier_dict[f"qs_{c.lower()}"] for c in SUPPORTED_CALLERS if not math.isnan(carrier_dict.get(f"qs_{c.lower()}", np.nan))]
                if available_qs:
                    carrier_dict["mean_qual_norm"] = round(float(sum(available_qs) / len(available_qs)), 2)

            # Backfill best_tool metadata by selecting the caller with the highest normalised quality score
            if not carrier_dict["best_tool"]:
                valid_callers = [(c, carrier_dict.get(f"qs_{c.lower()}", -1.0)) for c in SUPPORTED_CALLERS if not math.isnan(carrier_dict.get(f"qs_{c.lower()}", np.nan))]
                if valid_callers:
                    best_c = max(valid_callers, key=lambda x: x[1])[0]
                    carrier_dict["best_tool"] = best_c
                    carrier_dict["best_tool_raw_score"] = carrier_dict.get(f"oq_{best_c.lower()}", np.nan)
                    carrier_dict["best_tool_metric"] = carrier_dict.get(f"oas_{best_c.lower()}", "")

            carrier_call_records.append(carrier_dict)
    finally:
        # Close C-level pysam file handles deterministically even if parsing raises mid-stream
        vcf.close()
        if fasta_obj:
            fasta_obj.close()

    # Construct schema-locked DataFrames so 0-variant cohorts still emit valid relational tables
    df_variants = pd.DataFrame(cohort_variant_records, columns=VARIANT_COLUMNS)
    df_genomic = pd.DataFrame(genomic_feature_records, columns=GENOMIC_COLUMNS)
    df_carriers = pd.DataFrame(carrier_call_records, columns=CARRIER_COLUMNS)

    logging.info(f"Synthesized {len(df_variants)} cohort variants and {len(df_carriers)} carrier calls.")

    # Build the denormalised carrier matrix joining carrier metrics with variant and genomic context
    df_merged_features = pd.merge(df_variants, df_genomic, on="variant_id", how="left")
    merged_carrier_cols = CARRIER_COLUMNS + [c for c in df_merged_features.columns if c != "variant_id"]
    if not df_carriers.empty:
        df_carrier_matrix = pd.merge(df_carriers, df_merged_features, on="variant_id", how="left")
    else:
        df_carrier_matrix = pd.DataFrame(columns=merged_carrier_cols)

    prefix = os.path.join(args.outdir, args.output_prefix)

    # 4. Export to SQLite Database (always creates tables & indexes cleanly even for 0 variants/carriers)
    sqlite_path = f"{prefix}.db"
    logging.info(f"Writing SQLite database to {sqlite_path}...")
    conn = sqlite3.connect(sqlite_path)
    df_variants.to_sql("cohort_variants", conn, if_exists="replace", index=False)
    df_genomic.to_sql("genomic_features", conn, if_exists="replace", index=False)
    df_carriers.to_sql("carrier_calls", conn, if_exists="replace", index=False)
    df_carrier_matrix.to_sql("cohort_carrier_matrix", conn, if_exists="replace", index=False)

    # Create B-tree indexes on join keys, genomic coordinates, and sample IDs for fast analytical queries
    cursor = conn.cursor()
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_var_id ON cohort_variants (variant_id);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_var_coords ON cohort_variants (chrom, start, end);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_var_mech ON cohort_variants (mutational_mechanism);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_gen_var_id ON genomic_features (variant_id);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_car_var_id ON carrier_calls (variant_id);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_car_sample_id ON carrier_calls (sample_id);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_matrix_sample ON cohort_carrier_matrix (sample_id);")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_matrix_var ON cohort_carrier_matrix (variant_id);")

    # Expose a convenience SQL view combining cohort_variants with genomic_features
    cursor.execute("""
        CREATE VIEW IF NOT EXISTS v_cohort_features AS
        SELECT 
            v.*,
            g.gc_content,
            g.gc_flank_upstream_500bp,
            g.gc_flank_downstream_500bp,
            g.n_target_probes,
            g.probe_density_per_kb,
            g.segdup_overlap_pct,
            g.pg_refgap_overlap_pct
        FROM cohort_variants v
        LEFT JOIN genomic_features g ON v.variant_id = g.variant_id;
    """)
    conn.commit()
    conn.close()

    # 5. Export to Compressed TSVs (always writes headered carriers.tsv.gz even for 0 carriers; AUD-083)
    tsv_variants = f"{prefix}.variants.tsv.gz"
    tsv_carriers = f"{prefix}.carriers.tsv.gz"
    logging.info(f"Writing compressed TSVs: {tsv_variants} and {tsv_carriers}...")
    df_merged_features.to_csv(tsv_variants, sep="\t", index=False, compression="gzip")
    df_carrier_matrix.to_csv(tsv_carriers, sep="\t", index=False, compression="gzip")

    # 6. Optional Parquet export (skipped gracefully if pyarrow/fastparquet is not installed in the container)
    try:
        parquet_path = f"{prefix}.parquet"
        df_carrier_matrix.to_parquet(parquet_path, index=False)
        logging.info(f"Writing Parquet database to {parquet_path}...")
    except Exception as _exc:
        _cnv_log_suppressed("build_cohort_feature_database.py:668", _exc)

    logging.info("Cohort Feature Database creation complete.")


if __name__ == "__main__":
    __import__("sys").exit(_cnv_run_diag(main, "build_cohort_feature_database.py"))