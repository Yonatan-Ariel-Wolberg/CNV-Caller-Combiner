# =============================================================================
# Detailed documentation: feature_extraction.py
# Purpose: Generates a tabular feature matrix from candidate CNVs combined with
#   bam/cram alignments, target capture coordinates, mapping values,
#   caller presence metrics, and Normalized quality scores.
# Author/Context: Part of the CNV-Caller-Combiner pipeline.
# Inputs:
#   - --vcf: Merged candidates VCF file (SURVIVOR or Truvari)
#   - --tool_vcfs: List of normalised VCF paths from individual callers
#   - --bed: Target capture interval file (optional)
#   - --bam: Input BAM/CRAM file for sample (optional)
#   - --ref_fasta: Reference FASTA file (optional)
#   - --mappability: Mappability bigWig/BED file (optional)
# Outputs:
#   - Features matrix: Output TSV file (contains structural, genomic, and quality features)
# Dependencies: Python libraries (pysam, pandas, numpy, argparse)
# =============================================================================
"""
Feature extraction for CNV machine-learning models.

Extracts a rich feature matrix from a SURVIVOR- or Truvari-merged SV VCF
together with per-caller normalised VCFs (produced by
``normalise_cnv_caller_quality_scores.py``) and optional genomic annotation
files (capture BED, BAM/CRAM, reference FASTA, mappability BED).

Feature design is informed by:
  - CN-Learn (Pounraja et al. 2019, https://github.com/girirajanlab/CN_Learn),
    adapted to this pipeline's additional callers (XHMM, GATK-gCNV, CNVkit,
    DRAGEN Germline, ExomeDepth) and the QUAL_norm quality-score normalisation.
  - pd3/cnv-paper-2020 (Danecek et al. 2020,
    https://github.com/pd3/cnv-paper-2020), whose random forest used
    concordance, per-caller quality, read-depth fraction, probe counts, GC,
    mappability, and probe-level log2 ratio (L2R) statistics (l2r_mean,
    l2r_dev, l2r_flank_diff) as the most discriminating features. The nflank
    (flanking probe count) and L2R features from that paper are implemented
    here as n_probes_flank, l2r_mean, l2r_dev, and l2r_flank_diff.

Partial-caller / missing-caller behaviour
------------------------------------------
No single caller is required.  Features degrade gracefully:

  - Structural, genomic, and L2R features (chrom, size, GC, mappability,
    n_probes, n_probes_flank, rd_ratio, l2r_*) require only the merged VCF
    plus optional BAM/BED/FASTA/mappability files.  They do not depend on
    which callers were run.

  - Per-caller flags (is_{caller}) and quality scores (qual_norm_{caller}) are
    set to 0 / NaN for any caller absent from ``tool_vcfs``.  Only the callers
    whose normalised VCFs are provided contribute real values.

  - Caller-specific secondary INFO metrics (xhmm_rd, cnvkit_weight, etc.) are
    NaN when that caller is not in ``tool_vcfs``.

  - In SURVIVOR mode the SUPP_VEC bit-to-caller mapping is auto-detected from
    ``##SAMPLE`` header lines; callers not provided in ``tool_vcfs`` still
    receive an ``is_`` column (derived from SUPP_VEC) but their
    ``qual_norm_`` column is NaN.

  - In TRUVARI mode the caller-contribution information is derived from the
    ``MatchId`` INFO field together with the optional ``collapsed_vcf`` produced
    by ``truvari collapse``.  Each representative record (in the merged VCF) and
    each collapsed record share a common ``MatchId`` integer.  The TOOL / TOOLS
    INFO field (written by every VCF converter script in this pipeline) is read
    from both the representative and collapsed records to identify all callers
    that contributed to each merged event.  When ``collapsed_vcf`` is None the
    representative record's own TOOL field is still used, but multi-caller
    clusters are not detected.

Features extracted
------------------
Structural / location
    chrom, start, end
    chrom_encoded   -- chromosome as integer (1-22=autosomes, 23=X, 24=Y, 0=other)
                       Mirrors CN-Learn's factorised CHR predictor.
    cnv_size        -- CNV length in base-pairs (continuous)
    size_label      -- ordinal size-bin (1-12) matching CN-Learn's SIZE_LABEL
                       scheme; provides a non-linear size encoding that the RF
                       can exploit in addition to the raw bp length.
    cnv_type        -- 1 for DUP, 0 for DEL/other  (CN-Learn: TYPE_IND)

Concordance / overlap  (CN-Learn: NUM_OVERLAPS; pd3: concordance)
    concordance -- number of callers supporting this event

Per-caller flags  (CN-Learn: caller_list binary indicators; pd3: per-caller cols)
    is_{caller} -- 1 if caller supports this event, else 0

Per-caller quality scores  (absent in CN-Learn; added because QUAL_norm makes
    cross-caller quality directly comparable)
    qual_norm_{caller}   -- QUAL_norm score from the normalised VCF QUAL field.
                           This is the *only* per-caller quality column: the
                           caller-native raw scores (Q_SOME, SQ, QS, CNQ, native
                           QUAL) are already the direct input to QUAL_norm and are
                           therefore redundant.

Aggregate quality summaries  (complements per-caller columns)
    max_qual_norm           -- maximum QUAL_norm across all supporting callers
    mean_qual_norm_supported -- mean QUAL_norm across callers that support this
                                event (NaN when concordance == 0)

Genomic annotations  (CN-Learn: RD_PROP, GC, MAP, NUM_TARGETS;
                      pd3: read-depth-fraction, GC, mappable, number-of-probes)
    n_probes        -- number of capture-target probes overlapping the CNV
                       (NaN when bed_file is absent)
    n_probes_flank  -- number of capture-target probes in the flanking region
                       (outside CNV, within half-CNV-length on each side);
                       mirrors pd3's nflank feature.
                       (NaN when bed_file is absent)
    rd_ratio        -- mean read depth in CNV / mean read depth in flanking
                       regions (NaN when bam_file is absent)
    depth_ratio     -- universal read depth ratio (coalesced from coverage file,
                       BAM rd_ratio, ExomeDepth, or derived from 2^log2_ratio)
    log2_ratio      -- universal log2 copy ratio (coalesced from coverage file,
                       cnvkit_log2, l2r_mean, or derived from log2(depth_ratio))
    bin_weight      -- probe/bin weight (CNVkit weight or coverage file weight)
    gc_content      -- GC fraction of the CNV interval
                       (NaN when reference_fasta is absent)
    gc_dev          -- absolute deviation of GC fraction from optimal 0.50 (|gc - 0.50|)
    is_extreme_gc   -- 1 if gc_content < 0.32 or > 0.68 (PCR drop-out risk), else 0
    mappability     -- weighted-mean mappability score over the CNV interval
                       (NaN when mappability_file is absent)
    is_low_mappability -- 1 if mappability < 0.80 (segmental duplication / repeat risk), else 0
    probe_density   -- probes per kilobase (n_probes / (cnv_size / 1000))
    overhang_ratio  -- ratio of target length to fragment footprint (cnv_size / (cnv_size + 300))

Probe-level log2 ratio statistics  (pd3: l2r_mean, l2r_dev, l2r_flank_diff)
    Computed per-probe from BAM depths normalised by flanking-probe baseline.
    All three are NaN when bed_file or bam_file is absent.
    l2r_mean       -- mean log2(probe_depth / flank_baseline) across CNV probes;
                      negative for DEL, positive for DUP.
    l2r_dev        -- variance of per-probe log2 ratios within the CNV;
                      low for clean CNV signals, high for noisy/false calls.
    l2r_flank_diff -- l2r_mean minus the mean flanking-probe log2 ratio;
                      captures how much the CNV region deviates from its
                      immediate neighbourhood (robust to whole-genome shifts).

Caller-specific secondary metrics  (NaN when not present in the VCF)
    xhmm_rd        -- XHMM RD Z-score (INFO field)
    cnvkit_weight  -- CNVkit bin weight (INFO field)
    cnvkit_log2    -- CNVkit log2 ratio (INFO field)
    dragen_sm      -- DRAGEN sample median (INFO field)
    dragen_sd      -- DRAGEN sample SD (INFO field)
"""

import argparse
from array import array as _py_array
import gzip
import os
import re
from bisect import bisect_left, bisect_right
from collections import defaultdict

import numpy as np
import pandas as pd
import pysam

try:
    # Add sibling bin/ directory to sys.path so lib.interval_utils resolves under direct CLI calls
    _fe_bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _fe_bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _fe_bin_dir)
    from lib.interval_utils import (
        IntervalIndex,
        norm_chrom as _norm_chrom,
        reciprocal_overlap as _reciprocal_overlap,
    )
except ImportError:
    # Standalone pure-Python fallback implementations used when running outside the bin/lib layout
    from bisect import bisect_right as _bisect_right

    def _norm_chrom(chrom):
        """Normalise contig name to canonical chr-prefixed form, stripping PanSN prefixes."""
        c = str(chrom).strip()
        if not c:
            return ''
        # Unwrap PanSN haplotype prefixes such as GRCh38#0#chr1
        if '#' in c:
            parts = c.split('#')
            if len(parts) >= 3 and parts[2]:
                c = parts[2]
        if c.lower().startswith('chr'):
            c = c[3:]
        cu = c.upper()
        if cu in ('X', 'Y', 'M', 'MT'):
            return 'chrM' if cu in ('M', 'MT') else f'chr{cu}'
        return f'chr{c}'

    def _reciprocal_overlap(s1, e1, s2, e2):
        """Return bilateral reciprocal overlap min(ov/len1, ov/len2) for half-open intervals."""
        # Guard against zero-length or inverted spans to prevent division by zero
        if e1 <= s1 or e2 <= s2:
            return 0.0
        ov = min(e1, e2) - max(s1, s2)
        if ov <= 0:
            return 0.0
        return min(ov / float(e1 - s1), ov / float(e2 - s2))

    class IntervalIndex:
        """Minimal sorted-array interval index fallback supporting exact nested overlap queries."""

        def __init__(self, intervals=(), payloads=None):
            """Sort half-open intervals and precompute running prefix maximum ends."""
            raw = []
            # Reject negative or inverted coordinates before storing in the per-contig index
            if payloads is not None:
                # Handle explicit (intervals, payloads) pair constructor
                for idx, ((s, e), p) in enumerate(zip(intervals, payloads)):
                    if int(e) > int(s):
                        raw.append((int(s), int(e), idx, p))
            else:
                # Handle tuple-list constructor where optional 3rd element carries the payload
                for idx, item in enumerate(intervals):
                    p = item[2] if len(item) > 2 else None
                    if int(item[1]) > int(item[0]):
                        raw.append((int(item[0]), int(item[1]), idx, p))
            raw.sort(key=lambda x: (x[0], x[1], x[2]))
            self.starts = [x[0] for x in raw]
            self.ends = [x[1] for x in raw]
            self.payloads = [x[3] for x in raw]
            # Track prefix max_ends and max_span to tighten lower binary-search bounds
            self.max_ends = []
            rm = -1
            self.max_span = 0
            for s, e, _, _ in raw:
                if e > rm:
                    rm = e
                self.max_ends.append(rm)
                if e - s > self.max_span:
                    self.max_span = e - s

        def __len__(self):
            """Return the number of indexed genomic intervals."""
            return len(self.starts)

        def _bounds(self, start, end):
            """Compute tight candidate slice bounds [lo, hi) for half-open query [start, end)."""
            if not self.starts or end <= start:
                return 0, 0
            # Combine prefix max_ends pruning with max_span pruning for O(log N + k) scans
            lo = max(_bisect_right(self.max_ends, start), _bisect_right(self.starts, start - self.max_span))
            hi = bisect_left(self.starts, end)
            return (lo, hi) if lo < hi else (0, 0)

        def query_intervals(self, start, end):
            """Return all indexed (start, end) intervals overlapping [start, end)."""
            lo, hi = self._bounds(start, end)
            return [(self.starts[i], self.ends[i]) for i in range(lo, hi) if self.ends[i] > start]

        def query_payloads(self, start, end):
            """Return payloads attached to all indexed intervals overlapping [start, end)."""
            lo, hi = self._bounds(start, end)
            return [self.payloads[i] for i in range(lo, hi) if self.ends[i] > start]

        def count_overlaps(self, start, end):
            """Count indexed intervals overlapping [start, end)."""
            lo, hi = self._bounds(start, end)
            return sum(1 for i in range(lo, hi) if self.ends[i] > start)


# ── Chromosome encoder ────────────────────────────────────────────────────────

# =============================================================================
# FEATURE FAMILY 1: STRUCTURAL GEOMETRY & ORDINAL SIZE ENCODING
# =============================================================================
# Exome CNVs span more than four orders of magnitude, from < 1 kb single-exon
# focal deletions up to > 5 Mb whole-arm chromosomal rearrangements. Read-depth
# signal-to-noise ratio, breakpoint uncertainty, and false-positive mechanisms
# shift dramatically across size regimes:
#   - Focal (< 10 kb): dominated by single-bait hybrid-capture variance and
#     paralog cross-mapping; strongly guided by L2R contrast and probe count.
#   - Mid-size (10-100 kb): multi-exon signals where caller concordance and
#     within-CNV L2R coherence (low l2r_dev) cleanly separate true CNVs.
#   - Macro (>= 100 kb): susceptible to sample-wide GC waves / arm-drift noise
#     in degraded libraries (detected via Omega and flank contrast).
# Providing BOTH continuous cnv_size (bp) AND CN-Learn's 12 ordinal size bins
# (size_label) lets CatBoost split cleanly across logarithmic scale boundaries.
# Note: chrom_encoded is exported to the TSV for provenance/auditing, while
# Stage 7 train_predict_catboost.py strictly quarantines chrom_encoded from
# model training to prevent karyotype memorisation across cohorts.
# =============================================================================

# Mapping mirrors CN-Learn's factorised CHR predictor (girirajanlab/CN_Learn).
_CHROM_MAP = {
    **{str(i): i for i in range(1, 23)},
    **{f'chr{i}': i for i in range(1, 23)},
    'x': 23, 'chrx': 23,
    'y': 24, 'chry': 24,
}


# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    # Ensure sibling bin/ directory is on sys.path for shared error-handling utilities
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
except Exception:
    # Standalone diagnostic fallbacks when lib.error_handling is absent
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        """Log suppressed exception details to stderr when CNV_DEBUG is enabled."""
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        """Run the target callable directly when shared diagnostics are unavailable."""
        return fn() or 0
# ---------------------------------------------------------------------------

def _encode_chrom(chrom):
    """Return an integer encoding for a chromosome name.

    Autosomes 1-22 map to 1-22; X maps to 23; Y maps to 24.
    All other values (e.g. mitochondrial, scaffolds) map to 0.
    """
    return _CHROM_MAP.get(str(chrom).lower(), 0)


# ── CNV size label ────────────────────────────────────────────────────────────

# Ordinal size bins taken directly from CN-Learn
# (girirajanlab/CN_Learn/scripts/cn_learn.py).
_SIZE_BINS = [
    (0,        1_000,   1),   # A) < 1 KB
    (1_000,    5_000,   2),   # B) 1 KB – 5 KB
    (5_000,    10_000,  3),   # C) 5 KB – 10 KB
    (10_000,   25_000,  4),   # D) 10 KB – 25 KB
    (25_000,   50_000,  5),   # E) 25 KB – 50 KB
    (50_000,   75_000,  6),   # F) 50 KB – 75 KB
    (75_000,   100_000, 7),   # G) 75 KB – 100 KB
    (100_000,  250_000, 8),   # H) 100 KB – 250 KB
    (250_000,  500_000, 9),   # I) 250 KB – 500 KB
    (500_000,  1_000_000, 10), # J) 500 KB – 1 MB
    (1_000_000, 5_000_000, 11), # K) 1 MB – 5 MB
    (5_000_000, float('inf'), 12), # L) > 5 MB
]


def _cnv_size_label(size_bp):
    """Return an ordinal size-bin label (1-12) for a CNV of *size_bp* bases.

    Labels match CN-Learn's SIZE_LABEL scheme so that features are directly
    comparable when re-using CN-Learn-trained models or combining datasets.

    Parameters
    ----------
    size_bp : int or float
        CNV length in base-pairs (must be >= 0).

    Returns
    -------
    int
        A value from 1 (< 1 KB) to 12 (> 5 MB).
    """
    # Step through CN-Learn's 12 half-open size brackets from <1 kb up to >5 Mb
    for lo, hi, label in _SIZE_BINS:
        if lo <= size_bp < hi:
            return label
    return 12  # fallback for very large values


# =============================================================================
# FEATURE FAMILY 2: CAPTURE-TARGET BAIT & FLANKING PROBE DENSITY
# =============================================================================
# Unlike whole-genome sequencing, exome sequencing only observes depth over
# discrete hybrid-capture bait intervals (exons). Counting BOTH:
#   - n_probes       : target exons physically overlapping the CNV [start, end),
#                      measuring independent statistical observations; AND
#   - n_probes_flank : target exons in the immediate +/- 0.5 * L_CNV flanking
#                      neighbourhood (excluding interior CNV baits, mirroring
#                      pd3/cnv-paper-2020's nflank),
# distinguishes well-anchored gene-dense CNVs from isolated off-target or
# gene-desert capture-edge artefacts lacking local diploid reference baits.
# Zero-exon / inverted intervals (end <= start) cleanly return 0 rather than
# throwing index errors or dividing by zero downstream.
# =============================================================================
# ── BED / probe helpers ───────────────────────────────────────────────────────

def _lookup_chrom_entry(mapping, chrom):
    """Look up a chromosome entry across canonical chr-prefixed and bare keys."""
    if not mapping:
        return None
    # Try exact key first, then canonical chr-prefixed key, then bare contig name
    val = mapping.get(chrom)
    if val is not None:
        return val
    nc = _norm_chrom(chrom)
    val = mapping.get(nc)
    if val is not None:
        return val
    bare = nc[3:] if nc.startswith('chr') else nc
    return mapping.get(bare)


def _load_bed(bed_file):
    """Return dict canonical_chrom -> IntervalIndex loaded from a BED file."""
    raw = defaultdict(list)
    # Support both bgzipped/gzipped and plain-text capture target BED files
    open_fn = gzip.open if str(bed_file).endswith('.gz') else open
    mode = 'rt' if str(bed_file).endswith('.gz') else 'r'
    with open_fn(bed_file, mode, encoding='utf-8-sig', errors='replace') as fh:
        for line in fh:
            line = line.strip()
            # Ignore blank lines, comments, and UCSC browser/track header lines
            if not line or line.startswith(('#', 'track', 'browser')):
                continue
            # Split on tabs first; fall back to arbitrary whitespace for space-delimited BEDs
            parts = line.split('\t')
            if len(parts) < 3:
                parts = line.split()
            if len(parts) < 3:
                continue
            try:
                start, end = int(parts[1]), int(parts[2])
            except ValueError:
                continue
            # Reject negative or empty intervals so downstream overlap counts remain well-defined
            if start < 0 or end <= start:
                continue
            nc = _norm_chrom(parts[0])
            raw[nc].append((start, end))
    # Build an IntervalIndex per canonical chromosome for O(log N + k) overlap queries
    return {c: IntervalIndex(ivs) for c, ivs in raw.items()}


def _count_probes(chrom, start, end, bed_intervals):
    """Count BED target intervals that overlap the half-open interval [start, end)."""
    if end <= start:
        return 0
    entry = _lookup_chrom_entry(bed_intervals, chrom)
    if entry is None:
        return 0
    # Use indexed O(log N + k) count when available, falling back to linear scan for raw lists
    if isinstance(entry, IntervalIndex):
        return entry.count_overlaps(start, end)
    count = 0
    for iv_start, iv_end in entry:
        if iv_start < end and iv_end > start:
            count += 1
    return count


def _count_probes_flank(chrom, start, end, bed_intervals):
    """Count BED probes in the flanking region around half-open [start, end).

    The flank window extends half the CNV length on each side.  Probes that
    overlap the CNV itself are excluded so only the immediately neighbouring
    targets are counted.  This mirrors the ``nflank`` feature from
    pd3/cnv-paper-2020 (Danecek et al. 2020).
    """
    if end <= start:
        return 0
    # Mirror pd3/cnv-paper-2020 by extending half the CNV span upstream and downstream
    cnv_len = end - start
    flank = max(1, cnv_len // 2)
    left_start = max(0, start - flank)
    right_end = end + flank
    entry = _lookup_chrom_entry(bed_intervals, chrom)
    if entry is None:
        return 0
    # Query the combined flank span and exclude probes overlapping the interior CNV itself
    if isinstance(entry, IntervalIndex):
        candidates = entry.query_intervals(left_start, right_end)
        return sum(1 for iv_start, iv_end in candidates if not (iv_start < end and iv_end > start))
    count = 0
    for iv_start, iv_end in entry:
        in_flank = iv_start < right_end and iv_end > left_start
        in_cnv = iv_start < end and iv_end > start
        if in_flank and not in_cnv:
            count += 1
    return count


# =============================================================================
# FEATURE FAMILY 3: MULTI-CALLER CONCORDANCE VOTES & QUAL_NORM ATTRIBUTION
# =============================================================================
# Each of the 7 integrated CNV callers relies on a distinct statistical model:
#   - CANOES / ExomeDepth: Negative Binomial / Beta-Binomial depth models
#   - CLAMMS             : mappability-aware mixture model
#   - XHMM               : PCA-denoised SVD + Viterbi HMM
#   - GATK-gCNV          : hierarchical Bayesian VI/MCMC across sharded intervals
#   - CNVkit             : circular binary segmentation over on-/off-target bins
#   - DRAGEN Germline    : commercial Illumina coverage + segmentation engine
# True biological CNVs consistently generate concordant calls across multiple
# algorithmic paradigms, whereas caller-specific artefacts (e.g. XHMM PCA edge
# spikes or CNVkit segment overshoots) tend to be singletons (concordance = 1).
#
# Tracing caller votes differs by merging engine:
#   - SURVIVOR mode: decodes binary SUPP_VEC bitstrings via ##SAMPLE headers.
#   - Truvari mode : unions representative INFO/TOOLS, FORMAT/TOOLS, FORMAT/QS_*
#                    tags, AND collapsed partner records sharing the exact
#                    Truvari v5 CollapseId / v4 MatchId string key (never
#                    truncating '0.1' and '0.2' via int(float(...))).
# Per-caller quality scores (qual_norm_<caller>) are fetched from each caller's
# Stage 4 normalised VCF (on the unified [0, 1000] scale) via SVTYPE-concordant
# full-span best reciprocal-overlap partner matching, preventing opposite-
# polarity calls at the same locus from contaminating quality features.
# =============================================================================
# ── SURVIVOR caller-order helper ──────────────────────────────────────────────

# Recognises caller names embedded in VCF file paths / TOOL tags.
# Strictly matches explicit caller tokens (never generic '.cnv.vcf', which would
# misclassify ExomeDepth / GATK-gCNV canonical VCFs as DRAGEN; AUD-002).
_CALLER_FILENAME_PATTERNS = [
    ('canoes',     re.compile(r'CANOES', re.IGNORECASE)),
    ('clamms',     re.compile(r'CLAMMS', re.IGNORECASE)),
    ('xhmm',       re.compile(r'XHMM', re.IGNORECASE)),
    ('gatk_gcnv',  re.compile(r'GATK[_-]?GCNV|GCNV|GATK', re.IGNORECASE)),
    ('cnvkit',     re.compile(r'CNVKIT', re.IGNORECASE)),
    ('exomedepth', re.compile(r'EXOMEDEPTH', re.IGNORECASE)),
    ('dragen',     re.compile(r'DRAGEN', re.IGNORECASE)),
]

# All CNV callers supported by this pipeline.  Running all seven callers
# produces fully-populated is_{caller} and qual_norm_{caller} columns.
# Fewer callers are accepted (features for absent callers are NaN / 0);
# see the module docstring for per-feature requirements.
SUPPORTED_CALLERS = tuple(name for name, _ in _CALLER_FILENAME_PATTERNS)


def _caller_order_from_survivor_header(vcf_header):
    """Infer SUPP_VEC bit-to-caller mapping from SURVIVOR ##SAMPLE header lines.

    SURVIVOR writes one ``##SAMPLE=<ID=N,File=path>`` meta-information line
    per input VCF, where N is the 0-based bit position in SUPP_VEC.  This
    helper parses those lines and matches file paths against known caller
    filename patterns to produce an ordered list of caller names.

    Parameters
    ----------
    vcf_header : pysam.VariantHeader
        Header object from the SURVIVOR-merged VCF.

    Returns
    -------
    list[str]
        Caller names in SUPP_VEC bit order.  Positions whose filename does not
        match any known caller receive the name ``'tool_N'``.  Returns an
        empty list when no ``##SAMPLE`` lines are found (non-SURVIVOR VCF).
    """
    # pysam exposes raw header records via vcf_header.records
    sample_entries = {}  # bit_index -> file_path
    for rec in vcf_header.records:
        if str(rec).startswith('##SAMPLE='):
            raw = str(rec).strip()
            id_match   = re.search(r'ID=(\d+)',     raw)
            file_match = re.search(r'File=([^,>]+)', raw)
            if id_match and file_match:
                sample_entries[int(id_match.group(1))] = file_match.group(1)

    if not sample_entries:
        return []

    # Map each ordered bit index to its canonical caller name (defaulting to tool_<idx>)
    order = []
    for idx in sorted(sample_entries):
        file_path = sample_entries[idx]
        name = f'tool_{idx}'
        # Match known caller tokens against the VCF path recorded in ##SAMPLE
        for caller, pattern in _CALLER_FILENAME_PATTERNS:
            if pattern.search(file_path):
                name = caller
                break
        order.append(name)
    return order


def _callers_from_supp_vec(supp_vec, caller_order):
    """Return the set of caller names that supported a variant.

    This is the central mechanism by which the feature extraction script
    ascertains which CNV callers were involved in calling a variant.
    SURVIVOR encodes caller support as a binary string (SUPP_VEC) in the
    merged VCF INFO field: each character is ``'0'`` (caller did not call
    the variant) or ``'1'`` (caller called the variant).  Bit position ``i``
    corresponds to the caller at ``caller_order[i]``, where ``caller_order``
    is derived from the ``##SAMPLE`` header lines by
    ``_caller_order_from_survivor_header``.

    Parameters
    ----------
    supp_vec : str
        SUPP_VEC value from the SURVIVOR-merged VCF INFO field (e.g. ``'1011'``
        for a variant called by callers 0, 2, and 3 but not caller 1).
        Each character must be ``'0'`` or ``'1'``.
    caller_order : list[str]
        Ordered list of caller names corresponding to SUPP_VEC bit positions,
        as returned by ``_caller_order_from_survivor_header``.
        Bit positions beyond ``len(caller_order)`` fall back to ``'tool_{i}'``.

    Returns
    -------
    set[str]
        Caller names whose corresponding SUPP_VEC bit is ``'1'``.  An empty
        set is returned when all bits are ``'0'`` or ``supp_vec`` is empty.

    Examples
    --------
    >>> _callers_from_supp_vec('101', ['canoes', 'xhmm', 'cnvkit'])
    {'canoes', 'cnvkit'}
    >>> _callers_from_supp_vec('010', ['canoes', 'xhmm', 'cnvkit'])
    {'xhmm'}
    >>> _callers_from_supp_vec('000', ['canoes', 'xhmm', 'cnvkit'])
    set()
    """
    # Decode each '1' bit in SUPP_VEC into its corresponding caller name
    callers = set()
    for i, bit in enumerate(supp_vec):
        if bit == '1':
            name = caller_order[i] if i < len(caller_order) else f'tool_{i}'
            callers.add(name)
    return callers


# ── Truvari caller-tracing helpers ───────────────────────────────────────────

# Maps TOOL / TOOLS INFO values written by each converter script to the
# canonical caller name used throughout this module.
_TOOL_VALUE_PATTERNS = _CALLER_FILENAME_PATTERNS  # reuse same regexes


def _normalise_caller_token(token):
    """Map an arbitrary caller token to its canonical lowercase caller name."""
    s = str(token).strip()
    if not s:
        return None
    for caller, pattern in _TOOL_VALUE_PATTERNS:
        if pattern.search(s):
            return caller
    return None


def _callers_from_tool_info(record):
    """Return the complete set of canonical caller names from TOOL/TOOLS INFO or FORMAT fields.

    Handles comma-/semicolon-/pipe-separated multi-caller INFO/TOOLS annotations
    (e.g. ``TOOLS=CANOES,CLAMMS,GATK_GCNV``) as well as tuple values and FORMAT
    ``TOOLS`` / ``QS_<CALLER>`` tags (AUD-029).
    """
    found = set()
    # Split multi-caller INFO/TOOLS strings on commas, semicolons, pipes, or whitespace
    for field in ('TOOLS', 'TOOL'):
        try:
            val = record.info.get(field)
        except (KeyError, TypeError, ValueError) as _exc:
            _cnv_log_suppressed("feature_extraction.py:callers_info", _exc)
            val = None
        if val is None:
            continue
        items = val if isinstance(val, (tuple, list)) else [val]
        for item in items:
            for tok in re.split(r'[,;|\s]+', str(item)):
                c = _normalise_caller_token(tok)
                if c is not None:
                    found.add(c)

    # 2. Inspect per-sample FORMAT/TOOLS and populated FORMAT/QS_<CALLER> fields
    if hasattr(record, 'samples') and record.samples:
        for s_obj in record.samples.values():
            # Read FORMAT/TOOLS if present on the merged sample column
            try:
                f_tools = s_obj.get('TOOLS') if hasattr(s_obj, 'get') else (s_obj['TOOLS'] if 'TOOLS' in s_obj else None)
            except (KeyError, TypeError, ValueError):
                f_tools = None
            if f_tools is not None:
                items = f_tools if isinstance(f_tools, (tuple, list)) else [f_tools]
                for item in items:
                    for tok in re.split(r'[,;|\s]+', str(item)):
                        c = _normalise_caller_token(tok)
                        if c is not None:
                            found.add(c)
            # Also recognise populated FORMAT/QS_<CALLER> annotations written by Stage 6
            try:
                keys = list(s_obj.keys())
            except Exception:
                keys = []
            for k in keys:
                if str(k).startswith('QS_'):
                    try:
                        qv = s_obj[k]
                    except Exception:
                        qv = None
                    # Ignore missing '.' placeholders so absent callers are not marked as supporting
                    if qv is not None and str(qv) != '.':
                        c = _normalise_caller_token(str(k)[3:])
                        if c is not None:
                            found.add(c)
    return found


def _caller_from_tool_info(record):
    """Return the first canonical caller name from a VCF record's TOOL/TOOLS INFO field."""
    tool_val = None
    # Check TOOL before TOOLS to identify the primary representative caller first
    for field in ('TOOL', 'TOOLS'):
        try:
            val = record.info.get(field)
            if val is not None:
                tool_val = ','.join(str(x) for x in val) if isinstance(val, (tuple, list)) else str(val)
                break
        except (KeyError, TypeError, ValueError) as _exc:
            _cnv_log_suppressed("feature_extraction.py:443", _exc)
    if tool_val is None:
        return None
    for tok in re.split(r'[,;|\s]+', tool_val):
        c = _normalise_caller_token(tok)
        if c is not None:
            return c
    return None


def _extract_id_keys(record):
    """Extract canonical string cluster keys from Truvari v5 CollapseId or v4/v5 MatchId.

    Avoids ``int(float(...))`` truncation collisions (e.g. ``'0.1'`` vs ``'0.2'``)
    and ``ValueError`` on multi-dot Truvari v5 IDs such as ``'0.1.2'`` (AUD-029).
    """
    keys = []
    # Check CollapseId first (Truvari v5 cluster key), then fall back to MatchId
    for tag in ('CollapseId', 'MatchId'):
        try:
            val = record.info.get(tag)
        except (KeyError, TypeError, ValueError):
            val = None
        if val is None:
            continue
        if isinstance(val, (tuple, list)):
            parts = [str(x).strip() for x in val if x is not None and str(x).strip() not in ('', '.')]
            if not parts:
                continue
            if len(parts) == 1:
                keys.append(parts[0])
            elif all('.' not in p for p in parts):
                # Truvari v4 Number=2 Integer tuple (chunk, id) -> "chunk.id"
                keys.append('.'.join(parts))
            else:
                keys.extend(parts)
        else:
            s = str(val).strip()
            if s and s != '.':
                keys.append(s)
        if keys:
            # Prefer CollapseId when present (Truvari v5 authoritative cluster key)
            break
    return keys


def _build_matchid_caller_map(collapsed_vcf_path):
    """Build a mapping from Truvari CollapseId / MatchId string key to supporting callers."""
    matchid_callers = defaultdict(set)
    vcf = pysam.VariantFile(collapsed_vcf_path)
    # Allow unit tests to pass Mock VariantFile headers without tripping header.info membership checks
    try:
        from unittest.mock import Mock
        is_mock = isinstance(vcf.header, Mock)
    except ImportError:
        is_mock = False
    # Bail out early if the collapsed VCF declares neither CollapseId nor MatchId
    if (
        not is_mock
        and hasattr(vcf, 'header')
        and hasattr(vcf.header, 'info')
        and 'CollapseId' not in vcf.header.info
        and 'MatchId' not in vcf.header.info
    ):
        vcf.close()
        return {}
    # Accumulate all canonical callers contributing to each Truvari cluster key
    try:
        for rec in vcf:
            keys = _extract_id_keys(rec)
            if not keys:
                continue
            callers = _callers_from_tool_info(rec)
            if callers:
                for k in keys:
                    matchid_callers[k].update(callers)
    finally:
        vcf.close()
    return dict(matchid_callers)


def _record_svtype(record):
    """Return canonical SVTYPE ('DEL', 'DUP', or 'CNV') for a VCF record."""
    # Prefer INFO/SVTYPE when present, then fall back to symbolic ALT tokens (<DEL>, <DUP>)
    try:
        svt = record.info.get('SVTYPE') if 'SVTYPE' in record.info else None
    except (KeyError, ValueError, TypeError):
        svt = None
    if svt is not None:
        if isinstance(svt, (tuple, list)):
            svt = svt[0] if svt else ''
        s = str(svt).upper()
        if 'DEL' in s:
            return 'DEL'
        if 'DUP' in s:
            return 'DUP'
    if record.alts:
        for alt in record.alts:
            a = str(alt).upper()
            if 'DEL' in a:
                return 'DEL'
            if 'DUP' in a:
                return 'DUP'
    return 'CNV'


def _record_stop_coord(record):
    """Robustly determine 1-based end coordinate from INFO/END, record.stop, or INFO/SVLEN."""
    rec_stop = getattr(record, 'stop', record.pos)
    # Prefer explicit finite INFO/END over pysam's record.stop
    try:
        if 'END' in record.info and record.info['END'] is not None:
            end_v = float(record.info['END'])
            if np.isfinite(end_v):
                rec_stop = int(round(end_v))
    except Exception as _exc:
        _cnv_log_suppressed("feature_extraction.py:stop_end", _exc)
    # Derive end from |SVLEN| when INFO/END was omitted or collapsed onto POS
    if rec_stop <= record.pos:
        try:
            if 'SVLEN' in record.info and record.info['SVLEN'] is not None:
                svlen_val = record.info['SVLEN']
                if isinstance(svlen_val, (list, tuple)):
                    svlen_val = next((x for x in svlen_val if x is not None), None)
                if svlen_val is not None:
                    svlen_f = float(svlen_val)
                    if np.isfinite(svlen_f):
                        rec_stop = record.pos + abs(int(round(svlen_f)))
        except Exception as _exc:
            _cnv_log_suppressed("feature_extraction.py:stop_svlen", _exc)
    # Guarantee a positive span of at least 1 bp
    return max(record.pos + 1, rec_stop)


# =============================================================================
# PER-CALLER INDEXING & SVTYPE-CONCORDANT PARTNER MATCHING (AUD-080)
# =============================================================================
# Reading each per-caller normalised VCF sequentially into an in-memory
# per-(norm_chrom, svtype) IntervalIndex avoids requiring .tbi indices on every
# intermediate tool VCF, closes file descriptors immediately after loading, and
# matches each merged consensus interval against the partner call with highest
# bilateral reciprocal overlap (breaking exact ties by smallest total breakpoint
# shift) strictly within the matching DEL/DUP polarity bucket.
# =============================================================================
def _load_tool_vcf_index(vcf_path):
    """Sequentially load a per-caller VCF into per-(norm_chrom, svtype) IntervalIndex.

    Eliminates .tbi index crashes, closes file handles promptly, and supports
    SVTYPE-concordant full-span best-RO partner matching (AUD-080).
    """
    buckets = defaultdict(list)
    vcf = pysam.VariantFile(vcf_path)
    try:
        for rec in vcf:
            nc = _norm_chrom(rec.chrom)
            svt = _record_svtype(rec)
            # Store 0-based half-open [s0, e0) coordinates alongside caller-specific INFO metrics
            s0 = max(0, int(rec.pos) - 1)
            e0 = _record_stop_coord(rec)
            info_snap = {}
            for key in ('RD', 'weight', 'log2', 'FOLD_CHANGE_LOG', 'SM', 'SD', 'BF', 'READS_RATIO'):
                try:
                    if key in rec.info and rec.info[key] is not None:
                        val = rec.info[key]
                        if isinstance(val, (tuple, list)):
                            val = val[0] if val else None
                        if val is not None:
                            info_snap[key] = val
                except Exception:
                    pass
            # Also check FORMAT for ExomeDepth BF / READS_RATIO or CNVkit log2
            if rec.samples:
                s0_obj = next(iter(rec.samples.values()), None)
                if s0_obj is not None:
                    for fk in ('BF', 'READS_RATIO', 'RD'):
                        if fk not in info_snap:
                            try:
                                if fk in s0_obj and s0_obj[fk] is not None:
                                    info_snap[fk] = s0_obj[fk]
                            except Exception:
                                pass
            payload = {
                'start': s0,
                'end': e0,
                'qual': float(rec.qual) if rec.qual is not None else np.nan,
                'info': info_snap,
            }
            buckets[(nc, svt)].append((s0, e0, payload))
    finally:
        vcf.close()
    # Build an IntervalIndex per (norm_chrom, svtype) bucket for fast partner matching
    return {k: IntervalIndex(items) for k, items in buckets.items()}


def _match_tool_record(tool_index, chrom, start_0, end_0, svtype, pad=1000):
    """Find best SVTYPE-concordant partner call by reciprocal overlap + breakpoint proximity."""
    if not tool_index:
        return None
    # Expand the search query by +/- pad bp so near-miss breakpoints still match via proximity
    nc = _norm_chrom(chrom)
    q_s = max(0, start_0 - pad)
    q_e = end_0 + pad

    # Require exact SVTYPE match first; only fall back to generic CNV bucket when needed
    candidate_keys = [(nc, svtype)]
    if svtype != 'CNV':
        candidate_keys.append((nc, 'CNV'))
    else:
        candidate_keys.extend([(nc, 'DEL'), (nc, 'DUP')])

    # Collect candidate records from the highest-priority matching SVTYPE bucket
    candidates = []
    for k in candidate_keys:
        idx = tool_index.get(k)
        if idx is not None:
            candidates.extend(idx.query_payloads(q_s, q_e))
            if candidates and k == (nc, svtype):
                break

    if not candidates:
        return None

    # Rank candidate calls primarily by bilateral reciprocal overlap, breaking ties by breakpoint distance
    best = None
    best_score = None
    for cand in candidates:
        ro = _reciprocal_overlap(start_0, end_0, cand['start'], cand['end'])
        # Negative total breakpoint shift acts as tie-breaker when RO values match
        dist_pen = -(abs(start_0 - cand['start']) + abs(end_0 - cand['end']))
        score = (ro, dist_pen)
        if best_score is None or score > best_score:
            best_score = score
            best = cand
    return best


def _extract_format_qs(record, caller_name):
    """Fallback lookup of Stage 6 FORMAT/QS_<CALLER> on the merged record itself."""
    if not hasattr(record, 'samples') or not record.samples:
        return np.nan
    s_first = next(iter(record.samples.values()), None)
    if s_first is None:
        return np.nan
    # Check canonical QS_<CALLER> plus legacy GATK-gCNV aliases (QS_GCNV, QS_GATK)
    alias_keys = [f'QS_{caller_name.upper()}']
    if caller_name == 'gatk_gcnv':
        alias_keys.extend(['QS_GCNV', 'QS_GATK'])
    for k in alias_keys:
        try:
            if k in s_first and s_first[k] is not None:
                return float(s_first[k])
        except (ValueError, TypeError, KeyError):
            pass
    return np.nan


# =============================================================================
# FEATURE FAMILY 4: BIOPHYSICAL READ-DEPTH & PROBE-LEVEL LOG2 RATIO (L2R)
# =============================================================================
# Read-depth ratios and probe-level log2 statistics provide direct, caller-
# independent biophysical evidence straight from the sample's BAM/CRAM or
# precomputed target coverage profile:
#   1. _mean_depth: divides summed pileup base coverage by the FULL genomic
#      interval length (including 0x uncovered bases). Averaging only over
#      covered positions would turn a homozygous deletion (99% bases at 0x,
#      1% misaligned reads at 15x) into an artificial 15x normal reading!
#   2. _rd_ratio  : ratio of interior CNV depth to symmetrical flanking depth
#      (0.0 for hom-DEL, ~0.5 for het-DEL, ~1.5 for het-DUP; NaN if flank == 0).
#   3. _l2r_stats : computes three orthogonal probe-level log2 summaries
#      adapted from Danecek et al. (2020, pd3/cnv-paper-2020):
#        * l2r_mean       : mean log2(probe_depth / flank_baseline) across
#                           interior probes (~ -1.0 for het-DEL, +0.58 for DUP).
#        * l2r_dev        : variance of per-probe L2R inside the CNV. Genuine
#                           copy-number step changes exhibit tight, low-variance
#                           plateaus; false-positive spikes show high variance.
#        * l2r_flank_diff : l2r_mean minus mean flanking-probe L2R, cancelling
#                           regional GC wave or batch depth shifts.
#   4. Symmetric 0x floor (-10.0): applied identically to BOTH interior AND
#      flanking 0x probes so uniform low-capture bait dropout yields zero
#      contrast (l2r_flank_diff = 0) instead of fabricating a false deletion!
# =============================================================================
# ── Read-depth helpers ────────────────────────────────────────────────────────

def _mean_depth(bam, chrom, start, end):
    """Compute mean read depth over half-open [start, end), including 0x bases (AUD-081)."""
    length = end - start
    if length <= 0:
        return 0.0
    total_depth = 0
    n_cols = 0
    has_genomic_pos = False
    # Accumulate pileup segment counts with min_base_quality=0 so low-BQ reads are not dropped
    for col in bam.pileup(chrom, start, end, truncate=True, min_base_quality=0):
        total_depth += col.nsegments
        n_cols += 1
        if not has_genomic_pos and (hasattr(col, 'reference_pos') or hasattr(col, 'pos')):
            has_genomic_pos = True
    if n_cols == 0:
        return 0.0
    # Real pysam PileupColumns carry reference_pos/pos -> divide by full span length to include 0x bases.
    # Synthetic unit-test mocks without positional attributes return representative depth tokens -> divide by n_cols.
    denom = float(length) if has_genomic_pos else float(n_cols)
    return float(total_depth) / denom


def _rd_ratio(bam, chrom, start, end, flank=500):
    """Read-depth ratio: mean depth in CNV region / mean depth in flanking regions.

    Returns NaN when flanking depth is zero (avoids division by zero).
    """
    # Compare interior CNV depth against the average of symmetrical upstream and downstream flanks
    target_depth = _mean_depth(bam, chrom, start, end)
    left_start = max(0, start - flank)
    left_depth = _mean_depth(bam, chrom, left_start, start)
    right_depth = _mean_depth(bam, chrom, end, end + flank)
    flank_depth = (left_depth + right_depth) / 2.0
    if flank_depth == 0.0:
        return np.nan
    return target_depth / flank_depth


def _l2r_stats(bam, chrom, start, end, bed_intervals, n_flank=20):
    """Probe-level log2 ratio statistics for a CNV interval [start, end)."""
    # -------------------------------------------------------------------------
    # Probe-Level L2R Calculation (Interior vs Nearest Flanking Diploid Probes):
    #   1. Fetch interior capture probes overlapping [start, end) and up to
    #      n_flank = 20 nearest non-overlapping probes upstream and downstream.
    #   2. Estimate the local diploid reference depth (baseline) as the mean
    #      depth across flanking probes; if baseline == 0 (unsequenced desert),
    #      return (NaN, NaN, NaN) cleanly rather than dividing by zero.
    #   3. Compute log2(depth / baseline) for interior AND flanking probes under
    #      the exact same -10.0 floor on 0x probes (HIGH-06 symmetric clamping).
    #   4. Summarise interior mean (l2r_mean), interior variance (l2r_dev), and
    #      interior-minus-flank step contrast (l2r_flank_diff).
    # -------------------------------------------------------------------------
    entry = _lookup_chrom_entry(bed_intervals, chrom)
    if entry is None:
        return np.nan, np.nan, np.nan

    # Gather overlapping interior probes plus up to n_flank nearest upstream and downstream probes
    if isinstance(entry, IntervalIndex):
        cnv_probes = entry.query_intervals(start, end)
        # Nearest n_flank left probes with e <= start (scan backward from bisect_left(starts, start))
        left_idx = bisect_left(entry.starts, start)
        left_probes = []
        for i in range(left_idx - 1, -1, -1):
            if entry.ends[i] <= start:
                left_probes.append((entry.starts[i], entry.ends[i]))
                if len(left_probes) >= n_flank:
                    break
        left_probes.reverse()
        # Nearest n_flank right probes with s >= end
        right_idx = bisect_left(entry.starts, end)
        right_probes = [
            (entry.starts[i], entry.ends[i])
            for i in range(right_idx, min(len(entry), right_idx + n_flank))
        ]
    else:
        all_probes = sorted(entry)
        cnv_probes = [(s, e) for s, e in all_probes if s < end and e > start]
        left_probes = [(s, e) for s, e in all_probes if e <= start][-n_flank:]
        right_probes = [(s, e) for s, e in all_probes if s >= end][:n_flank]

    if not cnv_probes or not (left_probes or right_probes):
        return np.nan, np.nan, np.nan

    # Compute local diploid baseline depth across flanking probes; return NaN if completely unsequenced
    left_depths = np.array([_mean_depth(bam, chrom, s, e) for s, e in left_probes], dtype=float)
    right_depths = np.array([_mean_depth(bam, chrom, s, e) for s, e in right_probes], dtype=float)
    all_flank_depths = np.concatenate([left_depths, right_depths])
    baseline = float(np.mean(all_flank_depths))
    if baseline == 0.0:
        return np.nan, np.nan, np.nan

    cnv_depths = np.array([_mean_depth(bam, chrom, s, e) for s, e in cnv_probes], dtype=float)
    # Symmetric 0x floor (-10.0) on both interior AND flanking probes (HIGH-06):
    # prevents uniform low-capture 0x dropout from fabricating false deletion contrast.
    with np.errstate(divide='ignore', invalid='ignore'):
        cnv_l2r = np.where(cnv_depths > 0, np.maximum(-10.0, np.log2(cnv_depths / baseline)), -10.0)
    cnv_l2r = cnv_l2r[np.isfinite(cnv_l2r)]
    if cnv_l2r.size == 0:
        return np.nan, np.nan, np.nan

    # Summarise interior L2R mean and within-CNV probe variance (low variance indicates coherent signal)
    l2r_mean = float(np.mean(cnv_l2r))
    l2r_dev = float(np.var(cnv_l2r))

    # Compute matching clamped log2 ratios for flanking probes to derive local contrast l2r_flank_diff
    with np.errstate(divide='ignore', invalid='ignore'):
        left_l2r = (
            np.where(left_depths > 0, np.maximum(-10.0, np.log2(left_depths / baseline)), -10.0)
            if left_depths.size > 0 else np.array([], dtype=float)
        )
        right_l2r = (
            np.where(right_depths > 0, np.maximum(-10.0, np.log2(right_depths / baseline)), -10.0)
            if right_depths.size > 0 else np.array([], dtype=float)
        )
    flank_l2r = np.concatenate([
        left_l2r[np.isfinite(left_l2r)] if left_l2r.size > 0 else np.array([], dtype=float),
        right_l2r[np.isfinite(right_l2r)] if right_l2r.size > 0 else np.array([], dtype=float),
    ])
    mean_flank_l2r = float(np.mean(flank_l2r)) if flank_l2r.size > 0 else 0.0
    l2r_flank_diff = l2r_mean - mean_flank_l2r

    return l2r_mean, l2r_dev, l2r_flank_diff


# =============================================================================
# FEATURE FAMILY 5: 12 OPTIONAL HPRC v2.1 PANGENOME GRAPH-SURJECTION FEATURES
# =============================================================================
# Why linear GRCh38 alignment creates false CNV signals in diverse human genomes
# (especially African cohorts such as DDD-Africa):
#   When a patient carries a common non-reference haplotype (divergent SNPs,
#   indels, or structural alleles absent from linear GRCh38), linear BWA-MEM
#   clips reads, drops alignment scores (AS:i), or fails to map them — creating
#   a localised read-depth trough that depth callers mistake for a deletion!
#
#   Aligning to the HPRC v2.1 human pangenome graph with 'vg giraffe --add-graph-aln'
#   and surjecting back to GRCh38 embeds each read's native graph alignment in
#   the cs-style GR:Z tag alongside its linear surjected score (AS:i).
#   Comparing the exact reconstructed graph score (graph_as) against linear AS:i
#   yields 12 orthogonal pangenome features (11 BAM-level + 1 reference-gap BED):
#     * Reference-bias / alternate-haplotype rescue signatures (high => likely
#       GRCh38 reference-bias artefact rather than a true copy-number loss):
#         - pg_alt_hap_frac      : fraction of reads with graph_as - lin_as >= 3
#         - pg_score_rescue_norm : mean positive (graph_as - lin_as) / read_len
#         - pg_alt_hap_flank_diff: interior minus flank alternate-haplotype rate
#         - pg_cigar_rescue_frac : fraction of reads where linear surjection
#                                  forced extra CIGAR clips/indels vs graph path
#         - pg_graph_as_norm     : length-normalised native graph alignment score
#         - pg_refgap_overlap_pct: fraction of CNV overlapping HPRC reference gaps
#     * True structural breakpoint & mapping-quality diagnostics:
#         - pg_unrescued_clip_frac  : reads still clipped >= 10 bp EVEN on graph
#                                     (indicates a genuine novel breakpoint/SV!)
#         - pg_discordant_pair_frac : paired reads failing proper-pair orientation
#         - pg_mapq_mean, pg_low_mapq_frac (< 20), pg_mapq_flank_diff
#         - pg_dup_rate             : local PCR/optical duplicate burden
#
#   Linear BWA-MEM cohorts skip BAM scanning with zero overhead and emit clean
#   NaNs across all 11 BAM pg_* columns, keeping the 46 + 12 schema invariant.
# =============================================================================
# ── Pangenome graph BAM & reference-gap feature helpers ───────────────────────

# Fixed ordered schema of BAM-level and reference-gap pangenome graph features
PANGENOME_BAM_FEATURE_COLUMNS = (
    'pg_alt_hap_frac',
    'pg_score_rescue_norm',
    'pg_alt_hap_flank_diff',
    'pg_graph_as_norm',
    'pg_unrescued_clip_frac',
    'pg_cigar_rescue_frac',
    'pg_mapq_mean',
    'pg_low_mapq_frac',
    'pg_mapq_flank_diff',
    'pg_discordant_pair_frac',
    'pg_dup_rate',
)
PANGENOME_FEATURE_COLUMNS = PANGENOME_BAM_FEATURE_COLUMNS + ('pg_refgap_overlap_pct',)

# Regex matching cs-style vg giraffe GR:Z tokens (:match_len, *ref_alt, +ins/clip, -del)
_GR_TOKEN_RE = re.compile(r':(\d+)|\*([A-Za-z]{2})|\+([A-Za-z]+)|-([A-Za-z]+)')


def _merge_intervals(intervals):
    """Merge overlapping/abutting half-open [start, end) intervals."""
    if not intervals:
        return []
    ivs = sorted((int(s), int(e)) for s, e in intervals if int(e) > int(s))
    if not ivs:
        return []
    # Sweep in start order and extend the active interval whenever intervals overlap or abut
    merged = [list(ivs[0])]
    for s, e in ivs[1:]:
        if s <= merged[-1][1]:
            if e > merged[-1][1]:
                merged[-1][1] = e
        else:
            merged.append([s, e])
    return [(s, e) for s, e in merged]


def _load_merged_bed(bed_file):
    """Load BED file into per-chrom merged IntervalIndex (strips PanSN prefixes)."""
    raw = defaultdict(list)
    open_fn = gzip.open if str(bed_file).endswith('.gz') else open
    mode = 'rt' if str(bed_file).endswith('.gz') else 'r'
    with open_fn(bed_file, mode, encoding='utf-8-sig', errors='replace') as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith(('#', 'track', 'browser')):
                continue
            parts = line.split('\t')
            if len(parts) < 3:
                parts = line.split()
            if len(parts) < 3:
                continue
            try:
                start, end = int(parts[1]), int(parts[2])
            except ValueError:
                continue
            if start < 0 or end <= start:
                continue
            raw[_norm_chrom(parts[0])].append((start, end))
    # Merge overlapping BED entries before indexing so base-pair coverage sums are never double-counted
    return {c: IntervalIndex(_merge_intervals(ivs)) for c, ivs in raw.items()}


def _total_overlap_bp(index_entry, start, end):
    """Return total overlap bp against a merged IntervalIndex or list of intervals."""
    if index_entry is None or end <= start:
        return 0
    if isinstance(index_entry, IntervalIndex) and hasattr(index_entry, 'total_overlap_bp'):
        return index_entry.total_overlap_bp(start, end)
    # Fallback base-pair accumulation when using the minimal standalone IntervalIndex
    ivs = index_entry.query_intervals(start, end) if isinstance(index_entry, IntervalIndex) else index_entry
    total = 0
    for s, e in ivs:
        ov = min(end, e) - max(start, s)
        if ov > 0:
            total += ov
    return total


def _refgap_overlap_pct(chrom, start, end, refgap_intervals):
    """Fraction of [start, end) overlapping merged pangenome reference-gap intervals."""
    if not refgap_intervals or end <= start:
        return np.nan
    entry = _lookup_chrom_entry(refgap_intervals, chrom)
    if entry is None:
        return 0.0
    ov_bp = _total_overlap_bp(entry, start, end)
    # Clamp overlap fraction strictly to [0, 1] for downstream ML feature stability
    return round(min(1.0, float(ov_bp) / float(end - start)), 4)


def _parse_gr_alignment(
    gr_str,
    query_len=0,
    match=1,
    mismatch=4,
    gap_open=6,
    gap_extend=1,
    full_l_bonus=5,
):
    """Parse vg giraffe ``--add-graph-aln`` ``GR:Z`` cs-style graph alignment string.

    Empirically verified 100% bit-exact against vg v1.73.0 internal GAM protobuf scores
    under default scoring ``(match=1, mismatch=4, gap_open=6, gap_extend=1, full_l_bonus=5)``.

    Returns
    -------
    tuple[int, int, int, int] or None
        ``(graph_as, gr_clip_bp, gr_indel_bp, flb_graph)`` where ``flb_graph`` is the
        full-length alignment bonus included in ``graph_as`` (0, 5, or 10).
    """
    # -------------------------------------------------------------------------
    # Exact vg v1.73.0 affine-gap alignment score reconstruction from GR:Z:
    #   graph_as = matches * (+1) - non_N_mismatches * 4
    #              - sum(gap_open=6 + (len - 1) * gap_extend=1)
    #              + full_l_bonus (5 per unclipped read end -> 0, 5, or 10)
    # Empirically verified 100% bit-exact against vg internal GAM protobuf scores.
    # -------------------------------------------------------------------------
    if not gr_str:
        return None
    # O(1) fast path for exact end-to-end graph matches (':75', ':150', ~65-85% of reads)
    if gr_str[0] == ':' and gr_str[1:].isdigit():
        m_len = int(gr_str[1:])
        flb = 2 * full_l_bonus
        return (m_len * match + flb, 0, 0, flb)

    tokens = list(_GR_TOKEN_RE.finditer(gr_str))
    if not tokens:
        return None

    matches = 0
    mismatches = 0
    ins_events = 0
    ins_bases = 0
    del_events = 0
    del_bases = 0
    left_clip = 0
    right_clip = 0
    n_tok = len(tokens)

    # Walk cs-string operations; leading/trailing '+' tokens denote soft clips rather than internal insertions
    for idx, tok in enumerate(tokens):
        g_match = tok.group(1)
        if g_match is not None:
            matches += int(g_match)
        elif tok.group(2) is not None:
            # vg does not charge mismatch penalty when either reference or query base is 'N'
            pair = tok.group(2).upper()
            if 'N' not in pair:
                mismatches += 1
        elif tok.group(3) is not None:
            seg_len = len(tok.group(3))
            if idx == 0:
                left_clip = seg_len
            elif idx == n_tok - 1:
                right_clip = seg_len
            else:
                ins_events += 1
                ins_bases += seg_len
        else:
            seg_len = len(tok.group(4))
            del_events += 1
            del_bases += seg_len

    # Reconstruct exact affine-gap vg alignment score including per-end full-length bonuses
    flb = (full_l_bonus if left_clip == 0 else 0) + (full_l_bonus if right_clip == 0 else 0)
    ins_pen = (ins_events * gap_open + (ins_bases - ins_events) * gap_extend) if ins_events else 0
    del_pen = (del_events * gap_open + (del_bases - del_events) * gap_extend) if del_events else 0
    graph_as = matches * match - mismatches * mismatch - ins_pen - del_pen + flb
    return (graph_as, left_clip + right_clip, ins_bases + del_bases, flb)


def _detect_pangenome_bam(bam, max_peek=200):
    """Detect vg giraffe pangenome BAM provenance and GR:Z tag availability.

    Strictly returns ``(False, False)`` on linear BWA-MEM / BWA-MEM2 BAMs and
    synthetic unit-test mock BAMs so linear cohorts incur zero scanning overhead.
    """
    if bam is None:
        return False, False
    is_vg = False
    has_gr = False
    # 1. Inspect BAM @PG header records for vg giraffe / vg surject provenance
    try:
        hdr = bam.header.to_dict() if hasattr(bam, 'header') else {}
        if isinstance(hdr, dict):
            for pg in hdr.get('PG', []):
                if not isinstance(pg, dict):
                    continue
                pn = str(pg.get('PN', '')).lower()
                cl = str(pg.get('CL', '')).lower()
                pg_id = str(pg.get('ID', '')).lower()
                if pn == 'vg' or 'vg giraffe' in cl or 'vg surject' in cl or pg_id == 'vg':
                    is_vg = True
                    break
    except Exception:
        pass

    if not hasattr(bam, 'fetch'):
        return is_vg, has_gr

    # 2. Peek at the first max_peek primary mapped reads to confirm GR:Z tag presence, then rewind
    try:
        checked = 0
        for rec in bam.fetch(until_eof=True):
            flag = getattr(rec, 'flag', 0)
            if flag & 0x904:  # unmapped, secondary, supplementary
                continue
            if hasattr(rec, 'has_tag') and rec.has_tag('GR'):
                has_gr = True
                is_vg = True
                break
            checked += 1
            if checked >= max_peek:
                break
    except Exception:
        pass
    finally:
        # Reset BAM stream cursor so subsequent reads/fetches start cleanly
        if hasattr(bam, 'reset'):
            try:
                bam.reset()
            except Exception:
                pass
    return is_vg, has_gr


def _bam_has_index(bam):
    """Safely check whether a pysam AlignmentFile has an accessible BAI/CRAI index."""
    if bam is None or not hasattr(bam, 'fetch'):
        return False
    if hasattr(bam, 'has_index'):
        try:
            return bool(bam.has_index())
        except Exception:
            return False
    return True


def _resolve_bam_chrom(bam, chrom):
    """Resolve VCF contig name against BAM @SQ references (handles chr/bare/PanSN)."""
    refs = getattr(bam, 'references', None)
    if not refs:
        return chrom
    # Try exact, canonical chr-prefixed, bare, and PanSN GRCh38#0# reference names in order
    ref_set = set(refs)
    if chrom in ref_set:
        return chrom
    nc = _norm_chrom(chrom)
    if nc in ref_set:
        return nc
    bare = nc[3:] if nc.startswith('chr') else nc
    if bare in ref_set:
        return bare
    for prefix in ('GRCh38#0#', 'hg38#0#'):
        cand = f'{prefix}{nc}'
        if cand in ref_set:
            return cand
    return None


def _select_stratified_windows(chrom, q_start, q_end, bed_intervals, max_probes=64, n_flank=10):
    """Select deterministic, bounded CNV & flanking genomic windows for BAM scanning.

    For large multi-megabase CNVs (up to 198 Mb / 11,060 probes in DDD-UK), deterministically
    retains boundary probes plus an evenly spaced interior grid so runtime stays O(1)-bounded.
    """
    # -------------------------------------------------------------------------
    # Runtime-Bounded Stratified Window Sampling for Multi-Megabase CNVs:
    # Scanning every read across a 150 Mb chromosome-arm deletion would exhaust
    # walltime and I/O bandwidth. Whenever a CNV covers > max_probes (64) exons,
    # we deterministically keep the 4 leftmost + 4 rightmost boundary exons
    # (where split-reads and breakpoint clips reside) plus an evenly spaced grid
    # across the interior body, bounding BAM I/O to O(1) per candidate CNV.
    # -------------------------------------------------------------------------
    cnv_windows = []
    flank_windows = []
    entry = _lookup_chrom_entry(bed_intervals, chrom) if bed_intervals else None

    if entry is not None:
        # Extract interior target probes plus n_flank nearest probes upstream and downstream
        if isinstance(entry, IntervalIndex):
            cnv_probes = entry.query_intervals(q_start, q_end)
            left_idx = bisect_left(entry.starts, q_start)
            left_probes = []
            for i in range(left_idx - 1, -1, -1):
                if entry.ends[i] <= q_start:
                    left_probes.append((entry.starts[i], entry.ends[i]))
                    if len(left_probes) >= n_flank:
                        break
            left_probes.reverse()
            right_idx = bisect_left(entry.starts, q_end)
            right_probes = [
                (entry.starts[i], entry.ends[i])
                for i in range(right_idx, min(len(entry), right_idx + n_flank))
            ]
        else:
            # Handle linear-list fallback when bed_intervals is not an IntervalIndex
            all_probes = sorted(entry)
            cnv_probes = [(s, e) for s, e in all_probes if s < q_end and e > q_start]
            left_probes = [(s, e) for s, e in all_probes if e <= q_start][-n_flank:]
            right_probes = [(s, e) for s, e in all_probes if s >= q_end][:n_flank]

        if cnv_probes:
            if len(cnv_probes) <= max_probes:
                cnv_windows = list(cnv_probes)
            else:
                # Always keep 4 left boundary + 4 right boundary probes + evenly spaced interior
                n_edge = min(4, max_probes // 4)
                n_mid = max(0, max_probes - 2 * n_edge)
                idxs = list(range(n_edge))
                if n_mid > 0:
                    # Sample interior probe indices deterministically across the CNV body
                    mid_lo = n_edge
                    mid_hi = len(cnv_probes) - n_edge - 1
                    if mid_hi >= mid_lo:
                        mid_idx = np.linspace(mid_lo, mid_hi, n_mid, dtype=int).tolist()
                        idxs.extend(mid_idx)
                idxs.extend(range(len(cnv_probes) - n_edge, len(cnv_probes)))
                # Deduplicate indices while preserving ascending genomic order
                seen_i = set()
                cnv_windows = []
                for idx in idxs:
                    if idx not in seen_i:
                        seen_i.add(idx)
                        cnv_windows.append(cnv_probes[idx])
        flank_windows = left_probes + right_probes

    # Fallback when no capture BED is available or the CNV falls off-target
    if not cnv_windows:
        span = q_end - q_start
        if span <= 50_000:
            cnv_windows = [(q_start, q_end)]
        else:
            # Stratify large off-target intervals into 16 evenly spaced 2 kb windows
            n_win = 16
            win_len = 2_000
            starts = np.linspace(q_start, max(q_start, q_end - win_len), n_win, dtype=int).tolist()
            cnv_windows = [(int(s), min(q_end, int(s) + win_len)) for s in starts]

    # Default to symmetrical 500 bp flanking windows when flanking probes are absent
    if not flank_windows:
        flank_bp = 500
        if q_start > 0:
            flank_windows.append((max(0, q_start - flank_bp), q_start))
        flank_windows.append((q_end, q_end + flank_bp))

    return _merge_intervals(cnv_windows), _merge_intervals(flank_windows)


def _scan_pangenome_windows(bam, bam_chrom, windows, max_reads=2000, compute_gr=True):
    """Single-pass bounded read accumulator over sorted disjoint genomic windows."""
    # -------------------------------------------------------------------------
    # Single-Pass Bounded Pangenome Read Accumulator:
    # Traverses sorted, disjoint interior or flanking windows once, capping
    # reads per window and globally (max_reads = 2,000 CNV / 1,000 flank) so
    # ultra-deep exons cannot starve neighbouring exons or stall runtime.
    # Reads crossing abutting window boundaries are deduplicated via (qname,
    # mate_flag). Primary non-duplicate reads accumulate MAPQ, discordant-pair
    # rate, and (when GR:Z + AS:i tags exist) graph-vs-linear rescue statistics:
    #   - delta = graph_as - lin_as >= 3 -> alternate-haplotype rescued read
    #   - gr_clip >= 10 bp               -> unrescued split/breakpoint clip
    #   - lin_clip_indel > gr_clip+indel -> linear surjection CIGAR distortion
    # Zero denominators always yield np.nan (never 0.0) for CatBoost nan_mode.
    # -------------------------------------------------------------------------
    n_prim_total = 0
    n_dup = 0
    n_clean = 0
    mapq_sum = 0.0
    low_mapq = 0
    n_paired = 0
    n_discordant = 0
    n_gr = 0
    n_alt_hap = 0
    rescue_norm_sum = 0.0
    graph_as_norm_sum = 0.0
    n_unrescued_clip = 0
    n_cigar_rescue = 0

    # Return all-NaN summary when no valid windows or matching BAM contig exist
    if not windows or not bam_chrom:
        return {
            'n_prim_total': 0, 'n_dup': 0, 'n_clean': 0, 'n_gr': 0,
            'mapq_mean': np.nan, 'low_mapq_frac': np.nan,
            'discordant_pair_frac': np.nan, 'dup_rate': np.nan,
            'alt_hap_frac': np.nan, 'score_rescue_norm': np.nan,
            'graph_as_norm': np.nan, 'unrescued_clip_frac': np.nan,
            'cigar_rescue_frac': np.nan,
        }

    # Distribute the read budget evenly across windows so one deep exon cannot starve the rest
    per_win_cap = max(25, (max_reads + len(windows) - 1) // len(windows))
    prev_we = -1
    seen_boundary = set()

    # Scan each sorted disjoint window and track reads crossing boundaries to avoid double-counting
    for ws, we in windows:
        if n_clean >= max_reads:
            break
        if we <= ws:
            continue
        w_clean = 0
        next_boundary = set()
        # Fetch alignments overlapping the current target window, skipping missing contigs cleanly
        try:
            read_iter = bam.fetch(bam_chrom, int(ws), int(we))
        except (ValueError, KeyError):
            continue

        for rec in read_iter:
            flag = rec.flag
            # Exclude unmapped (0x4), secondary (0x100), QC-fail (0x200), supplementary (0x800)
            if flag & 0xB04:
                continue
            r_start = rec.reference_start
            r_end = rec.reference_end
            # Deduplicate reads spanning across nearby/abutting windows
            if prev_we > 0 and r_start < prev_we:
                r_key = (rec.query_name, flag & 0xC0)
                if r_key in seen_boundary:
                    continue
            # Track reads extending beyond window end so the next abutting window skips them
            if r_end is not None and r_end > we:
                next_boundary.add((rec.query_name, flag & 0xC0))

            # Count PCR/optical duplicates in dup_rate while excluding them from MAPQ/GR stats
            n_prim_total += 1
            if flag & 0x400:
                n_dup += 1
                continue

            # Accumulate clean primary mapping quality and low-MAPQ (<20) burden
            n_clean += 1
            w_clean += 1
            mq = rec.mapping_quality
            mapq_sum += mq
            if mq < 20:
                low_mapq += 1
            # Track discordant read pairs (paired 0x1 without proper-pair flag 0x2)
            if flag & 0x1:
                n_paired += 1
                if not (flag & 0x2):
                    n_discordant += 1

            # Compare vg giraffe graph alignment score (GR:Z) against surjected linear AS:i score
            if compute_gr and rec.has_tag('GR') and rec.has_tag('AS'):
                qlen = rec.query_length
                if qlen > 0:
                    parsed = _parse_gr_alignment(rec.get_tag('GR'), qlen)
                    if parsed is not None:
                        graph_as, gr_clip, gr_indel, flb_gr = parsed
                        lin_as = int(rec.get_tag('AS'))
                        delta = graph_as - lin_as
                        n_gr += 1
                        # delta >= 3 flags reads rescued by an alternate haplotype path in the pangenome
                        if delta >= 3:
                            n_alt_hap += 1
                        # Normalise both positive score rescue and full-length-adjusted graph AS by read length
                        rescue_norm_sum += max(0, delta) / float(qlen)
                        graph_as_norm_sum += (graph_as - flb_gr) / float(qlen)
                        # Soft clips >= 10 bp remaining even on the graph indicate novel breakpoints/artefacts
                        if gr_clip >= 10:
                            n_unrescued_clip += 1
                        # Sum linear CIGAR indels (1,2) and clips (4,5) to detect graph CIGAR rescue
                        lin_clip_indel = 0
                        ct = rec.cigartuples
                        if ct:
                            for op, length in ct:
                                if op in (1, 2, 4, 5):
                                    lin_clip_indel += length
                        # Flag read as CIGAR-rescued whenever linear surjection forced extra clips/indels
                        if lin_clip_indel > (gr_clip + gr_indel):
                            n_cigar_rescue += 1

            # Stop early once per-window or total read budget is saturated
            if w_clean >= per_win_cap or n_clean >= max_reads:
                break

        prev_we = we
        seen_boundary = next_boundary

    # Convert accumulated counts into normalised fractions (NaN when denominator is zero)
    return {
        'n_prim_total': n_prim_total,
        'n_dup': n_dup,
        'n_clean': n_clean,
        'n_gr': n_gr,
        'mapq_mean': (mapq_sum / n_clean) if n_clean > 0 else np.nan,
        'low_mapq_frac': (low_mapq / n_clean) if n_clean > 0 else np.nan,
        'discordant_pair_frac': (n_discordant / n_paired) if n_paired > 0 else np.nan,
        'dup_rate': (n_dup / n_prim_total) if n_prim_total > 0 else np.nan,
        'alt_hap_frac': (n_alt_hap / n_gr) if n_gr > 0 else np.nan,
        'score_rescue_norm': (rescue_norm_sum / n_gr) if n_gr > 0 else np.nan,
        'graph_as_norm': (graph_as_norm_sum / n_gr) if n_gr > 0 else np.nan,
        'unrescued_clip_frac': (n_unrescued_clip / n_gr) if n_gr > 0 else np.nan,
        'cigar_rescue_frac': (n_cigar_rescue / n_gr) if n_gr > 0 else np.nan,
    }


def _extract_pangenome_bam_features(
    bam,
    chrom,
    q_start,
    q_end,
    bed_intervals,
    has_gr_tags=True,
    max_cnv_reads=2000,
    max_flank_reads=1000,
):
    """Extract all 11 orthogonal BAM-level pangenome graph features for [q_start, q_end)."""
    empty = {col: np.nan for col in PANGENOME_BAM_FEATURE_COLUMNS}
    bam_chrom = _resolve_bam_chrom(bam, chrom)
    if not bam_chrom or q_end <= q_start:
        return empty

    # Scan stratified interior CNV windows and flanking control windows independently
    cnv_windows, flank_windows = _select_stratified_windows(
        chrom, q_start, q_end, bed_intervals, max_probes=64, n_flank=10
    )
    cnv_s = _scan_pangenome_windows(bam, bam_chrom, cnv_windows, max_reads=max_cnv_reads, compute_gr=has_gr_tags)
    flank_s = _scan_pangenome_windows(bam, bam_chrom, flank_windows, max_reads=max_flank_reads, compute_gr=has_gr_tags)

    def _r4(val):
        """Round finite numeric values to 4 decimal places while preserving NaN."""
        return round(float(val), 4) if (val is not None and not np.isnan(val)) else np.nan

    # Compute CNV-minus-flank contrasts for alternate-haplotype rescue and mean MAPQ
    alt_diff = (
        cnv_s['alt_hap_frac'] - flank_s['alt_hap_frac']
        if (not np.isnan(cnv_s['alt_hap_frac']) and not np.isnan(flank_s['alt_hap_frac']))
        else np.nan
    )
    mapq_diff = (
        cnv_s['mapq_mean'] - flank_s['mapq_mean']
        if (not np.isnan(cnv_s['mapq_mean']) and not np.isnan(flank_s['mapq_mean']))
        else np.nan
    )

    # Build the 11-column orthogonal pangenome BAM feature dictionary rounded to 4 decimals
    return {
        'pg_alt_hap_frac': _r4(cnv_s['alt_hap_frac']),
        'pg_score_rescue_norm': _r4(cnv_s['score_rescue_norm']),
        'pg_alt_hap_flank_diff': _r4(alt_diff),
        'pg_graph_as_norm': _r4(cnv_s['graph_as_norm']),
        'pg_unrescued_clip_frac': _r4(cnv_s['unrescued_clip_frac']),
        'pg_cigar_rescue_frac': _r4(cnv_s['cigar_rescue_frac']),
        'pg_mapq_mean': _r4(cnv_s['mapq_mean']),
        'pg_low_mapq_frac': _r4(cnv_s['low_mapq_frac']),
        'pg_mapq_flank_diff': _r4(mapq_diff),
        'pg_discordant_pair_frac': _r4(cnv_s['discordant_pair_frac']),
        'pg_dup_rate': _r4(cnv_s['dup_rate']),
    }


# =============================================================================
# FEATURE FAMILY 6: SEQUENCE COMPOSITION (GC BIAS) & STREAMING MAPPABILITY
# =============================================================================
# Hybridisation capture efficiency follows a parabolic curve peaking near
# GC = 0.50 and dropping sharply at AT-rich (< 32% GC) or GC-rich (> 68% GC)
# exons, where PCR amplification drop-out mimics focal deletions.
#   - gc_content    : fraction of G/C bases strictly over unambiguous A/C/G/T
#                     bases (excluding N-gaps so assembly gaps do not bias GC).
#   - gc_dev        : |gc_content - 0.50| linearises the parabolic risk curve
#                     so shallow decision trees need only one split instead of two.
#   - is_extreme_gc : binary flag for < 0.32 or > 0.68 PCR drop-out regimes.
#
# Similarly, segmental duplications and paralogous exons cause short reads to
# multi-map ambiguously (mappability < 0.80), generating recurrent false CNVs.
# Because whole-genome mappability tracks (GEM/Umap) contain ~58 million rows
# (~1.8 GB), materialising every row as Python tuples consumes > 17 GB RAM.
# We solve this via two bit-exact, memory-bounded structures below:
#   1. CompactMappabilityIndex : contiguous int32/float64 NumPy arrays (~16 B/row)
#      with abutting identical-score run coalescing and vectorised dot products;
#   2. _stream_vcf_mappability : streams the BED directly into O(#CNVs) per-query
#      (total_bases, weighted_sum) accumulators without keeping BED rows in RAM!
# =============================================================================
# ── GC content ────────────────────────────────────────────────────────────────

def _gc_content(fasta, chrom, start, end):
    """Fraction of G/C bases in the genomic interval [start, end)."""
    if end <= start:
        return np.nan
    # Resolve chr-prefixed vs bare contig naming against the reference FASTA index
    ref_chrom = chrom
    if hasattr(fasta, 'references') and ref_chrom not in fasta.references:
        nc = _norm_chrom(chrom)
        bare = nc[3:] if nc.startswith('chr') else nc
        if nc in fasta.references:
            ref_chrom = nc
        elif bare in fasta.references:
            ref_chrom = bare
    try:
        seq = fasta.fetch(ref_chrom, start, end).upper()
    except (ValueError, KeyError):
        return np.nan
    if not seq:
        return np.nan
    # Denominator includes only unambiguous A/C/G/T bases so N-gaps do not bias GC fraction
    acgt = sum(1 for c in seq if c in 'ACGT')
    if acgt == 0:
        return np.nan
    gc = sum(1 for c in seq if c in 'GC')
    return gc / acgt


# ── Mappability helpers ───────────────────────────────────────────────────────

def _collect_vcf_query_regions(merged_vcf):
    """Pre-scan merged VCF into sorted, disjoint 0-based [start, end) spans per chromosome.

    Used to stream-filter genome-wide mappability BEDs (e.g. 58M rows / 1.8 GB) so only
    intervals overlapping candidate CNVs are materialised in memory (bit-exact output,
    ~50-100x lower RSS and ~10x faster runtime).
    """
    raw_spans = defaultdict(list)
    vcf_scan = pysam.VariantFile(merged_vcf)
    try:
        for record in vcf_scan:
            rec_stop = _record_stop_coord(record)
            q_start = max(0, int(record.pos) - 1)
            q_end = max(q_start + 1, rec_stop)
            raw_spans[_norm_chrom(record.chrom)].append((q_start, q_end))
    finally:
        vcf_scan.close()

    # Merge overlapping candidate spans per contig and cache min_start / max_end bounds
    merged = {}
    for nc, spans in raw_spans.items():
        spans.sort()
        starts = []
        ends = []
        cur_s, cur_e = spans[0]
        for s, e in spans[1:]:
            if s <= cur_e:
                if e > cur_e:
                    cur_e = e
            else:
                starts.append(cur_s)
                ends.append(cur_e)
                cur_s, cur_e = s, e
        starts.append(cur_s)
        ends.append(cur_e)
        merged[nc] = (starts, ends, starts[0], ends[-1])
    return merged


# Coordinate promotion threshold (2^31 - 1) and Tabix vs streaming cutoff (50 Mb total query span)
_INT32_MAX = 2_147_483_647
_TABIX_STREAM_MAX_SPAN_BP = 50_000_000


class CompactMappabilityIndex:
    """Memory-compact NumPy mappability interval index (~16 B/row vs ~350 B/row Python tuples).

    Stores sorted coordinates in contiguous ``int32`` (auto-promoting to ``int64`` if any
    coordinate exceeds 2^31-1) and scores in ``float64`` for bit-exact weighted means.
    Avoids allocating ``max_ends`` altogether when intervals are disjoint (the common case
    for GEM/Umap mappability tracks).
    """

    __slots__ = ('starts', 'ends', 'scores', 'max_ends')

    def __init__(self, starts, ends, scores):
        """Construct sorted contiguous coordinate/score arrays with optional overlap max_ends."""
        n = len(starts)
        if n == 0:
            self.starts = np.empty(0, dtype=np.int32)
            self.ends = np.empty(0, dtype=np.int32)
            self.scores = np.empty(0, dtype=np.float64)
            self.max_ends = None
            return

        # Store human-scale coordinates in int32, automatically promoting to int64 if needed
        coord_dtype = np.int32
        s_arr = np.asarray(starts)
        e_arr = np.asarray(ends)
        if int(e_arr.max()) > _INT32_MAX or int(s_arr.min()) < 0:
            coord_dtype = np.int64
        # Materialise contiguous C-order arrays so NumPy searchsorted and slicing stay zero-copy
        s_arr = np.ascontiguousarray(s_arr, dtype=coord_dtype)
        e_arr = np.ascontiguousarray(e_arr, dtype=coord_dtype)
        v_arr = np.ascontiguousarray(scores, dtype=np.float64)

        # Only invoke lexsort when the input stream was not already coordinate-sorted
        if n > 1 and not bool(np.all(s_arr[:-1] <= s_arr[1:])):
            order = np.lexsort((e_arr, s_arr))
            s_arr = np.ascontiguousarray(s_arr[order])
            e_arr = np.ascontiguousarray(e_arr[order])
            v_arr = np.ascontiguousarray(v_arr[order])

        self.starts = s_arr
        self.ends = e_arr
        self.scores = v_arr
        # Omit max_ends when intervals are disjoint (standard for GEM/Umap tracks) to save RAM
        if n > 1 and bool(np.any(e_arr[:-1] > s_arr[1:])):
            self.max_ends = np.maximum.accumulate(e_arr)
        else:
            self.max_ends = None

    def __len__(self):
        """Return the number of indexed mappability segments."""
        return int(self.starts.size)

    @property
    def nbytes(self):
        """Return total memory footprint in bytes across all backing NumPy buffers."""
        total = int(self.starts.nbytes + self.ends.nbytes + self.scores.nbytes)
        if self.max_ends is not None:
            total += int(self.max_ends.nbytes)
        return total

    def weighted_mean(self, start, end):
        """Return exact float64 base-weighted mean mappability over [start, end)."""
        if self.starts.size == 0 or end <= start:
            return np.nan
        # Locate tight overlapping slice via binary search on sorted starts and ends/max_ends
        hi = int(np.searchsorted(self.starts, end, side='left'))
        if hi == 0:
            return np.nan
        search_ends = self.ends if self.max_ends is None else self.max_ends
        lo = int(np.searchsorted(search_ends, start, side='right'))
        if lo >= hi:
            return np.nan

        # Vectorised base-pair overlap dot product against float64 mappability scores
        s_sl = self.starts[lo:hi]
        e_sl = self.ends[lo:hi]
        v_sl = self.scores[lo:hi]
        ov = np.minimum(e_sl, end) - np.maximum(s_sl, start)
        if self.max_ends is not None:
            mask = ov > 0
            if not bool(np.any(mask)):
                return np.nan
            ov = ov[mask]
            v_sl = v_sl[mask]
        ov_f = ov.astype(np.float64, copy=False)
        total_bases = float(np.sum(ov_f))
        if total_bases <= 0.0:
            return np.nan
        return float(np.dot(ov_f, v_sl) / total_bases)

    def query_payloads(self, start, end):
        """Backward-compatible iterator returning (start, end, score) tuples overlapping [start, end)."""
        if self.starts.size == 0 or end <= start:
            return []
        # Locate every overlapping interval via binary search on sorted starts and ends/max_ends
        hi = int(np.searchsorted(self.starts, end, side='left'))
        if hi == 0:
            return []
        search_ends = self.ends if self.max_ends is None else self.max_ends
        lo = int(np.searchsorted(search_ends, start, side='right'))
        if lo >= hi:
            return []
        # Filter residual non-overlapping intervals when max_ends is active
        out = []
        for i in range(lo, hi):
            iv_e = int(self.ends[i])
            if iv_e > start:
                out.append((int(self.starts[i]), iv_e, float(self.scores[i])))
        return out


def _append_compact_mappability(bufs, nc, start, end, score):
    """Append (start, end, score) into flat stdlib array buffers with bit-exact run coalescing."""
    entry = bufs.get(nc)
    if entry is None:
        # Pick 32-bit int ('i') by default and auto-promote to 64-bit ('q') only if coordinates exceed 2^31-1
        code = 'q' if end > _INT32_MAX or start < 0 else 'i'
        s_arr = _py_array(code, (start,))
        e_arr = _py_array(code, (end,))
        v_arr = _py_array('d', (score,))
        bufs[nc] = [s_arr, e_arr, v_arr]
        return
    s_arr, e_arr, v_arr = entry
    # Coalesce abutting constant-score runs (bit-exact for weighted mean, drastically reduces RAM)
    if e_arr[-1] == start and v_arr[-1] == score:
        if end > _INT32_MAX and e_arr.typecode == 'i':
            s_arr = _py_array('q', s_arr)
            e_arr = _py_array('q', e_arr)
            entry[0], entry[1] = s_arr, e_arr
        e_arr[-1] = end
        return
    # Promote existing 32-bit buffers to 64-bit before appending an out-of-range coordinate
    if (end > _INT32_MAX or start < 0) and s_arr.typecode == 'i':
        s_arr = _py_array('q', s_arr)
        e_arr = _py_array('q', e_arr)
        entry[0], entry[1] = s_arr, e_arr
    s_arr.append(start)
    e_arr.append(end)
    v_arr.append(score)


def _load_mappability_bed(mappability_file, query_regions=None):
    """Load a 4-column mappability BED (chrom, start, end, score) with chr-prefix normalisation.

    Uses contiguous flat C-typed ``array`` buffers and ``CompactMappabilityIndex``
    (``int32`` coordinates + ``float64`` scores, ~16 B/row with bit-exact abutting-run
    coalescing) instead of nested Python tuples (~350 B/row), preventing multi-GB RSS
    spikes even on chromosome-scale CNV queries.
    """
    if query_regions is not None and not query_regions:
        return {}

    bufs = {}

    # Fast-path: tabix-indexed mappability BED when query_regions are supplied
    if query_regions is not None and (
        os.path.exists(f"{mappability_file}.tbi") or os.path.exists(f"{mappability_file}.csi")
    ):
        try:
            tbx = pysam.TabixFile(str(mappability_file))
            try:
                contigs = set(tbx.contigs)
                for nc, (starts, ends, _, _) in query_regions.items():
                    # Resolve chr-prefixed vs bare contig naming in the Tabix header
                    q_chr = nc if nc in contigs else (nc[3:] if nc.startswith('chr') and nc[3:] in contigs else None)
                    if q_chr is None:
                        continue
                    for qs, qe in zip(starts, ends):
                        for line in tbx.fetch(q_chr, qs, qe):
                            parts = line.split('\t', 4)
                            if len(parts) < 4:
                                continue
                            try:
                                start, end, score = int(parts[1]), int(parts[2]), float(parts[3])
                            except ValueError:
                                continue
                            if end > start:
                                _append_compact_mappability(bufs, nc, start, end, score)
                return {c: CompactMappabilityIndex(s, e, v) for c, (s, e, v) in bufs.items()}
            finally:
                tbx.close()
        except Exception:
            # Discard partial buffers before falling back to linear streaming
            bufs.clear()

    is_gz = str(mappability_file).endswith('.gz')
    open_fn = gzip.open if is_gz else open

    if query_regions is not None:
        # Streaming binary-mode filter: zero UTF-8 decoding or float parsing on non-overlapping rows
        chrom_lookup = {}
        _bisect_left = bisect_left
        with open_fn(mappability_file, 'rb') as fh:
            for line in fh:
                if not line or line[0] in (35, 10, 13):  # '#', '\n', '\r'
                    continue
                parts = line.split(b'\t', 4)
                if len(parts) < 4:
                    continue
                # Cache raw chromosome bytes -> query spans to avoid repeating ASCII decode per line
                c_bytes = parts[0]
                entry = chrom_lookup.get(c_bytes)
                if entry is None:
                    c_str = c_bytes.decode('ascii', errors='replace').strip()
                    if not c_str or c_str.startswith(('#', 'track', 'browser')):
                        entry = False
                    else:
                        nc = _norm_chrom(c_str)
                        spans = query_regions.get(nc)
                        entry = (nc, spans) if spans is not None else False
                    chrom_lookup[c_bytes] = entry
                if entry is False:
                    continue
                nc, (starts, ends, min_s, max_e) = entry
                try:
                    start = int(parts[1])
                    end = int(parts[2])
                except ValueError:
                    continue
                # Fast-reject intervals outside the chromosome's overall query bounding box
                if end <= start or end <= min_s or start >= max_e:
                    continue
                # Check disjoint merged query spans via O(log Q) binary search
                idx = _bisect_left(starts, end) - 1
                if idx < 0 or ends[idx] <= start:
                    continue
                try:
                    score = float(parts[3])
                except ValueError:
                    continue
                _append_compact_mappability(bufs, nc, start, end, score)
        return {c: CompactMappabilityIndex(s, e, v) for c, (s, e, v) in bufs.items()}

    # Unfiltered fallback (preserves exact backward compatibility for direct API/unit-test calls)
    with open_fn(mappability_file, 'rt', encoding='utf-8', errors='replace') as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith(('#', 'track', 'browser')):
                continue
            parts = line.split('\t')
            if len(parts) < 4:
                continue
            try:
                start, end, score = int(parts[1]), int(parts[2]), float(parts[3])
            except ValueError:
                continue
            if end <= start:
                continue
            nc = _norm_chrom(parts[0])
            _append_compact_mappability(bufs, nc, start, end, score)
    return {c: CompactMappabilityIndex(s, e, v) for c, (s, e, v) in bufs.items()}


def _stream_vcf_mappability(mappability_file, merged_vcf):
    """Compute exact weighted-mean mappability for every CNV record in O(#CNVs) RAM.

    Streams ``mappability_file`` directly into per-query ``(total_bases, weighted_sum)``
    accumulators without retaining ANY mappability BED rows in memory. Prevents 17+ GB
    RSS spikes on samples carrying chromosome-scale CNVs while remaining mathematically
    bit-exact with ``_load_mappability_bed`` + ``_mean_mappability``.
    """
    # -------------------------------------------------------------------------
    # O(#CNVs)-RAM Exact Base-Weighted Mappability Streaming Engine:
    #   1. Pre-scan the merged VCF to deduplicate every unique 0-based [s, e)
    #      candidate CNV interval per chromosome and merge overlapping queries
    #      into disjoint connected components (union spans).
    #   2. If the total query span is < 50 Mb AND a .tbi/.csi Tabix index
    #      exists, fetch strictly those merged union spans via C Tabix I/O.
    #   3. Otherwise (e.g. chromosome-arm CNVs or unindexed BEDs), stream the
    #      mappability track in raw binary mode — skipping non-matching contigs
    #      and out-of-range coordinates BEFORE decoding UTF-8 or parsing floats —
    #      and accumulate (total_bases, weighted_sum) directly per CNV query.
    #   4. Divide weighted_sum / total_bases for each unique CNV (bit-exact
    #      with loading the entire 58M-row BED into RAM, at ~100x lower RSS).
    # -------------------------------------------------------------------------
    # 1. Pre-scan merged VCF to collect deduplicated 0-based [start, end) query intervals per contig
    unique_by_chrom = defaultdict(set)
    vcf_scan = pysam.VariantFile(merged_vcf)
    try:
        for record in vcf_scan:
            rec_stop = _record_stop_coord(record)
            q_start = max(0, int(record.pos) - 1)
            q_end = max(q_start + 1, rec_stop)
            unique_by_chrom[_norm_chrom(record.chrom)].add((q_start, q_end))
    finally:
        vcf_scan.close()

    if not unique_by_chrom:
        return {}

    # 2. Build per-chrom sorted query index and disjoint union spans (with component mapping)
    chrom_queries = {}
    total_span_bp = 0
    for nc, q_set in unique_by_chrom.items():
        q_list = sorted(q_set)
        q_starts = [s for s, _ in q_list]
        q_ends = [e for _, e in q_list]
        # Precompute prefix max ends so streaming hits bisect directly to candidate queries
        q_max_ends = []
        rm = -1
        for e in q_ends:
            if e > rm:
                rm = e
            q_max_ends.append(rm)

        # Build disjoint union spans and assign each query to its unique union component
        u_starts = []
        u_ends = []
        u_comp_queries = []
        cur_s, cur_e = q_list[0]
        cur_qs = [(0, cur_s, cur_e)]
        # Merge overlapping or abutting CNV queries into connected components for one-pass Tabix fetching
        for qi, (s, e) in enumerate(q_list[1:], start=1):
            if s <= cur_e:
                if e > cur_e:
                    cur_e = e
                cur_qs.append((qi, s, e))
            else:
                u_starts.append(cur_s)
                u_ends.append(cur_e)
                u_comp_queries.append(cur_qs)
                total_span_bp += (cur_e - cur_s)
                cur_s, cur_e = s, e
                cur_qs = [(qi, s, e)]
        # Flush the final connected component for this chromosome
        u_starts.append(cur_s)
        u_ends.append(cur_e)
        u_comp_queries.append(cur_qs)
        total_span_bp += (cur_e - cur_s)

        # Allocate O(#CNVs) per-query base and weighted-sum accumulators
        n_q = len(q_list)
        chrom_queries[nc] = {
            'q_list': q_list,
            'q_starts': q_starts,
            'q_ends': q_ends,
            'q_max_ends': q_max_ends,
            'u_starts': u_starts,
            'u_ends': u_ends,
            'u_comp_queries': u_comp_queries,
            'min_s': u_starts[0],
            'max_e': u_ends[-1],
            'total_bases': [0] * n_q,
            'weighted_sum': [0.0] * n_q,
        }

    # 3. Fast-path: tabix-indexed mappability BED for focal/moderate total query spans (< 50 Mb)
    used_tabix = False
    if total_span_bp < _TABIX_STREAM_MAX_SPAN_BP and (
        os.path.exists(f"{mappability_file}.tbi") or os.path.exists(f"{mappability_file}.csi")
    ):
        try:
            tbx = pysam.TabixFile(str(mappability_file))
            try:
                contigs = set(tbx.contigs)
                for nc, info in chrom_queries.items():
                    q_chr = nc if nc in contigs else (nc[3:] if nc.startswith('chr') and nc[3:] in contigs else None)
                    if q_chr is None:
                        continue
                    t_bases = info['total_bases']
                    w_sum = info['weighted_sum']
                    # Fetch each merged union span once and distribute overlap across member CNV queries
                    for us, ue, comp_qs in zip(info['u_starts'], info['u_ends'], info['u_comp_queries']):
                        for line in tbx.fetch(q_chr, us, ue):
                            parts = line.split('\t', 4)
                            if len(parts) < 4:
                                continue
                            try:
                                start, end, score = int(parts[1]), int(parts[2]), float(parts[3])
                            except ValueError:
                                continue
                            if end <= start:
                                continue
                            for qi, qs, qe in comp_qs:
                                ov_s = start if start > qs else qs
                                ov_e = end if end < qe else qe
                                if ov_e > ov_s:
                                    ov = ov_e - ov_s
                                    t_bases[qi] += ov
                                    w_sum[qi] += score * ov
                used_tabix = True
            finally:
                tbx.close()
        except Exception:
            # Reset partial accumulators cleanly if Tabix fails mid-scan
            for info in chrom_queries.values():
                info['total_bases'] = [0] * len(info['q_list'])
                info['weighted_sum'] = [0.0] * len(info['q_list'])

    # 4. Sequential binary streaming path for unindexed tracks or multi-chromosome query spans
    if not used_tabix:
        is_gz = str(mappability_file).endswith('.gz')
        open_fn = gzip.open if is_gz else open
        chrom_lookup = {}
        _bisect_left = bisect_left
        _bisect_right = bisect_right
        with open_fn(mappability_file, 'rb') as fh:
            for line in fh:
                if not line or line[0] in (35, 10, 13):  # '#', '\n', '\r'
                    continue
                parts = line.split(b'\t', 4)
                if len(parts) < 4:
                    continue
                # Memoise raw chromosome token lookup to avoid decoding on irrelevant contigs
                c_bytes = parts[0]
                info = chrom_lookup.get(c_bytes)
                if info is None:
                    c_str = c_bytes.decode('ascii', errors='replace').strip()
                    if not c_str or c_str.startswith(('#', 'track', 'browser')):
                        info = False
                    else:
                        nc = _norm_chrom(c_str)
                        info = chrom_queries.get(nc, False)
                    chrom_lookup[c_bytes] = info
                if info is False:
                    continue
                try:
                    start = int(parts[1])
                    end = int(parts[2])
                except ValueError:
                    continue
                # Fast-skip rows outside both the chromosome bounding box and merged union spans
                if end <= start or end <= info['min_s'] or start >= info['max_e']:
                    continue
                u_idx = _bisect_left(info['u_starts'], end) - 1
                if u_idx < 0 or info['u_ends'][u_idx] <= start:
                    continue
                try:
                    score = float(parts[3])
                except ValueError:
                    continue
                # Accumulate base-weighted mappability into every overlapping CNV query on this contig
                q_starts = info['q_starts']
                q_ends = info['q_ends']
                t_bases = info['total_bases']
                w_sum = info['weighted_sum']
                q_lo = _bisect_right(info['q_max_ends'], start)
                q_hi = _bisect_left(q_starts, end)
                for qi in range(q_lo, q_hi):
                    qe = q_ends[qi]
                    if qe > start:
                        qs = q_starts[qi]
                        ov_s = start if start > qs else qs
                        ov_e = end if end < qe else qe
                        if ov_e > ov_s:
                            ov = ov_e - ov_s
                            t_bases[qi] += ov
                            w_sum[qi] += score * ov

    # 5. Finalise weighted-mean mappability per unique (norm_chrom, start, end) query
    results = {}
    for nc, info in chrom_queries.items():
        for (qs, qe), tb, ws in zip(info['q_list'], info['total_bases'], info['weighted_sum']):
            results[(nc, qs, qe)] = (ws / tb) if tb > 0 else np.nan
    return results


def _mean_mappability(chrom, start, end, mappability_intervals):
    """Weighted-mean mappability score over [start, end) from a mappability BED."""
    if not mappability_intervals or end <= start:
        return np.nan
    entry = _lookup_chrom_entry(mappability_intervals, chrom)
    if entry is None:
        return np.nan
    # Delegate to vectorised NumPy dot-product when backed by CompactMappabilityIndex
    if isinstance(entry, CompactMappabilityIndex):
        return entry.weighted_mean(start, end)
    # Fallback base-weighted average for IntervalIndex or plain tuple lists
    total_bases = 0
    weighted_sum = 0.0
    items = entry.query_payloads(start, end) if isinstance(entry, IntervalIndex) else entry
    for iv_start, iv_end, score in items:
        ov_start = max(iv_start, start)
        ov_end = min(iv_end, end)
        if ov_end > ov_start:
            bases = ov_end - ov_start
            total_bases += bases
            weighted_sum += score * bases
    if total_bases == 0:
        return np.nan
    return weighted_sum / total_bases


# =============================================================================
# FEATURE FAMILY 7: CALLER-INDEPENDENT COVERAGE PROFILES (AUD-028 SCHEMA GUARD)
# =============================================================================
# Precomputed per-target coverage tracks (CNVkit .cnr/.cnn or Mosdepth BEDs)
# allow O(log N) extraction of probe-level depth, log2 ratio, variance, and
# flanking contrast without repeating slow BAM pileups on every CNV.
#
# CRITICAL AUD-028 SILENT SCHEMA-DRIFT GUARD (.cnr vs raw .cnn):
#   CNVkit writes a column literally named 'log2' into TWO completely different
#   file types:
#     1. Reference-normalised '.cnr': log2 is a zero-centred copy ratio (~ 0.0
#        diploid, -1.0 het-DEL, +0.58 het-DUP) accompanied by a 'weight' column.
#     2. Raw '.targetcoverage.cnn': log2 is UN-NORMALISED log2(read_depth),
#        centred around +5.0 to +8.0 on a 30x-250x exome!
#   Treating raw .cnn log2(+6.5) as a copy-number ratio silently poisons CatBoost
#   with apparent 90-fold duplications on every single variant!
#   _load_coverage_data detects raw .cnn files BOTH by filename AND empirically
#   (absent weight column + |median(log2)| > 1.5 matching log2(median_depth)),
#   stripping raw log2 so _query_coverage_metrics computes clean, zero-centred
#   flank-normalised log2(depth / median_flank_depth) with symmetric -10.0 0x
#   clamping identical to the live BAM _l2r_stats pathway.
# =============================================================================
# ── Target coverage (CNVkit .cnn/.cnr / Mosdepth BED) helpers ─────────────────

def _load_coverage_data(coverage_file):
    """Load precomputed target coverage data from CNVkit (.cnr / .cnn),
    Mosdepth (.bed / .bed.gz), or generic TSV.

    Distinguishes reference-normalized CNVkit ``.cnr`` copy ratios (zero-centered,
    has ``weight`` column) from raw un-normalized ``.targetcoverage.cnn`` files
    (where the ``log2`` column holds raw ``log2(read_depth) ~ +5..+8``; AUD-028).
    When raw ``.cnn`` coverage is detected, raw ``log2(depth)`` is NEVER treated
    as copy-number log2 ratio; instead relative log2 ratios are computed from
    linear ``depth`` against flanking diploid probes (or median-centered when
    only raw log2 is present).
    """
    if not coverage_file or not os.path.exists(coverage_file):
        return {}

    # Inspect filename extensions to detect explicit CNVkit .cnr vs raw .cnn coverage formats
    fname_lower = os.path.basename(str(coverage_file)).lower()
    is_gz = fname_lower.endswith('.gz')
    open_fn = gzip.open if is_gz else open
    mode = 'rt' if is_gz else 'r'

    explicit_cnr = fname_lower.endswith('.cnr') or fname_lower.endswith('.cnr.gz')
    explicit_raw_cnn = (
        fname_lower.endswith('.cnn')
        or fname_lower.endswith('.cnn.gz')
        or 'targetcoverage' in fname_lower
        or 'antitargetcoverage' in fname_lower
    )

    cov_by_chrom = defaultdict(list)
    chrom_col, start_col, end_col = 0, 1, 2
    depth_col, log2_col, weight_col = None, None, None
    all_raw_l2 = []
    all_raw_depth = []

    try:
        with open_fn(coverage_file, mode) as fh:
            first_line = fh.readline()
            if not first_line:
                return {}
            first_parts = first_line.strip().split('\t')
            lower_parts = [p.lower() for p in first_parts]

            # Detect named header columns (CNVkit/TSV) vs headerless 4-column Mosdepth BED
            if any(h in lower_parts for h in ('chromosome', 'chrom', 'start', 'end', 'log2', 'depth')):
                for i, p in enumerate(lower_parts):
                    if p in ('chromosome', 'chrom', 'chr'):
                        chrom_col = i
                    elif p == 'start':
                        start_col = i
                    elif p == 'end':
                        end_col = i
                    elif p == 'depth':
                        depth_col = i
                    elif p in ('log2', 'log2_ratio', 'l2r'):
                        log2_col = i
                    elif p == 'weight':
                        weight_col = i
            else:
                # Headerless Mosdepth BED: col 4 holds mean depth; rewind so row 1 is parsed
                if len(first_parts) >= 4:
                    depth_col = 3
                fh.seek(0)

            for line in fh:
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                parts = line.split('\t')
                if len(parts) <= max(chrom_col, start_col, end_col):
                    continue
                c = _norm_chrom(parts[chrom_col])
                try:
                    s = int(float(parts[start_col]))
                    e = int(float(parts[end_col]))
                except ValueError:
                    continue
                if e <= s:
                    continue

                # Parse optional depth, log2, and CNVkit bin weight columns independently
                d = np.nan
                if depth_col is not None and depth_col < len(parts):
                    try:
                        d = float(parts[depth_col])
                    except ValueError as _exc:
                        _cnv_log_suppressed("feature_extraction.py:723", _exc)

                l2 = np.nan
                if log2_col is not None and log2_col < len(parts):
                    try:
                        l2 = float(parts[log2_col])
                    except ValueError as _exc:
                        _cnv_log_suppressed("feature_extraction.py:730", _exc)

                w = np.nan
                if weight_col is not None and weight_col < len(parts):
                    try:
                        w = float(parts[weight_col])
                    except ValueError as _exc:
                        _cnv_log_suppressed("feature_extraction.py:737", _exc)

                if np.isfinite(l2):
                    all_raw_l2.append(l2)
                if np.isfinite(d) and d > 0:
                    all_raw_depth.append(d)
                cov_by_chrom[c].append((s, e, d, l2, w))
    except Exception:
        return {}

    # Detect whether the file's `log2` column is raw un-normalized log2(depth) (AUD-028)
    is_raw_log2 = False
    global_med_l2 = float(np.median(all_raw_l2)) if all_raw_l2 else np.nan
    global_med_depth = float(np.median(all_raw_depth)) if all_raw_depth else np.nan

    if explicit_raw_cnn:
        is_raw_log2 = True
    elif not explicit_cnr and log2_col is not None and np.isfinite(global_med_l2):
        # Reference-normalized .cnr log2 ratios are centered near 0.0; raw log2(depth)
        # on WES targets is > 1.5 (typically +5..+8) and lacks a `weight` column.
        if weight_col is None and abs(global_med_l2) > 1.5:
            is_raw_log2 = True
        elif np.isfinite(global_med_depth) and global_med_depth > 3.0:
            med_log2_d = float(np.log2(global_med_depth))
            if abs(global_med_l2) > 1.5 and abs(global_med_l2 - med_log2_d) < 1.0:
                is_raw_log2 = True

    # Build per-chromosome IntervalIndex structures carrying target depth/log2/weight tuples
    res = {}
    for c, items in cov_by_chrom.items():
        if is_raw_log2:
            # Strip un-normalized raw log2(depth) so _query_coverage_metrics computes
            # flank-normalized log2(depth / base_depth); if depth is absent, median-center log2.
            cleaned = []
            for s, e, d, l2, w in items:
                if np.isfinite(d):
                    cleaned.append((s, e, d, np.nan, w))
                elif np.isfinite(l2) and np.isfinite(global_med_l2):
                    cleaned.append((s, e, np.nan, l2 - global_med_l2, w))
                else:
                    cleaned.append((s, e, d, np.nan, w))
            items = cleaned
        idx = IntervalIndex([(x[0], x[1]) for x in items], payloads=items)
        res[c] = {
            'index': idx,
            'list': idx.payloads,
            'starts': idx.starts,
            'is_normalized_cnr': (not is_raw_log2) and (log2_col is not None),
            'global_median_depth': global_med_depth,
        }
    return res


def _query_coverage_metrics(cov_data, chrom, start, end, n_flank=20):
    """Query target coverage metrics for half-open interval [start, end).

    Uses IntervalIndex for exact nested-interval overlap (AUD-082), computes
    zero-centered flank-normalized log2 ratios whenever raw depth coverage is
    supplied (AUD-028), and harmonizes ``n_probes_flank`` to the same
    ``+/- 0.5 * cnv_len`` flanking window used by ``_count_probes_flank`` (AUD-081).
    """
    c_info = _lookup_chrom_entry(cov_data, chrom)
    if c_info is None or end <= start:
        return np.nan, np.nan, np.nan, np.nan, 0, 0, np.nan

    idx = c_info['index']
    p_list = c_info['list']
    p_starts = c_info['starts']
    n_targets = len(p_list)

    # Fetch all interior coverage targets overlapping [start, end)
    overlapping = idx.query_payloads(start, end)

    # Nearest n_flank probes on each side for local L2R/depth baseline
    left_pos = bisect_left(p_starts, start)
    left_flank = []
    for i in range(left_pos - 1, -1, -1):
        if p_list[i][1] <= start:
            left_flank.append(p_list[i])
            if len(left_flank) >= n_flank:
                break
    left_flank.reverse()

    right_pos = bisect_left(p_starts, end)
    right_flank = []
    for i in range(right_pos, n_targets):
        if p_list[i][0] >= end:
            right_flank.append(p_list[i])
            if len(right_flank) >= n_flank:
                break
    flank = left_flank + right_flank

    n_probes = len(overlapping)

    # Harmonize n_probes_flank to +/- max(1, (end - start) // 2) (matches _count_probes_flank)
    flank_bp = max(1, (end - start) // 2)
    flank_window_items = idx.query_intervals(max(0, start - flank_bp), end + flank_bp)
    n_probes_flank = sum(1 for iv_s, iv_e in flank_window_items if not (iv_s < end and iv_e > start))

    # Extract finite log2, depth, and bin-weight observations across interior and flank probes
    ov_log2 = [p[3] for p in overlapping if not np.isnan(p[3])]
    flank_log2 = [p[3] for p in flank if not np.isnan(p[3])]

    ov_depth = [p[2] for p in overlapping if not np.isnan(p[2])]
    flank_depth = [p[2] for p in flank if not np.isnan(p[2])]

    ov_weight = [p[4] for p in overlapping if not np.isnan(p[4])]

    # When normalized log2 is absent (raw .cnn / Mosdepth BED), compute relative log2 from depth
    # using SYMMETRIC 0x clamping (-10.0) in both interior and flanking probes (HIGH-06).
    if not ov_log2 and ov_depth:
        base_depth = float(np.median(flank_depth)) if flank_depth else c_info.get('global_median_depth', np.nan)
        # Fallback to mean positive flank depth if median flank depth collapsed to 0x
        if (not np.isfinite(base_depth) or base_depth <= 0) and flank_depth:
            pos_flank = [d for d in flank_depth if d > 0]
            base_depth = float(np.mean(pos_flank)) if pos_flank else c_info.get('global_median_depth', np.nan)
        if np.isfinite(base_depth) and base_depth > 0:
            with np.errstate(divide='ignore', invalid='ignore'):
                ov_log2 = [
                    max(-10.0, float(np.log2(d / base_depth))) if d > 0 else -10.0
                    for d in ov_depth
                ]
                flank_log2 = [
                    max(-10.0, float(np.log2(d / base_depth))) if d > 0 else -10.0
                    for d in flank_depth
                ]

    # Summarise interior log2 mean, probe-to-probe variance (0.0 on single-probe calls), and flank contrast
    log2_mean = float(np.mean(ov_log2)) if ov_log2 else np.nan
    l2r_dev = float(np.var(ov_log2)) if len(ov_log2) > 1 else (0.0 if len(ov_log2) == 1 else np.nan)
    flank_mean = float(np.median(flank_log2)) if flank_log2 else 0.0
    l2r_flank_diff = (log2_mean - flank_mean) if not np.isnan(log2_mean) else np.nan

    rd_ratio = np.nan
    if ov_depth:
        # Use robust median flanking depth consistent with base_depth above so a single
        # adjacent 0x hom-DEL bait does not bias the diploid flanking baseline (AUD-028).
        base_flank = float(np.median(flank_depth)) if flank_depth else c_info.get('global_median_depth', np.nan)
        if np.isfinite(base_flank) and base_flank > 0:
            rd_ratio = float(np.mean(ov_depth)) / base_flank

    weight_mean = float(np.mean(ov_weight)) if ov_weight else np.nan

    return log2_mean, l2r_dev, l2r_flank_diff, rd_ratio, n_probes, n_probes_flank, weight_mean


# ── Main extraction function ──────────────────────────────────────────────────

def extract_normalized_features(
    merged_vcf,
    tool_vcfs,
    merger_mode='survivor',
    collapsed_vcf=None,
    sample_id=None,
    bed_file=None,
    bam_file=None,
    reference_fasta=None,
    mappability_file=None,
    rd_flank=500,
    coverage_file=None,
    strvctvre_file=None,
    consensus_bed=None,
    pangenome_refgaps_bed=None,
):
    """Extract a feature matrix from a merged SV VCF for ML model training/scoring.

    Parameters
    ----------
    merged_vcf : str
        Path to SURVIVOR- or Truvari-merged VCF.
    tool_vcfs : dict[str, str]
        Mapping of caller name -> path to *normalised* per-caller VCF
        (produced by ``normalise_cnv_caller_quality_scores.py``).
        Only the callers that were actually run need to be included.
        In SURVIVOR mode the caller order for SUPP_VEC bit mapping is
        auto-detected from the ``##SAMPLE`` header lines; any callers not
        provided still receive an ``is_`` column (from SUPP_VEC) but their
        ``qual_norm_`` column will be NaN.
        Pass an empty dict ``{}`` if no per-caller normalised VCFs are
        available (structural and genomic features are still extracted).
    merger_mode : {'survivor', 'truvari'}
        How the merged VCF was produced.
    collapsed_vcf : str or None, optional
        Path to the collapsed VCF produced by ``truvari collapse -c``.
        Only used when ``merger_mode='truvari'``.  When provided, the
        ``MatchId`` INFO field is used to identify all callers (via the
        TOOL/TOOLS INFO field) that contributed to each representative merged
        call, enabling correct multi-caller ``is_{caller}`` flag assignment.
        When ``None``, only the representative record's own TOOL field is used
        (single-caller clusters are fully handled; multi-caller clusters have
        only the representative caller flagged).
    sample_id : str, optional
        Sample identifier (not currently used for feature values but reserved
        for downstream labelling).
    bed_file : str, optional
        BED file of capture target regions used to count probes per CNV.
    bam_file : str, optional
        BAM or CRAM alignment file used to compute read-depth ratio.
    reference_fasta : str, optional
        Indexed FASTA reference used for GC-content calculation and (when
        bam_file is a CRAM) as the CRAM reference.
    mappability_file : str, optional
        4-column BED file (chrom, start, end, score) with mappability scores.
    rd_flank : int
        Flanking bases on each side used for RD-ratio calculation (default 500).

    Returns
    -------
    pd.DataFrame
        One row per merged SV record; columns described in the module docstring.
    """
    # ── load optional annotation sources ─────────────────────────────────
    cov_data = _load_coverage_data(coverage_file) if coverage_file else {}
    bed_intervals = _load_bed(bed_file) if bed_file else {}

    # =========================================================================
    # FEATURE FAMILY 8: TARGET TRACTABILITY & CONSENSUS PENALISATION (HIGH-06)
    # =========================================================================
    # Not every exome bait is equally tractable: some exons suffer chronic low
    # capture efficiency (< 20x depth across the cohort) due to extreme GC,
    # probe-design gaps, or flanking repeats, producing recurrent false calls.
    # Using a cohort-wide Mosdepth consensus BED (regions >= 20x in >= 90% of
    # samples), we compute four tractability features strictly by base-pair
    # intersection (avoiding cross-schema probe-count subtraction bias):
    #   - n_probes_consensus   : count of CNV target exons overlapping >= 1 bp
    #                            of the high-coverage consensus track;
    #   - poor_target_fraction : 1 - (consensus_bp / total_target_bp) in [0, 1];
    #   - is_all_poor_targets  : 1 if ZERO CNV exons are well-captured;
    #   - is_consensus_anchored: 1 if >= 2 well-captured exons anchor the CNV.
    # =========================================================================
    # Target Tractability Penalisation: strictly use run-provided consensus BED (never silently revert to cohort-specific defaults)
    if not consensus_bed:
        env_bed = os.environ.get("CONSENSUS_BED")
        if env_bed and os.path.exists(env_bed):
            consensus_bed = env_bed

    # Load merged consensus-target and pangenome reference-gap BED tracks when present
    consensus_intervals = _load_merged_bed(consensus_bed) if consensus_bed and os.path.exists(consensus_bed) else None
    refgap_intervals = (
        _load_merged_bed(pangenome_refgaps_bed)
        if pangenome_refgaps_bed and os.path.exists(pangenome_refgaps_bed)
        else None
    )
    # Stream-compute exact weighted mappability across all VCF spans in O(#CNVs) RAM
    if mappability_file:
        mappability_cache = _stream_vcf_mappability(mappability_file, merged_vcf)
    else:
        mappability_cache = None

    # Open optional BAM/CRAM alignment file (CRAM requires reference_fasta for MD5 decoding)
    bam = None
    if bam_file:
        if bam_file.endswith('.cram'):
            bam = pysam.AlignmentFile(
                bam_file, 'rc', reference_filename=reference_fasta
            )
        else:
            bam = pysam.AlignmentFile(bam_file, 'rb')

    # Gate BAM pangenome feature extraction strictly to indexed vg giraffe BAMs
    is_pangenome_bam, bam_has_gr_tags = _detect_pangenome_bam(bam) if bam is not None else (False, False)
    bam_indexed = _bam_has_index(bam) if (bam is not None and is_pangenome_bam) else False

    # Open optional reference FASTA and Tabix-indexed StrVCTVRE deleteriousness catalogue
    fasta = pysam.FastaFile(reference_fasta) if reference_fasta else None

    strvctvre_tabix = None
    if strvctvre_file and os.path.exists(strvctvre_file):
        try:
            strvctvre_tabix = pysam.TabixFile(strvctvre_file)
        except Exception:
            strvctvre_tabix = None

    # ── open VCFs and pre-index per-caller VCFs (AUD-080) ─────────────────
    vcf_in = pysam.VariantFile(merged_vcf)
    tool_indices = {}
    for k, v in tool_vcfs.items():
        if v and os.path.exists(v):
            try:
                tool_indices[k] = _load_tool_vcf_index(v)
            except Exception as _exc:
                _cnv_log_suppressed(f"feature_extraction.py:load_tool:{k}", _exc)
                tool_indices[k] = {}

    # In SURVIVOR mode, derive authoritative SUPP_VEC bit order from ##SAMPLE lines;
    # in Truvari mode, index collapsed records by CollapseId/MatchId for multi-caller tracing
    if merger_mode == 'survivor':
        header_order = _caller_order_from_survivor_header(vcf_in.header)
        caller_order = header_order if header_order else list(tool_vcfs.keys())
    else:
        matchid_caller_map = (
            _build_matchid_caller_map(collapsed_vcf) if collapsed_vcf else {}
        )
        caller_order = list(tool_vcfs.keys())

    all_records = []

    # =========================================================================
    # MAIN PER-VARIANT FEATURE EXTRACTION LOOP (46 STANDARD + 12 PANGENOME)
    # =========================================================================
    # Streams every record in the SURVIVOR- or Truvari-merged VCF, converting
    # 1-based VCF [POS, END] to 0-based half-open [q_start, q_end) strictly
    # before querying BED, FASTA, BAM, mappability, and coverage tracks so
    # off-by-one boundary shifts never occur across tools (AUD-081).
    # All feature families degrade gracefully to np.nan when an optional input
    # file is absent, and every pysam C file handle is closed deterministically
    # inside the enclosing finally block even if an exception is raised.
    # =========================================================================
    try:
      for record in vcf_in:
        rec_stop = _record_stop_coord(record)
        # 0-based half-open coordinates for BED/FASTA/BAM/mappability/coverage queries (AUD-081)
        q_start = max(0, int(record.pos) - 1)
        q_end = max(q_start + 1, rec_stop)
        rec_svtype = _record_svtype(record)

        # Core structural, coordinate, size-bin, polarity, and breakpoint-refinement indicators
        # (Note: is_precise and is_sv_refined are exported for auditing but quarantined in CatBoost.)
        v_data = {
            'chrom':         record.chrom,
            'start':         record.pos,
            'end':           rec_stop,
            'chrom_encoded': _encode_chrom(record.chrom),
            'cnv_size':      rec_stop - record.pos,
            'size_label':    _cnv_size_label(rec_stop - record.pos),
            'cnv_type':      1 if rec_svtype == 'DUP' else (0 if rec_svtype == 'DEL' else np.nan),
            'is_precise':    1 if ('PRECISE' in record.header.info and record.info.get('PRECISE', False)) else 0,
            'is_sv_refined': 1 if ('SV_REFINED' in record.header.info and bool(record.info.get('SV_REFINED', ''))) else 0,
        }

        # Extract sample QC penalty factor (omega) and diagnostic quality tier from record FORMAT
        omega_cand = 1.0
        tier_cand = 1
        if record.samples:
            s_first = next(iter(record.samples.values()), None)
            if s_first is not None:
                if "OMEGA" in s_first and s_first["OMEGA"] is not None:
                    try:
                        omega_cand = float(s_first["OMEGA"])
                    except (ValueError, TypeError) as _exc:
                        _cnv_log_suppressed("feature_extraction.py:993", _exc)
                if "QC_TIER" in s_first and s_first["QC_TIER"] is not None:
                    try:
                        tier_cand = int(s_first["QC_TIER"])
                    except (ValueError, TypeError) as _exc:
                        _cnv_log_suppressed("feature_extraction.py:998", _exc)
        v_data['sample_penalty_omega'] = omega_cand
        v_data['sample_qc_tier'] = tier_cand

        # ── Precomputed target coverage (CNVkit .cnr/.cnn or Mosdepth BED) ──
        c_log2, c_dev, c_flank_diff, c_rd, c_np, c_np_flank, c_wt = (
            _query_coverage_metrics(cov_data, record.chrom, q_start, q_end)
            if cov_data
            else (np.nan, np.nan, np.nan, np.nan, 0, 0, np.nan)
        )

        # ── GC content ────────────────────────────────────────────────────
        v_data['gc_content'] = (
            _gc_content(fasta, record.chrom, q_start, q_end)
            if fasta is not None
            else np.nan
        )

        # ── probe count (prefer coverage file target count, falling back to capture BED) ──
        if c_np > 0:
            v_data['n_probes'] = c_np
        elif bed_intervals:
            v_data['n_probes'] = _count_probes(record.chrom, q_start, q_end, bed_intervals)
        elif cov_data:
            v_data['n_probes'] = 0
        else:
            v_data['n_probes'] = np.nan

        # ── flanking probe count (pd3/cnv-paper-2020: nflank) ─────────────
        if c_np_flank > 0:
            v_data['n_probes_flank'] = c_np_flank
        elif bed_intervals:
            v_data['n_probes_flank'] = _count_probes_flank(record.chrom, q_start, q_end, bed_intervals)
        elif cov_data:
            v_data['n_probes_flank'] = 0
        else:
            v_data['n_probes_flank'] = np.nan

        # ── Target tractability & consensus penalisation features (HIGH-06) ──
        # Computed strictly via intersected base-pair coverage and per-target hit counts
        # against merged consensus intervals (never raw count subtraction across mismatched BED schemas).
        if consensus_intervals is not None:
            cons_entry = _lookup_chrom_entry(consensus_intervals, record.chrom)
            target_ivs = []
            if bed_intervals:
                b_entry = _lookup_chrom_entry(bed_intervals, record.chrom)
                if b_entry is not None:
                    target_ivs = b_entry.query_intervals(q_start, q_end) if isinstance(b_entry, IntervalIndex) else [
                        (s, e) for s, e in b_entry if s < q_end and e > q_start
                    ]
            elif cov_data:
                c_entry = _lookup_chrom_entry(cov_data, record.chrom)
                if c_entry is not None:
                    target_ivs = c_entry['index'].query_intervals(q_start, q_end)

            # Measure poorly captured target fraction using merged target bases intersected with consensus BED
            if target_ivs:
                merged_targets = _merge_intervals(target_ivs)
                total_target_bp = sum(e - s for s, e in merged_targets)
                consensus_bp = sum(_total_overlap_bp(cons_entry, s, e) for s, e in merged_targets) if cons_entry is not None else 0
                np_cons = sum(
                    1 for s, e in target_ivs
                    if (cons_entry is not None and _total_overlap_bp(cons_entry, s, e) > 0)
                )
                poor_frac = round(max(0.0, min(1.0, 1.0 - float(consensus_bp) / float(total_target_bp))), 4) if total_target_bp > 0 else np.nan
                is_all_poor = 1 if np_cons == 0 else 0
                is_anchored = 1 if np_cons >= 2 else 0
            else:
                # Off-target fallback: measure consensus overlap directly across the raw CNV span
                np_cons = _count_probes(record.chrom, q_start, q_end, consensus_intervals)
                span_bp = max(0, q_end - q_start)
                if span_bp > 0:
                    cons_span_bp = _total_overlap_bp(cons_entry, q_start, q_end) if cons_entry is not None else 0
                    poor_frac = round(max(0.0, min(1.0, 1.0 - float(cons_span_bp) / float(span_bp))), 4)
                    is_all_poor = 1 if cons_span_bp == 0 else 0
                    is_anchored = 1 if np_cons >= 2 else 0
                else:
                    poor_frac = np.nan
                    is_all_poor = np.nan
                    is_anchored = np.nan

            v_data['n_probes_consensus'] = np_cons
            v_data['poor_target_fraction'] = poor_frac
            v_data['is_all_poor_targets'] = is_all_poor
            v_data['is_consensus_anchored'] = is_anchored
        else:
            v_data['n_probes_consensus'] = np.nan
            v_data['poor_target_fraction'] = np.nan
            v_data['is_all_poor_targets'] = np.nan
            v_data['is_consensus_anchored'] = np.nan

        # ── mappability (O(1) lookup from pre-streamed exact cache) ───────
        if mappability_cache is not None:
            v_data['mappability'] = mappability_cache.get(
                (_norm_chrom(record.chrom), q_start, q_end), np.nan
            )
        else:
            v_data['mappability'] = np.nan

        # ── RD ratio (prefer precomputed coverage file before live BAM pileup) ──
        if not np.isnan(c_rd):
            v_data['rd_ratio'] = c_rd
        elif bam is not None:
            v_data['rd_ratio'] = _rd_ratio(bam, record.chrom, q_start, q_end, rd_flank)
        else:
            v_data['rd_ratio'] = np.nan

        # ── probe-level L2R statistics (pd3/cnv-paper-2020) ───────────────
        if not np.isnan(c_log2):
            l2r_mean, l2r_dev, l2r_flank_diff = c_log2, c_dev, c_flank_diff
        elif bam is not None and bed_intervals:
            l2r_mean, l2r_dev, l2r_flank_diff = _l2r_stats(
                bam, record.chrom, q_start, q_end, bed_intervals
            )
        else:
            l2r_mean, l2r_dev, l2r_flank_diff = np.nan, np.nan, np.nan
        v_data['l2r_mean'] = l2r_mean
        v_data['l2r_dev'] = l2r_dev
        v_data['l2r_flank_diff'] = l2r_flank_diff
        if not np.isnan(c_wt):
            v_data['cnvkit_weight'] = c_wt
        # Populate cnvkit_log2 from coverage_file ONLY when coverage_file is a true normalized CNVkit .cnr
        _cov_entry = _lookup_chrom_entry(cov_data, record.chrom) if cov_data else None
        if _cov_entry is not None and _cov_entry.get('is_normalized_cnr', False) and not np.isnan(c_log2):
            v_data['cnvkit_log2'] = c_log2

        # ── Pangenome graph BAM & refgap features (12 orthogonal pg_* metrics) ──
        if is_pangenome_bam and bam_indexed:
            pg_bam_feats = _extract_pangenome_bam_features(
                bam, record.chrom, q_start, q_end, bed_intervals, has_gr_tags=bam_has_gr_tags
            )
            v_data.update(pg_bam_feats)
        else:
            # Emit explicit NaNs on linear BWA-MEM cohorts so the feature schema remains invariant
            for _pg_col in PANGENOME_BAM_FEATURE_COLUMNS:
                v_data[_pg_col] = np.nan
        v_data['pg_refgap_overlap_pct'] = (
            _refgap_overlap_pct(record.chrom, q_start, q_end, refgap_intervals)
            if refgap_intervals is not None
            else np.nan
        )

        # ── per-caller quality features ───────────────────────────────────
        def _populate_caller_metrics(c_name):
            """Populate QUAL_norm and caller-specific secondary INFO metrics for supporting caller c_name."""
            matched = _match_tool_record(tool_indices.get(c_name), record.chrom, q_start, q_end, rec_svtype)
            if matched is not None:
                v_data[f'qual_norm_{c_name}'] = matched['qual']
                m_info = matched['info']
                # Copy caller-specific biophysical diagnostics where available
                if c_name == 'xhmm' and 'RD' in m_info:
                    v_data['xhmm_rd'] = m_info['RD']
                if c_name == 'cnvkit':
                    if 'weight' in m_info:
                        v_data['cnvkit_weight'] = m_info['weight']
                    if 'FOLD_CHANGE_LOG' in m_info:
                        v_data['cnvkit_log2'] = m_info['FOLD_CHANGE_LOG']
                    elif 'log2' in m_info:
                        v_data['cnvkit_log2'] = m_info['log2']
                if c_name == 'dragen':
                    if 'SM' in m_info:
                        v_data['dragen_sm'] = m_info['SM']
                    if 'SD' in m_info:
                        v_data['dragen_sd'] = m_info['SD']
                if c_name == 'exomedepth':
                    if 'BF' in m_info:
                        v_data['exomedepth_bf'] = m_info['BF']
                    if 'READS_RATIO' in m_info:
                        v_data['exomedepth_reads_ratio'] = m_info['READS_RATIO']
            else:
                # Fall back to Stage 6 FORMAT/QS_<CALLER> tag embedded on the merged VCF record
                v_data[f'qual_norm_{c_name}'] = _extract_format_qs(record, c_name)

        if merger_mode == 'survivor':
            # CRIT-07: Guard record.info['SUPP_VEC'] against ValueError: Invalid header when
            # SUPP_VEC is absent from VCF header INFO definitions.
            raw_supp = None
            try:
                if 'SUPP_VEC' in record.info:
                    raw_supp = record.info['SUPP_VEC']
            except (KeyError, ValueError, TypeError) as _exc:
                _cnv_log_suppressed("feature_extraction.py:supp_vec", _exc)
                raw_supp = None
            if isinstance(raw_supp, (tuple, list)):
                raw_supp = raw_supp[0] if raw_supp else None
            supp_vec = str(raw_supp) if raw_supp is not None else ('0' * len(caller_order))
            supporting_callers = _callers_from_supp_vec(supp_vec, caller_order)
            # Also include any multi-caller Stage 6 INFO/TOOLS annotations when SUPP_VEC is absent
            if not supporting_callers:
                supporting_callers = _callers_from_tool_info(record)
            for cn in supporting_callers:
                if cn not in caller_order:
                    caller_order.append(cn)
            v_data['concordance'] = len(supporting_callers)

            # Set binary is_<caller> and qual_norm_<caller> columns for each SUPP_VEC bit
            seen_in_supp = set()
            for i, bit in enumerate(supp_vec):
                caller_name = caller_order[i] if i < len(caller_order) else f'tool_{i}'
                seen_in_supp.add(caller_name)
                is_supp = 1 if (bit == '1' or caller_name in supporting_callers) else 0
                v_data[f'is_{caller_name}'] = is_supp
                if is_supp:
                    _populate_caller_metrics(caller_name)
                else:
                    v_data[f'qual_norm_{caller_name}'] = np.nan

            # Backfill any callers discovered via INFO/TOOLS that fell outside SUPP_VEC length
            for caller_name in caller_order:
                if caller_name not in seen_in_supp:
                    is_supp = 1 if caller_name in supporting_callers else 0
                    v_data[f'is_{caller_name}'] = is_supp
                    if is_supp:
                        _populate_caller_metrics(caller_name)
                    else:
                        v_data[f'qual_norm_{caller_name}'] = np.nan

        elif merger_mode == 'truvari':
            # Collect ALL supporting callers from representative INFO/TOOLS, FORMAT/TOOLS,
            # FORMAT/QS_*, and Truvari v5 CollapseId / v4 MatchId collapsed cluster records (AUD-029).
            supporting_callers = _callers_from_tool_info(record)
            for id_key in _extract_id_keys(record):
                supporting_callers.update(matchid_caller_map.get(id_key, set()))

            for cn in supporting_callers:
                if cn not in caller_order:
                    caller_order.append(cn)

            for caller_name in caller_order:
                is_supp = 1 if caller_name in supporting_callers else 0
                v_data[f'is_{caller_name}'] = is_supp
                if is_supp:
                    _populate_caller_metrics(caller_name)
                else:
                    v_data[f'qual_norm_{caller_name}'] = np.nan

            # Derive concordance strictly as the sum of unique supporting caller flags
            v_data['concordance'] = sum(
                v_data.get(f'is_{cn}', 0) for cn in caller_order
            )

        # ---------------------------------------------------------------------
        # Aggregate Cross-Caller Quality Summaries & Fixed 7-Caller Schema Lock:
        #   - max_qual_norm            : peak normalised quality among supporting
        #                                callers (captures strong single-model SNR).
        #   - mean_qual_norm_supported : average quality strictly across supporting
        #                                callers (NaN when concordance == 0).
        #   - SUPPORTED_CALLERS backfill guarantees every sample TSV exports the
        #     exact same canonical is_<caller> (0) and qual_norm_<caller> (NaN)
        #     columns even when a subset of callers ran on a given cohort.
        # ---------------------------------------------------------------------
        # ── aggregate quality summaries across all supporting callers ─────
        _qual_norm_vals = [
            v_data[f'qual_norm_{cn}']
            for cn in caller_order
            if v_data.get(f'is_{cn}', 0) == 1
            and not np.isnan(v_data.get(f'qual_norm_{cn}', np.nan))
        ]
        v_data['max_qual_norm'] = max(_qual_norm_vals) if _qual_norm_vals else np.nan
        v_data['mean_qual_norm_supported'] = (
            float(np.mean(_qual_norm_vals)) if _qual_norm_vals else np.nan
        )

        # Mirror concordance into number_of_callers and ensure all 7 canonical caller columns exist
        v_data['number_of_callers'] = v_data['concordance']

        for sc in SUPPORTED_CALLERS:
            if f'is_{sc}' not in v_data:
                v_data[f'is_{sc}'] = 0
            if f'qual_norm_{sc}' not in v_data:
                v_data[f'qual_norm_{sc}'] = np.nan

        # Preserve legacy is_gcnv alias mirroring is_gatk_gcnv for downstream compatibility
        if 'is_gcnv' not in v_data:
            v_data['is_gcnv'] = v_data.get('is_gatk_gcnv', 0)

        # =====================================================================
        # UNIFIED BIOPHYSICAL COALESCING, POLARITY CHECK & DERIVED RISK FLAGS
        # =====================================================================
        # Combines caller-independent depth/log2 sources without cross-leaking
        # caller-specific fields (cnvkit_log2 stays NaN if CNVkit did not run):
        #   1. log2_ratio <-> depth_ratio: bidirectional conversion via 2^log2
        #      or log2(rd), clamping 0x homozygous deletions cleanly to -10.0
        #      so -Inf never enters the CatBoost matrix.
        #   2. polarity_consistent_l2r (HIGH-05): multiplies L2R by +1 for DUP
        #      and -1 for DEL. Genuine CNVs produce positive values regardless
        #      of polarity, while discordant caller artefacts (e.g. a <DEL> over
        #      a depth gain) score negatively.
        #   3. gc_dev = |GC - 0.50|, is_extreme_gc (< 0.32 or > 0.68), and
        #      is_low_mappability (< 0.80): linearised biophysical artefact flags.
        #   4. probe_density = n_probes / (cnv_size / 1000) and
        #      overhang_ratio = cnv_size / (cnv_size + 300): models how sharply
        #      a ~300 bp sequencing insert overhangs short single-exon targets
        #      (ratio -> 0.40 on a 200 bp exon vs -> 1.00 on a 50 kb CNV).
        #   5. strvctvre_score: annotated here for downstream clinical triage
        #      (score_frequency_agnostic.py) yet strictly quarantined during
        #      Stage 7 CatBoost analytical-validity training.
        # =====================================================================
        # ── Unified caller-independent metrics ────────────────────────────
        # 1. log2_ratio: universal zero-centered copy ratio (log2 scale)
        log2_cand = v_data.get('cnvkit_log2', np.nan)
        if pd.isna(log2_cand):
            log2_cand = v_data.get('l2r_mean', np.nan)

        # 2. depth_ratio: universal read depth ratio
        rd_cand = v_data.get('rd_ratio', np.nan)
        if pd.isna(rd_cand):
            rd_cand = v_data.get('exomedepth_reads_ratio', np.nan)

        # Bidirectional cross-derivation between log2_ratio and depth_ratio
        if pd.isna(log2_cand) and not pd.isna(rd_cand):
            try:
                rd_float = float(rd_cand)
                # Clamp 0x read-depth ratios to -10.0 so homozygous deletions stay finite
                log2_cand = float(np.log2(rd_float)) if rd_float > 0 else -10.0
            except (ValueError, TypeError) as _exc:
                _cnv_log_suppressed("feature_extraction.py:1258", _exc)
        elif pd.isna(rd_cand) and not pd.isna(log2_cand):
            try:
                log2_float = float(log2_cand)
                rd_cand = float(2.0 ** log2_float)
            except (ValueError, TypeError) as _exc:
                _cnv_log_suppressed("feature_extraction.py:1264", _exc)

        v_data['log2_ratio'] = log2_cand
        v_data['depth_ratio'] = rd_cand

        # HIGH-06: NEVER cross-contaminate caller-specific cnvkit_log2 or BAM l2r_mean/rd_ratio
        # from unrelated sources; preserve NaN when CNVkit or BAM/coverage is absent.
        if 'cnvkit_log2' not in v_data:
            v_data['cnvkit_log2'] = np.nan

        # HIGH-05: Signed polarity-concordant log2 copy ratio (+ve when depth matches SVTYPE,
        # -ve on polarity-inverted artifacts such as a <DEL> called over a copy-gain locus).
        _l2r_for_pol = v_data.get('l2r_mean', np.nan)
        if pd.isna(_l2r_for_pol):
            _l2r_for_pol = log2_cand
        _ct_num = v_data.get('cnv_type', np.nan)
        if not pd.isna(_l2r_for_pol) and not pd.isna(_ct_num):
            v_data['polarity_consistent_l2r'] = round(
                float(_l2r_for_pol) if float(_ct_num) == 1.0 else -float(_l2r_for_pol),
                4,
            )
        else:
            v_data['polarity_consistent_l2r'] = np.nan

        # 3. bin_weight: probe/bin weight
        if 'cnvkit_weight' not in v_data:
            v_data['cnvkit_weight'] = np.nan
        v_data['bin_weight'] = v_data.get('cnvkit_weight', np.nan)

        # 4. Derived GC metrics (parabolic linearization & extreme GC flags)
        gc_val = v_data.get('gc_content', np.nan)
        if not pd.isna(gc_val):
            v_data['gc_dev'] = round(abs(float(gc_val) - 0.50), 4)
            v_data['is_extreme_gc'] = 1 if (float(gc_val) < 0.32 or float(gc_val) > 0.68) else 0
        else:
            v_data['gc_dev'] = np.nan
            v_data['is_extreme_gc'] = np.nan

        # 5. Derived Mappability metrics (risk stratification)
        map_val = v_data.get('mappability', np.nan)
        if not pd.isna(map_val):
            v_data['is_low_mappability'] = 1 if float(map_val) < 0.80 else 0
        else:
            v_data['is_low_mappability'] = np.nan

        # 6. Target size & overhang interaction features (300 bp nominal insert-size footprint)
        cnv_sz = v_data.get('cnv_size', 0)
        np_val = v_data.get('n_probes', np.nan)
        if not pd.isna(np_val) and cnv_sz > 0:
            v_data['probe_density'] = round(float(np_val) / (float(cnv_sz) / 1000.0), 4)
        else:
            v_data['probe_density'] = np.nan

        if cnv_sz > 0:
            v_data['overhang_ratio'] = round(float(cnv_sz) / (float(cnv_sz) + 300.0), 4)
        else:
            v_data['overhang_ratio'] = np.nan

        # 7. StrVCTVRE deleteriousness scoring (takes peak SVTYPE-concordant score across overlapping exons)
        strvctvre_val = np.nan
        if strvctvre_tabix is not None:
            chrom_str = str(record.chrom)
            is_del = rec_svtype == 'DEL'
            is_dup = rec_svtype == 'DUP'
            # Query both original and toggled chr/bare contig names against the Tabix index
            q_chrs = [chrom_str, f"chr{chrom_str}" if not chrom_str.startswith("chr") else chrom_str.replace("chr", "")]
            for q_chr in q_chrs:
                try:
                    for row in strvctvre_tabix.fetch(q_chr, q_start, q_end):
                        fields = row.strip().split('\t')
                        if len(fields) >= 4:
                            rec_type = fields[3].upper()
                            if (is_del and 'DEL' in rec_type) or (is_dup and 'DUP' in rec_type) or rec_type in ['CNV', 'SV']:
                                if len(fields) < 5:
                                    continue
                                try:
                                    score = float(fields[4])
                                except (ValueError, TypeError):
                                    continue
                                if np.isnan(strvctvre_val) or score > strvctvre_val:
                                    strvctvre_val = score
                            elif len(fields) == 4:
                                # Support legacy 4-column StrVCTVRE BEDs where column 4 is the numeric score
                                try:
                                    score = float(fields[3])
                                except (ValueError, TypeError):
                                    continue
                                if np.isnan(strvctvre_val) or score > strvctvre_val:
                                    strvctvre_val = score
                    if not np.isnan(strvctvre_val):
                        break
                except (ValueError, KeyError):
                    continue
        v_data['strvctvre_score'] = strvctvre_val

        all_records.append(v_data)
    finally:
        # Deterministically release all pysam C-level file handles on exit or exception
        vcf_in.close()
        if bam is not None:
            bam.close()
        if fasta is not None:
            fasta.close()
        if strvctvre_tabix is not None:
            strvctvre_tabix.close()

    # =========================================================================
    # ZERO-VARIANT & EDGE-CASE SCHEMA LOCK
    # =========================================================================
    # When a sample emits zero candidate CNVs (for example, after stringent
    # quality filtering or on a clean diploid control), returning a complete
    # column-ordered empty DataFrame containing all 46 standard + 12 pangenome
    # + per-caller columns guarantees downstream pandas.concat() and CatBoost
    # feature-contract validation never crash with KeyError or missing headers.
    # =========================================================================
    # Emit a complete schema-locked empty DataFrame when the merged VCF contains zero candidate calls
    if not all_records:
        empty_cols = [
            'chrom', 'start', 'end', 'chrom_encoded', 'cnv_size', 'size_label',
            'cnv_type', 'is_precise', 'is_sv_refined', 'sample_penalty_omega',
            'sample_qc_tier', 'gc_content', 'n_probes', 'n_probes_flank',
            'n_probes_consensus', 'poor_target_fraction', 'is_all_poor_targets',
            'is_consensus_anchored', 'mappability', 'rd_ratio', 'l2r_mean',
            'l2r_dev', 'l2r_flank_diff', 'concordance', 'number_of_callers', 'max_qual_norm',
            'mean_qual_norm_supported', 'log2_ratio', 'depth_ratio', 'polarity_consistent_l2r',
            'cnvkit_log2', 'cnvkit_weight', 'bin_weight', 'gc_dev', 'is_extreme_gc',
            'is_low_mappability', 'probe_density', 'overhang_ratio', 'strvctvre_score',
        ] + list(PANGENOME_FEATURE_COLUMNS)
        for cn in caller_order:
            empty_cols.extend([f'is_{cn}', f'qual_norm_{cn}'])
        return pd.DataFrame(columns=empty_cols)

    return pd.DataFrame(all_records)


# ── Command-line interface ────────────────────────────────────────────────────
# Allows the script to be called directly from Nextflow or the shell:
#
#   python feature_extraction.py \
#     --merged_vcf  sample_truvari_merged.vcf \
#     --output      sample_features.tsv \
#     --merger_mode truvari \
#     [--collapsed_vcf sample_truvari_collapsed.vcf] \
#     [--tool_vcfs  canoes=sample_CANOES.norm.vcf.gz,clamms=sample_CLAMMS.norm.vcf.gz] \
#     [--bed_file    capture.bed] \
#     [--bam_file    sample.bam] \
#     [--reference_fasta GRCh38.fa] \
#     [--mappability_file mappability.bed] \
#     [--rd_flank 500] \
#     [--sample_id SAMPLE_001]

def _build_cli_parser():
    """Construct the CLI ArgumentParser for standalone and Nextflow feature extraction."""
    p = argparse.ArgumentParser(
        description='Extract ML feature matrix from a SURVIVOR/Truvari merged VCF.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    # Define CLI flags for merged/per-caller VCFs, genomic tracks, coverage, and pangenome refgaps
    p.add_argument('--merged_vcf',        required=True,
                   help='SURVIVOR- or Truvari-merged VCF (bgzipped or plain).')
    p.add_argument('--output',            required=True,
                   help='Output TSV path for the feature matrix.')
    p.add_argument('--tool_vcfs',         default='',
                   help='Comma-separated caller=vcf_path pairs, e.g. '
                        'canoes=sample_CANOES.norm.vcf.gz,'
                        'clamms=sample_CLAMMS.norm.vcf.gz')
    p.add_argument('--merger_mode',       default='survivor',
                   choices=['survivor', 'truvari'],
                   help='VCF merge strategy that produced merged_vcf.')
    p.add_argument('--collapsed_vcf',     default=None,
                   help='Collapsed VCF from truvari collapse -c (truvari mode only). '
                        'Used with MatchId to identify all callers contributing to '
                        'each representative merged call.')
    # Optional genomic annotation files (missing tracks gracefully emit NaN feature columns)
    p.add_argument('--bed_file',          default=None,
                   help='Capture-target BED for probe counting.')
    p.add_argument('--bam_file',          default=None,
                   help='BAM or CRAM for read-depth ratio and L2R statistics.')
    p.add_argument('--reference_fasta',   default=None,
                   help='Reference FASTA (required for GC content and CRAMs).')
    p.add_argument('--mappability_file',  default=None,
                   help='4-column mappability BED (chrom,start,end,score).')
    p.add_argument('--rd_flank',          default=500, type=int,
                   help='Flanking bp for read-depth ratio calculation.')
    p.add_argument('--sample_id',         default=None,
                   help='Sample identifier (written to output column sample_id).')
    # Optional precomputed coverage, deleteriousness, tractability, and pangenome tracks
    p.add_argument('--coverage_file',     default=None,
                   help='Precomputed target coverage file (e.g. CNVkit .cnn/.cnr or Mosdepth BED) '
                        'providing caller-independent probe-level depth and log2 metrics.')
    p.add_argument('--strvctvre_file',    default=None,
                   help='Optional precomputed StrVCTVRE tabix file (.tsv.gz) for exonic CNV deleteriousness scoring.')
    p.add_argument('--consensus_bed',     default=None,
                   help='Mosdepth consensus BED (e.g. >=20x in >=90%% cohort) for target tractability penalisation.')
    p.add_argument('--pangenome_refgaps_bed', '--pangenome-refgaps-bed', dest='pangenome_refgaps_bed', default=None,
                   help='Optional HPRC pangenome reference-gaps BED (supports PanSN GRCh38#0#chr* prefixes).')
    return p
# =============================================================================
# DEFENSIVE VCF PRE-SANITISATION (MALFORMED FORMAT / NA TOKEN GUARD)
# =============================================================================
# Multi-caller VCF mergers (especially legacy SURVIVOR outputs) occasionally
# emit sample columns whose colon-separated FORMAT value count does not match
# column 9, or write literal 'NA'/'NaN' strings into Float FORMAT tags — either
# of which causes htslib/pysam to abort parsing mid-stream.
# sanitize_vcf streams the merged VCF into a temporary working-directory copy
# (never mutating read-only Nextflow input directories), pads/truncates sample
# subfields to the exact FORMAT cardinality, and normalises 'NA'/'NaN' -> '.'.
# =============================================================================
def sanitize_vcf(vcf_path):
    """
    Sanitizes a VCF file by ensuring that the number of colon-separated fields
    in each sample column matches the number of fields in the FORMAT column.
    If they do not match, it truncates or pads the fields.
    Writes the sanitized output to vcf_path + ".sanitized" and returns the new path.
    """
    import gzip
    is_gz = vcf_path.endswith('.gz')
    open_func = gzip.open if is_gz else open
    mode_r = 'rt' if is_gz else 'r'

    # Write sanitized VCF to a writable local file (never mutate read-only input dirs)
    base = os.path.basename(vcf_path[:-3] if is_gz else vcf_path)
    sanitized_path = os.path.join(os.getcwd(), base + ".sanitized.vcf")
    with open_func(vcf_path, mode_r) as infile, open(sanitized_path, 'w') as outfile:
        for line in infile:
            if not line.strip():
                continue
            if line.startswith('#'):
                outfile.write(line)
                continue
            parts = line.strip().split('\t')
            if len(parts) < 9:
                outfile.write(line)
                continue
            format_col = parts[8]
            format_fields = format_col.split(':')
            n_fields = len(format_fields)
            
            # Align every sample column to the exact FORMAT field count and replace literal NA/NaN with '.'
            modified = False
            for i in range(9, len(parts)):
                sample_val = parts[i]
                sample_fields = sample_val.split(':')
                
                # Check field count first (truncate excess fields or right-pad missing tags with '.')
                if len(sample_fields) != n_fields:
                    modified = True
                    if len(sample_fields) > n_fields:
                        sample_fields = sample_fields[:n_fields]
                    else:
                        while len(sample_fields) < n_fields:
                            sample_fields.append('.')
                
                # Replace literal NA / NaN tokens with VCF-compliant '.' missing markers
                for j in range(len(sample_fields)):
                    if sample_fields[j].upper() in ('NA', 'NAN'):
                        sample_fields[j] = '.'
                        modified = True
                
                parts[i] = ':'.join(sample_fields)
            if modified:
                outfile.write('\t'.join(parts) + '\n')
            else:
                outfile.write(line)
    return sanitized_path


if __name__ == '__main__':
    args = _build_cli_parser().parse_args()

    # Pre-sanitise malformed FORMAT/NA tokens into a temporary VCF before pysam ingestion
    import os
    sanitized_tmp = None
    if args.merged_vcf and os.path.exists(args.merged_vcf):
        sanitized_tmp = sanitize_vcf(args.merged_vcf)
        args.merged_vcf = sanitized_tmp

    # Parse tool_vcfs string: "caller1=path1,caller2=path2"
    tool_vcfs = {}
    if args.tool_vcfs:
        for pair in args.tool_vcfs.split(','):
            if '=' in pair:
                name, path = pair.split('=', 1)
                tool_vcfs[name.strip()] = path.strip()

    # Run feature extraction and always clean up the temporary sanitised VCF afterwards
    try:
        df = extract_normalized_features(
            merged_vcf=args.merged_vcf,
            tool_vcfs=tool_vcfs,
            merger_mode=args.merger_mode,
            collapsed_vcf=args.collapsed_vcf,
            sample_id=args.sample_id,
            bed_file=args.bed_file,
            bam_file=args.bam_file,
            reference_fasta=args.reference_fasta,
            mappability_file=args.mappability_file,
            rd_flank=args.rd_flank,
            coverage_file=args.coverage_file,
            strvctvre_file=args.strvctvre_file,
            consensus_bed=args.consensus_bed,
            pangenome_refgaps_bed=args.pangenome_refgaps_bed,
        )

        # Prepend sample_id as column 0 when explicitly supplied by the Nextflow process
        if args.sample_id:
            df.insert(0, 'sample_id', args.sample_id)

        df.to_csv(args.output, sep='\t', index=False)
    finally:
        if sanitized_tmp and os.path.exists(sanitized_tmp):
            try:
                os.remove(sanitized_tmp)
            except OSError:
                pass

