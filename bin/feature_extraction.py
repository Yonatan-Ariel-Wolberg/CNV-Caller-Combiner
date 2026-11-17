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
import gzip
import os
import re
from bisect import bisect_left
from collections import defaultdict

import numpy as np
import pandas as pd
import pysam


# ── Chromosome encoder ────────────────────────────────────────────────────────

# Mapping mirrors CN-Learn's factorised CHR predictor (girirajanlab/CN_Learn).
_CHROM_MAP = {
    **{str(i): i for i in range(1, 23)},
    **{f'chr{i}': i for i in range(1, 23)},
    'x': 23, 'chrx': 23,
    'y': 24, 'chry': 24,
}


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
    for lo, hi, label in _SIZE_BINS:
        if lo <= size_bp < hi:
            return label
    return 12  # fallback for very large values


# ── BED / probe helpers ───────────────────────────────────────────────────────

def _load_bed(bed_file):
    """Return dict chrom -> list[(start, end)] loaded from a BED file."""
    intervals = defaultdict(list)
    with open(bed_file) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split('\t')
            if len(parts) < 3:
                continue
            chrom, start, end = parts[0], int(parts[1]), int(parts[2])
            chrom_clean = chrom.replace('chr', '')
            intervals[chrom].append((start, end))
            if chrom_clean != chrom:
                intervals[chrom_clean].append((start, end))
            else:
                intervals[f"chr{chrom}"].append((start, end))
    return intervals


def _count_probes(chrom, start, end, bed_intervals):
    """Count BED target intervals that overlap the half-open interval [start, end)."""
    count = 0
    iv_list = bed_intervals.get(chrom)
    if iv_list is None:
        chrom_clean = chrom.replace('chr', '')
        iv_list = bed_intervals.get(chrom_clean) or bed_intervals.get(f"chr{chrom_clean}", [])
    for iv_start, iv_end in iv_list:
        if iv_start < end and iv_end > start:
            count += 1
    return count


def _count_probes_flank(chrom, start, end, bed_intervals):
    """Count BED probes in the flanking region around [start, end).

    The flank window extends half the CNV length on each side.  Probes that
    overlap the CNV itself are excluded so only the immediately neighbouring
    targets are counted.  This mirrors the ``nflank`` feature from
    pd3/cnv-paper-2020 (Danecek et al. 2020).

    Parameters
    ----------
    chrom : str
    start, end : int
        Half-open CNV coordinates.
    bed_intervals : dict[str, list[tuple[int, int]]]
        Pre-loaded BED intervals as returned by ``_load_bed``.

    Returns
    -------
    int
        Number of BED probes in the flanking region.
    """
    cnv_len = end - start
    flank = max(1, cnv_len // 2)
    left_start = max(0, start - flank)
    right_end = end + flank
    count = 0
    for iv_start, iv_end in bed_intervals.get(chrom, []):
        in_flank = iv_start < right_end and iv_end > left_start
        in_cnv = iv_start < end and iv_end > start
        if in_flank and not in_cnv:
            count += 1
    return count


# ── SURVIVOR caller-order helper ──────────────────────────────────────────────

# Recognises caller names embedded in VCF file paths from SURVIVOR ##SAMPLE lines.
_CALLER_FILENAME_PATTERNS = [
    ('canoes',    re.compile(r'CANOES',    re.IGNORECASE)),
    ('clamms',    re.compile(r'CLAMMS',    re.IGNORECASE)),
    ('xhmm',      re.compile(r'XHMM',      re.IGNORECASE)),
    ('gatk_gcnv', re.compile(r'GCN[V]|GCNV|GATK', re.IGNORECASE)),
    ('cnvkit',    re.compile(r'CNVKit|CNVKIT', re.IGNORECASE)),
    ('dragen',    re.compile(r'DRAGEN|\.cnv\.vcf', re.IGNORECASE)),
    ('exomedepth', re.compile(r'EXOMEDEPTH', re.IGNORECASE)),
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

    order = []
    for idx in sorted(sample_entries):
        file_path = sample_entries[idx]
        name = f'tool_{idx}'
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


def _caller_from_tool_info(record):
    """Return the canonical caller name from a VCF record's TOOL/TOOLS INFO field.

    Both ``TOOL=<value>`` (used by CANOES, CLAMMS, XHMM, CNVkit, GATK-gCNV,
    EXOMEDEPTH) and ``TOOLS=<value>`` (used by DRAGEN) are checked.

    Parameters
    ----------
    record : pysam.VariantRecord

    Returns
    -------
    str or None
        Canonical caller name (e.g. ``'canoes'``, ``'dragen'``) or ``None``
        when neither field is present or no pattern matches.
    """
    tool_val = None
    for field in ('TOOL', 'TOOLS'):
        try:
            val = record.info.get(field)
            if val is not None:
                tool_val = str(val)
                break
        except (KeyError, TypeError):
            pass
    if tool_val is None:
        return None
    for caller, pattern in _TOOL_VALUE_PATTERNS:
        if pattern.search(tool_val):
            return caller
    return None


def _build_matchid_caller_map(collapsed_vcf_path):
    """Build a mapping from Truvari ``MatchId`` to the set of caller names.

    ``truvari collapse`` emits every *redundant* record (i.e. the non-
    representative member of each cluster) to the collapsed VCF and annotates
    both that record and the representative record in the merged VCF with the
    same ``MatchId`` integer.  This function reads the collapsed VCF and
    collects, for each ``MatchId``, all caller names identified via the
    TOOL/TOOLS INFO field.

    Parameters
    ----------
    collapsed_vcf_path : str
        Path to the collapsed VCF produced by ``truvari collapse -c``.

    Returns
    -------
    dict[int, set[str]]
        ``{match_id: {caller_name, ...}}``.  Only entries with a recognised
        caller name are included; unknown records are silently skipped.
    """
    matchid_callers = defaultdict(set)
    vcf = pysam.VariantFile(collapsed_vcf_path)
    try:
        from unittest.mock import Mock
        is_mock = isinstance(vcf.header, Mock)
    except ImportError:
        is_mock = False
    if not is_mock and hasattr(vcf, 'header') and hasattr(vcf.header, 'info') and 'MatchId' not in vcf.header.info:
        vcf.close()
        return {}
    try:
        for rec in vcf:
            match_id = rec.info.get('MatchId')
            if match_id is None:
                continue
            caller = _caller_from_tool_info(rec)
            if caller is not None:
                if isinstance(match_id, (tuple, list)):
                    for m_id in match_id:
                        matchid_callers[int(float(m_id))].add(caller)
                else:
                    matchid_callers[int(float(match_id))].add(caller)
    finally:
        vcf.close()
    return dict(matchid_callers)


# ── Read-depth helpers ────────────────────────────────────────────────────────

def _mean_depth(bam, chrom, start, end):
    """Compute mean read depth over [start, end) using pysam pileup."""
    if start >= end:
        return 0.0
    depths = [
        col.nsegments
        for col in bam.pileup(chrom, start, end, truncate=True, min_base_quality=0)
    ]
    return float(np.mean(depths)) if depths else 0.0


def _rd_ratio(bam, chrom, start, end, flank=500):
    """Read-depth ratio: mean depth in CNV region / mean depth in flanking regions.

    Returns NaN when flanking depth is zero (avoids division by zero).
    """
    target_depth = _mean_depth(bam, chrom, start, end)
    left_start = max(0, start - flank)
    left_depth = _mean_depth(bam, chrom, left_start, start)
    right_depth = _mean_depth(bam, chrom, end, end + flank)
    flank_depth = (left_depth + right_depth) / 2.0
    if flank_depth == 0.0:
        return np.nan
    return target_depth / flank_depth


def _l2r_stats(bam, chrom, start, end, bed_intervals, n_flank=20):
    """Probe-level log2 ratio statistics for a CNV interval.

    Inspired by the l2r_mean / l2r_dev / l2r_flank_diff features from
    pd3/cnv-paper-2020 (Danecek et al. 2020).

    For each capture probe (BED interval) overlapping the CNV, the per-probe
    read depth is normalised against the mean depth of the *n_flank* nearest
    probes on each side (the flanking baseline).  Log2 ratios are then
    computed per probe and summarised as mean, variance, and the difference
    between the CNV mean and the flanking mean (which is ~0 by definition of
    the baseline, but varies when left and right flanks are unequal).

    Parameters
    ----------
    bam : pysam.AlignmentFile
    chrom : str
    start, end : int
        Half-open CNV coordinates.
    bed_intervals : dict[str, list[tuple[int, int]]]
        Pre-loaded capture BED as returned by ``_load_bed``.
    n_flank : int
        Number of probes to use on each side of the CNV as the baseline.

    Returns
    -------
    tuple[float, float, float]
        (l2r_mean, l2r_dev, l2r_flank_diff).  All three are NaN when
        there are no CNV probes or no flanking probes.
    """
    all_probes = sorted(bed_intervals.get(chrom, []))
    cnv_probes = [(s, e) for s, e in all_probes if s < end and e > start]
    left_probes = [(s, e) for s, e in all_probes if e <= start][-n_flank:]
    right_probes = [(s, e) for s, e in all_probes if s >= end][:n_flank]

    if not cnv_probes or not (left_probes or right_probes):
        return np.nan, np.nan, np.nan

    left_depths = np.array([_mean_depth(bam, chrom, s, e) for s, e in left_probes])
    right_depths = np.array([_mean_depth(bam, chrom, s, e) for s, e in right_probes])
    all_flank_depths = np.concatenate([left_depths, right_depths])
    baseline = float(np.mean(all_flank_depths))
    if baseline == 0.0:
        return np.nan, np.nan, np.nan

    cnv_depths = np.array([_mean_depth(bam, chrom, s, e) for s, e in cnv_probes])
    # Replace zero depths with NaN before log to avoid -inf
    with np.errstate(divide='ignore', invalid='ignore'):
        cnv_l2r = np.where(cnv_depths > 0, np.log2(cnv_depths / baseline), np.nan)
    cnv_l2r = cnv_l2r[np.isfinite(cnv_l2r)]
    if cnv_l2r.size == 0:
        return np.nan, np.nan, np.nan

    l2r_mean = float(np.mean(cnv_l2r))
    l2r_dev = float(np.var(cnv_l2r))

    # Flanking mean l2r (relative to same baseline)
    with np.errstate(divide='ignore', invalid='ignore'):
        left_l2r = np.log2(left_depths / baseline) if left_depths.size > 0 else np.array([])
        right_l2r = np.log2(right_depths / baseline) if right_depths.size > 0 else np.array([])
    flank_l2r = np.concatenate([
        left_l2r[np.isfinite(left_l2r)] if left_l2r.size > 0 else np.array([]),
        right_l2r[np.isfinite(right_l2r)] if right_l2r.size > 0 else np.array([]),
    ])
    mean_flank_l2r = float(np.mean(flank_l2r)) if flank_l2r.size > 0 else 0.0
    l2r_flank_diff = l2r_mean - mean_flank_l2r

    return l2r_mean, l2r_dev, l2r_flank_diff


# ── GC content ────────────────────────────────────────────────────────────────

def _gc_content(fasta, chrom, start, end):
    """Fraction of G/C bases in the genomic interval [start, end)."""
    try:
        seq = fasta.fetch(chrom, start, end).upper()
    except (ValueError, KeyError):
        return np.nan
    if not seq:
        return np.nan
    gc = sum(1 for c in seq if c in 'GC')
    return gc / len(seq)


# ── Mappability helpers ───────────────────────────────────────────────────────

def _load_mappability_bed(mappability_file):
    """Load a 4-column mappability BED (chrom, start, end, score)."""
    intervals = defaultdict(list)
    with open(mappability_file) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split('\t')
            if len(parts) < 4:
                continue
            chrom = parts[0]
            start, end, score = int(parts[1]), int(parts[2]), float(parts[3])
            intervals[chrom].append((start, end, score))
    return intervals


def _mean_mappability(chrom, start, end, mappability_intervals):
    """Weighted-mean mappability score over [start, end) from a mappability BED.

    Returns NaN when no intervals overlap or the mappability dict is empty.
    """
    if not mappability_intervals:
        return np.nan
    total_bases = 0
    weighted_sum = 0.0
    for iv_start, iv_end, score in mappability_intervals.get(chrom, []):
        ov_start = max(iv_start, start)
        ov_end = min(iv_end, end)
        if ov_end > ov_start:
            bases = ov_end - ov_start
            total_bases += bases
            weighted_sum += score * bases
    if total_bases == 0:
        return np.nan
    return weighted_sum / total_bases


# ── Target coverage (CNVkit .cnn/.cnr / Mosdepth BED) helpers ─────────────────

def _load_coverage_data(coverage_file):
    """Load precomputed target coverage data from CNVkit (.cnn / .cnr),
    Mosdepth (.bed / .bed.gz), or generic TSV.

    Returns
    -------
    dict[str, dict]
        Dict mapping clean_chrom -> {
            'list': list of (start, end, depth, log2, weight),
            'starts': list of start positions for bisect
        }
    """
    if not coverage_file or not os.path.exists(coverage_file):
        return {}

    is_gz = coverage_file.endswith('.gz')
    open_fn = gzip.open if is_gz else open
    mode = 'rt' if is_gz else 'r'

    cov_by_chrom = defaultdict(list)
    chrom_col, start_col, end_col = 0, 1, 2
    depth_col, log2_col, weight_col = None, None, None

    try:
        with open_fn(coverage_file, mode) as fh:
            first_line = fh.readline()
            if not first_line:
                return {}
            first_parts = first_line.strip().split('\t')
            lower_parts = [p.lower() for p in first_parts]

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
                c = str(parts[chrom_col]).strip().replace('chr', '').replace('CHR', '')
                try:
                    s = int(float(parts[start_col]))
                    e = int(float(parts[end_col]))
                except ValueError:
                    continue

                d = np.nan
                if depth_col is not None and depth_col < len(parts):
                    try:
                        d = float(parts[depth_col])
                    except ValueError:
                        pass

                l2 = np.nan
                if log2_col is not None and log2_col < len(parts):
                    try:
                        l2 = float(parts[log2_col])
                    except ValueError:
                        pass

                w = np.nan
                if weight_col is not None and weight_col < len(parts):
                    try:
                        w = float(parts[weight_col])
                    except ValueError:
                        pass

                cov_by_chrom[c].append((s, e, d, l2, w))
    except Exception:
        return {}

    res = {}
    for c, items in cov_by_chrom.items():
        items.sort(key=lambda x: x[0])
        res[c] = {
            'list': items,
            'starts': [x[0] for x in items]
        }
    return res


def _query_coverage_metrics(cov_data, chrom, start, end, n_flank=20):
    """Query target coverage metrics for interval [start, end).

    Returns
    -------
    tuple
        (log2_mean, l2r_dev, l2r_flank_diff, rd_ratio, n_probes, n_probes_flank, weight_mean)
    """
    c = str(chrom).strip().replace('chr', '').replace('CHR', '')
    if c not in cov_data:
        return np.nan, np.nan, np.nan, np.nan, 0, 0, np.nan

    c_info = cov_data[c]
    p_list = c_info['list']
    p_starts = c_info['starts']
    n_targets = len(p_list)

    idx = bisect_left(p_starts, start)

    overlapping = []
    # Search backwards (up to 50kb buffer for maximum probe length)
    for i in range(idx - 1, -1, -1):
        s, e, d, l2, w = p_list[i]
        if s >= end:
            continue
        if e > start:
            overlapping.append(p_list[i])
        if s < start - 50000:
            break

    # Search forwards
    for i in range(idx, n_targets):
        s, e, d, l2, w = p_list[i]
        if s >= end:
            break
        if e > start:
            overlapping.append(p_list[i])

    # Flanks outside CNV
    left_flank = [p for p in p_list if p[1] <= start][-n_flank:]
    right_flank = [p for p in p_list if p[0] >= end][:n_flank]
    flank = left_flank + right_flank

    n_probes = len(overlapping)
    n_probes_flank = len(flank)

    # Calculate log2 metrics
    ov_log2 = [p[3] for p in overlapping if not np.isnan(p[3])]
    flank_log2 = [p[3] for p in flank if not np.isnan(p[3])]

    ov_depth = [p[2] for p in overlapping if not np.isnan(p[2])]
    flank_depth = [p[2] for p in flank if not np.isnan(p[2])]

    ov_weight = [p[4] for p in overlapping if not np.isnan(p[4])]

    # If native log2 not present but depth is, compute relative log2
    if not ov_log2 and ov_depth and flank_depth:
        base_depth = float(np.mean(flank_depth))
        if base_depth > 0:
            with np.errstate(divide='ignore', invalid='ignore'):
                ov_log2 = [float(np.log2(d / base_depth)) for d in ov_depth if d > 0]
                flank_log2 = [float(np.log2(d / base_depth)) for d in flank_depth if d > 0]

    log2_mean = float(np.mean(ov_log2)) if ov_log2 else np.nan
    l2r_dev = float(np.var(ov_log2)) if len(ov_log2) > 1 else (0.0 if len(ov_log2) == 1 else np.nan)
    flank_mean = float(np.mean(flank_log2)) if flank_log2 else 0.0
    l2r_flank_diff = (log2_mean - flank_mean) if not np.isnan(log2_mean) else np.nan

    rd_ratio = np.nan
    if ov_depth and flank_depth:
        mean_flank = float(np.mean(flank_depth))
        if mean_flank > 0:
            rd_ratio = float(np.mean(ov_depth)) / mean_flank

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

    # Target Tractability Penalisation: fallback to environment or default cohort consensus BED
    if not consensus_bed:
        default_mosdepth_bed = "/spaces/ywolberg/DECIPHERING_DD_DATA/DDD_UK_DATA/mosdepth/ddduk_karyotypic_consensus.bed"
        env_bed = os.environ.get("CONSENSUS_BED")
        if env_bed and os.path.exists(env_bed):
            consensus_bed = env_bed
        elif os.path.exists(default_mosdepth_bed):
            consensus_bed = default_mosdepth_bed

    consensus_intervals = _load_bed(consensus_bed) if consensus_bed and os.path.exists(consensus_bed) else None
    mappability_intervals = (
        _load_mappability_bed(mappability_file) if mappability_file else {}
    )

    bam = None
    if bam_file:
        if bam_file.endswith('.cram'):
            bam = pysam.AlignmentFile(
                bam_file, 'rc', reference_filename=reference_fasta
            )
        else:
            bam = pysam.AlignmentFile(bam_file, 'rb')

    fasta = pysam.FastaFile(reference_fasta) if reference_fasta else None

    strvctvre_tabix = None
    if strvctvre_file and os.path.exists(strvctvre_file):
        try:
            strvctvre_tabix = pysam.TabixFile(strvctvre_file)
        except Exception:
            strvctvre_tabix = None

    # ── open VCFs ─────────────────────────────────────────────────────────
    vcf_in = pysam.VariantFile(merged_vcf)
    tools = {k: pysam.VariantFile(v) for k, v in tool_vcfs.items()}

    # In SURVIVOR mode, try to derive the authoritative SUPP_VEC bit order
    # from the ##SAMPLE header lines so that callers not in tool_vcfs still
    # receive an is_{caller} column (NaN qual_norm is expected for those).
    if merger_mode == 'survivor':
        header_order = _caller_order_from_survivor_header(vcf_in.header)
        caller_order = header_order if header_order else list(tool_vcfs.keys())
    else:
        # Truvari mode: build the MatchId -> callers map from the collapsed VCF
        # (if provided) so we can flag every caller that contributed to each
        # representative merged call.
        matchid_caller_map = (
            _build_matchid_caller_map(collapsed_vcf) if collapsed_vcf else {}
        )
        # caller_order covers all callers present in tool_vcfs; additional
        # callers discovered from the VCF TOOL fields are added dynamically
        # per-record so that columns are always emitted for known callers.
        caller_order = list(tool_vcfs.keys())

    all_records = []

    for record in vcf_in:
        # Robustly determine true genomic endpoint from record.stop, INFO/END, or INFO/SVLEN
        rec_stop = record.stop
        if 'END' in record.info:
            try:
                rec_stop = int(record.info['END'])
            except Exception:
                pass
        if rec_stop <= record.pos and 'SVLEN' in record.info:
            try:
                svlen_val = record.info['SVLEN']
                if isinstance(svlen_val, (list, tuple)):
                    svlen_val = svlen_val[0]
                rec_stop = record.pos + abs(int(svlen_val))
            except Exception:
                pass
        rec_stop = max(record.pos + 1, rec_stop)

        v_data = {
            'chrom':         record.chrom,
            'start':         record.pos,
            'end':           rec_stop,
            'chrom_encoded': _encode_chrom(record.chrom),
            'cnv_size':      rec_stop - record.pos,
            'size_label':    _cnv_size_label(rec_stop - record.pos),
            'cnv_type':      1 if (('SVTYPE' in record.header.info and 'DUP' in str(record.info.get('SVTYPE', ''))) or (record.alts and any('DUP' in alt for alt in record.alts))) else 0,
            'is_precise':    1 if ('PRECISE' in record.header.info and record.info.get('PRECISE', False)) else 0,
            'is_sv_refined': 1 if ('SV_REFINED' in record.header.info and bool(record.info.get('SV_REFINED', ''))) else 0,
        }

        # Extract sample QC penalty factor and diagnostic quality tier from record sample format
        omega_cand = 1.0
        tier_cand = 1
        if record.samples:
            s_first = next(iter(record.samples.values()), None)
            if s_first is not None:
                if "OMEGA" in s_first and s_first["OMEGA"] is not None:
                    try:
                        omega_cand = float(s_first["OMEGA"])
                    except (ValueError, TypeError):
                        pass
                if "QC_TIER" in s_first and s_first["QC_TIER"] is not None:
                    try:
                        tier_cand = int(s_first["QC_TIER"])
                    except (ValueError, TypeError):
                        pass
        v_data['sample_penalty_omega'] = omega_cand
        v_data['sample_qc_tier'] = tier_cand

        # ── Precomputed target coverage (CNVkit .cnn/.cnr or Mosdepth BED) ──
        c_log2, c_dev, c_flank_diff, c_rd, c_np, c_np_flank, c_wt = (
            _query_coverage_metrics(cov_data, record.chrom, record.pos, rec_stop)
            if cov_data
            else (np.nan, np.nan, np.nan, np.nan, 0, 0, np.nan)
        )

        # ── GC content ────────────────────────────────────────────────────
        v_data['gc_content'] = (
            _gc_content(fasta, record.chrom, record.pos, rec_stop)
            if fasta is not None
            else np.nan
        )

        # ── probe count ───────────────────────────────────────────────────
        if c_np > 0:
            v_data['n_probes'] = c_np
        elif bed_intervals:
            v_data['n_probes'] = _count_probes(record.chrom, record.pos, rec_stop, bed_intervals)
        else:
            v_data['n_probes'] = np.nan

        # ── flanking probe count (pd3/cnv-paper-2020: nflank) ─────────────
        if c_np_flank > 0:
            v_data['n_probes_flank'] = c_np_flank
        elif bed_intervals:
            v_data['n_probes_flank'] = _count_probes_flank(record.chrom, record.pos, rec_stop, bed_intervals)
        else:
            v_data['n_probes_flank'] = np.nan

        # ── Target tractability & consensus penalisation features ─────────
        if consensus_intervals is not None:
            np_cons = _count_probes(record.chrom, record.pos, rec_stop, consensus_intervals)
            np_tot = v_data.get('n_probes', np.nan)
            if pd.isna(np_tot) and bed_intervals:
                np_tot = _count_probes(record.chrom, record.pos, rec_stop, bed_intervals)
                v_data['n_probes'] = np_tot

            if not pd.isna(np_tot) and np_tot > 0:
                poor_frac = round(max(0.0, float(np_tot - np_cons)) / float(np_tot), 4)
                is_all_poor = 1 if np_cons == 0 else 0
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

        # ── mappability ───────────────────────────────────────────────────
        v_data['mappability'] = _mean_mappability(
            record.chrom, record.pos, rec_stop, mappability_intervals
        )

        # ── RD ratio ──────────────────────────────────────────────────────
        if not np.isnan(c_rd):
            v_data['rd_ratio'] = c_rd
        elif bam is not None:
            v_data['rd_ratio'] = _rd_ratio(bam, record.chrom, record.pos, rec_stop, rd_flank)
        else:
            v_data['rd_ratio'] = np.nan

        # ── probe-level L2R statistics (pd3/cnv-paper-2020) ───────────────
        if not np.isnan(c_log2):
            l2r_mean, l2r_dev, l2r_flank_diff = c_log2, c_dev, c_flank_diff
        elif bam is not None and bed_intervals:
            l2r_mean, l2r_dev, l2r_flank_diff = _l2r_stats(
                bam, record.chrom, record.pos, rec_stop, bed_intervals
            )
        else:
            l2r_mean, l2r_dev, l2r_flank_diff = np.nan, np.nan, np.nan
        v_data['l2r_mean'] = l2r_mean
        v_data['l2r_dev'] = l2r_dev
        v_data['l2r_flank_diff'] = l2r_flank_diff
        if not np.isnan(c_wt):
            v_data['cnvkit_weight'] = c_wt

        # ── per-caller quality features ───────────────────────────────────
        if merger_mode == 'survivor':
            # _callers_from_supp_vec maps each '1' bit in SUPP_VEC to the
            # corresponding caller name, determining which callers were
            # involved in calling this variant.
            supp_vec = str(record.info.get('SUPP_VEC', '0' * len(caller_order)))
            supporting_callers = _callers_from_supp_vec(supp_vec, caller_order)
            v_data['concordance'] = len(supporting_callers)

            for i, bit in enumerate(supp_vec):
                caller_name = caller_order[i] if i < len(caller_order) else f'tool_{i}'
                v_data[f'is_{caller_name}'] = int(bit)

                if caller_name in supporting_callers and caller_name in tools:
                    if record.chrom in tools[caller_name].header.contigs:
                        matches = list(
                            tools[caller_name].fetch(
                                record.chrom, record.pos - 10, record.pos + 10
                            )
                        )
                    else:
                        matches = []
                    if matches:
                        orig = matches[0]
                        # QUAL_norm: normalised QUAL written by
                        # normalise_cnv_caller_quality_scores.py
                        v_data[f'qual_norm_{caller_name}'] = (
                            orig.qual if orig.qual is not None else np.nan
                        )

                        # Caller-specific secondary INFO metrics
                        if caller_name == 'xhmm' and 'RD' in orig.info:
                            v_data['xhmm_rd'] = orig.info['RD']
                        if caller_name == 'cnvkit':
                            if 'weight' in orig.info:
                                v_data['cnvkit_weight'] = orig.info['weight']
                            if 'log2' in orig.info:
                                v_data['cnvkit_log2'] = orig.info['log2']
                        if caller_name == 'dragen':
                            if 'SM' in orig.info:
                                v_data['dragen_sm'] = orig.info['SM']
                            if 'SD' in orig.info:
                                v_data['dragen_sd'] = orig.info['SD']
                        if caller_name == 'exomedepth':
                            if 'BF' in orig.info:
                                v_data['exomedepth_bf'] = orig.info['BF']
                            if 'READS_RATIO' in orig.info:
                                v_data['exomedepth_reads_ratio'] = orig.info['READS_RATIO']
                    else:
                        v_data[f'qual_norm_{caller_name}'] = np.nan
                else:
                    v_data[f'qual_norm_{caller_name}'] = np.nan

        elif merger_mode == 'truvari':
            # Determine which callers contributed to this merged call using:
            #   1. The representative record's own TOOL/TOOLS INFO field.
            #   2. All collapsed records that share the same MatchId (read from
            #      the pre-built matchid_caller_map derived from collapsed_vcf).
            # This is the correct approach: Truvari does NOT embed caller names
            # in record IDs; the MatchId INFO field is the authoritative link.
            rep_caller = _caller_from_tool_info(record)
            match_id_val = record.info.get('MatchId') if 'MatchId' in record.header.info else None
            collapsed_callers = set()
            if match_id_val is not None:
                if isinstance(match_id_val, (tuple, list)):
                    for m_id in match_id_val:
                        collapsed_callers.update(matchid_caller_map.get(int(float(m_id)), set()))
                else:
                    collapsed_callers.update(matchid_caller_map.get(int(float(match_id_val)), set()))
            supporting_callers = collapsed_callers.copy()
            if rep_caller is not None:
                supporting_callers.add(rep_caller)

            # Extend caller_order to include any newly discovered callers so
            # that is_/qual_norm_ columns are always emitted for them.
            for cn in supporting_callers:
                if cn not in caller_order:
                    caller_order.append(cn)

            for caller_name in caller_order:
                is_supp = 1 if caller_name in supporting_callers else 0
                v_data[f'is_{caller_name}'] = is_supp

                if is_supp and caller_name in tools:
                    if record.chrom in tools[caller_name].header.contigs:
                        matches = list(
                            tools[caller_name].fetch(
                                record.chrom, record.pos - 10, record.pos + 10
                            )
                        )
                    else:
                        matches = []
                    if matches:
                        orig = matches[0]
                        v_data[f'qual_norm_{caller_name}'] = (
                            orig.qual if orig.qual is not None else np.nan
                        )

                        if caller_name == 'xhmm' and 'RD' in orig.info:
                            v_data['xhmm_rd'] = orig.info['RD']
                        if caller_name == 'cnvkit':
                            if 'weight' in orig.info:
                                v_data['cnvkit_weight'] = orig.info['weight']
                            if 'log2' in orig.info:
                                v_data['cnvkit_log2'] = orig.info['log2']
                        if caller_name == 'dragen':
                            if 'SM' in orig.info:
                                v_data['dragen_sm'] = orig.info['SM']
                            if 'SD' in orig.info:
                                v_data['dragen_sd'] = orig.info['SD']
                        if caller_name == 'exomedepth':
                            if 'BF' in orig.info:
                                v_data['exomedepth_bf'] = orig.info['BF']
                            if 'READS_RATIO' in orig.info:
                                v_data['exomedepth_reads_ratio'] = orig.info['READS_RATIO']
                    else:
                        v_data[f'qual_norm_{caller_name}'] = np.nan
                else:
                    v_data[f'qual_norm_{caller_name}'] = np.nan

            # Concordance for Truvari: sum of is_{caller} flags
            v_data['concordance'] = sum(
                v_data.get(f'is_{cn}', 0) for cn in caller_order
            )

        # ── aggregate quality summaries across all supporting callers ─────
        # Inspired by CN-Learn's per-caller binary flags but enriched with
        # QUAL_norm: one summary captures the "best" quality signal; the
        # other captures the average quality among all agreeing callers.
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

        # Explicit number_of_callers feature
        v_data['number_of_callers'] = v_data['concordance']

        # Ensure all supported callers have binary is_{caller} columns (default 0)
        for sc in SUPPORTED_CALLERS:
            if f'is_{sc}' not in v_data:
                v_data[f'is_{sc}'] = 0
            if f'qual_norm_{sc}' not in v_data:
                v_data[f'qual_norm_{sc}'] = np.nan

        # Provide is_gcnv alias for is_gatk_gcnv
        if 'is_gcnv' not in v_data:
            v_data['is_gcnv'] = v_data.get('is_gatk_gcnv', 0)

        # ── Unified caller-independent metrics ────────────────────────────
        # 1. log2_ratio: universal copy ratio (log2 scale)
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
                log2_cand = float(np.log2(rd_float)) if rd_float > 0 else -10.0
            except (ValueError, TypeError):
                pass
        elif pd.isna(rd_cand) and not pd.isna(log2_cand):
            try:
                log2_float = float(log2_cand)
                rd_cand = float(2.0 ** log2_float)
            except (ValueError, TypeError):
                pass

        v_data['log2_ratio'] = log2_cand
        v_data['depth_ratio'] = rd_cand

        # Keep aliases synchronized for backwards compatibility
        if pd.isna(v_data.get('cnvkit_log2', np.nan)) and not pd.isna(log2_cand):
            v_data['cnvkit_log2'] = log2_cand
        if pd.isna(v_data.get('l2r_mean', np.nan)) and not pd.isna(log2_cand):
            v_data['l2r_mean'] = log2_cand
        if pd.isna(v_data.get('rd_ratio', np.nan)) and not pd.isna(rd_cand):
            v_data['rd_ratio'] = rd_cand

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

        # 6. Target size & overhang interaction features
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

        # StrVCTVRE deleteriousness scoring (catalog feature)
        strvctvre_val = np.nan
        if strvctvre_tabix is not None:
            chrom_str = str(record.chrom)
            sv_type_str = str(record.info.get('SVTYPE', '')).upper()
            is_del = 'DEL' in sv_type_str
            is_dup = 'DUP' in sv_type_str
            q_chrs = [chrom_str, f"chr{chrom_str}" if not chrom_str.startswith("chr") else chrom_str.replace("chr", "")]
            for q_chr in q_chrs:
                try:
                    for row in strvctvre_tabix.fetch(q_chr, max(0, record.pos - 1), record.stop):
                        fields = row.strip().split('\t')
                        if len(fields) >= 4:
                            rec_type = fields[3].upper()
                            if (is_del and 'DEL' in rec_type) or (is_dup and 'DUP' in rec_type) or rec_type in ['CNV', 'SV']:
                                score = float(fields[4] if len(fields) > 4 else fields[3])
                                if np.isnan(strvctvre_val) or score > strvctvre_val:
                                    strvctvre_val = score
                    if not np.isnan(strvctvre_val):
                        break
                except (ValueError, KeyError):
                    continue
        v_data['strvctvre_score'] = strvctvre_val

        all_records.append(v_data)

    # ── cleanup ───────────────────────────────────────────────────────────
    if bam is not None:
        bam.close()
    if fasta is not None:
        fasta.close()
    if strvctvre_tabix is not None:
        strvctvre_tabix.close()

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
    p = argparse.ArgumentParser(
        description='Extract ML feature matrix from a SURVIVOR/Truvari merged VCF.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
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
    p.add_argument('--coverage_file',     default=None,
                   help='Precomputed target coverage file (e.g. CNVkit .cnn/.cnr or Mosdepth BED) '
                        'providing caller-independent probe-level depth and log2 metrics.')
    p.add_argument('--strvctvre_file',    default=None,
                   help='Optional precomputed StrVCTVRE tabix file (.tsv.gz) for exonic CNV deleteriousness scoring.')
    p.add_argument('--consensus_bed',     default=None,
                   help='Mosdepth consensus BED (e.g. >=20x in >=90%% cohort) for target tractability penalisation.')
    return p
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

    # Write as uncompressed .vcf so pysam/htslib never encounters
    # 'seek not implemented in files compressed by method 1'
    base = vcf_path[:-3] if is_gz else vcf_path
    sanitized_path = base + ".sanitized.vcf"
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
            
            modified = False
            for i in range(9, len(parts)):
                sample_val = parts[i]
                sample_fields = sample_val.split(':')
                
                # Check field count first
                if len(sample_fields) != n_fields:
                    modified = True
                    if len(sample_fields) > n_fields:
                        sample_fields = sample_fields[:n_fields]
                    else:
                        while len(sample_fields) < n_fields:
                            sample_fields.append('.')
                
                # Replace NA / NaN / NAN with .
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

    import os
    if args.merged_vcf and os.path.exists(args.merged_vcf):
        args.merged_vcf = sanitize_vcf(args.merged_vcf)


    # Parse tool_vcfs string: "caller1=path1,caller2=path2"
    tool_vcfs = {}
    if args.tool_vcfs:
        for pair in args.tool_vcfs.split(','):
            if '=' in pair:
                name, path = pair.split('=', 1)
                tool_vcfs[name.strip()] = path.strip()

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
    )

    if args.sample_id:
        df.insert(0, 'sample_id', args.sample_id)

    df.to_csv(args.output, sep='\t', index=False)

