#!/usr/bin/env python3
"""
Purpose:
    Shared, exact, O(log N + k) half-open genomic interval indexing and overlap
    utilities for all CNV-Caller-Combiner ML, feature extraction, cohort DB,
    and benchmarking/evaluation scripts.

Coordinate Convention:
    All intervals indexed and queried by this module are 0-based half-open
    [start, end) with start < end, matching standard BED coordinates and
    pysam fetch semantics. Adjacent/abutting intervals [100, 200) and
    [200, 300) have 0 bp overlap and are strictly non-overlapping.

    Handles arbitrarily nested/overlapping target baits and truth intervals
    exactly using a sorted-start + prefix-maximum-end + max-span lower bound.
"""

from bisect import bisect_left, bisect_right
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple


def norm_chrom(chrom: Any) -> str:
    """Normalise chromosome names consistently to 'chr'-prefixed canonical form.

    Strips PanSN pangenome prefixes (e.g. ``GRCh38#0#chr19``, ``hg38#0#chr1``,
    ``CHM13#0#chr1#0``) before normalising bare vs ``chr``-prefixed contigs.
    """
    # Strip UTF-8 BOM and surrounding whitespace so Excel/Windows BED files parse cleanly.
    c = str(chrom).lstrip("\ufeff").strip()
    if not c:
        return ""
    # Extract the contig field (index 2) from PanSN-formatted pangenome path names.
    if "#" in c:
        parts = c.split("#")
        if len(parts) >= 3 and parts[2]:
            c = parts[2]
    # Remove any existing case-variant 'chr' prefix before re-attaching canonical casing.
    if c.lower().startswith("chr"):
        c = c[3:]
    cu = c.upper()
    # Unify mitochondrial aliases (M/MT -> chrM) and uppercase sex chromosomes (X/Y).
    if cu in ("X", "Y", "M", "MT"):
        return "chrM" if cu in ("M", "MT") else f"chr{cu}"
    return f"chr{c}"


def norm_chrom_bare(chrom: Any) -> str:
    """Normalise chromosome names to bare form without 'chr' prefix (MT -> M)."""
    c = norm_chrom(chrom)
    # Strip the canonical 'chr' prefix while preserving MT -> M unification.
    if c.startswith("chr"):
        return c[3:]
    return c


def reciprocal_overlap(s1: int, e1: int, s2: int, e2: int) -> float:
    """Return min(ov/len1, ov/len2) for half-open intervals [s1, e1) and [s2, e2)."""
    # Guard against empty or inverted intervals before computing span denominators.
    if e1 <= s1 or e2 <= s2:
        return 0.0
    ov = min(e1, e2) - max(s1, s2)
    # Abutting half-open intervals (ov == 0) are strictly non-overlapping.
    if ov <= 0:
        return 0.0
    return min(ov / float(e1 - s1), ov / float(e2 - s2))


class IntervalIndex:
    """
    Exact half-open [start, end) interval index supporting nested/overlapping
    intervals with strict exclusion of 0-bp abutting intervals.

    Intervals are stored sorted by (start, end). Queries run in O(log N + k)
    using both prefix-max ends and global max-span lower bounds.
    """

    # Use slots to minimise per-chromosome memory overhead across large cohorts.
    __slots__ = ("starts", "ends", "max_ends", "max_span", "payloads", "orig_indices")

    def __init__(
        self,
        intervals: Iterable[Tuple[int, int]] = (),
        payloads: Optional[Sequence[Any]] = None,
    ) -> None:
        """Build a sorted half-open interval index with optional per-interval payloads."""
        # Filter out degenerate zero/negative-length intervals and preserve original indices.
        raw: List[Tuple[int, int, int, Any]] = []
        if payloads is not None:
            for idx, ((s, e), p) in enumerate(zip(intervals, payloads)):
                si, ei = int(s), int(e)
                if ei > si:
                    raw.append((si, ei, idx, p))
        else:
            # Support optional inline 3-tuples (start, end, payload) when payloads is omitted.
            for idx, item in enumerate(intervals):
                si, ei = int(item[0]), int(item[1])
                p = item[2] if len(item) > 2 else None
                if ei > si:
                    raw.append((si, ei, idx, p))

        # Sort deterministically by (start, end, original_index) for binary-search queries.
        raw.sort(key=lambda x: (x[0], x[1], x[2]))

        # Populate parallel arrays and precompute prefix-maximum ends and global max span.
        starts: List[int] = []
        ends: List[int] = []
        max_ends: List[int] = []
        orig_indices: List[int] = []
        sorted_payloads: List[Any] = []
        running_max = -1
        max_span = 0

        for si, ei, idx, p in raw:
            starts.append(si)
            ends.append(ei)
            # Prefix-max end stays monotone non-decreasing, enabling bisect_right lower-bound pruning.
            if ei > running_max:
                running_max = ei
            max_ends.append(running_max)
            # Track the widest indexed interval so queries can tighten the left search boundary.
            span = ei - si
            if span > max_span:
                max_span = span
            orig_indices.append(idx)
            sorted_payloads.append(p)

        self.starts = starts
        self.ends = ends
        self.max_ends = max_ends
        self.max_span = max_span
        self.orig_indices = orig_indices
        self.payloads = sorted_payloads

    def __len__(self) -> int:
        """Return the number of valid indexed intervals."""
        return len(self.starts)

    def __bool__(self) -> bool:
        """Return True if the index contains at least one interval."""
        return bool(self.starts)

    def _candidate_bounds(self, start: int, end: int) -> Tuple[int, int]:
        """Compute tight [lo, hi) index bounds guaranteed to contain every interval overlapping [start, end)."""
        # Reject empty indices and degenerate query ranges immediately.
        if not self.starts or end <= start:
            return 0, 0
        # Any overlapping interval must satisfy ends[i] > start AND starts[i] < end.
        # 1) max_ends[i] <= start => ends[i] <= start (strictly excluded via bisect_right).
        lo_me = bisect_right(self.max_ends, start)
        # 2) starts[i] <= start - max_span => ends[i] <= starts[i] + max_span <= start.
        lo_sp = bisect_right(self.starts, start - self.max_span)
        lo = lo_me if lo_me > lo_sp else lo_sp
        # 3) starts[i] >= end => strictly excluded via bisect_left.
        hi = bisect_left(self.starts, end)
        if lo >= hi:
            return 0, 0
        return lo, hi

    def query_indices(self, start: int, end: int) -> List[int]:
        """Return sorted positions within this index whose interval overlaps [start, end)."""
        lo, hi = self._candidate_bounds(start, end)
        if lo >= hi:
            return []
        # Filter candidates on ends[i] > start; starts[i] < end is already guaranteed by hi.
        ends = self.ends
        return [i for i in range(lo, hi) if ends[i] > start]

    def query_orig_indices(self, start: int, end: int) -> List[int]:
        """Return original input indices whose interval overlaps [start, end)."""
        lo, hi = self._candidate_bounds(start, end)
        if lo >= hi:
            return []
        # Map surviving sorted positions back to their caller-supplied input order.
        ends = self.ends
        orig = self.orig_indices
        return [orig[i] for i in range(lo, hi) if ends[i] > start]

    def query_intervals(self, start: int, end: int) -> List[Tuple[int, int]]:
        """Return overlapping (start, end) tuples in sorted order."""
        lo, hi = self._candidate_bounds(start, end)
        if lo >= hi:
            return []
        # Materialise overlapping (start, end) pairs from the pruned candidate slice.
        starts = self.starts
        ends = self.ends
        return [(starts[i], ends[i]) for i in range(lo, hi) if ends[i] > start]

    def query_payloads(self, start: int, end: int) -> List[Any]:
        """Return payloads for all intervals overlapping [start, end)."""
        lo, hi = self._candidate_bounds(start, end)
        if lo >= hi:
            return []
        # Collect attached payloads for every interval passing the exact overlap check.
        ends = self.ends
        payloads = self.payloads
        return [payloads[i] for i in range(lo, hi) if ends[i] > start]

    def count_overlaps(self, start: int, end: int) -> int:
        """Count indexed intervals strictly overlapping [start, end)."""
        lo, hi = self._candidate_bounds(start, end)
        if lo >= hi:
            return 0
        # Tally overlaps in a tight loop without allocating an intermediate result list.
        ends = self.ends
        cnt = 0
        for i in range(lo, hi):
            if ends[i] > start:
                cnt += 1
        return cnt

    def has_overlap(self, start: int, end: int) -> bool:
        """Return True iff at least one indexed interval overlaps [start, end)."""
        lo, hi = self._candidate_bounds(start, end)
        if lo >= hi:
            return False
        # Short-circuit on the first confirmed overlap for fast boolean membership queries.
        ends = self.ends
        for i in range(lo, hi):
            if ends[i] > start:
                return True
        return False

    def total_overlap_bp(self, start: int, end: int) -> int:
        """Return sum of overlap bp across all overlapping intervals (unmerged)."""
        lo, hi = self._candidate_bounds(start, end)
        if lo >= hi:
            return 0
        # Accumulate clipped intersection lengths across every overlapping candidate interval.
        starts = self.starts
        ends = self.ends
        total = 0
        for i in range(lo, hi):
            ei = ends[i]
            if ei > start:
                ov = (ei if ei < end else end) - (starts[i] if starts[i] > start else start)
                if ov > 0:
                    total += ov
        return total


def build_interval_index(
    intervals: Iterable[Tuple[int, int]],
    payloads: Optional[Sequence[Any]] = None,
) -> IntervalIndex:
    """Build an IntervalIndex from an iterable of (start, end) half-open tuples."""
    return IntervalIndex(intervals, payloads=payloads)


def query_overlapping_indices(index: IntervalIndex, start: int, end: int) -> List[int]:
    """Functional wrapper returning sorted index positions overlapping [start, end)."""
    return index.query_indices(start, end)


def count_overlaps(index: IntervalIndex, start: int, end: int) -> int:
    """Functional wrapper returning count of intervals overlapping [start, end)."""
    return index.count_overlaps(start, end)


def has_overlap(index: IntervalIndex, start: int, end: int) -> bool:
    """Functional wrapper returning whether any interval overlaps [start, end)."""
    return index.has_overlap(start, end)


def load_bed_interval_indices(
    bed_path: str,
    normalise_chrom: bool = True,
) -> Dict[str, IntervalIndex]:
    """Load a BED file into a dict mapping chromosome -> IntervalIndex."""
    by_chrom: Dict[str, List[Tuple[int, int]]] = {}
    # Decode with utf-8-sig so leading UTF-8 BOM bytes never corrupt the first chromosome name.
    with open(bed_path, "r", encoding="utf-8-sig", errors="replace") as fh:
        for line in fh:
            # Skip blank lines, comments, and UCSC track/browser headers.
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            # Prefer tab splitting, falling back to generic whitespace for loosely formatted BEDs.
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 3:
                parts = line.split()
            if len(parts) < 3:
                continue
            # Ignore non-integer header rows or invalid negative/zero-length intervals.
            try:
                s = int(parts[1])
                e = int(parts[2])
            except ValueError:
                continue
            if s < 0 or e <= s:
                continue
            c = norm_chrom(parts[0]) if normalise_chrom else parts[0].strip()
            by_chrom.setdefault(c, []).append((s, e))
    # Build one self-contained IntervalIndex per observed chromosome.
    return {c: IntervalIndex(iv) for c, iv in by_chrom.items()}
