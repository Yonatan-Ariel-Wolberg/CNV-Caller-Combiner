#!/usr/bin/env python3
"""
audit_capture_kit_forensics.py — Deterministic Pre-Flight Exome Capture-Kit & Target-BED Forensic Auditor.

Zero AI / zero external Python dependencies (Python 3.9+ stdlib + samtools only).
Executes six orthogonal, strictly read-only forensic checks across an alignment cohort (BAM/CRAM)
and one or more candidate target BED files:

  1. Candidate BED geometry, SHA-256 duplicate detection, formatting, and pairwise overlap matrix.
  2. Alignment header (@RG/@PG), read-length, insert-size, instrument prefix (QNAME), and optional
     original pre-realignment CRAM/BAM provenance (@RG CN, DT, PU).
  3. Parallel strict mutually exclusive panel coverage (>buffer bp) across all samples with
     unimodal-vs-bimodal distribution testing and deterministic kit-batch clustering.
  4. Physical bait-edge depth decay profile across stepped 50 bp flanking windows.
  5. Unbiased base-by-base empirical >=Nx footprint (samtools depth) with Recall, Precision,
     and Jaccard index for every candidate BED, plus coding-exon vs non-coding classification.
  6. Cross-tabulation of empirical kit clusters against sequencing dates and Stage 2 Cohort QC tiers,
     producing a deterministic verdict (MATCH / MIXED_KIT_COHORT / PARTIAL_VARIANT_MATCH / MISMATCH).

POPIA / HREC Privacy Gate: --redact-ids is enabled by default so no raw clinical/EGA accessions
(EGAF/EGAN/EGAS/EGAR/D3S/DDDP) are written to stdout, JSON, TSV, or Markdown reports.
"""

from __future__ import annotations

import argparse
import collections
import concurrent.futures
import csv
import datetime
import hashlib
import json
import os
import pathlib
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

__version__ = "1.0.0"

# GRCh38 primary assembly length (~3.088 Gb) for genome-wide extrapolation from a slice
HUMAN_GENOME_BP = 3_088_269_832.0

# Patterns redacted when --redact-ids is enabled (POPIA / Wits HREC M2502103 hygiene)
PHI_PATTERNS = [
    (re.compile(r"\bEGA[FNSR]\d+\b"), "EGA_REDACTED"),
    (re.compile(r"\bD3S[_-]?\d+[A-Za-z0-9_-]*\b"), "D3S_REDACTED"),
    (re.compile(r"\bDDDP\d+\b"), "DDDP_REDACTED"),
    (re.compile(r"\bDDD[A-Za-z0-9_-]{4,}\b"), "DDD_REDACTED"),
    (re.compile(r"\tSM:[^\t\n]+"), "\tSM:REDACTED"),
]


def redact_text(text: str, enabled: bool = True) -> str:
    """Scrub clinical/EGA accession IDs and @RG SM tags when POPIA redaction is active."""
    if not enabled or not text:
        return text
    # Apply every compiled PHI regex sequentially so nested accessions are fully masked.
    out = text
    for pat, repl in PHI_PATTERNS:
        out = pat.sub(repl, out)
    return out


def sha256_file(path: pathlib.Path) -> str:
    """Compute a streaming 1 MiB chunked SHA-256 hex digest for byte-identical BED detection."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def find_samtools(explicit: Optional[str]) -> str:
    """Resolve the samtools executable from --samtools, PATH, or standard Wits HPC software paths."""
    if explicit:
        if pathlib.Path(explicit).exists():
            return explicit
        raise FileNotFoundError(f"Explicit --samtools not found: {explicit}")
    # Check ambient PATH first before probing known cluster module directories.
    found = shutil.which("samtools")
    if found:
        return found
    for cand in [
        "/opt/exp_soft/bioinf/samtools-1.21/samtools",
        "/opt/exp_soft/bioinf/samtools-1.19/samtools",
        "/opt/exp_soft/bioinf/samtools-1.9/samtools",
        "/usr/bin/samtools",
    ]:
        if pathlib.Path(cand).exists():
            return cand
    raise FileNotFoundError("Could not locate samtools on PATH or standard HPC locations; pass --samtools.")


def norm_chrom(ch: str, want_chr: bool = True) -> str:
    """Harmonise a contig label to match the alignment header's chr-prefix convention."""
    c = ch.strip()
    if want_chr:
        return c if c.startswith("chr") else f"chr{c}"
    return c[3:] if c.startswith("chr") else c


def merge_intervals(ivs: List[Tuple[int, int]]) -> List[Tuple[int, int]]:
    """Merge overlapping or directly abutting 0-based half-open intervals in place."""
    if not ivs:
        return []
    ivs.sort()
    merged = [ivs[0]]
    # Sweep sorted intervals linearly, extending the active end coordinate whenever ranges touch.
    for s, e in ivs[1:]:
        if s <= merged[-1][1]:
            if e > merged[-1][1]:
                merged[-1] = (merged[-1][0], e)
        else:
            merged.append((s, e))
    return merged


def pad_intervals(ivs: List[Tuple[int, int]], pad_bp: int) -> List[Tuple[int, int]]:
    """Expand (pad_bp > 0) or erode/shrink (pad_bp < 0) intervals and merge any resulting overlaps."""
    if not ivs or pad_bp == 0:
        return list(ivs)
    # Clamp expanded starts at 0 to avoid negative genomic coordinates.
    if pad_bp > 0:
        return merge_intervals([(max(0, s - pad_bp), e + pad_bp) for s, e in ivs])
    # Discard intervals that collapse to zero or negative width after symmetric erosion.
    shrink = -pad_bp
    shrunk = [(s + shrink, e - shrink) for s, e in ivs if (e - shrink) > (s + shrink)]
    return merge_intervals(shrunk)


def overlap_bp(a: List[Tuple[int, int]], b: List[Tuple[int, int]]) -> int:
    """Compute exact total overlapping base pairs between two sorted, disjoint interval lists."""
    i = j = total = 0
    na, nb = len(a), len(b)
    # Advance the pointer with the smaller end coordinate in O(na + nb) linear time.
    while i < na and j < nb:
        lo = a[i][0] if a[i][0] > b[j][0] else b[j][0]
        hi = a[i][1] if a[i][1] < b[j][1] else b[j][1]
        if hi > lo:
            total += hi - lo
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return total


def intersect_intervals(
    a: List[Tuple[int, int]], b: List[Tuple[int, int]], min_len: int = 1, max_len: Optional[int] = None
) -> List[Tuple[int, int]]:
    """Return length-filtered intersections of two sorted, disjoint interval lists."""
    res: List[Tuple[int, int]] = []
    i = j = 0
    na, nb = len(a), len(b)
    # Two-pointer sweep emitting intersections within [min_len, max_len].
    while i < na and j < nb:
        lo = a[i][0] if a[i][0] > b[j][0] else b[j][0]
        hi = a[i][1] if a[i][1] < b[j][1] else b[j][1]
        length = hi - lo
        if length >= min_len and (max_len is None or length <= max_len):
            res.append((lo, hi))
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return res


def subtract_intervals(
    a: List[Tuple[int, int]], b: List[Tuple[int, int]], min_len: int = 1, max_len: Optional[int] = None
) -> List[Tuple[int, int]]:
    """Subtract sorted intervals `b` from `a` and filter remaining fragments by length."""
    res: List[Tuple[int, int]] = []
    j = 0
    nb = len(b)
    # Carve out every sub-interval of `b` overlapping each span (s, e) in `a`.
    for s, e in a:
        cur = s
        while j < nb and b[j][1] <= cur:
            j += 1
        k = j
        while k < nb and b[k][0] < e:
            if b[k][0] > cur:
                res.append((cur, b[k][0]))
            if b[k][1] > cur:
                cur = b[k][1]
            k += 1
        if cur < e:
            res.append((cur, e))
    return [x for x in res if (x[1] - x[0]) >= min_len and (max_len is None or (x[1] - x[0]) <= max_len)]


def sample_evenly(items: Sequence, n: int) -> list:
    """Deterministically pick up to `n` evenly spaced elements without RNG variability."""
    if len(items) <= n or n <= 0:
        return list(items)
    step = len(items) / float(n)
    return [items[int(i * step)] for i in range(n)]


def parse_bed_file(path: pathlib.Path, want_chr: bool = True) -> dict:
    """Parse a BED or interval_list file into merged per-chromosome intervals plus geometry metadata."""
    by_chr: Dict[str, List[Tuple[int, int]]] = collections.defaultdict(list)
    raw_count = 0
    raw_span = 0
    raw_lengths: List[int] = []
    delims = collections.Counter()
    raw_contigs = set()

    # Check every non-empty data row and track whether the BED uses tabs or spaces.
    with path.open("r", errors="replace") as fh:
        for ln in fh:
            s_ln = ln.strip()
            if not s_ln or s_ln.startswith(("#", "@", "track", "browser")):
                continue
            if "\t" in ln:
                delims["tab"] += 1
                parts = s_ln.split("\t")
            else:
                delims["space"] += 1
                parts = s_ln.split()
            if len(parts) < 3:
                continue
            # Guard against malformed coordinate lines and zero-width or inverted intervals.
            try:
                start, end = int(parts[1]), int(parts[2])
            except ValueError:
                continue
            if end <= start:
                continue
            raw_contigs.add(parts[0])
            ch = norm_chrom(parts[0], want_chr=want_chr)
            by_chr[ch].append((start, end))
            raw_count += 1
            raw_span += end - start
            raw_lengths.append(end - start)

    # Merge overlapping baits per chromosome to compute true non-redundant capture footprint.
    merged: Dict[str, List[Tuple[int, int]]] = {}
    merged_count = 0
    merged_span = 0
    merged_lengths: List[int] = []
    for ch, ivs in by_chr.items():
        m = merge_intervals(ivs)
        merged[ch] = m
        merged_count += len(m)
        for s, e in m:
            merged_span += e - s
            merged_lengths.append(e - s)

    # Record file size, modification time, SHA-256 fingerprint, and interval summary stats.
    st = path.stat()
    return {
        "path": str(path),
        "size_bytes": st.st_size,
        "mtime_iso": datetime.datetime.fromtimestamp(st.st_mtime).isoformat(timespec="seconds"),
        "sha256": sha256_file(path),
        "raw_intervals": raw_count,
        "raw_span_bp": raw_span,
        "merged_intervals": merged_count,
        "merged_span_bp": merged_span,
        "median_merged_len_bp": int(statistics.median(merged_lengths)) if merged_lengths else 0,
        "contig_count": len(raw_contigs),
        "delimiters": dict(delims),
        "has_overlapping_raw_rows": raw_count > merged_count,
        "space_delimited_warning": delims.get("space", 0) > 0 and delims.get("tab", 0) == 0,
        "intervals": merged,
    }


def load_samplesheet(path: pathlib.Path, max_samples: int = 0) -> Tuple[List[Tuple[str, str]], int]:
    """Load (sample_id, alignment_path) rows from TSV/CSV (headered or headerless)."""
    raw_lines = [ln.rstrip("\r\n") for ln in path.read_text(errors="replace").splitlines() if ln.strip() and not ln.startswith("#")]
    if not raw_lines:
        raise ValueError(f"Empty samplesheet: {path}")
    # Auto-detect delimiter and whether row 1 is a header (lacks .bam/.cram paths).
    delim = "\t" if "\t" in raw_lines[0] else ","
    first_cols = [c.strip() for c in raw_lines[0].split(delim)]
    has_header = not any(c.endswith((".bam", ".cram")) for c in first_cols)

    samples: List[Tuple[str, str]] = []
    missing_files = 0
    if has_header:
        # Resolve flexible sample and BAM/CRAM column names across pipeline manifest formats.
        reader = csv.DictReader(raw_lines, delimiter=delim)
        for row in reader:
            vals = [v.strip() for v in row.values() if v is not None]
            if not vals:
                continue
            sid = (
                row.get("sample_id")
                or row.get("sample")
                or row.get("id")
                or row.get("SM")
                or vals[0]
            ).strip()
            aln = None
            for k in ("bam", "cram", "bam_path", "cram_path", "alignment", "file", "path"):
                v = row.get(k)
                if v and v.strip().endswith((".bam", ".cram")):
                    aln = v.strip()
                    break
            if aln is None:
                for v in vals:
                    if v.endswith((".bam", ".cram")):
                        aln = v
                        break
            if not aln:
                continue
            # Track missing paths separately rather than crashing the pre-flight audit.
            if not pathlib.Path(aln).exists():
                missing_files += 1
                continue
            samples.append((sid, aln))
    else:
        # Parse headerless 2+-column manifests where col 0 is SampleID and a later column holds BAM/CRAM.
        for ln in raw_lines:
            parts = [c.strip() for c in ln.split(delim)]
            if len(parts) < 2:
                continue
            sid = parts[0]
            aln = next((c for c in parts[1:] if c.endswith((".bam", ".cram"))), None)
            if not aln:
                continue
            if not pathlib.Path(aln).exists():
                missing_files += 1
                continue
            samples.append((sid, aln))

    # Evenly subsample across the samplesheet when --max-samples caps cohort runtime.
    if max_samples > 0 and len(samples) > max_samples:
        samples = sample_evenly(samples, max_samples)
    return samples, missing_files


def detect_bam_uses_chr(samtools: str, aln_path: str) -> bool:
    """Inspect @SQ header contigs in the reference alignment to detect chr1 vs 1 naming."""
    # Read @SQ contig headers from the first cohort alignment to mirror chr1 vs 1 naming.
    res = subprocess.run([samtools, "view", "-H", aln_path], capture_output=True, text=True, timeout=20)
    for ln in res.stdout.splitlines():
        if ln.startswith("@SQ\t"):
            m = re.search(r"\tSN:([^\t]+)", ln)
            if m:
                sn = m.group(1)
                if sn in {"chr1", "chr2"}:
                    return True
                if sn in {"1", "2"}:
                    return False
    # Default to chr-prefixed naming if neither canonical chr1/chr2 nor 1/2 was encountered.
    return True


def load_qc_tiers(qc_path: Optional[pathlib.Path]) -> Dict[str, Tuple[str, Optional[float]]]:
    """Load sample_qc_tier and sample_penalty_omega from an out_FEATURES dir or TSV/CSV file."""
    tiers: Dict[str, Tuple[str, Optional[float]]] = {}
    if not qc_path or not qc_path.exists():
        return tiers

    # Collect either a single summary table or nested per-sample feature TSV/CSVs.
    files: List[pathlib.Path] = []
    if qc_path.is_file():
        files = [qc_path]
    else:
        for child in sorted(qc_path.iterdir()):
            if child.is_file() and child.suffix in {".tsv", ".csv"}:
                files.append(child)
            elif child.is_dir():
                for f in sorted(child.glob("*.tsv")) + sorted(child.glob("*.csv")):
                    files.append(f)

    # Parse sample QC tier and Omega factor from each discovered table without failing on unrelated files.
    for f in files:
        try:
            with f.open("r", errors="replace") as fh:
                first = fh.readline()
                if not first:
                    continue
                delim = "\t" if "\t" in first else ","
                fh.seek(0)
                reader = csv.DictReader(fh, delimiter=delim)
                if not reader.fieldnames:
                    continue
                fset = set(reader.fieldnames)
                if "sample_id" not in fset and "sample" not in fset:
                    continue
                if not ({"sample_qc_tier", "qc_tier", "tier"} & fset):
                    continue
                # If this is a multi-sample summary file, read all rows; if a per-sample feature TSV, first row suffices.
                is_per_sample = f.parent != qc_path or "feature" in f.name.lower()
                seen_in_file = set()
                for row in reader:
                    sid = (row.get("sample_id") or row.get("sample") or "").strip()
                    if not sid or sid in seen_in_file:
                        continue
                    t = (row.get("sample_qc_tier") or row.get("qc_tier") or row.get("tier") or "").strip()
                    om_raw = (row.get("sample_penalty_omega") or row.get("omega") or "").strip()
                    try:
                        om = round(float(om_raw), 4) if om_raw else None
                    except ValueError:
                        om = None
                    tiers[sid] = (t, om)
                    seen_in_file.add(sid)
                    if is_per_sample:
                        break
        except Exception:
            continue
    return tiers


def make_env_for_cram(reference: Optional[str]) -> Optional[dict]:
    """Return a subprocess environment with REF_PATH set so CRAM decoding finds the reference FASTA."""
    if not reference:
        return None
    env = os.environ.copy()
    # Help samtools 1.9 find reference when reading CRAMs via bedcov/view/depth.
    ref_dir = str(pathlib.Path(reference).parent)
    env.setdefault("REF_PATH", ref_dir)
    return env


def samtools_bedcov_single(
    samtools: str, bed_path: str, aln_path: str, reference: Optional[str] = None, timeout: int = 45
) -> List[Tuple[str, int, int, str, float]]:
    """Run samtools bedcov on a single BAM (or CRAM converted on-the-fly if needed)."""
    is_cram = aln_path.endswith(".cram")
    env = make_env_for_cram(reference)
    # samtools 1.9 bedcov doesn't accept -T; if CRAM fails with bedcov, fall back to samtools depth -a -b.
    res = subprocess.run([samtools, "bedcov", bed_path, aln_path], capture_output=True, text=True, timeout=timeout, env=env)
    rows: List[Tuple[str, int, int, str, float]] = []
    if res.returncode == 0 and res.stdout.strip():
        # Convert cumulative per-base coverage returned by bedcov into mean depth per target interval.
        for ln in res.stdout.splitlines():
            p = ln.split("\t")
            if len(p) < 5:
                continue
            s, e = int(p[1]), int(p[2])
            span = max(1, e - s)
            rows.append((p[0], s, e, p[3], float(p[4]) / span))
        return rows

    if is_cram and reference:
        # Reliable fallback for CRAMs under older samtools: use samtools depth --reference REF -b BED.
        dcmd = [samtools, "depth", "--reference", reference, "-b", bed_path, aln_path]
        dres = subprocess.run(dcmd, capture_output=True, text=True, timeout=timeout * 2, env=env)
        # Load the sorted query BED intervals so streaming base depths can be swept in linear time.
        bed_ivs: List[Tuple[str, int, int, str]] = []
        with open(bed_path, "r") as bf:
            for ln in bf:
                p = ln.strip().split("\t")
                if len(p) >= 4:
                    bed_ivs.append((p[0], int(p[1]), int(p[2]), p[3]))
        sums = [0.0] * len(bed_ivs)
        by_chr_idx: Dict[str, List[int]] = collections.defaultdict(list)
        for idx, (ch, _, _, _) in enumerate(bed_ivs):
            by_chr_idx[ch].append(idx)
        # Maintain a per-chromosome sweep pointer to accumulate 1-based depth positions onto 0-based BED intervals.
        ptr: Dict[str, int] = {ch: 0 for ch in by_chr_idx}
        for ln in dres.stdout.splitlines():
            t = ln.split("\t")
            if len(t) < 3:
                continue
            ch, pos, dp = t[0], int(t[1]) - 1, float(t[2])
            idxs = by_chr_idx.get(ch)
            if not idxs:
                continue
            pi = ptr[ch]
            while pi < len(idxs) and bed_ivs[idxs[pi]][2] <= pos:
                pi += 1
            ptr[ch] = pi
            k = pi
            while k < len(idxs) and bed_ivs[idxs[k]][1] <= pos:
                if bed_ivs[idxs[k]][1] <= pos < bed_ivs[idxs[k]][2]:
                    sums[idxs[k]] += dp
                k += 1
        # Convert summed base depths into mean per-interval depths matching bedcov output.
        for idx, (ch, s, e, tag) in enumerate(bed_ivs):
            rows.append((ch, s, e, tag, sums[idx] / max(1, e - s)))
    return rows


def depth_histogram(vals: List[float]) -> dict:
    """Summarise interval mean depths into 4 diagnostic coverage bins (<2x, 2-10x, 10-30x, >=30x)."""
    # Compute percentages across the four diagnostic depth tiers, clamping denominator to >= 1.
    n = max(1, len(vals))
    return {
        "lt_2x_pct": round(100.0 * sum(x < 2.0 for x in vals) / n, 1),
        "d2_10x_pct": round(100.0 * sum(2.0 <= x < 10.0 for x in vals) / n, 1),
        "d10_30x_pct": round(100.0 * sum(10.0 <= x < 30.0 for x in vals) / n, 1),
        "ge_30x_pct": round(100.0 * sum(x >= 30.0 for x in vals) / n, 1),
    }


def classify_sample_kit(
    sh_pct: float,
    prim_pct: Optional[float],
    comp_pct: Optional[float],
    prim_hist: Optional[dict],
    comp_hist: Optional[dict],
    has_comparator: bool,
) -> str:
    """Deterministic, cohort-agnostic classification of each sample's empirical capture signature."""
    # Flag failed or off-target libraries first when even shared core targets are poorly covered.
    if sh_pct < 30.0:
        return "LOW_COVERAGE_OR_OFF_TARGET"
    if not has_comparator or prim_pct is None or comp_pct is None:
        return "PRIMARY_MATCH" if sh_pct >= 70.0 else "PARTIAL_PRIMARY_MATCH"

    # Unimodal high on primary-only AND dark on comparator-only -> clean Primary match.
    if prim_pct >= 65.0 and comp_pct <= 15.0:
        return "PRIMARY_KIT_MATCH"
    # Unimodal high on comparator-only AND dark on primary-only -> clean Comparator match.
    if comp_pct >= 65.0 and prim_pct <= 15.0:
        return "COMPARATOR_KIT_MATCH"
    # Bimodal/partial on comparator-only and partial on primary-only -> distinct/related version (e.g. V3 vs V5).
    if comp_pct >= 25.0 and prim_pct >= 15.0:
        return "VARIANT_OR_RELATED_KIT"
    # High on both exclusive sets -> broader kit (e.g. WGS or superset exome).
    if prim_pct >= 65.0 and comp_pct >= 65.0:
        return "SUPERSET_OR_WGS_LIKE"
    # Dark on both exclusive sets -> narrower core-only kit.
    if prim_pct <= 15.0 and comp_pct <= 15.0:
        return "NARROW_CORE_ONLY_KIT"
    return "INTERMEDIATE_OR_MIXED"


def pick_read_probe_window(shared_ivs: List[Tuple[str, int, int]], fallback_chr: str) -> str:
    """Pick a compact ~35 kb exonic window around a shared target for rapid read-length/QNAME sampling."""
    if shared_ivs:
        ch, s, e = shared_ivs[len(shared_ivs) // 4]
        return f"{ch}:{max(1, s - 15000)}-{e + 20000}"
    return f"{fallback_chr}:29190000-29225000"


def inspect_sample_reads_and_headers(
    samtools: str,
    aln_path: str,
    probe_window: str,
    reference: Optional[str],
    orig_cram_dir: Optional[pathlib.Path],
    sample_id: str,
    redact_ids: bool,
) -> dict:
    """Extract read length, insert size, QNAME instrument prefix, and @RG provenance from alignment headers."""
    env = make_env_for_cram(reference)
    # 1. Sample up to 250 primary non-duplicate reads (-F 3844) inside probe_window for physical library metrics.
    vcmd = [samtools, "view", "-F", "3844"]
    if aln_path.endswith(".cram") and reference:
        vcmd += ["-T", reference]
    vcmd += [aln_path, probe_window]
    vres = subprocess.run(vcmd, capture_output=True, text=True, timeout=25, env=env)
    rls: List[int] = []
    isz: List[int] = []
    qps = collections.Counter()
    for ln in vres.stdout.splitlines()[:250]:
        toks = ln.split("\t")
        if len(toks) < 10:
            continue
        # Capture instrument/run prefix from QNAME and restrict insert sizes to plausible paired-end lengths.
        q = toks[0]
        pref = q.split(":")[0] if ":" in q else q.split("_")[0]
        qps[pref[:20]] += 1
        rls.append(len(toks[9]))
        try:
            tl = abs(int(toks[8]))
            if 50 <= tl <= 1200:
                isz.append(tl)
        except ValueError:
            pass

    # 2. Current alignment @RG summary (detects whether upstream realignment stripped/genericised LB tags).
    hres = subprocess.run([samtools, "view", "-H", aln_path], capture_output=True, text=True, timeout=15, env=env)
    cur_lbs = sorted(set(re.findall(r"\tLB:([^\t\n]+)", hres.stdout)))
    cur_cns = sorted(set(re.findall(r"\tCN:([^\t\n]+)", hres.stdout)))
    cur_dts = sorted(set(re.findall(r"\tDT:(\d{4}-\d{2})", hres.stdout)))

    # 3. Optional original pre-realignment CRAM/BAM header metadata to recover true sequencing centre and month.
    orig_cn = None
    orig_dt = None
    orig_pu = None
    if orig_cram_dir and orig_cram_dir.exists():
        for ext in (".cram", ".bam"):
            cand = orig_cram_dir / f"{sample_id}{ext}"
            if cand.exists():
                oh = subprocess.run([samtools, "view", "-H", str(cand)], capture_output=True, text=True, timeout=15).stdout
                cns = sorted(set(re.findall(r"\tCN:([^\t\n]+)", oh)))
                dts = sorted(set(re.findall(r"\tDT:(\d{4}-\d{2})", oh)))
                pus = sorted(set(re.findall(r"\tPU:([^\t\n]+)", oh)))
                if cns:
                    orig_cn = cns[0]
                if dts:
                    orig_dt = dts[0]
                if pus:
                    orig_pu = redact_text(pus[0], enabled=redact_ids)
                break

    # Apply POPIA redaction to QNAME prefixes and @RG LB/PU strings before returning telemetry.
    return {
        "median_read_len_bp": int(statistics.median(rls)) if rls else 0,
        "median_insert_bp": int(statistics.median(isz)) if isz else 0,
        "top_qname_prefix": redact_text(qps.most_common(1)[0][0], enabled=redact_ids) if qps else "?",
        "current_rg_lbs": [redact_text(x, enabled=redact_ids) for x in cur_lbs[:3]],
        "current_rg_cns": cur_cns[:3],
        "current_rg_dts": cur_dts[:3],
        "orig_rg_cn": orig_cn,
        "orig_rg_dt": orig_dt,
        "orig_rg_pu": orig_pu,
    }


def empirical_depth_slice(
    samtools: str,
    aln_path: str,
    region: str,
    depth_threshold: int,
    reference: Optional[str],
) -> Tuple[List[Tuple[int, int]], int]:
    """Run samtools depth on a contiguous genomic slice and return merged >=depth_threshold intervals."""
    cmd = [samtools, "depth", "-r", region]
    if aln_path.endswith(".cram") and reference:
        cmd = [samtools, "depth", "--reference", reference, "-r", region]
    cmd.append(aln_path)
    res = subprocess.run(cmd, capture_output=True, text=True, timeout=120, env=make_env_for_cram(reference))
    # Stitch contiguous bases with depth >= depth_threshold (bridging 1 bp gaps) into 0-based half-open spans.
    cov: List[Tuple[int, int]] = []
    cs = ce = None
    for ln in res.stdout.splitlines():
        t = ln.split("\t")
        if len(t) < 3:
            continue
        pos = int(t[1])
        dp = int(t[2])
        if dp >= depth_threshold:
            if cs is None:
                cs, ce = pos - 1, pos
            elif pos - 1 <= ce + 1:
                ce = pos
            else:
                cov.append((cs, ce))
                cs, ce = pos - 1, pos
    if cs is not None:
        cov.append((cs, ce))
    span_bp = sum(e - s for s, e in cov)
    return cov, span_bp


def parse_region(region: str, want_chr: bool) -> Tuple[str, int, int]:
    """Parse a 'chrom:start-end' slice specification and normalise its contig prefix."""
    m = re.match(r"^([^:]+):(\d+)-(\d+)$", region.replace(",", "").strip())
    if not m:
        raise ValueError(f"Invalid --depth-region (expected chr2:20000000-70000000): {region}")
    ch = norm_chrom(m.group(1), want_chr=want_chr)
    lo, hi = int(m.group(2)), int(m.group(3))
    if hi <= lo:
        raise ValueError(f"Invalid --depth-region coordinates: {region}")
    return ch, lo, hi


def clip_intervals(ivs: List[Tuple[int, int]], lo: int, hi: int) -> List[Tuple[int, int]]:
    """Truncate half-open intervals strictly to the evaluation window [lo, hi)."""
    return [(max(lo, s), min(hi, e)) for s, e in ivs if e > lo and s < hi]


def render_markdown_report(report: dict) -> str:
    """Format the 6-check forensic audit JSON structure into a supervisor-ready Markdown report."""
    lines: List[str] = []
    meta = report["metadata"]
    verdict = report["verdict"]

    # Header block: audit metadata, POPIA status, and top-level deterministic verdict.
    lines.append("# Capture-Kit & Target-BED Forensic Audit Report")
    lines.append("")
    lines.append(f"- **Generated**: `{meta['timestamp_utc']}` | **Tool**: `audit_capture_kit_forensics.py v{meta['version']}`")
    lines.append(f"- **Samples audited**: `{meta['n_samples_audited']}` (`{meta['n_samples_missing']}` missing) | **Primary BED**: `{meta['primary_bed']}` | **Comparator BED**: `{meta['comparator_bed'] or 'None'}`")
    lines.append(f"- **POPIA/HREC ID Redaction**: `{'ENABLED' if meta['redact_ids'] else 'DISABLED'}`")
    lines.append("")
    lines.append(f"## Overall Verdict: `{verdict['status']}`")
    lines.append("")
    lines.append(f"> **{verdict['headline']}**")
    lines.append("")
    for bullet in verdict["reasons"]:
        lines.append(f"- {bullet}")
    lines.append("")

    # Section 1: Candidate BED geometry, SHA-256 duplicates, and pairwise overlap matrix.
    lines.append("## 1. Candidate BED Geometry, Duplicates & Pairwise Overlaps")
    lines.append("")
    lines.append("| BED Label | Merged Intervals | Merged Span (Mb) | Median Len (bp) | Contigs | Format | SHA-256 (12c) |")
    lines.append("|---|---:|---:|---:|---:|---|---|")
    for lbl, info in report["check1_bed_geometry"]["beds"].items():
        fmt = "SPACE-DELIM (WARN)" if info["space_delimited_warning"] else ("tab (unmerged raw)" if info["has_overlapping_raw_rows"] else "tab (merged)")
        lines.append(
            f"| `{lbl}` | {info['merged_intervals']:,} | {info['merged_span_bp']/1e6:.2f} | "
            f"{info['median_merged_len_bp']} | {info['contig_count']} | {fmt} | `{info['sha256'][:12]}` |"
        )
    # Emit byte-identical BED duplicate alerts when two configured paths hash identically.
    if report["check1_bed_geometry"]["byte_identical_pairs"]:
        lines.append("")
        lines.append("**Byte-identical BED duplicates detected (SHA-256 match):**")
        for a, b in report["check1_bed_geometry"]["byte_identical_pairs"]:
            lines.append(f"- `{a}` == `{b}`")
    # Emit pairwise overlap percentages and Jaccard similarity table across distinct BEDs.
    if report["check1_bed_geometry"]["pairwise_overlaps"]:
        lines.append("")
        lines.append("| BED A | BED B | Overlap (Mb) | % of A | % of B | Jaccard |")
        lines.append("|---|---|---:|---:|---:|---:|")
        for ov in report["check1_bed_geometry"]["pairwise_overlaps"]:
            lines.append(
                f"| `{ov['bed_a']}` | `{ov['bed_b']}` | {ov['overlap_bp']/1e6:.2f} | "
                f"{ov['pct_of_a']:.1f}% | {ov['pct_of_b']:.1f}% | {ov['jaccard']:.4f} |"
            )
    lines.append("")

    # Section 2: Alignment @RG header audit, read structure, and optional original CRAM provenance.
    c2 = report["check2_headers_and_reads"]
    lines.append("## 2. Alignment Headers, Read Structure & Original CRAM Provenance")
    lines.append("")
    lines.append(f"- **Read-length distribution (bp)**: `{c2['read_length_counts']}`")
    lines.append(f"- **Median insert size**: `{c2['median_insert_bp']} bp`")
    lines.append(f"- **Top QNAME instrument prefixes**: `{c2['top_qname_prefixes'][:6]}`")
    lines.append(f"- **Realigned BAM `@RG LB` values**: `{c2['current_rg_lbs'][:6]}` (genericised header flag: `{c2['headers_appear_stripped']}`)")
    # Include pre-realignment sequencing centre and date span when original CRAM headers were matched.
    if c2["orig_cram_provenance"]["n_matched"] > 0:
        op = c2["orig_cram_provenance"]
        lines.append(f"- **Original CRAM provenance matched**: `{op['n_matched']}/{meta['n_samples_audited']}` samples | Sequencing centres: `{op['cn_counts']}` | Date span: `{op['min_date']}` to `{op['max_date']}`")
    lines.append("")

    # Section 3: Mutually exclusive panel depth clustering and representative histograms.
    c3 = report["check3_exclusive_panel_clustering"]
    lines.append(f"## 3. Strict Mutually Exclusive Panel Test (`>{c3['buffer_bp']} bp` Buffer) & Kit Clustering")
    lines.append("")
    lines.append(
        f"- **Diagnostic intervals (`{', '.join(c3['chroms'])}`, 100–500 bp)**: "
        f"`Shared={c3['panel_counts']['SH']}`, `Primary-ONLY={c3['panel_counts']['PR']}`, `Comparator-ONLY={c3['panel_counts']['CO']}`"
    )
    lines.append("")
    # Render cluster summary table comparing shared vs exclusive target coverage across batches.
    lines.append(
        f"| Empirical Kit Cluster | Samples | Shared Med (`>={meta['depth_threshold']}x`) | "
        f"Primary-ONLY Med (`>={meta['depth_threshold']}x`) | Comparator-ONLY Med (`>={meta['depth_threshold']}x`) | "
        f"Read Len (bp) | Orig Date Span |"
    )
    lines.append("|---|---:|---|---|---|---|---|")
    for cl, st in c3["clusters"].items():
        pr_s = f"{st['primary_only_med_depth']:.1f}x ({st['primary_only_med_pct_ge_thresh']:.1f}%)" if st["primary_only_med_depth"] is not None else "n/a"
        co_s = f"{st['comparator_only_med_depth']:.1f}x ({st['comparator_only_med_pct_ge_thresh']:.1f}%)" if st["comparator_only_med_depth"] is not None else "n/a"
        dt_s = f"{st['orig_date_min']} .. {st['orig_date_max']}" if st.get("orig_date_min") else "n/a"
        lines.append(
            f"| `{cl}` | **{st['n_samples']}** ({st['pct_cohort']:.1f}%) | "
            f"{st['shared_med_depth']:.1f}x ({st['shared_med_pct_ge_thresh']:.1f}%) | {pr_s} | {co_s} | "
            f"{st['read_lengths']} | {dt_s} |"
        )
    lines.append("")
    # Append representative unimodal-vs-bimodal depth histograms for every empirical cluster.
    for cl, st in c3["clusters"].items():
        if st.get("rep_histograms"):
            rh = st["rep_histograms"]
            lines.append(f"**Representative depth distribution (`{cl}`):**")
            for k, lbl in [("SH", "Shared"), ("PR", "Primary-ONLY"), ("CO", "Comparator-ONLY")]:
                if k in rh:
                    h = rh[k]
                    lines.append(
                        f"- `{lbl}`: `<2x={h['lt_2x_pct']:.1f}%` | `2–10x={h['d2_10x_pct']:.1f}%` | "
                        f"`10–30x={h['d10_30x_pct']:.1f}%` | `>=30x={h['ge_30x_pct']:.1f}%`"
                    )
    lines.append("")

    # Section 4: Physical bait-edge depth decay across stepped 50 bp flanking bins.
    c4 = report["check4_bait_edge_decay"]
    lines.append("## 4. Physical Bait-Edge Depth Decay Profile")
    lines.append("")
    if c4.get("skipped_reason"):
        lines.append(f"- Skipped: {c4['skipped_reason']}")
    else:
        lines.append(f"- Nested test: `{c4['narrow_bed']}` strictly inside `{c4['wide_bed']}` by `>=180 bp` each side (`n={c4['n_nested_exons']}` loci).")
        lines.append("")
        lines.append("| Kit Cluster | Inside Narrow | `+0..50 bp` | `+50..100 bp` | `+100..150 bp` | `+150..200 bp` | Outside Wide `+50..100 bp` |")
        lines.append("|---|---:|---:|---:|---:|---:|---:|")
        for cl, prof in c4["profiles"].items():
            def fmt_w(k):
                """Format one bait-edge flanking bin as median depth and percentage of interior depth."""
                w = prof[k]
                return f"{w['median_depth']:.1f}x ({w['pct_of_interior']:.0f}%)"
            lines.append(
                f"| `{cl}` | {fmt_w('0_inside_narrow')} | {fmt_w('1_narrow_+0_50bp')} | "
                f"{fmt_w('2_narrow_+50_100bp')} | {fmt_w('3_narrow_+100_150bp')} | "
                f"{fmt_w('4_narrow_+150_200bp')} | {fmt_w('5_outside_wide_+50_100bp')} |"
            )
    lines.append("")

    # Section 5: Unbiased base-by-base empirical footprint recall/precision/Jaccard table.
    c5 = report["check5_empirical_footprint"]
    lines.append(f"## 5. Unbiased Base-by-Base Empirical Footprint (`{c5['region']}`, `>={meta['depth_threshold']}x`)")
    lines.append("")
    for cl, fp in c5["per_cluster"].items():
        lines.append(
            f"### Cluster `{cl}` — Observed `{fp['empirical_span_bp']/1e6:.3f} Mb` "
            f"(extrapolated whole-genome `~{fp['extrapolated_genome_mb']:.1f} Mb`)"
        )
        lines.append("")
        lines.append("| Candidate BED Variant | Empirical `>=Nx` Captured (Recall) | BED Bases `>=Nx` (Precision) | Jaccard |")
        lines.append("|---|---:|---:|---:|")
        for row in fp["bed_comparisons"]:
            lines.append(
                f"| `{row['variant']}` | **{row['recall_pct']:.1f}%** | {row['precision_pct']:.1f}% | `{row['jaccard']:.4f}` |"
            )
        lines.append("")
    # Add functional coding-exon overlap breakdown when --exons-bed was supplied.
    if c5.get("discordant_functional_breakdown"):
        df = c5["discordant_functional_breakdown"]
        lines.append(f"**Functional coding-exon breakdown of kit-discordant loci (vs `{df['exons_bed']}`):**")
        for key, item in df["groups"].items():
            lines.append(f"- `{key}`: `{item['n_loci']}` loci (`{item['pct_overlap_exons']:.1f}%` overlap coding exons)")
        lines.append("")

    # Section 6: Cross-tabulation of empirical capture clusters against Stage 2 QC tiers.
    c6 = report["check6_triangulation"]
    lines.append("## 6. Triangulation Against Sequencing Dates & Stage 2 Cohort QC Tiers")
    lines.append("")
    if c6["qc_tier_crosstab"]:
        lines.append("| Empirical Kit Cluster | QC Tier | Sample Count |")
        lines.append("|---|---|---:|")
        for row in c6["qc_tier_crosstab"]:
            lines.append(f"| `{row['cluster']}` | `{row['qc_tier']}` | {row['count']} |")
    else:
        lines.append("- No Stage 2 Cohort QC tier file provided (`--qc-features-dir`).")
    lines.append("")
    return "\n".join(lines)


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Execute the 6-check capture-kit forensic audit and emit JSON, TSV, and Markdown reports."""
    ap = argparse.ArgumentParser(
        description="Deterministic 6-check pre-flight forensic auditor for exome capture kits and target BEDs.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    # Configure cohort input manifest, candidate capture BEDs, and optional annotation tracks.
    ap.add_argument("--samplesheet", required=True, help="TSV/CSV containing sample_id and BAM/CRAM path.")
    ap.add_argument(
        "--bed",
        action="append",
        required=True,
        help="Candidate BED as LABEL=/path/to/file.bed (repeatable; first is primary unless --primary is set).",
    )
    ap.add_argument("--primary", default=None, help="Label of the pipeline's configured probes_bed (defaults to first --bed).")
    ap.add_argument("--comparator", default=None, help="Label of contrasting BED for exclusive-panel test (auto-selected if omitted).")
    ap.add_argument("--exons-bed", default=None, help="Optional coding-exon annotation BED for functional breakdown.")
    ap.add_argument("--orig-cram-dir", default=None, help="Optional directory of original pre-realignment CRAMs/BAMs for @RG DT/CN/PU.")
    ap.add_argument("--qc-features-dir", default=None, help="Optional Stage 2/10 out_FEATURES dir or TSV with sample_qc_tier.")
    # Execution, sampling window, depth cutoff, and concurrency parameters.
    ap.add_argument("--reference", default=None, help="Reference FASTA (recommended if auditing CRAM alignments).")
    ap.add_argument("--samtools", default=None, help="Path to samtools binary (auto-detected if omitted).")
    ap.add_argument("--chroms", default="chr2,chr7", help="Comma-separated autosomes for diagnostic exclusive-panel and bait-edge tests.")
    ap.add_argument("--depth-region", default="chr2:20000000-70000000", help="Contiguous region for unbiased samtools depth footprint.")
    ap.add_argument("--depth-threshold", type=int, default=20, help="Callable read-depth threshold (X).")
    ap.add_argument("--buffer-bp", type=int, default=250, help="Flanking exclusion buffer (bp) for strict mutually exclusive panels.")
    ap.add_argument("--panel-size", type=int, default=120, help="Evenly sampled 100-500 bp intervals per exclusive panel.")
    ap.add_argument("--threads", type=int, default=8, help="Worker threads for parallel per-sample samtools calls.")
    ap.add_argument("--max-samples", type=int, default=0, help="Optional sample cap (0 = audit all samples in samplesheet).")
    # Output directory, POPIA ID redaction controls, and optional strict CI exit codes.
    ap.add_argument("--outdir", required=True, help="Output directory for JSON, TSV, and Markdown reports.")
    ap.add_argument("--redact-ids", dest="redact_ids", action="store_true", default=True, help="Anonymise sample IDs & scrub PHI tokens (default).")
    ap.add_argument("--no-redact-ids", dest="redact_ids", action="store_false", help="Retain raw sample IDs (restricted internal use only).")
    ap.add_argument("--strict-exit", action="store_true", default=False, help="Exit 2 on MIXED_KIT_COHORT, 3 on MISMATCH (default exits 0).")
    args = ap.parse_args(argv)

    # Resolve samtools binary and create output directory before parsing inputs.
    samtools = find_samtools(args.samtools)
    outdir = pathlib.Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # Parse --bed LABEL=PATH specifications (defaulting label to file stem when '=' is omitted).
    bed_specs: List[Tuple[str, pathlib.Path]] = []
    for item in args.bed:
        if "=" in item:
            lbl, pstr = item.split("=", 1)
            lbl = lbl.strip()
            p = pathlib.Path(pstr.strip())
        else:
            p = pathlib.Path(item.strip())
            lbl = p.stem
        if not p.exists():
            raise FileNotFoundError(f"Candidate BED not found ({lbl}): {p}")
        bed_specs.append((lbl, p))

    # Load validated sample alignments and harmonise BED contig prefixes against the BAM header.
    samples, missing_count = load_samplesheet(pathlib.Path(args.samplesheet), max_samples=args.max_samples)
    if not samples:
        raise RuntimeError(f"No existing BAM/CRAM alignments found in samplesheet: {args.samplesheet}")

    want_chr = detect_bam_uses_chr(samtools, samples[0][1])
    chroms = [norm_chrom(c, want_chr=want_chr) for c in args.chroms.split(",") if c.strip()]

    # =========================================================================
    # CHECK 1: BED GEOMETRY, DUPLICATES & PAIRWISE OVERLAPS
    # =========================================================================
    # Parse each candidate BED and optional coding-exon reference into merged per-chromosome intervals.
    parsed_beds: Dict[str, dict] = {}
    for lbl, p in bed_specs:
        parsed_beds[lbl] = parse_bed_file(p, want_chr=want_chr)

    exons_parsed = parse_bed_file(pathlib.Path(args.exons_bed), want_chr=want_chr) if args.exons_bed and pathlib.Path(args.exons_bed).exists() else None

    bed_labels = [lbl for lbl, _ in bed_specs]
    primary_lbl = args.primary or bed_labels[0]
    if primary_lbl not in parsed_beds:
        raise ValueError(f"--primary '{primary_lbl}' not in candidate BEDs: {bed_labels}")

    # Detect byte-identical BED copies via SHA-256 and compute the pairwise base-overlap Jaccard matrix.
    byte_identical_pairs: List[List[str]] = []
    pairwise_overlaps: List[dict] = []
    for i in range(len(bed_labels)):
        for j in range(i + 1, len(bed_labels)):
            la, lb = bed_labels[i], bed_labels[j]
            ba, bb = parsed_beds[la], parsed_beds[lb]
            if ba["sha256"] == bb["sha256"]:
                byte_identical_pairs.append([la, lb])
            all_chrs = set(ba["intervals"]) | set(bb["intervals"])
            ov = sum(overlap_bp(ba["intervals"].get(c, []), bb["intervals"].get(c, [])) for c in all_chrs)
            sa, sb = ba["merged_span_bp"], bb["merged_span_bp"]
            jac = ov / max(1, sa + sb - ov)
            pairwise_overlaps.append({
                "bed_a": la,
                "bed_b": lb,
                "overlap_bp": ov,
                "pct_of_a": round(100.0 * ov / max(1, sa), 2),
                "pct_of_b": round(100.0 * ov / max(1, sb), 2),
                "jaccard": round(jac, 4),
            })

    # Choose comparator BED (non-duplicate with distinct geometry, preferring explicit --comparator).
    comp_lbl = args.comparator
    if comp_lbl is None and len(bed_labels) > 1:
        prim_sha = parsed_beds[primary_lbl]["sha256"]
        candidates = []
        for ov in pairwise_overlaps:
            other = None
            if ov["bed_a"] == primary_lbl:
                other = ov["bed_b"]
            elif ov["bed_b"] == primary_lbl:
                other = ov["bed_a"]
            if other and parsed_beds[other]["sha256"] != prim_sha:
                # Prefer a genuine contrasting BED (low-to-moderate Jaccard with >=500 kb comparator-only content).
                other_only_bp = parsed_beds[other]["merged_span_bp"] - ov["overlap_bp"]
                if other_only_bp >= 500_000:
                    candidates.append((ov["jaccard"], -other_only_bp, other))
        if candidates:
            candidates.sort()
            comp_lbl = candidates[0][2]
        else:
            # Fall back to the first non-identical BED when all candidates closely overlap.
            for lbl in bed_labels:
                if lbl != primary_lbl and parsed_beds[lbl]["sha256"] != prim_sha:
                    comp_lbl = lbl
                    break

    # =========================================================================
    # CHECK 2 & CHECK 3: BUILD EXCLUSIVE PANELS + PARALLEL PER-SAMPLE AUDIT
    # =========================================================================
    # Erode padded BEDs (>=300 bp median) by 100 bp so shared/exclusive panels test physical bait cores.
    p_ivs = parsed_beds[primary_lbl]["intervals"]
    p_shrink = 100 if parsed_beds[primary_lbl]["median_merged_len_bp"] >= 300 else 0
    sh_pool: List[Tuple[str, int, int]] = []
    pr_pool: List[Tuple[str, int, int]] = []
    co_pool: List[Tuple[str, int, int]] = []

    if comp_lbl:
        # Subtract +/- buffer_bp padded opposite panels so flanking capture bleed never contaminates PR/CO signals.
        c_ivs = parsed_beds[comp_lbl]["intervals"]
        c_shrink = 100 if parsed_beds[comp_lbl]["median_merged_len_bp"] >= 300 else 0
        for ch in chroms:
            p_raw = p_ivs.get(ch, [])
            p_core = pad_intervals(p_raw, -p_shrink) if p_shrink else p_raw
            c_raw = c_ivs.get(ch, [])
            c_core = pad_intervals(c_raw, -c_shrink) if c_shrink else c_raw
            c_pad = pad_intervals(c_raw, args.buffer_bp)
            p_pad = pad_intervals(p_raw, args.buffer_bp)
            for s, e in intersect_intervals(p_core, c_core, min_len=100, max_len=500):
                sh_pool.append((ch, s, e))
            for s, e in subtract_intervals(p_core, c_pad, min_len=100, max_len=500):
                pr_pool.append((ch, s, e))
            for s, e in subtract_intervals(c_core, p_pad, min_len=100, max_len=500):
                co_pool.append((ch, s, e))
    else:
        # Single-BED audit mode: evaluate primary core targets directly without exclusive contrast panels.
        for ch in chroms:
            p_raw = p_ivs.get(ch, [])
            p_core = pad_intervals(p_raw, -p_shrink) if p_shrink else p_raw
            for s, e in p_core:
                if 100 <= (e - s) <= 500:
                    sh_pool.append((ch, s, e))

    # Evenly sample diagnostic panels and combine into one sorted temporary BED for single-pass bedcov.
    sh_sub = sample_evenly(sh_pool, args.panel_size)
    pr_sub = sample_evenly(pr_pool, args.panel_size)
    co_sub = sample_evenly(co_pool, args.panel_size)

    diag_bed_rows = sorted(
        [(ch, s, e, "SH") for ch, s, e in sh_sub]
        + [(ch, s, e, "PR") for ch, s, e in pr_sub]
        + [(ch, s, e, "CO") for ch, s, e in co_sub]
    )

    probe_window = pick_read_probe_window(sh_sub, chroms[0])
    orig_cram_dir = pathlib.Path(args.orig_cram_dir) if args.orig_cram_dir else None
    qc_tiers = load_qc_tiers(pathlib.Path(args.qc_features_dir) if args.qc_features_dir else None)

    # Materialise the combined SH/PR/CO panel BED on disk for worker threads to query concurrently.
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as tf:
        for ch, s, e, tag in diag_bed_rows:
            tf.write(f"{ch}\t{s}\t{e}\t{tag}\n")
        diag_bed_tmp = tf.name

    has_comp_panel = bool(pr_sub) and bool(co_sub)

    def eval_one_sample(item: Tuple[int, str, str]) -> dict:
        """Audit one sample's exclusive panel coverage, read structure, headers, and QC tier."""
        idx, sid, aln_path = item
        cov_rows = samtools_bedcov_single(samtools, diag_bed_tmp, aln_path, reference=args.reference)
        by_tag: Dict[str, List[float]] = {"SH": [], "PR": [], "CO": []}
        iv_depths: Dict[Tuple[str, int, int, str], float] = {}
        for ch, s, e, tag, dp in cov_rows:
            by_tag[tag].append(dp)
            iv_depths[(ch, s, e, tag)] = dp

        # Compute median depth and callable-base fraction (>=depth_threshold) per panel category.
        sh_vals, pr_vals, co_vals = by_tag["SH"], by_tag["PR"], by_tag["CO"]
        thr = float(args.depth_threshold)
        sh_med = statistics.median(sh_vals) if sh_vals else 0.0
        sh_pct = 100.0 * sum(x >= thr for x in sh_vals) / max(1, len(sh_vals))
        pr_med = statistics.median(pr_vals) if pr_vals else None
        pr_pct = (100.0 * sum(x >= thr for x in pr_vals) / len(pr_vals)) if pr_vals else None
        co_med = statistics.median(co_vals) if co_vals else None
        co_pct = (100.0 * sum(x >= thr for x in co_vals) / len(co_vals)) if co_vals else None

        pr_hist = depth_histogram(pr_vals) if pr_vals else None
        co_hist = depth_histogram(co_vals) if co_vals else None
        sh_hist = depth_histogram(sh_vals) if sh_vals else None

        # Assign empirical kit cluster and attach read-length/header provenance plus Stage 2 QC tier.
        cluster = classify_sample_kit(sh_pct, pr_pct, co_pct, pr_hist, co_hist, has_comp_panel)
        rinfo = inspect_sample_reads_and_headers(
            samtools, aln_path, probe_window, args.reference, orig_cram_dir, sid, args.redact_ids
        )
        qt, qom = qc_tiers.get(sid, (None, None))
        # Replace raw clinical/EGA IDs with sequential SAMPLE_NNN keys when POPIA redaction is active.
        anon_id = f"SAMPLE_{idx + 1:03d}"
        return {
            "index": idx,
            "sample_key": anon_id if args.redact_ids else sid,
            "aln_path": aln_path,
            "cluster": cluster,
            "shared_med_depth": round(sh_med, 2),
            "shared_pct_ge_thresh": round(sh_pct, 2),
            "primary_only_med_depth": round(pr_med, 2) if pr_med is not None else None,
            "primary_only_pct_ge_thresh": round(pr_pct, 2) if pr_pct is not None else None,
            "comparator_only_med_depth": round(co_med, 2) if co_med is not None else None,
            "comparator_only_pct_ge_thresh": round(co_pct, 2) if co_pct is not None else None,
            "histograms": {"SH": sh_hist, **({"PR": pr_hist} if pr_hist else {}), **({"CO": co_hist} if co_hist else {})},
            "iv_depths": iv_depths,
            "qc_tier": qt,
            "qc_omega": qom,
            **rinfo,
        }

    # Fan out samtools subprocess queries across worker threads and guarantee temp BED cleanup.
    try:
        with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.threads)) as ex:
            sample_results = list(ex.map(eval_one_sample, [(i, s, p) for i, (s, p) in enumerate(samples)]))
    finally:
        pathlib.Path(diag_bed_tmp).unlink(missing_ok=True)

    # Aggregate Check 2 telemetry across the cohort (flagging stripped/genericised @RG LB headers).
    rl_counts = collections.Counter(r["median_read_len_bp"] for r in sample_results)
    qpref_counts = collections.Counter(r["top_qname_prefix"] for r in sample_results)
    cur_lb_counts = collections.Counter(lb for r in sample_results for lb in r["current_rg_lbs"])
    orig_cn_counts = collections.Counter(r["orig_rg_cn"] for r in sample_results if r["orig_rg_cn"])
    orig_dates = sorted(r["orig_rg_dt"] for r in sample_results if r["orig_rg_dt"])
    headers_stripped = len(cur_lb_counts) == 1 and any(k.upper() in {"LIBA", "LIB1", "UNKNOWN", "DEFAULT"} for k in cur_lb_counts)

    # Aggregate Check 3 per empirical kit cluster (ordered largest cluster first).
    by_cluster: Dict[str, List[dict]] = collections.defaultdict(list)
    for r in sample_results:
        by_cluster[r["cluster"]].append(r)

    clusters_summary: Dict[str, dict] = {}
    for cl, rows in sorted(by_cluster.items(), key=lambda kv: -len(kv[1])):
        dts = sorted(r["orig_rg_dt"] for r in rows if r["orig_rg_dt"])
        pr_meds = [r["primary_only_med_depth"] for r in rows if r["primary_only_med_depth"] is not None]
        pr_pcts = [r["primary_only_pct_ge_thresh"] for r in rows if r["primary_only_pct_ge_thresh"] is not None]
        co_meds = [r["comparator_only_med_depth"] for r in rows if r["comparator_only_med_depth"] is not None]
        co_pcts = [r["comparator_only_pct_ge_thresh"] for r in rows if r["comparator_only_pct_ge_thresh"] is not None]
        # Select the median-depth sample within each cluster as its representative for Checks 4 and 5.
        rep = sorted(rows, key=lambda x: x["shared_med_depth"])[len(rows) // 2]
        clusters_summary[cl] = {
            "n_samples": len(rows),
            "pct_cohort": round(100.0 * len(rows) / len(sample_results), 2),
            "shared_med_depth": round(statistics.median(r["shared_med_depth"] for r in rows), 2),
            "shared_med_pct_ge_thresh": round(statistics.median(r["shared_pct_ge_thresh"] for r in rows), 2),
            "primary_only_med_depth": round(statistics.median(pr_meds), 2) if pr_meds else None,
            "primary_only_med_pct_ge_thresh": round(statistics.median(pr_pcts), 2) if pr_pcts else None,
            "comparator_only_med_depth": round(statistics.median(co_meds), 2) if co_meds else None,
            "comparator_only_med_pct_ge_thresh": round(statistics.median(co_pcts), 2) if co_pcts else None,
            "read_lengths": dict(collections.Counter(r["median_read_len_bp"] for r in rows)),
            "median_insert_bp": int(statistics.median(r["median_insert_bp"] for r in rows)),
            "orig_date_min": dts[0] if dts else None,
            "orig_date_max": dts[-1] if dts else None,
            "rep_sample_key": rep["sample_key"],
            "rep_histograms": rep["histograms"],
        }

    # Map each kit cluster to its median-depth representative sample for deep base-level checks.
    rep_by_cluster: Dict[str, dict] = {
        cl: sorted(rows, key=lambda x: x["shared_med_depth"])[len(rows) // 2]
        for cl, rows in sorted(by_cluster.items(), key=lambda kv: -len(kv[1]))
    }

    # =========================================================================
    # CHECK 4: PHYSICAL BAIT-EDGE DEPTH DECAY PROFILE
    # =========================================================================
    check4: dict = {"skipped_reason": None, "profiles": {}}
    wide_lbl = narrow_lbl = None
    if comp_lbl:
        # Identify wider vs narrower BED when their median merged target lengths differ by >=80 bp.
        if parsed_beds[primary_lbl]["median_merged_len_bp"] >= parsed_beds[comp_lbl]["median_merged_len_bp"] + 80:
            wide_lbl, narrow_lbl = primary_lbl, comp_lbl
        elif parsed_beds[comp_lbl]["median_merged_len_bp"] >= parsed_beds[primary_lbl]["median_merged_len_bp"] + 80:
            wide_lbl, narrow_lbl = comp_lbl, primary_lbl

    if wide_lbl and narrow_lbl:
        # Find up to 120 narrow targets strictly nested >=180 bp inside wide targets to measure physical decay.
        edge_windows: Dict[str, List[Tuple[str, int, int]]] = collections.defaultdict(list)
        w_map = parsed_beds[wide_lbl]["intervals"]
        n_map = parsed_beds[narrow_lbl]["intervals"]
        # Evaluate 4 stepped 50 bp downstream bins plus an outside-wide control window for each nested exon.
        for ch in chroms:
            wi, ni = w_map.get(ch, []), n_map.get(ch, [])
            j = 0
            for ns, ne in ni:
                if not (100 <= (ne - ns) <= 300):
                    continue
                while j < len(wi) and wi[j][1] < ns:
                    j += 1
                if j < len(wi) and wi[j][0] <= ns - 180 and wi[j][1] >= ne + 180:
                    edge_windows["0_inside_narrow"].append((ch, ns, ne))
                    edge_windows["1_narrow_+0_50bp"].append((ch, ne, ne + 50))
                    edge_windows["2_narrow_+50_100bp"].append((ch, ne + 50, ne + 100))
                    edge_windows["3_narrow_+100_150bp"].append((ch, ne + 100, ne + 150))
                    edge_windows["4_narrow_+150_200bp"].append((ch, ne + 150, ne + 200))
                    edge_windows["5_outside_wide_+50_100bp"].append((ch, wi[j][1] + 50, wi[j][1] + 100))
                if len(edge_windows["0_inside_narrow"]) >= 120:
                    break
            if len(edge_windows["0_inside_narrow"]) >= 120:
                break

        # Require >=15 nested loci so median depth decay profiles remain statistically stable.
        if len(edge_windows["0_inside_narrow"]) >= 15:
            check4["wide_bed"] = wide_lbl
            check4["narrow_bed"] = narrow_lbl
            check4["n_nested_exons"] = len(edge_windows["0_inside_narrow"])
            # Stage all 6 edge-decay window groups in a single temporary BED for fast bedcov execution.
            with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as tf:
                for wn in sorted(edge_windows):
                    for ch, s, e in edge_windows[wn]:
                        tf.write(f"{ch}\t{s}\t{e}\t{wn}\n")
                edge_tmp = tf.name
            try:
                # Normalise each 50 bp flanking bin against interior bait depth per representative cluster.
                for cl, rep in rep_by_cluster.items():
                    crows = samtools_bedcov_single(samtools, edge_tmp, rep["aln_path"], reference=args.reference)
                    wd = collections.defaultdict(list)
                    for _, _, _, wn, dp in crows:
                        wd[wn].append(dp)
                    # Clamp denominator at 0.1x to avoid division by zero on failed representative libraries.
                    base = max(0.1, statistics.median(wd["0_inside_narrow"]) if wd["0_inside_narrow"] else 0.1)
                    check4["profiles"][cl] = {
                        wn: {
                            "median_depth": round(statistics.median(wd[wn]), 2) if wd[wn] else 0.0,
                            "pct_of_interior": round(100.0 * (statistics.median(wd[wn]) if wd[wn] else 0.0) / base, 1),
                        }
                        for wn in sorted(edge_windows)
                    }
            finally:
                pathlib.Path(edge_tmp).unlink(missing_ok=True)
        else:
            check4["skipped_reason"] = f"Fewer than 15 nested intervals with >=180 bp flank between {narrow_lbl} and {wide_lbl}."
    else:
        check4["skipped_reason"] = "Requires two BEDs with distinct interval widths (>=80 bp median difference)."

    # =========================================================================
    # CHECK 5: UNBIASED BASE-BY-BASE EMPIRICAL FOOTPRINT + FUNCTIONAL CONTENT
    # =========================================================================
    # Parse and normalise the contiguous depth-slice coordinates used for genome-wide extrapolation.
    d_chr, d_lo, d_hi = parse_region(args.depth_region, want_chr=want_chr)
    slice_len = float(d_hi - d_lo)
    region_str = f"{d_chr}:{d_lo}-{d_hi}"

    # Build deduplicated raw plus +/-100 bp padded/eroded BED variants clipped to the evaluation slice.
    bed_variants: List[Tuple[str, List[Tuple[int, int]]]] = []
    seen_sha = set()
    for lbl in bed_labels:
        b = parsed_beds[lbl]
        if b["sha256"] in seen_sha:
            continue
        seen_sha.add(b["sha256"])
        raw_c = clip_intervals(b["intervals"].get(d_chr, []), d_lo, d_hi)
        bed_variants.append((f"{lbl} (raw, {b['merged_span_bp']/1e6:.1f}Mb)", raw_c))
        # Generate -100 bp eroded cores for wide padded BEDs or +100 bp padded spans for tight exon BEDs.
        if b["median_merged_len_bp"] >= 300:
            sh_c = clip_intervals(pad_intervals(b["intervals"].get(d_chr, []), -100), d_lo, d_hi)
            bed_variants.append((f"{lbl} (-100bp core)", sh_c))
        elif b["median_merged_len_bp"] <= 200:
            pd_c = clip_intervals(pad_intervals(b["intervals"].get(d_chr, []), 100), d_lo, d_hi)
            bed_variants.append((f"{lbl} (+100bp padded)", pd_c))

    # Measure empirical >=Nx footprint for each cluster representative and score every BED variant.
    check5_clusters: Dict[str, dict] = {}
    for cl, rep in rep_by_cluster.items():
        emp_ivs, emp_bp = empirical_depth_slice(samtools, rep["aln_path"], region_str, args.depth_threshold, args.reference)
        comps = []
        # Compute base-level Recall, Precision, and Jaccard similarity against every candidate BED variant.
        for vname, bivs in bed_variants:
            ov = overlap_bp(emp_ivs, bivs)
            bbp = sum(e - s for s, e in bivs)
            rec = 100.0 * ov / max(1, emp_bp)
            prec = 100.0 * ov / max(1, bbp)
            jac = ov / max(1, emp_bp + bbp - ov)
            comps.append({
                "variant": vname,
                "overlap_bp": ov,
                "bed_slice_bp": bbp,
                "recall_pct": round(rec, 2),
                "precision_pct": round(prec, 2),
                "jaccard": round(jac, 4),
            })
        # Extrapolate observed slice footprint linearly to whole-genome Mb scale.
        check5_clusters[cl] = {
            "rep_sample_key": rep["sample_key"],
            "empirical_span_bp": emp_bp,
            "extrapolated_genome_mb": round((emp_bp / 1e6) * (HUMAN_GENOME_BP / slice_len), 1),
            "bed_comparisons": comps,
        }

    # Quantify whether discordant PR/CO loci between top two clusters represent coding exons vs intronic/UTR flanks.
    discordant_func = None
    ordered_clusters = list(rep_by_cluster.keys())
    if exons_parsed and len(ordered_clusters) >= 2 and has_comp_panel:
        cl_maj, cl_min = ordered_clusters[0], ordered_clusters[1]
        maj_d, min_d = rep_by_cluster[cl_maj]["iv_depths"], rep_by_cluster[cl_min]["iv_depths"]
        thr = float(args.depth_threshold)
        groups_raw = {
            f"Primary-ONLY covered in {cl_min} only (dark in {cl_maj})": [],
            f"Primary-ONLY covered in both {cl_maj} and {cl_min}": [],
            f"Comparator-ONLY covered in {cl_maj} only (dark in {cl_min})": [],
            f"Comparator-ONLY covered in both {cl_maj} and {cl_min}": [],
        }
        # Partition exclusive PR/CO targets into cluster-specific vs shared-coverage subsets.
        for key in maj_d:
            ch, s, e, tag = key
            dmaj, dmin = maj_d[key], min_d.get(key, 0.0)
            if tag == "PR":
                if dmin >= thr and dmaj < 5.0:
                    groups_raw[f"Primary-ONLY covered in {cl_min} only (dark in {cl_maj})"].append((ch, s, e))
                elif dmin >= thr and dmaj >= thr:
                    groups_raw[f"Primary-ONLY covered in both {cl_maj} and {cl_min}"].append((ch, s, e))
            elif tag == "CO":
                if dmaj >= thr and dmin < 5.0:
                    groups_raw[f"Comparator-ONLY covered in {cl_maj} only (dark in {cl_min})"].append((ch, s, e))
                elif dmaj >= thr and dmin >= thr:
                    groups_raw[f"Comparator-ONLY covered in both {cl_maj} and {cl_min}"].append((ch, s, e))

        # Intersect each discordant group with coding exons to distinguish true capture loss from padding differences.
        ex_ivs = exons_parsed["intervals"]
        groups_out = {}
        for gname, loci in groups_raw.items():
            ov_n = sum(1 for ch, s, e in loci if overlap_bp([(s, e)], ex_ivs.get(ch, [])) > 0)
            groups_out[gname] = {
                "n_loci": len(loci),
                "n_overlap_exons": ov_n,
                "pct_overlap_exons": round(100.0 * ov_n / max(1, len(loci)), 1),
            }
        discordant_func = {
            "exons_bed": pathlib.Path(args.exons_bed).name,
            "groups": groups_out,
        }

    # =========================================================================
    # CHECK 6: TRIANGULATION & DETERMINISTIC VERDICT
    # =========================================================================
    # Cross-tabulate empirical kit clusters against Stage 2 Cohort QC tiers to check batch isolation.
    ct_qc = collections.Counter()
    for r in sample_results:
        if r["qc_tier"] is not None:
            ct_qc[(r["cluster"], str(r["qc_tier"]))] += 1
    qc_crosstab = [{"cluster": cl, "qc_tier": qt, "count": cnt} for (cl, qt), cnt in sorted(ct_qc.items())]

    # Derive deterministic verdict from significant (>=3% or >=2 samples) kit clusters and slice recall.
    n_tot = len(sample_results)
    significant_clusters = [cl for cl, st in clusters_summary.items() if st["n_samples"] >= max(2, int(0.03 * n_tot)) and cl != "LOW_COVERAGE_OR_OFF_TARGET"]
    maj_cl = ordered_clusters[0]
    maj_fp = check5_clusters[maj_cl]["bed_comparisons"]
    prim_fp = next((x for x in maj_fp if x["variant"].startswith(f"{primary_lbl} (raw,")), maj_fp[0])
    best_raw_fp = max((x for x in maj_fp if "(raw," in x["variant"]), key=lambda x: x["jaccard"])

    reasons: List[str] = []
    if len(significant_clusters) >= 2:
        # Two or more distinct capture-kit signatures detected across the cohort.
        status = "MIXED_KIT_COHORT"
        cl_str = ", ".join(f"{c}={clusters_summary[c]['n_samples']}/{n_tot}" for c in significant_clusters)
        headline = (
            f"Heterogeneous capture-kit cohort detected: {len(significant_clusters)} distinct kit clusters "
            f"({cl_str})."
        )
        reasons.append(
            f"Primary BED '{primary_lbl}' captures {prim_fp['recall_pct']:.1f}% of empirical >={args.depth_threshold}x bases "
            f"in the majority cluster '{maj_cl}' (Jaccard {prim_fp['jaccard']:.4f})."
        )
        for cl in significant_clusters[1:]:
            cl_prim = next((x for x in check5_clusters[cl]["bed_comparisons"] if x["variant"].startswith(f"{primary_lbl} (raw,")), None)
            if cl_prim:
                reasons.append(
                    f"Minority cluster '{cl}' (n={clusters_summary[cl]['n_samples']}) shows {cl_prim['recall_pct']:.1f}% recall "
                    f"(Jaccard {cl_prim['jaccard']:.4f}) against '{primary_lbl}'."
                )
        if qc_crosstab:
            reasons.append("Check Section 6 QC-tier cross-tabulation to verify whether Stage 2 Cohort QC isolated the minority capture-kit batch from Tier 1.")
    elif maj_cl == "PRIMARY_KIT_MATCH" and prim_fp["recall_pct"] >= 70.0:
        # Homogeneous cohort confirming strong physical agreement with the primary target BED.
        status = "MATCH"
        headline = f"Cohort is capture-kit homogeneous and matches primary BED '{primary_lbl}'."
        reasons.append(
            f"Primary BED '{primary_lbl}' captures {prim_fp['recall_pct']:.1f}% of empirical >={args.depth_threshold}x bases "
            f"(precision {prim_fp['precision_pct']:.1f}%, Jaccard {prim_fp['jaccard']:.4f})."
        )
    elif prim_fp["recall_pct"] < 50.0 or maj_cl in {"COMPARATOR_KIT_MATCH", "LOW_COVERAGE_OR_OFF_TARGET"}:
        # Severe empirical discordance: configured target BED does not represent the sequenced capture kit.
        status = "MISMATCH"
        headline = f"Primary BED '{primary_lbl}' does NOT match the empirical capture footprint of this cohort."
        reasons.append(
            f"Primary BED '{primary_lbl}' captures only {prim_fp['recall_pct']:.1f}% of empirical >={args.depth_threshold}x bases "
            f"(Jaccard {prim_fp['jaccard']:.4f}); best raw candidate is '{best_raw_fp['variant']}' (Jaccard {best_raw_fp['jaccard']:.4f})."
        )
    else:
        # Intermediate match typical of a related kit version or padding convention shift.
        status = "PARTIAL_VARIANT_MATCH"
        headline = f"Cohort is homogeneous ('{maj_cl}') and partially matches '{primary_lbl}' (likely related kit version or padding shift)."
        reasons.append(
            f"Primary BED '{primary_lbl}' captures {prim_fp['recall_pct']:.1f}% of empirical >={args.depth_threshold}x bases "
            f"(precision {prim_fp['precision_pct']:.1f}%, Jaccard {prim_fp['jaccard']:.4f})."
        )

    # Surface space-delimited BED format hazards explicitly in the verdict reasons.
    if any(b["space_delimited_warning"] for b in parsed_beds.values()):
        bad = [k for k, b in parsed_beds.items() if b["space_delimited_warning"]]
        reasons.append(f"Warning: candidate BED(s) {bad} are space-delimited (not valid tab-delimited BED for bcftools/bedtools/samtools).")

    # Assemble clean JSON report (strip heavy internal intervals & per-interval dicts; redact personal paths if --redact-ids).
    beds_json = {}
    for lbl, info in parsed_beds.items():
        clean = {k: v for k, v in info.items() if k != "intervals"}
        if args.redact_ids and "path" in clean:
            clean["path"] = pathlib.Path(clean["path"]).name
        beds_json[lbl] = clean
    report = {
        "metadata": {
            "version": __version__,
            "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
            "samtools": samtools,
            "n_samples_audited": len(sample_results),
            "n_samples_missing": missing_count,
            "primary_bed": primary_lbl,
            "comparator_bed": comp_lbl,
            "depth_threshold": args.depth_threshold,
            "buffer_bp": args.buffer_bp,
            "redact_ids": args.redact_ids,
            "bam_uses_chr_prefix": want_chr,
        },
        "verdict": {
            "status": status,
            "headline": headline,
            "reasons": reasons,
        },
        "check1_bed_geometry": {
            "beds": beds_json,
            "byte_identical_pairs": byte_identical_pairs,
            "pairwise_overlaps": pairwise_overlaps,
        },
        "check2_headers_and_reads": {
            "read_length_counts": dict(sorted(rl_counts.items())),
            "median_insert_bp": int(statistics.median(r["median_insert_bp"] for r in sample_results)),
            "top_qname_prefixes": qpref_counts.most_common(12),
            "current_rg_lbs": cur_lb_counts.most_common(10),
            "headers_appear_stripped": headers_stripped,
            "orig_cram_provenance": {
                "n_matched": sum(1 for r in sample_results if r["orig_rg_dt"] or r["orig_rg_cn"]),
                "cn_counts": dict(orig_cn_counts),
                "min_date": orig_dates[0] if orig_dates else None,
                "max_date": orig_dates[-1] if orig_dates else None,
            },
        },
        "check3_exclusive_panel_clustering": {
            "chroms": chroms,
            "buffer_bp": args.buffer_bp,
            "panel_counts": {"SH": len(sh_sub), "PR": len(pr_sub), "CO": len(co_sub)},
            "clusters": clusters_summary,
        },
        "check4_bait_edge_decay": check4,
        "check5_empirical_footprint": {
            "region": region_str,
            "per_cluster": check5_clusters,
            "discordant_functional_breakdown": discordant_func,
        },
        "check6_triangulation": {
            "qc_tier_crosstab": qc_crosstab,
        },
    }

    # Write machine-readable JSON audit ledger.
    json_path = outdir / "capture_kit_forensics.json"
    json_path.write_text(json.dumps(report, indent=2) + "\n")

    # Write per-sample forensic summary TSV (using anonymised sample_key when redaction is enabled).
    tsv_path = outdir / "capture_kit_per_sample.tsv"
    cols = [
        "sample_key",
        "cluster",
        "shared_med_depth",
        "shared_pct_ge_thresh",
        "primary_only_med_depth",
        "primary_only_pct_ge_thresh",
        "comparator_only_med_depth",
        "comparator_only_pct_ge_thresh",
        "median_read_len_bp",
        "median_insert_bp",
        "top_qname_prefix",
        "orig_rg_cn",
        "orig_rg_dt",
        "orig_rg_pu",
        "qc_tier",
        "qc_omega",
    ]
    with tsv_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in sample_results:
            w.writerow({c: ("" if r.get(c) is None else r.get(c)) for c in cols})

    # Write human-readable Markdown report for pre-flight review.
    md_path = outdir / "capture_kit_forensics_report.md"
    md_path.write_text(render_markdown_report(report))

    print(f"[audit_capture_kit_forensics] Verdict: {status} — {headline}")
    print(f"  JSON: {json_path}")
    print(f"  TSV : {tsv_path}")
    print(f"  MD  : {md_path}")

    # Optionally convert MIXED_KIT_COHORT / MISMATCH into non-zero exit codes for CI or Nextflow gates.
    if args.strict_exit:
        if status == "MIXED_KIT_COHORT":
            return 2
        if status == "MISMATCH":
            return 3
    return 0


if __name__ == "__main__":
    sys.exit(main())
