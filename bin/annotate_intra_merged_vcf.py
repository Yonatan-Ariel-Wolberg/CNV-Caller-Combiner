#!/usr/bin/env python3
"""
annotate_intra_merged_vcf.py

Harmonizes and decorates an intra-sample merged CNV VCF (from SURVIVOR or Truvari).
Collapses any multi-caller columns into a single unified sample column named after
the patient/sample ID, and annotates:
  1. FORMAT/TOOLS: Names of callers supporting the CNV event in this sample.
  2. FORMAT/CONCORDANCE: Integer count of agreeing callers.
  3. FORMAT/QUAL_NORM: Maximum normalized quality score (0-1000 scale).
  4. FORMAT/QS_<CALLER>: Per-caller normalized quality scores.
  5. FORMAT/OQ_<CALLER>: Per-caller original raw quality scores (from FORMAT/OQ).
  6. FORMAT/OAS_<CALLER>: Per-caller original algorithm metric names (from FORMAT/OAS).
  7. FORMAT/CN: Resolved copy-number state (when reported by supporting callers).
  8. INFO/TOOLS & INFO/NUM_TOOLS: Summary caller names and count.
"""

import argparse
from collections import defaultdict
import gzip
import logging
import os
import re
import sys
import tempfile
import pysam

logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")

# Explicit 7-caller filename/token matching order (boundary-anchored to avoid sample-ID substring collisions)
_CALLER_FILENAME_PATTERNS = [
    ('EXOMEDEPTH', re.compile(r'(?:^|[^A-Za-z0-9])EXOME[-_]?DEPTH(?:$|[^A-Za-z0-9])', re.IGNORECASE)),
    ('GATK_GCNV',  re.compile(r'(?:^|[^A-Za-z0-9])(?:GATK[-_]?GCNV|GCNV|GATK)(?:$|[^A-Za-z0-9])', re.IGNORECASE)),
    ('CANOES',     re.compile(r'(?:^|[^A-Za-z0-9])CANOES(?:$|[^A-Za-z0-9])', re.IGNORECASE)),
    ('CLAMMS',     re.compile(r'(?:^|[^A-Za-z0-9])CLAMMS(?:$|[^A-Za-z0-9])', re.IGNORECASE)),
    ('XHMM',       re.compile(r'(?:^|[^A-Za-z0-9])XHMM(?:$|[^A-Za-z0-9])', re.IGNORECASE)),
    ('CNVKIT',     re.compile(r'(?:^|[^A-Za-z0-9])CNV[-_]?KIT(?:$|[^A-Za-z0-9])', re.IGNORECASE)),
    ('DRAGEN',     re.compile(r'(?:^|[^A-Za-z0-9])DRAGEN(?:$|[^A-Za-z0-9])', re.IGNORECASE)),
]

# Canonical caller display order for emitting per-caller QS_*/OQ_*/OAS_* FORMAT tags.
SUPPORTED_CALLERS = [
    'CANOES',
    'CLAMMS',
    'XHMM',
    'GATK_GCNV',
    'CNVKIT',
    'DRAGEN',
    'EXOMEDEPTH',
]

# Standard Stage 2 library-quality FILTER headers preserved across intra-sample merging.
_STANDARD_QC_FILTERS = [
    ("QC_CORRELATION_WARN", "Call identified in library with low autosomal depth correlation (r < 0.85)"),
    ("QC_HIGH_DUPLICATION", "Call identified in library with elevated PCR duplication rate (>20%)"),
    ("QC_LOW_DEPTH", "Call identified in library with suboptimal mean on-target read depth (<30x)"),
    ("QC_LOW_BREADTH", "Call identified in library with low target breadth of coverage at >=10x (<75%)"),
    ("QC_LOW_MAPPING", "Call identified in library with low high-quality read mapping rate (<95%)"),
]


# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
except Exception:
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        """Fallback suppressed-exception logger when lib.error_handling is unavailable."""
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        """Fallback entrypoint wrapper invoking fn directly when diagnostics are unavailable."""
        return fn() or 0
# ---------------------------------------------------------------------------


def parse_args():
    """Parse CLI arguments for decorating SURVIVOR or Truvari intra-sample merged VCFs."""
    # Register input/output paths, canonical sample ID, companion caller VCFs, and matching tolerance.
    parser = argparse.ArgumentParser(
        description="Decorate intra-merged VCF with FORMAT/TOOLS and per-caller quality subfields."
    )
    parser.add_argument("--input-vcf", required=True, help="Path to input intra-merged VCF (SURVIVOR or Truvari).")
    parser.add_argument("--output-vcf", required=True, help="Path to output decorated VCF (.vcf or .vcf.gz).")
    parser.add_argument("--sample-id", required=True, help="Target sample ID for the unified sample column.")
    parser.add_argument("--tool-vcfs", default="", help="Comma-separated list of caller=path or VCF paths.")
    parser.add_argument("--merger-mode", default="auto", choices=["auto", "survivor", "truvari"], help="Merger used.")
    parser.add_argument("--collapsed-vcf", default=None, help="Optional Truvari collapsed VCF (truvari collapse -c).")
    parser.add_argument(
        "--max-dist",
        type=int,
        default=1000,
        help="Maximum breakpoint matching tolerance (bp) for SURVIVOR partner lookup (default: 1000).",
    )
    return parser.parse_args()


def _normalize_chrom(chrom):
    """Strip any leading 'chr' prefix to match intervals across differently prefixed VCFs."""
    # Remove case-insensitive UCSC prefixes so GRCh38 and bare Ensembl contigs index uniformly.
    c = str(chrom).strip()
    return c[3:] if c.lower().startswith("chr") else c


def _infer_caller(text):
    """Match a text token or filename against boundary-anchored caller regexes."""
    # Scan boundary-anchored regexes in priority order so substrings like 'GATK' never misclassify.
    if not text:
        return None
    s = str(text)
    for caller, pat in _CALLER_FILENAME_PATTERNS:
        if pat.search(s):
            return caller
    return None


def _infer_callers(tool_val):
    """Extract all canonical caller names from a tuple/list or comma/semicolon-delimited TOOL/TOOLS value."""
    # Return empty list cleanly when INFO/TOOLS or FORMAT/TOOLS is absent.
    if tool_val is None:
        return []
    # Split either sequence elements or delimited strings into individual caller tokens.
    if isinstance(tool_val, (list, tuple)):
        raw_tokens = []
        for item in tool_val:
            raw_tokens.extend(re.split(r'[,;|]+', str(item)))
    else:
        raw_tokens = re.split(r'[,;|]+', str(tool_val))
    # Deduplicate resolved caller names while preserving first-seen order.
    callers = []
    seen = set()
    for tok in raw_tokens:
        c = _infer_caller(tok.strip())
        if c and c not in seen:
            seen.add(c)
            callers.append(c)
    return callers


def _normalize_svtype(rec):
    """Resolve canonical DEL/DUP/CNV polarity from ALT, INFO/SVTYPE, multiallelic GT, or signed SVLEN."""
    # Priority 1: Single symbolic ALT allele (<DEL> or <DUP>).
    alts = rec.alts or ()
    if len(alts) == 1:
        a = alts[0].upper()
        if "DEL" in a:
            return "DEL"
        if "DUP" in a:
            return "DUP"
    # Priority 2: Explicit INFO/SVTYPE tag.
    svt = safe_info_get(rec.info, "SVTYPE", "")
    if isinstance(svt, (list, tuple)):
        svt = svt[0] if svt else ""
    s = str(svt).upper()
    if "DEL" in s or "LOSS" in s:
        return "DEL"
    if "DUP" in s or "GAIN" in s:
        return "DUP"
    # Priority 3: For multi-allelic records, pick the ALT allele actually called by a sample GT.
    if len(alts) > 1:
        for samp in rec.samples.values():
            gt = samp.get("GT")
            if gt:
                called = next((g for g in gt if g is not None and g > 0), None)
                if called is not None and 1 <= called <= len(alts):
                    a = alts[called - 1].upper()
                    if "DEL" in a:
                        return "DEL"
                    if "DUP" in a:
                        return "DUP"
    # Priority 4: Infer polarity from the sign of INFO/SVLEN (negative = DEL, positive = DUP).
    svlen = safe_info_get(rec.info, "SVLEN")
    if svlen is not None:
        if isinstance(svlen, (list, tuple)):
            svlen = svlen[0] if svlen else None
        try:
            v = int(float(svlen))
            if v < 0:
                return "DEL"
            if v > 0:
                return "DUP"
        except (ValueError, TypeError):
            pass
    return s if s else "CNV"


def _resolve_rec_end(rec):
    """Resolve 1-based record END from INFO/END, SVLEN, or rec.stop (clamped >= pos + 1)."""
    # Prefer explicit INFO/END because htslib rec.stop can drift when REF is 'N' on symbolic CNVs.
    pos = rec.pos
    rec_end = rec.stop
    info_end = safe_info_get(rec.info, "END")
    if info_end is not None:
        try:
            rec_end = int(info_end)
        except (ValueError, TypeError):
            pass
    # Reconstruct END from POS + |SVLEN| when INFO/END is absent or degenerate.
    if rec_end <= pos:
        svlen_val = safe_info_get(rec.info, "SVLEN")
        if svlen_val is not None:
            if isinstance(svlen_val, (list, tuple)):
                svlen_val = svlen_val[0] if svlen_val else None
            try:
                rec_end = pos + abs(int(float(svlen_val)))
            except (ValueError, TypeError):
                pass
    # Guarantee a strictly positive interval length for downstream overlap matching.
    return max(pos + 1, int(rec_end))


def _extract_cn(rec, sample=None):
    """Extract integer copy number from FORMAT/CN, FORMAT/MLCN, INFO/CN, or INFO/MLCN."""
    # Prefer sample-level FORMAT copy-number annotations over site-level INFO fallbacks.
    if sample is not None:
        for tag in ("CN", "MLCN"):
            if tag in sample and sample[tag] is not None:
                val = sample[tag]
                if isinstance(val, (list, tuple)):
                    val = val[0] if val else None
                try:
                    return int(round(float(val)))
                except (ValueError, TypeError):
                    pass
    # Fall back to site-level INFO/CN or INFO/MLCN when sample FORMAT tags are absent.
    for tag in ("CN", "MLCN"):
        val = safe_info_get(rec.info, tag)
        if val is not None:
            if isinstance(val, (list, tuple)):
                val = val[0] if val else None
            try:
                return int(round(float(val)))
            except (ValueError, TypeError):
                pass
    return None


def _has_alt_gt(gt):
    """Return True if a pysam GT tuple contains at least one non-reference alternate allele."""
    # Treat missing or None GT tuples as non-carriers without raising.
    if not gt:
        return False
    return any(a is not None and a > 0 for a in gt)


def _derive_diploid_gt(svtype, cn_candidates, gt_candidates):
    """
    Derive biologically accurate diploid genotype (0/1 vs 1/1) from copy number
    (CN/MLCN) first, falling back to observed diploid genotypes without hardcoding (0, 1).
    """
    # Filter candidate copy numbers down to populated integer states.
    valid_cns = [c for c in cn_candidates if c is not None]
    if valid_cns:
        # Prefer consensus/first reported CN: CN=0 (hom DEL) or CN>=4 (hom DUP) -> 1/1.
        cn_val = valid_cns[0]
        if cn_val == 0 or (svtype == "DUP" and cn_val >= 4) or (svtype != "DEL" and cn_val >= 4):
            return (1, 1), cn_val
        if cn_val in (1, 3):
            return (0, 1), cn_val
        # If CN=2 on a sex chromosome DUP or ambiguous state, fall through to observed GT.
    # Honour any observed homozygous-alternate diploid GT reported by supporting callers.
    for gt in gt_candidates:
        if gt and len(gt) >= 2 and all(a is not None and a > 0 for a in gt[:2]):
            return (1, 1), (valid_cns[0] if valid_cns else None)
    # Default active calls without homozygous evidence to heterozygous diploid (0/1).
    return (0, 1), (valid_cns[0] if valid_cns else None)


def parse_tool_vcfs(tool_vcfs_arg):
    """Parse tool_vcfs argument into a dict of CALLER_NAME -> path."""
    # Return an empty map cleanly when partner VCF lookup is disabled.
    if not tool_vcfs_arg:
        return {}
    res = {}
    # Support both explicit 'CALLER=path' pairs and bare file paths with inferred caller names.
    tokens = [t.strip() for t in tool_vcfs_arg.split(",") if t.strip()]
    for token in tokens:
        if "=" in token:
            k, v = token.split("=", 1)
            # Harmonise GATK/GCNV shorthand keys to the canonical GATK_GCNV label.
            k_upper = k.strip().upper().replace("-", "_")
            if k_upper in ("GATK", "GCNV"):
                k_upper = "GATK_GCNV"
            res[k_upper] = v.strip()
        else:
            # Infer canonical caller tag from basename or full path when no key= prefix is given.
            v = token.strip()
            caller = _infer_caller(os.path.basename(v)) or _infer_caller(v)
            if caller:
                res[caller] = v
    return res


def caller_order_from_survivor_header(vcf_header):
    """Reconstruct SURVIVOR SUPP_VEC bit-to-caller ordering from ##SAMPLE header entries."""
    # Parse each ##SAMPLE=<ID=idx,File=path> line emitted by SURVIVOR merge.
    sample_entries = {}
    for rec in vcf_header.records:
        if str(rec).startswith('##SAMPLE='):
            raw = str(rec).strip()
            id_match = re.search(r'ID=(\d+)', raw)
            file_match = re.search(r'File=([^,>]+)', raw)
            if id_match and file_match:
                sample_entries[int(id_match.group(1))] = file_match.group(1)
    if not sample_entries:
        return []
    # Sort by SURVIVOR numeric sample slot so each bit position in SUPP_VEC maps accurately.
    order = []
    for idx in sorted(sample_entries):
        fpath = sample_entries[idx]
        name = _infer_caller(os.path.basename(fpath)) or _infer_caller(fpath) or f"TOOL_{idx}"
        order.append(name)
    return order


def callers_from_supp_vec(supp_vec, caller_order):
    """Decode a SURVIVOR binary SUPP_VEC string into the list of supporting caller names."""
    # Map every '1' bit in SUPP_VEC to its corresponding caller slot in caller_order.
    callers = []
    for i, bit in enumerate(str(supp_vec)):
        if bit == '1':
            c_name = caller_order[i] if i < len(caller_order) else f"TOOL_{i}"
            callers.append(c_name)
    return callers


def safe_info_get(info, key, default=None):
    """Safely get an INFO field from a pysam VariantRecord without throwing ValueError on undeclared headers."""
    # Guard pysam dictionary access so undeclared or malformed INFO tags fall back cleanly.
    try:
        if key in info:
            val = info[key]
            return val if val is not None else default
        return default
    except (KeyError, ValueError):
        return default


def _extract_id_keys(raw_id):
    """Normalise Truvari CollapseId / MatchId values to canonical string keys without tuple-splitting collisions."""
    # Guard missing or dot placeholders before parsing tuple vs scalar ID representations.
    if raw_id is None:
        return []
    if isinstance(raw_id, (tuple, list)):
        parts = [str(item).strip() for item in raw_id if item is not None and str(item).strip() not in ("", ".")]
        if not parts:
            return []
        # Truvari v4/v5 MatchId is a 2-element (chunk, idx) integer tuple -> join into single "chunk.idx" key.
        if len(parts) >= 2 and all(re.fullmatch(r"-?\d+", p) for p in parts):
            return [".".join(parts)]
        return parts
    s = str(raw_id).strip()
    return [s] if (s and s != ".") else []


def _is_gzip_file(filepath):
    """Detect gzipped VCF input via RFC 1952 magic bytes with extension fallback on I/O errors."""
    # Inspect the first two bytes for the RFC 1952 gzip header (0x1f 0x8b).
    try:
        with open(filepath, "rb") as fh:
            return fh.read(2) == b"\x1f\x8b"
    except OSError:
        return filepath.endswith(".gz")


def sanitize_and_clean_vcf(filepath):
    """
    Remove empty lines and sanitize malformed FORMAT/sample columns (e.g., SURVIVOR
    haploid genotype offset bug) into a fresh local temporary VCF file WITHOUT ever
    mutating the input file or Nextflow staged symlink in-place.

    Returns:
        Tuple[str, bool]: (path_to_clean_vcf, is_temporary_file)
    """
    # Return early without creating a temporary file if the path is empty or absent.
    if not filepath or not os.path.exists(filepath):
        return filepath, False

    # Open plain or gzipped VCF and stream sanitised lines into an isolated temporary file.
    opener = gzip.open if _is_gzip_file(filepath) else open
    fd, tmp_path = tempfile.mkstemp(prefix="sanitized_", suffix=".vcf")
    try:
        with opener(filepath, "rt", encoding="utf-8", errors="replace") as fin, \
             os.fdopen(fd, "w", encoding="utf-8") as fout:
            for raw_line in fin:
                # Drop blank lines that cause htslib/pysam VCF parser errors.
                line = raw_line.strip()
                if not line:
                    continue
                # Emit VCF meta and column headers verbatim with guaranteed trailing newline.
                if line.startswith("#"):
                    fout.write(raw_line if raw_line.endswith("\n") else raw_line + "\n")
                    continue
                fields = raw_line.rstrip("\r\n").split("\t")
                # Repair sample columns whose ':' subfield count disagrees with the FORMAT header.
                if len(fields) >= 10:
                    fmt_keys = fields[8].split(":")
                    n_keys = len(fmt_keys)
                    for s_idx in range(9, len(fields)):
                        s_vals = fields[s_idx].split(":")
                        if len(s_vals) != n_keys:
                            # Handle SURVIVOR bug where haploid GT ('1:99' or '2:99') is sliced to 3 chars.
                            if len(s_vals) == n_keys + 1 and s_vals[0] in ("0", "1", "2", ".") and s_vals[1].isdigit():
                                if s_vals[0] == ".":
                                    gt = "./."
                                elif s_vals[0] == "0":
                                    gt = "0/0"
                                else:
                                    gt = "0/1"
                                s_vals = [gt] + s_vals[2:]
                            elif len(s_vals) > n_keys:
                                # Truncate trailing overflow tokens so sample fields match FORMAT length.
                                s_vals = s_vals[:n_keys]
                            elif len(s_vals) < n_keys:
                                # Pad missing trailing subfields with VCF '.' placeholders.
                                s_vals = s_vals + ["."] * (n_keys - len(s_vals))
                            fields[s_idx] = ":".join(s_vals)
                    fout.write("\t".join(fields) + "\n")
                else:
                    fout.write(raw_line if raw_line.endswith("\n") else raw_line + "\n")
        return tmp_path, True
    except Exception:
        # Remove partially written temporary file before propagating unexpected stream errors.
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        raise


def build_matchid_caller_map(collapsed_vcf_path):
    """Map Truvari MatchId/CollapseId string keys in *_truvari_collapsed.vcf to supporting callers, scores & metadata."""
    # Return empty lookup structures cleanly when no Truvari collapsed sidecar VCF is provided.
    if not collapsed_vcf_path or not os.path.exists(collapsed_vcf_path):
        return {}, {}, {}
    matchid_map = defaultdict(set)
    matchid_scores = defaultdict(dict)
    matchid_meta = defaultdict(lambda: {"gts": [], "cns": [], "filters": set(), "omega": None, "qc_tier": None})
    # Open the collapsed VCF and inspect whether CollapseId and/or MatchId INFO tags are declared.
    vcf = pysam.VariantFile(collapsed_vcf_path)
    has_match = 'MatchId' in vcf.header.info
    has_collapse = 'CollapseId' in vcf.header.info
    # Exit cleanly if the collapsed VCF lacks both Truvari cluster-linking tags.
    if not has_match and not has_collapse:
        vcf.close()
        return {}, {}, {}
    for rec in vcf:
        # Prioritise CollapseId first (shared cluster ID in Truvari v5 --debug), matching main() lookup order;
        # fall back to MatchId only when CollapseId is absent (D2-01).
        raw_id = safe_info_get(rec.info, 'CollapseId') if has_collapse else None
        if raw_id is None and has_match:
            raw_id = safe_info_get(rec.info, 'MatchId')
        keys = _extract_id_keys(raw_id)
        if not keys:
            continue
        # Extract caller identity, normalised QUAL, raw OQ/OAS provenance, GT, CN, and QC metadata.
        tool_val = safe_info_get(rec.info, 'TOOL', safe_info_get(rec.info, 'TOOLS', ''))
        matched_callers = _infer_callers(tool_val)
        rec_qual = float(rec.qual) if rec.qual is not None else None
        rec_oq, rec_oas = None, None
        rec_omega, rec_qc_tier = None, None
        rec_gts, rec_cns = [], []
        rec_filters = {f for f in rec.filter.keys() if f not in ("PASS", ".")}

        # Scan sample columns on the collapsed partner record for GT, CN, OQ, OAS, OMEGA, and QC_TIER.
        for s_sample in rec.samples.values():
            gt = s_sample.get("GT")
            if _has_alt_gt(gt):
                rec_gts.append(gt)
            cn_val = _extract_cn(rec, s_sample)
            if cn_val is not None:
                rec_cns.append(cn_val)
            # Harvest original pre-normalisation caller score (OQ) and metric name (OAS).
            if "OQ" in s_sample and s_sample["OQ"] is not None:
                try:
                    rec_oq = float(s_sample["OQ"])
                except Exception:
                    pass
            if "OAS" in s_sample and s_sample["OAS"] is not None:
                rec_oas = str(s_sample["OAS"])
            # Preserve sample library integrity attenuation (OMEGA) and diagnostic QC tier.
            if "OMEGA" in s_sample and s_sample["OMEGA"] is not None:
                try:
                    rec_omega = float(s_sample["OMEGA"])
                except Exception:
                    pass
            if "QC_TIER" in s_sample and s_sample["QC_TIER"] is not None:
                try:
                    rec_qc_tier = int(s_sample["QC_TIER"])
                except Exception:
                    pass

        # Index all collapsed partner callers under each cluster key, keeping the highest QUAL per caller.
        for key in keys:
            meta = matchid_meta[key]
            meta["gts"].extend(rec_gts)
            meta["cns"].extend(rec_cns)
            meta["filters"].update(rec_filters)
            if rec_omega is not None and meta["omega"] is None:
                meta["omega"] = rec_omega
            if rec_qc_tier is not None and meta["qc_tier"] is None:
                meta["qc_tier"] = rec_qc_tier
            for matched_caller in matched_callers:
                matchid_map[key].add(matched_caller)
                prev = matchid_scores[key].get(matched_caller)
                if prev is None or (rec_qual is not None and (prev[0] is None or rec_qual > prev[0])):
                    matchid_scores[key][matched_caller] = (rec_qual, rec_oq, rec_oas)
    vcf.close()
    return matchid_map, matchid_scores, matchid_meta


def load_tool_vcf_index(tool_vcfs):
    """
    Sequentially pre-load per-caller VCF records into an in-memory per-(chrom, svtype)
    index so partner quality/metadata lookup works with ZERO .tbi index dependency.
    """
    # Store indexed variant records per caller alongside any custom FILTER headers discovered.
    tool_index = {}
    extra_filters = {}
    for c_name, c_path in tool_vcfs.items():
        # Skip missing caller paths cleanly when a subset of callers ran on this sample.
        if not os.path.exists(c_path):
            continue
        by_key = defaultdict(list)
        try:
            with pysam.VariantFile(c_path) as t_vcf:
                # Harvest caller-specific FILTER definitions so output headers remain VCF-valid.
                for f_name, f_rec in t_vcf.header.filters.items():
                    if f_name not in ("PASS", ".") and f_name not in extra_filters:
                        f_desc = getattr(f_rec, "description", None)
                        if not f_desc and hasattr(f_rec, "get"):
                            f_desc = f_rec.get("Description")
                        extra_filters[f_name] = str(f_desc).strip('"') if f_desc else f_name
                # Cache coordinate, polarity, quality, and QC attributes for every variant in this caller VCF.
                for m_rec in t_vcf:
                    chrom_norm = _normalize_chrom(m_rec.chrom)
                    pos = m_rec.pos
                    end = _resolve_rec_end(m_rec)
                    svtype = _normalize_svtype(m_rec)
                    qual = float(m_rec.qual) if m_rec.qual is not None else None
                    oq, oas, omega, qc_tier, cn_val, gt_val = None, None, None, None, None, None
                    # Harvest per-sample GT, CN, OQ, OAS, OMEGA, and QC_TIER from the caller VCF.
                    for s_sample in m_rec.samples.values():
                        gt = s_sample.get("GT")
                        if _has_alt_gt(gt):
                            gt_val = gt
                        if cn_val is None:
                            cn_val = _extract_cn(m_rec, s_sample)
                        # Extract original pre-normalisation score (OQ) and native metric name (OAS).
                        if "OQ" in s_sample and s_sample["OQ"] is not None:
                            try:
                                oq = float(s_sample["OQ"])
                            except Exception:
                                pass
                        if "OAS" in s_sample and s_sample["OAS"] is not None:
                            oas = str(s_sample["OAS"])
                        # Preserve sample-level QC attenuation (OMEGA) and diagnostic tier (QC_TIER).
                        if "OMEGA" in s_sample and s_sample["OMEGA"] is not None:
                            try:
                                omega = float(s_sample["OMEGA"])
                            except Exception:
                                pass
                        if "QC_TIER" in s_sample and s_sample["QC_TIER"] is not None:
                            try:
                                qc_tier = int(s_sample["QC_TIER"])
                            except Exception:
                                pass
                    # Fall back to site-level INFO/CN when sample-level FORMAT/CN is absent.
                    if cn_val is None:
                        cn_val = _extract_cn(m_rec, None)
                    rec_filters = [f for f in m_rec.filter.keys() if f not in ("PASS", ".")]
                    # Package extracted caller fields into a lightweight dictionary for fast interval ranking.
                    entry = {
                        "pos": pos,
                        "end": end,
                        "svtype": svtype,
                        "qual": qual,
                        "oq": oq,
                        "oas": oas,
                        "omega": omega,
                        "qc_tier": qc_tier,
                        "cn": cn_val,
                        "gt": gt_val,
                        "filters": rec_filters,
                    }
                    # Index under both typed (chrom, svtype) and wildcard (chrom, '*') for untyped queries.
                    by_key[(chrom_norm, svtype)].append(entry)
                    by_key[(chrom_norm, "*")].append(entry)
            tool_index[c_name] = by_key
        except Exception as e:
            logging.warning(f"Could not read tool VCF {c_path}: {e}")
    return tool_index, extra_filters


def find_best_tool_match(tool_index, c_name, chrom_norm, pos, end, svtype, max_dist=1000):
    """
    Match a merged CNV against a caller's in-memory interval index strictly by SVTYPE
    (when known), selecting the partner with highest bilateral reciprocal overlap and
    closest breakpoint proximity within max(max_dist, 1000) bp.
    """
    # Bail out immediately if this caller was not indexed for the current sample.
    by_key = tool_index.get(c_name)
    if not by_key:
        return None
    # Restrict search strictly to matching polarity whenever DEL/DUP is known.
    if svtype in ("DEL", "DUP"):
        candidates = by_key.get((chrom_norm, svtype), [])
    else:
        candidates = by_key.get((chrom_norm, "*"), [])
    if not candidates:
        return None

    # Enforce at least a 1 kb breakpoint proximity tolerance around the query interval.
    tol = max(1000, int(max_dist))
    q_len = max(1, end - pos)
    best = None
    best_rank = None
    # Rank candidates by: (has_overlap, bilateral_reciprocal_overlap, -total_breakpoint_delta).
    for cand in candidates:
        c_pos = cand["pos"]
        c_end = cand["end"]
        c_len = max(1, c_end - c_pos)
        ovl = max(0, min(end, c_end) - max(pos, c_pos))
        dist_start = abs(c_pos - pos)
        dist_end = abs(c_end - end)
        # Skip intervals that neither overlap nor lie within tolerance at both breakpoints.
        if ovl <= 0 and (dist_start > tol or dist_end > tol):
            continue
        ro = min(ovl / q_len, ovl / c_len) if ovl > 0 else 0.0
        # Require either meaningful overlap or breakpoint proximity within tolerance.
        if ro <= 0.0 and (dist_start > tol or dist_end > tol):
            continue
        # Compare composite tuple so overlapping, high-RO, closest-breakpoint matches win deterministically.
        rank = (1 if ovl > 0 else 0, round(ro, 6), -(dist_start + dist_end))
        if best_rank is None or rank > best_rank:
            best_rank = rank
            best = cand
    return best


def main():
    """Harmonise an intra-sample merged VCF into a single-sample decorated VCF with caller provenance."""
    args = parse_args()
    tool_vcfs = parse_tool_vcfs(args.tool_vcfs)

    temp_files = []
    try:
        # Sanitise SURVIVOR/Truvari inputs into isolated temp files so staged symlinks stay untouched.
        clean_input_vcf, is_tmp_in = sanitize_and_clean_vcf(args.input_vcf)
        if is_tmp_in:
            temp_files.append(clean_input_vcf)

        clean_collapsed_vcf = args.collapsed_vcf
        if args.collapsed_vcf:
            clean_collapsed_vcf, is_tmp_col = sanitize_and_clean_vcf(args.collapsed_vcf)
            if is_tmp_col:
                temp_files.append(clean_collapsed_vcf)

        in_vcf = pysam.VariantFile(clean_input_vcf)

        # Auto-detect SURVIVOR (SUPP_VEC) vs Truvari (MatchId/CollapseId) merger mode from header INFO.
        merger_mode = args.merger_mode
        if merger_mode == "auto":
            if "SUPP_VEC" in in_vcf.header.info:
                merger_mode = "survivor"
            elif "MatchId" in in_vcf.header.info or "CollapseId" in in_vcf.header.info:
                merger_mode = "truvari"
            else:
                merger_mode = "survivor"

        # Resolve caller bit ordering for SURVIVOR or cluster-partner maps for Truvari.
        caller_order = caller_order_from_survivor_header(in_vcf.header)
        if not caller_order:
            caller_order = list(tool_vcfs.keys())

        if merger_mode == "truvari":
            matchid_caller_map, matchid_score_map, matchid_meta_map = build_matchid_caller_map(clean_collapsed_vcf)
        else:
            matchid_caller_map, matchid_score_map, matchid_meta_map = {}, {}, {}

        # Sequentially pre-load per-caller VCFs into memory (zero .tbi dependency).
        tool_index, tool_filters = load_tool_vcf_index(tool_vcfs)

        # Build unified single-sample output header preserving contigs, ALTs, FILTERs, and INFO tags.
        new_header = pysam.VariantHeader()
        for c in in_vcf.header.contigs.values():
            if c.length is not None:
                new_header.contigs.add(c.name, c.length)
            else:
                new_header.contigs.add(c.name)

        # Copy ALT headers if present (pysam header.alts holds VariantHeaderRecord objects).
        added_alts = set()
        for alt_id, alt_rec in in_vcf.header.alts.items():
            if alt_id not in added_alts and alt_id not in new_header.alts:
                alt_desc = alt_rec.get("Description") if hasattr(alt_rec, "get") else getattr(alt_rec, "description", None)
                desc_clean = str(alt_desc).strip('"').replace('"', "'") if alt_desc else str(alt_id)
                new_header.add_meta("ALT", items=[("ID", str(alt_id)), ("Description", desc_clean)])
                added_alts.add(alt_id)

        # Preserve existing FILTER headers, upstream caller QC filters, and standard Stage 2 QC filters.
        for f_name, f_rec in in_vcf.header.filters.items():
            if f_name not in new_header.filters:
                f_desc = getattr(f_rec, "description", None)
                if not f_desc and hasattr(f_rec, "get"):
                    f_desc = f_rec.get("Description")
                new_header.filters.add(f_name, None, None, str(f_desc).strip('"') if f_desc else f_name)
        for f_name, f_desc in tool_filters.items():
            if f_name not in new_header.filters:
                new_header.filters.add(f_name, None, None, f_desc)
        for f_name, f_desc in _STANDARD_QC_FILTERS:
            if f_name not in new_header.filters:
                new_header.filters.add(f_name, None, None, f_desc)

        # Copy existing INFO headers except TOOLS/NUM_TOOLS, which are re-declared with canonical types below.
        for info in in_vcf.header.info.values():
            if info.name not in ["TOOLS", "NUM_TOOLS"]:
                new_header.info.add(info.name, info.number, info.type, info.description)

        # Ensure mandatory structural-variant INFO headers exist even on minimal caller inputs.
        if "END" not in new_header.info:
            new_header.info.add("END", 1, "Integer", "End position of the variant")
        if "SVTYPE" not in new_header.info:
            new_header.info.add("SVTYPE", 1, "String", "Type of structural variant")
        if "SVLEN" not in new_header.info:
            new_header.info.add("SVLEN", 1, "Integer", "Difference in length between REF and ALT alleles")

        # Declare unified caller-provenance summary INFO tags.
        new_header.info.add("TOOLS", ".", "String", "Names of callers supporting this CNV event in this sample")
        new_header.info.add("NUM_TOOLS", 1, "Integer", "Number of callers agreeing on this event in this sample")

        # Register unified per-sample consensus and per-caller provenance FORMAT tags.
        new_header.formats.add("GT", 1, "String", "Genotype")
        new_header.formats.add("CN", 1, "Integer", "Copy number state inferred from supporting callers")
        new_header.formats.add("TOOLS", ".", "String", "Names of callers supporting this CNV event in this sample")
        new_header.formats.add("CONCORDANCE", 1, "Integer", "Number of callers agreeing on this event in this sample")
        new_header.formats.add("QUAL_NORM", 1, "Float", "Maximum normalized quality score among supporting callers (0-1000 scale)")
        new_header.formats.add("MEAN_QUAL_NORM", 1, "Float", "Mean normalized quality score across supporting callers (0-1000 scale)")
        new_header.formats.add("BEST_TOOL", 1, "String", "Name of the strongest caller by normalized quality score")
        new_header.formats.add("BEST_TOOL_RAW_SCORE", 1, "Float", "Raw pre-normalized quality score of the strongest caller")
        new_header.formats.add("BEST_TOOL_METRIC", 1, "String", "Metric name of the strongest caller's raw score")
        new_header.formats.add("OMEGA", 1, "Float", "Sample Library Integrity Attenuation Factor")
        new_header.formats.add("QC_TIER", 1, "Integer", "Sample Library Diagnostic Quality Tier")

        # Declare per-caller normalised quality, raw score, and metric-name FORMAT subfields.
        for c_name in SUPPORTED_CALLERS:
            new_header.formats.add(f"QS_{c_name}", 1, "Float", f"{c_name} normalized quality score (0-1000)")
            new_header.formats.add(f"OQ_{c_name}", 1, "Float", f"{c_name} original raw quality score")
            new_header.formats.add(f"OAS_{c_name}", 1, "String", f"{c_name} original algorithm metric name")

        # Collapse multi-caller columns into a single canonical sample column named args.sample_id.
        new_header.samples.add(args.sample_id)

        # Stream every merged variant record, aggregate caller provenance, and emit unified records.
        records_to_write = []
        for rec in in_vcf:
            # Register any undeclared record contigs in the output header before copying fields.
            chrom = rec.chrom
            if chrom not in new_header.contigs:
                new_header.contigs.add(chrom)
            chrom_norm = _normalize_chrom(chrom)
            pos = rec.pos
            rec_end = _resolve_rec_end(rec)
            info = rec.info
            svtype = _normalize_svtype(rec)

            # Guard against uncalled ref-only (GT=0 / 0/0 / ./.) records in Truvari single-sample mode.
            if merger_mode == "truvari" and len(rec.samples) > 0:
                if not any(_has_alt_gt(s.get("GT")) for s in rec.samples.values()):
                    continue

            # 1. Resolve supporting callers from SUPP_VEC (SURVIVOR) or TOOL + CollapseId/MatchId (Truvari).
            supporting = []
            rep_caller = None
            link_keys = []
            if merger_mode == "survivor":
                supp_vec = str(safe_info_get(info, "SUPP_VEC", "1"))
                supporting = callers_from_supp_vec(supp_vec, caller_order)
            elif merger_mode == "truvari":
                # Identify the representative caller on the kept record, then join collapsed cluster mates.
                tool_val = safe_info_get(info, "TOOL", safe_info_get(info, "TOOLS", ""))
                rep_callers = _infer_callers(tool_val)
                rep_caller = rep_callers[0] if rep_callers else None
                supporting.extend(rep_callers)
                c_id = safe_info_get(info, "CollapseId", safe_info_get(info, "MatchId"))
                link_keys = _extract_id_keys(c_id)
                for lk in link_keys:
                    supporting.extend(sorted(matchid_caller_map.get(lk, ())))

            # Deduplicate supporting callers while preserving deterministic order.
            seen = set()
            dedup_callers = []
            for c in supporting:
                if c not in seen:
                    seen.add(c)
                    dedup_callers.append(c)
            # Fall back explicitly to UNKNOWN only when zero caller provenance tokens could be recovered.
            if not dedup_callers:
                dedup_callers = ["UNKNOWN"]

            # 2. Extract per-caller quality scores, genotypes, copy number & QC filters.
            qual_norm_vals = {}
            oq_vals = {}
            oas_vals = {}
            sample_omega = None
            sample_qc_tier = None
            gt_candidates = []
            cn_candidates = []
            preserved_filters = {f for f in rec.filter.keys() if f not in ("PASS", ".")}

            if merger_mode == "truvari":
                # Collect scores from the representative call first, then merge collapsed cluster partners.
                if rep_caller and rec.qual is not None:
                    qual_norm_vals[rep_caller] = float(rec.qual)
                # Inspect representative sample tags for GT, CN, OQ, OAS, OMEGA, and QC_TIER.
                for s_sample in rec.samples.values():
                    gt = s_sample.get("GT")
                    if _has_alt_gt(gt):
                        gt_candidates.append(gt)
                    cn_val = _extract_cn(rec, s_sample)
                    if cn_val is not None:
                        cn_candidates.append(cn_val)
                    # Record raw pre-normalisation score (OQ) and native metric name (OAS) for rep_caller.
                    if rep_caller and "OQ" in s_sample and s_sample["OQ"] is not None:
                        try:
                            oq_vals[rep_caller] = float(s_sample["OQ"])
                        except Exception:
                            pass
                    if rep_caller and "OAS" in s_sample and s_sample["OAS"] is not None:
                        oas_vals[rep_caller] = str(s_sample["OAS"])
                    # Capture sample-level QC attenuation (OMEGA) and tier (QC_TIER) when stamped.
                    if "OMEGA" in s_sample and s_sample["OMEGA"] is not None:
                        try:
                            sample_omega = float(s_sample["OMEGA"])
                        except Exception:
                            pass
                    if "QC_TIER" in s_sample and s_sample["QC_TIER"] is not None:
                        try:
                            sample_qc_tier = int(s_sample["QC_TIER"])
                        except Exception:
                            pass
                # Merge partner caller quality scores and QC metadata from Truvari collapsed records.
                for lk in link_keys:
                    for c_partner, (p_qual, p_oq, p_oas) in matchid_score_map.get(lk, {}).items():
                        if p_qual is not None and c_partner not in qual_norm_vals:
                            qual_norm_vals[c_partner] = p_qual
                        if p_oq is not None and c_partner not in oq_vals:
                            oq_vals[c_partner] = p_oq
                        if p_oas and c_partner not in oas_vals:
                            oas_vals[c_partner] = p_oas
                    # Propagate partner genotypes, copy numbers, QC flags, and sample penalties.
                    meta = matchid_meta_map.get(lk)
                    if meta:
                        gt_candidates.extend(meta["gts"])
                        cn_candidates.extend(meta["cns"])
                        preserved_filters.update(meta["filters"])
                        if sample_omega is None and meta["omega"] is not None:
                            sample_omega = meta["omega"]
                        if sample_qc_tier is None and meta["qc_tier"] is not None:
                            sample_qc_tier = meta["qc_tier"]
            else:
                # SURVIVOR input record sample columns may still hold GT/CN even when QUAL is stripped.
                for s_sample in rec.samples.values():
                    gt = s_sample.get("GT")
                    if _has_alt_gt(gt):
                        gt_candidates.append(gt)
                    cn_val = _extract_cn(rec, s_sample)
                    if cn_val is not None:
                        cn_candidates.append(cn_val)

            # In-memory index-free partner lookup across --tool-vcfs (SVTYPE + RO + proximity).
            for c_name in dedup_callers:
                if c_name in tool_index:
                    match = find_best_tool_match(
                        tool_index, c_name, chrom_norm, pos, rec_end, svtype, max_dist=args.max_dist
                    )
                    if match is not None:
                        # Backfill any per-caller scores, QC penalties, GT, CN, or filters absent from the merge.
                        if match["qual"] is not None and c_name not in qual_norm_vals:
                            qual_norm_vals[c_name] = match["qual"]
                        if match["oq"] is not None and c_name not in oq_vals:
                            oq_vals[c_name] = match["oq"]
                        if match["oas"] and c_name not in oas_vals:
                            oas_vals[c_name] = match["oas"]
                        if match["omega"] is not None and sample_omega is None:
                            sample_omega = match["omega"]
                        if match["qc_tier"] is not None and sample_qc_tier is None:
                            sample_qc_tier = match["qc_tier"]
                        if match["cn"] is not None:
                            cn_candidates.append(match["cn"])
                        if match["gt"] is not None:
                            gt_candidates.append(match["gt"])
                        preserved_filters.update(match["filters"])

            # Select strongest supporting caller by normalised score without fabricating missing scores.
            if qual_norm_vals:
                best_tool = max(qual_norm_vals.keys(), key=lambda k: qual_norm_vals[k])
                max_qual_norm = qual_norm_vals[best_tool]
                mean_qual_norm = sum(qual_norm_vals.values()) / len(qual_norm_vals)
                best_tool_raw = oq_vals.get(best_tool)
                best_tool_metric = oas_vals.get(best_tool, "")
            else:
                best_tool = dedup_callers[0] if dedup_callers else "UNKNOWN"
                # Never fabricate 100.0 when no quality score is available.
                max_qual_norm = float(rec.qual) if rec.qual is not None else None
                mean_qual_norm = max_qual_norm
                best_tool_raw = None
                best_tool_metric = ""

            # Derive biologically consistent diploid genotype (0/1 vs 1/1) from CN and caller GTs.
            resolved_gt, resolved_cn = _derive_diploid_gt(svtype, cn_candidates, gt_candidates)

            # 3. Create unified output record (set stop AFTER pos/ref/alts so htslib never resets END).
            new_rec = new_header.new_record()
            new_rec.chrom = chrom
            new_rec.pos = pos
            new_rec.id = rec.id
            new_rec.ref = rec.ref
            new_rec.alts = rec.alts
            new_rec.stop = rec_end
            new_rec.qual = round(max_qual_norm, 2) if max_qual_norm is not None else None

            # Preserve non-PASS QC_* and declared filters rather than unconditionally stamping PASS.
            added_filter = False
            for f_name in sorted(preserved_filters):
                if f_name in new_header.filters:
                    new_rec.filter.add(f_name)
                    added_filter = True
            if not added_filter:
                new_rec.filter.add("PASS")

            # Copy existing INFO fields EXCLUDING END (so recovered new_rec.stop is never overwritten!).
            for k, v in info.items():
                if k in new_header.info and k not in ["END", "TOOLS", "NUM_TOOLS"]:
                    try:
                        new_rec.info[k] = v
                    except Exception as _exc:
                        _cnv_log_suppressed("annotate_intra_merged_vcf.py:info_copy", _exc)

            # Ensure SVTYPE and signed SVLEN are consistent with recovered END (safe for Number=1 or Number=.).
            if svtype in ("DEL", "DUP"):
                svt_num = new_header.info["SVTYPE"].number
                new_rec.info["SVTYPE"] = svtype if svt_num == 1 else (svtype,)
                span = max(1, rec_end - pos)
                svlen_val = -span if svtype == "DEL" else span
                svlen_num = new_header.info["SVLEN"].number
                new_rec.info["SVLEN"] = svlen_val if svlen_num == 1 else (svlen_val,)

            # Stamp canonical site-level caller roster and concordance count onto INFO.
            new_rec.info["TOOLS"] = ",".join(dedup_callers)
            new_rec.info["NUM_TOOLS"] = len(dedup_callers)

            # Populate unified single-sample consensus FORMAT attributes and per-caller score breakdown.
            sample = new_rec.samples[args.sample_id]
            sample["GT"] = resolved_gt
            if resolved_cn is not None:
                sample["CN"] = int(resolved_cn)
            sample["TOOLS"] = ",".join(dedup_callers)
            sample["CONCORDANCE"] = len(dedup_callers)
            # Round continuous normalised scores cleanly while omitting missing quality metrics.
            if max_qual_norm is not None:
                sample["QUAL_NORM"] = round(max_qual_norm, 2)
            if mean_qual_norm is not None:
                sample["MEAN_QUAL_NORM"] = round(mean_qual_norm, 2)
            sample["BEST_TOOL"] = best_tool
            if best_tool_raw is not None:
                sample["BEST_TOOL_RAW_SCORE"] = round(float(best_tool_raw), 2)
            if best_tool_metric:
                sample["BEST_TOOL_METRIC"] = best_tool_metric
            if sample_omega is not None:
                sample["OMEGA"] = round(float(sample_omega), 3)
            if sample_qc_tier is not None:
                sample["QC_TIER"] = int(sample_qc_tier)

            # Write per-caller normalised quality, raw score, and metric provenance subfields.
            for c_name in SUPPORTED_CALLERS:
                if c_name in qual_norm_vals:
                    sample[f"QS_{c_name}"] = round(qual_norm_vals[c_name], 2)
                if c_name in oq_vals:
                    sample[f"OQ_{c_name}"] = round(oq_vals[c_name], 2)
                if c_name in oas_vals:
                    sample[f"OAS_{c_name}"] = oas_vals[c_name]

            records_to_write.append(new_rec)

        in_vcf.close()

        # Sort records by contig order defined in header, then start/stop coordinates for tabix indexing.
        contig_order = {name: i for i, name in enumerate(new_header.contigs)}
        records_to_write.sort(key=lambda r: (contig_order.get(r.chrom, 999999), r.pos, r.stop))

        # Write sorted records to plain VCF (staging via .tmp.vcf when .vcf.gz output is requested).
        tmp_out = args.output_vcf if not args.output_vcf.endswith(".gz") else args.output_vcf.replace(".gz", ".tmp.vcf")
        with pysam.VariantFile(tmp_out, "w", header=new_header) as out_vcf:
            for r in records_to_write:
                out_vcf.write(r)

        # Bgzip-compress and tabix-index when a .gz output path is requested, then drop the temp VCF.
        if args.output_vcf.endswith(".gz"):
            pysam.tabix_compress(tmp_out, args.output_vcf, force=True)
            pysam.tabix_index(args.output_vcf, preset="vcf", force=True)
            if os.path.exists(tmp_out):
                os.remove(tmp_out)

        logging.info(f"Wrote decorated intra-merged VCF with FORMAT/TOOLS to {args.output_vcf}")
    finally:
        # Remove all temporary sanitised input VCF copies regardless of exit path.
        for tf in temp_files:
            if tf and os.path.exists(tf):
                try:
                    os.remove(tf)
                except OSError:
                    pass


if __name__ == "__main__":
    __import__("sys").exit(_cnv_run_diag(main, "annotate_intra_merged_vcf.py"))
