#!/usr/bin/env python3
"""
sweep_dragen_and_svaba_thresholds.py

Strictly read-only continuous quality-score threshold spectrum optimisation for:
  - DRAGEN Germline Enrichment CNV (v4.4.6): QUAL, BC (bin count), |log2(SM)|, LR
  - DRAGEN Germline Enrichment SV  (v4.4.6): QUAL, GQ, ALT_SUPPORT (PR_alt + SR_alt)
  - SvABA local SV assembly        (v1.2.0): QUAL, AD (alt depth), SR (split reads),
                                             DR (discordant reads), LO (log-odds), SL (scaled LO)

Evaluated on DDD-UK Control BED (N = 90 total; N = 43 baited truth carriers, P = 5,680 probes)
with:
  1. Exact target-probe contingency matrices (TP, FP, FN, TN, Recall, Precision, F2, MCC, FP)
     and 5-fold patient-grouped Out-of-Fold (OOF) threshold selection.
  2. Exact VCF 4.2 intrachromosomal BND orientation decoding (t[chr:p[ -> DEL, ]chr:p]t -> DUP)
     matching bin/refine_breakpoints.py.
  3. Stage 8 Breakpoint Refinement utility across thresholds (how many Stage 6 Truvari consensus
     CNVs and truth-overlapping CNVs receive PRECISE breakpoint refinement vs. total SV calls).
  4. Unified 8-caller master table merging these results with caller_threshold_spectrum_results.json.
"""
from __future__ import annotations

import bisect
import gzip
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

# Reuse shared probe-indexing, VCF parsing, and grouped-CV helpers from the 6-caller sweep script.
sys.path.insert(0, "/path/to/CNV-Caller-Combiner/benchmarks")
import sweep_caller_quality_thresholds as base_sw


# Read-only DDD-UK paths for DRAGEN batch outputs, SvABA calls, Stage 6 consensus CNVs, and truth BED.
# Point to the authoritative 100x Control DRAGEN batch output directory on /spaces.
DRAGEN_BATCH_DIR = Path(
    "/path/to/workspace/DECIPHERING_DD_DATA/DDD_UK_DATA/dragen-results/100x-run/control/"
    "dragen_germline_enrichment_v4-4-6_ddd-uk-batch-EXAMPLE_BATCH_UUID"
)
# Point to unfiltered raw SvABA breakend calls generated during Stage 3.
SVABA_DIR = Path(
    "/path/to/workspace/asymmetric-penalised-12-suites-90samples/control/high_prec_truvari/out_SVABA"
)
# Point to Stage 6 Truvari consensus CNVs used to measure Stage 8 breakpoint-refinement coverage.
STAGE6_TRUVARI_DIR = Path(
    "/path/to/workspace/asymmetric-penalised-12-suites-90samples/control/balanced_truvari/out_TRUVARI"
)
# Reference Sanger capture baits, GRCh38 truth CNVs, and EGAF->EGAN sample crosswalk.
PROBES_BED = Path("/path/to/references/ddd/data/resources/canoes/probes_sanger.bed")
TRUTH_BED = Path("/path/to/workspace/DECIPHERING_DD_DATA/DDD_UK_DATA/ddduk-truthset-cnvs/hg38-ddduk-ega-cnv-truthset.bed")
SAMPLE_MAP = Path("/path/to/workspace/DECIPHERING_DD_DATA/DDD_UK_DATA/DDDUK-MAP/EGAF-EGAN-ddduk.map")

# Permit soft quality-threshold filter flags so continuous sweeps inspect the full unfiltered spectrum.
DRAGEN_ALLOWED_FILTERS = {"PASS", ".", "cnvLength", "cnvQual", "cnvBinCount"}
DRAGEN_SV_ALLOWED_FILTERS = {"PASS", ".", "MaxDepth"}

# VCF 4.2 breakend orientation regexes mapping forward-right BND to DEL and left-facing BND to tandem DUP.
# BND_DUP_STRICT_RE enforces the leading closing bracket required for canonical tandem duplication mates.
BND_DEL_RE = re.compile(r"^[ACGTNnacgtn]+\[([^:\[\]]+):(\d+)\[$")
BND_DUP_RE = re.compile(r"^\]?([^:\[\]]+):(\d+)\][ACGTNnacgtn]+$")
BND_DUP_STRICT_RE = re.compile(r"^\]([^:\[\]]+):(\d+)\][ACGTNnacgtn]+$")


def filter_tokens_ok(flt: str, allowed: set[str]) -> bool:
    """Return True when every semicolon-separated FILTER token belongs to the allowed set."""
    # Fast-path single-token FILTER values such as PASS or '.'.
    if flt in allowed:
        return True
    # Split compound semicolon-delimited FILTER fields and verify every flag is permitted.
    toks = [t.strip() for t in flt.split(";") if t.strip()]
    return bool(toks) and all(t in allowed for t in toks)


def parse_dragen_cnv(vcf_path: Path) -> list[dict[str, Any]]:
    """Parse a per-sample DRAGEN CNV VCF into lightweight records with QUAL, BC, |log2(SM)|, and LR."""
    calls: list[dict[str, Any]] = []
    # Stream gzipped DRAGEN CNV records, skipping header rows and truncated lines.
    with gzip.open(vcf_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10:
                continue
            # Exclude hard-failed records while retaining soft-filtered calls for threshold sweeping.
            if not filter_tokens_ok(parts[6], DRAGEN_ALLOWED_FILTERS):
                continue
            # Normalise chromosome, position, quality, INFO, and sample FORMAT tags.
            chrom = base_sw.norm_chrom(parts[0])
            pos1 = int(parts[1])
            alt = parts[4]
            qual = base_sw.safe_float(parts[5])
            info = base_sw.parse_info(parts[7])
            fmt = base_sw.parse_fmt(parts[8], parts[9])
            # Restrict benchmarking strictly to copy-number deletions and duplications.
            pol = base_sw.extract_svtype(alt, info)
            if pol not in ("DEL", "DUP"):
                continue
            # Resolve interval end from INFO/END or fallback INFO/SVLEN and shift POS to 0-based start.
            end_s = info.get("END")
            if end_s and end_s.isdigit():
                end = int(end_s)
            else:
                svl = base_sw.safe_float(info.get("SVLEN", ""))
                end = pos1 + int(abs(svl)) if svl is not None else pos1
            start0 = max(0, pos1 - 1)
            # Guard against zero-length or inverted coordinate records.
            if end <= start0:
                end = start0 + 1
            # Extract DRAGEN bin count (BC), segment mean (SM), likelihood ratio (LR), and |log2(SM)|.
            bc = base_sw.safe_float(fmt.get("BC", "."))
            sm = base_sw.safe_float(fmt.get("SM", "."))
            lr = base_sw.safe_float(fmt.get("LR", "."))
            # Clamp SM >= 1e-6 so homozygous deletions (SM=0) produce a finite log2 copy-ratio shift.
            abs_log2_sm = abs(math.log2(max(sm, 1e-6))) if sm is not None else None
            calls.append({
                "chrom": chrom,
                "start0": start0,
                "end": end,
                "svlen": end - start0,
                "pol": pol,
                "QUAL": qual,
                "BC": bc,
                "ABS_LOG2_SM": abs_log2_sm,
                "LR": lr,
            })
    return calls


def decode_sv_record(
    chrom: str, pos1: int, alt: str, info: dict[str, str]
) -> tuple[str, int, int] | None:
    """Return (pol, start0, end) for DEL/DUP or intrachromosomal BND (lower-pos half only)."""
    svt = info.get("SVTYPE", "").upper()
    # Direct DEL/DUP symbolic or explicit SVTYPE records (ignoring <50 bp indels).
    if svt in ("DEL", "DUP") or "<DEL>" in alt or "<DUP>" in alt:
        pol = "DEL" if (svt == "DEL" or "<DEL>" in alt) else "DUP"
        end_s = info.get("END")
        if end_s and end_s.isdigit():
            end = int(end_s)
        else:
            svl = base_sw.safe_float(info.get("SVLEN", ""))
            end = pos1 + int(abs(svl)) if svl is not None else pos1
        start0 = max(0, pos1 - 1)
        # Filter out small indels below the canonical 50 bp structural-variant size floor.
        if end - start0 < 50:
            return None
        return (pol, start0, end)
    # Intrachromosomal VCF 4.2 BND records: keep only the lower-coordinate half to avoid double-counting.
    if svt == "BND":
        # Orientation t[chr:p[ encodes a deletion spanning [pos1, mpos] on the same chromosome.
        m_del = BND_DEL_RE.match(alt)
        if m_del:
            mchr, mpos = base_sw.norm_chrom(m_del.group(1)), int(m_del.group(2))
            if mchr == chrom and mpos > pos1 and (mpos - pos1) >= 50 and (mpos - pos1) <= 50_000_000:
                return ("DEL", max(0, pos1 - 1), mpos)
        # Orientation ]chr:p]t encodes a tandem duplication spanning [pos1, mpos] on the same chromosome.
        m_dup = BND_DUP_STRICT_RE.match(alt)
        if m_dup:
            mchr, mpos = base_sw.norm_chrom(m_dup.group(1)), int(m_dup.group(2))
            if mchr == chrom and mpos > pos1 and (mpos - pos1) >= 50 and (mpos - pos1) <= 50_000_000:
                return ("DUP", max(0, pos1 - 1), mpos)
    return None


def parse_dragen_sv(vcf_path: Path) -> list[dict[str, Any]]:
    """Parse a per-sample DRAGEN/Manta SV VCF into records with QUAL, GQ, and paired/split read support."""
    calls: list[dict[str, Any]] = []
    # Stream gzipped Manta/DRAGEN SV VCF lines and keep PASS/soft-filtered intrachromosomal DEL/DUP events.
    with gzip.open(vcf_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10:
                continue
            # Permit PASS, '.', and MaxDepth soft flags while dropping hard-failed SV artefacts.
            if not filter_tokens_ok(parts[6], DRAGEN_SV_ALLOWED_FILTERS):
                continue
            chrom = base_sw.norm_chrom(parts[0])
            pos1 = int(parts[1])
            alt = parts[4]
            qual = base_sw.safe_float(parts[5])
            info = base_sw.parse_info(parts[7])
            # Decode explicit DEL/DUP calls as well as intrachromosomal breakends.
            dec = decode_sv_record(chrom, pos1, alt, info)
            if dec is None:
                continue
            pol, start0, end = dec
            fmt = base_sw.parse_fmt(parts[8], parts[9])
            gq = base_sw.safe_float(fmt.get("GQ", "."))
            # Parse alternate-allele paired-read (PR) and split-read (SR) support counts.
            pr_alt = 0.0
            if "PR" in fmt and "," in fmt["PR"]:
                v = base_sw.safe_float(fmt["PR"].split(",")[1])
                pr_alt = v or 0.0
            sr_alt = 0.0
            if "SR" in fmt and "," in fmt["SR"]:
                v = base_sw.safe_float(fmt["SR"].split(",")[1])
                sr_alt = v or 0.0
            # Store combined PR+SR read support alongside QUAL and GQ for continuous threshold sweeps.
            calls.append({
                "chrom": chrom,
                "start0": start0,
                "end": end,
                "svlen": end - start0,
                "pol": pol,
                "QUAL": qual if qual is not None else 0.0,
                "GQ": gq if gq is not None else 0.0,
                "ALT_SUPPORT": pr_alt + sr_alt,
                "SR_ALT": sr_alt,
            })
    return calls


def parse_svaba(vcf_path: Path) -> list[dict[str, Any]]:
    """Parse a per-sample SvABA local-assembly SV VCF into records with QUAL, AD, SR, DR, LO, and SL."""
    calls: list[dict[str, Any]] = []
    # Stream gzipped SvABA breakend VCF lines and decode intrachromosomal DEL/DUP pairs.
    with gzip.open(vcf_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10:
                continue
            # Keep only PASS or unfiltered ('.') SvABA breakend calls.
            if parts[6] not in ("PASS", "."):
                continue
            chrom = base_sw.norm_chrom(parts[0])
            pos1 = int(parts[1])
            alt = parts[4]
            qual = base_sw.safe_float(parts[5])
            info = base_sw.parse_info(parts[7])
            # Skip interchromosomal translocations and sub-50 bp breakend artefacts.
            dec = decode_sv_record(chrom, pos1, alt, info)
            if dec is None:
                continue
            pol, start0, end = dec
            fmt = base_sw.parse_fmt(parts[8], parts[9])
            # Extract assembly evidence metrics used for quality-threshold sweeping.
            calls.append({
                "chrom": chrom,
                "start0": start0,
                "end": end,
                "svlen": end - start0,
                "pol": pol,
                "QUAL": qual if qual is not None else 0.0,
                "AD": base_sw.safe_float(fmt.get("AD", ".")) or 0.0,
                "SR": base_sw.safe_float(fmt.get("SR", ".")) or 0.0,
                "DR": base_sw.safe_float(fmt.get("DR", ".")) or 0.0,
                "LO": base_sw.safe_float(fmt.get("LO", ".")) or 0.0,
                "SL": base_sw.safe_float(fmt.get("SL", ".")) or 0.0,
                "EVDNC": info.get("EVDNC", ""),
            })
    return calls


def load_stage6_consensus_cnvs(smap: dict[str, str], eval_set: set[str]) -> dict[str, list[tuple[str, int, int, str]]]:
    """Load Stage 6 Truvari consensus CNVs per canonical sample ID for breakpoint-refinement utility sweep."""
    out: dict[str, list[tuple[str, int, int, str]]] = defaultdict(list)
    # Return cleanly when the Stage 6 Truvari directory is absent on this workstation.
    if not STAGE6_TRUVARI_DIR.is_dir():
        return out
    # Scan per-sample Truvari union VCFs (excluding collapsed/benchmark sidecars).
    for vp in sorted(STAGE6_TRUVARI_DIR.rglob("*.vcf.gz")):
        if "collapsed" in vp.name or "bench" in vp.name:
            continue
        # Extract the EGAF accession token from the filename and translate to canonical sample ID.
        m = re.search(r"(EGAF\d+)", vp.name)
        if not m:
            continue
        sid = smap.get(m.group(1), m.group(1))
        if sid not in eval_set:
            continue
        # Parse only the first matching VCF per sample so repeated runs do not duplicate CNVs.
        if out[sid]:
            continue
        # Extract 0-based half-open DEL/DUP consensus intervals for Stage 8 matching.
        with gzip.open(vp, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if not line or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 8:
                    continue
                info = base_sw.parse_info(parts[7])
                pol = base_sw.extract_svtype(parts[4], info)
                if pol not in ("DEL", "DUP"):
                    continue
                chrom = base_sw.norm_chrom(parts[0])
                st = max(0, int(parts[1]) - 1)
                en_s = info.get("END")
                en = int(en_s) if (en_s and en_s.isdigit()) else st + 1
                out[sid].append((chrom, st, en, pol))
    return out


def sv_matches_cnv(sv: dict[str, Any], cnv: tuple[str, int, int, str], min_ro: float = 0.50, max_bp_diff: int = 50000) -> bool:
    """Return True if an SV breakend matches a consensus CNV by >=50% reciprocal overlap or <=50 kb breakpoint proximity."""
    # Require identical chromosome and DEL/DUP polarity before evaluating coordinate geometry.
    c_chr, c_st, c_en, c_pol = cnv
    if sv["chrom"] != c_chr or sv["pol"] != c_pol:
        return False
    # Reject completely disjoint intervals immediately.
    ov = min(sv["end"], c_en) - max(sv["start0"], c_st)
    if ov <= 0:
        return False
    # Compute bilateral reciprocal overlap against both SV and consensus CNV lengths.
    sv_l = max(1, sv["end"] - sv["start0"])
    c_l = max(1, c_en - c_st)
    ro = min(ov / sv_l, ov / c_l)
    # Mirror refine_breakpoints.py matching criteria (RO >= 0.50 or both ends within max_bp_diff).
    if ro >= min_ro:
        return True
    if abs(sv["start0"] - c_st) <= max_bp_diff and abs(sv["end"] - c_en) <= max_bp_diff:
        return True
    return False


# Threshold grids and literature preset anchors for DRAGEN CNV, DRAGEN SV, and SvABA metrics.
SWEEP_SPECS: dict[str, dict[str, Any]] = {
    # DRAGEN CNV Phred quality score sweep anchored on max_sensitivity/balanced/high_precision presets.
    "DRAGEN-CNV:QUAL": {
        "source": "DRAGEN-CNV",
        "field": "QUAL",
        "metric": "QUAL (DRAGEN CNV Phred quality)",
        "grid": [0, 5, 10, 15, 20, 25, 30, 40, 50, 60, 75, 100, 125, 150, 175, 200],
        "presets": {"max_sensitivity": 20, "balanced": 30, "high_precision": 50},
    },
    # DRAGEN CNV target bin support count sweep.
    "DRAGEN-CNV:BC": {
        "source": "DRAGEN-CNV",
        "field": "BC",
        "metric": "BC (target bin count)",
        "grid": [1, 2, 3, 4, 5, 7, 10, 15, 20, 30, 50],
        "presets": {"max_sensitivity": 1, "balanced": 2, "high_precision": 3},
    },
    # DRAGEN CNV amplitude sweep using |log2(SM)| copy-ratio displacement.
    "DRAGEN-CNV:ABS_LOG2_SM": {
        "source": "DRAGEN-CNV",
        "field": "ABS_LOG2_SM",
        "metric": "|log2(SM)| (copy-ratio shift)",
        "grid": [0.0, 0.20, 0.30, 0.35, 0.40, 0.45, 0.50, 0.60, 0.70, 0.80, 1.00],
        "presets": {"diploid_half_step": 0.50},
    },
    # DRAGEN CNV segment likelihood-ratio sweep.
    "DRAGEN-CNV:LR": {
        "source": "DRAGEN-CNV",
        "field": "LR",
        "metric": "LR (DRAGEN likelihood ratio)",
        "grid": [0, 2, 5, 10, 15, 20, 30, 50, 75, 100, 150, 200, 500],
        "presets": {},
    },
    # DRAGEN/Manta SV quality sweep for breakpoint refinement benchmarking.
    "DRAGEN-SV:QUAL": {
        "source": "DRAGEN-SV",
        "field": "QUAL",
        "metric": "QUAL (Manta/DRAGEN SV quality)",
        "grid": [0, 10, 20, 30, 50, 75, 100, 150, 200, 300, 500, 750, 999],
        "presets": {"max_sensitivity": 20, "balanced": 30, "high_precision": 50},
    },
    # DRAGEN/Manta SV combined paired-read + split-read alternate support sweep.
    "DRAGEN-SV:ALT_SUPPORT": {
        "source": "DRAGEN-SV",
        "field": "ALT_SUPPORT",
        "metric": "PR_alt + SR_alt (supporting reads)",
        "grid": [1, 2, 3, 4, 5, 7, 10, 15, 20, 30, 50],
        "presets": {},
    },
    # SvABA assembly Phred quality sweep.
    "SvABA:QUAL": {
        "source": "SvABA",
        "field": "QUAL",
        "metric": "QUAL (SvABA assembly quality)",
        "grid": [0, 5, 10, 15, 20, 25, 30, 40, 50, 60, 75, 90, 99],
        "presets": {"max_sensitivity": 20, "balanced": 30, "high_precision": 50},
    },
    # SvABA total alternate-allele read depth (AD) sweep.
    "SvABA:AD": {
        "source": "SvABA",
        "field": "AD",
        "metric": "AD (total supporting reads)",
        "grid": [1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 30],
        "presets": {},
    },
    # SvABA split-read support (SR) sweep.
    "SvABA:SR": {
        "source": "SvABA",
        "field": "SR",
        "metric": "SR (split/spanning reads)",
        "grid": [0, 1, 2, 3, 4, 5, 7, 10, 15],
        "presets": {},
    },
    # SvABA log-odds (LO) real-vs-artefact evidence sweep.
    "SvABA:LO": {
        "source": "SvABA",
        "field": "LO",
        "metric": "LO (log-odds real vs artefact)",
        "grid": [0, 2, 4, 6, 8, 10, 15, 20, 30, 50],
        "presets": {},
    },
}


def main() -> None:
    """Run continuous threshold sweeps for DRAGEN CNV, DRAGEN SV, and SvABA and emit the unified 8-caller report."""
    # Load Sanger Control target probes and EGAF -> EGAN sample ID translation map.
    probes_by_chr, n_probes = base_sw.load_probes(PROBES_BED)
    smap = base_sw.load_sample_map(SAMPLE_MAP)

    # Discover all 90 DDD-UK DRAGEN CNV, DRAGEN SV, and SvABA raw VCFs
    dragen_cnv_vcfs: dict[str, Path] = {}
    dragen_sv_vcfs: dict[str, Path] = {}
    # Match each EGAF*.md DRAGEN sample directory to its paired CNV and SV VCF artefacts.
    for sdir in sorted(DRAGEN_BATCH_DIR.glob("EGAF*.md")):
        if not sdir.is_dir():
            continue
        egaf = sdir.name.replace(".md", "")
        sid = smap.get(egaf, egaf)
        cv = sdir / f"{egaf}.md.cnv.vcf.gz"
        sv = sdir / f"{egaf}.md.sv.vcf.gz"
        if cv.is_file():
            dragen_cnv_vcfs[sid] = cv
        if sv.is_file():
            dragen_sv_vcfs[sid] = sv

    # Index raw per-sample SvABA VCFs under the same canonical EGAN sample keys.
    svaba_vcfs: dict[str, Path] = {}
    for vp in sorted(SVABA_DIR.glob("*.raw.svaba.sv.vcf.gz")):
        egaf = vp.name.split(".raw.svaba.sv.vcf.gz")[0]
        sid = smap.get(egaf, egaf)
        svaba_vcfs[sid] = vp

    # Load baited truth CNVs and restrict evaluation to truth-carrying samples with deterministic 5-fold splits.
    all_s = set(dragen_cnv_vcfs) | set(dragen_sv_vcfs) | set(svaba_vcfs)
    truth_probes, truth_variants = base_sw.load_truth(TRUTH_BED, probes_by_chr, all_s)
    eval_samples = sorted(s for s in all_s if len(truth_probes[s]["DEL"]) + len(truth_probes[s]["DUP"]) > 0)
    eval_set = set(eval_samples)
    eval_tvs = [tv for tv in truth_variants if tv["sample"] in eval_set]
    # Compute total positive (P) and negative (N) probe-polarity cells and balanced 5-fold patient groups.
    total_P = sum(len(truth_probes[s]["DEL"]) + len(truth_probes[s]["DUP"]) for s in eval_samples)
    total_N = len(eval_samples) * n_probes * 2 - total_P
    truth_counts = {s: len(truth_probes[s]["DEL"]) + len(truth_probes[s]["DUP"]) for s in eval_samples}
    folds = base_sw.make_group_folds(eval_samples, truth_counts, {}, k=5)

    print(
        f"[*] DDD-UK DRAGEN & SvABA sweep: {len(dragen_cnv_vcfs)} DRAGEN-CNV, "
        f"{len(dragen_sv_vcfs)} DRAGEN-SV, {len(svaba_vcfs)} SvABA | "
        f"eval_samples={len(eval_samples)}, P={total_P:,}, baited_CNVs={len(eval_tvs)}"
    )

    # Load Stage 6 Truvari consensus CNVs to quantify SV breakpoint-refinement utility across thresholds.
    stage6_cnvs = load_stage6_consensus_cnvs(smap, eval_set)
    tot_s6 = sum(len(v) for v in stage6_cnvs.values())
    print(f"    Loaded Stage 6 consensus CNVs across {len(stage6_cnvs)} samples ({tot_s6:,} CNVs) for breakpoint refinement audit")

    # Parse all three raw VCF sources once and precompute overlapping target probe IDs per call.
    parsed: dict[str, dict[str, list[dict[str, Any]]]] = {
        "DRAGEN-CNV": {},
        "DRAGEN-SV": {},
        "SvABA": {},
    }
    for s in eval_samples:
        for src, vmap, fn in [
            ("DRAGEN-CNV", dragen_cnv_vcfs, parse_dragen_cnv),
            ("DRAGEN-SV", dragen_sv_vcfs, parse_dragen_sv),
            ("SvABA", svaba_vcfs, parse_svaba),
        ]:
            # Attach overlapping capture probe IDs while retaining unbaited SV breakends for refinement sweeps.
            vp = vmap.get(s)
            recs = fn(vp) if vp else []
            for r in recs:
                r["probes"] = base_sw.overlap_probes(probes_by_chr, r["chrom"], r["start0"], r["end"])
            parsed[src][s] = recs

    # Execute every configured continuous threshold sweep and 5-fold OOF threshold optimisation.
    results: dict[str, Any] = {}
    for skey, spec in SWEEP_SPECS.items():
        src = spec["source"]
        fld = spec["field"]
        grid = spec["grid"]
        is_sv = src in ("DRAGEN-SV", "SvABA")

        # Assign each (polarity, probe) its maximum supporting call score, split into sorted TP and FP arrays.
        tp_by_s: dict[str, list[float]] = {}
        fp_by_s: dict[str, list[float]] = {}
        samp_pmap: dict[str, dict[tuple[str, int], float]] = {}
        for s in eval_samples:
            pmap: dict[tuple[str, int], float] = {}
            for r in parsed[src][s]:
                sc = r.get(fld)
                if sc is None or not r["probes"]:
                    continue
                # Retain the strongest supporting call score whenever multiple calls overlap the same probe.
                pol = r["pol"]
                for pid in r["probes"]:
                    k = (pol, pid)
                    prev = pmap.get(k)
                    if prev is None or sc > prev:
                        pmap[k] = sc
            samp_pmap[s] = pmap
            # Partition called probe scores into sorted TP and FP vectors for O(log N) threshold sweeps.
            t_del, t_dup = truth_probes[s]["DEL"], truth_probes[s]["DUP"]
            tp_sc, fp_sc = [], []
            for (pol, pid), sc in pmap.items():
                if (pol == "DEL" and pid in t_del) or (pol == "DUP" and pid in t_dup):
                    tp_sc.append(sc)
                else:
                    fp_sc.append(sc)
            tp_sc.sort()
            fp_sc.sort()
            tp_by_s[s] = tp_sc
            fp_by_s[s] = fp_sc

        # Precompute the highest score covering each baited truth variant for fast bisect recall counting.
        tv_max: list[float] = []
        for tv in eval_tvs:
            pmap = samp_pmap[tv["sample"]]
            best = -1e18
            for pid in tv["probes"]:
                sc = pmap.get((tv["pol"], pid))
                if sc is not None and sc > best:
                    best = sc
            tv_max.append(best)
        tv_max.sort()

        # For SV callers, also precompute breakpoint-refinement score for every Stage 6 CNV & truth CNV
        s6_refine_max: list[float] = []
        tv_refine_max: list[float] = []
        if is_sv:
            for s in eval_samples:
                svs = parsed[src][s]
                # Find the highest-scoring SV breakend refining each Stage 6 consensus CNV in this sample.
                for cnv in stage6_cnvs.get(s, []):
                    best = -1e18
                    for r in svs:
                        sc = r.get(fld)
                        if sc is not None and sv_matches_cnv(r, cnv):
                            if sc > best:
                                best = sc
                    s6_refine_max.append(best)
                # Find the highest-scoring SV breakend refining each gold-standard baited truth CNV.
                for tv in eval_tvs:
                    if tv["sample"] != s:
                        continue
                    cnv = (tv["chrom"], tv["start"], tv["end"], tv["pol"])
                    best = -1e18
                    for r in svs:
                        sc = r.get(fld)
                        if sc is not None and sv_matches_cnv(r, cnv):
                            if sc > best:
                                best = sc
                    tv_refine_max.append(best)
            # Sort refinement threshold ceilings so bisect yields exact refined counts at every threshold.
            s6_refine_max.sort()
            tv_refine_max.sort()

        # Evaluate full-cohort metrics and per-sample TP/FP counts at every threshold on the sweep grid.
        curve: list[dict[str, Any]] = []
        per_s_tp: dict[float, dict[str, int]] = {}
        per_s_fp: dict[float, dict[str, int]] = {}
        for t in grid:
            tot_tp = tot_fp = 0
            stp, sfp = {}, {}
            # Count TP and FP probes passing threshold t across every evaluated truth carrier.
            for s in eval_samples:
                c_tp = len(tp_by_s[s]) - bisect.bisect_left(tp_by_s[s], t)
                c_fp = len(fp_by_s[s]) - bisect.bisect_left(fp_by_s[s], t)
                stp[s], sfp[s] = c_tp, c_fp
                tot_tp += c_tp
                tot_fp += c_fp
            per_s_tp[t], per_s_fp[t] = stp, sfp
            # Compute probe-level metrics, discrete truth variant recall, and call volume at threshold t.
            m = base_sw.compute_metrics(tot_tp, tot_fp, total_P - tot_tp, total_N - tot_fp)
            det_tv = len(tv_max) - bisect.bisect_left(tv_max, t)
            n_calls = sum(1 for s in eval_samples for r in parsed[src][s] if (sc := r.get(fld)) is not None and sc >= t)
            m["threshold"] = t
            m["detected_truth_variants"] = det_tv
            m["total_truth_variants"] = len(eval_tvs)
            m["variant_recall"] = round(det_tv / max(len(eval_tvs), 1), 4)
            m["calls_passing"] = n_calls
            # Append Stage 8 breakpoint-refinement utility counts exclusively for assembly/SV callers.
            if is_sv:
                m["stage6_cnvs_refined"] = len(s6_refine_max) - bisect.bisect_left(s6_refine_max, t)
                m["truth_cnvs_refined"] = len(tv_refine_max) - bisect.bisect_left(tv_refine_max, t)
            curve.append(m)

        # 5-fold patient-grouped OOF threshold optimisation (choose threshold on training folds, evaluate held-out fold).
        oof_tp_f2 = oof_fp_f2 = oof_tp_mcc = oof_fp_mcc = 0
        fts_f2, fts_mcc = [], []
        for test_fold in folds:
            # Select F2-optimal and MCC-optimal cutoffs strictly on the remaining four training folds.
            tr = [s for s in eval_samples if s not in test_fold]
            tr_P = sum(truth_counts[s] for s in tr)
            tr_N = len(tr) * n_probes * 2 - tr_P
            bt_f2, bv_f2 = grid[0], -1.0
            bt_mc, bv_mc = grid[0], -1.0
            for t in grid:
                ttp = sum(per_s_tp[t][s] for s in tr)
                tfp = sum(per_s_fp[t][s] for s in tr)
                tm = base_sw.compute_metrics(ttp, tfp, tr_P - ttp, tr_N - tfp)
                if tm["f2"] > bv_f2:
                    bv_f2, bt_f2 = tm["f2"], t
                if tm["mcc"] > bv_mc:
                    bv_mc, bt_mc = tm["mcc"], t
            fts_f2.append(bt_f2)
            fts_mcc.append(bt_mc)
            # Accumulate held-out test-fold TP/FP counts at the fold-selected thresholds.
            oof_tp_f2 += sum(per_s_tp[bt_f2][s] for s in test_fold)
            oof_fp_f2 += sum(per_s_fp[bt_f2][s] for s in test_fold)
            oof_tp_mcc += sum(per_s_tp[bt_mc][s] for s in test_fold)
            oof_fp_mcc += sum(per_s_fp[bt_mc][s] for s in test_fold)

        # Summarise presets, in-sample peaks, and out-of-fold optimal metrics for this metric sweep.
        by_t = {r["threshold"]: r for r in curve}
        presets = {k: by_t[v] for k, v in spec["presets"].items() if v in by_t}
        results[skey] = {
            "source": src,
            "metric": spec["metric"],
            "presets": presets,
            "in_sample_best_f2": max(curve, key=lambda r: (r["f2"], r["mcc"])),
            "in_sample_best_mcc": max(curve, key=lambda r: (r["mcc"], r["f2"])),
            "oof_5fold_f2_opt": {
                "fold_thresholds": fts_f2,
                "median_threshold": sorted(fts_f2)[2],
                "metrics": base_sw.compute_metrics(oof_tp_f2, oof_fp_f2, total_P - oof_tp_f2, total_N - oof_fp_f2),
            },
            "oof_5fold_mcc_opt": {
                "fold_thresholds": fts_mcc,
                "median_threshold": sorted(fts_mcc)[2],
                "metrics": base_sw.compute_metrics(oof_tp_mcc, oof_fp_mcc, total_P - oof_tp_mcc, total_N - oof_fp_mcc),
            },
            "curve": curve,
        }

    # Persist machine-readable DRAGEN/SvABA sweep curves to JSON.
    # Reuse the shared threshold_spectrum_audit directory alongside the six-caller JSON outputs.
    out_dir = Path("/path/to/CNV-Caller-Combiner/benchmarks/threshold_spectrum_audit")
    out_json = out_dir / "dragen_and_svaba_threshold_spectrum_results.json"
    out_json.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")

    # Build unified 8-caller master report combining 6 local CNV callers + DRAGEN-CNV + DRAGEN-SV + SvABA
    # Load the previously generated 6-caller DDD-UK results so all eight callers share one summary table.
    six_res = json.loads((out_dir / "caller_threshold_spectrum_results.json").read_text())
    lines = [
        "# Complete 8-Caller Quality Score Threshold Spectrum Report (DDD-UK Control BED, N = 43 Baited Carriers / 90 Exomes)",
        "",
        "Covers all **8 callers**: **CANOES**, **CLAMMS**, **CNVkit**, **ExomeDepth**, **GATK-gCNV**, **XHMM**, **DRAGEN Germline Enrichment (CNV & SV)**, and **SvABA** (5-fold patient-grouped Out-of-Fold threshold optimisation; `P = 5,680` truth probes across `43` baited aCGH CNVs).",
        "",
        "## 1. Unified 8-Caller Optimal Threshold Summary (DDD-UK)",
        "",
        "| Caller & Metric | `Balanced` Preset (Thr: Rec / Prec / $F_2$ / MCC / FP / Vars) | 5-Fold OOF $F_2$-Opt Med Thr | OOF $F_2$-Opt (Rec / Prec / $F_2$ / MCC / FP / Vars) | 5-Fold OOF MCC-Opt Med Thr | OOF MCC-Opt (Rec / Prec / $F_2$ / MCC) |",
        "| :--- | :--- | :---: | :--- | :---: | :--- |",
    ]

    def fmt_row(label: str, sd: dict[str, Any]) -> str:
        """Format a single caller-metric summary row comparing Balanced preset against OOF F2/MCC optima."""
        # Resolve whichever balanced preset alias exists for this caller metric.
        bal = sd["presets"].get("balanced") or sd["presets"].get("balanced_del") or sd["presets"].get("balanced_anchor") or sd["presets"].get("balanced_norm_anchor") or sd["presets"].get("diploid_half_step")
        if bal:
            bal_s = f"`{bal['threshold']}`: {bal['recall']:.4f} / {bal['precision']:.4f} / **{bal['f2']:.4f}** / {bal['mcc']:.4f} / {bal['fp']:,} / {bal['detected_truth_variants']}/43"
        else:
            bal_s = "—"
        # Extract pooled OOF F2 and MCC optima alongside discrete truth-variant recall at the median threshold.
        of2 = sd["oof_5fold_f2_opt"]
        m2 = of2["metrics"]
        omc = sd["oof_5fold_mcc_opt"]
        mm = omc["metrics"]
        med_r = next((r for r in sd["curve"] if r["threshold"] == of2["median_threshold"]), None)
        vs = f"{med_r['detected_truth_variants']}/43" if med_r else "—"
        return (
            f"| **{label}** | {bal_s} | `{of2['median_threshold']}` | "
            f"{m2['recall']:.4f} / {m2['precision']:.4f} / **{m2['f2']:.4f}** / {m2['mcc']:.4f} / {m2['fp']:,} / {vs} | "
            f"`{omc['median_threshold']}` | {mm['recall']:.4f} / {mm['precision']:.4f} / {mm['f2']:.4f} / **{mm['mcc']:.4f}** |"
        )

    # Append summary rows for the six local callers followed by DRAGEN CNV, DRAGEN SV, and SvABA.
    for k in [
        "CANOES:Q_SOME", "CLAMMS:Q_SOME", "CNVkit:PROBES", "CNVkit:ABS_LOG2",
        "ExomeDepth:BF", "GATK-gCNV:QS", "GATK-gCNV:QUAL_NORM", "XHMM:SQ",
    ]:
        lines.append(fmt_row(k, six_res["DDD-UK"]["sweeps"][k]))
    for k in [
        "DRAGEN-CNV:QUAL", "DRAGEN-CNV:BC", "DRAGEN-CNV:ABS_LOG2_SM", "DRAGEN-CNV:LR",
        "DRAGEN-SV:QUAL", "DRAGEN-SV:ALT_SUPPORT",
        "SvABA:QUAL", "SvABA:AD", "SvABA:SR", "SvABA:LO",
    ]:
        lines.append(fmt_row(k, results[k]))

    # Render full threshold-by-threshold spectra including SV breakpoint-refinement utility columns.
    lines.extend([
        "",
        "## 2. Detailed Spectra for DRAGEN-CNV, DRAGEN-SV, and SvABA (Including Stage 8 Breakpoint Refinement Utility)",
        "",
    ])
    for k in ["DRAGEN-CNV:QUAL", "DRAGEN-CNV:BC", "DRAGEN-CNV:ABS_LOG2_SM", "DRAGEN-SV:QUAL", "SvABA:QUAL", "SvABA:AD", "SvABA:LO"]:
        sd = results[k]
        is_sv = sd["source"] in ("DRAGEN-SV", "SvABA")
        lines.append(f"### `{k}` ({sd['metric']})")
        lines.append("")
        # Include Stage 6 and truth CNV breakpoint-refinement columns for SV callers; omit for read-depth CNV calls.
        if is_sv:
            lines.append("| Thr | Probe Rec | Probe Prec | $F_2$ | MCC | FP Probes | Vars/43 | Total SV Calls | Stage 6 CNVs Refined | Truth CNVs Refined |")
            lines.append("| ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: | ---: | :---: |")
            for r in sd["curve"]:
                lines.append(
                    f"| `{r['threshold']}` | {r['recall']:.4f} | {r['precision']:.4f} | {r['f2']:.4f} | {r['mcc']:.4f} | {r['fp']:,} | {r['detected_truth_variants']}/43 | {r['calls_passing']:,} | {r['stage6_cnvs_refined']} | {r['truth_cnvs_refined']}/43 |"
                )
        else:
            lines.append("| Thr | Probe Rec | Probe Prec | $F_2$ | MCC | FP Probes | Vars/43 | Total CNV Calls |")
            lines.append("| ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |")
            for r in sd["curve"]:
                lines.append(
                    f"| `{r['threshold']}` | {r['recall']:.4f} | {r['precision']:.4f} | {r['f2']:.4f} | {r['mcc']:.4f} | {r['fp']:,} | {r['detected_truth_variants']}/43 | {r['calls_passing']:,} |"
                )
        lines.append("")

    # Write the unified 8-caller Markdown report to disk and print artefact paths for log traceability.
    out_md = out_dir / "all_8_callers_threshold_spectrum_report.md"
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"[DONE] Wrote:\n  - {out_json}\n  - {out_md}")


# Run the benchmark only when invoked directly from the command line.
if __name__ == "__main__":
    main()
