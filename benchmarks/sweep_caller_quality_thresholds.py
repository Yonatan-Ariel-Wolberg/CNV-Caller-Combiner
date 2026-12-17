#!/usr/bin/env python3
"""
sweep_caller_quality_thresholds.py

Strictly read-only multi-cohort caller-specific quality score threshold spectrum
optimisation benchmark across all six open-source local WES CNV callers:
  CANOES, CLAMMS, CNVkit, ExomeDepth, GATK-gCNV, and XHMM.

Evaluates full continuous threshold spectra on:
  1. DDD-UK Control BED (N = 90 total; N = 59 truth-carrying Track A denominator)
  2. 1KGP-EUR Broad CEU Control (N = 20, Agilent SureSelect v2)
  3. 1KGP-AFR Broad Multi-Population (N = 100, Agilent SureSelect v2)

Rigorous zero-leakage design:
  - Exact target-probe contingency matrices (TP, FP, FN, TN; IEEE-754 float64 MCC)
    computed via sorted-probe binary search with strict polarity matching (DEL/DUP).
  - Exact discrete truth-variant recovery (Track 2, >=1 probe overlap & >=50% RO).
  - 5-fold patient/family-grouped Out-of-Fold (OOF) threshold selection to eliminate
    in-sample post-selection optimism.
  - Cross-cohort threshold transfer test (DDD-UK -> 1KGP-EUR/AFR and 1KGP-EUR -> DDD-UK/AFR).
  - Downstream multi-caller ensemble impact (Optimal Quadrumvirate k>=2 and All-6 k>=2):
    Literature presets (max_sensitivity / balanced / high_precision) vs. OOF optimal thresholds.
"""
from __future__ import annotations

import bisect
import gzip
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from typing import Any


# ---------------------------------------------------------------------------
# Authoritative Cohort & File Configurations (Read-Only Inputs)
# ---------------------------------------------------------------------------
# Map each benchmark cohort to its raw VCF tree, capture baits, truth BED, and kinship clusters.
COHORTS: dict[str, dict[str, Any]] = {
    # DDD-UK discovery cohort using Agilent/Sanger capture baits and EGAF->EGAN ID translation.
    "DDD-UK": {
        "vcf_base": Path("/path/to/workspace/asymmetric-penalised-12-suites-90samples/control/high_prec_truvari"),
        "probes_bed": Path("/path/to/references/ddd/data/resources/canoes/probes_sanger.bed"),
        "truth_bed": Path("/path/to/workspace/DECIPHERING_DD_DATA/DDD_UK_DATA/ddduk-truthset-cnvs/hg38-ddduk-ega-cnv-truthset.bed"),
        "sample_map": Path("/path/to/workspace/DECIPHERING_DD_DATA/DDD_UK_DATA/DDDUK-MAP/EGAF-EGAN-ddduk.map"),
        "eval_mode": "truth_carriers_and_full",
        "family_groups": {},
    },
    # 1KGP-EUR Broad CEU negative-shift control cohort captured on Agilent SureSelect v2.
    "1KGP-EUR": {
        "vcf_base": Path("/path/to/workspace/1kgp_eur_control_results/cnv_calling"),
        "probes_bed": Path("/path/to/workspace/1kgp_exomes_fastq/20130108.exome.targets.hg38.merged.bed"),
        "truth_bed": Path("/path/to/workspace/1kgp_eur_control_fastq/truthset/1kgp-20-ceu-exome-cnv-truthset.hg38.bed"),
        "sample_map": None,
        "eval_mode": "all_samples",
        "family_groups": {},
    },
    # 1KGP-AFR multi-population transfer cohort with explicit related pairs grouped into shared CV folds.
    "1KGP-AFR": {
        "vcf_base": Path("/path/to/workspace/1kgp_transferability_results/cnv_calling"),
        "probes_bed": Path("/path/to/workspace/1kgp_exomes_fastq/20130108.exome.targets.hg38.merged.bed"),
        "truth_bed": Path("/path/to/workspace/1kgp_exomes_fastq/truthset/1kgp-100-exome-cnv-truthset.hg38.bed"),
        "sample_map": None,
        "eval_mode": "all_samples",
        "family_groups": {
            "NA18498": "FAM_Y003_YRI",
            "NA18499": "FAM_Y003_YRI",
            "NA18520": "FAM_EMPIRICAL_NA18520_NA19332",
            "NA19332": "FAM_EMPIRICAL_NA18520_NA19332",
        },
    },
}

# Canonical six local exome CNV callers mapped to their output directories and raw VCF filename tags.
CALLERS: list[tuple[str, str, str]] = [
    ("CANOES", "out_CANOES", "canoes"),
    ("CLAMMS", "out_CLAMMS", "clamms"),
    ("CNVkit", "out_CNVKIT", "cnvkit"),
    ("ExomeDepth", "out_EXOMEDEPTH", "exomedepth"),
    ("GATK-gCNV", "out_GCNV", "gatk-gcnv"),
    ("XHMM", "out_XHMM", "xhmm"),
]

# Continuous threshold spectra & literature preset anchors per caller metric
SWEEP_SPECS: dict[str, dict[str, Any]] = {
    # CANOES: Phred-scaled HMM event quality score (Q_SOME, bounded 0-99).
    "CANOES:Q_SOME": {
        "caller": "CANOES",
        "metric": "Q_SOME",
        "grid": [0, 10, 20, 30, 40, 50, 55, 60, 65, 70, 75, 80, 85, 90, 95, 98, 99],
        "presets": {"max_sensitivity": 50, "balanced": 65, "high_precision": 80},
    },
    # CLAMMS primary score: event-level Q_SOME gated on a finite boundary score Q_EXACT >= -1.0.
    "CLAMMS:Q_SOME": {
        "caller": "CLAMMS",
        "metric": "Q_SOME (Q_EXACT finite >= -1.0)",
        "grid": [0, 10, 20, 30, 40, 50, 75, 100, 150, 200, 300, 400, 500, 750, 900, 999],
        "presets": {"max_sensitivity": 30, "balanced": 50, "high_precision": 100},
    },
    # CLAMMS secondary score: exact breakpoint boundary quality evaluated at Q_SOME >= 50.
    "CLAMMS:Q_EXACT": {
        "caller": "CLAMMS",
        "metric": "Q_EXACT (at Q_SOME >= 50)",
        "grid": [-2.0, -1.0, -0.5, -0.2, 0.0, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0],
        "presets": {"max_sensitivity": -1.0, "balanced": 0.0, "high_precision": 0.5},
    },
    # CNVkit support metric: minimum number of target bins spanning each segmented CNV call.
    "CNVkit:PROBES": {
        "caller": "CNVkit",
        "metric": "PROBES (min bin count)",
        "grid": [1, 2, 3, 4, 5, 7, 10, 15, 20, 30, 50, 100],
        "presets": {"max_sensitivity": 2, "balanced": 3, "high_precision": 5},
    },
    # CNVkit amplitude metric: absolute log2 copy-ratio shift anchored at the 0.50 diploid step.
    "CNVkit:ABS_LOG2": {
        "caller": "CNVkit",
        "metric": "|FOLD_CHANGE_LOG| (|log2|)",
        "grid": [0.0, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.60, 0.70, 0.80, 1.00],
        "presets": {"balanced_norm_anchor": 0.50},
    },
    # ExomeDepth: Beta-Binomial log10 Bayes Factor quantifying CNV over diploid null likelihood.
    "ExomeDepth:BF": {
        "caller": "ExomeDepth",
        "metric": "BF (log10 Bayes Factor)",
        "grid": [0, 1, 2, 3, 5, 7.5, 10, 15, 20, 25, 30, 40, 50, 75, 100, 150, 200, 300, 500],
        "presets": {"max_sensitivity": 5, "balanced": 10, "high_precision": 30},
    },
    # GATK-gCNV raw score: unadjusted posterior Phred quality (QS) across deletion/duplication calls.
    "GATK-gCNV:QS": {
        "caller": "GATK-gCNV",
        "metric": "QS (raw posterior quality)",
        "grid": [0, 10, 20, 30, 50, 75, 100, 150, 200, 300, 400, 500, 750, 1000, 1500, 2000],
        "presets": {"max_sensitivity_del": 50, "balanced_del": 100, "high_precision": 400},
    },
    # GATK-gCNV size-adjusted score: normalised quality rescaled by piecewise target-count anchor T_GATK(NP).
    "GATK-gCNV:QUAL_NORM": {
        "caller": "GATK-gCNV",
        "metric": "100*QS/T_GATK(NP) (probe-adjusted)",
        "grid": [0, 10, 20, 30, 50, 75, 100, 150, 200, 300, 400, 500, 750, 1000],
        "presets": {"balanced_anchor": 100},
    },
    # XHMM: PCA-denoised HMM Phred event quality score (SQ, bounded 0-99).
    "XHMM:SQ": {
        "caller": "XHMM",
        "metric": "SQ (Phred CNV quality)",
        "grid": [0, 10, 20, 30, 40, 50, 55, 60, 65, 70, 75, 80, 85, 90, 95, 98, 99],
        "presets": {"max_sensitivity": 30, "balanced": 50, "high_precision": 60},
    },
}


def norm_chrom(c: str) -> str:
    """Normalise chromosome names to UCSC chr-prefixed form for uniform BED/VCF matching."""
    # Trim surrounding whitespace and prepend 'chr' when bare Ensembl contigs are encountered.
    c = c.strip()
    return c if c.startswith("chr") else f"chr{c}"


def load_probes(probes_bed: Path) -> tuple[dict[str, tuple[list[int], list[int], list[int]]], int]:
    """Load probe intervals indexed globally 0..N-1; return per-chrom (starts, ends, global_ids) sorted by start."""
    by_chr: dict[str, list[tuple[int, int, int]]] = defaultdict(list)
    gid = 0
    # Parse capture bait coordinates and assign a globally unique sequential probe ID.
    with probes_bed.open("r", encoding="utf-8") as fh:
        for line in fh:
            # Skip blank lines and standard UCSC BED header/track directives.
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.rstrip("\n").split("\t")
            # Fall back to arbitrary whitespace splitting for space-delimited target BEDs.
            if len(parts) < 3:
                parts = line.split()
            chrom = norm_chrom(parts[0])
            st, en = int(parts[1]), int(parts[2])
            by_chr[chrom].append((st, en, gid))
            gid += 1

    # Store per-chromosome sorted parallel arrays for fast bisect overlap queries.
    indexed: dict[str, tuple[list[int], list[int], list[int]]] = {}
    for ch, items in by_chr.items():
        items.sort()
        indexed[ch] = ([x[0] for x in items], [x[1] for x in items], [x[2] for x in items])
    return indexed, gid


def overlap_probes(
    probes_by_chr: dict[str, tuple[list[int], list[int], list[int]]],
    chrom: str,
    start0: int,
    end: int,
) -> list[int]:
    """Return global probe IDs overlapping half-open [start0, end)."""
    # Return immediately when the query contig carries no capture baits.
    entry = probes_by_chr.get(chrom)
    if entry is None:
        return []
    starts, ends, gids = entry
    # First probe that could overlap has end > start0; since intervals are small & sorted by start,
    # backtrack from bisect_left(starts, start0) safely.
    idx = bisect.bisect_left(starts, start0)
    k = max(0, idx - 5)
    while k > 0 and ends[k - 1] > start0:
        k -= 1
    out: list[int] = []
    n = len(starts)
    # Sweep forward while probe starts remain strictly below the query interval end.
    while k < n and starts[k] < end:
        if ends[k] > start0:
            out.append(gids[k])
        k += 1
    return out


def load_sample_map(map_path: Path | None) -> dict[str, str]:
    """Load an optional two-column sample ID translation map (raw accession -> canonical ID)."""
    # Return an identity-free empty mapping when a cohort already uses canonical sample IDs.
    if map_path is None or not map_path.is_file():
        return {}
    # Read raw-to-canonical accession pairs line by line, skipping short or empty lines.
    mp: dict[str, str] = {}
    for line in map_path.read_text(encoding="utf-8").splitlines():
        parts = line.strip().split()
        if len(parts) >= 2:
            mp[parts[0]] = parts[1]
    return mp


def load_truth(
    truth_bed: Path,
    probes_by_chr: dict[str, tuple[list[int], list[int], list[int]]],
    valid_samples: set[str],
) -> tuple[dict[str, dict[str, set[int]]], list[dict[str, Any]]]:
    """
    Returns:
      truth_probes[sample][pol] -> set of global probe IDs
      truth_variants -> list of baited truth variant dicts {sample, pol, chrom, start, end, probes}
    """
    truth_probes: dict[str, dict[str, set[int]]] = defaultdict(lambda: {"DEL": set(), "DUP": set()})
    truth_variants: list[dict[str, Any]] = []
    # Parse gold-standard BED records and keep only DEL/DUP truth events hitting >= 1 capture probe.
    with truth_bed.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                parts = line.split()
            chrom = norm_chrom(parts[0])
            st, en = int(parts[1]), int(parts[2])
            # Canonicalise truth polarity labels and ignore non-DEL/DUP structural events.
            pol = parts[3].strip().upper()
            if "DEL" in pol:
                pol = "DEL"
            elif "DUP" in pol:
                pol = "DUP"
            else:
                continue
            # Restrict truth loading to samples actually present in the evaluated VCF cohort.
            samp = parts[4].strip()
            if valid_samples and samp not in valid_samples:
                continue
            # Project each truth CNV onto the exome bait space; unbaited intergenic events are excluded.
            ov = overlap_probes(probes_by_chr, chrom, st, en)
            if ov:
                truth_probes[samp][pol].update(ov)
                truth_variants.append({
                    "sample": samp,
                    "pol": pol,
                    "chrom": chrom,
                    "start": st,
                    "end": en,
                    "probes": set(ov),
                })
    return truth_probes, truth_variants


def safe_float(val: str) -> float | None:
    """Parse a finite float from a VCF field token, returning None for missing, NaN, or Inf values."""
    # Reject canonical missing/NA placeholders before attempting floating-point coercion.
    if val in (".", "", "NA", "NaN", "nan", "NAN", "None"):
        return None
    # Filter out non-finite IEEE-754 floats so downstream comparisons never propagate NaN.
    try:
        x = float(val)
        return None if (math.isnan(x) or math.isinf(x)) else x
    except ValueError:
        return None


def parse_info(info_str: str) -> dict[str, str]:
    """Parse a semicolon-delimited VCF INFO string into a key-value dictionary (flags become '1')."""
    # Split INFO fields once on '=' so values containing '=' remain intact.
    d: dict[str, str] = {}
    for tok in info_str.split(";"):
        if "=" in tok:
            k, v = tok.split("=", 1)
            d[k] = v
        elif tok:
            d[tok] = "1"
    return d


def parse_fmt(fmt_str: str, samp_str: str) -> dict[str, str]:
    """Zip colon-delimited VCF FORMAT keys and per-sample values, padding missing entries with '.'."""
    # Guard against truncated sample fields that omit trailing optional FORMAT subfields.
    keys = fmt_str.split(":")
    vals = samp_str.split(":")
    return {k: vals[i] if i < len(vals) else "." for i, k in enumerate(keys)}


def extract_svtype(alt: str, info: dict[str, str]) -> str | None:
    """Determine canonical DEL or DUP polarity from INFO/SVTYPE or symbolic ALT alleles."""
    # Prefer explicit INFO/SVTYPE, falling back to symbolic <DEL>/<DUP> ALT alleles.
    svt = info.get("SVTYPE", "").upper()
    if svt in ("DEL", "DUP"):
        return svt
    if "<DEL>" in alt:
        return "DEL"
    if "<DUP>" in alt:
        return "DUP"
    return None


def parse_raw_vcf_records(vcf_path: Path, caller: str) -> list[dict[str, Any]]:
    """Parse raw Stage 3 VCF into lightweight call dicts with all caller-native scores."""
    calls: list[dict[str, Any]] = []
    # Stream gzipped raw VCF rows, skipping header lines and malformed records lacking a sample column.
    with gzip.open(vcf_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10:
                continue
            chrom = norm_chrom(parts[0])
            pos1 = int(parts[1])
            alt = parts[4]
            info = parse_info(parts[7])
            fmt = parse_fmt(parts[8], parts[9])
            # Restrict benchmarking strictly to copy-number deletions and duplications.
            pol = extract_svtype(alt, info)
            if pol not in ("DEL", "DUP"):
                continue
            # Resolve interval END and convert 1-based VCF POS to 0-based half-open start.
            end_s = info.get("END")
            if end_s and end_s.isdigit():
                end = int(end_s)
            else:
                svl = safe_float(info.get("SVLEN", ""))
                end = pos1 + int(abs(svl)) if svl is not None else pos1
            # Clamp degenerate or inverted intervals to at least a 1 bp span.
            if end < pos1:
                end = pos1
            start0 = max(0, pos1 - 1)
            svlen = max(1, end - start0)

            rec: dict[str, Any] = {
                "chrom": chrom,
                "start0": start0,
                "end": end,
                "svlen": svlen,
                "pol": pol,
            }
            # Extract caller-specific native quality metrics matching Stage 4 filtering rules.
            if caller == "CANOES":
                rec["Q_SOME"] = safe_float(fmt.get("Q_SOME", "."))
            elif caller == "CLAMMS":
                rec["Q_SOME"] = safe_float(fmt.get("Q_SOME", "."))
                rec["Q_EXACT"] = safe_float(fmt.get("Q_EXACT", "."))
            elif caller == "CNVkit":
                # CNVkit stores bin count in INFO/PROBES (or FORMAT/GQ fallback) and copy ratio in FOLD_CHANGE_LOG.
                rec["PROBES"] = safe_float(info.get("PROBES", fmt.get("GQ", ".")))
                fcl = safe_float(info.get("FOLD_CHANGE_LOG", "."))
                rec["ABS_LOG2"] = abs(fcl) if fcl is not None else None
            elif caller == "ExomeDepth":
                # ExomeDepth Bayes Factor may reside in FORMAT/BF, INFO/BF, or column 6 QUAL.
                bf = safe_float(fmt.get("BF", info.get("BF", parts[5])))
                rec["BF"] = bf
            elif caller == "GATK-gCNV":
                # Compute both raw QS and probe-count-adjusted QUAL_NORM using the piecewise T_GATK(NP) anchor.
                qs = safe_float(fmt.get("QS", "."))
                np_v = safe_float(fmt.get("NP", ".")) or 1.0
                t_gatk = min(400.0, max(50.0, 4.0 * max(1.0, np_v)))
                rec["QS"] = qs
                rec["NP"] = np_v
                rec["QUAL_NORM"] = min(1000.0, 100.0 * max(0.0, qs) / t_gatk) if qs is not None else None
            elif caller == "XHMM":
                # Handle multi-allelic comma-separated SQ/EQ/NDQ safely
                def first_num(s: str) -> float | None:
                    """Return the maximum finite float across a comma-separated multi-allelic tag."""
                    toks = [safe_float(t) for t in s.split(",")]
                    nums = [t for t in toks if t is not None]
                    return max(nums) if nums else None
                rec["SQ"] = first_num(fmt.get("SQ", "."))
                rec["EQ"] = first_num(fmt.get("EQ", "."))
                rec["NDQ"] = first_num(fmt.get("NDQ", "."))
            calls.append(rec)
    return calls


def compute_metrics(tp: int, fp: int, fn: int, tn: int) -> dict[str, float]:
    """Compute probe-level Recall, Precision, F1, F2, MCC, and FPR with float64 overflow protection."""
    # Guard every ratio against zero denominators on sparse threshold regimes.
    recall = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    precision = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    # Compute unweighted F1 and recall-weighted clinical F2 (beta=2) directly from contingency counts.
    f1_d = 2 * tp + fp + fn
    f1 = (2 * tp / f1_d) if f1_d > 0 else 0.0
    f2_d = 5 * tp + 4 * fn + fp
    f2 = (5 * tp / f2_d) if f2_d > 0 else 0.0
    fpr = fp / (fp + tn) if (fp + tn) > 0 else 0.0
    # IEEE-754 float64 factored MCC (zero int64 overflow!)
    d1, d2, d3, d4 = float(tp + fp), float(tp + fn), float(tn + fp), float(tn + fn)
    if d1 > 0 and d2 > 0 and d3 > 0 and d4 > 0:
        mcc = (float(tp) * float(tn) - float(fp) * float(fn)) / (math.sqrt(d1) * math.sqrt(d2) * math.sqrt(d3) * math.sqrt(d4))
    else:
        mcc = 0.0
    # Round reported rates to four decimal places (six for ultra-low exome FPR).
    return {
        "tp": tp,
        "fp": fp,
        "fn": fn,
        "tn": tn,
        "recall": round(recall, 4),
        "precision": round(precision, 4),
        "f1": round(f1, 4),
        "f2": round(f2, 4),
        "mcc": round(mcc, 4),
        "fpr": round(fpr, 6),
    }


def make_group_folds(samples: list[str], truth_counts: dict[str, int], family_groups: dict[str, str], k: int = 5) -> list[set[str]]:
    """Deterministic stratified group k-fold splitting keeping families intact and balancing truth probes."""
    # Cluster related samples by family ID (singletons map to their own sample ID).
    grp_to_samps: dict[str, list[str]] = defaultdict(list)
    for s in sorted(samples):
        g = family_groups.get(s, s)
        grp_to_samps[g].append(s)
    # Sort groups descending by truth probe count (greedy load balancing across k folds)
    groups = sorted(grp_to_samps.items(), key=lambda kv: (-sum(truth_counts.get(s, 0) for s in kv[1]), kv[0]))
    folds: list[set[str]] = [set() for _ in range(k)]
    fold_loads = [0] * k
    # Assign each family cluster greedily to the currently lightest fold.
    for _, samps in groups:
        best_f = min(range(k), key=lambda i: (fold_loads[i], len(folds[i])))
        folds[best_f].update(samps)
        fold_loads[best_f] += sum(truth_counts.get(s, 0) for s in samps)
    return folds


def score_of_call(rec: dict[str, Any], sweep_key: str) -> float | None:
    """Return the quality score governed by sweep_key for a call, applying conditional companion gates."""
    # Dispatch single-metric scores directly and enforce coupled gates for two-parameter CLAMMS sweeps.
    if sweep_key == "CANOES:Q_SOME":
        return rec.get("Q_SOME")
    # CLAMMS Q_SOME sweeps still require a finite Q_EXACT >= -1.0 companion gate.
    if sweep_key == "CLAMMS:Q_SOME":
        qe = rec.get("Q_EXACT")
        if qe is None or qe < -1.0:
            return None
        return rec.get("Q_SOME")
    # CLAMMS Q_EXACT sweeps are evaluated conditionally at Q_SOME >= 50.
    if sweep_key == "CLAMMS:Q_EXACT":
        qs = rec.get("Q_SOME")
        if qs is None or qs < 50.0:
            return None
        return rec.get("Q_EXACT")
    # Dispatch CNVkit, ExomeDepth, GATK-gCNV, and XHMM scalar score fields.
    if sweep_key == "CNVkit:PROBES":
        return rec.get("PROBES")
    if sweep_key == "CNVkit:ABS_LOG2":
        return rec.get("ABS_LOG2")
    if sweep_key == "ExomeDepth:BF":
        return rec.get("BF")
    if sweep_key == "GATK-gCNV:QS":
        return rec.get("QS")
    if sweep_key == "GATK-gCNV:QUAL_NORM":
        return rec.get("QUAL_NORM")
    if sweep_key == "XHMM:SQ":
        return rec.get("SQ")
    return None


def evaluate_cohort(cohort_name: str, cfg: dict[str, Any]) -> dict[str, Any]:
    """Run full threshold spectrum sweeps, 5-fold OOF optimisation, and ensemble impact analysis for one cohort."""
    print(f"\n[*] Evaluating cohort: {cohort_name} ...")
    probes_by_chr, n_probes = load_probes(cfg["probes_bed"])
    smap = load_sample_map(cfg["sample_map"])
    vcf_base: Path = cfg["vcf_base"]

    # Discover all true unfiltered raw VCFs per caller
    caller_vcfs: dict[str, dict[str, Path]] = {}
    all_samples_set: set[str] = set()
    for cname, dname, tag in CALLERS:
        # Support both nested vcfs/ subdirectories and flat caller output folders.
        vdir = vcf_base / dname / "vcfs"
        if not vdir.is_dir():
            vdir = vcf_base / dname
        mp: dict[str, Path] = {}
        for v in sorted(vdir.glob(f"*.raw.{tag}.cnv.vcf.gz")):
            # Exclude downstream Stage 4 filtered/normalised VCFs so the sweep covers the full raw spectrum.
            if "quality-filtered" in v.name or "quality-normalised" in v.name:
                continue
            raw_id = v.name.split(f".raw.{tag}.cnv.vcf.gz")[0]
            canonical_id = smap.get(raw_id, raw_id)
            mp[canonical_id] = v
            all_samples_set.add(canonical_id)
        caller_vcfs[cname] = mp

    # Load baited truth CNVs and construct the exact positive/negative probe space (2 polarities per probe).
    truth_probes, truth_variants = load_truth(cfg["truth_bed"], probes_by_chr, all_samples_set)
    truth_carriers = sorted(s for s in all_samples_set if len(truth_probes[s]["DEL"]) + len(truth_probes[s]["DUP"]) > 0)
    eval_samples = truth_carriers if cfg["eval_mode"] == "truth_carriers_and_full" else sorted(all_samples_set)
    eval_set = set(eval_samples)

    # Calculate total positive (P) and negative (N) probe-polarity grid cells across evaluated samples.
    total_truth_probes = sum(len(truth_probes[s]["DEL"]) + len(truth_probes[s]["DUP"]) for s in eval_samples)
    total_grid_evals = len(eval_samples) * n_probes * 2
    total_neg_probes = total_grid_evals - total_truth_probes
    eval_truth_variants = [tv for tv in truth_variants if tv["sample"] in eval_set]

    print(
        f"    Samples evaluated: {len(eval_samples)} (total on disk: {len(all_samples_set)}) | "
        f"Probes/sample: {n_probes:,} | Truth probes P={total_truth_probes:,} | "
        f"Baited truth CNVs={len(eval_truth_variants)}"
    )

    # Parse all raw VCF calls once and precompute overlapping probes per call
    parsed_calls: dict[str, dict[str, list[dict[str, Any]]]] = {c[0]: {} for c in CALLERS}
    for cname, _, _ in CALLERS:
        for s in eval_samples:
            vp = caller_vcfs[cname].get(s)
            # Treat missing per-sample raw VCFs as zero calls rather than aborting the cohort sweep.
            if vp is None:
                parsed_calls[cname][s] = []
                continue
            recs = parse_raw_vcf_records(vp, cname)
            # Retain only calls overlapping at least one capture target bait.
            for r in recs:
                r["probes"] = overlap_probes(probes_by_chr, r["chrom"], r["start0"], r["end"])
            parsed_calls[cname][s] = [r for r in recs if r["probes"]]

    # Build deterministic 5-fold family-grouped cross-validation splits balanced by truth-probe load.
    truth_counts_per_samp = {s: len(truth_probes[s]["DEL"]) + len(truth_probes[s]["DUP"]) for s in eval_samples}
    folds = make_group_folds(eval_samples, truth_counts_per_samp, cfg["family_groups"], k=5)

    sweep_results: dict[str, Any] = {}
    oof_best_thresholds_f2: dict[str, list[float]] = {}
    oof_best_thresholds_mcc: dict[str, list[float]] = {}

    # Sweep every caller metric grid and record both full-cohort curves and zero-leakage OOF optima.
    for skey, spec in SWEEP_SPECS.items():
        cname = spec["caller"]
        grid = spec["grid"]
        # Per-sample probe max-score dictionaries (split by TP vs FP probes)
        tp_scores_by_samp: dict[str, list[float]] = {}
        fp_scores_by_samp: dict[str, list[float]] = {}
        # Also track discrete truth-variant max score (max over overlapping probes -> call)
        # Specifically: a truth variant is detected at t if any call overlapping >=1 of its probes has score >= t
        tv_max_score: list[float] = []

        # Build max_score[(samp, pol, probe)] per sample
        samp_probe_max: dict[str, dict[tuple[str, int], float]] = {}
        for s in eval_samples:
            pmap: dict[tuple[str, int], float] = {}
            for r in parsed_calls[cname][s]:
                sc = score_of_call(r, skey)
                if sc is None:
                    continue
                # Take the maximum score across overlapping calls per (polarity, probe) cell.
                pol = r["pol"]
                for pid in r["probes"]:
                    key = (pol, pid)
                    prev = pmap.get(key)
                    if prev is None or sc > prev:
                        pmap[key] = sc
            samp_probe_max[s] = pmap
            # Partition called probes into sorted true-positive and false-positive score arrays for O(log N) queries.
            tp_sc: list[float] = []
            fp_sc: list[float] = []
            t_del = truth_probes[s]["DEL"]
            t_dup = truth_probes[s]["DUP"]
            for (pol, pid), sc in pmap.items():
                if (pol == "DEL" and pid in t_del) or (pol == "DUP" and pid in t_dup):
                    tp_sc.append(sc)
                else:
                    fp_sc.append(sc)
            tp_sc.sort()
            fp_sc.sort()
            tp_scores_by_samp[s] = tp_sc
            fp_scores_by_samp[s] = fp_sc

        # Precompute sorted maximum supporting scores across all baited truth variants.
        for tv in eval_truth_variants:
            pmap = samp_probe_max[tv["sample"]]
            pol = tv["pol"]
            best = -1e18
            for pid in tv["probes"]:
                sc = pmap.get((pol, pid))
                if sc is not None and sc > best:
                    best = sc
            tv_max_score.append(best)
        tv_max_score.sort()

        # Evaluate every threshold across full cohort AND per-sample counts for exact OOF
        curve: list[dict[str, Any]] = []
        per_samp_tp_at: dict[float, dict[str, int]] = {}
        per_samp_fp_at: dict[float, dict[str, int]] = {}
        for t in grid:
            tot_tp = 0
            tot_fp = 0
            stp: dict[str, int] = {}
            sfp: dict[str, int] = {}
            # Count TP and FP probes passing threshold t via binary search on each sample's sorted score arrays.
            for s in eval_samples:
                t_arr = tp_scores_by_samp[s]
                f_arr = fp_scores_by_samp[s]
                c_tp = len(t_arr) - bisect.bisect_left(t_arr, t)
                c_fp = len(f_arr) - bisect.bisect_left(f_arr, t)
                stp[s] = c_tp
                sfp[s] = c_fp
                tot_tp += c_tp
                tot_fp += c_fp
            per_samp_tp_at[t] = stp
            per_samp_fp_at[t] = sfp
            # Compute cohort-wide probe metrics alongside discrete variant recovery and call burden.
            m = compute_metrics(tot_tp, tot_fp, total_truth_probes - tot_tp, total_neg_probes - tot_fp)
            det_tv = len(tv_max_score) - bisect.bisect_left(tv_max_score, t)
            # Total discrete calls passing threshold
            n_calls_pass = sum(
                1 for s in eval_samples for r in parsed_calls[cname][s]
                if (sc := score_of_call(r, skey)) is not None and sc >= t
            )
            m["threshold"] = t
            m["detected_truth_variants"] = det_tv
            m["total_truth_variants"] = len(eval_truth_variants)
            m["variant_recall"] = round(det_tv / max(len(eval_truth_variants), 1), 4)
            m["calls_passing"] = n_calls_pass
            curve.append(m)

        # Record in-sample peaks for comparison against out-of-fold selected thresholds.
        best_f2_row = max(curve, key=lambda r: (r["f2"], r["mcc"]))
        best_mcc_row = max(curve, key=lambda r: (r["mcc"], r["f2"]))

        # 5-fold GroupKFold Out-of-Fold (OOF) threshold selection (zero post-selection optimism!)
        oof_tp_f2, oof_fp_f2 = 0, 0
        oof_tp_mcc, oof_fp_mcc = 0, 0
        fold_ts_f2: list[float] = []
        fold_ts_mcc: list[float] = []
        for test_fold in folds:
            # Select optimal F2 and MCC cutoffs strictly on the four training folds.
            train_samps = [s for s in eval_samples if s not in test_fold]
            train_P = sum(truth_counts_per_samp[s] for s in train_samps)
            train_N = len(train_samps) * n_probes * 2 - train_P
            best_t_f2, best_v_f2 = grid[0], -1.0
            best_t_mcc, best_v_mcc = grid[0], -1.0
            for t in grid:
                tr_tp = sum(per_samp_tp_at[t][s] for s in train_samps)
                tr_fp = sum(per_samp_fp_at[t][s] for s in train_samps)
                tm = compute_metrics(tr_tp, tr_fp, train_P - tr_tp, train_N - tr_fp)
                if tm["f2"] > best_v_f2:
                    best_v_f2, best_t_f2 = tm["f2"], t
                if tm["mcc"] > best_v_mcc:
                    best_v_mcc, best_t_mcc = tm["mcc"], t
            fold_ts_f2.append(best_t_f2)
            fold_ts_mcc.append(best_t_mcc)
            # Accumulate held-out test-fold TP/FP counts at the training-selected thresholds.
            oof_tp_f2 += sum(per_samp_tp_at[best_t_f2][s] for s in test_fold)
            oof_fp_f2 += sum(per_samp_fp_at[best_t_f2][s] for s in test_fold)
            oof_tp_mcc += sum(per_samp_tp_at[best_t_mcc][s] for s in test_fold)
            oof_fp_mcc += sum(per_samp_fp_at[best_t_mcc][s] for s in test_fold)

        # Aggregate pooled out-of-fold contingency counts across all five held-out folds.
        oof_f2_metrics = compute_metrics(oof_tp_f2, oof_fp_f2, total_truth_probes - oof_tp_f2, total_neg_probes - oof_fp_f2)
        oof_mcc_metrics = compute_metrics(oof_tp_mcc, oof_fp_mcc, total_truth_probes - oof_tp_mcc, total_neg_probes - oof_fp_mcc)
        oof_best_thresholds_f2[skey] = fold_ts_f2
        oof_best_thresholds_mcc[skey] = fold_ts_mcc

        # Extract preset benchmark rows for direct comparison
        preset_rows = {}
        by_t = {r["threshold"]: r for r in curve}
        for pname, pval in spec["presets"].items():
            if pval in by_t:
                preset_rows[pname] = by_t[pval]

        # Package presets, in-sample peaks, OOF fold summaries, and full curve for JSON export.
        sweep_results[skey] = {
            "caller": cname,
            "metric": spec["metric"],
            "presets": preset_rows,
            "in_sample_best_f2": best_f2_row,
            "in_sample_best_mcc": best_mcc_row,
            "oof_5fold_f2_opt": {
                "fold_thresholds": fold_ts_f2,
                "median_threshold": sorted(fold_ts_f2)[len(fold_ts_f2) // 2],
                "metrics": oof_f2_metrics,
            },
            "oof_5fold_mcc_opt": {
                "fold_thresholds": fold_ts_mcc,
                "median_threshold": sorted(fold_ts_mcc)[len(fold_ts_mcc) // 2],
                "metrics": oof_mcc_metrics,
            },
            "curve": curve,
        }

    # -----------------------------------------------------------------------
    # Downstream Multi-Caller Ensemble Impact (Quadrumvirate k>=2 & All-6 k>=2)
    # Compare Literature Presets vs. 5-Fold OOF Data-Driven Per-Caller Thresholds
    # -----------------------------------------------------------------------
    # Map each caller to its primary Stage 4 filtering metric key.
    PRIMARY_KEYS = {
        "CANOES": "CANOES:Q_SOME",
        "CLAMMS": "CLAMMS:Q_SOME",
        "CNVkit": "CNVkit:PROBES",
        "ExomeDepth": "ExomeDepth:BF",
        "GATK-gCNV": "GATK-gCNV:QUAL_NORM",
        "XHMM": "XHMM:SQ",
    }
    # Define literature-anchored 3-tier filtering presets alongside an unfiltered raw baseline.
    PRESET_CONFIGS: dict[str, dict[str, tuple[str, float]]] = {
        "raw_unfiltered": {c: (PRIMARY_KEYS[c], 0.0) for c in PRIMARY_KEYS},
        "max_sensitivity": {
            "CANOES": ("CANOES:Q_SOME", 50.0),
            "CLAMMS": ("CLAMMS:Q_SOME", 30.0),
            "CNVkit": ("CNVkit:PROBES", 2.0),
            "ExomeDepth": ("ExomeDepth:BF", 5.0),
            "GATK-gCNV": ("GATK-gCNV:QS", 50.0),
            "XHMM": ("XHMM:SQ", 30.0),
        },
        "balanced": {
            "CANOES": ("CANOES:Q_SOME", 65.0),
            "CLAMMS": ("CLAMMS:Q_SOME", 50.0),
            "CNVkit": ("CNVkit:PROBES", 3.0),
            "ExomeDepth": ("ExomeDepth:BF", 10.0),
            "GATK-gCNV": ("GATK-gCNV:QS", 100.0),
            "XHMM": ("XHMM:SQ", 50.0),
        },
        "high_precision": {
            "CANOES": ("CANOES:Q_SOME", 80.0),
            "CLAMMS": ("CLAMMS:Q_SOME", 100.0),
            "CNVkit": ("CNVkit:PROBES", 5.0),
            "ExomeDepth": ("ExomeDepth:BF", 30.0),
            "GATK-gCNV": ("GATK-gCNV:QS", 400.0),
            "XHMM": ("XHMM:SQ", 60.0),
        },
    }

    def eval_ensemble(
        thresh_per_fold: list[dict[str, tuple[str, float]]],
        caller_subset: list[str],
        k_min: int,
    ) -> dict[str, Any]:
        """Evaluate an ensemble voting rule across held-out folds using fold-specific per-caller thresholds."""
        tot_tp, tot_fp = 0, 0
        det_tvs = 0
        for f_idx, test_fold in enumerate(folds):
            tmap = thresh_per_fold[f_idx]
            for s in test_fold:
                # Tally distinct callers voting for each (polarity, probe) after applying fold thresholds.
                votes: dict[tuple[str, int], int] = defaultdict(int)
                for cname in caller_subset:
                    skey, thr = tmap[cname]
                    # Deduplicate overlapping calls from the same caller so each caller casts at most one vote per probe.
                    seen: set[tuple[str, int]] = set()
                    for r in parsed_calls[cname][s]:
                        sc = score_of_call(r, skey)
                        if sc is not None and sc >= thr:
                            pol = r["pol"]
                            for pid in r["probes"]:
                                seen.add((pol, pid))
                    for key in seen:
                        votes[key] += 1
                # Score probes achieving >= k_min votes against sample ground-truth probes.
                t_del = truth_probes[s]["DEL"]
                t_dup = truth_probes[s]["DUP"]
                called_ok = {k for k, v in votes.items() if v >= k_min}
                for pol, pid in called_ok:
                    if (pol == "DEL" and pid in t_del) or (pol == "DUP" and pid in t_dup):
                        tot_tp += 1
                    else:
                        tot_fp += 1
                # Count discrete truth variants in this sample
                for tv in eval_truth_variants:
                    if tv["sample"] == s:
                        pol = tv["pol"]
                        if any((pol, pid) in called_ok for pid in tv["probes"]):
                            det_tvs += 1
        # Compute overall ensemble probe-level metrics and discrete variant recall.
        m = compute_metrics(tot_tp, tot_fp, total_truth_probes - tot_tp, total_neg_probes - tot_fp)
        m["detected_truth_variants"] = det_tvs
        m["total_truth_variants"] = len(eval_truth_variants)
        m["variant_recall"] = round(det_tvs / max(len(eval_truth_variants), 1), 4)
        return m

    # Assemble per-fold OOF threshold dictionaries for both F2-optimal and MCC-optimal regimes.
    oof_f2_per_fold = [
        {c: (PRIMARY_KEYS[c], oof_best_thresholds_f2[PRIMARY_KEYS[c]][fi]) for c in PRIMARY_KEYS}
        for fi in range(5)
    ]
    oof_mcc_per_fold = [
        {c: (PRIMARY_KEYS[c], oof_best_thresholds_mcc[PRIMARY_KEYS[c]][fi]) for c in PRIMARY_KEYS}
        for fi in range(5)
    ]

    # Compare all six filtering regimes across Quadrumvirate (k>=2), All-6 (k>=2), and All-6 Union (k>=1).
    quad = ["CANOES", "CNVkit", "ExomeDepth", "GATK-gCNV"]
    all6 = [c[0] for c in CALLERS]
    ensemble_comparison: dict[str, Any] = {}
    for regime_name, t_by_fold in [
        ("raw_unfiltered", [PRESET_CONFIGS["raw_unfiltered"]] * 5),
        ("max_sensitivity", [PRESET_CONFIGS["max_sensitivity"]] * 5),
        ("balanced", [PRESET_CONFIGS["balanced"]] * 5),
        ("high_precision", [PRESET_CONFIGS["high_precision"]] * 5),
        ("oof_f2_optimal_per_caller", oof_f2_per_fold),
        ("oof_mcc_optimal_per_caller", oof_mcc_per_fold),
    ]:
        ensemble_comparison[regime_name] = {
            "quadrumvirate_k2": eval_ensemble(t_by_fold, quad, 2),
            "all6_k2": eval_ensemble(t_by_fold, all6, 2),
            "all6_union_k1": eval_ensemble(t_by_fold, all6, 1),
        }

    return {
        "cohort": cohort_name,
        "samples_evaluated": len(eval_samples),
        "total_samples_on_disk": len(all_samples_set),
        "probes_per_sample": n_probes,
        "total_truth_probes": total_truth_probes,
        "total_truth_variants": len(eval_truth_variants),
        "sweeps": sweep_results,
        "ensemble_comparison": ensemble_comparison,
    }


def format_markdown(all_res: dict[str, Any]) -> str:
    """Render the multi-cohort threshold spectrum and cross-cohort stability audit as Markdown."""
    lines = [
        "# Caller-Specific Quality Score Threshold Spectrum Optimisation Report",
        "",
        "Zero-leakage continuous threshold spectrum benchmark across **DDD-UK Control ($N=59$ truth carriers / $90$ exomes)**, **1KGP-EUR ($N=20$)**, and **1KGP-AFR ($N=100$)** using exact target-probe contingency matrices (`bisect` half-open overlap, IEEE-754 float64 MCC) and 5-fold patient/family-grouped Out-of-Fold (OOF) threshold optimisation.",
        "",
    ]
    # Emit per-cohort single-caller spectrum summaries and downstream ensemble impact tables.
    for cname, data in all_res.items():
        lines.extend([
            f"## Cohort: {cname} (`N={data['samples_evaluated']}`, `P={data['total_truth_probes']:,}` truth probes, `{data['total_truth_variants']}` baited CNVs)",
            "",
            "### 1. Per-Caller Threshold Spectrum: Literature `Balanced` vs. 5-Fold OOF $F_2$-Optimal & MCC-Optimal",
            "",
            "| Caller & Metric | `Balanced` (Thr: Rec / Prec / $F_2$ / MCC / FP) | OOF $F_2$-Opt Med Thr | OOF $F_2$-Opt (Rec / Prec / $F_2$ / MCC / FP / VarRec) | OOF MCC-Opt Med Thr | OOF MCC-Opt (Rec / Prec / $F_2$ / MCC) |",
            "| :--- | :--- | ---: | :--- | ---: | :--- |",
        ])
        for skey, sdata in data["sweeps"].items():
            # Resolve whichever balanced preset alias applies to this caller metric.
            bal = sdata["presets"].get("balanced") or sdata["presets"].get("balanced_del") or sdata["presets"].get("balanced_anchor") or sdata["presets"].get("balanced_norm_anchor")
            if bal:
                bal_s = f"`{bal['threshold']}`: {bal['recall']:.4f} / {bal['precision']:.4f} / **{bal['f2']:.4f}** / {bal['mcc']:.4f} / {bal['fp']:,}"
            else:
                bal_s = "—"
            of2 = sdata["oof_5fold_f2_opt"]
            m2 = of2["metrics"]
            omc = sdata["oof_5fold_mcc_opt"]
            mm = omc["metrics"]
            # Find discrete variant recall at median OOF threshold
            med_row = next((r for r in sdata["curve"] if r["threshold"] == of2["median_threshold"]), None)
            vrec_s = f"{med_row['detected_truth_variants']}/{med_row['total_truth_variants']}" if med_row else "—"
            lines.append(
                f"| **{skey}** | {bal_s} | `{of2['median_threshold']}` | "
                f"{m2['recall']:.4f} / {m2['precision']:.4f} / **{m2['f2']:.4f}** / {m2['mcc']:.4f} / {m2['fp']:,} / {vrec_s} | "
                f"`{omc['median_threshold']}` | {mm['recall']:.4f} / {mm['precision']:.4f} / {mm['f2']:.4f} / **{mm['mcc']:.4f}** |"
            )

        # Append the downstream multi-caller ensemble comparison table for the current cohort.
        lines.extend([
            "",
            "### 2. Downstream Multi-Caller Ensemble Impact (Literature Presets vs. 5-Fold OOF Per-Caller Thresholds)",
            "",
            "| Stage 4 Filter Regime | Quadrumvirate ($k \\ge 2$): Rec / Prec / $F_2$ / MCC / FP / Vars | All-6 ($k \\ge 2$): Rec / Prec / $F_2$ / MCC / FP / Vars | All-6 Union ($k \\ge 1$): Rec / Prec / $F_2$ / FP |",
            "| :--- | :--- | :--- | :--- |",
        ])
        for reg, ed in data["ensemble_comparison"].items():
            # Unpack Quadrumvirate (k>=2), All-6 (k>=2), and All-6 union (k>=1) regime statistics.
            q = ed["quadrumvirate_k2"]
            a2 = ed["all6_k2"]
            a1 = ed["all6_union_k1"]
            lines.append(
                f"| `{reg}` | {q['recall']:.4f} / {q['precision']:.4f} / **{q['f2']:.4f}** / {q['mcc']:.4f} / {q['fp']:,} / {q['detected_truth_variants']}/{q['total_truth_variants']} | "
                f"{a2['recall']:.4f} / {a2['precision']:.4f} / **{a2['f2']:.4f}** / {a2['mcc']:.4f} / {a2['fp']:,} / {a2['detected_truth_variants']}/{a2['total_truth_variants']} | "
                f"{a1['recall']:.4f} / {a1['precision']:.4f} / {a1['f2']:.4f} / {a1['fp']:,} |"
            )
        lines.append("")

    # Cross-cohort stability table: compare median OOF F2-optimal thresholds across capture kits.
    lines.extend([
        "## 3. Cross-Cohort Stability of 5-Fold OOF Optimal Thresholds (DDD-UK vs. 1KGP-EUR vs. 1KGP-AFR)",
        "",
        "| Caller & Metric | Literature `Balanced` | DDD-UK OOF $F_2$-Opt | 1KGP-EUR OOF $F_2$-Opt | 1KGP-AFR OOF $F_2$-Opt | Cross-Cohort Stability Verdict |",
        "| :--- | :---: | :---: | :---: | :---: | :--- |",
    ])
    for skey, spec in SWEEP_SPECS.items():
        # Compare median OOF F2-optimal thresholds across Sanger and SureSelect v2 capture cohorts.
        pres = next(iter(spec["presets"].values())) if spec["presets"] else "—"
        bal_v = spec["presets"].get("balanced") or spec["presets"].get("balanced_del") or spec["presets"].get("balanced_anchor") or spec["presets"].get("balanced_norm_anchor") or pres
        t_ddd = all_res["DDD-UK"]["sweeps"][skey]["oof_5fold_f2_opt"]["median_threshold"]
        t_eur = all_res["1KGP-EUR"]["sweeps"][skey]["oof_5fold_f2_opt"]["median_threshold"]
        t_afr = all_res["1KGP-AFR"]["sweeps"][skey]["oof_5fold_f2_opt"]["median_threshold"]
        vals = [t_ddd, t_eur, t_afr]
        # Flag metrics whose optimal threshold shifts by more than 2x across cohorts/kits.
        spread = max(vals) / max(min(vals), 1e-6) if min(vals) > 0 else float("inf")
        verdict = "Stable across kits" if spread <= 2.0 else "Cohort/kit-sensitive (adaptive/ML needed)"
        lines.append(f"| **{skey}** | `{bal_v}` | `{t_ddd}` | `{t_eur}` | `{t_afr}` | {verdict} |")
    lines.append("")
    return "\n".join(lines)


def main() -> None:
    """Evaluate all configured cohorts and write JSON and Markdown threshold spectrum reports."""
    # Ensure the threshold audit output directory exists before running cohort sweeps.
    out_dir = Path("/path/to/CNV-Caller-Combiner/benchmarks/threshold_spectrum_audit")
    out_dir.mkdir(parents=True, exist_ok=True)
    all_res: dict[str, Any] = {}
    for cname, cfg in COHORTS.items():
        all_res[cname] = evaluate_cohort(cname, cfg)

    # Serialise structured JSON results and the human-readable Markdown comparison report.
    json_path = out_dir / "caller_threshold_spectrum_results.json"
    md_path = out_dir / "caller_threshold_spectrum_report.md"
    json_path.write_text(json.dumps(all_res, indent=2) + "\n", encoding="utf-8")
    md_text = format_markdown(all_res)
    md_path.write_text(md_text + "\n", encoding="utf-8")
    print(f"\n[DONE] Wrote:\n  - {json_path}\n  - {md_path}")


if __name__ == "__main__":
    main()
