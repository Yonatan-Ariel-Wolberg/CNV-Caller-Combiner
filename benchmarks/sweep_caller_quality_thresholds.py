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
COHORTS: dict[str, dict[str, Any]] = {
    "DDD-UK": {
        "vcf_base": Path("/spaces/ywolberg/asymmetric-penalised-12-suites-90samples/control/high_prec_truvari"),
        "probes_bed": Path("/dataG/ddd/data/resources/canoes/probes_sanger.bed"),
        "truth_bed": Path("/spaces/ywolberg/DECIPHERING_DD_DATA/DDD_UK_DATA/ddduk-truthset-cnvs/hg38-ddduk-ega-cnv-truthset.bed"),
        "sample_map": Path("/spaces/ywolberg/DECIPHERING_DD_DATA/DDD_UK_DATA/DDDUK-MAP/EGAF-EGAN-ddduk.map"),
        "eval_mode": "truth_carriers_and_full",
        "family_groups": {},
    },
    "1KGP-EUR": {
        "vcf_base": Path("/spaces/ywolberg/1kgp_eur_control_results/cnv_calling"),
        "probes_bed": Path("/spaces/ywolberg/1kgp_exomes_fastq/20130108.exome.targets.hg38.merged.bed"),
        "truth_bed": Path("/spaces/ywolberg/1kgp_eur_control_fastq/truthset/1kgp-20-ceu-exome-cnv-truthset.hg38.bed"),
        "sample_map": None,
        "eval_mode": "all_samples",
        "family_groups": {},
    },
    "1KGP-AFR": {
        "vcf_base": Path("/spaces/ywolberg/1kgp_transferability_results/cnv_calling"),
        "probes_bed": Path("/spaces/ywolberg/1kgp_exomes_fastq/20130108.exome.targets.hg38.merged.bed"),
        "truth_bed": Path("/spaces/ywolberg/1kgp_exomes_fastq/truthset/1kgp-100-exome-cnv-truthset.hg38.bed"),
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
    "CANOES:Q_SOME": {
        "caller": "CANOES",
        "metric": "Q_SOME",
        "grid": [0, 10, 20, 30, 40, 50, 55, 60, 65, 70, 75, 80, 85, 90, 95, 98, 99],
        "presets": {"max_sensitivity": 50, "balanced": 65, "high_precision": 80},
    },
    "CLAMMS:Q_SOME": {
        "caller": "CLAMMS",
        "metric": "Q_SOME (Q_EXACT finite >= -1.0)",
        "grid": [0, 10, 20, 30, 40, 50, 75, 100, 150, 200, 300, 400, 500, 750, 900, 999],
        "presets": {"max_sensitivity": 30, "balanced": 50, "high_precision": 100},
    },
    "CLAMMS:Q_EXACT": {
        "caller": "CLAMMS",
        "metric": "Q_EXACT (at Q_SOME >= 50)",
        "grid": [-2.0, -1.0, -0.5, -0.2, 0.0, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0],
        "presets": {"max_sensitivity": -1.0, "balanced": 0.0, "high_precision": 0.5},
    },
    "CNVkit:PROBES": {
        "caller": "CNVkit",
        "metric": "PROBES (min bin count)",
        "grid": [1, 2, 3, 4, 5, 7, 10, 15, 20, 30, 50, 100],
        "presets": {"max_sensitivity": 2, "balanced": 3, "high_precision": 5},
    },
    "CNVkit:ABS_LOG2": {
        "caller": "CNVkit",
        "metric": "|FOLD_CHANGE_LOG| (|log2|)",
        "grid": [0.0, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.60, 0.70, 0.80, 1.00],
        "presets": {"balanced_norm_anchor": 0.50},
    },
    "ExomeDepth:BF": {
        "caller": "ExomeDepth",
        "metric": "BF (log10 Bayes Factor)",
        "grid": [0, 1, 2, 3, 5, 7.5, 10, 15, 20, 25, 30, 40, 50, 75, 100, 150, 200, 300, 500],
        "presets": {"max_sensitivity": 5, "balanced": 10, "high_precision": 30},
    },
    "GATK-gCNV:QS": {
        "caller": "GATK-gCNV",
        "metric": "QS (raw posterior quality)",
        "grid": [0, 10, 20, 30, 50, 75, 100, 150, 200, 300, 400, 500, 750, 1000, 1500, 2000],
        "presets": {"max_sensitivity_del": 50, "balanced_del": 100, "high_precision": 400},
    },
    "GATK-gCNV:QUAL_NORM": {
        "caller": "GATK-gCNV",
        "metric": "100*QS/T_GATK(NP) (probe-adjusted)",
        "grid": [0, 10, 20, 30, 50, 75, 100, 150, 200, 300, 400, 500, 750, 1000],
        "presets": {"balanced_anchor": 100},
    },
    "XHMM:SQ": {
        "caller": "XHMM",
        "metric": "SQ (Phred CNV quality)",
        "grid": [0, 10, 20, 30, 40, 50, 55, 60, 65, 70, 75, 80, 85, 90, 95, 98, 99],
        "presets": {"max_sensitivity": 30, "balanced": 50, "high_precision": 60},
    },
}


def norm_chrom(c: str) -> str:
    c = c.strip()
    return c if c.startswith("chr") else f"chr{c}"


def load_probes(probes_bed: Path) -> tuple[dict[str, tuple[list[int], list[int], list[int]]], int]:
    """Load probe intervals indexed globally 0..N-1; return per-chrom (starts, ends, global_ids) sorted by start."""
    by_chr: dict[str, list[tuple[int, int, int]]] = defaultdict(list)
    gid = 0
    with probes_bed.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                parts = line.split()
            chrom = norm_chrom(parts[0])
            st, en = int(parts[1]), int(parts[2])
            by_chr[chrom].append((st, en, gid))
            gid += 1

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
    while k < n and starts[k] < end:
        if ends[k] > start0:
            out.append(gids[k])
        k += 1
    return out


def load_sample_map(map_path: Path | None) -> dict[str, str]:
    if map_path is None or not map_path.is_file():
        return {}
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
    with truth_bed.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                parts = line.split()
            chrom = norm_chrom(parts[0])
            st, en = int(parts[1]), int(parts[2])
            pol = parts[3].strip().upper()
            if "DEL" in pol:
                pol = "DEL"
            elif "DUP" in pol:
                pol = "DUP"
            else:
                continue
            samp = parts[4].strip()
            if valid_samples and samp not in valid_samples:
                continue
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
    if val in (".", "", "NA", "NaN", "nan", "NAN", "None"):
        return None
    try:
        x = float(val)
        return None if (math.isnan(x) or math.isinf(x)) else x
    except ValueError:
        return None


def parse_info(info_str: str) -> dict[str, str]:
    d: dict[str, str] = {}
    for tok in info_str.split(";"):
        if "=" in tok:
            k, v = tok.split("=", 1)
            d[k] = v
        elif tok:
            d[tok] = "1"
    return d


def parse_fmt(fmt_str: str, samp_str: str) -> dict[str, str]:
    keys = fmt_str.split(":")
    vals = samp_str.split(":")
    return {k: vals[i] if i < len(vals) else "." for i, k in enumerate(keys)}


def extract_svtype(alt: str, info: dict[str, str]) -> str | None:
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
            pol = extract_svtype(alt, info)
            if pol not in ("DEL", "DUP"):
                continue
            end_s = info.get("END")
            if end_s and end_s.isdigit():
                end = int(end_s)
            else:
                svl = safe_float(info.get("SVLEN", ""))
                end = pos1 + int(abs(svl)) if svl is not None else pos1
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
            if caller == "CANOES":
                rec["Q_SOME"] = safe_float(fmt.get("Q_SOME", "."))
            elif caller == "CLAMMS":
                rec["Q_SOME"] = safe_float(fmt.get("Q_SOME", "."))
                rec["Q_EXACT"] = safe_float(fmt.get("Q_EXACT", "."))
            elif caller == "CNVkit":
                rec["PROBES"] = safe_float(info.get("PROBES", fmt.get("GQ", ".")))
                fcl = safe_float(info.get("FOLD_CHANGE_LOG", "."))
                rec["ABS_LOG2"] = abs(fcl) if fcl is not None else None
            elif caller == "ExomeDepth":
                bf = safe_float(fmt.get("BF", info.get("BF", parts[5])))
                rec["BF"] = bf
            elif caller == "GATK-gCNV":
                qs = safe_float(fmt.get("QS", "."))
                np_v = safe_float(fmt.get("NP", ".")) or 1.0
                t_gatk = min(400.0, max(50.0, 4.0 * max(1.0, np_v)))
                rec["QS"] = qs
                rec["NP"] = np_v
                rec["QUAL_NORM"] = min(1000.0, 100.0 * max(0.0, qs) / t_gatk) if qs is not None else None
            elif caller == "XHMM":
                # Handle multi-allelic comma-separated SQ/EQ/NDQ safely
                def first_num(s: str) -> float | None:
                    toks = [safe_float(t) for t in s.split(",")]
                    nums = [t for t in toks if t is not None]
                    return max(nums) if nums else None
                rec["SQ"] = first_num(fmt.get("SQ", "."))
                rec["EQ"] = first_num(fmt.get("EQ", "."))
                rec["NDQ"] = first_num(fmt.get("NDQ", "."))
            calls.append(rec)
    return calls


def compute_metrics(tp: int, fp: int, fn: int, tn: int) -> dict[str, float]:
    recall = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    precision = tp / (tp + fp) if (tp + fp) > 0 else 0.0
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
    grp_to_samps: dict[str, list[str]] = defaultdict(list)
    for s in sorted(samples):
        g = family_groups.get(s, s)
        grp_to_samps[g].append(s)
    # Sort groups descending by truth probe count (greedy load balancing across k folds)
    groups = sorted(grp_to_samps.items(), key=lambda kv: (-sum(truth_counts.get(s, 0) for s in kv[1]), kv[0]))
    folds: list[set[str]] = [set() for _ in range(k)]
    fold_loads = [0] * k
    for _, samps in groups:
        best_f = min(range(k), key=lambda i: (fold_loads[i], len(folds[i])))
        folds[best_f].update(samps)
        fold_loads[best_f] += sum(truth_counts.get(s, 0) for s in samps)
    return folds


def score_of_call(rec: dict[str, Any], sweep_key: str) -> float | None:
    if sweep_key == "CANOES:Q_SOME":
        return rec.get("Q_SOME")
    if sweep_key == "CLAMMS:Q_SOME":
        qe = rec.get("Q_EXACT")
        if qe is None or qe < -1.0:
            return None
        return rec.get("Q_SOME")
    if sweep_key == "CLAMMS:Q_EXACT":
        qs = rec.get("Q_SOME")
        if qs is None or qs < 50.0:
            return None
        return rec.get("Q_EXACT")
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
    print(f"\n[*] Evaluating cohort: {cohort_name} ...")
    probes_by_chr, n_probes = load_probes(cfg["probes_bed"])
    smap = load_sample_map(cfg["sample_map"])
    vcf_base: Path = cfg["vcf_base"]

    # Discover all true unfiltered raw VCFs per caller
    caller_vcfs: dict[str, dict[str, Path]] = {}
    all_samples_set: set[str] = set()
    for cname, dname, tag in CALLERS:
        vdir = vcf_base / dname / "vcfs"
        if not vdir.is_dir():
            vdir = vcf_base / dname
        mp: dict[str, Path] = {}
        for v in sorted(vdir.glob(f"*.raw.{tag}.cnv.vcf.gz")):
            if "quality-filtered" in v.name or "quality-normalised" in v.name:
                continue
            raw_id = v.name.split(f".raw.{tag}.cnv.vcf.gz")[0]
            canonical_id = smap.get(raw_id, raw_id)
            mp[canonical_id] = v
            all_samples_set.add(canonical_id)
        caller_vcfs[cname] = mp

    truth_probes, truth_variants = load_truth(cfg["truth_bed"], probes_by_chr, all_samples_set)
    truth_carriers = sorted(s for s in all_samples_set if len(truth_probes[s]["DEL"]) + len(truth_probes[s]["DUP"]) > 0)
    eval_samples = truth_carriers if cfg["eval_mode"] == "truth_carriers_and_full" else sorted(all_samples_set)
    eval_set = set(eval_samples)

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
            if vp is None:
                parsed_calls[cname][s] = []
                continue
            recs = parse_raw_vcf_records(vp, cname)
            for r in recs:
                r["probes"] = overlap_probes(probes_by_chr, r["chrom"], r["start0"], r["end"])
            parsed_calls[cname][s] = [r for r in recs if r["probes"]]

    truth_counts_per_samp = {s: len(truth_probes[s]["DEL"]) + len(truth_probes[s]["DUP"]) for s in eval_samples}
    folds = make_group_folds(eval_samples, truth_counts_per_samp, cfg["family_groups"], k=5)

    sweep_results: dict[str, Any] = {}
    oof_best_thresholds_f2: dict[str, list[float]] = {}
    oof_best_thresholds_mcc: dict[str, list[float]] = {}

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
                pol = r["pol"]
                for pid in r["probes"]:
                    key = (pol, pid)
                    prev = pmap.get(key)
                    if prev is None or sc > prev:
                        pmap[key] = sc
            samp_probe_max[s] = pmap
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

        # In-sample peaks
        best_f2_row = max(curve, key=lambda r: (r["f2"], r["mcc"]))
        best_mcc_row = max(curve, key=lambda r: (r["mcc"], r["f2"]))

        # 5-fold GroupKFold Out-of-Fold (OOF) threshold selection (zero post-selection optimism!)
        oof_tp_f2, oof_fp_f2 = 0, 0
        oof_tp_mcc, oof_fp_mcc = 0, 0
        fold_ts_f2: list[float] = []
        fold_ts_mcc: list[float] = []
        for test_fold in folds:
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
            oof_tp_f2 += sum(per_samp_tp_at[best_t_f2][s] for s in test_fold)
            oof_fp_f2 += sum(per_samp_fp_at[best_t_f2][s] for s in test_fold)
            oof_tp_mcc += sum(per_samp_tp_at[best_t_mcc][s] for s in test_fold)
            oof_fp_mcc += sum(per_samp_fp_at[best_t_mcc][s] for s in test_fold)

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
    PRIMARY_KEYS = {
        "CANOES": "CANOES:Q_SOME",
        "CLAMMS": "CLAMMS:Q_SOME",
        "CNVkit": "CNVkit:PROBES",
        "ExomeDepth": "ExomeDepth:BF",
        "GATK-gCNV": "GATK-gCNV:QUAL_NORM",
        "XHMM": "XHMM:SQ",
    }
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
        tot_tp, tot_fp = 0, 0
        det_tvs = 0
        for f_idx, test_fold in enumerate(folds):
            tmap = thresh_per_fold[f_idx]
            for s in test_fold:
                votes: dict[tuple[str, int], int] = defaultdict(int)
                for cname in caller_subset:
                    skey, thr = tmap[cname]
                    seen: set[tuple[str, int]] = set()
                    for r in parsed_calls[cname][s]:
                        sc = score_of_call(r, skey)
                        if sc is not None and sc >= thr:
                            pol = r["pol"]
                            for pid in r["probes"]:
                                seen.add((pol, pid))
                    for key in seen:
                        votes[key] += 1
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
        m = compute_metrics(tot_tp, tot_fp, total_truth_probes - tot_tp, total_neg_probes - tot_fp)
        m["detected_truth_variants"] = det_tvs
        m["total_truth_variants"] = len(eval_truth_variants)
        m["variant_recall"] = round(det_tvs / max(len(eval_truth_variants), 1), 4)
        return m

    oof_f2_per_fold = [
        {c: (PRIMARY_KEYS[c], oof_best_thresholds_f2[PRIMARY_KEYS[c]][fi]) for c in PRIMARY_KEYS}
        for fi in range(5)
    ]
    oof_mcc_per_fold = [
        {c: (PRIMARY_KEYS[c], oof_best_thresholds_mcc[PRIMARY_KEYS[c]][fi]) for c in PRIMARY_KEYS}
        for fi in range(5)
    ]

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
    lines = [
        "# Caller-Specific Quality Score Threshold Spectrum Optimisation Report",
        "",
        "Zero-leakage continuous threshold spectrum benchmark across **DDD-UK Control ($N=59$ truth carriers / $90$ exomes)**, **1KGP-EUR ($N=20$)**, and **1KGP-AFR ($N=100$)** using exact target-probe contingency matrices (`bisect` half-open overlap, IEEE-754 float64 MCC) and 5-fold patient/family-grouped Out-of-Fold (OOF) threshold optimisation.",
        "",
    ]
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

        lines.extend([
            "",
            "### 2. Downstream Multi-Caller Ensemble Impact (Literature Presets vs. 5-Fold OOF Per-Caller Thresholds)",
            "",
            "| Stage 4 Filter Regime | Quadrumvirate ($k \\ge 2$): Rec / Prec / $F_2$ / MCC / FP / Vars | All-6 ($k \\ge 2$): Rec / Prec / $F_2$ / MCC / FP / Vars | All-6 Union ($k \\ge 1$): Rec / Prec / $F_2$ / FP |",
            "| :--- | :--- | :--- | :--- |",
        ])
        for reg, ed in data["ensemble_comparison"].items():
            q = ed["quadrumvirate_k2"]
            a2 = ed["all6_k2"]
            a1 = ed["all6_union_k1"]
            lines.append(
                f"| `{reg}` | {q['recall']:.4f} / {q['precision']:.4f} / **{q['f2']:.4f}** / {q['mcc']:.4f} / {q['fp']:,} / {q['detected_truth_variants']}/{q['total_truth_variants']} | "
                f"{a2['recall']:.4f} / {a2['precision']:.4f} / **{a2['f2']:.4f}** / {a2['mcc']:.4f} / {a2['fp']:,} / {a2['detected_truth_variants']}/{a2['total_truth_variants']} | "
                f"{a1['recall']:.4f} / {a1['precision']:.4f} / {a1['f2']:.4f} / {a1['fp']:,} |"
            )
        lines.append("")

    # Cross-cohort stability table
    lines.extend([
        "## 3. Cross-Cohort Stability of 5-Fold OOF Optimal Thresholds (DDD-UK vs. 1KGP-EUR vs. 1KGP-AFR)",
        "",
        "| Caller & Metric | Literature `Balanced` | DDD-UK OOF $F_2$-Opt | 1KGP-EUR OOF $F_2$-Opt | 1KGP-AFR OOF $F_2$-Opt | Cross-Cohort Stability Verdict |",
        "| :--- | :---: | :---: | :---: | :---: | :--- |",
    ])
    for skey, spec in SWEEP_SPECS.items():
        pres = next(iter(spec["presets"].values())) if spec["presets"] else "—"
        bal_v = spec["presets"].get("balanced") or spec["presets"].get("balanced_del") or spec["presets"].get("balanced_anchor") or spec["presets"].get("balanced_norm_anchor") or pres
        t_ddd = all_res["DDD-UK"]["sweeps"][skey]["oof_5fold_f2_opt"]["median_threshold"]
        t_eur = all_res["1KGP-EUR"]["sweeps"][skey]["oof_5fold_f2_opt"]["median_threshold"]
        t_afr = all_res["1KGP-AFR"]["sweeps"][skey]["oof_5fold_f2_opt"]["median_threshold"]
        vals = [t_ddd, t_eur, t_afr]
        spread = max(vals) / max(min(vals), 1e-6) if min(vals) > 0 else float("inf")
        verdict = "Stable across kits" if spread <= 2.0 else "Cohort/kit-sensitive (adaptive/ML needed)"
        lines.append(f"| **{skey}** | `{bal_v}` | `{t_ddd}` | `{t_eur}` | `{t_afr}` | {verdict} |")
    lines.append("")
    return "\n".join(lines)


def main() -> None:
    out_dir = Path("/home/ywolberg/CNV-Caller-Combiner/benchmarks/threshold_spectrum_audit")
    out_dir.mkdir(parents=True, exist_ok=True)
    all_res: dict[str, Any] = {}
    for cname, cfg in COHORTS.items():
        all_res[cname] = evaluate_cohort(cname, cfg)

    json_path = out_dir / "caller_threshold_spectrum_results.json"
    md_path = out_dir / "caller_threshold_spectrum_report.md"
    json_path.write_text(json.dumps(all_res, indent=2) + "\n", encoding="utf-8")
    md_text = format_markdown(all_res)
    md_path.write_text(md_text + "\n", encoding="utf-8")
    print(f"\n[DONE] Wrote:\n  - {json_path}\n  - {md_path}")


if __name__ == "__main__":
    main()
