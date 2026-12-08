#!/usr/bin/env python3
"""
Pure-stdlib shared caller-aware sample-burden QC & aneuploidy-vs-noise classifier
for CNV-Caller-Combiner (single source of truth shared by assess_callset_quality_metrics.py
and quarantine_outlier_samples.py).

Statistical basis:
  - Caller- & stage-specific disqualification floors anchored in Babadi et al. (Nat. Genet. 2023),
    Plagnol et al. (2012), Fromer et al. (2012), Backenroth et al. (2014), Packer et al. (2016),
    Talevich et al. (2016), and empirical DDD-UK 90-exome distributions.
  - Adaptive Tukey outer fence: T_disqualify,c = max(T_floor,c, Q75 + 3 * IQR) for N >= 5,
    cross-checked against robust Median + 5 * 1.4826 * MAD (Leys et al., 2013).
  - Clinical rare-CNV companion rules: homozygous (1/1 or autosomal CN=0) deletion burst (>20)
    and elevated DEL:DUP polarity collapse (>5:1).
  - Aneuploidy protection guard: samples with >= 70% of flagged calls on a single chromosome
    (and without genome-wide homozygous deletion bursts) are classified as
    SUSPECTED_ANEUPLOIDY_OR_LOCALISED and protected from automated noise quarantine.
"""
from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Sequence, Tuple

CALLER_BURDEN_FLOORS: Dict[str, Tuple[int, int]] = {
    # caller_key: (raw_floor, filtered_floor)
    "canoes": (30, 25),
    "clamms": (50, 30),
    "cnvkit": (30, 20),
    "exomedepth": (300, 140),
    "gcnv": (200, 55),
    "xhmm": (250, 125),
    "dragen_cnv": (500, 350),
    "dragen_sv": (50, 50),
    "svaba": (300, 300),
    "rare_postmerge": (50, 50),
    "generic": (200, 200),
}


def resolve_caller_burden_floor(
    stage_name: str, caller_override: Optional[str] = None
) -> Tuple[str, str, int]:
    """Resolve (caller_key, stage_tier, floor_calls) from --caller and --stage-name."""
    sname = (stage_name or "").lower()
    raw_caller = (caller_override or "").strip().lower()
    probe_text = f"{raw_caller} {sname}"

    if any(tok in sname for tok in ("rare", "frequency", "iaf", "insilico", "catboost", "acmg", "annot")):
        stage_tier = "rare_postmerge"
    elif any(
        tok in sname
        for tok in ("quality_filtered", "filtered", "normalis", "normaliz", "merged", "refined", "consensus")
    ):
        stage_tier = "filtered"
    elif "raw" in sname or "1_raw" in sname:
        stage_tier = "raw"
    else:
        stage_tier = "filtered"

    caller_key = "generic"
    if "dragen" in probe_text and any(k in probe_text for k in ("_sv", "dragen-sv", "dragen_sv", "manta")):
        caller_key = "dragen_sv"
    elif "dragen" in probe_text:
        caller_key = "dragen_cnv"
    elif "svaba" in probe_text:
        caller_key = "svaba"
    elif "canoes" in probe_text:
        caller_key = "canoes"
    elif "clamms" in probe_text:
        caller_key = "clamms"
    elif "cnvkit" in probe_text:
        caller_key = "cnvkit"
    elif "exomedepth" in probe_text:
        caller_key = "exomedepth"
    elif "gcnv" in probe_text or "gatk" in probe_text:
        caller_key = "gcnv"
    elif "xhmm" in probe_text:
        caller_key = "xhmm"
    elif stage_tier == "rare_postmerge":
        caller_key = "rare_postmerge"

    raw_floor, filt_floor = CALLER_BURDEN_FLOORS[caller_key]
    if stage_tier == "rare_postmerge" and caller_key == "generic":
        return ("rare_postmerge", stage_tier, 50)
    floor_val = raw_floor if stage_tier == "raw" else filt_floor
    return (caller_key, stage_tier, floor_val)


def _linear_percentile(sorted_vals: Sequence[float], q: float) -> float:
    """Linear-interpolated percentile (matches numpy.percentile default)."""
    n = len(sorted_vals)
    if n == 0:
        return 0.0
    if n == 1:
        return float(sorted_vals[0])
    pos = (q / 100.0) * (n - 1)
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    frac = pos - lo
    return float(sorted_vals[lo] + frac * (sorted_vals[hi] - sorted_vals[lo]))


def compute_robust_burden_fences(
    counts: Sequence[int],
    caller_floor: float,
    explicit_cutoff: Optional[float] = None,
    stage_tier: str = "filtered",
) -> Dict[str, float]:
    """Compute mean, median, std, p95, max, Tukey outer fence, MAD 5-sigma fence, and active cutoff."""
    if not counts:
        eff = float(explicit_cutoff) if explicit_cutoff is not None else float(caller_floor)
        return {
            "mean": 0.0,
            "median": 0.0,
            "std": 0.0,
            "p95": 0.0,
            "max": 0.0,
            "tukey_outer_fence": 0.0,
            "mad_5sigma_fence": 0.0,
            "outlier_cutoff": eff,
        }
    vals = sorted(float(c) for c in counts)
    n = len(vals)
    mean_v = sum(vals) / n
    med_v = _linear_percentile(vals, 50.0)
    var_v = sum((v - mean_v) ** 2 for v in vals) / n
    std_v = math.sqrt(var_v)
    q25 = _linear_percentile(vals, 25.0)
    q75 = _linear_percentile(vals, 75.0)
    p95 = _linear_percentile(vals, 95.0)
    tukey = q75 + 3.0 * (q75 - q25)
    abs_devs = sorted(abs(v - med_v) for v in vals)
    mad = _linear_percentile(abs_devs, 50.0)
    mad_fence = med_v + 5.0 * 1.4826 * mad

    if explicit_cutoff is not None:
        cutoff = float(explicit_cutoff)
    elif stage_tier == "rare_postmerge":
        # Clinical rare-CNV ceiling (<=50 rare IAF<1% calls) must never be inflated by a noisy batch
        cutoff = float(caller_floor)
    elif n >= 5:
        cutoff = max(float(caller_floor), tukey)
    else:
        cutoff = float(caller_floor)

    return {
        "mean": mean_v,
        "median": med_v,
        "std": std_v,
        "p95": p95,
        "max": vals[-1],
        "tukey_outer_fence": tukey,
        "mad_5sigma_fence": mad_fence,
        "outlier_cutoff": cutoff,
    }


def classify_sample_burden_records(
    per_sample: Dict[str, Dict[str, Any]],
    caller_floor: float,
    outlier_cutoff: float,
    hom_del_cutoff: int = 20,
    del_dup_ratio_cutoff: float = 5.0,
    aneuploidy_chrom_frac: float = 0.70,
    min_scatter_chroms: int = 3,
) -> Dict[str, Any]:
    """
    Classify each sample in `per_sample` (keyed by sample_id -> {total, del, dup, hom_del, chroms})
    into PASS, SUSPECTED_ANEUPLOIDY_OR_LOCALISED, or POOR_QUALITY_LIBRARY_NOISE.
    """
    polarity_min_del = max(10, int(0.5 * float(caller_floor)))

    classifications: List[Dict[str, Any]] = []
    poor_quality_ids: List[str] = []
    aneuploidy_ids: List[str] = []
    hom_del_burst_ids: List[str] = []
    polarity_collapse_ids: List[str] = []

    for s in sorted(per_sample.keys()):
        st = per_sample[s]
        tot = int(st.get("total", 0))
        dels = int(st.get("del", 0))
        dups = int(st.get("dup", 0))
        hom_dels = int(st.get("hom_del", 0))
        chrom_map: Dict[str, int] = st.get("chroms") or {}
        n_chroms = len(chrom_map)
        if chrom_map and tot > 0:
            dom_chrom, dom_cnt = max(chrom_map.items(), key=lambda kv: (kv[1], kv[0]))
            dom_frac = dom_cnt / float(tot)
        else:
            dom_chrom, dom_frac = "NA", 0.0

        dd_ratio = (dels / float(dups)) if dups > 0 else (float("inf") if dels > 0 else 0.0)
        reasons: List[str] = []
        if tot > outlier_cutoff:
            reasons.append(f"EXCESS_BURDEN({tot}>{outlier_cutoff:.1f})")
        if hom_dels > hom_del_cutoff:
            reasons.append(f"HOM_DEL_BURST({hom_dels}>{hom_del_cutoff})")
            hom_del_burst_ids.append(s)
        if dels >= polarity_min_del and (dups == 0 or dd_ratio > del_dup_ratio_cutoff):
            ratio_lbl = "inf" if dd_ratio == float("inf") else f"{dd_ratio:.1f}"
            reasons.append(f"POLARITY_COLLAPSE(DEL:DUP={ratio_lbl})")
            polarity_collapse_ids.append(s)

        if not reasons:
            status = "PASS"
        elif dom_frac >= aneuploidy_chrom_frac and hom_dels <= hom_del_cutoff:
            status = "SUSPECTED_ANEUPLOIDY_OR_LOCALISED"
            aneuploidy_ids.append(s)
        elif n_chroms >= min_scatter_chroms or dom_frac < aneuploidy_chrom_frac:
            status = "POOR_QUALITY_LIBRARY_NOISE"
            poor_quality_ids.append(s)
        else:
            status = "SUSPECTED_ANEUPLOIDY_OR_LOCALISED"
            aneuploidy_ids.append(s)

        classifications.append(
            {
                "sample_id": s,
                "status": status,
                "reasons": ";".join(reasons) if reasons else "PASS",
                "total_calls": tot,
                "del_calls": dels,
                "dup_calls": dups,
                "hom_del_calls": hom_dels,
                "del_dup_ratio": None if dd_ratio == float("inf") else round(dd_ratio, 3),
                "dominant_chrom": dom_chrom,
                "dominant_chrom_frac": round(dom_frac, 4),
                "chroms_affected": n_chroms,
            }
        )

    return {
        "poor_quality_count": len(poor_quality_ids),
        "aneuploidy_review_count": len(aneuploidy_ids),
        "hom_del_burst_count": len(hom_del_burst_ids),
        "polarity_collapse_count": len(polarity_collapse_ids),
        "poor_quality_sample_ids": poor_quality_ids,
        "aneuploidy_sample_ids": aneuploidy_ids,
        "hom_del_cutoff": hom_del_cutoff,
        "del_dup_ratio_cutoff": del_dup_ratio_cutoff,
        "aneuploidy_chrom_frac": aneuploidy_chrom_frac,
        "per_sample": classifications,
    }
