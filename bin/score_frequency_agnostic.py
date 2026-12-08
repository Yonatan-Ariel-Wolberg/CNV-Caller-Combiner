#!/usr/bin/env python3
"""
score_frequency_agnostic.py
==========================
Scores and prioritizes CNVs based entirely on intrinsic biological and functional
constraints, completely independent of external European-dominated frequency databases
(e.g., ClinGen frequency, 1000 Genomes EUR, DGV, gnomAD-SV).

Key Scoring Dimensions (0 - 100 points):
----------------------------------------
1. Gene Constraint & Dosage Sensitivity:
   - High pLI (>= 0.90) or low LOEUF (<= 0.35): +25 points (non-double-counted)
   - ClinGen Haploinsufficiency (exact HI = 3 for DEL/LOSS, or DDD_HI_percent <= 10%): +30 points
   - ClinGen Triplosensitivity (exact TS = 3 for DUP/GAIN): +25 points
   - OMIM Morbid / Disease Gene Overlap (positive values only; excludes 'no'/'false'): +20 points
2. Genomic & Functional Disruption:
   - Exonic / CDS / Whole-gene (txStart-txEnd) coding disruption: +15 points
   - Large structural span (> 100 kb): +10 points
3. Pipeline Caller Concordance:
   - Supported by >= 2 independent algorithms: +10 points
   - Supported by >= 3 independent algorithms: +15 points
4. StrVCTVRE Structural Variant Deleteriousness (when available):
   - >= 0.80: +25 points | >= 0.58: +20 points | >= 0.40: +10 points

Priority Tiers:
---------------
- Tier 1 (High Biological Constraint): Score >= 70
- Tier 2 (Moderate Constraint): Score 40 - 69
- Tier 3 (Low Constraint / Tolerated): Score < 40
"""

import argparse
import gzip
import math
import re
import sys
import numpy as np
import pandas as pd


_MISSING_NUMERIC_STRINGS = {
    "", ".", "-", "no", "false", "f", "n", "na", "nan", "<na>", "none", "null", "benign",
}
_NEGATIVE_BOOL_STRINGS = _MISSING_NUMERIC_STRINGS | {"0"}
# Backward-compatible alias (excluding "0" from numeric parsing via _MISSING_NUMERIC_STRINGS)
_NEGATIVE_STRINGS = _NEGATIVE_BOOL_STRINGS


def parse_args():
    parser = argparse.ArgumentParser(
        description="Score CNVs using frequency-agnostic biological constraint metrics."
    )
    parser.add_argument(
        "--input", "-i",
        required=True,
        help="Input TSV or CSV containing AnnotSV annotations or filtered CNV calls."
    )
    parser.add_argument(
        "--output", "-o",
        required=True,
        help="Output TSV file path for prioritized and scored CNVs."
    )
    parser.add_argument(
        "--min-score",
        type=float,
        default=0.0,
        help="Optional minimum priority score threshold for output rows (default: 0.0)."
    )
    return parser.parse_args()


def parse_numeric_values(val):
    """
    Parse a scalar or AnnotSV semicolon/comma-separated multi-gene field (e.g. '0.99;0.01')
    into a list of finite floats.
    """
    if val is None:
        return []
    if isinstance(val, (int, float, np.number)):
        fv = float(val)
        return [fv] if math.isfinite(fv) else []
    if pd.isna(val):
        return []
    s = str(val).strip()
    if not s or s.lower() in _MISSING_NUMERIC_STRINGS:
        return []
    nums = []
    for tok in re.split(r"[;,|/]+", s):
        t = tok.strip().rstrip("%")
        if not t or t.lower() in _MISSING_NUMERIC_STRINGS:
            continue
        try:
            fv = float(t)
            if math.isfinite(fv):
                nums.append(fv)
        except ValueError:
            continue
    return nums


def get_numeric(val, default=0.0, agg="max"):
    """Safely convert a scalar or multi-gene delimited field to a finite float."""
    nums = parse_numeric_values(val)
    if not nums:
        return default
    return min(nums) if agg == "min" else max(nums)


def _has_exact_clingen_score_3(raw_val, kind="HI"):
    """
    Return True strictly if ClinGen HI/TS score equals exact token '3' (Sufficient evidence
    for haploinsufficiency / triplosensitivity). Never matches ClinGen '30' (AR), '40'
    ('Dosage sensitivity unlikely'), or arbitrary substrings like 'dosage' or '93.0'.
    """
    if raw_val is None or (not isinstance(raw_val, str) and pd.isna(raw_val)):
        return False
    s = str(raw_val).strip()
    if not s or s.lower() in _NEGATIVE_STRINGS:
        return False
    for raw_tok in re.split(r"[;,|]+", s):
        tok = raw_tok.strip()
        if not tok:
            continue
        tok_lower = tok.lower()
        # Explicitly reject ClinGen 40 ("Dosage sensitivity unlikely") and 30 ("Autosomal recessive")
        if "unlikely" in tok_lower or "autosomal recessive" in tok_lower:
            continue
        # Match exact numeric code 3 or 3.0 (never 30, 13, 3.5, 93)
        if re.fullmatch(r"3(?:\.0+)?", tok):
            return True
        if kind == "HI" and "sufficient evidence for haploinsufficiency" in tok_lower:
            return True
        if kind == "TS" and "sufficient evidence for triplosensitivity" in tok_lower:
            return True
        if "sufficient evidence for dosage" in tok_lower:
            return True
    return False


def _has_high_ddd_hi(raw_val):
    """
    Huang et al. / AnnotSV DDD_HI_percent / HI_DDDpercent: lower percentage means higher
    haploinsufficiency probability (<= 10.0% = high-confidence haploinsufficient gene).
    """
    vals = parse_numeric_values(raw_val)
    return any(0.0 <= v <= 10.0 for v in vals)


def _has_positive_omim_morbid(raw_val):
    """Return True strictly when OMIM_morbid/OMIM_ID contains positive morbid evidence (excludes 'no'/'false')."""
    if raw_val is None or (not isinstance(raw_val, str) and pd.isna(raw_val)):
        return False
    s = str(raw_val).strip()
    if not s:
        return False
    for tok in re.split(r"[;,|]+", s):
        t = tok.strip()
        if not t:
            continue
        if t.lower() in _NEGATIVE_STRINGS:
            continue
        return True
    return False


def _parse_acmg_class(raw_val):
    """Parse AnnotSV/ClassifyCNV ACMG classification into integer 1..5, or None if absent/unrecognised."""
    if raw_val is None or (not isinstance(raw_val, str) and pd.isna(raw_val)):
        return None
    s = str(raw_val).strip()
    if not s or s.lower() in _MISSING_NUMERIC_STRINGS:
        return None
    m_pref = re.match(r"^(?:full|split)\s*=\s*(.+)$", s, flags=re.IGNORECASE)
    if m_pref:
        s = m_pref.group(1).strip()
    low = re.sub(r"[\s_]+", " ", s.lower()).strip()
    if low in ("5", "class 5", "pathogenic", "p"):
        return 5
    if low in ("4", "class 4", "likely pathogenic", "lp"):
        return 4
    if low in ("3", "class 3", "vus", "uncertain significance", "variant of uncertain significance"):
        return 3
    if low in ("2", "class 2", "likely benign", "lb"):
        return 2
    if low in ("1", "class 1", "benign", "b"):
        return 1
    try:
        fv = float(s)
        if math.isfinite(fv) and fv.is_integer() and 1 <= int(fv) <= 5:
            return int(fv)
    except (ValueError, OverflowError):
        pass
    return None


def _sniff_delimiter(path):
    """Detect tab vs comma delimiter across .tsv, .txt, .csv, and .gz inputs."""
    lower = str(path).lower()
    if lower.endswith((".tsv", ".tsv.gz", ".bed", ".bed.gz")) or ".tsv." in lower:
        return "\t"
    opener = gzip.open if lower.endswith(".gz") else open
    try:
        with opener(path, "rt", encoding="utf-8-sig", errors="replace") as fh:
            for line in fh:
                if line.strip():
                    if "\t" in line and line.count("\t") >= line.count(","):
                        return "\t"
                    if "," in line:
                        return ","
                    break
    except OSError:
        pass
    return "," if lower.endswith((".csv", ".csv.gz")) else "\t"


def _first_present(row, keys):
    lower_map = None
    for k in keys:
        actual_key = k if k in row else None
        if actual_key is None:
            if lower_map is None:
                lower_map = {str(rk).lower(): rk for rk in (row.index if hasattr(row, "index") else row.keys())}
            actual_key = lower_map.get(str(k).lower())
        if actual_key is not None and row[actual_key] is not None:
            v = row[actual_key]
            if isinstance(v, str):
                if v.strip() != "":
                    return v
            elif not pd.isna(v):
                return v
    return None


def calculate_variant_score(row):
    """
    Computes a 0-100 constraint-based priority score for a single variant annotation.
    Does not use external population allele frequencies.
    """
    score = 0.0
    reasons = []

    # 1. Variant Type (DEL/LOSS vs DUP/GAIN)
    sv_type = str(_first_present(row, ["SV_type", "svtype", "SVTYPE"]) or "").upper()
    is_del = ("DEL" in sv_type) or ("LOSS" in sv_type)
    is_dup = ("DUP" in sv_type) or ("GAIN" in sv_type)

    # 2. Gene Constraint: High pLI (>= 0.90) OR Low LOEUF (<= 0.35) -> +25 pts (non-double-counted)
    pli = get_numeric(_first_present(row, ["gnomAD_pLI", "pLI", "ExAC_pLI", "pLI_ExAC"]), np.nan, agg="max")
    loeuf = get_numeric(_first_present(row, ["LOEUF", "oe_lof_upper", "gnomAD_LOEUF"]), np.nan, agg="min")
    high_pli = (not np.isnan(pli)) and pli >= 0.90
    low_loeuf = (not np.isnan(loeuf)) and loeuf <= 0.35
    if high_pli or low_loeuf:
        score += 25.0
        parts = []
        if high_pli:
            parts.append(f"High_pLI({pli:.2f})")
        if low_loeuf:
            parts.append(f"Low_LOEUF({loeuf:.2f})")
        reasons.append("+".join(parts))

    # 3. ClinGen Dosage Sensitivity (exact HI=3 / DDD_HI_percent<=10% for DEL; exact TS=3 for DUP)
    hi_raw = _first_present(row, ["ClinGen_HI", "HI"])
    ddd_hi_raw = _first_present(row, ["DDD_HI_percent", "HI_DDDpercent"])
    if is_del and (_has_exact_clingen_score_3(hi_raw, kind="HI") or _has_high_ddd_hi(ddd_hi_raw)):
        score += 30.0
        reasons.append("ClinGen_Haploinsufficient_Loss")

    ts_raw = _first_present(row, ["ClinGen_TS", "TS"])
    if is_dup and _has_exact_clingen_score_3(ts_raw, kind="TS"):
        score += 25.0
        reasons.append("ClinGen_Triplosensitive_Gain")

    # 4. OMIM Morbid / Known Disease Gene Overlap (excludes bare OMIM_ID which exists for non-morbid genes)
    omim_raw = _first_present(row, ["OMIM_morbid", "OMIM_morbid_candidate", "Phenotype"])
    if _has_positive_omim_morbid(omim_raw):
        score += 20.0
        gene = str(_first_present(row, ["Gene_name", "gene", "OVERLAPPED_GENES"]) or "")
        reasons.append(f"OMIM_Morbid_Gene({gene})")

    # 5. Multi-Caller Agreement (Concordance across CANOES, CLAMMS, XHMM, etc.)
    caller_count = get_numeric(_first_present(row, ["caller_count", "num_callers", "NUM_TOOLS", "CONCORDANCE"]), 1.0, agg="max")
    if caller_count >= 3:
        score += 15.0
        reasons.append(f"MultiCaller_Concordance({int(caller_count)}_callers)")
    elif caller_count >= 2:
        score += 10.0
        reasons.append(f"MultiCaller_Concordance({int(caller_count)}_callers)")

    # 6. Exonic / CDS / Whole-Gene Coding Disruption (including AnnotSV 'txStart-txEnd')
    location = str(_first_present(row, ["Location", "location"]) or "").lower()
    if any(tok in location for tok in ("cds", "exon", "tx-overlap", "txstart-txend", "whole-gene", "5'utr-3'utr")):
        score += 15.0
        reasons.append("Coding_Sequence_Disrupted")

    # 7. Large structural span (> 100 kb); use max(|v|) across multi-valued negative SVLEN strings
    span_vals = parse_numeric_values(_first_present(row, ["SV_length", "SVLEN", "SIZE_BP"]))
    if span_vals:
        span_bp = max(abs(v) for v in span_vals)
    else:
        span_bp = np.nan
        s_pos = get_numeric(_first_present(row, ["SV_start", "POS", "start"]), np.nan, agg="min")
        e_pos = get_numeric(_first_present(row, ["SV_end", "END", "end"]), np.nan, agg="max")
        if not np.isnan(s_pos) and not np.isnan(e_pos):
            span_bp = abs(e_pos - s_pos)
    if not np.isnan(span_bp) and span_bp > 100_000:
        score += 10.0
        reasons.append(f"Large_Structural_Span({int(span_bp)}bp)")

    # 8. StrVCTVRE Structural Variant Deleteriousness (Sharo et al. 2021)
    strvctvre = get_numeric(_first_present(row, ["StrVCTVRE_score", "strvctvre_score"]), np.nan, agg="max")
    if not np.isnan(strvctvre):
        if strvctvre >= 0.80:
            score += 25.0
            reasons.append(f"StrVCTVRE_HighDeleterious({strvctvre:.2f})")
        elif strvctvre >= 0.58:
            score += 20.0
            reasons.append(f"StrVCTVRE_PathogenicThreshold({strvctvre:.2f})")
        elif strvctvre >= 0.40:
            score += 10.0
            reasons.append(f"StrVCTVRE_Moderate({strvctvre:.2f})")

    # 9. Clinical ACMG Pathogenicity Safety Floor (prevents ACMG 5/4 calls with missing/corrupt
    #    constraint metrics such as pLI=Inf from silently dropping to 0.0 / Tier 3)
    acmg_class = _parse_acmg_class(_first_present(row, ["ACMG_class", "ACMG_CLASS", "CLASSIFYCNV_CLASS"]))
    if acmg_class == 5:
        score = max(score, 70.0)
        reasons.append("ACMG_Class_5_Pathogenic")
    elif acmg_class == 4:
        score = max(score, 55.0)
        reasons.append("ACMG_Class_4_Likely_Pathogenic")

    # Cap score at 100 (and guard against non-finite propagation)
    final_score = min(100.0, max(0.0, score)) if math.isfinite(score) else 0.0

    # Assign clinical constraint tier
    if final_score >= 70.0:
        tier = "Tier 1: High Biological Constraint"
    elif final_score >= 40.0:
        tier = "Tier 2: Moderate Constraint"
    else:
        tier = "Tier 3: Low Constraint / Tolerated"

    criteria_str = "; ".join(reasons) if reasons else "No_High_Constraint_Features"
    return final_score, tier, criteria_str


def main():
    args = parse_args()

    sep = _sniff_delimiter(args.input)

    try:
        df = pd.read_csv(args.input, sep=sep, encoding="utf-8-sig", low_memory=False)
    except Exception as e:
        sys.exit(f"Error reading input file {args.input}: {e}")

    if df.empty:
        cols = list(df.columns) + ["Biological_Priority_Score", "Priority_Tier", "Biological_Criteria"]
        empty_out = pd.DataFrame(columns=cols)
        empty_out.to_csv(args.output, sep="\t", index=False)
        print(f"[INFO] Input file {args.input} was empty. Created empty template at {args.output}")
        return

    scores, tiers, criteria = [], [], []
    for _, row in df.iterrows():
        s, t, c = calculate_variant_score(row)
        scores.append(s)
        tiers.append(t)
        criteria.append(c)

    df["Biological_Priority_Score"] = scores
    df["Priority_Tier"] = tiers
    df["Biological_Criteria"] = criteria

    df = df.sort_values(by="Biological_Priority_Score", ascending=False)

    if args.min_score > 0.0:
        df = df[df["Biological_Priority_Score"] >= args.min_score]

    df.to_csv(args.output, sep="\t", index=False)
    print(f"[SUCCESS] Scored {len(df)} variants. Output saved to {args.output}")


if __name__ == "__main__":
    main()
