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
   - High pLI (>= 0.90) or low LOEUF (<= 0.35) or AnnotSV LOEUF_bin == 0: +25 points (non-double-counted)
   - ClinGen Haploinsufficiency (exact HI = 3 for DEL/LOSS, or DDD_HI_percent <= 10%): +30 points
   - ClinGen Triplosensitivity (exact TS = 3 for DUP/GAIN): +25 points
   - Collins et al. (Cell 2022) Dosage Sensitivity (when --dosage-scores supplied, non-double-counted
     with ClinGen HI=3/TS=3):
       * pHaplo >= 0.86 (DEL): +25 points | 0.55 <= pHaplo < 0.86 (DEL): +10 points
       * pTriplo >= 0.94 (DUP): +25 points | 0.68 <= pTriplo < 0.94 (DUP): +10 points
   - EBI Gene2Phenotype DDG2P (when --ddg2p supplied; definitive/strong curations):
       * Monoallelic/X-linked LoF / absent-gene-product match (DEL): +15 points
       * Increased-gene-product / dosage-gain match (DUP): +15 points
       * Biallelic LoF carrier flag (DEL): +5 points (flags potential compound-het / recessive locus)
   - OMIM Morbid / Disease Gene Overlap (positive values only; excludes 'no'/'false'): +20 points
2. Genomic & Functional Disruption:
   - Exonic / CDS / Whole-gene (txStart-txEnd) coding disruption (including AnnotSV split-row
     aggregation onto full-mode rows via AnnotSV_ID, Overlapped_CDS_percent > 0, or Frameshift): +15 points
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
import csv
import gzip
import math
import re
import sys
import numpy as np
import pandas as pd


# =============================================================================
# FREQUENCY-AGNOSTIC BIOLOGICAL CONSTRAINT SCORING (ZERO ML CIRCULARITY)
# =============================================================================
# Clinical rationale for underrepresented African cohorts (e.g. DDD-Africa):
#   Conventional clinical CNV annotators (AnnotSV, ClassifyCNV) rely heavily on
#   external population frequency catalogues (gnomAD-SV, DGV, 1000 Genomes EUR)
#   that drastically under-sample African genomic diversity. As a result, true
#   pathogenic CNVs lacking well-characterised frequency context can be downgraded
#   to VUS (Class 3), while benign population-specific variants receive uneven
#   penalties.
#
#   This downstream Stage 9/14 scorer operates completely independently of external
#   allele-frequency databases and ranks variants purely on intrinsic evolutionary
#   constraint, dosage sensitivity, developmental-disorder mechanism, exonic
#   disruption, and StrVCTVRE deleteriousness on a capped [0, 100] scale.
#
# Zero ML circularity invariant:
#   Stage 7 CatBoost (train_predict_catboost.py) strictly quarantines
#   'strvctvre_score' and 'biological_priority_score' from training so analytical
#   validity remains 100% blind to clinical pathogenicity priors; those biological
#   priors enter the pipeline ONLY here, during clinical triage.
# =============================================================================

# String tokens treated as missing values during numeric parsing (note: '0' remains a valid number).
_MISSING_NUMERIC_STRINGS = {
    "", ".", "-", "no", "false", "f", "n", "na", "nan", "<na>", "none", "null", "benign",
}
# Extended falsy set used strictly for boolean/categorical disease flags (excludes '0').
_NEGATIVE_BOOL_STRINGS = _MISSING_NUMERIC_STRINGS | {"0"}
# Backward-compatible alias (excluding "0" from numeric parsing via _MISSING_NUMERIC_STRINGS).
_NEGATIVE_STRINGS = _NEGATIVE_BOOL_STRINGS

# Published Collins et al. (Cell 2022) high-confidence autosomal dosage-sensitivity thresholds.
COLLINS_PHAPLO_HIGH = 0.86
COLLINS_PHAPLO_MOD = 0.55
COLLINS_PTRIPLO_HIGH = 0.94
COLLINS_PTRIPLO_MOD = 0.68

# Restrict DDG2P weighting to curated high-confidence developmental-disorder gene-disease links.
_DDG2P_HIGH_CONFIDENCE = {"definitive", "strong", "confirmed", "probable"}
# AnnotSV Location tokens indicating coding-sequence or whole-gene transcript disruption.
_CODING_LOCATION_TOKENS = ("cds", "exon", "tx-overlap", "txstart-txend", "whole-gene", "5'utr-3'utr")


def parse_args():
    """Parse CLI arguments for frequency-agnostic biological constraint scoring."""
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
    parser.add_argument(
        "--dosage-scores",
        default=None,
        help="Optional Collins et al. (Cell 2022) pHaplo/pTriplo TSV or TSV.gz table."
    )
    parser.add_argument(
        "--ddg2p",
        default=None,
        help="Optional EBI Gene2Phenotype DDG2P CSV/TSV (or .gz) developmental-disorder table."
    )
    parser.add_argument(
        "--annotation-mode",
        choices=["all", "full"],
        default="all",
        help="Rows to emit after aggregating split-row coding evidence: 'all' (default) or 'full' only."
    )
    return parser.parse_args()


def parse_numeric_values(val):
    """
    Parse a scalar or AnnotSV semicolon/comma-separated multi-gene field (e.g. '0.99;0.01')
    into a list of finite floats.
    """
    # Fast-path scalar numbers and guard against Inf/NaN propagation from corrupt columns.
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
    # Split multi-gene delimited annotations and strip trailing '%' units before float conversion.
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
    # Aggregate multi-gene fields conservatively (min for LOEUF/DDD_HI, max for pLI/scores).
    return min(nums) if agg == "min" else max(nums)


# =============================================================================
# STRICT CLINGEN DOSAGE-SENSITIVITY PARSING (EXACT CODE '3' ONLY)
# =============================================================================
# ClinGen uses integer dosage codes with completely different clinical meanings:
#   - 3  = Sufficient evidence for haploinsufficiency (HI) or triplosensitivity (TS)
#   - 30 = Gene associated with autosomal recessive phenotype (NOT dominant HI/TS)
#   - 40 = Dosage sensitivity unlikely (benign dosage tolerance)
# Naive substring matching ('3' in value) falsely awards +30 points to recessive
# code '30' or float percentages like '93.0'. We therefore split multi-gene
# cells and require exact regex equality against '3' / '3.0' (or explicit
# ClinGen sufficient-evidence text) after rejecting 'unlikely' / 'recessive'.
# =============================================================================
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
    # Inspect each multi-gene token independently so a single HI=3/TS=3 gene triggers credit.
    for raw_tok in re.split(r"[;,|]+", s):
        tok = raw_tok.strip()
        if not tok:
            continue
        tok_lower = tok.lower()
        # Explicitly reject ClinGen 40 ("Dosage sensitivity unlikely") and 30 ("Autosomal recessive").
        if "unlikely" in tok_lower or "autosomal recessive" in tok_lower:
            continue
        # Match exact numeric code 3 or 3.0 (never 30, 13, 3.5, 93).
        if re.fullmatch(r"3(?:\.0+)?", tok):
            return True
        # Also accept verbose ClinGen descriptive labels matching the requested polarity.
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
    # Check whether any overlapped gene falls within the top 10% haploinsufficiency rank.
    vals = parse_numeric_values(raw_val)
    return any(0.0 <= v <= 10.0 for v in vals)


def _has_positive_omim_morbid(raw_val):
    """Return True strictly when OMIM_morbid/OMIM_ID contains positive morbid evidence (excludes 'no'/'false')."""
    if raw_val is None or (not isinstance(raw_val, str) and pd.isna(raw_val)):
        return False
    s = str(raw_val).strip()
    if not s:
        return False
    # Return True as soon as any non-empty, non-falsy morbid phenotype token is encountered.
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
    # Strip AnnotSV v3 mode prefixes such as 'full=5' or 'split=4' before matching.
    m_pref = re.match(r"^(?:full|split)\s*=\s*(.+)$", s, flags=re.IGNORECASE)
    if m_pref:
        s = m_pref.group(1).strip()
    # Normalise spaces and underscores to match both AnnotSV and ClassifyCNV ACMG labels.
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
    # Accept numeric float strings such as '5.0' strictly within the valid 1..5 ACMG scale.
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
    # Short-circuit on known tab-delimited bioinformatics extensions.
    if lower.endswith((".tsv", ".tsv.gz", ".bed", ".bed.gz")) or ".tsv." in lower:
        return "\t"
    opener = gzip.open if lower.endswith(".gz") else open
    # Sample the first non-empty header line to decide between tab and comma separation.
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
    """Return the first non-empty, non-NaN value matching any candidate column alias (case-insensitively)."""
    lower_map = None
    for k in keys:
        actual_key = k if k in row else None
        # Build a lazy lowercase header lookup only if the exact key name is absent.
        if actual_key is None:
            if lower_map is None:
                lower_map = {str(rk).lower(): rk for rk in (row.index if hasattr(row, "index") else row.keys())}
            actual_key = lower_map.get(str(k).lower())
        if actual_key is not None and row[actual_key] is not None:
            v = row[actual_key]
            # Treat blank whitespace strings and pandas NaNs as absent so fallback aliases are checked.
            if isinstance(v, str):
                if v.strip() != "":
                    return v
            elif not pd.isna(v):
                return v
    return None


def _extract_gene_symbols(raw_val):
    """Split a semicolon/comma/pipe-delimited gene list into unique uppercase HGNC tokens."""
    if raw_val is None or (not isinstance(raw_val, str) and pd.isna(raw_val)):
        return []
    s = str(raw_val).strip()
    if not s or s.lower() in _MISSING_NUMERIC_STRINGS:
        return []
    # Deduplicate uppercase HGNC symbols while preserving their original annotation order.
    seen = set()
    genes = []
    for tok in re.split(r"[;,|]+", s):
        g = tok.strip().upper()
        if not g or g.lower() in _MISSING_NUMERIC_STRINGS:
            continue
        if g not in seen:
            seen.add(g)
            genes.append(g)
    return genes


def load_dosage_sensitivity_scores(path):
    """
    Load Collins et al. (Cell 2022) gene-level pHaplo / pTriplo dosage sensitivity scores
    from TSV/CSV (plain or .gz). Returns dict: UPPER_GENE -> (pHaplo, pTriplo).
    """
    if not path:
        return {}
    sep = _sniff_delimiter(path)
    opener = gzip.open if str(path).lower().endswith(".gz") else open
    dosage_map = {}
    with opener(path, "rt", encoding="utf-8-sig", errors="replace") as fh:
        # Read the first non-blank line as the column header, stripping any leading '#'.
        header_line = None
        for line in fh:
            if line.strip():
                header_line = line.lstrip("#").rstrip("\r\n")
                break
        if not header_line:
            return {}
        # Locate gene, pHaplo, and pTriplo indices across published table header variants.
        headers = [h.strip() for h in header_line.split(sep)]
        h_lower = {h.lower(): idx for idx, h in enumerate(headers)}
        gene_idx = next((h_lower[k] for k in ("gene", "gene_name", "gene_symbol", "symbol", "hgnc_symbol") if k in h_lower), 0)
        phaplo_idx = next((h_lower[k] for k in ("phaplo", "p_haplo") if k in h_lower), None)
        ptriplo_idx = next((h_lower[k] for k in ("ptriplo", "p_triplo") if k in h_lower), None)
        if phaplo_idx is None and ptriplo_idx is None:
            raise ValueError(f"Dosage sensitivity file {path} is missing pHaplo/pTriplo columns: {headers}")

        reader = csv.reader(fh, delimiter=sep)
        for fields in reader:
            if not fields or len(fields) <= gene_idx:
                continue
            gene = fields[gene_idx].strip().upper()
            if not gene or gene.startswith("#"):
                continue
            # Validate probability bounds [0, 1] for both pHaplo and pTriplo before storing.
            ph = np.nan
            pt = np.nan
            if phaplo_idx is not None and phaplo_idx < len(fields):
                try:
                    fv = float(fields[phaplo_idx].strip())
                    if math.isfinite(fv) and 0.0 <= fv <= 1.0:
                        ph = fv
                except ValueError:
                    pass
            if ptriplo_idx is not None and ptriplo_idx < len(fields):
                try:
                    fv = float(fields[ptriplo_idx].strip())
                    if math.isfinite(fv) and 0.0 <= fv <= 1.0:
                        pt = fv
                except ValueError:
                    pass
            # Merge duplicate gene entries by retaining the maximum probability per dosage axis.
            if not (np.isnan(ph) and np.isnan(pt)):
                prev = dosage_map.get(gene)
                if prev is None:
                    dosage_map[gene] = (ph, pt)
                else:
                    ph_merged = ph if np.isnan(prev[0]) else (prev[0] if np.isnan(ph) else max(prev[0], ph))
                    pt_merged = pt if np.isnan(prev[1]) else (prev[1] if np.isnan(pt) else max(prev[1], pt))
                    dosage_map[gene] = (ph_merged, pt_merged)
    return dosage_map


def load_ddg2p(path):
    """
    Load EBI Gene2Phenotype DDG2P curations (supports both G2P v3 and legacy DDG2P CSV/TSV,
    plain or .gz). Retains strictly definitive/strong/confirmed/probable entries.
    Returns dict: UPPER_GENE -> set of mechanism flags in
    {'monoallelic_lof', 'biallelic_lof', 'dosage_gain', 'curated_dd'}.
    """
    if not path:
        return {}
    sep = _sniff_delimiter(path)
    opener = gzip.open if str(path).lower().endswith(".gz") else open
    ddg2p_map = {}
    with opener(path, "rt", encoding="utf-8-sig", errors="replace", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=sep)
        if not reader.fieldnames:
            return {}
        # Resolve column aliases spanning legacy DDG2P exports and G2P v3 schemas.
        col_map = {c.strip().lower(): c for c in reader.fieldnames if c}
        gene_col = next((col_map[k] for k in ("gene symbol", "gene_symbol", "gene", "hgnc_symbol") if k in col_map), None)
        prev_col = next((col_map[k] for k in ("previous gene symbols", "prev symbols", "prev_symbols") if k in col_map), None)
        conf_col = next((col_map[k] for k in ("confidence", "ddd category", "confidence category") if k in col_map), None)
        allelic_col = next((col_map[k] for k in ("allelic requirement", "allelic_requirement") if k in col_map), None)
        cons_col = next((col_map[k] for k in ("variant consequence", "mutation consequence", "consequence") if k in col_map), None)
        mech_col = next((col_map[k] for k in ("molecular mechanism", "molecular_mechanism") if k in col_map), None)
        if gene_col is None:
            raise ValueError(f"DDG2P file {path} is missing a gene symbol column: {reader.fieldnames}")

        for row in reader:
            # Skip limited/moderate/refuted curations when a confidence column is available.
            if conf_col:
                conf = str(row.get(conf_col, "") or "").strip().lower()
                if conf not in _DDG2P_HIGH_CONFIDENCE:
                    continue
            primary = str(row.get(gene_col, "") or "").strip().upper()
            if not primary:
                continue
            # Index previous HGNC aliases alongside the primary symbol to catch older AnnotSV gene names.
            symbols = [primary]
            if prev_col:
                for p_sym in re.split(r"[;,|]+", str(row.get(prev_col, "") or "")):
                    ps = p_sym.strip().upper()
                    if ps and ps not in symbols:
                        symbols.append(ps)

            # Classify allelic requirement and loss-of-function vs dosage-gain disease mechanisms.
            allelic = str(row.get(allelic_col, "") or "").strip().lower() if allelic_col else ""
            cons = str(row.get(cons_col, "") or "").strip().lower() if cons_col else ""
            mech = str(row.get(mech_col, "") or "").strip().lower() if mech_col else ""

            is_lof = (
                ("loss of function" in mech)
                or ("loss of function" in cons)
                or ("absent gene product" in cons)
                or ("decreased gene product" in cons)
            )
            is_gain_dosage = (
                ("increased gene product" in cons)
                or ("increased gene dosage" in cons)
                or ("triplosensitiv" in cons)
                or ("increased gene dosage" in mech)
            )
            is_monoallelic = any(tok in allelic for tok in ("monoallelic", "hemizygous", "x-linked", "imprinted", "both"))
            is_biallelic = "biallelic" in allelic

            # Union mechanism flags across multiple DDG2P phenotype rows for the same gene.
            flags = {"curated_dd"}
            if is_lof:
                if is_monoallelic:
                    flags.add("monoallelic_lof")
                if is_biallelic:
                    flags.add("biallelic_lof")
            if is_gain_dosage:
                flags.add("dosage_gain")

            for sym in symbols:
                ddg2p_map.setdefault(sym, set()).update(flags)
    return ddg2p_map


def _row_has_coding_disruption(row):
    """Return True if a single AnnotSV/CNV row carries direct exonic/CDS/frameshift disruption evidence."""
    # Check Location descriptors first (e.g. exon, CDS, txStart-txEnd).
    location = str(_first_present(row, ["Location", "location"]) or "").lower()
    if any(tok in location for tok in _CODING_LOCATION_TOKENS):
        return True
    # Fall back to quantitative CDS overlap percentage, length, or explicit frameshift flag.
    cds_pct = get_numeric(_first_present(row, ["Overlapped_CDS_percent", "overlapped_cds_percent"]), np.nan, agg="max")
    if not np.isnan(cds_pct) and cds_pct > 0.0:
        return True
    cds_len = get_numeric(_first_present(row, ["Overlapped_CDS_length", "overlapped_cds_length"]), np.nan, agg="max")
    if not np.isnan(cds_len) and cds_len > 0.0:
        return True
    fs = str(_first_present(row, ["Frameshift", "frameshift"]) or "").strip().lower()
    if fs in ("yes", "true", "1"):
        return True
    return False


# =============================================================================
# ANNOTSV v3.x SPLIT-ROW CODING-SEQUENCE AGGREGATION
# =============================================================================
# AnnotSV emits two paired views for each CNV sharing an identical AnnotSV_ID:
#   1. 'full' row : one summary row per CNV spanning all overlapped genes, where
#      AnnotSV deliberately leaves gene-specific Location, Overlapped_CDS_percent,
#      Overlapped_CDS_length, and Frameshift columns BLANK.
#   2. 'split' rows: one row per overlapped gene carrying the exact exonic/CDS
#      disruption coordinates for that transcript.
# Scanning split rows first builds the set of AnnotSV_IDs with proven coding
# disruption so full-mode clinical summaries inherit the +15 pt coding credit
# accurately even when '--annotation-mode full' strips split rows afterwards.
# =============================================================================
def _collect_split_coding_ids(df):
    """
    In AnnotSV v3.x outputs, full-mode rows leave Location/Overlapped_CDS_percent blank while
    gene-level split rows of the same AnnotSV_ID carry the coding overlap evidence. Return the
    set of AnnotSV_IDs supported by at least one coding-disrupting split row.
    """
    if "AnnotSV_ID" not in df.columns or "Annotation_mode" not in df.columns:
        return set()
    # Scan only split-mode rows so full-mode scoring inherits exonic/CDS disruption cleanly.
    split_df = df[df["Annotation_mode"].astype(str).str.strip().str.lower() == "split"]
    coding_ids = set()
    for _, row in split_df.iterrows():
        if _row_has_coding_disruption(row):
            aid = str(row["AnnotSV_ID"]).strip()
            if aid:
                coding_ids.add(aid)
    return coding_ids


# =============================================================================
# COMPOSITE 0-100 FREQUENCY-AGNOSTIC SCORING RUBRIC & NON-DOUBLE-COUNTING RULES
# =============================================================================
# Combines nine orthogonal clinical/functional evidence axes onto [0, 100]:
#   1. Evolutionary LoF constraint (+25 max, non-double-counted):
#        pLI >= 0.90 OR LOEUF <= 0.35 OR AnnotSV LOEUF_bin == 0.
#        Because pLI and LOEUF measure the same underlying purifying selection
#        against truncating variants, triggering multiple metrics still caps
#        at +25 pts so correlated gene-constraint fields cannot inflate the tier.
#   2. Polarity-strict ClinGen dosage sensitivity:
#        DEL/LOSS: exact HI = 3 or DDD_HI_percent <= 10% (+30 pts).
#        DUP/GAIN: exact TS = 3 (+25 pts).
#   3. Collins et al. (Cell 2022) pHaplo / pTriplo genome-wide dosage scores:
#        DEL: pHaplo >= 0.86 (+25) or >= 0.55 (+10);
#        DUP: pTriplo >= 0.94 (+25) or >= 0.68 (+10).
#        Non-double-counted with ClinGen HI=3/TS=3, yet always exported into
#        auxiliary output columns for full clinician transparency.
#   4. EBI Gene2Phenotype DDG2P (definitive/strong curations only):
#        DEL monoallelic/X-linked LoF (+15) > DEL biallelic recessive carrier (+5);
#        DUP increased-dosage / triplosensitivity (+15).
#   5. OMIM morbid disease gene overlap (+20; rejects bare non-morbid OMIM IDs).
#   6. Pipeline multi-caller concordance: k >= 3 (+15) or k >= 2 (+10).
#   7. Coding-sequence (CDS / exon / frameshift) disruption (+15, split-aware).
#   8. Large genomic structural span > 100 kb (+10).
#   9. StrVCTVRE v1.10 exon deleteriousness: >= 0.80 (+25), >= 0.58 (+20), >= 0.40 (+10).
#  10. ACMG Class 5 (>= 70 -> Tier 1) & Class 4 (>= 55 -> upper Tier 2) safety
#      floor preventing known pathogenic calls with missing/corrupt gene scores
#      from ever dropping silently into Tier 3.
# =============================================================================
def calculate_variant_score(row, dosage_map=None, ddg2p_map=None, split_coding_ids=None, return_details=False):
    """
    Computes a 0-100 constraint-based priority score for a single variant annotation.
    Does not use external population allele frequencies.
    """
    score = 0.0
    reasons = []

    # 1. Variant Type (DEL/LOSS vs DUP/GAIN) and overlapped HGNC gene list.
    # Polarity separation guarantees haploinsufficiency scores apply strictly to
    # deletions while triplosensitivity/dosage-gain scores apply strictly to gains.
    sv_type = str(_first_present(row, ["SV_type", "svtype", "SVTYPE"]) or "").upper()
    is_del = ("DEL" in sv_type) or ("LOSS" in sv_type)
    is_dup = ("DUP" in sv_type) or ("GAIN" in sv_type)
    genes = _extract_gene_symbols(_first_present(row, ["Gene_name", "gene", "OVERLAPPED_GENES"]))

    # 2. Gene Constraint: High pLI (>= 0.90) OR Low LOEUF (<= 0.35) OR AnnotSV LOEUF_bin == 0
    #    -> +25 pts (non-double-counted across correlated LoF constraint metrics).
    #    Note: multi-gene CNVs use max(pLI) and min(LOEUF / LOEUF_bin) so the single
    #    most constrained gene disrupted by the variant drives clinical priority.
    pli = get_numeric(_first_present(row, ["gnomAD_pLI", "pLI", "ExAC_pLI", "pLI_ExAC"]), np.nan, agg="max")
    loeuf = get_numeric(_first_present(row, ["LOEUF", "oe_lof_upper", "gnomAD_LOEUF"]), np.nan, agg="min")
    loeuf_bin = get_numeric(_first_present(row, ["LOEUF_bin", "loeuf_bin"]), np.nan, agg="min")
    high_pli = (not np.isnan(pli)) and pli >= 0.90
    low_loeuf = (not np.isnan(loeuf)) and loeuf <= 0.35
    top_loeuf_bin = (not np.isnan(loeuf_bin)) and (0.0 <= loeuf_bin <= 0.0)
    # Award at most +25 pts for loss-of-function gene constraint even if multiple metrics trigger.
    if high_pli or low_loeuf or top_loeuf_bin:
        score += 25.0
        parts = []
        if high_pli:
            parts.append(f"High_pLI({pli:.2f})")
        if low_loeuf:
            parts.append(f"Low_LOEUF({loeuf:.2f})")
        elif top_loeuf_bin:
            parts.append("Low_LOEUF_Bin(0)")
        reasons.append("+".join(parts))

    # 3. ClinGen Dosage Sensitivity (exact HI=3 / DDD_HI_percent<=10% for DEL; exact TS=3 for DUP).
    #    Haploinsufficiency applies strictly to deletions and triplosensitivity strictly to duplications.
    hi_raw = _first_present(row, ["ClinGen_HI", "HI"])
    ddd_hi_raw = _first_present(row, ["DDD_HI_percent", "HI_DDDpercent"])
    has_clingen_hi = is_del and (_has_exact_clingen_score_3(hi_raw, kind="HI") or _has_high_ddd_hi(ddd_hi_raw))
    if has_clingen_hi:
        score += 30.0
        reasons.append("ClinGen_Haploinsufficient_Loss")

    # Award +25 pts for ClinGen triplosensitivity (exact TS=3) on copy-number gains.
    ts_raw = _first_present(row, ["ClinGen_TS", "TS"])
    has_clingen_ts = is_dup and _has_exact_clingen_score_3(ts_raw, kind="TS")
    if has_clingen_ts:
        score += 25.0
        reasons.append("ClinGen_Triplosensitive_Gain")

    # 3b. Collins et al. (Cell 2022) genome-wide dosage sensitivity (pHaplo / pTriplo).
    #     Extends dosage annotation beyond the curated ClinGen subset to ~18,600
    #     autosomal protein-coding genes. Non-double-counted against ClinGen HI=3 / TS=3,
    #     but always recorded in Collins_pHaplo_Max / Collins_pTriplo_Max output columns.
    max_phaplo = np.nan
    max_phaplo_gene = ""
    max_ptriplo = np.nan
    max_ptriplo_gene = ""
    collins_flags = []
    if dosage_map and genes:
        # Take the most dosage-sensitive overlapped gene along each polarity axis.
        for g in genes:
            pair = dosage_map.get(g)
            if pair is None:
                continue
            ph, pt = pair
            if not np.isnan(ph) and (np.isnan(max_phaplo) or ph > max_phaplo):
                max_phaplo = ph
                max_phaplo_gene = g
            if not np.isnan(pt) and (np.isnan(max_ptriplo) or pt > max_ptriplo):
                max_ptriplo = pt
                max_ptriplo_gene = g

        # Credit pHaplo on deletions only when ClinGen HI=3 has not already awarded dosage points.
        if is_del and not np.isnan(max_phaplo):
            if max_phaplo >= COLLINS_PHAPLO_HIGH:
                flag = f"Collins_pHaplo_HI({max_phaplo_gene}={max_phaplo:.2f})"
                collins_flags.append(flag)
                if not has_clingen_hi:
                    score += 25.0
                    reasons.append(flag)
            elif max_phaplo >= COLLINS_PHAPLO_MOD:
                flag = f"Collins_pHaplo_Moderate({max_phaplo_gene}={max_phaplo:.2f})"
                collins_flags.append(flag)
                if not has_clingen_hi:
                    score += 10.0
                    reasons.append(flag)

        # Credit pTriplo on duplications only when ClinGen TS=3 has not already awarded dosage points.
        if is_dup and not np.isnan(max_ptriplo):
            if max_ptriplo >= COLLINS_PTRIPLO_HIGH:
                flag = f"Collins_pTriplo_TS({max_ptriplo_gene}={max_ptriplo:.2f})"
                collins_flags.append(flag)
                if not has_clingen_ts:
                    score += 25.0
                    reasons.append(flag)
            elif max_ptriplo >= COLLINS_PTRIPLO_MOD:
                flag = f"Collins_pTriplo_Moderate({max_ptriplo_gene}={max_ptriplo:.2f})"
                collins_flags.append(flag)
                if not has_clingen_ts:
                    score += 10.0
                    reasons.append(flag)

    # 3c. EBI Gene2Phenotype DDG2P definitive/strong developmental disorder mechanism matching.
    #     Matches variant polarity directly against curated paediatric disease mechanisms:
    #     monoallelic/X-linked LoF deletions receive +15 pts, recessive biallelic LoF deletions
    #     receive a +5 pt carrier flag (alerting MDT reviewers to check for a second trans SNV),
    #     and increased-dosage / triplosensitive duplications receive +15 pts.
    ddg2p_matched_genes = []
    ddg2p_mech_flags = []
    if ddg2p_map and genes:
        mono_lof_genes = []
        bi_lof_genes = []
        gain_dosage_genes = []
        # Walk all overlapped HGNC symbols and partition curated DDG2P hits by disease mechanism.
        for g in genes:
            gflags = ddg2p_map.get(g)
            if not gflags:
                continue
            ddg2p_matched_genes.append(g)
            if "monoallelic_lof" in gflags:
                mono_lof_genes.append(g)
            if "biallelic_lof" in gflags:
                bi_lof_genes.append(g)
            if "dosage_gain" in gflags:
                gain_dosage_genes.append(g)

        # Prioritise monoallelic LoF deletions (+15) ahead of recessive carrier flags (+5).
        if is_del and mono_lof_genes:
            top_g = ",".join(mono_lof_genes[:5]) + (f"+{len(mono_lof_genes)-5}" if len(mono_lof_genes) > 5 else "")
            flag = f"DDG2P_Monoallelic_LoF({top_g})"
            ddg2p_mech_flags.append(flag)
            score += 15.0
            reasons.append(flag)
        elif is_del and bi_lof_genes:
            top_g = ",".join(bi_lof_genes[:5]) + (f"+{len(bi_lof_genes)-5}" if len(bi_lof_genes) > 5 else "")
            flag = f"DDG2P_Biallelic_LoF_Carrier({top_g})"
            ddg2p_mech_flags.append(flag)
            score += 5.0
            reasons.append(flag)

        # Credit duplications affecting genes with curated increased-dosage / triplosensitivity mechanisms.
        if is_dup and gain_dosage_genes:
            top_g = ",".join(gain_dosage_genes[:5]) + (f"+{len(gain_dosage_genes)-5}" if len(gain_dosage_genes) > 5 else "")
            flag = f"DDG2P_Increased_Dosage({top_g})"
            ddg2p_mech_flags.append(flag)
            score += 15.0
            reasons.append(flag)

    # 4. OMIM Morbid / Known Disease Gene Overlap (excludes bare OMIM_ID which exists for non-morbid genes).
    omim_raw = _first_present(row, ["OMIM_morbid", "OMIM_morbid_candidate", "Phenotype"])
    if _has_positive_omim_morbid(omim_raw):
        score += 20.0
        gene = str(_first_present(row, ["Gene_name", "gene", "OVERLAPPED_GENES"]) or "")
        # Truncate long multi-gene previews to keep Biological_Criteria human-readable.
        gene_preview = ";".join(genes[:4]) + (f"+{len(genes)-4}" if len(genes) > 4 else "") if genes else gene
        reasons.append(f"OMIM_Morbid_Gene({gene_preview})")

    # 5. Multi-Caller Agreement (Concordance across CANOES, CLAMMS, XHMM, GATK-gCNV, CNVkit, ExomeDepth, DRAGEN).
    #    Rewards high analytical confidence without overriding strong single-caller biological hits.
    caller_count = get_numeric(_first_present(row, ["caller_count", "num_callers", "NUM_TOOLS", "CONCORDANCE"]), 1.0, agg="max")
    if caller_count >= 3:
        score += 15.0
        reasons.append(f"MultiCaller_Concordance({int(caller_count)}_callers)")
    elif caller_count >= 2:
        score += 10.0
        reasons.append(f"MultiCaller_Concordance({int(caller_count)}_callers)")

    # 6. Exonic / CDS / Whole-Gene Coding Disruption (including AnnotSV split-row aggregation onto full rows).
    aid = str(_first_present(row, ["AnnotSV_ID"]) or "").strip()
    is_coding = _row_has_coding_disruption(row) or (split_coding_ids is not None and aid in split_coding_ids)
    if is_coding:
        score += 15.0
        reasons.append("Coding_Sequence_Disrupted")

    # 7. Large structural span (> 100 kb); use max(|v|) across multi-valued negative SVLEN strings.
    #    Large deletions/duplications frequently encompass regulatory domains or contiguous gene syndromes.
    span_vals = parse_numeric_values(_first_present(row, ["SV_length", "SVLEN", "SIZE_BP"]))
    if span_vals:
        span_bp = max(abs(v) for v in span_vals)
    else:
        # Derive genomic length from start/end coordinates when SVLEN is absent.
        span_bp = np.nan
        s_pos = get_numeric(_first_present(row, ["SV_start", "POS", "start"]), np.nan, agg="min")
        e_pos = get_numeric(_first_present(row, ["SV_end", "END", "end"]), np.nan, agg="max")
        if not np.isnan(s_pos) and not np.isnan(e_pos):
            span_bp = abs(e_pos - s_pos)
    if not np.isnan(span_bp) and span_bp > 100_000:
        score += 10.0
        reasons.append(f"Large_Structural_Span({int(span_bp)}bp)")

    # 8. StrVCTVRE v1.10 Structural Variant Deleteriousness (Sharo et al., AJHG 2022).
    #    Random-forest exon-level pathogenicity model trained purely on coding-impact,
    #    conservation, expression, and exon-structure features (independent of population AF).
    #    Tiered cutoffs: >= 0.80 (+25 high-confidence), >= 0.58 (+20 clinical threshold), >= 0.40 (+10 moderate).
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

    # 9. Clinical ACMG Pathogenicity Safety Floor:
    #    Guarantees that curated ACMG Class 5 (Pathogenic -> >= 70.0 / Tier 1) and
    #    Class 4 (Likely Pathogenic -> >= 55.0 / upper Tier 2) calls never drop into
    #    Tier 3 if an upstream gene-constraint column contains NaN/Inf or is missing.
    acmg_class = _parse_acmg_class(_first_present(row, ["ACMG_class", "ACMG_CLASS", "CLASSIFYCNV_CLASS"]))
    if acmg_class == 5:
        # Pathogenic CNVs are guaranteed Tier 1 (>= 70.0) regardless of missing gene scores.
        score = max(score, 70.0)
        reasons.append("ACMG_Class_5_Pathogenic")
    elif acmg_class == 4:
        # Likely Pathogenic CNVs are guaranteed at least upper Tier 2 (>= 55.0).
        score = max(score, 55.0)
        reasons.append("ACMG_Class_4_Likely_Pathogenic")

    # Cap composite score strictly onto [0, 100] and guard against non-finite arithmetic drift.
    final_score = min(100.0, max(0.0, score)) if math.isfinite(score) else 0.0

    # Assign clinical constraint priority tier from the capped 0-100 composite score:
    #   Tier 1 (>= 70): immediate MDT review | Tier 2 (40-69): secondary review | Tier 3 (< 40): low priority
    if final_score >= 70.0:
        tier = "Tier 1: High Biological Constraint"
    elif final_score >= 40.0:
        tier = "Tier 2: Moderate Constraint"
    else:
        tier = "Tier 3: Low Constraint / Tolerated"

    # Join structured explanation tags and optionally return gene-level auxiliary details.
    criteria_str = "; ".join(reasons) if reasons else "No_High_Constraint_Features"
    if return_details:
        details = {
            "Collins_pHaplo_Max": round(max_phaplo, 4) if not np.isnan(max_phaplo) else np.nan,
            "Collins_pTriplo_Max": round(max_ptriplo, 4) if not np.isnan(max_ptriplo) else np.nan,
            "Collins_Dosage_Flag": "; ".join(collins_flags),
            "DDG2P_Genes": ";".join(ddg2p_matched_genes[:15]) + (f";+{len(ddg2p_matched_genes)-15}" if len(ddg2p_matched_genes) > 15 else ""),
            "DDG2P_Mechanism_Match": "; ".join(ddg2p_mech_flags),
        }
        return final_score, tier, criteria_str, details
    return final_score, tier, criteria_str


def main():
    """Load optional gene reference resources, score all input CNVs, and write the prioritised TSV."""
    args = parse_args()

    # Load optional external biological constraint tables once before row-wise scoring.
    dosage_map = load_dosage_sensitivity_scores(args.dosage_scores) if args.dosage_scores else {}
    if args.dosage_scores:
        print(f"[INFO] Loaded Collins pHaplo/pTriplo dosage scores for {len(dosage_map)} genes from {args.dosage_scores}")

    ddg2p_map = load_ddg2p(args.ddg2p) if args.ddg2p else {}
    if args.ddg2p:
        print(f"[INFO] Loaded DDG2P definitive/strong developmental gene entries for {len(ddg2p_map)} symbols from {args.ddg2p}")

    # Detect input delimiter and parse with BOM tolerance for Excel/AnnotSV exports.
    sep = _sniff_delimiter(args.input)

    try:
        df = pd.read_csv(args.input, sep=sep, encoding="utf-8-sig", low_memory=False)
    except Exception as e:
        sys.exit(f"Error reading input file {args.input}: {e}")

    # Guarantee deterministic output column headers even when an input cohort has zero variants.
    extra_cols = [
        "Collins_pHaplo_Max",
        "Collins_pTriplo_Max",
        "Collins_Dosage_Flag",
        "DDG2P_Genes",
        "DDG2P_Mechanism_Match",
        "Biological_Priority_Score",
        "Priority_Tier",
        "Biological_Criteria",
    ]
    if df.empty:
        cols = list(df.columns) + [c for c in extra_cols if c not in df.columns]
        empty_out = pd.DataFrame(columns=cols)
        empty_out.to_csv(args.output, sep="\t", index=False)
        print(f"[INFO] Input file {args.input} was empty. Created empty template at {args.output}")
        return

    # Aggregate split-row CDS/exon disruption onto full rows BEFORE optional full-only filtering.
    split_coding_ids = _collect_split_coding_ids(df)
    if args.annotation_mode == "full" and "Annotation_mode" in df.columns:
        df = df[df["Annotation_mode"].astype(str).str.strip().str.lower() == "full"].copy()

    # Score every variant row and collect auxiliary Collins/DDG2P evidence columns in parallel.
    scores, tiers, criteria = [], [], []
    phaplo_col, ptriplo_col, collins_flag_col, ddg2p_genes_col, ddg2p_mech_col = [], [], [], [], []
    for _, row in df.iterrows():
        s, t, c, d = calculate_variant_score(
            row,
            dosage_map=dosage_map,
            ddg2p_map=ddg2p_map,
            split_coding_ids=split_coding_ids,
            return_details=True,
        )
        scores.append(s)
        tiers.append(t)
        criteria.append(c)
        phaplo_col.append(d["Collins_pHaplo_Max"])
        ptriplo_col.append(d["Collins_pTriplo_Max"])
        collins_flag_col.append(d["Collins_Dosage_Flag"])
        ddg2p_genes_col.append(d["DDG2P_Genes"])
        ddg2p_mech_col.append(d["DDG2P_Mechanism_Match"])

    # Attach scoring outputs to the table and sort highest-priority candidates to the top.
    df["Collins_pHaplo_Max"] = phaplo_col
    df["Collins_pTriplo_Max"] = ptriplo_col
    df["Collins_Dosage_Flag"] = collins_flag_col
    df["DDG2P_Genes"] = ddg2p_genes_col
    df["DDG2P_Mechanism_Match"] = ddg2p_mech_col
    df["Biological_Priority_Score"] = scores
    df["Priority_Tier"] = tiers
    df["Biological_Criteria"] = criteria

    df = df.sort_values(by="Biological_Priority_Score", ascending=False)

    # Apply optional score cutoff when callers request pre-filtered clinical candidates only.
    if args.min_score > 0.0:
        df = df[df["Biological_Priority_Score"] >= args.min_score]

    df.to_csv(args.output, sep="\t", index=False)
    print(f"[SUCCESS] Scored {len(df)} variants. Output saved to {args.output}")


if __name__ == "__main__":
    main()
