#!/usr/bin/env python3
"""
=================================================================================================
MODULE: stratify-vcf-by-acmg.py
REPOSITORY: CNV-Caller-Combiner
PURPOSE: Annotate Cohort VCF with AnnotSV ACMG Classification and Quantitative Scores
         using strict SVTYPE-keyed matching, full-vs-split disambiguation, and non-lossy
         preservation of VUS (Class 3) and novel/unclassified (NA) variants.
=================================================================================================
"""

import argparse
import logging
import math
import os
import re
import shutil
import sys
import tempfile
import pandas as pd
import pysam

# Configure timestamped logging so SLURM logs capture annotation counts and warnings clearly.
logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")

# AnnotSV v3 emits 'full' and 'split' rows; stratify into canonical 1-5, NA, and clinical 4_5 tiers.
ACMG_CLASSES = ["1", "2", "3", "4", "5", "NA", "4_5"]

# Normalisation lookup mapping numeric, verbose, and abbreviated ACMG labels to '1'..'5'.
_ACMG_TEXT_MAP = {
    "5": "5",
    "class 5": "5",
    "class_5": "5",
    "pathogenic": "5",
    "p": "5",
    "4": "4",
    "class 4": "4",
    "class_4": "4",
    "likely pathogenic": "4",
    "likely_pathogenic": "4",
    "lp": "4",
    "3": "3",
    "class 3": "3",
    "class_3": "3",
    "uncertain significance": "3",
    "uncertain_significance": "3",
    "variant of uncertain significance": "3",
    "vus": "3",
    "2": "2",
    "class 2": "2",
    "class_2": "2",
    "likely benign": "2",
    "likely_benign": "2",
    "lb": "2",
    "1": "1",
    "class 1": "1",
    "class_1": "1",
    "benign": "1",
    "b": "1",
}


# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    # Add sibling bin/ to sys.path so shared error-handling utilities resolve inside staged tasks.
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
except Exception:
    # Provide lightweight standalone fallbacks when invoked outside the repository tree.
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        """Fallback suppressed-exception logger when lib.error_handling is unavailable."""
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        """Fallback entrypoint wrapper invoking fn directly when diagnostics are unavailable."""
        return fn() or 0
# ---------------------------------------------------------------------------


def parse_args():
    """Parse CLI arguments for AnnotSV VCF annotation and optional ACMG stratification."""
    # Register input VCF, AnnotSV TSV, main annotated output, and per-class stratification flags.
    parser = argparse.ArgumentParser(
        description="Annotate cohort CNV VCF with AnnotSV ACMG classification and optionally stratify into class VCFs."
    )
    parser.add_argument("--input-vcf", required=True, help="Path to input frequency-filtered cohort VCF (.vcf or .vcf.gz)")
    parser.add_argument("--annotsv-tsv", required=True, help="Path to AnnotSV output TSV file")
    parser.add_argument(
        "--output-vcf",
        default="cohort.annotsv-annotated.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz",
        help="Path for final AnnotSV annotated cohort VCF output (.vcf.gz)",
    )
    parser.add_argument(
        "--output-pattern",
        default="ACMG{score}.frequency-filtered.cohort.intra-sample.normalised.quality-filtered.cnv.vcf.gz",
        help="Output filename pattern with {score} placeholder for stratified VCFs",
    )
    parser.add_argument("--skip-stratification", action="store_true", help="Skip writing per-ACMG-class stratified VCFs")
    parser.add_argument("--outdir", default=".", help="Output directory (default: current directory)")
    return parser.parse_args()


def sanitize_vcf_info_value(val, sep="|"):
    """
    Sanitise a string for safe inclusion in a VCF 4.2 INFO field (Number=1, Type=String).
    Replaces VCF-reserved delimiters (';', ',', all whitespace including tabs/newlines, '=')
    with `sep` or '_' so multi-gene AnnotSV lists never split into undeclared INFO tags.
    """
    # Map missing or sentinel values directly to the VCF missing placeholder '.'.
    if val is None or pd.isna(val):
        return "."
    s = str(val).strip()
    if not s or s.lower() in ("na", "nan", "<na>", "."):
        return "."
    # Replace internal whitespace and '=' with '_' and join split gene tokens using sep.
    tokens = [re.sub(r"[\s=]+", "_", t.strip()) for t in s.replace(",", ";").split(";")]
    cleaned = sep.join(t for t in tokens if t)
    return cleaned if cleaned else "."


def standardize_chrom(chrom_val):
    """Strip any 'chr' prefix and uppercase sex/mitochondrial contigs for key matching."""
    # Remove case-insensitive 'chr' prefixes so GRCh37/GRCh38 chromosome keys align cleanly.
    c = str(chrom_val).strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    # Normalise sex and mitochondrial contig labels to uppercase while leaving autosomes intact.
    return c.upper() if c.upper() in ("X", "Y", "M", "MT") else c


def normalize_svtype(svtype_val):
    """Normalise SV/CNV type to canonical DEL, DUP, or upper-case other token."""
    # Strip symbolic angle brackets and uppercase before checking canonical DEL/DUP aliases.
    s = str(svtype_val or "").strip().upper().replace("<", "").replace(">", "")
    # Map missing placeholders to generic 'CNV' to prevent false DEL/DUP matches.
    if not s or s in (".", "NA", "NAN", "NONE"):
        return "CNV"
    # Harmonise LOSS/GAIN synonyms into standard DEL/DUP structural variant labels.
    if "DEL" in s or s == "LOSS":
        return "DEL"
    if "DUP" in s or s == "GAIN":
        return "DUP"
    return s


def get_acmg_group(val):
    """
    Normalise AnnotSV ACMG_class into canonical string in {'1','2','3','4','5','NA'}.
    Handles numeric strings ('5', '5.0'), AnnotSV prefixed forms ('full=5', 'full=4'),
    and ACMG text labels ('Pathogenic', 'Likely pathogenic', 'Uncertain significance', etc.).
    """
    # Treat null, empty, and unclassified placeholders explicitly as 'NA' rather than benign.
    if val is None or pd.isna(val):
        return "NA"
    s = str(val).strip()
    if not s or s == "." or s.lower() in ("na", "nan", "<na>", "none", "unclassified"):
        return "NA"
    # Handle AnnotSV prefixed forms such as "full=5" or "split=3".
    m_pref = re.match(r"^(?:full|split)\s*=\s*(.+)$", s, flags=re.IGNORECASE)
    if m_pref:
        s = m_pref.group(1).strip()
    # Collapse repeated spaces and check canonical text aliases before numeric coercion.
    lower = re.sub(r"\s+", " ", s.lower())
    if lower in _ACMG_TEXT_MAP:
        return _ACMG_TEXT_MAP[lower]
    # Accept integer-valued floats (e.g. '4.0') strictly within the 1..5 ACMG scale.
    try:
        f = float(s)
        if math.isfinite(f) and f.is_integer() and 1 <= int(f) <= 5:
            return str(int(f))
    except ValueError:
        pass
    # Preserve unrecognised classifications safely in the 'NA' stratum.
    return "NA"


def _parse_optional_score(raw_val):
    """Parse AnnotSV_ranking_score to float, returning None when absent/NA (never fabricate 0.0)."""
    # Return None for missing or placeholder scores so callers distinguish NA from score 0.0.
    if raw_val is None or pd.isna(raw_val):
        return None
    s = str(raw_val).strip()
    if not s or s == "." or s.lower() in ("na", "nan", "<na>", "none"):
        return None
    # Reject non-finite values so Inf/NaN never leak into VCF Float INFO fields.
    try:
        v = float(s)
        return v if math.isfinite(v) else None
    except (ValueError, TypeError):
        return None


def load_annotsv_mapping(annotsv_path):
    """
    Load AnnotSV TSV into an SVTYPE-keyed dict:
        (std_chrom, pos, end, norm_svtype) -> {"acmg": '1'..'5'|'NA', "score": float|None, "genes": str}

    Strictly prefers `Annotation_mode == 'full'` rows (variant-level ACMG scoring).
    If only `split` rows exist, aggregates genes across split rows per variant key without
    overwriting variant-level ACMG class with blank split rows.
    """
    # Guard cleanly against absent or zero-byte AnnotSV outputs (e.g. empty cohort VCFs).
    if not os.path.exists(annotsv_path) or os.path.getsize(annotsv_path) == 0:
        logging.warning(f"AnnotSV file {annotsv_path} is empty or missing.")
        return {}

    # Disable pandas NA coercion so literal 'NA' tokens remain inspectable strings.
    df = pd.read_csv(annotsv_path, sep="\t", keep_default_na=False, low_memory=False)
    if df.empty:
        return {}

    # Prefer variant-level 'full' rows; fall back to split-row aggregation only when no full rows exist.
    has_mode = "Annotation_mode" in df.columns
    if has_mode:
        mode_lower = df["Annotation_mode"].astype(str).str.strip().str.lower()
        df_full = df[mode_lower == "full"]
        use_split_agg = df_full.empty
        df_use = df if use_split_agg else df_full
    else:
        # Older or custom AnnotSV tables without Annotation_mode are treated as variant-level rows.
        use_split_agg = False
        df_use = df

    # Build the coordinate + SVTYPE lookup dictionary across all selected AnnotSV rows.
    mapping = {}
    for _, row in df_use.iterrows():
        chrom = standardize_chrom(row.get("SV_chrom", ""))
        # Skip rows with unparseable or non-finite genomic coordinates.
        try:
            pos_f = float(row.get("SV_start", 0))
            end_f = float(row.get("SV_end", 0))
            if not (math.isfinite(pos_f) and math.isfinite(end_f)):
                continue
            pos = int(pos_f)
            end = int(end_f)
        except (ValueError, TypeError, OverflowError):
            continue
        # Key strictly by (chrom, pos, end, svtype) so overlapping DEL and DUP records stay isolated.
        svtype = normalize_svtype(row.get("SV_type", "CNV"))
        key = (chrom, pos, end, svtype)

        # Normalise ACMG tier, ranking score, and VCF-safe gene list for this AnnotSV entry.
        acmg = get_acmg_group(row.get("ACMG_class", "NA"))
        score_f = _parse_optional_score(row.get("AnnotSV_ranking_score", ""))
        genes = sanitize_vcf_info_value(row.get("Gene_name", ""), sep="|")

        if use_split_agg and key in mapping:
            # Aggregate unique gene names across split rows; keep non-NA ACMG / non-None score if seen.
            existing = mapping[key]
            merged_genes = []
            for gblock in (existing["genes"], genes):
                if gblock and gblock != ".":
                    for g in gblock.split("|"):
                        if g and g not in merged_genes:
                            merged_genes.append(g)
            existing["genes"] = "|".join(merged_genes) if merged_genes else "."
            # Upgrade NA class or missing score if a subsequent split row supplies a valid value.
            if existing["acmg"] == "NA" and acmg != "NA":
                existing["acmg"] = acmg
            if existing["score"] is None and score_f is not None:
                existing["score"] = score_f
        else:
            # Store the primary variant-level annotation payload under its SVTYPE-aware key.
            mapping[key] = {
                "acmg": acmg,
                "score": score_f,
                "genes": genes,
            }

    logging.info(f"Loaded {len(mapping)} SVTYPE-keyed AnnotSV mappings ({'split-aggregated' if use_split_agg else 'full-mode'}).")
    return mapping


def _extract_raw_info_token(record, key):
    """Read raw key=value token from str(record) INFO when pysam hides reserved/undeclared tags."""
    prefix = f"{key}="
    # Parse column 8 directly to bypass htslib filtering of reserved or undeclared INFO tags.
    try:
        cols = str(record).split("\t", 8)
        if len(cols) >= 8 and cols[7] and cols[7] != ".":
            for tok in cols[7].split(";"):
                if tok.startswith(prefix):
                    return tok[len(prefix):]
    except Exception:
        pass
    return None


def get_record_end(record):
    """Extract authoritative variant END coordinate from INFO/END, raw END, SVLEN, or record.stop."""
    # Priority 1: Structured INFO/END field when exposed by pysam.
    try:
        if "END" in record.info:
            val = record.info["END"]
            if isinstance(val, (tuple, list)):
                val = val[0] if val else None
            if val is not None:
                fv = float(val)
                if math.isfinite(fv):
                    return int(fv)
    except (KeyError, ValueError, TypeError, OverflowError):
        pass
    # Priority 2: Raw INFO/END token because htslib hides reserved END and may drift record.stop via SVLEN.
    raw_end = _extract_raw_info_token(record, "END")
    if raw_end is not None:
        first_end = raw_end.split(",", 1)[0].strip()
        if first_end and first_end != ".":
            try:
                fv = float(first_end)
                if math.isfinite(fv):
                    return int(fv)
            except (ValueError, TypeError, OverflowError):
                pass
    # Priority 3: Derive END from POS + |SVLEN| when END is genuinely absent.
    try:
        if "SVLEN" in record.info:
            val = record.info["SVLEN"]
            if isinstance(val, (tuple, list)):
                val = val[0] if val else None
            if val is not None:
                fv = float(val)
                if math.isfinite(fv) and abs(int(fv)) > 0:
                    return int(record.pos) + abs(int(fv))
    except (KeyError, ValueError, TypeError, OverflowError):
        pass
    # Priority 4: Fall back to pysam's computed stop coordinate.
    return int(record.stop)


def get_record_svtype(record):
    """Resolve canonical DEL/DUP/CNV polarity from INFO/SVTYPE or unanimous ALT alleles."""
    info_t = ""
    # Prefer INFO/SVTYPE (with raw INFO fallback when undeclared in the header).
    try:
        if "SVTYPE" in record.info:
            val = record.info["SVTYPE"]
            if isinstance(val, (tuple, list)):
                val = val[0] if val else ""
            info_t = "" if val is None else val
    except (KeyError, ValueError):
        info_t = ""
    # Fall back to scanning raw INFO text when pysam omits undeclared SVTYPE tags.
    if not info_t:
        raw_svt = _extract_raw_info_token(record, "SVTYPE")
        if raw_svt:
            info_t = raw_svt.split(",", 1)[0].strip()
    # Return immediately if INFO/SVTYPE resolves unambiguously to DEL or DUP.
    norm = normalize_svtype(info_t)
    if norm in ("DEL", "DUP"):
        return norm
    # Inspect ALT tokens only when INFO/SVTYPE is generic; return 'CNV' if ALT mixes DEL and DUP.
    if record.alts:
        alt_types = {normalize_svtype(a) for a in record.alts if a is not None} - {"", "CNV"}
        if len(alt_types) == 1:
            return next(iter(alt_types))
        if len(alt_types) > 1:
            return "CNV"
        return normalize_svtype(record.alts[0])
    return "CNV"


def lookup_annotsv_record(acmg_map, c_std, pos, end, svtype, fuzzy_bp=100):
    """
    Strict SVTYPE-aware lookup:
      1. Exact match on (c_std, pos, end, svtype).
      2. Bounded fuzzy fallback strictly requiring SAME chrom, SAME svtype,
         abs(p - pos) <= fuzzy_bp, AND abs(e - end) <= fuzzy_bp (choosing minimum total delta).
    """
    # Step 1: Fast O(1) exact coordinate and polarity lookup.
    exact = acmg_map.get((c_std, pos, end, svtype))
    if exact is not None:
        return exact

    # Step 2: Bounded +-fuzzy_bp fallback picking the closest matching span on identical chrom and SVTYPE.
    best_match = None
    best_delta = None
    for (c, p, e, t), val in acmg_map.items():
        if c != c_std or t != svtype:
            continue
        dp = abs(p - pos)
        de = abs(e - end)
        # Pick the candidate minimising combined start + end breakpoint discrepancy within +-fuzzy_bp.
        if dp <= fuzzy_bp and de <= fuzzy_bp:
            delta = dp + de
            if best_delta is None or delta < best_delta:
                best_delta = delta
                best_match = val
    return best_match


def _write_sorted_indexed_vcf(records_with_keys, header, raw_path, final_gz_path):
    """Sort VCF records by header contig order and coordinates, then write bgzip + tabix output."""
    # Sort strictly by (header_contig_index, chrom, pos, end) so tabix indexing never fails.
    records_with_keys.sort(key=lambda item: (item[0], item[1], item[2], item[3]))
    out_dir = os.path.dirname(os.path.abspath(final_gz_path))
    os.makedirs(out_dir, exist_ok=True)
    # Stage into a unique temporary file in out_dir so concurrent stratified writes stay atomic.
    fd, tmp_raw = tempfile.mkstemp(prefix=".stratify_acmg_tmp_", suffix=".vcf", dir=out_dir)
    os.close(fd)
    try:
        # Ensure the serialised VCF header ends with a newline before appending variant lines.
        hdr_text = str(header)
        if hdr_text and not hdr_text.endswith("\n"):
            hdr_text += "\n"
        with open(tmp_raw, "w", encoding="utf-8") as out_f:
            out_f.write(hdr_text)
            for _, _, _, _, rec in records_with_keys:
                line = rec if isinstance(rec, str) else str(rec)
                if not line.endswith("\n"):
                    line += "\n"
                out_f.write(line)
        # Compress with BGZF and build the companion .tbi tabix index for downstream querying.
        pysam.tabix_compress(tmp_raw, final_gz_path, force=True)
        pysam.tabix_index(final_gz_path, preset="vcf", force=True)
    finally:
        # Always remove the temporary uncompressed staging VCF on exit.
        if os.path.exists(tmp_raw):
            os.remove(tmp_raw)


def main():
    """Annotate the cohort VCF with AnnotSV ACMG fields and write stratified ACMG tier VCFs."""
    # Parse CLI parameters and create the target output directory if it does not yet exist.
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    # Load variant-level AnnotSV annotations into an SVTYPE-keyed dictionary.
    acmg_map = load_annotsv_mapping(args.annotsv_tsv)

    # Open the frequency-filtered cohort VCF and abort cleanly if unreadable.
    try:
        in_vcf = pysam.VariantFile(args.input_vcf)
    except Exception as e:
        logging.error(f"Cannot open input VCF {args.input_vcf}: {e}")
        sys.exit(1)

    # Declare AnnotSV INFO fields in the header before writing any annotated records.
    if "ACMG_CLASS" not in in_vcf.header.info:
        in_vcf.header.info.add("ACMG_CLASS", "1", "String", "AnnotSV ACMG Pathogenicity Class (1-5 or NA)")
    if "ANNOTSV_SCORE" not in in_vcf.header.info:
        in_vcf.header.info.add("ANNOTSV_SCORE", "1", "Float", "AnnotSV Pathogenicity Ranking Score")
    if "ANNOTSV_GENES" not in in_vcf.header.info:
        in_vcf.header.info.add("ANNOTSV_GENES", "1", "String", "AnnotSV Overlapped Gene Names")
    # Capture contig ordering from the header to guarantee tabix-valid coordinate sorting.
    contig_order = {name: idx for idx, name in enumerate(in_vcf.header.contigs)}
    records_by_class = {c: [] for c in ACMG_CLASSES}
    all_annotated_records = []

    # Stream every input variant, attach matched AnnotSV fields, and bucket by ACMG tier.
    for record in in_vcf:
        c_std = standardize_chrom(record.chrom)
        pos = int(record.pos)
        end = get_record_end(record)
        svtype = get_record_svtype(record)

        # Query exact then bounded-fuzzy AnnotSV mapping using normalised coordinates and SVTYPE.
        match = lookup_annotsv_record(acmg_map, c_std, pos, end, svtype)

        if match:
            acmg = match["acmg"]
            score = match["score"]
            genes = match["genes"]
        else:
            # Retain unmatched variants cleanly as ACMG_CLASS=NA without inventing a numeric score.
            acmg = "NA"
            score = None
            genes = "."

        # Always stamp consistent ACMG_CLASS ('1'..'5' or 'NA'); never fabricate ANNOTSV_SCORE=0.0.
        record.info["ACMG_CLASS"] = acmg
        if score is not None:
            record.info["ANNOTSV_SCORE"] = float(score)
        elif "ANNOTSV_SCORE" in record.info:
            del record.info["ANNOTSV_SCORE"]
        if genes and genes != ".":
            record.info["ANNOTSV_GENES"] = genes

        # Serialise the annotated record paired with its header-order sort tuple.
        rec_line = str(record)
        if not rec_line.endswith("\n"):
            rec_line += "\n"
        sort_item = (contig_order.get(record.chrom, 10**9), record.chrom, pos, end, rec_line)
        all_annotated_records.append(sort_item)

        # Preserve every variant (including Class 3 VUS and novel/African Class NA variants).
        if acmg in records_by_class:
            records_by_class[acmg].append(sort_item)
        else:
            records_by_class["NA"].append(sort_item)

        # Also route Class 4 (Likely Pathogenic) and Class 5 (Pathogenic) into the combined clinical tier.
        if acmg in ("4", "5"):
            records_by_class["4_5"].append(sort_item)

    # Copy the augmented header before closing the input handle so downstream writers stay self-contained.
    header = in_vcf.header.copy()
    in_vcf.close()

    # 1. Output AnnotSV Variant Annotated CNV Callset (respect explicit directory in --output-vcf).
    out_vcf_name = args.output_vcf
    # Normalise both compressed (.vcf.gz) and uncompressed (.vcf) output specifications.
    if out_vcf_name.endswith(".gz"):
        raw_out = out_vcf_name[:-3]
        final_gz = out_vcf_name
    else:
        raw_out = out_vcf_name
        final_gz = out_vcf_name + ".gz"

    # Place bare filenames under --outdir while honouring explicit relative or absolute output paths.
    if os.path.dirname(final_gz):
        os.makedirs(os.path.dirname(os.path.abspath(final_gz)), exist_ok=True)
        raw_path = raw_out
        final_path = final_gz
    else:
        raw_path = os.path.join(args.outdir, os.path.basename(raw_out))
        final_path = os.path.join(args.outdir, os.path.basename(final_gz))

    # Write the complete sorted and tabix-indexed AnnotSV-annotated cohort VCF.
    _write_sorted_indexed_vcf(all_annotated_records, header, raw_path, final_path)

    # Mirror the annotated cohort VCF and tabix index under the legacy filename for downstream compatibility.
    legacy_path = os.path.join(
        args.outdir,
        "annotated.frequency-filtered.cohort.intra-sample.normalised.quality-filtered.cnv.vcf.gz",
    )
    if os.path.abspath(legacy_path) != os.path.abspath(final_path):
        shutil.copy2(final_path, legacy_path)
        shutil.copy2(final_path + ".tbi", legacy_path + ".tbi")

    logging.info(f"Written {len(all_annotated_records)} annotated calls -> {final_path}")

    # 2. Output Stratified ACMG CNV Callsets (including empty header-only VCFs per tier) if requested.
    if not args.skip_stratification:
        for score_tier in ACMG_CLASSES:
            # Expand the output template for each ACMG tier (1, 2, 3, 4, 5, NA, and 4_5).
            out_name = args.output_pattern.format(score=score_tier)
            if out_name.endswith(".gz"):
                raw_vcf_name = out_name[:-3]
                final_gz_name = out_name
            else:
                raw_vcf_name = out_name
                final_gz_name = out_name + ".gz"

            s_raw_path = os.path.join(args.outdir, raw_vcf_name)
            s_final_gz_path = os.path.join(args.outdir, final_gz_name)

            # Emit each tier as a valid sorted, bgzipped, tabix-indexed VCF even when empty.
            _write_sorted_indexed_vcf(records_by_class[score_tier], header, s_raw_path, s_final_gz_path)
            logging.info(
                f"Written {len(records_by_class[score_tier])} calls to ACMG class {score_tier} -> {s_final_gz_path}"
            )


# Execute via the shared diagnostic wrapper to preserve structured error logging on failure.
if __name__ == "__main__":
    __import__("sys").exit(_cnv_run_diag(main, "stratify-vcf-by-acmg.py"))
