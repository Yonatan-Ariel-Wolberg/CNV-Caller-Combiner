#!/usr/bin/env python3
"""
=================================================================================================
MODULE: classifycnv_annotate_vcf.py
REPOSITORY: CNV-Caller-Combiner
PURPOSE: Annotate Cohort VCF with ClassifyCNV ACMG Classification and Quantitative Scores
         using strict 0-based BED coordinate + SVTYPE joins, without fabricating VUS/0.0
         scores on missing/unscored records.
=================================================================================================
"""

import argparse
import gzip
import logging
import math
import os
import re
import sys
import tempfile
import pandas as pd
import pysam

logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")

# Extract ID and Type from ##INFO header lines to distinguish Flag vs String tags during repair.
_INFO_HEADER_RE = re.compile(r"^##INFO=<ID=([^,>]+),.*?Type=([^,>]+)")

# Standard VCF SV/variant flag tokens that may appear undeclared in legacy headers and must NEVER
# be glued onto a preceding numeric INFO key=value pair.
_KNOWN_VCF_FLAGS = {
    "IMPRECISE", "PRECISE", "SECONDARY", "SV_REFINED", "SOMATIC",
    "VALIDATED", "DB", "H2", "H3", "NOVEL", "LOW_QUAL", "PASS",
}


def parse_args():
    """Parse CLI arguments for ClassifyCNV scoresheet-to-VCF annotation."""
    parser = argparse.ArgumentParser(
        description="Annotate VCF with ClassifyCNV ACMG classification and scoring."
    )
    parser.add_argument("--input-vcf", required=True, help="Input VCF file (.vcf or .vcf.gz)")
    parser.add_argument("--classifycnv-scoresheet", required=True, help="ClassifyCNV Scoresheet.txt")
    parser.add_argument("--output-vcf", required=True, help="Output annotated VCF file (.vcf.gz)")
    parser.add_argument(
        "--not-evaluated",
        action="store_true",
        default=False,
        help="Explicitly indicate ClassifyCNV was disabled/skipped (stamps Not_Evaluated and omits CLASSIFYCNV_SCORE).",
    )
    return parser.parse_args()


def standardize_chrom(chrom_val):
    """Strip any 'chr' prefix and uppercase sex/mitochondrial contigs for exact key joins."""
    c = str(chrom_val).strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    return c.upper() if c.upper() in ("X", "Y", "M", "MT") else c


def normalize_svtype(svtype_val):
    """Normalise DEL/LOSS and DUP/GAIN strings to canonical SVTYPE keys (fallback 'CNV')."""
    s = str(svtype_val or "").strip().upper().replace("<", "").replace(">", "")
    # Map empty or missing placeholders to generic 'CNV' so lookup never mistakes them for DEL/DUP.
    if not s or s in (".", "NA", "NAN", "NONE"):
        return "CNV"
    if "DEL" in s or s == "LOSS":
        return "DEL"
    if "DUP" in s or s == "GAIN":
        return "DUP"
    return s


def sanitize_vcf_info_value(val, sep="|"):
    """
    Sanitise a string for safe VCF 4.2 INFO (Number=1, Type=String) storage by removing
    reserved delimiters (';', ',', all whitespace including tabs/newlines, '=').
    """
    if val is None or pd.isna(val):
        return "."
    s = str(val).strip()
    if not s or s.lower() in ("na", "nan", "<na>", "."):
        return "."
    # Replace internal whitespace and '=' with underscores and rejoin delimited items safely with sep.
    tokens = [re.sub(r"[\s=]+", "_", t.strip()) for t in s.replace(",", ";").split(";")]
    cleaned = sep.join(t for t in tokens if t)
    return cleaned if cleaned else "."


def sanitize_legacy_vcf_info_stream(input_vcf_path):
    """
    Defensively repair legacy VCFs where an upstream string INFO field (e.g.
    ANNOTSV_GENES=CDK11B;SLC35E2B) contained unescaped ';' separators.
    Strictly repairs bare trailing fragments ONLY when following a declared Type=String
    INFO key (never corrupting Integer/Float tags such as END=20000 when an undeclared
    Flag like IMPRECISE follows).

    Returns (path_to_open, temp_path_or_None).
    """
    is_gz = input_vcf_path.endswith(".gz")
    opener = gzip.open if is_gz else open
    # Seed known multi-gene/tool string keys alongside header-declared Type=String definitions.
    declared_flags = set()
    declared_string_keys = {"ANNOTSV_GENES", "OVERLAPPED_GENES", "GENES", "TOOLS", "CALLERS"}
    needs_repair = False
    repaired_lines = []

    with opener(input_vcf_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            # Catalogue declared Flag and String INFO tags from meta-header lines.
            if line.startswith("##"):
                m = _INFO_HEADER_RE.match(line)
                if m:
                    tag_id, tag_type = m.group(1), m.group(2)
                    if tag_type == "Flag":
                        declared_flags.add(tag_id)
                    elif tag_type == "String":
                        declared_string_keys.add(tag_id)
                repaired_lines.append(line)
                continue
            if line.startswith("#"):
                repaired_lines.append(line)
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 8 or parts[7] in ("", "."):
                repaired_lines.append(line)
                continue
            # Scan semicolon-separated INFO tokens and re-glue orphaned string fragments with '|'.
            info_tokens = parts[7].split(";")
            fixed_tokens = []
            line_changed = False
            for tok in info_tokens:
                if not tok:
                    line_changed = True
                    continue
                if "=" in tok or tok in declared_flags or tok.upper() in _KNOWN_VCF_FLAGS:
                    fixed_tokens.append(tok)
                else:
                    # Only merge bare trailing tokens back into a preceding Type=String key=value.
                    prev_key = fixed_tokens[-1].split("=", 1)[0] if (fixed_tokens and "=" in fixed_tokens[-1]) else None
                    if prev_key and prev_key in declared_string_keys:
                        line_changed = True
                        fixed_tokens[-1] = f"{fixed_tokens[-1]}|{tok}"
                    else:
                        # Preserve undeclared bare flag intact rather than corrupting numeric tags like END/SVLEN.
                        fixed_tokens.append(tok)
            if line_changed:
                needs_repair = True
                parts[7] = ";".join(fixed_tokens) if fixed_tokens else "."
                repaired_lines.append("\t".join(parts) + "\n")
            else:
                repaired_lines.append(line)

    # Avoid unnecessary disk writes when the input VCF already conforms to VCF 4.2 INFO syntax.
    if not needs_repair:
        return input_vcf_path, None

    # Write repaired lines to a temporary plain VCF that the caller cleans up in a finally block.
    fd, tmp_vcf = tempfile.mkstemp(prefix="classifycnv_sanitized_", suffix=".vcf")
    with os.fdopen(fd, "w", encoding="utf-8") as out_fh:
        out_fh.writelines(repaired_lines)
    logging.warning(
        f"Repaired unescaped ';' delimiters in legacy String INFO fields of {input_vcf_path} -> {tmp_vcf}"
    )
    return tmp_vcf, tmp_vcf


def load_scoresheet(scoresheet_path):
    """
    Loads ClassifyCNV Scoresheet.txt into a strictly SVTYPE-keyed lookup dict:
        typed_map: (std_chrom, start, end, norm_svtype) -> row dict
    Never constructs an SVTYPE-blind coord_map (prevents DEL<->DUP cross-contamination).
    """
    if not os.path.exists(scoresheet_path) or os.path.getsize(scoresheet_path) == 0:
        logging.warning(f"ClassifyCNV scoresheet {scoresheet_path} is missing or empty.")
        return {}

    # Preserve literal strings like 'NA' rather than letting pandas coerce them silently.
    df = pd.read_csv(scoresheet_path, sep="\t", keep_default_na=False, low_memory=False)
    if df.empty:
        return {}

    typed_map = {}
    for _, row in df.iterrows():
        chrom = standardize_chrom(row.get("Chromosome", ""))
        # Skip malformed rows whose start/end coordinates are missing or non-finite.
        try:
            start_f = float(row.get("Start", 0))
            end_f = float(row.get("End", 0))
            if not (math.isfinite(start_f) and math.isfinite(end_f)):
                continue
            start = int(start_f)
            end = int(end_f)
        except (ValueError, TypeError, OverflowError):
            continue
        cnv_type = normalize_svtype(row.get("Type", ""))
        # Sanitise classification label for VCF INFO storage; mark blanks as Not_Evaluated.
        raw_class = row.get("Classification", "")
        classification = sanitize_vcf_info_value(raw_class, sep="_")
        if classification == ".":
            classification = "Not_Evaluated"

        # Parse finite quantitative ACMG point totals; leave missing scores as None (never 0.0).
        raw_score = str(row.get("Total score", "")).strip()
        total_score = None
        if raw_score and raw_score.lower() not in ("na", "nan", ".", "none"):
            try:
                fv = float(raw_score)
                if math.isfinite(fv):
                    total_score = fv
            except ValueError:
                total_score = None

        dosage_genes = sanitize_vcf_info_value(
            row.get("Known or predicted dosage-sensitive genes", ""), sep="|"
        )

        # Key strictly by (chrom, start, end, svtype) to block DEL/DUP annotation cross-talk.
        typed_map[(chrom, start, end, cnv_type)] = {
            "classification": classification,
            "total_score": total_score,
            "dosage_genes": dosage_genes,
        }

    logging.info(f"Loaded {len(typed_map)} SVTYPE-keyed ClassifyCNV records from {scoresheet_path}.")
    return typed_map


def lookup_classifycnv_record(typed_map, c_std, start0, pos1, end, cnv_type, fuzzy_bp=100):
    """
    Strictly SVTYPE-keyed lookup supporting 0-based BED Start (`start0 = record.pos - 1`) first,
    then legacy 1-based Start (`pos1 = record.pos`), then bounded ±fuzzy_bp lookup strictly on
    matching (chrom, cnv_type) with both start and end within fuzzy_bp.
    """
    if not typed_map:
        return None
    # 1. Exact 0-based BED match (canonical).
    match = typed_map.get((c_std, start0, end, cnv_type))
    if match is not None:
        return match
    # 2. Exact 1-based fallback (for legacy unshifted Scoresheet inputs).
    if pos1 != start0:
        match = typed_map.get((c_std, pos1, end, cnv_type))
        if match is not None:
            return match
    # 3. Bounded fuzzy match strictly requiring identical chrom and SVTYPE, minimising total bp shift.
    best_match = None
    best_delta = None
    for (k_chrom, k_start, k_end, k_type), data in typed_map.items():
        if k_chrom != c_std or k_type != cnv_type:
            continue
        ds = min(abs(k_start - start0), abs(k_start - pos1))
        de = abs(k_end - end)
        if ds <= fuzzy_bp and de <= fuzzy_bp:
            delta = ds + de
            if best_delta is None or delta < best_delta:
                best_delta = delta
                best_match = data
    return best_match


def _extract_raw_info_token(record, key):
    """Read raw key=value token from str(record) INFO when pysam hides reserved/undeclared tags."""
    prefix = f"{key}="
    # Inspect the raw 8th VCF column directly when htslib masks reserved tags like END.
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
    """Resolve authoritative variant END coordinate from INFO/END, raw END, SVLEN, or record.stop."""
    # Priority 1: Structured INFO/END when present and exposed by pysam.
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
    # Priority 3: Reconstruct END from 1-based POS + |SVLEN| when END is omitted.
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
    # Priority 4: Fall back to pysam's computed stop position.
    return int(record.stop)


def get_record_type(record):
    """Determine canonical DEL/DUP/CNV polarity from INFO/SVTYPE or unambiguous ALT alleles."""
    info_type = ""
    # Prefer INFO/SVTYPE (checking raw INFO if undeclared in the VCF header).
    try:
        if "SVTYPE" in record.info:
            val = record.info["SVTYPE"]
            if isinstance(val, (tuple, list)):
                val = val[0] if val else ""
            info_type = "" if val is None else str(val)
    except (KeyError, ValueError):
        info_type = ""
    if not info_type:
        raw_svt = _extract_raw_info_token(record, "SVTYPE")
        if raw_svt:
            info_type = raw_svt.split(",", 1)[0].strip()
    norm = normalize_svtype(info_type)
    if norm in ("DEL", "DUP"):
        return norm
    # Fall back to ALT alleles only when all non-generic ALT types agree on a single polarity.
    if record.alts:
        alt_types = {normalize_svtype(a) for a in record.alts if a is not None} - {"", "CNV"}
        if len(alt_types) == 1:
            return next(iter(alt_types))
        if len(alt_types) > 1:
            return "CNV"
        return normalize_svtype(record.alts[0])
    return "CNV"


def main():
    """Annotate an input VCF with ClassifyCNV ACMG fields, sort by contig order, and bgzip+tabix index."""
    args = parse_args()
    # Skip scoresheet loading when ClassifyCNV was explicitly disabled upstream.
    if args.not_evaluated:
        typed_map = {}
    else:
        typed_map = load_scoresheet(args.classifycnv_scoresheet)

    # Repair any legacy unescaped-semicolon INFO fields before opening the VCF with htslib.
    vcf_to_open, tmp_sanitized_vcf = sanitize_legacy_vcf_info_stream(args.input_vcf)
    try:
        try:
            in_vcf = pysam.VariantFile(vcf_to_open)
        except Exception as e:
            logging.error(f"Cannot open input VCF {args.input_vcf}: {e}")
            sys.exit(1)

        # Register ClassifyCNV INFO definitions in the output VCF header if not already declared.
        if "CLASSIFYCNV_CLASS" not in in_vcf.header.info:
            in_vcf.header.info.add("CLASSIFYCNV_CLASS", "1", "String", "ClassifyCNV ACMG Classification (or Not_Evaluated)")
        if "CLASSIFYCNV_SCORE" not in in_vcf.header.info:
            in_vcf.header.info.add("CLASSIFYCNV_SCORE", "1", "Float", "ClassifyCNV Quantitative ACMG Score")
        if "CLASSIFYCNV_DOSAGE_GENES" not in in_vcf.header.info:
            in_vcf.header.info.add(
                "CLASSIFYCNV_DOSAGE_GENES",
                "1",
                "String",
                "ClassifyCNV Known or Predicted Dosage-Sensitive Genes",
            )
        # Always emit a bgzipped + tabix-indexed .vcf.gz output file.
        out_name = args.output_vcf
        if out_name.endswith(".gz"):
            final_gz_path = out_name
        else:
            final_gz_path = out_name + ".gz"

        out_dir = os.path.dirname(os.path.abspath(final_gz_path))
        os.makedirs(out_dir, exist_ok=True)
        # Record header contig order so output records sort cleanly prior to tabix indexing.
        contig_order = {name: idx for idx, name in enumerate(in_vcf.header.contigs)}
        annotated_records = []

        for record in in_vcf:
            c_std = standardize_chrom(record.chrom)
            start0 = max(0, int(record.start))
            pos1 = int(record.pos)
            end = get_record_end(record)
            cnv_type = get_record_type(record)

            match = lookup_classifycnv_record(typed_map, c_std, start0, pos1, end, cnv_type)

            if match is not None:
                # Stamp matched ClassifyCNV class, score, and dosage-sensitive genes; clear stale optional tags.
                record.info["CLASSIFYCNV_CLASS"] = match["classification"]
                if match["total_score"] is not None:
                    record.info["CLASSIFYCNV_SCORE"] = float(match["total_score"])
                elif "CLASSIFYCNV_SCORE" in record.info:
                    del record.info["CLASSIFYCNV_SCORE"]
                if match["dosage_genes"] != ".":
                    record.info["CLASSIFYCNV_DOSAGE_GENES"] = match["dosage_genes"]
                elif "CLASSIFYCNV_DOSAGE_GENES" in record.info:
                    del record.info["CLASSIFYCNV_DOSAGE_GENES"]
            else:
                # Never fabricate VUS ("Uncertain_significance") or score 0.0 for unscored/unmatched variants.
                record.info["CLASSIFYCNV_CLASS"] = "Not_Evaluated"
                if "CLASSIFYCNV_SCORE" in record.info:
                    del record.info["CLASSIFYCNV_SCORE"]
                if "CLASSIFYCNV_DOSAGE_GENES" in record.info:
                    del record.info["CLASSIFYCNV_DOSAGE_GENES"]

            rec_line = str(record)
            if not rec_line.endswith("\n"):
                rec_line += "\n"
            annotated_records.append((contig_order.get(record.chrom, 10**9), record.chrom, pos1, end, rec_line))

        # Capture the updated header text before closing the input VCF handle.
        header_text = str(in_vcf.header)
        if header_text and not header_text.endswith("\n"):
            header_text += "\n"
        in_vcf.close()

        # Write coordinate-sorted records to a temp VCF, then bgzip-compress and tabix-index atomically.
        fd, uncompressed_path = tempfile.mkstemp(prefix=".classifycnv_tmp_", suffix=".vcf", dir=out_dir)
        os.close(fd)
        try:
            annotated_records.sort(key=lambda x: (x[0], x[1], x[2], x[3]))
            with open(uncompressed_path, "w", encoding="utf-8") as out_vcf:
                out_vcf.write(header_text)
                for _, _, _, _, rec_line in annotated_records:
                    out_vcf.write(rec_line)

            pysam.tabix_compress(uncompressed_path, final_gz_path, force=True)
            pysam.tabix_index(final_gz_path, preset="vcf", force=True)
        finally:
            # Remove the temporary uncompressed staging VCF regardless of compression outcome.
            if os.path.exists(uncompressed_path):
                os.remove(uncompressed_path)
    finally:
        # Remove any temporary sanitised input VCF created during legacy INFO repair.
        if tmp_sanitized_vcf and os.path.exists(tmp_sanitized_vcf):
            os.remove(tmp_sanitized_vcf)

    logging.info(f"ClassifyCNV annotated VCF successfully written to {final_gz_path}")


if __name__ == "__main__":
    main()
