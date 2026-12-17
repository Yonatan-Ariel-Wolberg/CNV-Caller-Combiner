#!/usr/bin/env python3
"""
bin/vcf_to_classifycnv_bed.py

Converts input VCF/BCF to a strictly 0-based 4-column BED file
(chrom, start0, end, type: DEL or DUP) required by ClassifyCNV.py.
Non-DEL/DUP structural variants (e.g. INS, INV, BND, ambiguous CNV) are skipped
because ClassifyCNV only scores constitutional deletions and duplications.
"""

import gzip
import math
import re
import sys
import pysam


# Match symbolic copy-number ALT tags such as <CN0>, <CN=3>, or bare CN2.
_CN_ALLELE_RE = re.compile(r"^<?CN=?(\d+)>?$", re.IGNORECASE)


def _classify_single_allele_token(token, diploid_cn_mode=False):
    """Map a single ALT/SVTYPE token to 'DEL', 'DUP', or None."""
    s = str(token or "").strip().upper()
    # Ignore reference-placeholder and gVCF spanning-deletion/non-ref symbols.
    if not s or s in (".", "N", "<NON_REF>", "*"):
        return None
    clean = s.replace("<", "").replace(">", "")
    if "DEL" in clean or clean == "LOSS":
        return "DEL"
    if "DUP" in clean or clean == "GAIN":
        return "DUP"
    # Interpret symbolic CN alleles differently for diploid total-CN vs haploid per-allele CN encodings.
    m = _CN_ALLELE_RE.match(s)
    if m:
        cn = int(m.group(1))
        if diploid_cn_mode:
            # Diploid copy-number encoding (e.g. CN=0/1 loss, CN=2 neutral, CN>=3 gain).
            if cn < 2:
                return "DEL"
            if cn > 2:
                return "DUP"
            return None
        # Haploid per-allele encoding (CN0 deletion, CN1 reference, CN>=2 duplication).
        if cn == 0:
            return "DEL"
        if cn >= 2:
            return "DUP"
    return None


def resolve_classifycnv_svtypes(info_svtype, alts, sample_gts=None):
    """
    Resolve DEL/DUP polarity without multi-allelic DUP->DEL inversion:
      1. Inspect INFO/SVTYPE strictly first (so SVTYPE=DUP with ALT=<DEL>,<DUP> stays DUP).
      2. If SVTYPE is generic ('CNV'/'MCNV') or absent, resolve called ALT allele(s) via
         sample GT indices when sample genotypes exist, else inspect all ALT alleles.
      3. Return an ordered list of unique resolved types subset of ['DEL', 'DUP'].
    """
    # Step 1: Honour explicit non-generic INFO/SVTYPE before consulting multiallelic ALT lists.
    info_clean = str(info_svtype or "").strip().upper().replace("<", "").replace(">", "")
    if info_clean and info_clean not in ("CNV", "MCNV", "SV", "."):
        if "DEL" in info_clean or info_clean == "LOSS":
            return ["DEL"]
        if "DUP" in info_clean or info_clean == "GAIN":
            return ["DUP"]
        # Explicit non-CNV SVTYPE (e.g. INS, INV, BND) -> skip.
        return []

    alt_list = [str(a).strip() for a in (alts or []) if str(a).strip() and str(a).strip() != "."]
    if not alt_list:
        return []

    # Detect diploid copy-number ALT conventions (e.g. <CN=1>,<CN=2> or simultaneous CN1+CN2 alleles).
    upper_alts = [a.upper() for a in alt_list]
    diploid_cn_mode = any("=" in a for a in upper_alts) or (
        any(_CN_ALLELE_RE.match(a) and int(_CN_ALLELE_RE.match(a).group(1)) == 1 for a in upper_alts)
        and any(_CN_ALLELE_RE.match(a) and int(_CN_ALLELE_RE.match(a).group(1)) == 2 for a in upper_alts)
    )

    # Step 2: Use non-reference sample GT indices to pick the actually called ALT allele(s).
    resolved = []
    if sample_gts:
        called_indices = []
        for gt_raw in sample_gts:
            if gt_raw is None:
                continue
            # Support both pysam integer GT tuples and raw text GT strings from the fallback parser.
            if isinstance(gt_raw, (tuple, list)):
                for a_idx in gt_raw:
                    if isinstance(a_idx, int) and a_idx > 0:
                        called_indices.append(a_idx)
            else:
                gt_s = str(gt_raw).strip()
                if not gt_s or gt_s in (".", "./.", ".|.", "0", "0/0", "0|0"):
                    continue
                for tok in re.split(r"[/|]", gt_s):
                    if tok.isdigit() and int(tok) > 0:
                        called_indices.append(int(tok))
        # Map 1-based ALT allele indices to canonical DEL/DUP labels while deduplicating.
        for a_idx in called_indices:
            if 1 <= a_idx <= len(alt_list):
                t = _classify_single_allele_token(alt_list[a_idx - 1], diploid_cn_mode=diploid_cn_mode)
                if t and t not in resolved:
                    resolved.append(t)
        if resolved:
            return resolved
        # If genotypes were explicitly present and all were reference/uncalled, do not emit.
        if any(g not in (None, "", ".", "./.", ".|.") for g in sample_gts):
            return []

    # Step 3: For site-only VCFs lacking genotypes, classify every ALT allele token directly.
    for alt_tok in alt_list:
        t = _classify_single_allele_token(alt_tok, diploid_cn_mode=diploid_cn_mode)
        if t and t not in resolved:
            resolved.append(t)
    return resolved


def _extract_bed_fallback_text(vcf_path, bed_path):
    """Line-level fallback parser for legacy/malformed FORMAT VCFs that htslib rejects."""
    opener = gzip.open if vcf_path.endswith(".gz") else open
    count = 0
    skipped = 0
    with opener(vcf_path, "rt", encoding="utf-8", errors="replace") as fin, open(bed_path, "w", encoding="utf-8") as out:
        for line in fin:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 8:
                continue
            chrom = parts[0]
            try:
                pos = int(parts[1])
            except ValueError:
                continue
            # Parse ALT alleles and key=value INFO tags manually without relying on htslib schema checks.
            alts_list = parts[4].split(",") if parts[4] else []
            info_dict = {}
            for tok in parts[7].split(";"):
                if "=" in tok:
                    k, val = tok.split("=", 1)
                    info_dict[k] = val

            # Extract GT strings across all sample columns when present.
            sample_gts = None
            if len(parts) >= 10:
                fmt_keys = parts[8].split(":")
                gt_idx = fmt_keys.index("GT") if "GT" in fmt_keys else 0
                sample_gts = []
                for s_col in parts[9:]:
                    s_vals = s_col.split(":")
                    sample_gts.append(s_vals[gt_idx] if gt_idx < len(s_vals) else ".")

            svtypes = resolve_classifycnv_svtypes(info_dict.get("SVTYPE", ""), alts_list, sample_gts=sample_gts)
            if not svtypes:
                skipped += 1
                continue
            # Convert 1-based VCF POS to 0-based BED start and reconstruct END from INFO/END or SVLEN.
            start0 = max(0, pos - 1)
            end = start0 + 1
            if "END" in info_dict:
                try:
                    ef = float(info_dict["END"].split(",")[0])
                    if math.isfinite(ef):
                        end = int(ef)
                except (ValueError, TypeError, OverflowError):
                    pass
            elif "SVLEN" in info_dict:
                try:
                    sf = float(info_dict["SVLEN"].split(",")[0])
                    if math.isfinite(sf) and abs(int(sf)) > 0:
                        end = start0 + abs(int(sf))
                except (ValueError, TypeError, OverflowError):
                    pass
            # Enforce positive half-open BED interval width (end >= start0 + 1).
            if end <= start0:
                end = start0 + 1
            for svtype in svtypes:
                out.write(f"{chrom}\t{start0}\t{end}\t{svtype}\n")
                count += 1
    return count, skipped


def _extract_raw_info_token(rec, key):
    """Read raw key=value token from str(rec) INFO when pysam hides reserved/undeclared tags."""
    prefix = f"{key}="
    # Inspect the raw INFO column directly to bypass htslib's reserved-tag filtering.
    try:
        cols = str(rec).split("\t", 8)
        if len(cols) >= 8 and cols[7] and cols[7] != ".":
            for tok in cols[7].split(";"):
                if tok.startswith(prefix):
                    return tok[len(prefix):]
    except Exception:
        pass
    return None


def _extract_info_svtype(rec):
    """Extract INFO/SVTYPE from a pysam VariantRecord, falling back to raw text when undeclared."""
    info_svtype = ""
    # Prefer structured pysam INFO access when the header declares SVTYPE cleanly.
    try:
        if "SVTYPE" in rec.info:
            val = rec.info["SVTYPE"]
            if isinstance(val, (list, tuple)):
                val = val[0] if val else ""
            info_svtype = "" if val is None else val
    except (KeyError, ValueError):
        info_svtype = ""
    # Fall back to raw INFO parsing when SVTYPE is missing from the VCF header definitions.
    if not info_svtype:
        raw_svt = _extract_raw_info_token(rec, "SVTYPE")
        if raw_svt:
            info_svtype = raw_svt.split(",", 1)[0].strip()
    return info_svtype


def _extract_record_end(rec, start0):
    """Determine exact 0-based BED end coordinate from INFO/END, raw END, SVLEN, or rec.stop."""
    # Priority 1: Structured INFO/END tag when exposed by pysam.
    try:
        if "END" in rec.info and rec.info["END"] is not None:
            val = rec.info["END"]
            if isinstance(val, (list, tuple)):
                val = val[0] if val else None
            if val is not None:
                ef = float(val)
                if math.isfinite(ef):
                    return int(ef)
    except (KeyError, ValueError, TypeError, OverflowError):
        pass
    # Priority 2: Raw INFO/END token because htslib hides reserved END and may drift rec.stop via SVLEN.
    raw_end = _extract_raw_info_token(rec, "END")
    if raw_end is not None:
        first_end = raw_end.split(",", 1)[0].strip()
        if first_end and first_end != ".":
            try:
                ef = float(first_end)
                if math.isfinite(ef):
                    return int(ef)
            except (ValueError, TypeError, OverflowError):
                pass
    # Priority 3: Derive end from absolute INFO/SVLEN when END is genuinely absent.
    try:
        if "SVLEN" in rec.info and rec.info["SVLEN"] is not None:
            val = rec.info["SVLEN"]
            if isinstance(val, (list, tuple)):
                val = val[0] if val else None
            if val is not None:
                sf = float(val)
                if math.isfinite(sf) and abs(int(sf)) > 0:
                    return start0 + abs(int(sf))
    except (KeyError, ValueError, TypeError, OverflowError):
        pass
    # Priority 4: Default to pysam's computed stop coordinate.
    return int(rec.stop)


def main():
    """Convert an input VCF/BCF into a 4-column 0-based DEL/DUP BED file for ClassifyCNV."""
    if len(sys.argv) < 3:
        sys.exit(f"Usage: {sys.argv[0]} <input.vcf.gz> <output.bed>")

    vcf_path = sys.argv[1]
    bed_path = sys.argv[2]

    count = 0
    skipped = 0
    # Stream through pysam first, falling back to the raw text parser if htslib rejects malformed headers.
    try:
        with pysam.VariantFile(vcf_path) as v, open(bed_path, "w", encoding="utf-8") as out:
            for rec in v:
                info_svtype = _extract_info_svtype(rec)
                alts_list = [str(a) for a in (rec.alts or [])]
                sample_gts = None
                if len(rec.samples) > 0:
                    sample_gts = [s.get("GT") for s in rec.samples.values()]

                svtypes = resolve_classifycnv_svtypes(info_svtype, alts_list, sample_gts=sample_gts)
                if not svtypes:
                    skipped += 1
                    continue

                # Strictly 0-based BED start (rec.start == rec.pos - 1).
                start0 = max(0, int(rec.start))
                end = _extract_record_end(rec, start0)

                # Clamp degenerate intervals so ClassifyCNV never receives zero-length BED spans.
                if end <= start0:
                    end = start0 + 1

                for svtype in svtypes:
                    out.write(f"{rec.chrom}\t{start0}\t{end}\t{svtype}\n")
                    count += 1
    except (ValueError, OSError):
        count, skipped = _extract_bed_fallback_text(vcf_path, bed_path)

    print(
        f"[vcf_to_classifycnv_bed] Extracted {count} DEL/DUP variants (0-based BED) into {bed_path} "
        f"(skipped {skipped} non-DEL/DUP records)"
    )


if __name__ == "__main__":
    main()
