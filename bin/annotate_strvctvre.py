#!/usr/bin/env python3
"""
annotate_strvctvre.py
=====================
Annotates CNV calls (AnnotSV TSV or CNV TSV/CSV) with StrVCTVRE deleteriousness scores
(Sharo et al., Am J Hum Genet 2021) using strict bilateral reciprocal overlap (>= 50%)
and SVTYPE matching (DEL<->DEL/LOSS, DUP<->DUP/GAIN).

StrVCTVRE scores range from 0.0 (benign) to 1.0 (highly pathogenic):
  - Score >= 0.58: 83% sensitivity at 95% specificity for pathogenic exonic SVs.
  - Score >= 0.80: High-confidence pathogenic structural variant.
"""

import argparse
import gzip
import math
import os
import sys
import numpy as np
import pandas as pd
try:
    import pysam
except ImportError:
    pysam = None


# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
except Exception:
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        return fn() or 0
# ---------------------------------------------------------------------------


def parse_args():
    parser = argparse.ArgumentParser(description="Annotate CNVs with StrVCTVRE deleteriousness scores.")
    parser.add_argument("--input", "-i", required=True, help="Input AnnotSV TSV or CNV TSV/CSV.")
    parser.add_argument("--output", "-o", required=True, help="Output TSV path with StrVCTVRE annotations.")
    parser.add_argument("--strvctvre-tabix", "-s", default=None, help="Path to precomputed StrVCTVRE tabix TSV (.tsv.gz).")
    parser.add_argument("--genome-build", default="GRCh38", choices=["GRCh38", "GRCh37", "hg38", "hg19"])
    parser.add_argument("--min-recip-overlap", type=float, default=0.50, help="Minimum bilateral reciprocal overlap (default: 0.50).")
    return parser.parse_args()


def _normalize_svtype(sv_type):
    s = str(sv_type or "").strip().upper().replace("<", "").replace(">", "")
    if "DEL" in s or s == "LOSS":
        return "DEL"
    if "DUP" in s or s == "GAIN":
        return "DUP"
    return s or "CNV"


def _sniff_delimiter(path):
    """Detect tab vs comma delimiter across .tsv, .txt, .bed, .csv, and .gz inputs."""
    lower = str(path).lower()
    if lower.endswith((".tsv", ".tsv.gz", ".bed", ".bed.gz")) or ".tsv." in lower:
        return "\t"
    opener = gzip.open if lower.endswith(".gz") else open
    try:
        with opener(path, "rt", encoding="utf-8-sig", errors="replace") as fh:
            for line in fh:
                s = line.strip()
                if s:
                    if "\t" in line and line.count("\t") >= line.count(","):
                        return "\t"
                    if "," in line:
                        return ","
                    break
    except OSError:
        pass
    return "," if lower.endswith((".csv", ".csv.gz")) else "\t"


def lookup_strvctvre_tabix(tabix_obj, chrom, start, end, sv_type, min_recip_overlap=0.50):
    """
    Query StrVCTVRE tabix file for variants satisfying bilateral reciprocal overlap
    (min(ro1, ro2) >= min_recip_overlap) and SVTYPE compatibility, returning the maximum
    deleteriousness score in [0.0, 1.0]. Supports both 4-column (chrom, start, end, score)
    and 5+-column (chrom, start, end, svtype, score) tabix BED/TSV files.
    """
    if tabix_obj is None:
        return np.nan
    try:
        q_start_f = float(start)
        q_end_f = float(end)
        if not (math.isfinite(q_start_f) and math.isfinite(q_end_f)):
            return np.nan
        q_start = int(q_start_f)
        q_end = int(q_end_f)
    except (ValueError, TypeError, OverflowError):
        return np.nan
    # Convert 1-based VCF/AnnotSV POS to 0-based half-open BED start for exact tabix overlap
    q_start0 = max(0, q_start - 1)
    if q_end <= q_start0:
        return np.nan

    q_len = max(1, q_end - q_start0)
    chrom_str = str(chrom).strip()
    chrom_clean = chrom_str[3:] if chrom_str.lower().startswith("chr") else chrom_str
    queries = [chrom_str, f"chr{chrom_clean}" if chrom_str == chrom_clean else chrom_clean]
    cand_type = _normalize_svtype(sv_type)

    max_score = np.nan
    for qchr in queries:
        try:
            for row in tabix_obj.fetch(qchr, q_start0, q_end):
                fields = row.strip().split("\t")
                if len(fields) < 4:
                    continue
                try:
                    r_start_f = float(fields[1])
                    r_end_f = float(fields[2])
                    if not (math.isfinite(r_start_f) and math.isfinite(r_end_f)):
                        continue
                    r_start = int(r_start_f)
                    r_end = int(r_end_f)
                except (ValueError, TypeError, OverflowError):
                    continue
                r_len = max(1, r_end - r_start)
                ov_len = min(q_end, r_end) - max(q_start0, r_start)
                if ov_len <= 0:
                    continue
                ro1 = ov_len / float(q_len)
                ro2 = ov_len / float(r_len)
                if min(ro1, ro2) < float(min_recip_overlap):
                    continue

                score = np.nan
                if len(fields) == 4:
                    # 4-column untyped BED: chrom, start, end, score
                    try:
                        fv = float(fields[3])
                        if math.isfinite(fv) and 0.0 <= fv <= 1.0:
                            score = fv
                    except ValueError:
                        continue
                else:
                    # 5+-column typed BED/TSV: chrom, start, end, svtype, score
                    rec_type = _normalize_svtype(fields[3])
                    type_ok = (
                        rec_type == cand_type
                        or rec_type in ("CNV", "SV")
                        or cand_type in ("CNV", "SV")
                    )
                    if not type_ok:
                        continue
                    try:
                        fv = float(fields[4])
                        if math.isfinite(fv) and 0.0 <= fv <= 1.0:
                            score = fv
                    except ValueError:
                        continue

                if not np.isnan(score) and (np.isnan(max_score) or score > max_score):
                    max_score = score
            if not np.isnan(max_score):
                break
        except (ValueError, KeyError):
            continue

    return max_score


def main():
    args = parse_args()

    tabix_obj = None
    if args.strvctvre_tabix:
        if not os.path.exists(args.strvctvre_tabix):
            sys.exit(f"ERROR: Specified --strvctvre-tabix file does not exist: {args.strvctvre_tabix}")
        if pysam is None:
            sys.exit("ERROR: pysam is required to read --strvctvre-tabix.")
        try:
            tabix_obj = pysam.TabixFile(args.strvctvre_tabix)
            print(f"[INFO] Opened StrVCTVRE tabix database at {args.strvctvre_tabix}")
        except Exception as e:
            sys.exit(f"ERROR: Could not open StrVCTVRE tabix file {args.strvctvre_tabix}: {e}")
    else:
        print("[INFO] No --strvctvre-tabix supplied; StrVCTVRE_score will be recorded as NaN (strict anti-synthesis policy).")

    sep = _sniff_delimiter(args.input)
    try:
        df = pd.read_csv(args.input, sep=sep, encoding="utf-8-sig", low_memory=False)
    except Exception as e:
        sys.exit(f"Failed to read {args.input}: {e}")

    if df.empty:
        df["StrVCTVRE_score"] = []
        df.to_csv(args.output, sep="\t", index=False)
        return

    chrom_col = next((c for c in ["SV_chrom", "CHROM", "chrom", "chr"] if c in df.columns), None)
    start_col = next((c for c in ["SV_start", "POS", "start"] if c in df.columns), None)
    end_col = next((c for c in ["SV_end", "END", "end"] if c in df.columns), None)
    type_col = next((c for c in ["SV_type", "SVTYPE", "svtype", "cnv_type"] if c in df.columns), None)

    scores = []
    missing_count = 0
    try:
        for _, row in df.iterrows():
            val = np.nan
            if tabix_obj and chrom_col and start_col and end_col:
                chrom = row[chrom_col]
                start = row[start_col]
                end = row[end_col]
                sv_type = row[type_col] if type_col else "CNV"
                val = lookup_strvctvre_tabix(
                    tabix_obj, chrom, start, end, sv_type, min_recip_overlap=args.min_recip_overlap
                )

            if np.isnan(val):
                missing_count += 1
            scores.append(val)
    finally:
        if tabix_obj is not None:
            tabix_obj.close()

    df["StrVCTVRE_score"] = scores
    df.to_csv(args.output, sep="\t", index=False)
    print(f"[SUCCESS] Appended StrVCTVRE_score to {len(df)} records ({missing_count} missing/NaN). Saved to {args.output}")


if __name__ == "__main__":
    __import__("sys").exit(_cnv_run_diag(main, "annotate_strvctvre.py"))
