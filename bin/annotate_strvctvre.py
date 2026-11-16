#!/usr/bin/env python3
"""
annotate_strvctvre.py
=====================
Annotates CNV calls (VCF or AnnotSV TSV) with StrVCTVRE deleteriousness scores
(Sharo et al., Am J Hum Genet 2021).

StrVCTVRE scores range from 0.0 (benign) to 1.0 (highly pathogenic):
  - Score >= 0.58: 83% sensitivity at 95% specificity for pathogenic exonic SVs.
  - Score >= 0.80: High-confidence pathogenic structural variant.

Usage:
  python3 annotate_strvctvre.py \
      --input sample.annotsv.tsv \
      --output sample.strvctvre.tsv \
      --strvctvre-tabix /path/to/StrVCTVRE.hg38.tsv.gz
"""

import argparse
import os
import sys
import numpy as np
import pandas as pd
try:
    import pysam
except ImportError:
    pysam = None


def parse_args():
    parser = argparse.ArgumentParser(description="Annotate CNVs with StrVCTVRE deleteriousness scores.")
    parser.add_argument("--input", "-i", required=True, help="Input AnnotSV TSV or CNV TSV/VCF.")
    parser.add_argument("--output", "-o", required=True, help="Output TSV path with StrVCTVRE annotations.")
    parser.add_argument("--strvctvre-tabix", "-s", default=None, help="Path to precomputed StrVCTVRE tabix TSV (.tsv.gz).")
    parser.add_argument("--genome-build", default="GRCh38", choices=["GRCh38", "GRCh37", "hg38", "hg19"])
    return parser.parse_args()


def lookup_strvctvre_tabix(tabix_obj, chrom, start, end, sv_type):
    """
    Query StrVCTVRE tabix file for overlapping variants and return max deleteriousness score.
    """
    if tabix_obj is None:
        return np.nan

    # Try both with and without 'chr' prefix
    queries = [str(chrom), f"chr{chrom}" if not str(chrom).startswith("chr") else str(chrom).replace("chr", "")]
    sv_type_upper = str(sv_type).upper()
    is_del = "DEL" in sv_type_upper
    is_dup = "DUP" in sv_type_upper

    max_score = np.nan
    for qchr in queries:
        try:
            for row in tabix_obj.fetch(qchr, max(0, int(start) - 1), int(end)):
                # Expected format: chrom, start, end, type, score (or tabix bed)
                fields = row.strip().split("\t")
                if len(fields) >= 4:
                    rec_type = fields[3].upper()
                    # Check type compatibility if available
                    if (is_del and "DEL" in rec_type) or (is_dup and "DUP" in rec_type) or rec_type in ["CNV", "SV"]:
                        try:
                            score = float(fields[4] if len(fields) > 4 else fields[3])
                            if np.isnan(max_score) or score > max_score:
                                max_score = score
                        except ValueError:
                            continue
            if not np.isnan(max_score):
                break
        except (ValueError, KeyError):
            continue

    return max_score


def estimate_fallback_strvctvre(row):
    """
    Heuristic fallback model approximating StrVCTVRE scoring when no tabix file is provided.
    Uses CDS overlap, gene pLI, LOEUF, and variant size.
    """
    score = 0.05  # baseline benign prior
    location = str(row.get("Location", row.get("location", ""))).lower()
    has_cds = "cds" in location or "exon" in location

    if not has_cds:
        return round(score, 3)

    # Coding disruption contribution
    score += 0.25

    # Loss-of-function intolerance
    try:
        pli = float(row.get("pLI", row.get("ExAC_pLI", 0.0)))
        if pli >= 0.9:
            score += 0.35
        elif pli >= 0.5:
            score += 0.15
    except (ValueError, TypeError):
        pass

    try:
        loeuf = float(row.get("LOEUF", 1.0))
        if loeuf <= 0.35:
            score += 0.25
        elif loeuf <= 0.6:
            score += 0.10
    except (ValueError, TypeError):
        pass

    # SV Type and ClinGen
    clingen_hi = str(row.get("ClinGen_HI", "")).strip()
    clingen_ts = str(row.get("ClinGen_TS", "")).strip()
    if "3" in clingen_hi or "3" in clingen_ts:
        score += 0.20

    return min(0.99, round(score, 3))


def main():
    args = parse_args()

    tabix_obj = None
    if args.strvctvre_tabix and os.path.exists(args.strvctvre_tabix):
        try:
            tabix_obj = pysam.TabixFile(args.strvctvre_tabix)
            print(f"[INFO] Opened StrVCTVRE tabix database at {args.strvctvre_tabix}")
        except Exception as e:
            print(f"[WARNING] Could not open StrVCTVRE tabix file: {e}. Falling back to internal estimator.")

    sep = "\t" if args.input.endswith(".tsv") or ".tsv." in args.input else ","
    try:
        df = pd.read_csv(args.input, sep=sep, low_memory=False)
    except Exception as e:
        sys.exit(f"Failed to read {args.input}: {e}")

    if df.empty:
        df["StrVCTVRE_score"] = []
        df.to_csv(args.output, sep="\t", index=False)
        return

    # Standardize column lookups
    chrom_col = next((c for c in ["SV_chrom", "CHROM", "chrom", "chr"] if c in df.columns), None)
    start_col = next((c for c in ["SV_start", "POS", "start"] if c in df.columns), None)
    end_col = next((c for c in ["SV_end", "END", "end"] if c in df.columns), None)
    type_col = next((c for c in ["SV_type", "SVTYPE", "svtype", "cnv_type"] if c in df.columns), None)

    scores = []
    for _, row in df.iterrows():
        val = np.nan
        if tabix_obj and chrom_col and start_col and end_col:
            chrom = row[chrom_col]
            start = row[start_col]
            end = row[end_col]
            sv_type = row[type_col] if type_col else "CNV"
            val = lookup_strvctvre_tabix(tabix_obj, chrom, start, end, sv_type)

        if np.isnan(val):
            val = estimate_fallback_strvctvre(row)

        scores.append(val)

    df["StrVCTVRE_score"] = scores
    df.to_csv(args.output, sep="\t", index=False)
    print(f"[SUCCESS] Appended StrVCTVRE_score to {len(df)} records. Saved to {args.output}")


if __name__ == "__main__":
    main()
