#!/usr/bin/env python3

# =============================================================================
# Detailed documentation: add-acmg-annotations.py
# Purpose: Merge AnnotSV ACMG annotations back into the rare CNVs report using
#   strict SVTYPE-keyed matching (CHROM, POS, END, SVTYPE) and full-mode rows,
#   then split the annotated results into separate CSV files by ACMG class
#   (5, 4, 3, 2, 1, NA) and high-priority (4_5) without dropping any variants.
# =============================================================================
"""Merge AnnotSV ACMG annotations into rare CNV CSV reports and split outputs by ACMG tier."""

import argparse
import logging
import math
import re
import sys
import pandas as pd

# Emit timestamped operational messages for Nextflow task logs.
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

# Canonical crosswalk mapping AnnotSV numeric, abbreviated, and prose ACMG labels to tiers 1-5.
_ACMG_TEXT_MAP = {
    "5": "5", "class 5": "5", "class_5": "5", "pathogenic": "5", "p": "5",
    "4": "4", "class 4": "4", "class_4": "4", "likely pathogenic": "4", "likely_pathogenic": "4", "lp": "4",
    "3": "3", "class 3": "3", "class_3": "3", "uncertain significance": "3", "uncertain_significance": "3",
    "variant of uncertain significance": "3", "vus": "3",
    "2": "2", "class 2": "2", "class_2": "2", "likely benign": "2", "likely_benign": "2", "lb": "2",
    "1": "1", "class 1": "1", "class_1": "1", "benign": "1", "b": "1",
}

# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
except Exception:
    # Provide standalone fallback wrappers when executed outside the repository bin/ directory.
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        """Write suppressed exception diagnostics to stderr when CNV_DEBUG is enabled."""
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        """Run the main entrypoint directly when shared diagnostic wrappers are unavailable."""
        return fn() or 0
# ---------------------------------------------------------------------------


def parse_args():
    """Parse CLI paths for the rare CNV CSV, AnnotSV TSV report, and output CSV destination."""
    # Register mandatory input CSV, AnnotSV TSV, and master output CSV arguments.
    parser = argparse.ArgumentParser(description="Merge AnnotSV ACMG annotations back into the rare CNVs report.")
    parser.add_argument('--input-csv', required=True, help="Path to the filtered rare CNVs CSV.")
    parser.add_argument('--annotsv-tsv', required=True, help="Path to the AnnotSV TSV annotation report.")
    parser.add_argument('--output-csv', required=True, help="Path to write the final ACMG annotated CSV report.")
    return parser.parse_args()


def standardize_chrom(c):
    """Strip any leading 'chr' prefix and uppercase sex/mitochondrial contigs for exact key joins."""
    # Remove case-insensitive UCSC prefixes so GRCh38 and Ensembl contig identifiers align identically.
    c_str = str(c).strip()
    if c_str.lower().startswith('chr'):
        c_str = c_str[3:]
    return c_str.upper() if c_str.upper() in ("X", "Y", "M", "MT") else c_str


def normalize_svtype(val):
    """Normalise caller or AnnotSV variant types (LOSS/GAIN/DEL/DUP) into canonical DEL, DUP, or CNV."""
    # Strip symbolic brackets and uppercase before resolving canonical copy-number polarity.
    s = str(val or "").strip().upper().replace("<", "").replace(">", "")
    if not s or s in (".", "NA", "NAN", "NONE"):
        return "CNV"
    if "DEL" in s or s == "LOSS":
        return "DEL"
    if "DUP" in s or s == "GAIN":
        return "DUP"
    return s


def get_acmg_group(val):
    """Normalise an AnnotSV ACMG_class value to canonical strings '1'-'5' or 'NA'."""
    # Treat null, blank, dot, and explicit unclassified placeholders as canonical 'NA'.
    if val is None or pd.isna(val):
        return 'NA'
    s = str(val).strip()
    if s == '' or s == '.' or s.lower() in ('na', 'nan', '<na>', 'none', 'unclassified'):
        return 'NA'
    # Strip AnnotSV v3 mode prefixes such as 'full=5' or 'split=3' before dictionary lookup.
    m_pref = re.match(r"^(?:full|split)\s*=\s*(.+)$", s, flags=re.IGNORECASE)
    if m_pref:
        s = m_pref.group(1).strip()
    lower = re.sub(r"\s+", " ", s.lower())
    if lower in _ACMG_TEXT_MAP:
        return _ACMG_TEXT_MAP[lower]
    # Handle integer-valued floats such as '5.0' while rejecting non-integer or out-of-range numbers.
    try:
        f = float(s)
        if math.isfinite(f) and f.is_integer() and 1 <= int(f) <= 5:
            return str(int(f))
    except ValueError:
        pass
    return 'NA'


def main():
    """Merge full-mode AnnotSV ACMG annotations into the rare CNV CSV and export per-tier CSV splits."""
    args = parse_args()

    # 1. Load the rare CNVs CSV
    try:
        # Preserve literal 'NA' tokens and drop any stale annotation columns prior to re-merging.
        final_report = pd.read_csv(args.input_csv, keep_default_na=False)
        cols_to_drop = ['ACMG_class', 'AnnotSV_ranking_score', 'AnnotSV_ranking_criteria', 'OVERLAPPED_GENES']
        final_report = final_report.drop(columns=cols_to_drop, errors='ignore')
    except Exception as e:
        logging.error(f"Failed to read input CSV: {e}")
        sys.exit(1)

    # Emit schema-valid empty master and per-tier CSVs so downstream Nextflow channels never fail on zero calls.
    if final_report.empty:
        logging.warning("Input CSV is empty. No variants to annotate.")
        for col in ['ACMG_class', 'AnnotSV_ranking_score', 'AnnotSV_ranking_criteria', 'OVERLAPPED_GENES']:
            final_report[col] = []
        final_report.to_csv(args.output_csv, index=False)
        base = args.output_csv[:-4] if args.output_csv.endswith('.csv') else args.output_csv
        ext = '.csv' if args.output_csv.endswith('.csv') else ''
        for tier in ['5', '4', '3', '2', '1', 'NA', '4_5']:
            final_report.to_csv(f"{base}_ACMG{tier}{ext}", index=False)
        sys.exit(0)

    # Ensure POS and END in input CSV are integer-typed prior to merge
    final_report['POS'] = pd.to_numeric(final_report['POS'], errors='raise').astype(int)
    final_report['END'] = pd.to_numeric(final_report['END'], errors='raise').astype(int)

    # 2. Load the AnnotSV TSV and merge strictly on (CHROM_std, POS, END, SVTYPE_std)
    logging.info(f"Loading AnnotSV annotations from {args.annotsv_tsv}...")
    try:
        # Retain strictly 'full' AnnotSV rows to avoid duplicating variants across per-gene 'split' rows.
        annotsv_df = pd.read_csv(args.annotsv_tsv, sep='\t', keep_default_na=False, low_memory=False)
        if 'Annotation_mode' in annotsv_df.columns:
            annotsv_full = annotsv_df[
                annotsv_df['Annotation_mode'].astype(str).str.strip().str.lower() == 'full'
            ].copy()
        else:
            annotsv_full = annotsv_df.copy()
        logging.info(f"Loaded {len(annotsv_full)} full annotations from AnnotSV.")

        # Select only the required coordinate, polarity, and clinical ranking columns present in this AnnotSV version.
        cols_to_keep = {
            'SV_chrom': 'SV_chrom_std',
            'SV_start': 'POS',
            'SV_end': 'END',
            'SV_type': 'SVTYPE_annotsv',
            'ACMG_class': 'ACMG_class',
            'AnnotSV_ranking_score': 'AnnotSV_ranking_score',
            'AnnotSV_ranking_criteria': 'AnnotSV_ranking_criteria',
            'Gene_name': 'OVERLAPPED_GENES',
        }
        cols_present = {k: v for k, v in cols_to_keep.items() if k in annotsv_full.columns}
        annotsv_filtered = annotsv_full[list(cols_present.keys())].rename(columns=cols_present)

        if not annotsv_filtered.empty:
            # Coerce AnnotSV coordinates to integers and harmonise contig and SVTYPE keys before joining.
            annotsv_filtered['POS'] = pd.to_numeric(annotsv_filtered['POS'], errors='coerce')
            annotsv_filtered['END'] = pd.to_numeric(annotsv_filtered['END'], errors='coerce')
            annotsv_filtered = annotsv_filtered.dropna(subset=['POS', 'END']).copy()
            annotsv_filtered['POS'] = annotsv_filtered['POS'].astype(int)
            annotsv_filtered['END'] = annotsv_filtered['END'].astype(int)
            annotsv_filtered['CHROM_std'] = annotsv_filtered['SV_chrom_std'].apply(standardize_chrom)
            if 'SVTYPE_annotsv' in annotsv_filtered.columns:
                annotsv_filtered['SVTYPE_std'] = annotsv_filtered['SVTYPE_annotsv'].apply(normalize_svtype)
            else:
                annotsv_filtered['SVTYPE_std'] = 'CNV'

            # Include SVTYPE in the join key whenever both tables carry polarity to prevent DEL/DUP cross-annotation.
            final_report['CHROM_std'] = final_report['CHROM'].apply(standardize_chrom)
            use_svtype_join = 'SVTYPE' in final_report.columns and 'SVTYPE_annotsv' in annotsv_filtered.columns
            if use_svtype_join:
                final_report['SVTYPE_std'] = final_report['SVTYPE'].apply(normalize_svtype)
                join_keys = ['CHROM_std', 'POS', 'END', 'SVTYPE_std']
            else:
                join_keys = ['CHROM_std', 'POS', 'END']

            # Deduplicate AnnotSV rows on the join key so the left merge never inflates variant counts.
            annotsv_filtered = annotsv_filtered.drop_duplicates(subset=join_keys)
            final_report = pd.merge(
                final_report,
                annotsv_filtered.drop(columns=['SV_chrom_std', 'SVTYPE_annotsv'], errors='ignore'),
                on=join_keys,
                how='left',
            )
            final_report = final_report.drop(columns=['CHROM_std', 'SVTYPE_std'], errors='ignore')
        else:
            # Populate explicit empty/NA annotation fields when AnnotSV returned zero full-mode rows.
            for col in ['ACMG_class', 'AnnotSV_ranking_score', 'AnnotSV_ranking_criteria', 'OVERLAPPED_GENES']:
                final_report[col] = 'NA' if col == 'ACMG_class' else ''
        logging.info("Successfully merged AnnotSV annotations into final report.")
    except Exception as e:
        logging.error(f"Fatal error loading or merging AnnotSV annotations: {e}")
        sys.exit(1)

    # Normalise ACMG_class cleanly while leaving missing ranking scores empty (never fabricate 0.0)
    if 'ACMG_class' not in final_report.columns:
        final_report['ACMG_class'] = 'NA'
    final_report['ACMG_class'] = final_report['ACMG_class'].apply(get_acmg_group)

    # 3. Sort for readability (by Chromosome, then Position)
    final_report['CHROM'] = final_report['CHROM'].astype(str)
    final_report = final_report.sort_values(by=['CHROM', 'POS', 'END'])

    # 4. Save master annotated CSV
    final_report.to_csv(args.output_csv, index=False)
    logging.info(f"Successfully wrote ACMG annotated rare CNV report to {args.output_csv}")

    # 5. Split by canonical ACMG class (every row belongs to exactly one class in 1..5 or NA)
    grouped_acmg = final_report['ACMG_class']
    base = args.output_csv[:-4] if args.output_csv.endswith('.csv') else args.output_csv
    ext = '.csv' if args.output_csv.endswith('.csv') else ''

    # Write mutually exclusive per-tier CSV files covering Pathogenic (5) through Benign (1) and NA.
    for acmg_val in ['5', '4', '3', '2', '1', 'NA']:
        sub_df = final_report[grouped_acmg == acmg_val]
        out_path = f"{base}_ACMG{acmg_val}{ext}"
        sub_df.to_csv(out_path, index=False)
        logging.info(f"Wrote {len(sub_df)} CNVs with ACMG={acmg_val} to {out_path}")

    # 6. Combined high-priority diagnostic tier (ACMG 4 & 5)
    high_priority_df = final_report[grouped_acmg.isin(['4', '5'])]
    out_path_high = f"{base}_ACMG4_5{ext}"
    high_priority_df.to_csv(out_path_high, index=False)
    logging.info(f"Wrote {len(high_priority_df)} CNVs with ACMG=4 and ACMG=5 to {out_path_high}")


if __name__ == '__main__':
    __import__("sys").exit(_cnv_run_diag(main, "add-acmg-annotations.py"))
