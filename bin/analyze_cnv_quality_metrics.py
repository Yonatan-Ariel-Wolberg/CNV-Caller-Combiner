#!/usr/bin/env python3

# =============================================================================
# Detailed documentation: analyze_cnv_quality_metrics.py (OPTIMIZED)
# Purpose: This pipeline helper script extracts, compiles, and assesses CNV call-level
#   quality metrics from filtered VCF files for each sample, maps SVTYPE annotations
#   from AnnotSV, and counts overlapping probes from a target design BED file.
# =============================================================================

"""Extract call-level VCF quality metrics, AnnotSV SVTYPEs, and target probe counts for rare CNVs."""

import os
import argparse
import glob
import gzip
import pandas as pd
import numpy as np
from bisect import bisect_left

# --- Shared CNV-Caller-Combiner error-handling & exact interval utilities ---
try:
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
    from lib.interval_utils import build_interval_index as _build_interval_index, count_overlaps as _count_overlaps
except Exception:
    # Provide lightweight fallbacks when invoked outside the full repository layout
    _build_interval_index = None
    _count_overlaps = None
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        """Log suppressed exceptions to stderr when CNV_DEBUG is enabled."""
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        """Invoke fn directly when shared diagnostic wrappers are unavailable."""
        return fn() or 0
# ---------------------------------------------------------------------------

def parse_args():
    """Parse CLI paths for annotated rare CNVs, AnnotSV table, per-sample VCFs, and target BED."""
    # Register all mandatory inputs and report output paths for the quality-metrics stage.
    parser = argparse.ArgumentParser(description="Extract and assess CNV call-level VCF quality metrics.")
    parser.add_argument('--input-csv', required=True, help="Path to the annotated rare CNVs CSV file.")
    parser.add_argument('--annotsv-tsv', required=True, help="Path to the AnnotSV TSV file (for recovering SVTYPE).")
    parser.add_argument('--vcf-dir', required=True, help="Directory containing the individual sample filtered VCF files.")
    parser.add_argument('--probes-bed', required=True, help="Path to the target probes BED file.")
    parser.add_argument('--run-name', required=True, help="Name of the pipeline run (e.g. Control or Mosdepth).")
    parser.add_argument('--output-summary', required=True, help="Path to write the formatted summary text report.")
    parser.add_argument('--output-csv', required=True, help="Path to write the detailed call-level metrics CSV.")
    return parser.parse_args()

def standardize_chrom(c):
    """Strip any leading 'chr' prefix so VCF, CSV, and BED chromosomes match reliably."""
    # Remove case-insensitive UCSC prefixes so GRCh38 and Ensembl contig names align cleanly.
    c_str = str(c).strip()
    if c_str.lower().startswith('chr'):
        return c_str[3:]
    return c_str

def _safe_float(val):
    """Convert a VCF or tabular cell value to float, returning None on missing tokens."""
    # Guard against null references and canonical VCF/tabular missing-value placeholders.
    if val is None:
        return None
    s = str(val).strip()
    if s in ('', '.', 'NA', 'NaN', 'nan', 'None'):
        return None
    # Return None on unparseable strings rather than raising during cohort streaming.
    try:
        return float(s)
    except ValueError:
        return None


def _safe_int(val):
    """Convert a numeric field to a rounded int, returning None if missing or non-numeric."""
    # Parse via _safe_float first so integer-like decimal strings (e.g. '12.0') convert reliably.
    f = _safe_float(val)
    if f is None:
        return None
    try:
        return int(round(f))
    except (ValueError, OverflowError):
        return None


def _normalize_svtype(raw_val, alt_val=""):
    """Normalise caller-specific SVTYPE/ALT labels (LOSS/GAIN/DEL/DUP) into canonical DEL or DUP."""
    # Check explicit INFO/SVTYPE or CSV polarity strings before inspecting symbolic ALT alleles.
    s = str(raw_val or "").strip().upper()
    if s.startswith("DEL") or s == "LOSS":
        return "DEL"
    if s.startswith("DUP") or s == "GAIN":
        return "DUP"
    # Fall back to inspecting the symbolic ALT allele when INFO/SVTYPE is generic
    a = str(alt_val or "").strip().upper()
    if "DEL" in a:
        return "DEL"
    if "DUP" in a:
        return "DUP"
    return s if s else "UNKNOWN"


def parse_vcf(vcf_path):
    """
    Parses a single sample CNV VCF file to extract records grouped by chromosome and sorted by position.
    """
    # Return an empty mapping cleanly if the resolved VCF path is missing on disk.
    records_by_chrom = {}
    if not os.path.exists(vcf_path):
        return records_by_chrom

    # Select transparent gzip or plain-text file reader based on the filename suffix.
    parsed_records = []
    opener = gzip.open if vcf_path.endswith('.gz') else open

    # Stream variant lines and extract coordinates, SVTYPE, QUAL, and key FORMAT quality metrics
    with opener(vcf_path, 'rt', encoding='utf-8', errors='replace') as f:
        for line in f:
            # Skip VCF header lines and malformed records lacking a sample FORMAT column.
            if line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if len(parts) < 10:
                continue

            # Parse standardised contig, 1-based start position, ALT allele, and QUAL score.
            chrom = standardize_chrom(parts[0])
            pos = _safe_int(parts[1])
            if pos is None:
                continue
            alt = parts[4]
            qual = _safe_float(parts[5])

            # Parse END, SVLEN, and SVTYPE tags from the semicolon-delimited INFO column
            info = parts[7]
            end = None
            svlen = None
            svtype_raw = ""
            for field in info.split(';'):
                if field.startswith('END='):
                    end = _safe_int(field.split('=', 1)[1])
                elif field.startswith('SVLEN='):
                    svlen_v = _safe_int(field.split('=', 1)[1].split(',')[0])
                    if svlen_v is not None:
                        svlen = abs(svlen_v)
                elif field.startswith('SVTYPE='):
                    svtype_raw = field.split('=', 1)[1]

            # Reconstruct missing END coordinates from POS + |SVLEN| when INFO/END is omitted.
            if end is None:
                end = (pos + svlen) if (svlen is not None and svlen > 0) else pos
            svtype = _normalize_svtype(svtype_raw, alt)

            # Map per-sample FORMAT tags (SM segment mean, CN copy number, BC bin count, LR log-ratio)
            fmt_keys = parts[8].split(':')
            fmt_vals = parts[9].split(':')
            fmt_map = dict(zip(fmt_keys, fmt_vals))

            sm = _safe_float(fmt_map.get('SM'))
            cn = _safe_int(fmt_map.get('CN'))
            bc = _safe_int(fmt_map.get('BC'))
            lr = _safe_float(fmt_map.get('LR'))

            # Sum multi-valued paired-end (PE) read support when formatted as comma-separated counts
            pe_val = 0
            if 'PE' in fmt_map and fmt_map['PE'] not in ('.', '', 'NA'):
                try:
                    pe_val = sum(int(x) for x in fmt_map['PE'].split(',') if x not in ('', '.'))
                except Exception as _exc:
                    _cnv_log_suppressed("analyze_cnv_quality_metrics.py:pe", _exc)

            # Append a lightweight dictionary for fast binary-search lookup during sample matching.
            parsed_records.append({
                'chrom': chrom,
                'pos': pos,
                'end': end,
                'svtype': svtype,
                'qual': qual,
                'sm': sm,
                'cn': cn,
                'bc': bc,
                'lr': lr,
                'pe': pe_val,
            })

    # Bucket records by standardised chromosome and sort by start position for binary search
    for rec in parsed_records:
        records_by_chrom.setdefault(rec['chrom'], []).append(rec)

    for chrom in records_by_chrom:
        records_by_chrom[chrom].sort(key=lambda x: x['pos'])

    return records_by_chrom

def load_probes(probes_bed_path):
    """Read a target probes BED file into a DataFrame with integer coordinates and canonical chromosomes."""
    # Return None gracefully if the probe BED file is absent or unreadable.
    if os.path.exists(probes_bed_path):
        try:
            # Parse first three BED columns while filtering out malformed or non-numeric coordinate rows
            probes_df = pd.read_csv(probes_bed_path, sep='\t', header=None, comment='#', names=['CHROM', 'START', 'END'], usecols=[0, 1, 2])
            probes_df = probes_df[pd.to_numeric(probes_df['START'], errors='coerce').notnull()]
            probes_df = probes_df[pd.to_numeric(probes_df['END'], errors='coerce').notnull()]
            probes_df['START'] = probes_df['START'].astype(int)
            probes_df['END'] = probes_df['END'].astype(int)
            probes_df['CHROM_std'] = probes_df['CHROM'].apply(standardize_chrom)
            return probes_df
        except Exception as e:
            print(f"Error loading probes BED: {e}")
    return None

def build_probe_counter(probes_df):
    """
    Builds an exact O(log N + k) IntervalIndex probe-overlap counter (AUD-082)
    with zero 50 kb heuristic cutoff and strict 0-based BED coordinate alignment.
    """
    # Return None when no valid target probes are available so callers default Probe_Count to 0.
    if probes_df is None or probes_df.empty:
        return None

    # Pre-build per-chromosome interval structures once so per-CNV lookups stay fast
    probe_indices = {}
    for chrom, group in probes_df.groupby('CHROM_std'):
        ivs = list(zip(group['START'].astype(int), group['END'].astype(int)))
        # Prefer O(log N + k) IntervalIndex; fall back to sorted tuples when standalone.
        if _build_interval_index is not None:
            probe_indices[chrom] = _build_interval_index(ivs)
        else:
            sorted_ivs = sorted((s, e) for s, e in ivs if e > s)
            probe_indices[chrom] = sorted_ivs

    def count_overlapping_probes(chrom_std, pos_1based, end_1based):
        """Count BED probes overlapping a 1-based inclusive CNV interval [pos_1based, end_1based]."""
        idx_obj = probe_indices.get(chrom_std)
        if not idx_obj:
            return 0
        # Convert 1-based VCF coordinates to 0-based half-open BED query coordinates
        q_start = max(0, int(pos_1based) - 1)
        q_end = int(end_1based)
        if q_end <= q_start:
            return 0
        # Dispatch to the shared IntervalIndex counter or run an exact linear half-open overlap count.
        if _count_overlaps is not None and _build_interval_index is not None:
            return _count_overlaps(idx_obj, q_start, q_end)
        return sum(1 for p_start, p_end in idx_obj if p_start < q_end and p_end > q_start)

    return count_overlapping_probes

def main():
    """Match rare annotated CNVs back to per-sample VCF metrics and write summary reports."""
    args = parse_args()
    
    # Load rare CNV input CSV and handle empty callsets without failing downstream steps
    df = pd.read_csv(args.input_csv, keep_default_na=False)
    if df.empty:
        print("Input CSV is empty. Writing empty outputs.")
        with open(args.output_summary, 'w') as out:
            out.write("No CNVs detected for quality metrics analysis.\n")
        pd.DataFrame().to_csv(args.output_csv, index=False)
        return
        
    # Coerce coordinates to integers, normalise chromosomes, and derive variant span in bp.
    df['POS'] = df['POS'].astype(int)
    df['END'] = df['END'].astype(int)
    df['CHROM_std'] = df['CHROM'].apply(standardize_chrom)
    df['Size'] = df['END'] - df['POS']
    
    # Back-fill missing SVTYPE entries from the full-mode rows of the AnnotSV TSV when provided
    svtype_map = None
    if args.annotsv_tsv and os.path.exists(args.annotsv_tsv):
        annotsv_path = args.annotsv_tsv
        try:
            # Deduplicate full-mode AnnotSV records on (CHROM_std, POS, END) to preserve row cardinality.
            annotsv_full = pd.read_csv(annotsv_path, sep='\t', keep_default_na=False, low_memory=False)
            annotsv_full = annotsv_full[annotsv_full['Annotation_mode'] == 'full']
            annotsv_map = annotsv_full[['SV_chrom', 'SV_start', 'SV_end', 'SV_type']].copy()
            annotsv_map['CHROM_std'] = annotsv_map['SV_chrom'].apply(standardize_chrom)
            annotsv_map['POS'] = annotsv_map['SV_start'].astype(int)
            annotsv_map['END'] = annotsv_map['SV_end'].astype(int)
            annotsv_map = annotsv_map.rename(columns={'SV_type': 'AnnotSV_SV_type'})
            svtype_map = annotsv_map[['CHROM_std', 'POS', 'END', 'AnnotSV_SV_type']].drop_duplicates(
                subset=['CHROM_std', 'POS', 'END'], keep='first'
            )
        except Exception as e:
            print(f"Error loading AnnotSV map: {e}")
            
    # Left-join AnnotSV SVTYPE onto the rare CNV table and replace blank tokens with 'UNKNOWN'.
    if svtype_map is not None:
        df = pd.merge(df, svtype_map, on=['CHROM_std', 'POS', 'END'], how='left')
        df['SVTYPE'] = df['AnnotSV_SV_type'].fillna(df['SVTYPE'])
        df = df.drop(columns=['AnnotSV_SV_type'])
        
    df['SVTYPE'] = df['SVTYPE'].replace({'NA': 'UNKNOWN', '': 'UNKNOWN'})
    
    # Build exact probe-overlap index once before iterating over samples
    probes_df = load_probes(args.probes_bed)
    probe_counter = build_probe_counter(probes_df)
    
    # Cache parsed VCF dictionaries by path so cohort VCFs are never re-read across samples.
    vcf_cache = {}
    extracted_data = []
    
    # Process each sample using fast itertuples loops and prioritised VCF filename discovery
    for sample, sample_group in df.groupby('SAMPLE'):
        # Delimiter-anchored patterns prevent prefix collisions (e.g. Sample1 vs Sample10; AUD-087)
        candidate_patterns = [
            f"{sample}.breakpoint-refined*.vcf*",
            f"{sample}.intra-sample-merged*.vcf*",
            f"{sample}.quality-normalised*.vcf*",
            f"{sample}.quality-filtered*.vcf*",
            f"{sample}.raw*.vcf*",
            f"{sample}.refined.vcf*",
            f"{sample}.intra-merge*.vcf*",
            f"{sample}.md_filtered.cnv.vcf*",
            f"{sample}_filtered.cnv.vcf*",
            f"{sample}.vcf*",
            f"{sample}.*.vcf*",
            f"{sample}_*.vcf*",
            f"{sample}-*.vcf*",
        ]
        # Pick the highest-priority non-index VCF matching this sample
        vcf_path = None
        for pat in candidate_patterns:
            matches = sorted(glob.glob(os.path.join(args.vcf_dir, pat)))
            matches = [m for m in matches if not m.endswith(('.tbi', '.csi'))]
            if matches:
                vcf_path = matches[0]
                break

        # Support passing a single multi-sample cohort VCF directly via --vcf-dir.
        if not vcf_path or not os.path.exists(vcf_path):
            if os.path.isfile(args.vcf_dir):
                vcf_path = args.vcf_dir
            else:
                vcf_path = None

        # Cache parsed VCF records by path so cohort VCFs are read only once
        if vcf_path is not None:
            if vcf_path not in vcf_cache:
                vcf_cache[vcf_path] = parse_vcf(vcf_path)
            vcf_records = vcf_cache[vcf_path]
        else:
            # Retain sample rows with None VCF metrics & exact Probe_Count (AUD-087)
            vcf_records = {}

        # Match each CNV to its closest same-type VCF record within +/-1 kb breakpoint tolerance
        for row in sample_group.itertuples(index=False):
            chrom = row.CHROM_std
            pos = row.POS
            end = row.END
            row_svtype = _normalize_svtype(row.SVTYPE)

            best_match = None
            best_overlap = -1

            chrom_recs = vcf_records.get(chrom, [])
            if chrom_recs:
                # Narrow candidate scan window using binary search on sorted VCF start coordinates
                starts = [r['pos'] for r in chrom_recs]
                idx = bisect_left(starts, pos - 1000)

                for i in range(idx, len(chrom_recs)):
                    rec = chrom_recs[i]
                    # Stop scanning once sorted VCF starts pass the +1 kb upper tolerance bound.
                    if rec['pos'] > pos + 1000:
                        break
                    rec_svtype = rec.get('svtype', 'UNKNOWN')
                    # Reject DEL-to-DUP cross-type matches at overlapping loci
                    if row_svtype in ('DEL', 'DUP') and rec_svtype in ('DEL', 'DUP') and rec_svtype != row_svtype:
                        continue
                    # Select the VCF record maximising base-pair overlap within +/-1 kb end tolerance.
                    if abs(rec['end'] - end) <= 1000:
                        overlap_start = max(rec['pos'], pos)
                        overlap_end = min(rec['end'], end)
                        overlap = max(0, overlap_end - overlap_start)
                        if overlap > best_overlap:
                            best_overlap = overlap
                            best_match = rec
                        
            # Populate output row with matched VCF metrics and exact target probe count
            rec_data = {
                'CHROM': row.CHROM,
                'POS': pos,
                'END': end,
                'SAMPLE': sample,
                'ACMG_class': getattr(row, 'ACMG_class', 'NA'),
                'SVTYPE': row.SVTYPE,
                'Size': end - pos,
                'QUAL': None,
                'SM': None,
                'CN': None,
                'BC': None,
                'LR': None,
                'PE': None,
                'Probe_Count': 0
            }
            
            # Copy matched per-call VCF quality metrics onto the output dictionary when found.
            if best_match:
                rec_data['QUAL'] = best_match['qual']
                rec_data['SM'] = best_match['sm']
                rec_data['CN'] = best_match['cn']
                rec_data['BC'] = best_match['bc']
                rec_data['LR'] = best_match['lr']
                rec_data['PE'] = best_match['pe']
                
            # Count exact overlapping capture baits whenever a probe index was built.
            if probe_counter:
                rec_data['Probe_Count'] = probe_counter(chrom, pos, end)
                
            extracted_data.append(rec_data)
            
    res_df = pd.DataFrame(extracted_data)
    
    # Handle zero-output runs by emitting schema-valid placeholder CSVs and summary text
    if res_df.empty:
        # Create empty CSVs and empty summary report to guarantee pipeline resilience
        empty_cols = [
            'SAMPLE', 'CNV_ID', 'CHROM', 'POS', 'END', 'SVTYPE', 'Size',
            'ACMG_class', 'QUAL', 'SM', 'CN', 'BC', 'LR', 'PE', 'Probe_Count'
        ]
        res_df = pd.DataFrame(columns=empty_cols)
        res_df.to_csv(args.output_csv, index=False)
        sample_acmg_csv = args.output_csv.replace("_cnv_vcf_metrics.csv", "_cnv_counts_per_sample_per_acmg.csv")
        pd.DataFrame().to_csv(sample_acmg_csv)

        # Write a formatted zero-call summary report matching the standard banner layout.
        with open(args.output_summary, 'w') as out:
            out.write("========================================================================\n")
            out.write(f" CNV Caller Quality Metrics Assessment Report - {args.run_name}\n")
            out.write("========================================================================\n")
            out.write(f"Source Callset CSV  : {args.input_csv}\n")
            out.write(f"Target Probes BED   : {args.probes_bed}\n")
            out.write(f"Total Rare CNVs     : 0\n")
            out.write("------------------------------------------------------------------------\n\n")
            out.write("No CNVs found in the input callset.\n")
            out.write("========================================================================\n")
        print(f"Metrics summary written to {args.output_summary}")
        return

    # Save call-level metrics CSV and per-sample x ACMG contingency matrix
    res_df.to_csv(args.output_csv, index=False)
    
    # Pivot per-sample call counts across ACMG tiers to audit cohort burden distributions.
    sample_acmg = res_df.groupby(['SAMPLE', 'ACMG_class']).size().unstack(fill_value=0)
    sample_acmg_csv = args.output_csv.replace("_cnv_vcf_metrics.csv", "_cnv_counts_per_sample_per_acmg.csv")
    sample_acmg.to_csv(sample_acmg_csv)
    
    # Write human-readable distribution summaries grouped by SVTYPE and ACMG class
    with open(args.output_summary, 'w') as out:
        # Emit header metadata identifying the workflow run, callset, probes BED, and total call count.
        out.write("========================================================================\n")
        out.write(f" CNV Caller Quality Metrics Assessment Report - {args.run_name}\n")
        out.write("========================================================================\n")
        out.write(f"Source Callset CSV  : {args.input_csv}\n")
        out.write(f"Target Probes BED   : {args.probes_bed}\n")
        out.write(f"Total Rare CNVs     : {len(res_df)}\n")
        out.write("------------------------------------------------------------------------\n\n")
        
        # Section 1: SVTYPE proportions
        counts = res_df['SVTYPE'].value_counts()
        out.write("CNV TYPE DISTRIBUTION:\n")
        for svtype, cnt in counts.items():
            pct = (cnt / len(res_df)) * 100
            out.write(f"  {svtype:8s} : {cnt:5d} ({pct:.2f}%)\n")
        out.write("\n")
        
        # Section 2: CNV length statistics stratified by SVTYPE
        out.write("SIZE STATISTICS BY CNV TYPE:\n")
        for svtype in res_df['SVTYPE'].unique():
            sub = res_df[res_df['SVTYPE'] == svtype]
            out.write(f"  {svtype}:\n")
            out.write(f"    Mean   : {sub['Size'].mean():,.1f} bp\n")
            out.write(f"    Median : {sub['Size'].median():,.1f} bp\n")
            out.write(f"    Range  : {sub['Size'].min():,} - {sub['Size'].max():,} bp\n")
        out.write("\n")
        
        # Section 3: Target probe support counts stratified by SVTYPE
        out.write("PROBE OVERLAP COUNTS BY CNV TYPE:\n")
        for svtype in res_df['SVTYPE'].unique():
            sub = res_df[res_df['SVTYPE'] == svtype]
            out.write(f"  {svtype}:\n")
            out.write(f"    Mean   : {sub['Probe_Count'].mean():.2f} probes\n")
            out.write(f"    Median : {sub['Probe_Count'].median():.1f} probes\n")
            out.write(f"    Range  : {sub['Probe_Count'].min():.0f} - {sub['Probe_Count'].max():.0f} probes\n")
        out.write("\n")
        
        # Section 4: Per-sample burden per ACMG class and VCF quality metric distributions
        out.write("CNV CALLS PER SAMPLE BY ACMG CLASS (SUMMARY STATISTICS):\n")
        out.write(sample_acmg.describe().to_string() + "\n\n")
        
        # Summarise overall VCF quality metrics across all rare calls.
        out.write("VCF QUALITY FIELDS SUMMARY STATISTICS:\n")
        metrics = ['QUAL', 'BC', 'SM', 'LR', 'PE']
        metric_desc = res_df[metrics].describe().to_string()
        out.write(metric_desc + "\n\n")
        
        # Emit per-SVTYPE summary quantiles for each VCF quality metric.
        for metric in metrics:
            out.write(f"--- {metric} DISTRIBUTION BY SVTYPE ---\n")
            grouped = res_df.groupby('SVTYPE')[metric].describe().to_string()
            out.write(grouped + "\n\n")
            
        out.write("========================================================================\n")
        
    print(f"Metrics summary written to {args.output_summary}")

if __name__ == '__main__':
    __import__("sys").exit(_cnv_run_diag(main, "analyze_cnv_quality_metrics.py"))