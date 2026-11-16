#!/usr/bin/env python3

# =============================================================================
# Detailed documentation: vcf_to_bed.py
# Purpose: This pipeline helper script converts a single-sample CNV VCF file to 
#   a standard 5-column BED file format.
# Scope: General utility execution.
# Inputs:
#   - --vcf: Input VCF or VCF.gz file path containing CNV caller output.
#   - --sample_id: Optional sample ID to override the name extracted from VCF header.
# Outputs:
#   - --output: Path to the generated 5-column tab-separated BED file.
# Operational notes:
#   - Coordinates in VCF are 1-based closed, while BED uses 0-based half-open.
#     This script adjusts the start coordinate accordingly (start = POS - 1).
#   - CNV type is extracted and normalized from the ALT field (e.g. <DEL> -> DEL).
#   - END coordinate is parsed from the INFO/END tag. If absent, defaults to POS.
#   - Keeps parameter names and structure synchronized with pipeline usage.
# =============================================================================
"""
Convert a single-sample CNV VCF file to a 5-column BED file.

Output columns (tab-separated, 0-based half-open coordinates):
    CHR  START  STOP  CNV_TYPE  SAMPLE_ID

CNV_TYPE is derived from the ALT field (e.g. <DEL> → DEL, <DUP> → DUP).
If the ALT field does not resolve to DEL or DUP the value CNV is used.
STOP is taken from the INFO/END field when present; otherwise START+1 is used.
SAMPLE_ID is read from the single-sample column header in the VCF.

Usage:
    vcf_to_bed.py --vcf sample.sorted.vcf.gz --output sample.bed
    vcf_to_bed.py --vcf sample.vcf --output sample.bed [--sample_id OVERRIDE]
"""

import argparse
import gzip
import os
import sys


def _open_vcf(path):
    """
    Return a file handle that reads the VCF regardless of compression.

    Parameters:
    - path: File path to VCF (automatically checks magic bytes for gzip).

    Returns:
    - Text file reader context.
    """
    try:
        with open(path, 'rb') as test_f:
            magic = test_f.read(2)
            is_gzipped = (magic == b'\x1f\x8b')
    except Exception:
        is_gzipped = path.endswith('.gz')

    if is_gzipped:
        return gzip.open(path, 'rt', errors='replace')
    return open(path, 'r', errors='replace')


def vcf_to_bed(vcf_path, output_path, sample_id_override=None):
    """
    Parse *vcf_path* and write a 5-column BED to *output_path*.
    Supports both single-sample caller VCFs and multi-sample cohort VCFs.

    Parameters:
    - vcf_path: Path to the input VCF/VCF.gz file.
    - output_path: Path to write the output BED file.
    - sample_id_override: Optional sample ID override string.
    """
    records = []
    header_samples = []

    if vcf_path.endswith('.tbi') or vcf_path.endswith('.csi'):
        with open(output_path, 'w') as out:
            pass
        return

    if not os.path.exists(vcf_path) or os.path.getsize(vcf_path) == 0:
        with open(output_path, 'w') as out:
            pass
        return

    with _open_vcf(vcf_path) as fh:
        for line in fh:
            line = line.rstrip('\n')

            # Skip VCF meta-information header lines
            if line.startswith('##'):
                continue

            # Column-header line – extract sample names
            if line.startswith('#CHROM'):
                cols = line.split('\t')
                if len(cols) > 9:
                    header_samples = cols[9:]
                continue

            # Skip empty lines
            if not line:
                continue

            cols = line.split('\t')
            if len(cols) < 5:
                continue  # skip malformed lines

            chrom = cols[0]
            try:
                pos = int(cols[1])          # 1-based coordinate in VCF
            except (ValueError, TypeError):
                continue
            start = max(0, pos - 1)         # convert to 0-based coordinate for BED (invariant: start >= 0)
            alt   = cols[4].strip('<>')   # strip brackets to normalize, e.g. <DEL> → DEL
            info  = cols[7] if len(cols) > 7 else ''

            # Normalize and derive CNV type from ALT allele field
            alt_upper = alt.upper()
            if alt_upper in ('DEL', 'DUP') or alt_upper.startswith('DEL') or alt_upper.startswith('DUP'):
                default_cnv_type = 'DEL' if 'DEL' in alt_upper else 'DUP'
            elif alt_upper.startswith('CN'):
                try:
                    cn_val = int(alt_upper.replace('CN', ''))
                    if cn_val < 2:
                        default_cnv_type = 'DEL'
                    elif cn_val > 2:
                        default_cnv_type = 'DUP'
                    else:
                        default_cnv_type = 'CNV'
                except Exception:
                    default_cnv_type = 'CNV'
            else:
                default_cnv_type = 'CNV'

            # Extract END coordinate and SVLEN from INFO field
            end_val = None
            svlen_val = None
            for token in info.split(';'):
                if token.startswith('END='):
                    try:
                        end_val = int(token.split('=', 1)[1])
                    except (ValueError, IndexError):
                        pass
                elif token.startswith('SVLEN='):
                    try:
                        svlen_val = abs(int(token.split('=', 1)[1]))
                    except (ValueError, IndexError):
                        pass

            # If END is missing or collapsed to POS (e.g. breakend junction), recover span from SVLEN
            if svlen_val and (end_val is None or abs(end_val - pos) <= 10):
                end = start + svlen_val
            elif end_val is not None:
                end = max(start + 1, end_val)
            else:
                end = start + 1

            # Multi-sample cohort VCF handling (N > 1 samples)
            if len(header_samples) > 1 and len(cols) >= 9 + len(header_samples):
                fmt_keys = cols[8].split(':')
                gt_idx = fmt_keys.index('GT') if 'GT' in fmt_keys else -1
                ty_idx = fmt_keys.index('TY') if 'TY' in fmt_keys else -1

                for s_idx, s_name in enumerate(header_samples):
                    s_val = cols[9 + s_idx]
                    parts = s_val.split(':')
                    gt = parts[gt_idx] if (gt_idx >= 0 and gt_idx < len(parts)) else '.'
                    ty = parts[ty_idx] if (ty_idx >= 0 and ty_idx < len(parts)) else ''

                    is_carrier = False
                    if gt not in ('./.', '.', '0/0', '0', '0|0') and any(c in gt for c in '1234'):
                        is_carrier = True
                    elif ty in ('DEL', 'DUP'):
                        is_carrier = True

                    if is_carrier:
                        c_type = ty if ty in ('DEL', 'DUP') else default_cnv_type
                        target_sample = sample_id_override or s_name
                        records.append((chrom, start, end, c_type, target_sample))
            else:
                # Single-sample VCF handling
                s_name = sample_id_override or (header_samples[0] if header_samples else os.path.basename(vcf_path).split('.')[0])
                # If FORMAT is present, verify non-ref genotype if possible
                is_carrier = True
                if len(cols) >= 10:
                    fmt_keys = cols[8].split(':')
                    gt_idx = fmt_keys.index('GT') if 'GT' in fmt_keys else -1
                    if gt_idx >= 0:
                        parts = cols[9].split(':')
                        gt = parts[gt_idx] if gt_idx < len(parts) else '.'
                        if gt in ('./.', '.', '0/0', '0', '0|0'):
                            is_carrier = False

                if is_carrier:
                    records.append((chrom, start, end, default_cnv_type, s_name))

    # Write the records out to the output path in tab-separated BED format
    with open(output_path, 'w') as out:
        for chrom, start, end, cnv_type, s_id in records:
            out.write(f'{chrom}\t{start}\t{end}\t{cnv_type}\t{s_id}\n')


def main():
    """Parse command line arguments and execute VCF-to-BED conversion."""
    parser = argparse.ArgumentParser(
        description='Convert a single-sample CNV VCF to a 5-column BED file.')
    parser.add_argument('--vcf',       required=True,
                        help='Input VCF or VCF.gz file path')
    parser.add_argument('--output',    required=True,
                        help='Output BED file path')
    parser.add_argument('--sample_id', default=None,
                        help='Override sample ID (default: read from VCF header)')
    args = parser.parse_args()

    vcf_to_bed(args.vcf, args.output, sample_id_override=args.sample_id)


if __name__ == '__main__':
    main()

