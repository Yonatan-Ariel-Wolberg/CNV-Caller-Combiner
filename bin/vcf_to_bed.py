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


# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    # Ensure the sibling bin/ directory is importable when invoked via symlink or Nextflow staging.
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
except Exception:
    # Provide standalone diagnostic fallbacks when shared pipeline helpers are unavailable.
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        """Write suppressed exception details to stderr when CNV_DEBUG is enabled."""
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        """Invoke fn directly when the shared pipeline diagnostic runner is unavailable."""
        return fn() or 0
# ---------------------------------------------------------------------------

def _open_vcf(path):
    """
    Return a file handle that reads the VCF regardless of compression.

    Parameters:
    - path: File path to VCF (automatically checks magic bytes for gzip).

    Returns:
    - Text file reader context.
    """
    # Inspect the first two magic bytes to detect gzip/BGZF streams independent of file suffix.
    try:
        with open(path, 'rb') as test_f:
            magic = test_f.read(2)
            is_gzipped = (magic == b'\x1f\x8b')
    except Exception:
        # Fall back to filename extension inspection if the header probe fails.
        is_gzipped = path.endswith('.gz')

    # Open with UTF-8 replacement decoding so malformed header bytes never abort parsing.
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
    # Accumulate output BED tuples and VCF sample header names during streaming.
    records = []
    header_samples = []

    # Emit an empty BED file if an index artefact (.tbi/.csi) is passed inadvertently.
    if vcf_path.endswith('.tbi') or vcf_path.endswith('.csi'):
        with open(output_path, 'w') as out:
            pass
        return

    # Emit an empty BED file cleanly when the upstream caller produced zero bytes or no file.
    if not os.path.exists(vcf_path) or os.path.getsize(vcf_path) == 0:
        with open(output_path, 'w') as out:
            pass
        return

    # Stream the VCF line by line to parse coordinates, INFO tags, and per-sample genotypes.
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

            # Parse chromosome, 1-based VCF POS, REF/ALT alleles, and raw INFO field.
            chrom = cols[0]
            try:
                pos = int(cols[1])          # 1-based coordinate in VCF
            except (ValueError, TypeError):
                continue
            start = max(0, pos - 1)         # convert to 0-based coordinate for BED (invariant: start >= 0)
            ref   = cols[3] if len(cols) > 3 else 'N'
            raw_alt = cols[4]
            alt_alleles = [a.strip() for a in raw_alt.split(',')] if raw_alt else ['']
            info  = cols[7] if len(cols) > 7 else ''

            # Extract SVTYPE, END, and SVLEN from INFO field (inspect INFO/SVTYPE FIRST; AUD-084)
            end_val = None
            svlen_val = None
            info_svtype = None
            for token in info.split(';'):
                if token.startswith('END='):
                    # Capture explicit symbolic SV end coordinate; suppress non-numeric tags.
                    try:
                        end_val = int(token.split('=', 1)[1].split(',')[0])
                    except (ValueError, IndexError) as _exc:
                        _cnv_log_suppressed("vcf_to_bed.py:158", _exc)
                elif token.startswith('SVLEN='):
                    # Take absolute value because deletion SVLEN values are negative by VCF convention.
                    try:
                        svlen_val = abs(int(token.split('=', 1)[1].split(',')[0]))
                    except (ValueError, IndexError) as _exc:
                        _cnv_log_suppressed("vcf_to_bed.py:163", _exc)
                elif token.startswith('SVTYPE='):
                    info_svtype = token.split('=', 1)[1].split(',')[0].strip().upper()

            def _infer_type_from_allele(allele_str, ref_str):
                """Infer DEL, DUP, or generic CNV class from symbolic, CN, or sequence-resolved ALT alleles."""
                # Strip angle brackets from symbolic alleles such as <DEL>, <DUP>, or <CN0>.
                a_clean = allele_str.strip('<>').upper()
                if a_clean in ('DEL', 'DUP') or a_clean.startswith('DEL') or a_clean.startswith('DUP'):
                    return 'DEL' if 'DEL' in a_clean else 'DUP'
                # Translate integer copy-number tags relative to the diploid baseline (CN=2).
                if a_clean.startswith('CN'):
                    try:
                        cn_val = int(a_clean.replace('CN', '').split(':')[0])
                        if cn_val < 2:
                            return 'DEL'
                        if cn_val > 2:
                            return 'DUP'
                    except Exception:
                        pass
                # Sequence-resolved SV fallback (DRAGEN-SV / SvABA explicit DNA alleles; AUD-084)
                if allele_str and not allele_str.startswith('<') and allele_str != '.' and ref_str and ref_str != '.':
                    if len(ref_str) > len(allele_str):
                        return 'DEL'
                    if len(allele_str) > len(ref_str):
                        return 'DUP'
                return 'CNV'

            # Priority: (1) INFO/SVTYPE, (2) ALT symbolic/sequence-resolved allele (AUD-084)
            default_cnv_type = 'CNV'
            if info_svtype:
                if 'DEL' in info_svtype:
                    default_cnv_type = 'DEL'
                elif 'DUP' in info_svtype:
                    default_cnv_type = 'DUP'
            if default_cnv_type == 'CNV':
                default_cnv_type = _infer_type_from_allele(alt_alleles[0], ref)

            # Determine 0-based half-open BED end coordinate cleanly (AUD-084)
            if end_val is not None and end_val > pos:
                end = end_val
            elif svlen_val and svlen_val > 0:
                end = start + svlen_val
            elif len(ref) > 1 and not raw_alt.startswith('<'):
                end = max(start + 1, pos + len(ref) - 1)
            elif end_val is not None:
                end = max(start + 1, end_val)
            else:
                # Guarantee a strictly positive interval width (end >= start + 1) when length metadata is absent.
                end = start + 1

            def _resolve_gt_carrier_type(gt_str, ty_str):
                """Determine whether a sample carries a non-reference allele and resolve its CNV class."""
                # Tokenise both phased ('|') and unphased ('/') genotype strings uniformly.
                gt_clean = (gt_str or '').strip()
                gt_tokens = [tok.strip() for tok in gt_clean.replace('|', '/').split('/') if tok.strip()]
                # Explicit homozygous-reference GT (0, 0/0, 0|0) is ALWAYS a non-carrier, even if stale TY exists
                if gt_tokens and all(tok == '0' for tok in gt_tokens):
                    return False, default_cnv_type
                alleles_called = [int(tok) for tok in gt_tokens if tok.isdigit() and int(tok) > 0]
                if not alleles_called:
                    # Only fall back to SURVIVOR FORMAT/TY when GT is missing ('.', './.', '.|.', '')
                    if ty_str in ('DEL', 'DUP') and (not gt_tokens or all(tok == '.' for tok in gt_tokens)):
                        return True, ty_str
                    return False, default_cnv_type
                # Multi-allelic GT resolution (e.g. ALT=<DEL>,<DUP>, GT=2 -> DUP; AUD-084)
                if len(alt_alleles) > 1:
                    alt_idx = alleles_called[0] - 1
                    if 0 <= alt_idx < len(alt_alleles):
                        inferred = _infer_type_from_allele(alt_alleles[alt_idx], ref)
                        if inferred in ('DEL', 'DUP'):
                            return True, inferred
                # Prefer per-sample FORMAT/TY over the record-level default when available.
                if ty_str in ('DEL', 'DUP'):
                    return True, ty_str
                return True, default_cnv_type

            # Multi-sample cohort VCF handling (N > 1 samples)
            if len(header_samples) > 1 and len(cols) >= 9 + len(header_samples):
                # Locate GT and SURVIVOR TY indices once per variant record before iterating samples.
                fmt_keys = cols[8].split(':')
                gt_idx = fmt_keys.index('GT') if 'GT' in fmt_keys else -1
                ty_idx = fmt_keys.index('TY') if 'TY' in fmt_keys else -1

                for s_idx, s_name in enumerate(header_samples):
                    s_val = cols[9 + s_idx]
                    parts = s_val.split(':')
                    gt = parts[gt_idx] if (gt_idx >= 0 and gt_idx < len(parts)) else '.'
                    ty = parts[ty_idx] if (ty_idx >= 0 and ty_idx < len(parts)) else ''

                    # Emit one BED entry per carrier sample with its resolved DEL/DUP classification.
                    is_carrier, c_type = _resolve_gt_carrier_type(gt, ty)
                    if is_carrier:
                        target_sample = sample_id_override or s_name
                        records.append((chrom, start, end, c_type, target_sample))
            else:
                # Single-sample VCF handling
                s_name = sample_id_override or (header_samples[0] if header_samples else os.path.basename(vcf_path).split('.')[0])
                is_carrier = True
                c_type = default_cnv_type
                # Inspect the sample column when present so non-carrier records (0/0) are excluded.
                if len(cols) >= 10:
                    fmt_keys = cols[8].split(':')
                    gt_idx = fmt_keys.index('GT') if 'GT' in fmt_keys else -1
                    ty_idx = fmt_keys.index('TY') if 'TY' in fmt_keys else -1
                    if gt_idx >= 0:
                        parts = cols[9].split(':')
                        gt = parts[gt_idx] if gt_idx < len(parts) else '.'
                        ty = parts[ty_idx] if (ty_idx >= 0 and ty_idx < len(parts)) else ''
                        is_carrier, c_type = _resolve_gt_carrier_type(gt, ty)

                # Append only verified carrier calls to the output BED record list.
                if is_carrier:
                    records.append((chrom, start, end, c_type, s_name))

    # Write the records out to the output path in tab-separated BED format
    with open(output_path, 'w') as out:
        for chrom, start, end, cnv_type, s_id in records:
            out.write(f'{chrom}\t{start}\t{end}\t{cnv_type}\t{s_id}\n')


def main():
    """Parse command line arguments and execute VCF-to-BED conversion."""
    # Parse CLI flags for input VCF, destination BED path, and optional sample ID override.
    parser = argparse.ArgumentParser(
        description='Convert a single-sample CNV VCF to a 5-column BED file.')
    parser.add_argument('--vcf',       required=True,
                        help='Input VCF or VCF.gz file path')
    parser.add_argument('--output',    required=True,
                        help='Output BED file path')
    parser.add_argument('--sample_id', default=None,
                        help='Override sample ID (default: read from VCF header)')
    args = parser.parse_args()

    # Execute VCF-to-BED conversion directly to the requested output path.
    vcf_to_bed(args.vcf, args.output, sample_id_override=args.sample_id)


# Invoke through the shared diagnostic wrapper for consistent CLI exit handling.
if __name__ == '__main__':
    __import__("sys").exit(_cnv_run_diag(main, "vcf_to_bed.py"))