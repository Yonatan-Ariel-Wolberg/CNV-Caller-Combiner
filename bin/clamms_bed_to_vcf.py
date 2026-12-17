#!/usr/bin/env python3
"""
clamms_bed_to_vcf.py

Convert CLAMMS 18-column BED CNV calls into individual-sample VCFv4.2 files.

Inputs:
  - --input_file : Tab-separated CLAMMS output BED file.
  - --sample_file: Plain-text list of sample IDs (one per line).
  - --output_dir : Directory where <sample_id>_CLAMMS_output.vcf files are written.
  - --fai_file   : Reference FASTA index (.fai) used for ##contig headers and naming.
  - --log_file   : Optional runtime error log path.

Operational invariants:
  - Emits valid header-only VCFs for samples with 0 calls so downstream merges never stall.
  - Converts 0-based half-open BED coordinates to 1-based closed VCF [POS, END] with signed SVLEN.
  - Emits INFO/MLCN, FORMAT/CN, and MLCN-derived diploid GT (1/1 for DEL MLCN==0 or DUP MLCN>=4).
  - Stamps FILTER=. (unfiltered raw caller output; quality-filters.nf applies Q_SOME/Q_EXACT cutoffs).
"""

import argparse
import logging
import math
import os
from datetime import datetime


def setup_logging(log_file=None):
    """Set up standard logging configuration."""
    # Avoid duplicating handlers if called repeatedly across helper entrypoints.
    root = logging.getLogger()
    if root.handlers:
        return
    # Configure either file-backed or stderr-only error logging depending on CLI arguments.
    if log_file:
        logging.basicConfig(
            filename=log_file,
            level=logging.ERROR,
            format='%(asctime)s - %(levelname)s - %(message)s'
        )
    else:
        logging.basicConfig(
            level=logging.ERROR,
            format='%(asctime)s - %(levelname)s - %(message)s'
        )
    # Mirror error messages to stderr as well as any configured log file.
    root.addHandler(logging.StreamHandler())


def read_sample_list(sample_file):
    """Read unique sample IDs from a text file, one sample per line."""
    # Initialise ordered list and membership set to deduplicate sample IDs in O(1) time.
    sample_list = []
    seen = set()
    # Preserve original cohort ordering while deduplicating repeated sample entries.
    try:
        with open(sample_file, 'r') as f:
            for line in f:
                sample_id = line.strip()
                if sample_id and sample_id not in seen:
                    seen.add(sample_id)
                    sample_list.append(sample_id)
    except IOError as e:
        logging.error(f"Error reading sample IDs from {sample_file}: {e}")
    return sample_list


def safe_int(value, default=0):
    """Safely convert a value to a finite integer, returning default on failure/NaN/Inf."""
    # Return default immediately on null fields prior to string/float coercion.
    if value is None:
        return default
    # Parse via float first so decimal integer strings convert cleanly while rejecting NaN/Inf.
    try:
        fval = float(str(value).strip())
        if not math.isfinite(fval):
            return default
        return int(round(fval))
    except (ValueError, TypeError):
        return default


def safe_float(value, default=0.0):
    """Safely convert a value to a finite float, returning default on failure/NaN/Inf."""
    # Short-circuit null values cleanly before whitespace trimming.
    if value is None:
        return default
    # Guard against CLAMMS 'inf'/'nan' strings so VCF Float FORMAT fields remain valid.
    try:
        fval = float(str(value).strip())
        if not math.isfinite(fval):
            return default
        return fval
    except (ValueError, TypeError):
        return default


def load_fai_contigs(fai_file):
    """
    Parse FASTA index (.fai) file and return:
      - contig_lines: list of VCF ##contig header strings
      - contig_set: set of exact contig names in the reference
      - use_chr_prefix: True if reference uses UCSC 'chr' prefix on autosomes
    """
    # Initialise contig header list, exact reference set, and prefix style tallies.
    contig_lines = []
    contig_set = set()
    chr_prefixed = 0
    bare_autosome = 0

    # Stream .fai entries to build ##contig header lines and detect chr-prefix conventions.
    with open(fai_file, 'r') as fai:
        for line in fai:
            parts = line.strip().split("\t")
            # Skip malformed index rows missing contig name or sequence length.
            if len(parts) < 2:
                logging.error(f"Malformed FAI line (expected >=2 columns): {line.strip()}")
                continue
            contig_name = parts[0]
            try:
                contig_length = int(parts[1])
            except ValueError:
                logging.error(f"Invalid contig length in FAI line: {line.strip()}")
                continue

            contig_set.add(contig_name)
            contig_lines.append(f"##contig=<ID={contig_name},length={contig_length}>")
            # Tally chr-prefixed vs bare autosomes to pick the default chromosome naming scheme.
            if contig_name.startswith("chr") and contig_name[3:].isdigit():
                chr_prefixed += 1
            elif contig_name.isdigit():
                bare_autosome += 1

    # Default to UCSC 'chr' naming whenever chr-prefixed autosomes are at least as common.
    use_chr_prefix = chr_prefixed >= bare_autosome
    return contig_lines, contig_set, use_chr_prefix


def create_vcf_contig_lines(fai_file):
    """Create VCF contig definition lines parsed from the FASTA index (.fai) file."""
    # Delegate directly to load_fai_contigs() to keep header construction consistent.
    contig_lines, _, _ = load_fai_contigs(fai_file)
    return contig_lines


def resolve_chrom(raw_chr, contig_set=None, use_chr_prefix=True):
    """Resolve raw chromosome string to match the exact contig naming in the .fai file."""
    # Construct both bare and 'chr'-prefixed candidates before matching the .fai contig set.
    s = str(raw_chr).strip()
    bare = s[3:] if s.startswith("chr") else s
    prefixed = f"chr{bare}"

    # Prefer exact membership in the reference .fai contig set before falling back to style default.
    if contig_set:
        if s in contig_set:
            return s
        if prefixed in contig_set:
            return prefixed
        if bare in contig_set:
            return bare

    # Fall back to reference prefix convention when contig_set is empty or does not list this contig.
    return prefixed if use_chr_prefix else bare


def convert_clamms_bed_to_dict(input_file, sample_file, log_file=None):
    """
    Convert a CLAMMS BED file to a dictionary of mutations organized by sample ID.

    Expected tab-separated fields (18 columns):
      0: CHROM, 1: START, 2: END, 3: INTERVAL, 4: SAMPLE, 5: CNV_TYPE, 6: MLCN,
      7: NUM_WINDOWS, 8: Q_SOME, 9: Q_EXACT, ...
    """
    if log_file:
        setup_logging(log_file)

    # Pre-seed every sample with an empty call list so 0-call samples still emit valid VCFs.
    sample_list = read_sample_list(sample_file)
    mutations_by_sample = {sample: [] for sample in sample_list}
    mutation_list = []

    # Return empty mappings cleanly when CLAMMS produces no calls for the batch.
    if not os.path.exists(input_file) or os.path.getsize(input_file) == 0:
        return mutation_list, mutations_by_sample

    # Stream 18-column CLAMMS call_cnv BED lines and group calls by sample ID.
    try:
        with open(input_file, 'r') as bedfile:
            for row_number, row in enumerate(bedfile):
                # Skip blank lines and comment banners inside the BED output.
                stripped = row.strip()
                if not stripped or stripped.startswith("#"):
                    continue
                fields = stripped.split('\t')
                # Enforce the standard 18-column CLAMMS call_cnv output schema.
                if len(fields) < 18:
                    logging.error(f"Row {row_number+1} does not have enough fields: {stripped}")
                    continue

                # Map positional BED fields into a named dictionary for downstream VCF serialisation.
                mutation = {
                    'CHROM': fields[0],
                    'START': fields[1],
                    'END': fields[2],
                    'INTERVAL': fields[3],
                    'CNV_TYPE': fields[5],
                    'MLCN': fields[6],
                    'NUM_WINDOWS': fields[7],
                    'Q_SOME': fields[8],
                    'Q_EXACT': fields[9],
                    'Q_LEFT_EXTEND': fields[10],
                    'LEFT_EXTEND_COORD': fields[11],
                    'Q_RIGHT_EXTEND': fields[12],
                    'RIGHT_EXTEND_COORD': fields[13],
                    'Q_LEFT_CONTRACT': fields[14],
                    'LEFT_CONTRACT_COORD': fields[15],
                    'Q_RIGHT_CONTRACT': fields[16],
                    'RIGHT_CONTRACT_COORD': fields[17],
                }

                # Attach the call to its target sample if listed in sample_file; log unexpected IDs.
                mutation_list.append(mutation)
                sample_id = fields[4].strip()
                if sample_id in mutations_by_sample:
                    mutations_by_sample[sample_id].append(mutation)
                else:
                    logging.warning(
                        f"Sample '{sample_id}' found in BED but missing from sample list; "
                        "mutation will be ignored"
                    )

    except IOError as e:
        logging.error(f"Error reading input BED file {input_file}: {e}")
        return [], mutations_by_sample

    return mutation_list, mutations_by_sample


def extract_ref_name(fai_file):
    """Extract reference name from the filename of the FASTA index file."""
    # Strip trailing '.fa.fai' / '.fasta.fai' suffixes for a clean ##reference tag.
    base_name = os.path.basename(fai_file)
    ref_name = base_name.rsplit('.', 2)[0]
    return ref_name


def write_vcf_header(vcf_file, fai_file, individual_sample, contig_lines=None):
    """Write complete VCFv4.2 headers including format attributes, INFO tags, and contigs."""
    # Resolve reference label and load ##contig lines on demand when not supplied.
    ref_name = extract_ref_name(fai_file)
    if contig_lines is None:
        contig_lines = create_vcf_contig_lines(fai_file)

    # Emit standard VCFv4.2 file metadata and reference contig definitions.
    vcf_file.write("##fileformat=VCFv4.2\n")
    vcf_file.write("##fileDate=" + datetime.now().strftime("%Y%m%d") + "\n")
    vcf_file.write("##source=CLAMMS\n")
    vcf_file.write(f"##reference={ref_name}\n")

    for line in contig_lines:
        vcf_file.write(line + "\n")

    # Declare symbolic ALT, FILTER, INFO, and FORMAT fields used by CLAMMS and downstream quality filters.
    vcf_file.write("##ALT=<ID=DEL,Description=\"Deletion\">\n")
    vcf_file.write("##ALT=<ID=DUP,Description=\"Duplication\">\n")
    vcf_file.write('##FILTER=<ID=PASS,Description="All filters passed">\n')
    vcf_file.write("##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the structural variant\">\n")
    vcf_file.write("##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Signed length of the SV (negative for DEL, positive for DUP)\">\n")
    vcf_file.write("##INFO=<ID=TOOL,Number=1,Type=String,Description=\"CNV Caller used to call CNV\">\n")
    vcf_file.write("##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of the SV (DEL or DUP)\">\n")
    vcf_file.write("##INFO=<ID=STRANDS,Number=1,Type=String,Description=\"Strand direction\">\n")
    vcf_file.write("##INFO=<ID=NP,Number=1,Type=Integer,Description=\"Number of CLAMMS target windows supporting the CNV\">\n")
    vcf_file.write("##INFO=<ID=MLCN,Number=1,Type=Integer,Description=\"Most likely copy number\">\n")
    vcf_file.write("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
    vcf_file.write("##FORMAT=<ID=Q_SOME,Number=1,Type=Float,Description=\"Phred-scaled quality score of the CNV event\">\n")
    vcf_file.write("##FORMAT=<ID=Q_EXACT,Number=1,Type=Float,Description=\"Exact boundary quality score of the CNV event\">\n")
    vcf_file.write("##FORMAT=<ID=CN,Number=1,Type=Integer,Description=\"Most likely copy number\">\n")

    # Emit the single-sample VCF column header line.
    vcf_file.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + individual_sample + "\n")


def write_vcf_mutations(vcf_file, input_file, sample_file, individual_sample, log_file=None,
                        sample_mutations=None, contig_set=None, use_chr_prefix=True):
    """Write VCFv4.2 variant records for an individual sample."""
    if log_file:
        setup_logging(log_file)

    # Load grouped CLAMMS mutations lazily if not pre-supplied by process_clamms_data().
    if sample_mutations is None:
        _, mutations_by_sample = convert_clamms_bed_to_dict(input_file, sample_file, log_file)
        sample_mutations = mutations_by_sample.get(individual_sample, [])

    # Convert each CLAMMS BED call into a spec-compliant VCFv4.2 record line.
    for mutation in sample_mutations:
        # Restrict emitted calls strictly to canonical DEL and DUP CNV types.
        cnv = str(mutation.get('CNV_TYPE', '')).strip().upper()
        if cnv not in ("DEL", "DUP"):
            logging.error(f"Unknown CNV_TYPE '{cnv}' for sample {individual_sample}; skipping record")
            continue

        # Align chromosome token with the exact reference .fai contig naming scheme.
        chrom_formatted = resolve_chrom(mutation.get('CHROM', ''), contig_set, use_chr_prefix)

        # Parse 0-based half-open BED coordinates and convert start to 1-based VCF POS.
        try:
            start_0 = int(str(mutation['START']).strip())
            end_i = int(str(mutation['END']).strip())
        except (ValueError, KeyError, TypeError):
            logging.error(f"Malformed BED coordinates for sample {individual_sample}; skipping record")
            continue

        # Clamp POS >= 1 and skip degenerate intervals where END precedes POS.
        pos_1 = max(1, start_0 + 1)
        if end_i < pos_1:
            logging.error(f"Invalid interval END < POS ({end_i} < {pos_1}) for sample {individual_sample}; skipping record")
            continue

        # Normalise MLCN, window support count, and Q_SOME/Q_EXACT Phred quality scores.
        mlcn = safe_int(mutation.get('MLCN'), default=-1)
        if mlcn < 0:
            mlcn = 1 if cnv == "DEL" else 3
        num_windows = max(1, safe_int(mutation.get('NUM_WINDOWS'), default=1))
        q_some = safe_float(mutation.get('Q_SOME'), default=0.0)
        q_exact = safe_float(mutation.get('Q_EXACT'), default=0.0)

        # Enforce VCF signed SVLEN convention (negative for deletions, positive for duplications).
        span_bp = max(1, end_i - start_0)
        svlen = -span_bp if cnv == "DEL" else span_bp

        # Infer diploid genotype from MLCN (CN=0 deletion or CN>=4 duplication -> 1/1).
        if cnv == "DEL":
            gt_val = "1/1" if mlcn == 0 else "0/1"
        else:
            gt_val = "1/1" if mlcn >= 4 else "0/1"

        # Assemble symbolic ALT, INFO metadata, and GT:Q_SOME:Q_EXACT:CN sample column.
        ref = 'N'
        alt = f"<{cnv}>"
        info = f"END={end_i};SVLEN={svlen};SVTYPE={cnv};TOOL=CLAMMS;STRANDS=.;NP={num_windows};MLCN={mlcn}"
        format_field = "GT:Q_SOME:Q_EXACT:CN"

        # Unfiltered raw caller output (FILTER=.); downstream quality-filters.nf applies Q_SOME/Q_EXACT cutoffs.
        vcf_file.write(
            f"{chrom_formatted}\t{pos_1}\t.\t{ref}\t{alt}\t.\t.\t{info}\t{format_field}\t"
            f"{gt_val}:{q_some:g}:{q_exact:g}:{mlcn}\n"
        )


def process_clamms_data(input_file, sample_file, fai_file, output_dir, log_file=None):
    """Load data for all samples and generate individual VCFv4.2 files (including 0-call samples)."""
    if log_file:
        setup_logging(log_file)

    # Pre-load sample IDs, grouped CLAMMS BED calls, and reference .fai contigs once for the cohort.
    sample_list = read_sample_list(sample_file)
    _, mutations_by_sample = convert_clamms_bed_to_dict(input_file, sample_file, log_file)
    contig_lines, contig_set, use_chr_prefix = load_fai_contigs(fai_file)

    # Create the output directory tree on demand before streaming per-sample VCFs.
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    # Always emit a valid VCF (header-only when 0 calls) for every sample in sample_list.
    for sample in sample_list:
        sample_mutations = mutations_by_sample.get(sample, [])
        individual_vcf_path = os.path.join(output_dir, f"{sample}_CLAMMS_output.vcf")
        with open(individual_vcf_path, 'w') as vcf_file:
            write_vcf_header(vcf_file, fai_file, individual_sample=sample, contig_lines=contig_lines)
            write_vcf_mutations(
                vcf_file,
                input_file,
                sample_file,
                individual_sample=sample,
                log_file=None,
                sample_mutations=sample_mutations,
                contig_set=contig_set,
                use_chr_prefix=use_chr_prefix
            )


def main():
    """Main execution entry point parser."""
    # Parse CLI arguments and convert batch CLAMMS BED output into per-sample VCFs.
    parser = argparse.ArgumentParser(description="Process CLAMMS BED to VCF conversion.")
    parser.add_argument('--input_file', type=str, required=True, help="Path to CLAMMS BED file.")
    parser.add_argument('--sample_file', type=str, required=True, help="Path to sample list file.")
    parser.add_argument('--output_dir', type=str, required=True, help="Directory to save output VCF files.")
    parser.add_argument('--fai_file', type=str, required=True, help="FASTA Index File")
    parser.add_argument('--log_file', type=str, default=None, help="Optional log file.")

    # Execute batch CLAMMS BED-to-VCF conversion using parsed CLI paths.
    args = parser.parse_args()
    process_clamms_data(args.input_file, args.sample_file, args.fai_file, args.output_dir, log_file=args.log_file)


if __name__ == "__main__":
    main()
