#!/usr/bin/env python3

# =============================================================================
# Detailed documentation: canoes_csv_to_vcf.py
# Purpose: This pipeline helper script converts CANOES caller tabular CSV outputs
#   into standard individual-sample VCFv4.2 files containing called CNV mutations.
# Inputs:
#   - --input_file: Tab-separated CANOES CSV output containing called variants.
#   - --sample_file: A text file containing a list of sample IDs, one per line.
#   - --output_dir: Target directory path to write the generated VCF files.
#   - --fai_file: FASTA index (.fai) reference file to construct VCF contig headers.
#   - --log_file: Optional path to write runtime error logs.
# Outputs:
#   - Individual VCF files named <sample_id>_CANOES_output.vcf in the output directory
#     (including valid header-only VCFs for samples with 0 CNV calls).
# Operational notes:
#   - Converts 0-based half-open BED coordinates from CANOES INTERVAL into 1-based
#     closed VCF coordinates (POS = start + 1, END = end, SVLEN signed).
#   - Maps ALT alleles to <DEL> or <DUP>, INFO/SVTYPE to DEL or DUP, and diploid GT
#     from MLCN (1/1 for DEL with MLCN==0 or DUP with MLCN>=4; 0/1 otherwise).
#   - Resolves CHROM naming strictly against contigs declared in --fai_file.
#   - Emits FILTER=. (unfiltered raw caller output; downstream quality-filters.nf
#     applies cohort-configurable Q_SOME filtering).
# =============================================================================

import argparse
import csv
import logging
import math
import os
from datetime import datetime


def setup_logging(log_file=None):
    """Set up standard logging configuration."""
    root = logging.getLogger()
    if root.handlers:
        return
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
    root.addHandler(logging.StreamHandler())


def read_sample_list(sample_file):
    """Read unique sample IDs from a text file, one sample per line."""
    sample_list = []
    seen = set()
    try:
        with open(sample_file, 'r') as f:
            for line in f:
                sample_id = line.strip()
                if sample_id and sample_id not in seen:
                    seen.add(sample_id)
                    sample_list.append(sample_id)
    except IOError as e:
        logging.error(f"Error reading sample IDs from {sample_file}: {e}")
        return []
    return sample_list


def safe_int(value, default=0):
    """Safely convert a value to a finite integer, returning default on failure."""
    if value is None:
        return default
    try:
        fval = float(str(value).strip())
        if not math.isfinite(fval):
            return default
        return int(round(fval))
    except (ValueError, TypeError):
        return default


def safe_float(value, default=0.0):
    """Safely convert a value to a finite float, returning default on failure/NaN/Inf."""
    if value is None:
        return default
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
    contig_lines = []
    contig_set = set()
    chr_prefixed = 0
    bare_autosome = 0

    with open(fai_file, 'r') as fai:
        for line in fai:
            parts = line.strip().split("\t")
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
            if contig_name.startswith("chr") and contig_name[3:].isdigit():
                chr_prefixed += 1
            elif contig_name.isdigit():
                bare_autosome += 1

    use_chr_prefix = chr_prefixed >= bare_autosome
    return contig_lines, contig_set, use_chr_prefix


def create_vcf_contig_lines(fai_file):
    """Create VCF contig definition lines parsed from the FASTA index (.fai) file."""
    contig_lines, _, _ = load_fai_contigs(fai_file)
    return contig_lines


def resolve_chrom(raw_chr, contig_set=None, use_chr_prefix=True):
    """Resolve raw chromosome string to match the exact contig naming in the .fai file."""
    s = str(raw_chr).strip()
    bare = s[3:] if s.startswith("chr") else s
    prefixed = f"chr{bare}"

    if contig_set:
        if s in contig_set:
            return s
        if prefixed in contig_set:
            return prefixed
        if bare in contig_set:
            return bare

    return prefixed if use_chr_prefix else bare


def convert_canoes_csv_to_dict(input_file, sample_file, log_file=None):
    """
    Parse a CANOES CSV file and categorize mutation records by their Sample ID.

    Expected tab-separated columns:
      SAMPLE, CNV, INTERVAL, KB, CHR, MID_BP, TARGETS, NUM_TARG, MLCN, Q_SOME.
    """
    if log_file:
        setup_logging(log_file)

    sample_list = read_sample_list(sample_file)
    sample_set = set(sample_list)
    mutations_by_sample = {sample: [] for sample in sample_list}
    mutation_list = []
    seen_keys = set()

    if not os.path.exists(input_file) or os.path.getsize(input_file) == 0:
        return mutation_list, mutations_by_sample

    try:
        with open(input_file, 'r') as csvfile:
            reader = csv.DictReader(csvfile, delimiter='\t')
            if not reader.fieldnames:
                return mutation_list, mutations_by_sample
            for row in reader:
                sample_id = (row.get('SAMPLE') or '').strip()
                if sample_id in sample_set:
                    mutation = {
                        'CNV': (row.get('CNV') or '').strip(),
                        'INTERVAL': (row.get('INTERVAL') or '').strip(),
                        'KB': (row.get('KB') or '').strip(),
                        'CHR': (row.get('CHR') or '').strip(),
                        'MID_BP': (row.get('MID_BP') or '').strip(),
                        'TARGETS': (row.get('TARGETS') or '').strip(),
                        'NUM_TARG': (row.get('NUM_TARG') or '').strip(),
                        'SAMPLE': sample_id,
                        'MLCN': (row.get('MLCN') or '').strip(),
                        'Q_SOME': (row.get('Q_SOME') or '').strip()
                    }
                    dedup_key = (sample_id, mutation['CNV'], mutation['INTERVAL'])
                    if dedup_key not in seen_keys:
                        seen_keys.add(dedup_key)
                        mutation_list.append(mutation)
                        mutations_by_sample[sample_id].append(mutation)
    except (IOError, Exception) as e:
        logging.error(f"Error processing input CSV file {input_file}: {e}")
        return [], mutations_by_sample

    return mutation_list, mutations_by_sample


def extract_ref_name(fai_file):
    """Extract a clean reference name string based on the filename of the FAI file."""
    base_name = os.path.basename(fai_file)
    ref_name = base_name.rsplit('.', 2)[0]
    return ref_name


def write_vcf_header(vcf_file, fai_file, sample_id, contig_lines=None):
    """Write VCFv4.2 headers including formats, custom tags, reference, and contigs."""
    ref_name = extract_ref_name(fai_file)
    if contig_lines is None:
        contig_lines = create_vcf_contig_lines(fai_file)

    vcf_file.write("##fileformat=VCFv4.2\n")
    vcf_file.write("##fileDate=" + datetime.now().strftime("%Y%m%d") + "\n")
    vcf_file.write("##source=CANOES\n")
    vcf_file.write(f"##reference={ref_name}\n")

    for line in contig_lines:
        vcf_file.write(line + "\n")

    vcf_file.write("##ALT=<ID=DEL,Description=\"Deletion\">\n")
    vcf_file.write("##ALT=<ID=DUP,Description=\"Duplication\">\n")
    vcf_file.write('##FILTER=<ID=PASS,Description="All filters passed">\n')
    vcf_file.write("##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the structural variant\">\n")
    vcf_file.write("##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Signed length of the SV (negative for DEL, positive for DUP)\">\n")
    vcf_file.write("##INFO=<ID=TOOL,Number=1,Type=String,Description=\"CNV Caller used to call CNV\">\n")
    vcf_file.write("##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of the SV (DEL or DUP)\">\n")
    vcf_file.write("##INFO=<ID=TARGETS,Number=1,Type=String,Description=\"Probes targeted by the SV\">\n")
    vcf_file.write("##INFO=<ID=NUM_TARG,Number=1,Type=Integer,Description=\"Number of targets involved\">\n")
    vcf_file.write("##INFO=<ID=MLCN,Number=1,Type=Integer,Description=\"Most likely copy number\">\n")
    vcf_file.write("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
    vcf_file.write("##FORMAT=<ID=Q_SOME,Number=1,Type=Float,Description=\"Phred-scaled quality score of the CNV event\">\n")
    vcf_file.write("##FORMAT=<ID=CN,Number=1,Type=Integer,Description=\"Most likely copy number\">\n")

    vcf_file.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + sample_id + "\n")


def write_vcf_mutations(vcf_file, input_file, sample_file, individual_sample, log_file=None,
                        sample_mutations=None, contig_set=None, use_chr_prefix=True):
    """Translate individual CANOES mutations into VCFv4.2 records and write to file."""
    if log_file:
        setup_logging(log_file)

    if sample_mutations is None:
        _, mutations_by_sample = convert_canoes_csv_to_dict(input_file, sample_file, log_file)
        sample_mutations = mutations_by_sample.get(individual_sample, [])

    for mutation in sample_mutations:
        cnv_type = str(mutation.get('CNV', '')).strip().upper()
        if cnv_type not in ("DEL", "DUP"):
            logging.error(f"Unknown CNV type '{cnv_type}' for sample {individual_sample}; skipping record")
            continue

        chrom_formatted = resolve_chrom(mutation.get('CHR', ''), contig_set, use_chr_prefix)
        interval = str(mutation.get('INTERVAL', ''))

        # Parse 0-based half-open BED interval (chr:start_0-end_0) -> 1-based closed VCF [pos_1, end_i]
        try:
            coords = interval.split(':')[1]
            start_str, end_str = coords.split('-')
            start_0 = int(start_str)
            end_i = int(end_str)
        except (IndexError, ValueError):
            logging.error(f"Malformed INTERVAL '{interval}' for sample {individual_sample}; skipping record")
            continue

        pos_1 = max(1, start_0 + 1)
        if end_i < pos_1:
            logging.error(f"Invalid interval END < POS ({end_i} < {pos_1}) for sample {individual_sample}; skipping record")
            continue

        span = max(1, end_i - start_0)
        svlen = -span if cnv_type == "DEL" else span

        q_some = safe_float(mutation.get('Q_SOME'), default=0.0)
        num_targ = safe_int(mutation.get('NUM_TARG'), default=0)
        mlcn_raw = mutation.get('MLCN', '')
        mlcn_val = safe_int(mlcn_raw, default=-1)
        if mlcn_val < 0:
            mlcn_val = 1 if cnv_type == "DEL" else 3

        # Diploid GT inferred from MLCN
        if cnv_type == "DEL":
            gt_val = "1/1" if mlcn_val == 0 else "0/1"
        else:
            gt_val = "1/1" if mlcn_val >= 4 else "0/1"

        targets_str = str(mutation.get('TARGETS') or '.').strip() or '.'
        ref = 'N'
        alt = f"<{cnv_type}>"
        info = (
            f"END={end_i};SVLEN={svlen};SVTYPE={cnv_type};TOOL=CANOES;"
            f"TARGETS={targets_str};NUM_TARG={num_targ};MLCN={mlcn_val}"
        )

        # Unfiltered raw caller output (FILTER=.); downstream quality-filters.nf applies Q_SOME cutoff
        vcf_file.write(
            f"{chrom_formatted}\t{pos_1}\t.\t{ref}\t{alt}\t.\t.\t{info}\tGT:Q_SOME:CN\t{gt_val}:{q_some:g}:{mlcn_val}\n"
        )


def process_canoes_data(input_file, sample_file, fai_file, output_dir, log_file=None):
    """Iterate over all samples in sample_list and write per-sample VCFv4.2 outputs."""
    if log_file:
        setup_logging(log_file)

    sample_list = read_sample_list(sample_file)
    _, mutations_by_sample = convert_canoes_csv_to_dict(input_file, sample_file, log_file)
    contig_lines, contig_set, use_chr_prefix = load_fai_contigs(fai_file)

    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    # Always emit a valid VCF (header-only when 0 calls) for every sample in sample_list
    for sample in sample_list:
        individual_vcf_path = os.path.join(output_dir, f"{sample}_CANOES_output.vcf")
        with open(individual_vcf_path, 'w') as vcf_file:
            write_vcf_header(vcf_file, fai_file, sample, contig_lines=contig_lines)
            write_vcf_mutations(
                vcf_file,
                input_file,
                sample_file,
                individual_sample=sample,
                log_file=None,
                sample_mutations=mutations_by_sample.get(sample, []),
                contig_set=contig_set,
                use_chr_prefix=use_chr_prefix
            )


def main():
    """Main execution block parsing command-line parameters."""
    parser = argparse.ArgumentParser(description="Process CANOES CSV to VCF conversion.")
    parser.add_argument('--input_file', type=str, required=True, help="Path to CANOES CSV file.")
    parser.add_argument('--sample_file', type=str, required=True, help="Path to sample list file.")
    parser.add_argument('--output_dir', type=str, required=True, help="Directory to save output VCF files.")
    parser.add_argument('--fai_file', type=str, required=True, help="FASTA Index File")
    parser.add_argument('--log_file', type=str, default=None, help="Optional log file.")

    args = parser.parse_args()
    process_canoes_data(args.input_file, args.sample_file, args.fai_file, args.output_dir, log_file=args.log_file)


if __name__ == "__main__":
    main()
