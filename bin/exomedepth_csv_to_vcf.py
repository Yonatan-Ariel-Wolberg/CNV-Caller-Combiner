#!/usr/bin/env python3
"""
exomedepth_csv_to_vcf.py

Convert tabular ExomeDepth CSV CNV calls into a single-sample VCFv4.2 file.

Inputs:
  - --input_file: Path to ExomeDepth output CSV file.
  - --sample_id : Canonical sample identifier for the VCF sample column.
  - --output_dir: Target directory for <sample_id>_EXOMEDEPTH_output.vcf.
  - --fai_file  : Reference FASTA index (.fai) for ##contig headers and naming.
  - --min_bf    : Optional Bayes Factor parameter retained for CLI compatibility
                  (raw VCF stamps FILTER=. so quality-filters.nf owns filtering).
  - --sexinfo   : Optional sex metadata TSV (SampleID<TAB>M|F) for hemizygous
                  male chrX/chrY CN and haploid GT assignment.
"""

import argparse
import csv
import logging
import math
import os
from datetime import datetime


def parse_args():
    """Parse CLI arguments for ExomeDepth CSV-to-VCF conversion."""
    # Register input CSV, sample ID, output directory, reference index, and optional sex metadata.
    parser = argparse.ArgumentParser(description="Convert ExomeDepth CSV calls to standard VCFv4.2 format.")
    parser.add_argument("--input_file", required=True, help="Path to input ExomeDepth CSV file.")
    parser.add_argument("--sample_id", required=True, help="Sample ID.")
    parser.add_argument("--output_dir", required=True, help="Output directory to save VCF file.")
    parser.add_argument("--fai_file", required=True, help="Path to FASTA index (.fai) reference file.")
    parser.add_argument("--min_bf", type=float, default=10.0, help="Retained for CLI compatibility; raw VCF emits FILTER=.")
    parser.add_argument("--sexinfo", default=None, help="Optional sex metadata file (SampleID<TAB>M|F).")
    return parser.parse_args()


def safe_float(value, default=0.0):
    """Convert value to a finite float, falling back to default on NA/NaN/Inf."""
    # Short-circuit null values prior to string coercion.
    if value is None:
        return default
    # Reject R-emitted 'NA'/'Inf' values so VCF Float INFO/FORMAT tags remain valid.
    try:
        fval = float(str(value).strip())
        if not math.isfinite(fval):
            return default
        return fval
    except (ValueError, TypeError):
        return default


def safe_int(value, default=0):
    """Convert value to a finite int, falling back to default on NA/NaN/Inf."""
    # Short-circuit missing values before float/int conversion.
    if value is None:
        return default
    # Parse via float first to handle numeric strings like '3.0' while guarding NaN/Inf.
    try:
        fval = float(str(value).strip())
        if not math.isfinite(fval):
            return default
        return int(round(fval))
    except (ValueError, TypeError):
        return default


def load_fai_contigs(fai_path):
    """Parse FASTA index (.fai) to extract contigs, lookup set, and chr-prefix style."""
    # Initialise ordered contig pairs, membership set, and UCSC vs Ensembl prefix tallies.
    contigs = []
    contig_set = set()
    chr_prefixed = 0
    bare_autosome = 0

    # Gracefully skip ##contig emission with a warning if the .fai path is absent.
    if not os.path.exists(fai_path):
        logging.warning(f"FAI file {fai_path} not found. Skipping contig header lines.")
        return contigs, contig_set, True

    # Tally chr-prefixed vs bare autosomes to detect UCSC vs Ensembl reference style.
    with open(fai_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) >= 2:
                chrom = parts[0]
                length = parts[1]
                contigs.append((chrom, length))
                contig_set.add(chrom)
                # Count chr-prefixed vs bare numeric autosomes for default contig formatting.
                if chrom.startswith("chr") and chrom[3:].isdigit():
                    chr_prefixed += 1
                elif chrom.isdigit():
                    bare_autosome += 1

    # Prefer UCSC 'chr' prefixes whenever chr-prefixed autosomes match or outnumber bare ones.
    use_chr_prefix = chr_prefixed >= bare_autosome
    return contigs, contig_set, use_chr_prefix


def resolve_chrom(raw_chr, contig_set, use_chr_prefix):
    """Resolve raw chromosome string to match the exact contig naming in the .fai file."""
    # Construct both bare and 'chr'-prefixed candidates before consulting reference contigs.
    s = str(raw_chr).strip()
    bare = s[3:] if s.startswith("chr") else s
    prefixed = f"chr{bare}"
    # Prefer exact matches against reference .fai contigs so downstream htslib tools stay aligned.
    if contig_set:
        if s in contig_set:
            return s
        if prefixed in contig_set:
            return prefixed
        if bare in contig_set:
            return bare
    return prefixed if use_chr_prefix else bare


def load_sample_sex(sexinfo_path, sample_id):
    """Look up normalized sample sex ('M', 'F', or 'U') from optional sexinfo TSV."""
    # Default to unknown ('U') when no sexinfo table is configured or present on disk.
    if not sexinfo_path or not os.path.exists(sexinfo_path):
        return "U"
    # Scan optional sexinfo TSV to determine whether male hemizygous chrX/chrY ploidy applies.
    with open(sexinfo_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            sid = parts[0]
            # Skip common header lines cleanly.
            if sid.lower() in ("sample", "sample_id", "sampleid", "id", "iid"):
                continue
            # Match the target sample and normalise standard M/F, PLINK 1/2, or karyotype codes.
            if sid == sample_id:
                raw = parts[1].strip().upper()
                if raw in ("M", "MALE", "1", "XY"):
                    return "M"
                if raw in ("F", "FEMALE", "2", "XX"):
                    return "F"
                return "U"
    return "U"


def write_vcf_header(vcf_out, contigs, sample_id):
    """Write standard VCFv4.2 headers with necessary INFO, FILTER, and FORMAT definitions."""
    # Emit file format, source metadata, and reference contig declarations.
    vcf_out.write("##fileformat=VCFv4.2\n")
    vcf_out.write(f"##fileDate={datetime.today().strftime('%Y%m%d')}\n")
    vcf_out.write("##source=ExomeDepth\n")

    for chrom, length in contigs:
        vcf_out.write(f"##contig=<ID={chrom},length={length}>\n")

    # Declare symbolic ALT alleles and PASS filter header.
    vcf_out.write('##ALT=<ID=DEL,Description="Deletion">\n')
    vcf_out.write('##ALT=<ID=DUP,Description="Duplication">\n')

    vcf_out.write('##FILTER=<ID=PASS,Description="All filters passed">\n')

    # Declare ExomeDepth Bayes Factor, read-ratio, and exon-count INFO and FORMAT definitions.
    vcf_out.write('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">\n')
    vcf_out.write('##INFO=<ID=END,Number=1,Type=Integer,Description="End coordinate of the variant">\n')
    vcf_out.write('##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Signed length of structural variant (negative for DEL, positive for DUP)">\n')
    vcf_out.write('##INFO=<ID=TOOL,Number=1,Type=String,Description="Calling tool name">\n')
    vcf_out.write('##INFO=<ID=BF,Number=1,Type=Float,Description="ExomeDepth Bayes Factor">\n')
    vcf_out.write('##INFO=<ID=READS_RATIO,Number=1,Type=Float,Description="Ratio of observed over expected read count">\n')
    vcf_out.write('##INFO=<ID=READS_EXPECTED,Number=1,Type=Float,Description="Expected read count under baseline ploidy model">\n')
    vcf_out.write('##INFO=<ID=READS_OBSERVED,Number=1,Type=Float,Description="Observed read count in test sample">\n')
    vcf_out.write('##INFO=<ID=NEXONS,Number=1,Type=Integer,Description="Number of target exons spanned by CNV">\n')

    # Declare sample FORMAT fields carrying genotype, Bayes Factor, read ratio, and integer copy number.
    vcf_out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    vcf_out.write('##FORMAT=<ID=BF,Number=1,Type=Float,Description="Bayes Factor quality metric">\n')
    vcf_out.write('##FORMAT=<ID=RR,Number=1,Type=Float,Description="Ratio of observed to expected reads">\n')
    vcf_out.write('##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Estimated copy number">\n')

    # Emit the single-sample VCF column header row.
    vcf_out.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}\n")


def convert_csv_to_vcf(input_csv, sample_id, output_dir, fai_file, min_bf=10.0, sexinfo=None):
    """Parse an ExomeDepth CSV table, infer sex-aware CN/GT, sort karyotypically, and write VCFv4.2."""
    # Ensure destination directory exists and construct the canonical per-sample VCF path.
    os.makedirs(output_dir, exist_ok=True)
    out_vcf_path = os.path.join(output_dir, f"{sample_id}_EXOMEDEPTH_output.vcf")

    # Load reference contigs and optional sample sex before iterating CSV rows.
    contigs, contig_set, use_chr_prefix = load_fai_contigs(fai_file)
    sample_sex = load_sample_sex(sexinfo, sample_id)

    records = []
    # Emit a valid header-only VCF cleanly when input_csv is absent or 0 bytes (0 CNV calls).
    if os.path.exists(input_csv) and os.path.getsize(input_csv) > 0:
        with open(input_csv, 'r') as f:
            reader = csv.DictReader(f)
            for row in reader:
                # Skip blank rows missing a chromosome entry and resolve to exact .fai contig names.
                raw_chrom = (row.get("chromosome") or "").strip()
                if not raw_chrom:
                    continue

                chrom = resolve_chrom(raw_chrom, contig_set, use_chr_prefix)

                # Parse 0-based start and end coordinates, skipping malformed records with a warning.
                try:
                    start_0 = int(row["start"])
                    end_i = int(row["end"])
                except (ValueError, KeyError, TypeError) as e:
                    logging.warning(f"Skipping malformed ExomeDepth coordinates in {input_csv}: {row} ({e})")
                    continue

                # Convert 0-based half-open BED [start_0, end_i) -> 1-based closed VCF [pos_1, end_i].
                pos_1 = max(1, start_0 + 1)
                if end_i < pos_1:
                    logging.warning(f"Skipping invalid interval END < POS ({end_i} < {pos_1}) in {input_csv}")
                    continue

                # Parse quantitative ExomeDepth metrics with safe finite defaults.
                span = max(1, end_i - start_0)
                bf = safe_float(row.get("BF"), default=0.0)
                reads_ratio = safe_float(row.get("reads.ratio"), default=1.0)
                reads_exp = safe_float(row.get("reads.expected"), default=0.0)
                reads_obs = safe_float(row.get("reads.observed"), default=0.0)
                nexons = max(1, safe_int(row.get("nexons"), default=1))

                # Detect hemizygous male chrX/chrY calls to emit haploid GT='1' and accurate CN.
                norm_chr = chrom[3:].upper() if chrom.lower().startswith("chr") else chrom.upper()
                is_hemizygous = (sample_sex == "M" and norm_chr in ("X", "Y"))

                # Infer CN and GT from reads.ratio (reads_ratio < 0.15 -> hom DEL; > 1.8 -> hom DUP).
                call_type = (row.get("type") or "").strip().lower()
                if "del" in call_type:
                    # Deletions carry negative signed SVLEN and copy number 0 (hom/hemizygous) or 1 (het).
                    svtype = "DEL"
                    alt = "<DEL>"
                    svlen = -span
                    if is_hemizygous:
                        cn = 0
                        gt = "1"
                    elif reads_ratio < 0.15:
                        cn = 0
                        gt = "1/1"
                    else:
                        cn = 1
                        gt = "0/1"
                elif "dup" in call_type:
                    # Duplications carry positive SVLEN and scale copy number from observed reads.ratio.
                    svtype = "DUP"
                    alt = "<DUP>"
                    svlen = span
                    if is_hemizygous:
                        cn = max(2, int(round(reads_ratio))) if reads_ratio > 0 else 2
                        gt = "1"
                    elif reads_ratio > 1.8:
                        cn = max(4, int(round(2.0 * reads_ratio)))
                        gt = "1/1"
                    else:
                        cn = 3
                        gt = "0/1"
                else:
                    # Skip unrecognised ExomeDepth type labels cleanly without halting conversion.
                    logging.warning(f"Unknown CNV type '{call_type}' in row: {row}")
                    continue

                # Unfiltered raw caller VCF (FILTER=.); downstream quality-filters.nf applies exomedepth_bf_min.
                filt = "."
                # Cap raw QUAL display to [0, 1000] while preserving exact unclipped BF in INFO/FORMAT.
                qual = f"{min(1000.0, max(0.0, bf)):.2f}"
                var_id = f"EXOMEDEPTH_{sample_id}_{chrom}_{pos_1}_{end_i}_{svtype}"

                # Format INFO and FORMAT columns carrying full ExomeDepth Bayes Factor and depth metrics.
                info = (
                    f"SVTYPE={svtype};END={end_i};SVLEN={svlen};TOOL=EXOMEDEPTH;"
                    f"BF={bf:.2f};READS_RATIO={reads_ratio:.3f};"
                    f"READS_EXPECTED={reads_exp:.1f};READS_OBSERVED={reads_obs:.1f};"
                    f"NEXONS={nexons}"
                )
                fmt = "GT:BF:RR:CN"
                sample_val = f"{gt}:{bf:.2f}:{reads_ratio:.3f}:{cn}"

                records.append((chrom, pos_1, end_i, var_id, alt, qual, filt, info, fmt, sample_val))

    def chrom_key(c):
        """Return karyotypic sort key ordering autosomes 1..22, X, Y, M/MT, then unplaced contigs."""
        # Normalise contig token and map numeric autosomes ahead of X, Y, M/MT, and unplaced scaffolds.
        clean_c = c.lower().replace("chr", "")
        if clean_c.isdigit():
            return (0, int(clean_c))
        elif clean_c == "x":
            return (1, 23)
        elif clean_c == "y":
            return (1, 24)
        elif clean_c in ["m", "mt"]:
            return (1, 25)
        return (2, clean_c)

    # Sort calls by karyotypic chromosome order and coordinates before writing the VCF.
    records.sort(key=lambda r: (chrom_key(r[0]), r[1], r[2]))

    # Write VCFv4.2 header followed by all sorted variant records (header-only if zero calls).
    with open(out_vcf_path, 'w') as vcf_out:
        write_vcf_header(vcf_out, contigs, sample_id)
        for chrom, pos_1, end_i, var_id, alt, qual, filt, info, fmt, sample_val in records:
            vcf_out.write(f"{chrom}\t{pos_1}\t{var_id}\tN\t{alt}\t{qual}\t{filt}\t{info}\t{fmt}\t{sample_val}\n")

    print(f"[INFO] Wrote {len(records)} ExomeDepth variants to {out_vcf_path}")
    return out_vcf_path


def main():
    """Configure logging, parse CLI arguments, and execute ExomeDepth CSV-to-VCF conversion."""
    # Initialise timestamped INFO logging, parse CLI options, and run single-sample conversion.
    logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
    args = parse_args()
    convert_csv_to_vcf(
        input_csv=args.input_file,
        sample_id=args.sample_id,
        output_dir=args.output_dir,
        fai_file=args.fai_file,
        min_bf=args.min_bf,
        sexinfo=args.sexinfo
    )


if __name__ == "__main__":
    main()
