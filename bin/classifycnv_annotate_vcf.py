#!/usr/bin/env python3
"""
=================================================================================================
MODULE: classifycnv_annotate_vcf.py
REPOSITORY: CNV-Caller-Combiner
PURPOSE: Annotate Cohort VCF with ClassifyCNV ACMG Classification and Quantitative Scores
=================================================================================================
"""

import argparse
import logging
import os
import sys
import pandas as pd
import pysam

logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")


def parse_args():
    parser = argparse.ArgumentParser(
        description="Annotate VCF with ClassifyCNV ACMG classification and scoring."
    )
    parser.add_argument("--input-vcf", required=True, help="Input VCF file (.vcf or .vcf.gz)")
    parser.add_argument("--classifycnv-scoresheet", required=True, help="ClassifyCNV Scoresheet.txt")
    parser.add_argument("--output-vcf", required=True, help="Output annotated VCF file (.vcf.gz)")
    return parser.parse_args()


def standardize_chrom(chrom_val):
    c = str(chrom_val).strip()
    if c.lower().startswith("chr"):
        return c[3:]
    return c


def load_scoresheet(scoresheet_path):
    """
    Loads Scoresheet.txt into dictionary mapping (chrom, start, end, type) and (chrom, start, end) -> row dict.
    """
    if not os.path.exists(scoresheet_path) or os.path.getsize(scoresheet_path) == 0:
        logging.warning(f"ClassifyCNV scoresheet {scoresheet_path} is missing or empty.")
        return {}

    try:
        df = pd.read_csv(scoresheet_path, sep="\t", keep_default_na=False, low_memory=False)
    except Exception as e:
        logging.error(f"Failed to read ClassifyCNV scoresheet: {e}")
        return {}

    if df.empty:
        return {}

    mapping = {}
    for _, row in df.iterrows():
        chrom = standardize_chrom(row.get("Chromosome", ""))
        try:
            start = int(row.get("Start", 0))
            end = int(row.get("End", 0))
        except (ValueError, TypeError):
            continue
        cnv_type = str(row.get("Type", "")).upper()
        classification = str(row.get("Classification", "Uncertain significance"))
        total_score = str(row.get("Total score", "0.0"))
        dosage_genes = str(row.get("Known or predicted dosage-sensitive genes", "")).replace(" ", "")

        data = {
            "classification": classification,
            "total_score": float(total_score) if total_score else 0.0,
            "dosage_genes": dosage_genes if dosage_genes else "."
        }

        mapping[(chrom, start, end, cnv_type)] = data
        mapping[(chrom, start, end)] = data

    logging.info(f"Loaded {len(df)} ClassifyCNV records from {scoresheet_path}.")
    return mapping


def get_record_end(record):
    if "END" in record.info:
        val = record.info["END"]
        if isinstance(val, (tuple, list)):
            return int(val[0])
        return int(val)
    if "SVLEN" in record.info:
        val = record.info["SVLEN"]
        svlen = abs(int(val[0] if isinstance(val, (tuple, list)) else val))
        if svlen > 0:
            return record.pos + svlen
    return record.stop


def get_record_type(record):
    alt = record.alts[0] if record.alts else ""
    info_type = record.info.get("SVTYPE", "")
    if isinstance(info_type, (tuple, list)):
        info_type = str(info_type[0])
    s = f"{alt} {info_type}".upper()
    if "DEL" in s:
        return "DEL"
    if "DUP" in s:
        return "DUP"
    return "CNV"


def main():
    args = parse_args()
    classify_map = load_scoresheet(args.classifycnv_scoresheet)

    try:
        in_vcf = pysam.VariantFile(args.input_vcf)
    except Exception as e:
        logging.error(f"Cannot open input VCF {args.input_vcf}: {e}")
        sys.exit(1)

    header = in_vcf.header
    if "CLASSIFYCNV_CLASS" not in header.info:
        header.info.add("CLASSIFYCNV_CLASS", "1", "String", "ClassifyCNV ACMG Classification")
    if "CLASSIFYCNV_SCORE" not in header.info:
        header.info.add("CLASSIFYCNV_SCORE", "1", "Float", "ClassifyCNV Quantitative ACMG Score")
    if "CLASSIFYCNV_DOSAGE_GENES" not in header.info:
        header.info.add("CLASSIFYCNV_DOSAGE_GENES", "1", "String", "ClassifyCNV Known or Predicted Dosage-Sensitive Genes")

    out_name = args.output_vcf
    if out_name.endswith(".gz"):
        uncompressed_path = out_name[:-3]
        final_gz_path = out_name
    else:
        uncompressed_path = out_name
        final_gz_path = out_name + ".gz"

    os.makedirs(os.path.dirname(os.path.abspath(final_gz_path)), exist_ok=True)

    with pysam.VariantFile(uncompressed_path, "w", header=header) as out_vcf:
        for record in in_vcf:
            c_std = standardize_chrom(record.chrom)
            pos = record.pos
            end = get_record_end(record)
            cnv_type = get_record_type(record)

            match = classify_map.get((c_std, pos, end, cnv_type))
            if not match:
                match = classify_map.get((c_std, pos, end))
            if not match:
                # Fuzzy coordinate match within 100 bp
                for (k_chrom, k_start, k_end), data in classify_map.items():
                    if k_chrom == c_std and abs(k_start - pos) <= 100 and abs(k_end - end) <= 100:
                        match = data
                        break

            if match:
                record.info["CLASSIFYCNV_CLASS"] = match["classification"].replace(" ", "_")
                record.info["CLASSIFYCNV_SCORE"] = match["total_score"]
                if match["dosage_genes"] != ".":
                    record.info["CLASSIFYCNV_DOSAGE_GENES"] = match["dosage_genes"]
            else:
                record.info["CLASSIFYCNV_CLASS"] = "Uncertain_significance"
                record.info["CLASSIFYCNV_SCORE"] = 0.0

            out_vcf.write(record)

    pysam.tabix_compress(uncompressed_path, final_gz_path, force=True)
    try:
        pysam.tabix_index(final_gz_path, preset="vcf", force=True)
    except Exception as e:
        logging.warning(f"tabix index warning: {e}")

    if os.path.exists(uncompressed_path):
        os.remove(uncompressed_path)

    logging.info(f"ClassifyCNV annotated VCF successfully written to {final_gz_path}")


if __name__ == "__main__":
    main()
