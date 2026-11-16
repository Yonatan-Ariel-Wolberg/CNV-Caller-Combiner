#!/usr/bin/env python3
"""
=================================================================================================
MODULE: stratify-vcf-by-acmg.py
REPOSITORY: CNV-Caller-Combiner
PURPOSE: Annotate Cohort VCF with AnnotSV ACMG Classification and Quantitative Scores
=================================================================================================
"""

import argparse
import logging
import os
import sys
import pandas as pd
import pysam

logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")

ACMG_CLASSES = ["1", "2", "3", "4", "5", "NA", "4_5"]


def parse_args():
    parser = argparse.ArgumentParser(
        description="Annotate cohort CNV VCF with AnnotSV ACMG classification and optionally stratify into class VCFs."
    )
    parser.add_argument("--input-vcf", required=True, help="Path to input frequency-filtered cohort VCF (.vcf or .vcf.gz)")
    parser.add_argument("--annotsv-tsv", required=True, help="Path to AnnotSV output TSV file")
    parser.add_argument(
        "--output-vcf",
        default="cohort.annotsv-annotated.internal-af-filtered.catboost-validated.inter-sample-merged.breakpoint-refined.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz",
        help="Path for final AnnotSV annotated cohort VCF output (.vcf.gz)",
    )
    parser.add_argument(
        "--output-pattern",
        default="ACMG{score}.frequency-filtered.cohort.intra-sample.normalised.quality-filtered.cnv.vcf.gz",
        help="Output filename pattern with {score} placeholder for stratified VCFs",
    )
    parser.add_argument("--skip-stratification", action="store_true", help="Skip writing per-ACMG-class stratified VCFs")
    parser.add_argument("--outdir", default=".", help="Output directory (default: current directory)")
    return parser.parse_args()


def standardize_chrom(chrom_val):
    c = str(chrom_val).strip()
    if c.lower().startswith("chr"):
        return c[3:]
    return c


def get_acmg_group(val):
    if pd.isna(val):
        return "NA"
    s = str(val).strip()
    if s == "" or s.lower() in ["na", "nan", "<na>"]:
        return "NA"
    try:
        f = float(s)
        if f.is_integer():
            return str(int(f))
        return str(f)
    except ValueError:
        return s


def load_annotsv_mapping(annotsv_path):
    """
    Returns a dict mapping (std_chrom, pos, end) -> dict of annotations.
    """
    if not os.path.exists(annotsv_path) or os.path.getsize(annotsv_path) == 0:
        logging.warning(f"AnnotSV file {annotsv_path} is empty or missing.")
        return {}

    try:
        df = pd.read_csv(annotsv_path, sep="\t", keep_default_na=False, low_memory=False)
    except Exception as e:
        logging.error(f"Failed to read AnnotSV TSV: {e}")
        return {}

    if df.empty:
        return {}

    # Prefer 'full' annotation rows representing whole SVs
    if "Annotation_mode" in df.columns:
        df_full = df[df["Annotation_mode"] == "full"]
        if df_full.empty:
            df_full = df
    else:
        df_full = df

    mapping = {}
    for _, row in df_full.iterrows():
        chrom = standardize_chrom(row.get("SV_chrom", ""))
        try:
            pos = int(row.get("SV_start", 0))
            end = int(row.get("SV_end", 0))
        except (ValueError, TypeError):
            continue
        acmg = get_acmg_group(row.get("ACMG_class", "NA"))
        score = row.get("AnnotSV_ranking_score", "0.0")
        try:
            score_f = float(score)
        except (ValueError, TypeError):
            score_f = 0.0
        genes = str(row.get("Gene_name", "")).replace(" ", "")
        mapping[(chrom, pos, end)] = {
            "acmg": acmg,
            "score": score_f,
            "genes": genes if genes else "."
        }

    logging.info(f"Loaded {len(mapping)} SV ACMG mappings from AnnotSV.")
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


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    acmg_map = load_annotsv_mapping(args.annotsv_tsv)

    try:
        in_vcf = pysam.VariantFile(args.input_vcf)
    except Exception as e:
        logging.error(f"Cannot open input VCF {args.input_vcf}: {e}")
        sys.exit(1)

    header = in_vcf.header
    if "ACMG_CLASS" not in header.info:
        header.info.add("ACMG_CLASS", "1", "String", "AnnotSV ACMG Pathogenicity Class")
    if "ANNOTSV_SCORE" not in header.info:
        header.info.add("ANNOTSV_SCORE", "1", "Float", "AnnotSV Pathogenicity Ranking Score")
    if "ANNOTSV_GENES" not in header.info:
        header.info.add("ANNOTSV_GENES", "1", "String", "AnnotSV Gene Names")

    records_by_class = {c: [] for c in ACMG_CLASSES}
    all_annotated_records = []

    for record in in_vcf:
        c_std = standardize_chrom(record.chrom)
        pos = record.pos
        end = get_record_end(record)

        match = acmg_map.get((c_std, pos, end))
        if match is None:
            for (c, p, e), val in acmg_map.items():
                if c == c_std and abs(p - pos) <= 100:
                    match = val
                    break

        if match:
            acmg = match["acmg"]
            score = match["score"]
            genes = match["genes"]
        else:
            acmg = "NA"
            score = 0.0
            genes = "."

        try:
            record.info["ACMG_CLASS"] = acmg
            record.info["ANNOTSV_SCORE"] = score
            if genes != ".":
                record.info["ANNOTSV_GENES"] = genes
        except Exception:
            pass

        all_annotated_records.append(record)

        if acmg in records_by_class:
            records_by_class[acmg].append(record)
        else:
            records_by_class["NA"].append(record)

        if acmg in ["4", "5"]:
            records_by_class["4_5"].append(record)

    # 1. Output AnnotSV Variant Annotated CNV Callset
    out_vcf_name = args.output_vcf
    if out_vcf_name.endswith(".gz"):
        raw_out = out_vcf_name[:-3]
        final_gz = out_vcf_name
    else:
        raw_out = out_vcf_name
        final_gz = out_vcf_name + ".gz"

    raw_path = os.path.join(args.outdir, os.path.basename(raw_out))
    final_path = os.path.join(args.outdir, os.path.basename(final_gz))

    with pysam.VariantFile(raw_path, "w", header=header) as out_f:
        for rec in all_annotated_records:
            out_f.write(rec)

    pysam.tabix_compress(raw_path, final_path, force=True)
    try:
        pysam.tabix_index(final_path, preset="vcf", force=True)
    except Exception as e:
        logging.warning(f"tabix index warning for {final_path}: {e}")

    if os.path.exists(raw_path):
        os.remove(raw_path)

    # Backward compatibility alias
    legacy_path = os.path.join(args.outdir, "annotated.frequency-filtered.cohort.intra-sample.normalised.quality-filtered.cnv.vcf.gz")
    if legacy_path != final_path:
        import shutil
        shutil.copy2(final_path, legacy_path)
        try:
            pysam.tabix_index(legacy_path, preset="vcf", force=True)
        except Exception:
            pass

    logging.info(f"Written {len(all_annotated_records)} annotated calls -> {final_path}")

    # 2. Output Stratified ACMG CNV Callsets if requested
    if not args.skip_stratification:
        for score in ACMG_CLASSES:
            out_name = args.output_pattern.format(score=score)
            if out_name.endswith(".gz"):
                raw_vcf_name = out_name[:-3]
                final_gz_name = out_name
            else:
                raw_vcf_name = out_name
                final_gz_name = out_name + ".gz"

            raw_path = os.path.join(args.outdir, raw_vcf_name)
            final_gz_path = os.path.join(args.outdir, final_gz_name)

            with pysam.VariantFile(raw_path, "w", header=header) as out_f:
                for rec in records_by_class[score]:
                    out_f.write(rec)

            pysam.tabix_compress(raw_path, final_gz_path, force=True)
            try:
                pysam.tabix_index(final_gz_path, preset="vcf", force=True)
            except Exception as e:
                logging.warning(f"tabix index warning for {final_gz_path}: {e}")

            if os.path.exists(raw_path):
                os.remove(raw_path)

            logging.info(
                f"Written {len(records_by_class[score])} calls to ACMG class {score} -> {final_gz_path}"
            )


if __name__ == "__main__":
    main()
