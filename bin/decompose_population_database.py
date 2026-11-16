#!/usr/bin/env python3
"""
decompose_population_database.py
================================
Decomposes reference genomic databases (gnomAD-SV, 1000 Genomes Phase 3, H3Africa,
DGV, etc.) into ALL of their constituent ancestral subpopulations.

Guarantees that every population database used for AF filtering is split into
its fine-scale constituent groups rather than lumped into broad global aggregates.

Key Supported Databases:
  1. 1000 Genomes Project (1KGP) - All 26 Constituent Subpopulations:
     - AFR: LWK (Bantu), YRI, GWD, MSL, ESN, ASW, ACB
     - EUR: CEU, TSI, FIN, GBR, IBS
     - SAS: GIH, PJL, BEB, STU, ITU
     - EAS: CHB, JPT, CHS, CDX, KHV
     - AMR: MXL, PUR, CLM, PEL
  2. gnomAD (v2/v4) - All Constituent Subpopulations:
     - AFR, AMI, AMR, ASJ, EAS, FIN, NFE, SAS, MID, OTH
     - Fine-scale: KOR, JPN, BGR, EST, NWE, SEU, ONF

Usage:
  # Mode A: Decompose multi-sample VCF using sample population metadata (e.g. 1KGP ped)
  python3 decompose_population_database.py \
      --vcf 1kgp_sv.vcf.gz \
      --sample-metadata 1kgp_samples.ped \
      --db-name 1KGP \
      --output-dir ./1kgp_subpopulations/

  # Mode B: Unpack multi-population INFO tags (e.g. gnomAD-SV) into constituent tracks
  python3 decompose_population_database.py \
      --vcf gnomad_sv.vcf.gz \
      --db-name gnomAD \
      --output-dir ./gnomad_subpopulations/
"""

import argparse
import gzip
import os
import sys
import logging
import pandas as pd
import numpy as np

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

# Recognized 1000 Genomes 26 subpopulations
ONEKGP_SUBPOPS = {
    # African (Bantu / Niger-Congo / Admixed)
    "LWK": "Luhya in Webuye, Kenya (Bantu)",
    "YRI": "Yoruba in Ibadan, Nigeria",
    "GWD": "Gambian in Western Divisions",
    "MSL": "Mende in Sierra Leone",
    "ESN": "Esan in Nigeria",
    "ASW": "Americans of African Ancestry in SW USA",
    "ACB": "African Caribbeans in Barbados",
    # European
    "CEU": "Utah Residents with Northern/Western European Ancestry",
    "TSI": "Toscani in Italia",
    "FIN": "Finnish in Finland",
    "GBR": "British in England and Scotland",
    "IBS": "Iberian Population in Spain",
    # South Asian
    "GIH": "Gujarati Indian from Houston, Texas",
    "PJL": "Punjabi from Lahore, Pakistan",
    "BEB": "Bengali from Bangladesh",
    "STU": "Sri Lankan Tamil from the UK",
    "ITU": "Indian Telugu from the UK",
    # East Asian
    "CHB": "Han Chinese in Beijing, China",
    "JPT": "Japanese in Tokyo, Japan",
    "CHS": "Southern Han Chinese",
    "CDX": "Chinese Dai in Xishuangbanna, China",
    "KHV": "Kinh in Ho Chi Minh City, Vietnam",
    # Admixed American
    "MXL": "Mexican Ancestry from Los Angeles, USA",
    "PUR": "Puerto Ricans from Puerto Rico",
    "CLM": "Colombians from Medellin, Colombia",
    "PEL": "Peruvians from Lima, Peru",
}

GNOMAD_SUBPOPS = ["AFR", "AMI", "AMR", "ASJ", "EAS", "FIN", "NFE", "SAS", "MID", "OTH"]


def parse_args():
    parser = argparse.ArgumentParser(
        description="Decompose a genomic database into its constituent subpopulations."
    )
    parser.add_argument("--vcf", required=True, help="Input VCF file (plain or bgzipped).")
    parser.add_argument("--db-name", default="gnomAD", help="Database identifier (e.g. gnomAD, 1KGP, H3Africa).")
    parser.add_argument("--sample-metadata", default=None,
                        help="Optional sample-to-population mapping file (TSV/CSV/ped) with sample_id and population columns.")
    parser.add_argument("--output-dir", default="./decomposed_subpopulations", help="Output directory to save per-subpopulation BED/TSV files.")
    return parser.parse_args()


def open_vcf_generic(vcf_path):
    """Opens plain or gzipped VCF text stream."""
    return gzip.open(vcf_path, 'rt') if vcf_path.endswith('.gz') else open(vcf_path, 'r')


def load_sample_population_map(metadata_file):
    """
    Parses a ped/tsv/csv file to map sample_id -> constituent subpopulation.
    """
    sample_to_pop = {}
    if not metadata_file or not os.path.exists(metadata_file):
        return sample_to_pop

    sep = '\t' if metadata_file.endswith('.tsv') or metadata_file.endswith('.ped') else None
    try:
        df = pd.read_csv(metadata_file, sep=sep, engine='python', comment='#')
    except Exception:
        df = pd.read_csv(metadata_file, sep='\t', comment='#')

    cols = [str(c).lower().strip() for c in df.columns]
    s_idx = 1
    for i, c in enumerate(cols):
        if 'sample' in c or 'indiv' in c or c in ['id', 'iid']:
            if 'family' not in c and 'fid' not in c:
                s_idx = i
                break
    p_idx = next((i for i, c in enumerate(cols) if 'pop' in c or 'subpop' in c or 'ancestry' in c or 'ethnicity' in c), len(cols) - 1)

    for _, row in df.iterrows():
        try:
            s_id = str(row.iloc[s_idx]).strip()
            pop = str(row.iloc[p_idx]).strip().upper()
            if s_id and pop and pop not in ["NAN", "NONE", "."]:
                sample_to_pop[s_id] = pop
        except IndexError:
            continue

    logging.info(f"Loaded {len(sample_to_pop)} sample-to-subpopulation mappings from {metadata_file}.")
    return sample_to_pop


def decompose_by_genotypes(vcf_path, db_name, sample_to_pop, outdir):
    """
    Decomposes a multi-sample VCF into constituent subpopulations using sample genotypes.
    """
    os.makedirs(outdir, exist_ok=True)
    pop_sample_indices = {}
    records = []

    with open_vcf_generic(vcf_path) as f:
        for line in f:
            if not line.strip():
                continue
            if line.startswith('##'):
                continue
            if line.startswith('#CHROM'):
                parts = line.strip().split('\t')
                vcf_samples = parts[9:]
                for idx, s in enumerate(vcf_samples):
                    pop = sample_to_pop.get(s)
                    if pop:
                        pop_sample_indices.setdefault(pop, []).append(idx)

                logging.info(f"Identified {len(pop_sample_indices)} constituent subpopulations in VCF samples:")
                for p, idxs in sorted(pop_sample_indices.items()):
                    desc = ONEKGP_SUBPOPS.get(p, p)
                    logging.info(f"  • {db_name}_{p} ({desc}): {len(idxs)} samples")
                continue

            parts = line.strip().split('\t')
            if len(parts) < 9:
                continue

            chrom = parts[0]
            start = int(parts[1])
            info_str = parts[7]
            format_str = parts[8]
            sample_calls = parts[9:]

            end = start + 1
            svtype = "CNV"
            for item in info_str.split(';'):
                if item.startswith('END='):
                    try:
                        end = int(item.split('=')[1])
                    except ValueError:
                        pass
                elif item.startswith('SVTYPE='):
                    svtype = item.split('=')[1].upper()

            row_dict = {
                'CHROM': chrom,
                'START': start,
                'END': end,
                'SVTYPE': svtype
            }

            format_fields = format_str.split(':')
            gt_idx = format_fields.index('GT') if 'GT' in format_fields else 0

            for pop, s_indices in pop_sample_indices.items():
                carrier_count = 0
                total_called = 0
                for idx in s_indices:
                    if idx < len(sample_calls):
                        call_fields = sample_calls[idx].split(':')
                        gt = call_fields[gt_idx] if gt_idx < len(call_fields) else './.'
                        if gt not in ['./.', '.', '.|.']:
                            total_called += 1
                            if any(allele in ['1', '2', '3', '4'] for allele in gt.replace('|', '/').split('/')):
                                carrier_count += 1
                af = (carrier_count / total_called) if total_called > 0 else 0.0
                row_dict[f"{db_name}_{pop}"] = round(af, 5)

            records.append(row_dict)

    df_all = pd.DataFrame(records)
    combined_tsv = os.path.join(outdir, f"{db_name}_constituent_subpopulations_matrix.tsv")
    df_all.to_csv(combined_tsv, sep='\t', index=False)
    logging.info(f"Saved decomposed subpopulation matrix to {combined_tsv}")

    # Export individual per-subpopulation BED tracks
    subpop_keys = [c for c in df_all.columns if c.startswith(f"{db_name}_")]
    manifest_rows = []
    for col in subpop_keys:
        pop_bed = os.path.join(outdir, f"{col}.bed")
        sub_df = df_all[['CHROM', 'START', 'END', 'SVTYPE', col]].copy()
        sub_df = sub_df[sub_df[col] > 0.0]
        sub_df.to_csv(pop_bed, sep='\t', header=False, index=False)
        manifest_rows.append({"subpopulation_name": col, "track_path": os.path.abspath(pop_bed)})
        logging.info(f"Exported constituent track {col}.bed ({len(sub_df)} polymorphic events)")

    manifest_path = os.path.join(outdir, f"{db_name}_subpopulations_manifest.tsv")
    pd.DataFrame(manifest_rows).to_csv(manifest_path, sep='\t', index=False)
    logging.info(f"Exported subpopulation manifest to {manifest_path}")


def decompose_by_info_tags(vcf_path, db_name, outdir):
    """
    Decomposes a VCF containing multi-population INFO tags (e.g. gnomAD-SV)
    into constituent subpopulation tracks.
    """
    os.makedirs(outdir, exist_ok=True)
    discovered_tags = {}
    aggregate_blacklist = ['ALL', 'GLOBAL', 'TOTAL', 'POPMAX', 'AN', 'AC', 'HOM', 'HET', 'AF', 'MALE', 'FEMALE', 'XX', 'XY']
    records = []

    with open_vcf_generic(vcf_path) as f:
        for line in f:
            if not line.strip():
                continue
            if line.startswith('##INFO='):
                # Discover subpopulation INFO keys
                try:
                    info_id = line.split('ID=')[1].split(',')[0]
                    id_upper = info_id.upper()
                    if id_upper.startswith("AF_") or id_upper.startswith("POP_AF_") or id_upper.endswith("_AF"):
                        subpop = id_upper.replace("POP_AF_", "").replace("AF_", "").replace("_AF", "")
                        if subpop not in aggregate_blacklist:
                            discovered_tags[info_id] = f"{db_name}_{subpop}"
                except IndexError:
                    pass
                continue
            if line.startswith('#'):
                continue

            parts = line.strip().split('\t')
            if len(parts) < 8:
                continue

            chrom = parts[0]
            start = int(parts[1])
            info_str = parts[7]

            end = start + 1
            svtype = "CNV"
            info_map = {}
            for item in info_str.split(';'):
                if '=' in item:
                    k, v = item.split('=', 1)
                    info_map[k] = v
                    if k == 'END':
                        try:
                            end = int(v)
                        except ValueError:
                            pass
                    elif k == 'SVTYPE':
                        svtype = v.upper()

            row = {
                'CHROM': chrom,
                'START': start,
                'END': end,
                'SVTYPE': svtype
            }
            for orig_key, col_name in discovered_tags.items():
                val = 0.0
                if orig_key in info_map:
                    try:
                        v_str = info_map[orig_key].split(',')[0]
                        val = float(v_str)
                    except (ValueError, TypeError):
                        val = 0.0
                row[col_name] = round(val, 5)

            records.append(row)

    df_all = pd.DataFrame(records)
    combined_tsv = os.path.join(outdir, f"{db_name}_constituent_subpopulations_matrix.tsv")
    df_all.to_csv(combined_tsv, sep='\t', index=False)
    logging.info(f"Saved decomposed constituent matrix to {combined_tsv}")

    subpop_keys = list(discovered_tags.values())
    manifest_rows = []
    for col in subpop_keys:
        pop_bed = os.path.join(outdir, f"{col}.bed")
        sub_df = df_all[['CHROM', 'START', 'END', 'SVTYPE', col]].copy()
        sub_df = sub_df[sub_df[col] > 0.0]
        sub_df.to_csv(pop_bed, sep='\t', header=False, index=False)
        manifest_rows.append({"subpopulation_name": col, "track_path": os.path.abspath(pop_bed)})
        logging.info(f"Exported constituent track {col}.bed ({len(sub_df)} polymorphic events)")

    manifest_path = os.path.join(outdir, f"{db_name}_subpopulations_manifest.tsv")
    pd.DataFrame(manifest_rows).to_csv(manifest_path, sep='\t', index=False)
    logging.info(f"Exported subpopulation manifest to {manifest_path}")


def main():
    args = parse_args()
    logging.info(f"Initiating decomposition for database '{args.db_name}' from {args.vcf}")

    if args.sample_metadata:
        sample_to_pop = load_sample_population_map(args.sample_metadata)
        if sample_to_pop:
            decompose_by_genotypes(args.vcf, args.db_name, sample_to_pop, args.output_dir)
            return

    decompose_by_info_tags(args.vcf, args.db_name, args.output_dir)


if __name__ == '__main__':
    main()
