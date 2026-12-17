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
import re
import sys
import logging
import pandas as pd
import numpy as np

# Match symbolic copy-number ALT tags across 1KGP (<CN0>) and gnomAD MCNV (<CN=2>) formats.
_CN_ALLELE_RE = re.compile(r"^<?CN=?(\d+)>?$", re.IGNORECASE)


def _classify_alt_alleles(alt_str, info_svtype):
    """
    Partition VCF ALT alleles (1-based indices) into explicit DEL and DUP polarity groups
    so multi-allelic population CNVs (1KGP <CN0>,<CN2>,<CN3>, gnomAD MCNV <CN=0>..<CN=4>,
    or <DEL>,<DUP>) emit separate DEL and DUP records compatible with filter_rare_cnvs.py.

    Returns:
      - dict {'DEL': [1-based indices], 'DUP': [1-based indices]} when polarity can be resolved
        from ALT alleles or INFO/SVTYPE;
      - None when the record is genuinely an untyped single-allele <CNV> (preserves legacy CNV row).
    """
    # Normalise INFO/SVTYPE and split comma-delimited ALT tokens, dropping missing placeholders.
    svt_clean = str(info_svtype or "").strip().upper().replace("<", "").replace(">", "")
    alt_tokens = [a.strip() for a in str(alt_str or "").split(",") if a.strip() and a.strip() != "."]

    if alt_tokens:
        upper_alts = [a.upper() for a in alt_tokens]
        # Detect diploid CN notation (gnomAD MCNV `<CN=0>,<CN=1>,<CN=2>,<CN=3>` or explicit CN1+CN2).
        has_eq = any("=" in a for a in upper_alts)
        cn_vals = [int(_CN_ALLELE_RE.match(a).group(1)) for a in upper_alts if _CN_ALLELE_RE.match(a)]
        diploid_cn_mode = has_eq or (1 in cn_vals and 2 in cn_vals)

        # Bucket 1-based ALT indices into DEL vs DUP lists so multiallelic frequency vectors stay aligned.
        del_idxs = []
        dup_idxs = []
        for idx, tok in enumerate(upper_alts, start=1):
            clean = tok.replace("<", "").replace(">", "")
            # Classify explicit DEL/LOSS and DUP/GAIN symbolic alleles first.
            if "DEL" in clean or clean == "LOSS":
                del_idxs.append(idx)
            elif "DUP" in clean or clean == "GAIN":
                dup_idxs.append(idx)
            else:
                # Classify quantitative copy-number alleles according to diploid vs haploid reference convention.
                m = _CN_ALLELE_RE.match(tok)
                if m:
                    cn = int(m.group(1))
                    if diploid_cn_mode:
                        if cn < 2:
                            del_idxs.append(idx)
                        elif cn > 2:
                            dup_idxs.append(idx)
                        # cn == 2 is the diploid reference copy state -> neither DEL nor DUP.
                    else:
                        # 1KGP Phase 3 haploid CN notation: REF=CN1, <CN0>=DEL, <CN2>+ = DUP.
                        if cn == 0:
                            del_idxs.append(idx)
                        elif cn >= 2:
                            dup_idxs.append(idx)

        # Emit only non-empty polarity buckets so single-type loci never produce empty duplicate rows.
        if del_idxs or dup_idxs:
            out = {}
            if del_idxs:
                out["DEL"] = del_idxs
            if dup_idxs:
                out["DUP"] = dup_idxs
            return out

    # Fall back to explicit INFO/SVTYPE when ALT tokens are non-symbolic or uninformative.
    if svt_clean in ("DEL", "LOSS", "DELETION"):
        return {"DEL": list(range(1, max(1, len(alt_tokens)) + 1))}
    if svt_clean in ("DUP", "GAIN", "DUPLICATION"):
        return {"DUP": list(range(1, max(1, len(alt_tokens)) + 1))}
    return None

# Configure timestamped INFO logging for subpopulation discovery and export summaries.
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

# Standard gnomAD v2/v4 genetic-ancestry subpopulation codes for documentation reference.
GNOMAD_SUBPOPS = ["AFR", "AMI", "AMR", "ASJ", "EAS", "FIN", "NFE", "SAS", "MID", "OTH"]


# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
except Exception:
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        """Fallback suppressed-exception logger when lib.error_handling is unavailable."""
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        """Fallback entrypoint wrapper invoking fn directly when diagnostics are unavailable."""
        return fn() or 0
# ---------------------------------------------------------------------------

def parse_args():
    """Parse CLI arguments for decomposing reference SV/CNV VCFs into subpopulation tracks."""
    # Register input VCF, database label, optional sample pedigree/population table, and output directory.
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
    # Select gzip text decompression automatically when the VCF path ends with '.gz'.
    return gzip.open(vcf_path, 'rt') if vcf_path.endswith('.gz') else open(vcf_path, 'r')


def load_sample_population_map(metadata_file):
    """
    Parses a ped/tsv/csv file to map sample_id -> constituent subpopulation.
    """
    # Return an empty mapping when no metadata table is supplied or found on disk.
    sample_to_pop = {}
    if not metadata_file or not os.path.exists(metadata_file):
        return sample_to_pop

    # Auto-sniff separator for CSV/space-delimited manifests while enforcing tab for .tsv/.ped.
    sep = '\t' if metadata_file.endswith('.tsv') or metadata_file.endswith('.ped') else None
    try:
        df = pd.read_csv(metadata_file, sep=sep, engine='python', comment='#')
    except Exception:
        df = pd.read_csv(metadata_file, sep='\t', comment='#')

    # Locate the individual sample ID column (explicitly skipping family/FID columns) and ancestry column.
    cols = [str(c).lower().strip() for c in df.columns]
    s_idx = 1
    for i, c in enumerate(cols):
        if 'sample' in c or 'indiv' in c or c in ['id', 'iid']:
            if 'family' not in c and 'fid' not in c:
                s_idx = i
                break
    p_idx = next((i for i, c in enumerate(cols) if 'pop' in c or 'subpop' in c or 'ancestry' in c or 'ethnicity' in c), len(cols) - 1)

    # Normalise population labels to uppercase and discard missing placeholders.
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
    # Ensure output directory exists and initialise per-population column indices and row buffer.
    os.makedirs(outdir, exist_ok=True)
    pop_sample_indices = {}
    records = []

    with open_vcf_generic(vcf_path) as f:
        for line in f:
            # Ignore empty lines and VCF meta-information headers before '#CHROM'.
            if not line.strip():
                continue
            if line.startswith('##'):
                continue
            # Map each VCF sample column offset into its constituent subpopulation group.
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

            # Skip malformed variant rows missing mandatory FORMAT/genotype columns.
            parts = line.strip().split('\t')
            if len(parts) < 9:
                continue

            # Convert 1-based VCF POS to 0-based half-open BED start and parse END/SVTYPE from INFO.
            chrom = parts[0]
            pos_1based = int(parts[1])
            start = max(0, pos_1based - 1)  # 0-based half-open BED start
            alt_str = parts[4]
            info_str = parts[7]
            format_str = parts[8]
            sample_calls = parts[9:]

            # Default END to at least start + 1 and scan INFO tokens for explicit END and SVTYPE.
            end = max(start + 1, pos_1based)
            svtype = "CNV"
            for item in info_str.split(';'):
                if item.startswith('END='):
                    try:
                        end = max(start + 1, int(item.split('=')[1]))
                    except ValueError as _exc:
                        _cnv_log_suppressed("decompose_population_database.py:196", _exc)
                elif item.startswith('SVTYPE='):
                    svtype = item.split('=')[1].upper()

            # Resolve FORMAT/GT index and partition multiallelic ALT indices by DEL/DUP polarity.
            format_fields = format_str.split(':')
            gt_idx = format_fields.index('GT') if 'GT' in format_fields else 0
            polarity_groups = _classify_alt_alleles(alt_str, svtype)

            if polarity_groups is None:
                # Untyped single-allele <CNV>: preserve aggregate non-ref AC/AN row per subpopulation.
                row_dict = {'CHROM': chrom, 'START': start, 'END': end, 'SVTYPE': svtype}
                for pop, s_indices in pop_sample_indices.items():
                    alt_alleles = 0
                    total_alleles = 0
                    # Accumulate called and alternate alleles strictly across samples in this subpopulation.
                    for idx in s_indices:
                        if idx < len(sample_calls):
                            call_fields = sample_calls[idx].split(':')
                            gt = call_fields[gt_idx] if gt_idx < len(call_fields) else './.'
                            if gt not in ('./.', '.', '.|.'):
                                alleles = [a.strip() for a in gt.replace('|', '/').split('/') if a.strip() and a.strip() != '.']
                                if not alleles:
                                    continue
                                total_alleles += len(alleles)
                                alt_alleles += sum(1 for a in alleles if a.isdigit() and int(a) > 0)
                    # Compute subpopulation allele frequency with zero-denominator guard.
                    af = (alt_alleles / float(total_alleles)) if total_alleles > 0 else 0.0
                    row_dict[f"{db_name}_{pop}"] = round(af, 5)
                records.append(row_dict)
            else:
                # Decompose typed / multi-allelic CNVs into separate DEL and DUP rows with allele-exact AFs.
                for pol_type, target_idxs in polarity_groups.items():
                    target_set = set(target_idxs)
                    row_dict = {'CHROM': chrom, 'START': start, 'END': end, 'SVTYPE': pol_type}
                    for pop, s_indices in pop_sample_indices.items():
                        alt_alleles = 0
                        total_alleles = 0
                        # Count only allele indices belonging to the current polarity bucket (DEL vs DUP).
                        for idx in s_indices:
                            if idx < len(sample_calls):
                                call_fields = sample_calls[idx].split(':')
                                gt = call_fields[gt_idx] if gt_idx < len(call_fields) else './.'
                                if gt not in ('./.', '.', '.|.'):
                                    alleles = [a.strip() for a in gt.replace('|', '/').split('/') if a.strip() and a.strip() != '.']
                                    if not alleles:
                                        continue
                                    total_alleles += len(alleles)
                                    alt_alleles += sum(1 for a in alleles if a.isdigit() and int(a) in target_set)
                        # Guard against subpopulations where every sample had missing genotypes at this site.
                        af = (alt_alleles / float(total_alleles)) if total_alleles > 0 else 0.0
                        row_dict[f"{db_name}_{pop}"] = round(af, 5)
                    records.append(row_dict)

    # Persist the full constituent allele-frequency matrix (retaining column schema even on empty VCFs).
    subpop_keys = [f"{db_name}_{p}" for p in sorted(pop_sample_indices.keys())]
    base_cols = ['CHROM', 'START', 'END', 'SVTYPE'] + subpop_keys
    df_all = pd.DataFrame(records, columns=base_cols) if not records else pd.DataFrame(records)
    combined_tsv = os.path.join(outdir, f"{db_name}_constituent_subpopulations_matrix.tsv")
    df_all.to_csv(combined_tsv, sep='\t', index=False)
    logging.info(f"Saved decomposed subpopulation matrix to {combined_tsv}")

    # Export individual per-subpopulation BED tracks (0-based BED coordinates, AF > 0 only).
    subpop_keys = [c for c in df_all.columns if c.startswith(f"{db_name}_")]
    manifest_rows = []
    for col in subpop_keys:
        pop_bed = os.path.join(outdir, f"{col}.bed")
        sub_df = df_all[['CHROM', 'START', 'END', 'SVTYPE', col]].copy()
        sub_df = sub_df[sub_df[col] > 0.0]
        sub_df.to_csv(pop_bed, sep='\t', header=False, index=False)
        manifest_rows.append({"subpopulation_name": col, "track_path": os.path.abspath(pop_bed)})
        logging.info(f"Exported constituent track {col}.bed ({len(sub_df)} polymorphic events)")

    # Write manifest TSV mapping each constituent population name to its absolute BED path.
    manifest_path = os.path.join(outdir, f"{db_name}_subpopulations_manifest.tsv")
    pd.DataFrame(manifest_rows, columns=["subpopulation_name", "track_path"]).to_csv(manifest_path, sep='\t', index=False)
    logging.info(f"Exported subpopulation manifest to {manifest_path}")


def decompose_by_info_tags(vcf_path, db_name, outdir):
    """
    Decomposes a VCF containing multi-population INFO tags (e.g. gnomAD-SV)
    into constituent subpopulation tracks.
    """
    # Ensure output directory exists before streaming INFO headers and variant records.
    os.makedirs(outdir, exist_ok=True)
    discovered_tags = {}
    # Exclude broad global aggregates and sex-stratified sub-tags so only fine-scale ancestry tracks remain.
    aggregate_blacklist = {'ALL', 'GLOBAL', 'TOTAL', 'POPMAX', 'AN', 'AC', 'HOM', 'HET', 'AF', 'MALE', 'FEMALE', 'XX', 'XY'}
    records = []

    with open_vcf_generic(vcf_path) as f:
        for line in f:
            if not line.strip():
                continue
            if line.startswith('##INFO='):
                # Discover subpopulation INFO keys, excluding aggregate and sex-stratified tags (e.g. AF_AFR_XX, AF_NFE_MALE).
                try:
                    info_id = line.split('ID=')[1].split(',')[0]
                    id_upper = info_id.upper()
                    if id_upper.startswith("AF_") or id_upper.startswith("POP_AF_") or id_upper.endswith("_AF"):
                        subpop = id_upper
                        for pref in ("POP_AF_", "AF_"):
                            if subpop.startswith(pref):
                                subpop = subpop[len(pref):]
                        if subpop.endswith("_AF"):
                            subpop = subpop[:-3]
                        # Reject composite tags containing any blacklisted aggregate or sex token.
                        subpop_tokens = [tok for tok in subpop.split('_') if tok]
                        if subpop and subpop not in aggregate_blacklist and not any(tok in aggregate_blacklist for tok in subpop_tokens):
                            discovered_tags[info_id] = f"{db_name}_{subpop}"
                except IndexError as _exc:
                    _cnv_log_suppressed("decompose_population_database.py:271", _exc)
                continue
            if line.startswith('#'):
                continue

            # Skip malformed variant rows missing the eight core VCF columns.
            parts = line.strip().split('\t')
            if len(parts) < 8:
                continue

            # Parse 0-based BED start, END, SVTYPE, and key=value INFO map for this variant.
            chrom = parts[0]
            pos_1based = int(parts[1])
            start = max(0, pos_1based - 1)  # 0-based half-open BED start
            alt_str = parts[4]
            info_str = parts[7]

            # Build a dictionary of all INFO key=value pairs while capturing END and SVTYPE.
            end = max(start + 1, pos_1based)
            svtype = "CNV"
            info_map = {}
            for item in info_str.split(';'):
                if '=' in item:
                    k, v = item.split('=', 1)
                    info_map[k] = v
                    if k == 'END':
                        try:
                            end = max(start + 1, int(v))
                        except ValueError as _exc:
                            _cnv_log_suppressed("decompose_population_database.py:295", _exc)
                    elif k == 'SVTYPE':
                        svtype = v.upper()

            # Split multi-allelic copy-number records into separate DEL and DUP allele-frequency rows.
            polarity_groups = _classify_alt_alleles(alt_str, svtype)
            if polarity_groups is None:
                # Preserve untyped <CNV> rows using the first scalar AF entry per subpopulation tag.
                row = {'CHROM': chrom, 'START': start, 'END': end, 'SVTYPE': svtype}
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
            else:
                # Sum Number=A per-allele frequencies within each DEL or DUP polarity bucket (clamped to <=1.0).
                for pol_type, target_idxs in polarity_groups.items():
                    row = {'CHROM': chrom, 'START': start, 'END': end, 'SVTYPE': pol_type}
                    for orig_key, col_name in discovered_tags.items():
                        val = 0.0
                        if orig_key in info_map:
                            raw_parts = info_map[orig_key].split(',')
                            if len(raw_parts) == 1:
                                # Single scalar AF tag applies directly to biallelic records.
                                try:
                                    val = float(raw_parts[0])
                                except (ValueError, TypeError):
                                    val = 0.0
                            else:
                                # Sum only the positive finite AF entries matching this polarity's ALT indices.
                                acc = 0.0
                                for a_idx in target_idxs:
                                    if 1 <= a_idx <= len(raw_parts):
                                        try:
                                            fv = float(raw_parts[a_idx - 1])
                                            if np.isfinite(fv) and fv > 0.0:
                                                acc += fv
                                        except (ValueError, TypeError):
                                            continue
                                val = min(1.0, acc)
                        row[col_name] = round(val, 5)
                    records.append(row)

    # Save the combined constituent matrix and individual polymorphic BED tracks + manifest.
    subpop_keys = list(discovered_tags.values())
    base_cols = ['CHROM', 'START', 'END', 'SVTYPE'] + subpop_keys
    df_all = pd.DataFrame(records, columns=base_cols) if not records else pd.DataFrame(records)
    combined_tsv = os.path.join(outdir, f"{db_name}_constituent_subpopulations_matrix.tsv")
    df_all.to_csv(combined_tsv, sep='\t', index=False)
    logging.info(f"Saved decomposed constituent matrix to {combined_tsv}")

    # Export one 0-based BED track per discovered subpopulation retaining strictly polymorphic (AF > 0) loci.
    manifest_rows = []
    for col in subpop_keys:
        pop_bed = os.path.join(outdir, f"{col}.bed")
        sub_df = df_all[['CHROM', 'START', 'END', 'SVTYPE', col]].copy()
        sub_df = sub_df[sub_df[col] > 0.0]
        sub_df.to_csv(pop_bed, sep='\t', header=False, index=False)
        manifest_rows.append({"subpopulation_name": col, "track_path": os.path.abspath(pop_bed)})
        logging.info(f"Exported constituent track {col}.bed ({len(sub_df)} polymorphic events)")

    # Write manifest TSV mapping each constituent population track to its absolute file path.
    manifest_path = os.path.join(outdir, f"{db_name}_subpopulations_manifest.tsv")
    pd.DataFrame(manifest_rows, columns=["subpopulation_name", "track_path"]).to_csv(manifest_path, sep='\t', index=False)
    logging.info(f"Exported subpopulation manifest to {manifest_path}")


def main():
    """Dispatch population database decomposition to genotype-based or INFO-tag mode."""
    args = parse_args()
    logging.info(f"Initiating decomposition for database '{args.db_name}' from {args.vcf}")

    # Prefer Mode A (per-sample genotypes) whenever a non-empty sample population manifest is supplied.
    if args.sample_metadata:
        sample_to_pop = load_sample_population_map(args.sample_metadata)
        if sample_to_pop:
            decompose_by_genotypes(args.vcf, args.db_name, sample_to_pop, args.output_dir)
            return

    # Otherwise fall back to Mode B (unpacking precomputed subpopulation INFO AF tags).
    decompose_by_info_tags(args.vcf, args.db_name, args.output_dir)


if __name__ == '__main__':
    __import__("sys").exit(_cnv_run_diag(main, "decompose_population_database.py"))