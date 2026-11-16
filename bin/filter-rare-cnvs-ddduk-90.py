#!/usr/bin/env python3

# =================================================================================================
# MODULE: Universal Multi-Population Allele Frequency Filtering & Rarity Gating Engine
# REPOSITORY: CNV-Caller-Combiner
# STAGE: Clinical Utility (Purifying Selection Gating & Technical Cohort Denoising)
# =================================================================================================
#
# SCIENTIFIC RATIONALE & POPULATION GENETICS FOUNDATION:
# -------------------------------------------------------------------------------------------------
# In medical genetics and rare disease diagnostics (e.g., Deciphering Developmental Disorders /
# DDD-UK, ClinGen, ACMG/AMP frameworks), population allele frequency serves as the most powerful
# orthogonal filter for isolating candidate pathogenic structural variants (Riggs et al., Genet Med
# 2020; Richards et al., Genet Med 2015). Highly penetrant, severe early-onset neurodevelopmental
# alterations are subject to strong purifying negative selection, restricting their true population
# frequency to ultra-rare tiers (typically AF <= 1% or cohort singletons).
#
# Conversely, common copy number polymorphisms (CNPs) with benign clinical impact frequently attain
# frequencies of 5% to 50%+ in healthy continental populations.
#
# THIS ENGINE OPERATES TWO COMPLEMENTARY GATING MECHANISMS:
# -------------------------------------------------------------------------------------------------
# 1. COHORT-INTERNAL ALLELE FREQUENCY (INTERNAL_AF <= 1% / 5%):
#    - Reciprocal Overlap Clustering (RO >= 50%): Groups geometrically concordant CNV calls across
#      all samples in the study cohort into distinct recurrence clusters.
#    - Platform & Batch Denoising: Unrelated samples sequenced on the same platform that exhibit
#      recurrent calls at identical coordinates represent either common benign polymorphisms OR
#      systematic capture hybridization artifacts (e.g. bait cross-hybridization in segmental
#      duplications, GC-wave hybridization anomalies). Gating at INTERNAL_AF <= 1% purges these
#      systematic errors without relying on external databases.
#
# 2. UNIVERSAL MULTI-POPULATION MAXIMUM ALLELE FREQUENCY (AF_POPMAX <= 1%):
#    - Subpopulation Stratification: Ingests reference catalogs (gnomAD-SV, 1000 Genomes, H3Africa)
#      and decomposes them into their discrete constituent ancestral subpopulations (e.g., AFR,
#      NFE, SAS, EAS, AMR, FIN, MID, ASJ, LWK, YRI).
#    - Transparent Driver Attribution: Rather than relying on a black-box global frequency, the
#      engine records the exact ancestral subpopulation driving variant exclusion (e.g.,
#      'gnomAD_AFR (AF=0.065 > 0.010)'), preventing ancestral population stratification biases.
#
# PRESERVED SENSITIVITY FOR CLINICAL DISCOVERY:
# - Variants passing both internal and external population thresholds advance to AnnotSV clinical
#   annotation and ACMG 5-tier classification as high-confidence rare candidate CNVs.
# =================================================================================================

import argparse
import os
import sys
import logging
import pandas as pd
import numpy as np

# Attempt high-performance C-accelerated Tabix ingestion via pysam
try:
    import pysam
except ImportError:
    pysam = None

logging.basicConfig(level=logging.INFO, format='%(asctime)s - [%(levelname)s] - %(message)s')


def parse_args():
    """
    Parses and sanitizes command-line arguments governing cohort size, allele frequency thresholds,
    and external reference population database tracks.
    """
    parser = argparse.ArgumentParser(
        description="Filter cohort CNVs by internal cohort AF and multi-population AF_POPMAX."
    )
    # Core input/output paths
    parser.add_argument('--input-tsv', required=True,
                        help="Path to flattened cohort variant TSV (CHROM, POS, END, SVTYPE, SAMPLE, GT).")
    parser.add_argument('--output-csv', required=True,
                        help="Path to write validated rare CNV CSV records (PASS_RARE).")
    parser.add_argument('--output-excluded-csv', default=None,
                        help="Optional path to write excluded common variants with exact exclusion drivers.")
    parser.add_argument('--output-regions', default=None,
                        help="Optional path to write rare CNV coordinate BED intervals.")
    parser.add_argument('--total-samples', type=int, required=True,
                        help="Total number of evaluated samples in the cohort (N_cohort).")
    parser.add_argument('--max-af', type=float, default=0.05,
                        help="Maximum allowable cohort-internal allele frequency (default: 0.05 / 5%%).")
    parser.add_argument('--max-pop-af', type=float, default=0.01,
                        help="Maximum allowable external population AF_POPMAX (default: 0.01 / 1%%).")

    # Dynamic subpopulation track options
    parser.add_argument('--pop-tracks', default=None,
                        help="Comma-separated NAME=PATH pairs for arbitrary reference tracks, "
                             "e.g. 'AFR=/path/afr.bed,NFE=/path/nfe.bed,SAS=/path/sas.bed'")
    parser.add_argument('--pop-tracks-manifest', default=None,
                        help="Two-column manifest file (subpopulation_name, track_path).")
    parser.add_argument('--pop-vcf', default=None,
                        help="Multi-population reference VCF (e.g. gnomAD-SV) containing subpopulation INFO fields.")
    parser.add_argument('--pop-vcfs', default=None,
                        help="Comma-separated DB=PATH pairs for reference VCFs (e.g. 'gnomAD=/data/gnomad.vcf.gz').")

    # Explicit ancestral subpopulation convenience flags
    parser.add_argument('--gnomad-afr', default=None, help="gnomAD African/African-American reference track.")
    parser.add_argument('--thousand-g-lwk', default=None, help="1000 Genomes LWK (Luhya in Webuye, Kenya) reference track.")
    parser.add_argument('--gnomad-nfe', default=None, help="gnomAD Non-Finnish European reference track.")
    parser.add_argument('--gnomad-sas', default=None, help="gnomAD South Asian reference track.")
    parser.add_argument('--gnomad-eas', default=None, help="gnomAD East Asian reference track.")
    parser.add_argument('--gnomad-amr', default=None, help="gnomAD Admixed American / Latino reference track.")
    parser.add_argument('--gnomad-fin', default=None, help="gnomAD Finnish European reference track.")
    parser.add_argument('--gnomad-mid', default=None, help="gnomAD Middle Eastern reference track.")
    parser.add_argument('--gnomad-asj', default=None, help="gnomAD Ashkenazi Jewish reference track.")

    # Legacy compatibility flag
    parser.add_argument('--annotsv-tsv', help="[Deprecated] Legacy parameter preserved for backward compatibility.")
    return parser.parse_args()


def assemble_population_paths(args):
    """
    Consolidates diverse CLI parameter tracks into a standardized subpopulation dictionary.

    Deconstructs aggregate datasets into explicitly namespaced ancestral cohorts
    (e.g., 'gnomAD_AFR', '1KGP_LWK', 'gnomAD_NFE') to ensure transparent attribution.
    """
    pop_dict = {}

    # 1. Namespaced convenience flags
    convenience_map = {
        "gnomAD_AFR": args.gnomad_afr,
        "1KGP_LWK": args.thousand_g_lwk,
        "gnomAD_NFE": args.gnomad_nfe,
        "gnomAD_SAS": args.gnomad_sas,
        "gnomAD_EAS": args.gnomad_eas,
        "gnomAD_AMR": args.gnomad_amr,
        "gnomAD_FIN": args.gnomad_fin,
        "gnomAD_MID": args.gnomad_mid,
        "gnomAD_ASJ": args.gnomad_asj,
    }
    for k, v in convenience_map.items():
        if v:
            pop_dict[k] = v

    # 2. Comma-delimited key-value definitions (NAME=PATH)
    if args.pop_tracks:
        for item in args.pop_tracks.split(','):
            if '=' in item:
                k, v = item.split('=', 1)
                k = k.strip().upper()
                v = v.strip()
                if k and v:
                    pop_dict[k] = v

    # 3. Two-column tabular manifest ingestion
    if args.pop_tracks_manifest and os.path.exists(args.pop_tracks_manifest):
        sep = '\t' if args.pop_tracks_manifest.endswith('.tsv') else ','
        try:
            m_df = pd.read_csv(args.pop_tracks_manifest, sep=sep)
            if not m_df.empty and len(m_df.columns) >= 2:
                col_name = m_df.columns[0]
                col_path = m_df.columns[1]
                for _, r in m_df.iterrows():
                    k = str(r[col_name]).strip()
                    v = str(r[col_path]).strip()
                    if k and v:
                        pop_dict[k] = v
        except Exception as e:
            logging.warning(f"Could not parse pop_tracks_manifest: {e}")

    return pop_dict


def load_population_tracks(path_dict):
    """
    Instantiates indexed Tabix handles or in-memory interval dataframes for external reference tracks.
    """
    track_objs = {}
    for pop_key, fpath in path_dict.items():
        if not fpath or not os.path.exists(fpath):
            continue
        loaded = False
        if pysam is not None:
            try:
                tb = pysam.TabixFile(fpath)
                track_objs[pop_key] = {"type": "tabix", "obj": tb}
                logging.info(f"Loaded Tabix index for subpopulation '{pop_key}' from {fpath}")
                loaded = True
            except Exception:
                pass
        if not loaded:
            try:
                df = pd.read_csv(fpath, sep='\t', comment='#', header=None)
                track_objs[pop_key] = {"type": "df", "obj": df}
                logging.info(f"Loaded in-memory interval table for subpopulation '{pop_key}' ({len(df)} records) from {fpath}")
            except Exception as e:
                logging.warning(f"Could not load subpopulation track '{pop_key}' ({fpath}): {e}")
    return track_objs


def query_single_track(track_info, chrom, start, end, svtype):
    """
    Queries an external subpopulation track to retrieve the maximum overlapping allele frequency.

    Requires at least 30% reciprocal or one-way overlap with matching biophysical variant state
    (DEL matching DEL, DUP matching DUP) to ensure biological equivalence.
    """
    if track_info is None:
        return 0.0

    chrom_clean = str(chrom).replace('chr', '')
    q_chrs = [chrom_clean, f"chr{chrom_clean}"]
    is_del = "DEL" in str(svtype).upper()
    is_dup = "DUP" in str(svtype).upper()
    cnv_len = max(1, int(end) - int(start))
    max_af = 0.0

    if track_info["type"] == "tabix":
        tb = track_info["obj"]
        for qc in q_chrs:
            try:
                for line in tb.fetch(qc, max(0, int(start) - 1), int(end)):
                    parts = line.strip().split('\t')
                    if len(parts) >= 3:
                        p_start = int(parts[1])
                        p_end = int(parts[2])
                        p_len = max(1, p_end - p_start)
                        ov_len = min(int(end), p_end) - max(int(start), p_start)
                        if ov_len > 0:
                            ro1 = ov_len / cnv_len
                            ro2 = ov_len / p_len
                            # Overlap threshold: >= 30% on either the query or target feature
                            if ro1 >= 0.30 or ro2 >= 0.30:
                                if len(parts) >= 4:
                                    t_str = parts[3].upper()
                                    if is_del and "DUP" in t_str:
                                        continue
                                    if is_dup and "DEL" in t_str:
                                        continue
                                for field in parts[3:]:
                                    try:
                                        val = float(field)
                                        if 0.0 <= val <= 1.0:
                                            if val > max_af:
                                                max_af = val
                                            break
                                    except ValueError:
                                        continue
                if max_af > 0.0:
                    break
            except (ValueError, KeyError):
                continue

    elif track_info["type"] == "df":
        df = track_info["obj"]
        sub = df[(df[0].astype(str).str.replace('chr', '') == chrom_clean) &
                 (df[1] < int(end)) & (df[2] > int(start))]
        for _, r in sub.iterrows():
            p_start, p_end = int(r[1]), int(r[2])
            p_len = max(1, p_end - p_start)
            ov_len = min(int(end), p_end) - max(int(start), p_start)
            if ov_len > 0 and ((ov_len / cnv_len) >= 0.30 or (ov_len / p_len) >= 0.30):
                try:
                    val = float(r.iloc[-1])
                    if 0.0 <= val <= 1.0 and val > max_af:
                        max_af = val
                except (ValueError, TypeError):
                    pass

    return round(max_af, 5)


def parse_pop_vcfs(args):
    """
    Parses multi-population reference VCF declarations into an accessible catalog dictionary.
    """
    vcf_dict = {}
    if getattr(args, 'pop_vcfs', None):
        for item in args.pop_vcfs.split(','):
            if '=' in item:
                k, v = item.split('=', 1)
                k = k.strip()
                v = v.strip()
                if k and v and os.path.exists(v):
                    vcf_dict[k] = v
    if getattr(args, 'pop_vcf', None) and os.path.exists(args.pop_vcf):
        db_label = "gnomAD"
        if "1kgp" in args.pop_vcf.lower() or "1000g" in args.pop_vcf.lower():
            db_label = "1KGP"
        vcf_dict.setdefault(db_label, args.pop_vcf)
    return vcf_dict


def query_multi_pop_vcf(pop_vcf_path, db_label, chrom, start, end, svtype):
    """
    Queries a multi-population reference VCF (e.g. gnomAD-SV) and extracts subpopulation-specific
    allele frequency attributes (e.g. AF_afr, AF_nfe, AF_sas, AF_eas, AF_amr).

    STRICT CONSTITUENT ISOLATION:
    Blacklists aggregate fields ('ALL', 'GLOBAL', 'TOTAL', 'POPMAX') to ensure every database
    is explicitly deconstructed into its distinct ancestral sub-cohorts.
    """
    res = {}
    if not pop_vcf_path or pysam is None or not os.path.exists(pop_vcf_path):
        return res

    chrom_clean = str(chrom).replace('chr', '')
    q_chrs = [chrom_clean, f"chr{chrom_clean}"]
    is_del = "DEL" in str(svtype).upper()
    is_dup = "DUP" in str(svtype).upper()
    cnv_len = max(1, int(end) - int(start))
    aggregate_blacklist = {'ALL', 'GLOBAL', 'TOTAL', 'POPMAX', 'MAX', 'AN', 'AC', 'HOM', 'HET', 'AF', 'MALE', 'FEMALE', 'XX', 'XY'}

    try:
        vf = pysam.VariantFile(pop_vcf_path)
        for qc in q_chrs:
            try:
                for rec in vf.fetch(qc, max(0, int(start) - 1), int(end)):
                    rec_len = max(1, rec.stop - rec.pos)
                    ov_len = min(int(end), rec.stop) - max(int(start), rec.pos)
                    if ov_len > 0 and ((ov_len / cnv_len) >= 0.30 or (ov_len / rec_len) >= 0.30):
                        v_type = str(rec.info.get('SVTYPE', '')).upper()
                        if is_del and "DUP" in v_type:
                            continue
                        if is_dup and "DEL" in v_type:
                            continue
                        for k, v in rec.info.items():
                            k_upper = k.upper()
                            subpop = None
                            if k_upper.startswith("AF_") or k_upper.startswith("POP_AF_"):
                                subpop = k_upper.replace("POP_AF_", "").replace("AF_", "")
                            elif k_upper.endswith("_AF"):
                                subpop = k_upper[:-3]
                            if subpop and subpop not in aggregate_blacklist:
                                full_key = f"{db_label}_{subpop}"
                                try:
                                    val = float(v[0] if isinstance(v, (tuple, list)) else v)
                                    if 0.0 <= val <= 1.0:
                                        if full_key not in res or val > res[full_key]:
                                            res[full_key] = round(val, 5)
                                except (ValueError, TypeError):
                                    continue
                if res:
                    break
            except (ValueError, KeyError):
                continue
    except Exception as e:
        logging.warning(f"Could not query reference VCF {pop_vcf_path}: {e}")

    return res


def main():
    args = parse_args()

    if args.total_samples <= 0:
        logging.error(f"Critical error: Invalid total_samples: {args.total_samples}. Must be >= 1.")
        sys.exit(1)

    # Maximum allowable observation count within cohort before triggering internal AF exclusion
    # Dynamic, cohort-size dependent internal frequency gating:
    # Small cohorts (N < 30): private singletons only (1 carrier) to prevent discretization dropouts
    # Intermediate cohorts (30 <= N < 100, e.g. N=63): carrier prevalence <= 5% (up to 3 carriers)
    # Large cohorts (N >= 100, e.g. N=505): stringent population rarity <= 1% (up to 5 carriers)
    if args.total_samples < 30:
        max_allowed_count = 1.0
    elif args.total_samples < 100:
        max_allowed_count = max(1.0, float(int(np.floor(0.05 * args.total_samples))))
    else:
        max_allowed_count = max(2.0, float(int(np.floor(args.max_af * args.total_samples))))

    effective_internal_af = max_allowed_count / (2.0 * args.total_samples)
    logging.info(
        f"Cohort-Size Dependent Parameters: N={args.total_samples} samples. "
        f"Max Allowed Carriers={int(max_allowed_count)} (Carrier Freq <= {max_allowed_count/args.total_samples*100:.2f}%). "
        f"Effective Diploid Internal AF Threshold={effective_internal_af*100:.3f}%. "
        f"Max Population AF={args.max_pop_af*100:.1f}%."
    )

    # Ingest external subpopulation reference databases
    pop_track_paths = assemble_population_paths(args)
    pop_tracks = load_population_tracks(pop_track_paths)
    pop_vcfs = parse_pop_vcfs(args)

    has_external_refs = bool(pop_tracks or pop_vcfs)
    if has_external_refs:
        logging.info(f"Active External Reference Tracks: {len(pop_tracks)} explicit tracks + {len(pop_vcfs)} multi-population VCFs.")
    else:
        logging.info("No external reference tracks supplied. Executing in strictly cohort-internal AF mode.")

    # -------------------------------------------------------------------------
    # STAGE 1: Flattened Cohort TSV Ingestion
    # -------------------------------------------------------------------------
    try:
        df = pd.read_csv(args.input_tsv, sep='\t', names=['CHROM', 'POS', 'END', 'SVTYPE', 'SAMPLE', 'GT'], keep_default_na=False)
        # Drop redundant column headers if present in file body
        if not df.empty and str(df.iloc[0]['POS']).lower() in ['pos', 'start', 'begin']:
            df = df.iloc[1:].reset_index(drop=True)
        if not df.empty:
            df['POS'] = pd.to_numeric(df['POS'], errors='coerce')
            df['END'] = pd.to_numeric(df['END'], errors='coerce')
            df = df.dropna(subset=['POS', 'END'])
            df['POS'] = df['POS'].astype(int)
            df['END'] = df['END'].astype(int)
    except Exception as e:
        logging.error(f"Failed to ingest input cohort TSV: {e}")
        sys.exit(1)

    if df.empty:
        logging.warning("Input variant matrix is empty. Emitting empty schema template.")
        empty_cols = ['CHROM', 'POS', 'END', 'SVTYPE', 'SAMPLE', 'GT', 'COUNT', 'INTERNAL_CARRIER_FREQ', 'INTERNAL_ALLELE_FREQ', 'INTERNAL_AF', 'AF_POPMAX', 'POPMAX_SUBPOPULATION', 'EXCLUDING_SUBPOPULATIONS', 'POPMAX_EXCLUSION_DRIVER', 'FILTER_STATUS']
        pd.DataFrame(columns=empty_cols).to_csv(args.output_csv, index=False)
        if args.output_excluded_csv:
            pd.DataFrame(columns=empty_cols).to_csv(args.output_excluded_csv, index=False)
        if args.output_regions:
            open(args.output_regions, 'w').close()
        sys.exit(0)

    # -------------------------------------------------------------------------
    # STAGE 2: Cohort-Wide Reciprocal Overlap Clustering (RO >= 50%)
    # -------------------------------------------------------------------------
    # Clusters variants across distinct patients to compute true sample-level recurrence:
    # Requires matching CHROM, matching SVTYPE, and bilateral reciprocal overlap >= 50%.
    logging.info("Clustering overlapping cohort CNVs using bilateral reciprocal overlap (RO >= 50%)...")
    df['CLUSTER_ID'] = -1
    cluster_counter = 0

    df_sorted = df.sort_values(by=['CHROM', 'SVTYPE', 'POS'])
    groups = df_sorted.groupby(['CHROM', 'SVTYPE'])
    for (chrom, svtype), group_df in groups:
        indices = group_df.index.tolist()
        intervals = group_df[['POS', 'END', 'SAMPLE']].values.tolist()

        for i in range(len(intervals)):
            idx_i = indices[i]
            if df.loc[idx_i, 'CLUSTER_ID'] != -1:
                continue

            current_cluster = cluster_counter
            cluster_counter += 1
            df.loc[idx_i, 'CLUSTER_ID'] = current_cluster

            pos_i, end_i, sample_i = intervals[i]
            len_i = end_i - pos_i
            if len_i <= 0:
                continue

            for j in range(i + 1, len(intervals)):
                pos_j, end_j, sample_j = intervals[j]
                if pos_j >= end_i:
                    break
                idx_j = indices[j]
                if df.loc[idx_j, 'CLUSTER_ID'] != -1:
                    continue

                len_j = end_j - pos_j
                if len_j <= 0:
                    continue

                overlap_len = min(end_i, end_j) - max(pos_i, pos_j)
                if overlap_len > 0:
                    rec_i = overlap_len / len_i
                    rec_j = overlap_len / len_j
                    if rec_i >= 0.50 and rec_j >= 0.50:
                        df.loc[idx_j, 'CLUSTER_ID'] = current_cluster

    # -------------------------------------------------------------------------
    # STAGE 3: Cohort-Internal Allele Frequency and Carrier Prevalence Computation
    # -------------------------------------------------------------------------
    # Count unique samples per cluster: COUNT = len(unique(SAMPLE_ID))
    # Distinguish strictly between Carrier Frequency (k / N) and Diploid Allele Frequency (k / 2N)
    cluster_sample_counts = df.groupby('CLUSTER_ID')['SAMPLE'].nunique().reset_index(name='COUNT')
    cluster_sample_counts['INTERNAL_CARRIER_FREQ'] = round(cluster_sample_counts['COUNT'] / args.total_samples, 5)
    cluster_sample_counts['INTERNAL_ALLELE_FREQ'] = round(cluster_sample_counts['COUNT'] / (2.0 * args.total_samples), 5)
    # Maintain INTERNAL_AF for backward compatibility (set to Carrier Frequency k / N)
    cluster_sample_counts['INTERNAL_AF'] = cluster_sample_counts['INTERNAL_CARRIER_FREQ']
    df = pd.merge(df, cluster_sample_counts, on='CLUSTER_ID')

    # -------------------------------------------------------------------------
    # STAGE 4: Multi-Subpopulation Reference Evaluation per Cluster
    # -------------------------------------------------------------------------
    cluster_coords = df.groupby('CLUSTER_ID').agg({
        'CHROM': 'first',
        'POS': 'min',
        'END': 'max',
        'SVTYPE': 'first',
        'INTERNAL_AF': 'first',
        'COUNT': 'first'
    }).reset_index()

    logging.info(f"Evaluating {len(cluster_coords)} unique CNV clusters against reference population catalogs...")

    all_subpops_discovered = set(pop_tracks.keys())
    cluster_subpop_data = []

    for _, row in cluster_coords.iterrows():
        cid = row['CLUSTER_ID']
        c_chrom = row['CHROM']
        c_pos = row['POS']
        c_end = row['END']
        c_type = row['SVTYPE']
        int_af = row['INTERNAL_AF']
        c_cnt = row['COUNT']

        subpop_scores = {}

        # 1. Query individual subpopulation tracks
        for pop_name, track_info in pop_tracks.items():
            af_val = query_single_track(track_info, c_chrom, c_pos, c_end, c_type)
            subpop_scores[pop_name] = af_val

        # 2. Query multi-population VCFs
        for db_name, vcf_path in pop_vcfs.items():
            vcf_scores = query_multi_pop_vcf(vcf_path, db_name, c_chrom, c_pos, c_end, c_type)
            for v_pop, v_af in vcf_scores.items():
                if v_pop not in subpop_scores or v_af > subpop_scores[v_pop]:
                    subpop_scores[v_pop] = v_af
                all_subpops_discovered.add(v_pop)

        # Identify all external reference subpopulations exceeding max_pop_af threshold
        exceeding_subpops = [
            (pop, af) for pop, af in subpop_scores.items() if af > args.max_pop_af
        ]
        # Rank descending so the primary ancestral exclusion driver is prominent
        exceeding_subpops.sort(key=lambda x: x[1], reverse=True)

        # Calculate AF_POPMAX across all queryable ancestral cohorts
        if subpop_scores:
            popmax_af = max(subpop_scores.values())
            top_pops = [p for p, af in subpop_scores.items() if abs(af - popmax_af) < 1e-9]
            top_pop_name = "; ".join(top_pops)
        else:
            top_pop_name = "NONE"
            popmax_af = 0.0

        # Assess pass/fail compliance against internal and external gates
        internal_pass = (c_cnt <= max_allowed_count)
        external_pass = (len(exceeding_subpops) == 0)

        drivers = []
        excluding_subpops_list = []

        if not internal_pass:
            drivers.append(f"INTERNAL_COHORT (AF={int_af:.4f} > {args.max_af:.4f})")
            excluding_subpops_list.append("INTERNAL_COHORT")

        if not external_pass:
            for p, p_af in exceeding_subpops:
                drivers.append(f"{p} (AF={p_af:.4f} > {args.max_pop_af:.4f})")
                excluding_subpops_list.append(p)

        # Synthesize final status and audit trail
        if not internal_pass and not external_pass:
            status = "EXCLUDED_INTERNAL_AND_POPMAX"
            driver = "; ".join(drivers)
            excluding_pops_str = "; ".join(excluding_subpops_list)
        elif not external_pass:
            status = "EXCLUDED_POPMAX"
            driver = "; ".join(drivers)
            excluding_pops_str = "; ".join([p for p, _ in exceeding_subpops])
        elif not internal_pass:
            status = "EXCLUDED_INTERNAL_AF"
            driver = "; ".join(drivers)
            excluding_pops_str = "INTERNAL_COHORT"
        else:
            status = "PASS_RARE"
            excluding_pops_str = "NONE"
            if subpop_scores and popmax_af > 0.0:
                driver = f"PASS (Max in {top_pop_name}: {popmax_af:.4f} <= {args.max_pop_af:.4f})"
            else:
                driver = "PASS (Novel / Zero Overlap in Reference Catalogs)"

        entry = {
            'CLUSTER_ID': cid,
            'AF_POPMAX': popmax_af,
            'POPMAX_SUBPOPULATION': top_pop_name,
            'EXCLUDING_SUBPOPULATIONS': excluding_pops_str,
            'POPMAX_EXCLUSION_DRIVER': driver,
            'FILTER_STATUS': status
        }
        for p, score in subpop_scores.items():
            entry[f"AF_{p}"] = score

        cluster_subpop_data.append(entry)

    pop_df = pd.DataFrame(cluster_subpop_data)
    for p in all_subpops_discovered:
        col = f"AF_{p}"
        if col not in pop_df.columns:
            pop_df[col] = 0.0
        else:
            pop_df[col] = pop_df[col].fillna(0.0)

    # Map cluster frequency metrics back to individual patient variant records
    df = pd.merge(df, pop_df, on='CLUSTER_ID')

    # -------------------------------------------------------------------------
    # STAGE 5: Output Generation (Passed Rare CNVs vs Excluded Polymorphisms)
    # -------------------------------------------------------------------------
    passed_df = df[df['FILTER_STATUS'] == 'PASS_RARE'].copy()
    excluded_df = df[df['FILTER_STATUS'] != 'PASS_RARE'].copy()

    logging.info(f"Allele Frequency Triage Audit:")
    logging.info(f"  - Total Evaluated Variant Records: {len(df)}")
    logging.info(f"  - Passed Rare Candidate CNVs:     {len(passed_df)} ({len(passed_df)/max(1,len(df))*100:.1f}%)")
    logging.info(f"  - Excluded Common Polymorphisms:   {len(excluded_df)} ({len(excluded_df)/max(1,len(df))*100:.1f}%)")

    # Export passed rare variants
    passed_df.to_csv(args.output_csv, index=False)
    logging.info(f"Recorded passed rare variants in {args.output_csv}")

    # Export excluded variants with explicit exclusion drivers
    if args.output_excluded_csv:
        excluded_df.to_csv(args.output_excluded_csv, index=False)
        logging.info(f"Recorded excluded polymorphisms in {args.output_excluded_csv}")

    # Export coordinate BED regions of rare variants for downstream slicing or tabix extraction
    if args.output_regions:
        regions_df = passed_df[['CHROM', 'POS', 'END']].drop_duplicates()
        regions_df.to_csv(args.output_regions, sep='\t', header=False, index=False)
        logging.info(f"Recorded unique rare interval coordinates in {args.output_regions}")


if __name__ == '__main__':
    main()
