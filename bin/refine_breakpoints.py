#!/usr/bin/env python3

# =================================================================================================
# MODULE: Post-Consensus Nucleotide-Resolution Breakpoint Refinement Engine
# REPOSITORY: CNV-Caller-Combiner
# STAGE: Post-Consensus Refinement (Reconciliation of Depth Ensembles with Split-Read Assemblies)
# =================================================================================================
#
# SCIENTIFIC RATIONALE & BIOPHYSICAL FOUNDATION:
# -------------------------------------------------------------------------------------------------
# In targeted whole-exome sequencing (WES), read-depth CNV callers (CANOES, CLAMMS, XHMM, CNVkit,
# GATK-gCNV, ExomeDepth) infer copy number state transitions across discrete captured bait probes.
# Consequently, the reported start and end coordinates are fundamentally constrained by the
# outermost exon boundaries of the hybridization capture design. In reality, structural variant
# breakpoints occur predominantly in uncaptured flanking intronic, intergenic, or repetitive space.
#
# Conversely, split-read and local de novo assembly callers (e.g., SvABA, DRAGEN-SV) inspect
# soft-clipped reads, split-reads, and string-graph contig alignments to resolve structural variant
# breakends down to single-nucleotide resolution. However, assembly algorithms suffer from lower
# sensitivity in low-complexity regions and segmental duplications where depth callers excel.
#
# THIS ENGINE RECONCILES BOTH METHODOLOGIES:
# 1. Depth Consensus as the Anchor: Accepts the high-confidence multi-caller consensus call
#    (derived from SURVIVOR or Truvari geometric clustering).
# 2. Orthogonal SV Query: Searches a flanking intronic window (+/- 50 kb) for concordant,
#    base-pair accurate split-read or assembly breakends from SvABA or DRAGEN-SV.
# 3. Size-Aware Slack Constraints: For focal events (<10 kb), allows coordinate displacement
#    proportional to variant size to prevent focal exonic deletions from matching distant intronic SVs.
# 4. Mutational Mechanism Taxonomy (Carvalho & Lupski 2016): Classifies the underlying DNA repair
#    signature at the junction into NHEJ, MMBIR/FoSTeS, NAHR, or Complex Insertions based on
#    microhomology and non-templated nucleotide insertions.
# 5. Zero-Attrition Sensitivity Preservation: Calls without matching SV breakends are NOT discarded;
#    they are gracefully preserved with their original exon-bounded coordinates and marked IMPRECISE.
# =================================================================================================

import argparse
import gzip
import os
import re
import shutil
import subprocess
import sys


def parse_args():
    """
    Parses and sanitizes command-line arguments controlling breakpoint search tolerance,
    focal slack ratios, and mutational mechanism classification.
    """
    parser = argparse.ArgumentParser(
        description="Reconcile exon-bounded CNV consensus coordinates with nucleotide-resolution SV breakends."
    )
    parser.add_argument(
        "--consensus-vcf",
        required=True,
        help="Path to consensus multi-caller CNV VCF (SURVIVOR or Truvari merged).",
    )
    parser.add_argument(
        "--sv-vcf",
        required=True,
        help="Path to orthogonal structural variant VCF (SvABA *.svaba.sv.vcf.gz or DRAGEN-SV *.sv.vcf.gz).",
    )
    parser.add_argument(
        "--output-vcf",
        required=True,
        help="Destination path for the breakpoint-refined output VCF.",
    )
    parser.add_argument(
        "--summary",
        default=None,
        help="Optional destination path for detailed tabular refinement summary metrics.",
    )
    parser.add_argument(
        "--max-flank",
        type=int,
        default=50000,
        help="Maximum search window into uncaptured flanking intronic space (bp, default: 50,000).",
    )
    parser.add_argument(
        "--max-delta",
        type=int,
        default=25000,
        help="Maximum allowable total boundary displacement (|pos_delta| + |end_delta|) for macro CNVs (bp, default: 25,000).",
    )
    parser.add_argument(
        "--focal-threshold",
        type=int,
        default=10000,
        help="Variant length threshold below which a CNV is governed by focal slack constraints (bp, default: 10,000).",
    )
    parser.add_argument(
        "--min-focal-delta",
        type=int,
        default=1000,
        help="Minimum allowable coordinate displacement floor for ultra-focal single-exon CNVs (bp, default: 1,000).",
    )
    parser.add_argument(
        "--focal-slack-ratio",
        type=float,
        default=1.0,
        help="Multiplier on focal CNV length determining allowable coordinate displacement (default: 1.0).",
    )
    parser.add_argument(
        "--min-recip-overlap",
        type=float,
        default=0.20,
        help="Minimum reciprocal overlap required between consensus CNV and candidate SV for focal events (default: 0.20).",
    )
    parser.add_argument(
        "--allow-filtered-sv",
        action="store_true",
        help="Permit SV records with non-PASS filter tags (e.g., MaxDepth in high-coverage exome targets).",
    )
    parser.add_argument(
        "--engine",
        default=None,
        help="Orthogonal SV engine identifier ('SVABA' or 'DRAGEN_SV'). Automatically inferred if omitted.",
    )
    return parser.parse_args()


def open_vcf_read(filepath):
    """
    Transparently opens standard plaintext or gzip-compressed VCF streams with UTF-8 decoding.
    """
    if filepath.endswith(".gz"):
        return gzip.open(filepath, "rt", encoding="utf-8", errors="replace")
    return open(filepath, "r", encoding="utf-8", errors="replace")


def parse_info(info_str):
    """
    Deconstructs a VCF INFO string into an accessible key-value dictionary,
    gracefully preserving boolean presence flags as True.
    """
    info_dict = {}
    for item in info_str.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            info_dict[k] = v
        elif item:
            info_dict[item] = True
    return info_dict


def normalize_svtype(alt, info_dict, id_val=None):
    """
    Harmonizes heterogeneous structural variant type representations into canonical DEL or DUP states.

    Inspects ALT allele strings (<DEL>, <DUP>), INFO/SVTYPE fields, ID field tokens,
    and INFO/SVLEN sign conventions.
    """
    alt_upper = str(alt).upper()
    if "<DEL" in alt_upper or alt_upper == "DEL":
        return "DEL"
    if "<DUP" in alt_upper or alt_upper == "DUP":
        return "DUP"
    if "<INS" in alt_upper or alt_upper == "INS":
        return "INS"
    if "<INV" in alt_upper or alt_upper == "INV":
        return "INV"

    svtype = info_dict.get("SVTYPE", None)
    if svtype:
        s = str(svtype).upper()
        if "DEL" in s:
            return "DEL"
        if "DUP" in s:
            return "DUP"
        if "INS" in s:
            return "INS"
        if "INV" in s:
            return "INV"
        if s != "CNV":
            return s

    if id_val:
        id_upper = str(id_val).upper()
        if "LOSS" in id_upper or "DEL" in id_upper:
            return "DEL"
        if "GAIN" in id_upper or "DUP" in id_upper:
            return "DUP"

    # Evaluate signed SVLEN: negative values denote copy loss / deletion
    svlen = info_dict.get("SVLEN")
    if svlen is not None:
        try:
            val = int(svlen)
            if val < 0:
                return "DEL"
            elif val > 0:
                return "DUP"
        except (ValueError, TypeError):
            pass

    return "CNV"


def standardize_chrom(c):
    """
    Normalizes chromosome identifiers by stripping leading 'chr' prefixes,
    ensuring uniform dictionary indexing across UCSC and Ensembl conventions.
    """
    c_str = str(c).strip()
    return c_str[3:] if c_str.lower().startswith("chr") else c_str


def classify_mutational_mechanism(homlen=0, homseq="", inslen=0, insertion=""):
    """
    Classifies structural variant mutational mechanisms based on breakpoint junction microhomology
    and non-templated nucleotide insertions.

    BIOPHYSICAL & BIOINFORMATIC TAXONOMY:
    Based on landmark models of genomic rearrangement mechanisms (Carvalho & Lupski 2016;
    Hastings et al. 2009; Kloosterman et al. 2015):
      1. COMPLEX_INS: Non-templated insertion > 10 bp, indicative of complex multi-break
         chromothripsis or template switching with non-contiguous micro-insertions.
      2. NAHR_CANDIDATE: Microhomology >= 25 bp. Recombination mediated by extensive sequence
         homology between flanking Low-Copy Repeats (LCRs) or repetitive Alu/LINE elements.
      3. MMBIR_FOSTES: Microhomology 4-24 bp. Replication-based repair mechanism mediated by
         fork stalling and template switching or microhomology-mediated break-induced replication.
      4. NHEJ: 0-3 bp microhomology and <= 10 bp non-templated insertion. Canonical Non-Homologous
         End Joining, ligating double-strand breaks with minimal or zero sequence homology.
      5. UNKNOWN: Insufficient breakpoint sequence metrics reported by the assembly caller.

    Args:
        homlen (int): Length of junction microhomology sequence in base pairs.
        homseq (str): Nucleotide sequence of microhomology.
        inslen (int): Length of non-templated insertion at junction in base pairs.
        insertion (str): Nucleotide sequence of non-templated insertion.

    Returns:
        str: Mutational mechanism classification label.
    """
    try:
        homlen = int(homlen or 0)
    except (ValueError, TypeError):
        homlen = 0
    try:
        inslen = int(inslen or 0)
    except (ValueError, TypeError):
        inslen = 0

    if homseq and homlen == 0:
        homlen = len(homseq)
    if insertion and inslen == 0:
        inslen = len(insertion)

    # 1. Complex Rearrangements with large non-templated inserts
    if inslen > 10:
        return "COMPLEX_INS"

    # 2. Non-Allelic Homologous Recombination (NAHR) mediated by extended homology blocks
    if homlen >= 25:
        return "NAHR_CANDIDATE"

    # 3. Microhomology-Mediated Break-Induced Replication (MMBIR) / Fork Stalling (FoSTeS)
    if 4 <= homlen < 25:
        return "MMBIR_FOSTES"

    # 4. Canonical Non-Homologous End Joining (NHEJ) with blunt or minimal microhomology
    if 0 <= homlen <= 3:
        return "NHEJ"

    return "UNKNOWN"


def extract_sv_mechanisms_and_signatures(info):
    """
    Extracts microhomology, insertion sequence, and mutational mechanism metrics from VCF INFO fields.

    Parses standard SV attributes produced by SvABA (HOMSEQ, HOMLEN, INSERTION) and
    DRAGEN-SV (SVINSSEQ, INSLEN) to populate uniform biological annotations.
    """
    homseq_raw = info.get("HOMSEQ", "")
    homseq = "" if (homseq_raw is True or homseq_raw is None or str(homseq_raw) in (".", "None")) else str(homseq_raw)

    homlen_raw = info.get("HOMLEN", 0)
    try:
        homlen = int(homlen_raw)
    except (ValueError, TypeError):
        homlen = len(homseq) if homseq else 0
    if homlen == 0 and homseq:
        homlen = len(homseq)

    ins_raw = info.get("INSERTION", info.get("SVINSSEQ", ""))
    insertion = "" if (ins_raw is True or ins_raw is None or str(ins_raw) in (".", "None")) else str(ins_raw)

    inslen_raw = info.get("INSLEN", 0)
    try:
        inslen = int(inslen_raw)
    except (ValueError, TypeError):
        inslen = len(insertion) if insertion else 0
    if inslen == 0 and insertion:
        inslen = len(insertion)

    mech = classify_mutational_mechanism(homlen=homlen, homseq=homseq, inslen=inslen, insertion=insertion)
    return {
        "homseq": homseq,
        "homlen": homlen,
        "insertion": insertion,
        "inslen": inslen,
        "mech": mech,
    }


def load_sv_records(sv_vcf_path, allow_filtered_sv=False):
    """
    Pre-loads and spatially indexes orthogonal SV assembly records by chromosome.

    METHODOLOGICAL NOTE ON 'MaxDepth' FILTER:
    In targeted exome sequencing, DRAGEN-SV routinely flags true breakends overlapping
    captured exons with 'MaxDepth' because local coverage (>60x) exceeds 3x the whole-chromosome
    median (~0.1x across unsequenced introns). Therefore, 'MaxDepth' is an expected capture
    depth artifact rather than a true SV quality failure and is allowed by default.

    Returns:
        Dict[str, List[Dict]]: Spatial records dictionary indexed by standardized chromosome.
    """
    sv_records_by_chrom = {}
    with open_vcf_read(sv_vcf_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 8:
                continue
            chrom = parts[0]
            try:
                pos = int(parts[1])
            except ValueError:
                continue

            filt = parts[6]
            if not allow_filtered_sv:
                filt_tokens = set(filt.split(";"))
                allowed_filters = {"PASS", ".", "", "MaxDepth"}
                if not (filt_tokens & allowed_filters or "PASS" in filt):
                    continue

            info = parse_info(parts[7])
            c_std = standardize_chrom(chrom)

            # Resolve end coordinate: direct INFO/END or mate breakend notation (BND [chr:pos[)
            end_val = info.get("END")
            if end_val is not None:
                try:
                    end = int(end_val)
                except (ValueError, TypeError):
                    end = pos + 1
            else:
                m = re.search(r'[\[\]]([^:]+):(\d+)[\[\]]', parts[4])
                if m:
                    mate_c = standardize_chrom(m.group(1))
                    try:
                        mate_p = int(m.group(2))
                        if mate_c == c_std:
                            pos, end = min(pos, mate_p), max(pos, mate_p)
                        else:
                            end = pos + 1
                    except ValueError:
                        end = pos + 1
                else:
                    end = pos + 1

            if end < pos:
                pos, end = end, pos

            svtype = normalize_svtype(parts[4], info, id_val=parts[2])
            sig_dict = extract_sv_mechanisms_and_signatures(info)

            if c_std not in sv_records_by_chrom:
                sv_records_by_chrom[c_std] = []

            sv_records_by_chrom[c_std].append({
                "chrom": chrom,
                "pos": pos,
                "end": end,
                "svtype": svtype,
                "ref": parts[3],
                "alt": parts[4],
                "info": info,
                "homseq": sig_dict["homseq"],
                "homlen": sig_dict["homlen"],
                "insertion": sig_dict["insertion"],
                "inslen": sig_dict["inslen"],
                "mech": sig_dict["mech"],
                "raw_line": line,
            })
    return sv_records_by_chrom


def main():
    args = parse_args()

    if not os.path.exists(args.consensus_vcf):
        sys.exit(f"Critical error: Consensus VCF not located: {args.consensus_vcf}")
    if not os.path.exists(args.sv_vcf):
        sys.exit(f"Critical error: Orthogonal SV VCF not located: {args.sv_vcf}")

    # Determine SV algorithm provenance
    engine = args.engine
    if not engine:
        sv_lower = os.path.basename(args.sv_vcf).lower()
        if "dragen" in sv_lower:
            engine = "DRAGEN_SV"
        elif "svaba" in sv_lower:
            engine = "SVABA"
        else:
            engine = "ORTHOGONAL_SV"

    # Ingest and spatially index orthogonal SV breakends
    sv_by_chrom = load_sv_records(args.sv_vcf, allow_filtered_sv=args.allow_filtered_sv)

    # Initialize tracking flags for VCF header metadata injection
    has_precise_def = False
    has_imprecise_def = False
    has_sv_refined_def = False
    has_orig_pos_def = False
    has_orig_end_def = False
    has_slack_dist_def = False
    has_size_aware_delta_def = False
    has_recip_overlap_def = False
    has_size_sim_def = False
    has_homseq_def = False
    has_homlen_def = False
    has_insertion_def = False
    has_inslen_def = False
    has_mech_def = False

    temp_out_uncompressed = args.output_vcf.replace(".gz", "") + ".tmp"
    out_f = open(temp_out_uncompressed, "w", encoding="utf-8")

    # Metrics counters for comprehensive audit report
    total_cnvs = 0
    total_focal = 0
    total_macro = 0
    refined_cnvs = 0
    focal_refined = 0
    macro_refined = 0
    unrefined_cnvs = 0
    del_refined = 0
    dup_refined = 0
    mech_counts = {
        "NHEJ": 0,
        "MMBIR_FOSTES": 0,
        "NAHR_CANDIDATE": 0,
        "COMPLEX_INS": 0,
        "UNKNOWN": 0,
    }

    with open_vcf_read(args.consensus_vcf) as f:
        for line in f:
            if line.startswith("##"):
                # Track pre-existing header definitions to prevent duplicate tag errors
                if "##INFO=<ID=PRECISE," in line:
                    has_precise_def = True
                elif "##INFO=<ID=IMPRECISE," in line:
                    has_imprecise_def = True
                elif "##INFO=<ID=SV_REFINED," in line:
                    has_sv_refined_def = True
                elif "##INFO=<ID=ORIG_POS," in line:
                    has_orig_pos_def = True
                elif "##INFO=<ID=ORIG_END," in line:
                    has_orig_end_def = True
                elif "##INFO=<ID=SLACK_DIST," in line:
                    has_slack_dist_def = True
                elif "##INFO=<ID=SIZE_AWARE_DELTA," in line:
                    has_size_aware_delta_def = True
                elif "##INFO=<ID=REFINED_RECIP_OVERLAP," in line:
                    has_recip_overlap_def = True
                elif "##INFO=<ID=REFINED_SIZE_SIM," in line:
                    has_size_sim_def = True
                elif "##INFO=<ID=HOMSEQ," in line:
                    has_homseq_def = True
                elif "##INFO=<ID=HOMLEN," in line:
                    has_homlen_def = True
                elif "##INFO=<ID=INSERTION," in line:
                    has_insertion_def = True
                elif "##INFO=<ID=INSLEN," in line:
                    has_inslen_def = True
                elif "##INFO=<ID=MECH," in line:
                    has_mech_def = True
                out_f.write(line)
            elif line.startswith("#CHROM"):
                # Inject precise refinement metadata fields immediately before column header line
                if not has_precise_def:
                    out_f.write('##INFO=<ID=PRECISE,Number=0,Type=Flag,Description="Structural variant refined to single-nucleotide split-read/assembly precision">\n')
                if not has_imprecise_def:
                    out_f.write('##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Coordinates are approximate exon-bounded intervals from depth callers">\n')
                if not has_sv_refined_def:
                    out_f.write('##INFO=<ID=SV_REFINED,Number=1,Type=String,Description="Orthogonal SV assembly algorithm that refined the breakpoint">\n')
                if not has_orig_pos_def:
                    out_f.write('##INFO=<ID=ORIG_POS,Number=1,Type=Integer,Description="Original exon-bounded start coordinate from read-depth consensus (1-based)">\n')
                if not has_orig_end_def:
                    out_f.write('##INFO=<ID=ORIG_END,Number=1,Type=Integer,Description="Original exon-bounded end coordinate from read-depth consensus (1-based)">\n')
                if not has_slack_dist_def:
                    out_f.write('##INFO=<ID=SLACK_DIST,Number=1,Type=Integer,Description="Total boundary delta (|pos_delta| + |end_delta|) between depth and SV call (bp)">\n')
                if not has_size_aware_delta_def:
                    out_f.write('##INFO=<ID=SIZE_AWARE_DELTA,Number=1,Type=Integer,Description="Maximum allowable coordinate displacement calculated for variant size (bp)">\n')
                if not has_recip_overlap_def:
                    out_f.write('##INFO=<ID=REFINED_RECIP_OVERLAP,Number=1,Type=Float,Description="Reciprocal overlap fraction between consensus CNV and refining SV">\n')
                if not has_size_sim_def:
                    out_f.write('##INFO=<ID=REFINED_SIZE_SIM,Number=1,Type=Float,Description="Size similarity ratio between consensus CNV and refining SV">\n')
                if not has_homseq_def:
                    out_f.write('##INFO=<ID=HOMSEQ,Number=1,Type=String,Description="Microhomology nucleotide sequence at reconciled structural breakpoint">\n')
                if not has_homlen_def:
                    out_f.write('##INFO=<ID=HOMLEN,Number=1,Type=Integer,Description="Length of microhomology at structural breakpoint (bp)">\n')
                if not has_insertion_def:
                    out_f.write('##INFO=<ID=INSERTION,Number=1,Type=String,Description="Non-templated insertion sequence at structural breakpoint">\n')
                if not has_inslen_def:
                    out_f.write('##INFO=<ID=INSLEN,Number=1,Type=Integer,Description="Length of non-templated insertion at structural breakpoint (bp)">\n')
                if not has_mech_def:
                    out_f.write('##INFO=<ID=MECH,Number=1,Type=String,Description="Inferred mutational mechanism (NHEJ, MMBIR_FOSTES, NAHR_CANDIDATE, COMPLEX_INS, UNREFINED)">\n')
                out_f.write(line)
            else:
                total_cnvs += 1
                parts = line.strip().split("\t")
                if len(parts) < 8:
                    out_f.write(line)
                    continue

                chrom = parts[0]
                try:
                    c_pos = int(parts[1])
                except ValueError:
                    out_f.write(line)
                    continue

                info = parse_info(parts[7])
                if "END" in info:
                    try:
                        c_end = int(info["END"])
                    except (ValueError, TypeError):
                        c_end = c_pos + 1
                elif "SVLEN" in info:
                    try:
                        c_end = c_pos + abs(int(info["SVLEN"]))
                    except (ValueError, TypeError):
                        c_end = c_pos + 1
                else:
                    m = re.search(r'_(\d+)_(\d+)', parts[2])
                    if m:
                        try:
                            c_end = int(m.group(2))
                        except (ValueError, TypeError):
                            c_end = c_pos + 1
                    else:
                        c_end = c_pos + 1

                if c_end <= c_pos:
                    c_end = c_pos + 1
                info["END"] = str(c_end)

                c_len = c_end - c_pos + 1
                c_type = normalize_svtype(parts[4], info, id_val=parts[2])

                # -----------------------------------------------------------------
                # SIZE-AWARE SLACK DELTA FORMULATION (GIAB Zook 2020 / Truvari 2022)
                # -----------------------------------------------------------------
                # For focal events (<10 kb), allowable boundary delta is dynamically scaled:
                #   allowed_delta = min(max_delta, max(min_focal_delta, focal_slack_ratio * length))
                # For macro CNVs (>=10 kb), allowed_delta defaults to max_delta (25 kb).
                is_focal = (c_len < args.focal_threshold)
                if is_focal:
                    total_focal += 1
                    allowed_delta = min(
                        args.max_delta,
                        max(args.min_focal_delta, int(args.focal_slack_ratio * c_len))
                    )
                else:
                    total_macro += 1
                    allowed_delta = args.max_delta

                best_sv = None
                min_delta = float("inf")
                best_ro = 0.0
                best_size_sim = 0.0

                candidates = sv_by_chrom.get(standardize_chrom(chrom), [])
                for sv in candidates:
                    # Require biophysical type matching (DEL to DEL, DUP to DUP)
                    if c_type in ("DEL", "DUP") and sv["svtype"] != c_type:
                        continue

                    s_pos = sv["pos"]
                    s_end = sv["end"]
                    s_len = s_end - s_pos + 1

                    # Spatial flank gating: reject candidates outside search horizon
                    if s_pos > c_end + args.max_flank:
                        continue
                    if s_end < c_pos - args.max_flank:
                        continue

                    # Total coordinate displacement: sum of start and end boundary deltas
                    delta = abs(s_pos - c_pos) + abs(s_end - c_end)
                    if delta > allowed_delta:
                        continue

                    # Compute intersection and reciprocal metrics
                    overlap = max(0, min(c_end, s_end) - max(c_pos, s_pos) + 1)
                    ro = overlap / max(c_len, s_len) if max(c_len, s_len) > 0 else 0.0
                    size_sim = min(c_len, s_len) / max(c_len, s_len) if max(c_len, s_len) > 0 else 0.0

                    # For focal CNVs: require physical overlap and either >=20% RO or complete containment
                    if is_focal:
                        encapsulates = (s_pos <= c_pos and s_end >= c_end)
                        if overlap <= 0:
                            continue
                        if ro < args.min_recip_overlap and not encapsulates:
                            continue

                    # Greedily retain the candidate with minimal coordinate displacement
                    if delta < min_delta:
                        min_delta = delta
                        best_sv = sv
                        best_ro = ro
                        best_size_sim = size_sim

                # -----------------------------------------------------------------
                # RECONCILIATION & RECORD EMISSION
                # -----------------------------------------------------------------
                if best_sv is not None and min_delta <= allowed_delta:
                    refined_cnvs += 1
                    if is_focal:
                        focal_refined += 1
                    else:
                        macro_refined += 1

                    if c_type == "DEL":
                        del_refined += 1
                    elif c_type == "DUP":
                        dup_refined += 1

                    mech = best_sv["mech"]
                    mech_counts[mech] = mech_counts.get(mech, 0) + 1

                    # Update coordinates to base-pair exact assembly positions
                    new_pos = best_sv["pos"]
                    new_end = best_sv["end"]
                    parts[1] = str(new_pos)
                    info["END"] = str(new_end)
                    if "SVLEN" in info:
                        new_len = new_end - new_pos
                        info["SVLEN"] = str(-new_len if c_type == "DEL" else new_len)

                    # Preserve audit trail of original depth coordinates
                    info["ORIG_POS"] = str(c_pos)
                    info["ORIG_END"] = str(c_end)
                    info["PRECISE"] = True
                    info["SV_REFINED"] = engine
                    info["SLACK_DIST"] = str(int(min_delta))
                    info["SIZE_AWARE_DELTA"] = str(int(allowed_delta))
                    info["REFINED_RECIP_OVERLAP"] = f"{best_ro:.4f}"
                    info["REFINED_SIZE_SIM"] = f"{best_size_sim:.4f}"

                    # Annotate junction mutational signatures
                    if best_sv["homlen"] > 0 or best_sv["homseq"]:
                        info["HOMLEN"] = str(best_sv["homlen"])
                    if best_sv["homseq"]:
                        info["HOMSEQ"] = str(best_sv["homseq"])
                    if best_sv["inslen"] > 0 or best_sv["insertion"]:
                        info["INSLEN"] = str(best_sv["inslen"])
                    if best_sv["insertion"]:
                        info["INSERTION"] = str(best_sv["insertion"])
                    info["MECH"] = mech

                    if "IMPRECISE" in info:
                        del info["IMPRECISE"]

                    # Reconstruct INFO string
                    info_items = []
                    for k, v in info.items():
                        if v is True:
                            info_items.append(k)
                        else:
                            info_items.append(f"{k}={v}")
                    parts[7] = ";".join(info_items)
                    out_f.write("\t".join(parts) + "\n")
                else:
                    # ZERO ATTRITION: Preserve unrefined depth calls with IMPRECISE tag
                    unrefined_cnvs += 1
                    info["IMPRECISE"] = True
                    if "PRECISE" in info:
                        del info["PRECISE"]
                    info["SIZE_AWARE_DELTA"] = str(int(allowed_delta))
                    info["MECH"] = "UNREFINED"

                    info_items = []
                    for k, v in info.items():
                        if v is True:
                            info_items.append(k)
                        else:
                            info_items.append(f"{k}={v}")
                    parts[7] = ";".join(info_items)
                    out_f.write("\t".join(parts) + "\n")

    out_f.close()

    # -------------------------------------------------------------------------
    # STAGE 4: Block-Compression and Tabix Indexing
    # -------------------------------------------------------------------------
    if args.output_vcf.endswith(".gz"):
        sorted_tmp = f"{temp_out_uncompressed}.sorted"
        with open(temp_out_uncompressed, "r", encoding="utf-8") as f_in:
            lines = f_in.readlines()
        headers = [line for line in lines if line.startswith("#")]
        records = [line for line in lines if not line.startswith("#")]

        def sort_key(rec):
            parts = rec.split("\t", 3)
            chrom = parts[0]
            pos = int(parts[1]) if len(parts) > 1 and parts[1].isdigit() else 0
            return (chrom, pos)

        records.sort(key=sort_key)
        with open(sorted_tmp, "w", encoding="utf-8") as f_out:
            f_out.writelines(headers)
            f_out.writelines(records)

        has_bgzip = shutil.which("bgzip") is not None
        has_tabix = shutil.which("tabix") is not None
        if has_bgzip and has_tabix:
            with open(args.output_vcf, "wb") as f_out_gz:
                subprocess.run(["bgzip", "-c", sorted_tmp], stdout=f_out_gz, check=True)
            subprocess.run(["tabix", "-p", "vcf", "-f", args.output_vcf], check=True)
            if os.path.exists(sorted_tmp):
                os.remove(sorted_tmp)
            if os.path.exists(temp_out_uncompressed):
                os.remove(temp_out_uncompressed)
        else:
            try:
                import pysam
                pysam.tabix_compress(sorted_tmp, args.output_vcf, force=True)
                pysam.tabix_index(args.output_vcf, preset="vcf", force=True)
                if os.path.exists(sorted_tmp):
                    os.remove(sorted_tmp)
                if os.path.exists(temp_out_uncompressed):
                    os.remove(temp_out_uncompressed)
            except Exception:
                with open(sorted_tmp if os.path.exists(sorted_tmp) else temp_out_uncompressed, "rb") as f_in:
                    with gzip.open(args.output_vcf, "wb") as f_out:
                        shutil.copyfileobj(f_in, f_out)
                if os.path.exists(sorted_tmp):
                    os.remove(sorted_tmp)
                if os.path.exists(temp_out_uncompressed):
                    os.remove(temp_out_uncompressed)
    else:
        shutil.move(temp_out_uncompressed, args.output_vcf)

    # -------------------------------------------------------------------------
    # STAGE 5: Refinement Performance Audit Summary
    # -------------------------------------------------------------------------
    pct_refined = (refined_cnvs / total_cnvs * 100.0) if total_cnvs > 0 else 0.0
    pct_focal_refined = (focal_refined / total_focal * 100.0) if total_focal > 0 else 0.0
    pct_macro_refined = (macro_refined / total_macro * 100.0) if total_macro > 0 else 0.0

    summary_lines = [
        "==========================================================================",
        " POST-CONSENSUS BREAKPOINT REFINEMENT AUDIT REPORT",
        "==========================================================================",
        f"Orthogonal SV Engine:      {engine}",
        f"Total Input Consensus CNVs:{total_cnvs}",
        f"  - Focal (< {args.focal_threshold} bp):   {total_focal}",
        f"  - Macro (>= {args.focal_threshold} bp):  {total_macro}",
        f"Refined to Base-Pair Exact:{refined_cnvs} ({pct_refined:.2f}%)",
        f"  - Focal Refined:         {focal_refined} ({pct_focal_refined:.2f}%)",
        f"  - Macro Refined:         {macro_refined} ({pct_macro_refined:.2f}%)",
        f"  - Deletions Refined:     {del_refined}",
        f"  - Duplications Refined:  {dup_refined}",
        "Inferred Mutational Mechanisms at Reconciled Junctions:",
        f"  - Canonical NHEJ (0-3 bp microhomology):          {mech_counts.get('NHEJ', 0)}",
        f"  - MMBIR / FoSTeS (4-24 bp microhomology):         {mech_counts.get('MMBIR_FOSTES', 0)}",
        f"  - NAHR Candidate (>= 25 bp homologous blocks):    {mech_counts.get('NAHR_CANDIDATE', 0)}",
        f"  - Complex Insertions (> 10 bp non-templated):     {mech_counts.get('COMPLEX_INS', 0)}",
        f"  - Unknown / Untagged Assembly Breakends:          {mech_counts.get('UNKNOWN', 0)}",
        f"Unrefined Depth Calls (Preserved Exon-Bounds):      {unrefined_cnvs} ({100.0 - pct_refined:.2f}%)",
        "Clinical Sensitivity Retention:                     100.0% (Zero calls discarded)",
        "==========================================================================",
    ]
    summary_text = "\n".join(summary_lines)
    print(summary_text)

    if args.summary:
        with open(args.summary, "w") as f:
            f.write(summary_text + "\n")


if __name__ == "__main__":
    main()
