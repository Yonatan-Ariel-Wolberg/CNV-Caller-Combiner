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
"""Post-consensus nucleotide-resolution breakpoint refinement engine.

Reconciles exon-bounded multi-caller read-depth consensus CNVs against orthogonal
split-read and local de novo assembly breakends (SvABA or DRAGEN-SV) using
size-adaptive focal/macro displacement bounds, classifies junction mutational
mechanisms (NHEJ, MMBIR/FoSTeS, NAHR, Complex Insertions), and strictly preserves
the zero-attrition conservation invariant (PRECISE + IMPRECISE = Total Input).
"""

import argparse
import gzip
import os
import re
import shutil
import subprocess
import sys


# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
except Exception:
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        """Log suppressed exception details to stderr when CNV_DEBUG is enabled."""
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        """Fallback entrypoint wrapper invoking fn directly when diagnostics are unavailable."""
        return fn() or 0
# ---------------------------------------------------------------------------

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
        help="Minimum reciprocal overlap required between consensus CNV and candidate SV for both focal and macro events (default: 0.20).",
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
    gracefully preserving boolean presence flags as True and skipping empty '.' tokens.
    """
    info_dict = {}
    if not info_str or info_str.strip() == ".":
        return info_dict
    for item in info_str.split(";"):
        item = item.strip()
        if not item or item == ".":
            continue
        if "=" in item:
            k, v = item.split("=", 1)
            info_dict[k] = v
        else:
            info_dict[item] = True
    return info_dict


def normalize_svtype(alt, info_dict, id_val=None):
    """
    Harmonizes heterogeneous structural variant type representations into canonical DEL or DUP states.

    Inspects ALT allele strings (<DEL>, <DUP>), INFO/SVTYPE fields, ID field tokens,
    and INFO/SVLEN sign conventions. Multi-allelic ALT lists (e.g. '<DEL>,<DUP>') defer
    to explicit INFO/SVTYPE rather than defaulting to the first symbolic allele.
    """
    # -------------------------------------------------------------------------
    # Step 1: Inspect symbolic ALT alleles (<DEL>, <DUP>, <INS>, <INV>).
    # Collect all distinct types across comma-separated multi-allelic records:
    # if a record carries both <DEL> and <DUP> on the same line, we do NOT
    # blindly grab the first allele; instead we fall through to explicit
    # INFO/SVTYPE or signed INFO/SVLEN so polarity is never misassigned.
    # -------------------------------------------------------------------------
    alt_types = set()
    for raw_tok in str(alt or "").split(","):
        tok = raw_tok.strip().upper()
        if not tok:
            continue
        if "<DEL" in tok or tok == "DEL":
            alt_types.add("DEL")
        elif "<DUP" in tok or tok == "DUP":
            alt_types.add("DUP")
        elif "<INS" in tok or tok == "INS":
            alt_types.add("INS")
        elif "<INV" in tok or tok == "INV":
            alt_types.add("INV")

    if len(alt_types) == 1:
        return next(iter(alt_types))

    # -------------------------------------------------------------------------
    # Step 2: Check explicit INFO/SVTYPE tag (handling LOSS/GAIN synonyms).
    # -------------------------------------------------------------------------
    svtype = info_dict.get("SVTYPE", None) if info_dict else None
    if svtype:
        s = str(svtype).upper()
        if "DEL" in s or "LOSS" in s:
            return "DEL"
        if "DUP" in s or "GAIN" in s:
            return "DUP"
        if "INS" in s:
            return "INS"
        if "INV" in s:
            return "INV"
        if s != "CNV":
            return s

    # -------------------------------------------------------------------------
    # Step 3: Check VCF ID tokens (e.g. DRAGEN:LOSS:... or SURVIVOR IDs),
    # then fall back to the algebraic sign of INFO/SVLEN (negative = DEL).
    # -------------------------------------------------------------------------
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
        except (ValueError, TypeError) as _exc:
            _cnv_log_suppressed("refine_breakpoints.py:207", _exc)

    return "CNV"


def standardize_chrom(c):
    """
    Normalizes chromosome identifiers by stripping leading 'chr' prefixes,
    ensuring uniform dictionary indexing across UCSC and Ensembl conventions.
    """
    c_str = str(c).strip()
    return c_str[3:] if c_str.lower().startswith("chr") else c_str


def classify_mutational_mechanism(homlen=None, homseq="", inslen=None, insertion=""):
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
        homlen (int|None): Length of junction microhomology sequence in base pairs (None if unreported).
        homseq (str): Nucleotide sequence of microhomology.
        inslen (int|None): Length of non-templated insertion at junction in base pairs (None if unreported).
        insertion (str): Nucleotide sequence of non-templated insertion.

    Returns:
        str: Mutational mechanism classification label.
    """
    # -------------------------------------------------------------------------
    # Guard against missing junction tags: if the SV caller emitted neither a
    # homology metric nor an insertion metric, return 'UNKNOWN' rather than
    # silently defaulting 0 bp microhomology into a false NHEJ classification.
    # -------------------------------------------------------------------------
    has_hom = (homlen is not None) or bool(homseq)
    has_ins = (inslen is not None) or bool(insertion)
    if not has_hom and not has_ins:
        return "UNKNOWN"

    # Parse integer homology length, deriving length from raw HOMSEQ whenever
    # HOMLEN was omitted or recorded as 0 alongside a non-empty nucleotide motif.
    parsed_homlen = None
    if homlen is not None:
        try:
            parsed_homlen = int(homlen)
        except (ValueError, TypeError):
            parsed_homlen = None
    if homseq and (parsed_homlen is None or parsed_homlen == 0):
        parsed_homlen = len(homseq)

    # Parse non-templated junction insertion length symmetrically from INSLEN / INSERTION.
    parsed_inslen = None
    if inslen is not None:
        try:
            parsed_inslen = int(inslen)
        except (ValueError, TypeError):
            parsed_inslen = None
    if insertion and (parsed_inslen is None or parsed_inslen == 0):
        parsed_inslen = len(insertion)

    if parsed_homlen is None and parsed_inslen is None:
        return "UNKNOWN"

    h_val = parsed_homlen if parsed_homlen is not None else 0
    i_val = parsed_inslen if parsed_inslen is not None else 0

    # Mutational mechanism hierarchy (Carvalho & Lupski, Nat Rev Genet 2016):
    # 1. Complex Rearrangements with large (> 10 bp) non-templated junction inserts
    if i_val > 10:
        return "COMPLEX_INS"

    # 2. Non-Allelic Homologous Recombination (NAHR) mediated by >= 25 bp homology blocks
    if h_val >= 25:
        return "NAHR_CANDIDATE"

    # 3. Microhomology-Mediated Break-Induced Replication (MMBIR) / FoSTeS (4-24 bp)
    if 4 <= h_val < 25:
        return "MMBIR_FOSTES"

    # 4. Canonical Non-Homologous End Joining (NHEJ) with blunt or 0-3 bp microhomology
    if 0 <= h_val <= 3:
        return "NHEJ"

    return "UNKNOWN"


def extract_sv_mechanisms_and_signatures(info):
    """
    Extracts microhomology, insertion sequence, and mutational mechanism metrics from VCF INFO fields.

    Parses standard SV attributes produced by SvABA (HOMSEQ, HOMLEN, INSERTION) and
    DRAGEN-SV (SVINSSEQ, INSLEN, SVINSLEN) to populate uniform biological annotations.
    Returns mech='UNKNOWN' when no junction homology/insertion tags are reported.
    """
    # Extract microhomology nucleotide motif (HOMSEQ) while filtering VCF missing markers ('.').
    homseq_raw = info.get("HOMSEQ", "")
    homseq = "" if (homseq_raw is True or homseq_raw is None or str(homseq_raw) in (".", "None")) else str(homseq_raw)

    # Parse scalar or comma-delimited microhomology length (HOMLEN); if omitted or zero
    # alongside a valid HOMSEQ motif, infer length directly from len(homseq).
    homlen_opt = None
    if "HOMLEN" in info and info["HOMLEN"] not in (True, None, ".", "None", ""):
        try:
            homlen_opt = int(str(info["HOMLEN"]).split(",")[0].strip())
        except (ValueError, TypeError):
            homlen_opt = None
    if (homlen_opt is None or homlen_opt == 0) and homseq:
        homlen_opt = len(homseq)

    # Unify SvABA (INSERTION / INSLEN) and DRAGEN-SV (SVINSSEQ / SVINSLEN) non-templated
    # insertion annotations into a single canonical length and sequence representation.
    ins_raw = info.get("INSERTION", info.get("SVINSSEQ", ""))
    insertion = "" if (ins_raw is True or ins_raw is None or str(ins_raw) in (".", "None")) else str(ins_raw)

    inslen_opt = None
    for ins_key in ("INSLEN", "SVINSLEN"):
        if ins_key in info and info[ins_key] not in (True, None, ".", "None", ""):
            try:
                inslen_opt = int(str(info[ins_key]).split(",")[0].strip())
                break
            except (ValueError, TypeError):
                pass
    if (inslen_opt is None or inslen_opt == 0) and insertion:
        inslen_opt = len(insertion)

    # Delegate junction taxonomy to Carvalho & Lupski (2016) mutational mechanism rules.
    mech = classify_mutational_mechanism(
        homlen=homlen_opt,
        homseq=homseq,
        inslen=inslen_opt,
        insertion=insertion,
    )
    return {
        "homseq": homseq,
        "homlen": homlen_opt if homlen_opt is not None else 0,
        "has_homlen": homlen_opt is not None,
        "insertion": insertion,
        "inslen": inslen_opt if inslen_opt is not None else 0,
        "has_inslen": inslen_opt is not None,
        "mech": mech,
    }


def load_sv_records(sv_vcf_path, allow_filtered_sv=False):
    """
    Pre-loads and spatially indexes orthogonal SV assembly records by chromosome.

    METHODOLOGICAL NOTE ON 'MaxDepth' FILTER:
    In targeted exome sequencing, DRAGEN-SV routinely flags true breakends overlapping
    captured exons with 'MaxDepth' because local coverage (>60x) exceeds 3x the whole-chromosome
    median (~0.1x across unsequenced introns). Therefore, 'MaxDepth' is an expected capture
    depth artifact rather than a true SV quality failure and is allowed ONLY when no other
    failure filter tokens are present (strict subset check).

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

            # -----------------------------------------------------------------
            # Filter Gate 1: Reject failed SV records while permitting MaxDepth.
            # In exome sequencing, whole-chromosome median depth is ~0.1x across
            # uncaptured introns, so captured exons (> 60x) routinely trigger
            # DRAGEN-SV's MaxDepth filter even on genuine assembly breakends.
            # Using a strict subset check ensures MaxDepth passes ONLY when no
            # real quality-failure tag (e.g. LowQual, Ploidy) co-occurs.
            # -----------------------------------------------------------------
            filt = parts[6]
            if not allow_filtered_sv:
                filt_tokens = {t.strip() for t in filt.split(";") if t.strip()}
                allowed_filters = {"PASS", ".", "MaxDepth"}
                if not filt_tokens or not filt_tokens.issubset(allowed_filters):
                    continue

            info = parse_info(parts[7])
            # Filter Gate 2: Reject IMPRECISE SVs (read-pair-only calls without
            # split-read or assembled contig support) so a depth CNV is never
            # falsely promoted to single-nucleotide PRECISE status.
            if "IMPRECISE" in info:
                continue

            c_std = standardize_chrom(chrom)
            ref_allele = parts[3].strip()
            alt_allele = parts[4].strip()
            first_alt = alt_allele.split(",")[0].strip()

            # -----------------------------------------------------------------
            # Coordinate & BND Orientation Decoding:
            # Resolve the candidate SV end coordinate across four VCF encodings:
            #   1. Explicit INFO/END (standard symbolic <DEL>/<DUP> records);
            #   2. VCF 4.2 breakend (BND) mate notation emitted by SvABA
            #      (e.g. A[chr1:12345[ or ]chr1:12345]A) — we decode both the
            #      intrachromosomal span [min(pos, mate), max(pos, mate)] and
            #      the exact biophysical polarity (DEL vs DUP vs INV) from
            #      bracket orientation, while dropping interchromosomal mates;
            #   3. Sequence-resolved explicit REF alleles (e.g. Manta/DRAGEN-SV
            #      focal deletions with full deleted nucleotide sequence in REF);
            #   4. Fallback to POS + |SVLEN| when END was omitted.
            # -----------------------------------------------------------------
            bnd_inferred_type = None
            end = None
            end_val = info.get("END")
            if end_val is not None:
                try:
                    end = int(end_val)
                except (ValueError, TypeError):
                    end = None

            if end is None or end <= pos:
                m = re.search(r'([\[\]])([^:\[\]]+):(\d+)([\[\]])', alt_allele)
                if m:
                    b1, mate_c_raw, mate_p_raw, b2 = m.group(1), m.group(2), m.group(3), m.group(4)
                    mate_c = standardize_chrom(mate_c_raw)
                    try:
                        mate_p = int(mate_p_raw)
                        if mate_c == c_std:
                            raw_pos = pos
                            alt_s = alt_allele
                            # VCF 4.2 intrachromosomal BND orientation decoding (SvABA):
                            #   t[p[ with raw_pos < mate_p OR ]p]t with raw_pos > mate_p -> DEL
                            #   ]p]t with raw_pos < mate_p OR t[p[ with raw_pos > mate_p -> DUP
                            #   t]p] or [p[t -> INV (head-to-head or tail-to-tail inversion)
                            if b1 == '[' and b2 == '[' and not alt_s.startswith('['):
                                bnd_inferred_type = "DEL" if raw_pos < mate_p else "DUP"
                            elif b1 == ']' and b2 == ']' and alt_s.startswith(']'):
                                bnd_inferred_type = "DUP" if raw_pos < mate_p else "DEL"
                            else:
                                bnd_inferred_type = "INV"
                            pos, end = min(raw_pos, mate_p), max(raw_pos, mate_p)
                        else:
                            # Interchromosomal translocation cannot refine an intrachromosomal CNV
                            continue
                    except ValueError:
                        continue
                else:
                    # Sequence-resolved focal SV (e.g. DRAGEN-SV / Manta explicit REF deletion without INFO/END)
                    is_symbolic = first_alt.startswith("<") or first_alt in (".", "*")
                    if not is_symbolic and len(ref_allele) > 1:
                        end = pos + len(ref_allele) - 1
                    elif "SVLEN" in info:
                        try:
                            svlen_num = abs(int(float(str(info["SVLEN"]).split(",")[0].strip())))
                            if svlen_num > 0:
                                end = pos + svlen_num
                        except (ValueError, TypeError):
                            end = None

            # Reject degenerate or inverted intervals (end <= pos)
            if end is None or end <= pos:
                continue

            # Resolve final canonical SVTYPE, promoting decoded BND orientation or explicit sequence length contrast.
            svtype = normalize_svtype(alt_allele, info, id_val=parts[2])
            if svtype == "BND" and bnd_inferred_type in ("DEL", "DUP", "INV"):
                svtype = bnd_inferred_type
            elif svtype == "CNV" and not first_alt.startswith("<") and first_alt not in (".", "*"):
                if len(ref_allele) > len(first_alt) + 1:
                    svtype = "DEL"
                elif len(first_alt) > len(ref_allele) + 1:
                    svtype = "INS"

            sig_dict = extract_sv_mechanisms_and_signatures(info)

            if c_std not in sv_records_by_chrom:
                sv_records_by_chrom[c_std] = []

            sv_records_by_chrom[c_std].append({
                "chrom": chrom,
                "pos": pos,
                "end": end,
                "svtype": svtype,
                "ref": ref_allele,
                "alt": alt_allele,
                "info": info,
                "homseq": sig_dict["homseq"],
                "homlen": sig_dict["homlen"],
                "has_homlen": sig_dict["has_homlen"],
                "insertion": sig_dict["insertion"],
                "inslen": sig_dict["inslen"],
                "has_inslen": sig_dict["has_inslen"],
                "mech": sig_dict["mech"],
                "raw_line": line,
            })
    return sv_records_by_chrom


def main():
    """Orchestrate breakpoint reconciliation, karyotypic sorting, BGZF/Tabix indexing, and audit reporting.

    Streams every record in the read-depth consensus VCF and attempts to pair it with
    the closest type-concordant, nucleotide-exact split-read/assembly SV breakend under
    size-adaptive focal vs macro displacement limits. Strictly guarantees the
    zero-attrition conservation invariant: PRECISE + IMPRECISE == Total Input CNVs.
    """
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
                    out_f.write('##INFO=<ID=MECH,Number=1,Type=String,Description="Inferred mutational mechanism (NHEJ, MMBIR_FOSTES, NAHR_CANDIDATE, COMPLEX_INS, UNKNOWN, UNREFINED)">\n')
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
                c_end = c_pos
                if "END" in info:
                    try:
                        c_end = int(info["END"])
                    except (ValueError, TypeError):
                        c_end = c_pos
                if c_end <= c_pos and "SVLEN" in info:
                    try:
                        svlen_raw = str(info["SVLEN"]).split(",")[0].strip()
                        c_end = c_pos + abs(int(float(svlen_raw)))
                    except (ValueError, TypeError):
                        c_end = c_pos
                if c_end <= c_pos:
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
                # SIZE-ADAPTIVE FOCAL vs MACRO SLACK FORMULATION (GIAB / Truvari)
                # -----------------------------------------------------------------
                # Why exome breakpoint refinement requires size-adaptive bounds:
                #   Read-depth callers pin start/end coordinates to the outermost
                #   captured exons, while real structural breakpoints typically fall
                #   inside unsequenced flanking introns (which is also why overall
                #   exome refinement rates are naturally modest — split reads only
                #   exist when a breakend lands inside or right beside a bait probe).
                #
                #   - Focal CNVs (< 10 kb): a fixed 25 kb window would allow a tiny
                #     500 bp single-exon deletion to snap onto an unrelated intronic
                #     SV 20 kb away. We therefore scale allowable total boundary
                #     displacement proportionally to CNV length:
                #       allowed_delta = min(max_delta, max(min_focal_delta,
                #                                          focal_slack_ratio * L))
                #     with a 1,000 bp floor so ultra-focal single-exon events can
                #     still reach immediate flanking intronic splice-site breakends.
                #   - Macro CNVs (>= 10 kb): governed by the fixed ceiling
                #     allowed_delta = max_delta (default 25,000 bp across both ends).
                # -----------------------------------------------------------------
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
                    # Gate 1 — Biophysical copy-state polarity: DEL only matches DEL,
                    # DUP only matches DUP; never snap a depth CNV onto an INS or INV.
                    if c_type in ("DEL", "DUP") and sv["svtype"] != c_type:
                        continue
                    if c_type == "CNV" and sv["svtype"] not in ("DEL", "DUP"):
                        continue

                    s_pos = sv["pos"]
                    s_end = sv["end"]
                    s_len = s_end - s_pos + 1

                    # Gate 2 — Coarse flanking search horizon (+/- max_flank = 50 kb):
                    # fast-rejects distant candidates outside the intronic search window.
                    if s_pos > c_end + args.max_flank:
                        continue
                    if s_end < c_pos - args.max_flank:
                        continue

                    # Gate 3 — Total Manhattan boundary displacement:
                    #   delta = |s_pos - c_pos| + |s_end - c_end| <= allowed_delta
                    # Bounds the combined upstream + downstream coordinate shift.
                    delta = abs(s_pos - c_pos) + abs(s_end - c_end)
                    if delta > allowed_delta:
                        continue

                    # Gate 4 — Physical intersection and reciprocal overlap geometry:
                    # Require strict physical overlap (> 0 bp) for BOTH focal and macro
                    # CNVs so a depth call can never snap onto a disjoint neighbouring SV.
                    overlap = max(0, min(c_end, s_end) - max(c_pos, s_pos) + 1)
                    if overlap <= 0:
                        continue
                    ro = overlap / max(c_len, s_len) if max(c_len, s_len) > 0 else 0.0
                    size_sim = min(c_len, s_len) / max(c_len, s_len) if max(c_len, s_len) > 0 else 0.0

                    # Gate 5 — Reciprocal overlap & focal encapsulation rule:
                    #   - Macro CNVs: strictly require ro >= min_recip_overlap (0.20),
                    #     blocking 1-bp abutting adjacent SVs from false PRECISE stamping.
                    #   - Focal CNVs: accept ro >= 0.20 OR full encapsulation
                    #     (s_pos <= c_pos and s_end >= c_end), because a 200 bp single-exon
                    #     read-depth interval sits completely inside a 1.5 kb intronic deletion
                    #     (ro = 200 / 1500 = 0.13 < 0.20) yet represents the exact same event!
                    if is_focal:
                        encapsulates = (s_pos <= c_pos and s_end >= c_end)
                        if ro < args.min_recip_overlap and not encapsulates:
                            continue
                    elif ro < args.min_recip_overlap:
                        continue

                    # Greedy optimum: retain the candidate with smallest total boundary
                    # displacement delta, breaking exact distance ties by higher reciprocal overlap.
                    if delta < min_delta or (delta == min_delta and ro > best_ro):
                        min_delta = delta
                        best_sv = sv
                        best_ro = ro
                        best_size_sim = size_sim

                # -----------------------------------------------------------------
                # RECONCILIATION & ZERO-ATTRITION CONSERVATION INVARIANT
                # -----------------------------------------------------------------
                # Every input consensus CNV takes EXACTLY ONE branch below:
                #   - Branch A (Matched): coordinates upgrade to nucleotide-exact
                #     assembly breakends, stamped INFO/PRECISE + ORIG_POS/ORIG_END
                #     (so Stage 7 CatBoost can still map back to pre-refinement
                #     exon feature coordinates without key loss!).
                #   - Branch B (Unmatched): preserved verbatim at exon-bounded
                #     coordinates with INFO/IMPRECISE and MECH=UNREFINED.
                # Conservation invariant:
                #   refined_cnvs (PRECISE) + unrefined_cnvs (IMPRECISE) == total_cnvs
                # Guaranteeing 100.0% retention of clinical sensitivity (zero drops).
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

                    # Update POS, INFO/END, and signed INFO/SVLEN to base-pair exact assembly coordinates.
                    new_pos = best_sv["pos"]
                    new_end = best_sv["end"]
                    parts[1] = str(new_pos)
                    info["END"] = str(new_end)
                    if "SVLEN" in info:
                        new_len = new_end - new_pos
                        info["SVLEN"] = str(-new_len if c_type == "DEL" else new_len)

                    # Preserve exact audit trail of original exon-bounded coordinates alongside
                    # quantitative match quality (SLACK_DIST, REFINED_RECIP_OVERLAP, REFINED_SIZE_SIM).
                    info["ORIG_POS"] = str(c_pos)
                    info["ORIG_END"] = str(c_end)
                    info["PRECISE"] = True
                    info["SV_REFINED"] = engine
                    info["SLACK_DIST"] = str(int(min_delta))
                    info["SIZE_AWARE_DELTA"] = str(int(allowed_delta))
                    info["REFINED_RECIP_OVERLAP"] = f"{best_ro:.4f}"
                    info["REFINED_SIZE_SIM"] = f"{best_size_sim:.4f}"

                    # Annotate junction mutational signatures strictly when explicitly reported by the SV caller.
                    if best_sv.get("has_homlen") or best_sv["homseq"]:
                        info["HOMLEN"] = str(best_sv["homlen"])
                    if best_sv["homseq"]:
                        info["HOMSEQ"] = str(best_sv["homseq"])
                    if best_sv.get("has_inslen") or best_sv["insertion"]:
                        info["INSLEN"] = str(best_sv["inslen"])
                    if best_sv["insertion"]:
                        info["INSERTION"] = str(best_sv["insertion"])
                    info["MECH"] = mech

                    if "IMPRECISE" in info:
                        del info["IMPRECISE"]

                    # Reconstruct semicolon-delimited VCF INFO string (boolean flags without '=True').
                    info_items = []
                    for k, v in info.items():
                        if v is True:
                            info_items.append(k)
                        else:
                            info_items.append(f"{k}={v}")
                    parts[7] = ";".join(info_items)
                    out_f.write("\t".join(parts) + "\n")
                else:
                    # ZERO-ATTRITION CONSERVATION BRANCH:
                    # Because intronic breakpoints are largely unsequenced in exomes,
                    # most valid depth CNVs lack split-read partners. Retaining every
                    # unrefined call with INFO/IMPRECISE preserves 100% recall while
                    # transparently signalling exon-bounded coordinate uncertainty.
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
    # STAGE 4: Karyotypic Header-Contig Sorting, Block-Compression & Tabix Indexing
    # -------------------------------------------------------------------------
    # Moving a refined CNV's start coordinate slightly upstream into a flanking
    # intron can perturb strict ascending POS order relative to an adjacent call.
    # Re-sorting strictly by VCF ##contig declaration order (with karyotypic
    # 1..22, X, Y, M fallback for undeclared scaffolds) guarantees valid Tabix
    # indexing without out-of-order failures.
    sorted_tmp = f"{temp_out_uncompressed}.sorted"
    with open(temp_out_uncompressed, "r", encoding="utf-8") as f_in:
        lines = f_in.readlines()
    headers = [line for line in lines if line.startswith("#")]
    records = [line for line in lines if not line.startswith("#") and line.strip()]

    # Build header ##contig order map with karyotypic fallback (1..22, X, Y, M)
    contig_order = {}
    for hline in headers:
        if hline.startswith("##contig=<"):
            cm = re.search(r'ID=([^,>]+)', hline)
            if cm and cm.group(1) not in contig_order:
                contig_order[cm.group(1)] = len(contig_order)

    def _karyo_fallback(chrom_name):
        """Return a deterministic karyotypic sort tuple (autosomes 1..22, X, Y, M, other)."""
        c = standardize_chrom(chrom_name).upper()
        if c.isdigit():
            return (0, int(c), c)
        if c == "X":
            return (1, 23, c)
        if c == "Y":
            return (1, 24, c)
        if c in ("M", "MT"):
            return (1, 25, c)
        return (2, 999, c)

    def sort_key(rec):
        """Sort VCF body records by header ##contig order (or karyotypic fallback) then POS."""
        parts = rec.split("\t", 3)
        chrom = parts[0]
        pos = int(parts[1]) if len(parts) > 1 and parts[1].isdigit() else 0
        c_rank = (0, contig_order[chrom]) if chrom in contig_order else (1, _karyo_fallback(chrom))
        return (c_rank, pos)

    records.sort(key=sort_key)
    with open(sorted_tmp, "w", encoding="utf-8") as f_out:
        f_out.writelines(headers)
        f_out.writelines(records)

    if os.path.exists(temp_out_uncompressed):
        os.remove(temp_out_uncompressed)

    # Prefer native bgzip/tabix binaries when available; otherwise fall back to pysam's
    # bundled htslib bindings so containerised and minimal Python environments both work.
    if args.output_vcf.endswith(".gz"):
        has_bgzip = shutil.which("bgzip") is not None
        has_tabix = shutil.which("tabix") is not None
        if has_bgzip and has_tabix:
            with open(args.output_vcf, "wb") as f_out_gz:
                subprocess.run(["bgzip", "-c", sorted_tmp], stdout=f_out_gz, check=True)
            subprocess.run(["tabix", "-p", "vcf", "-f", args.output_vcf], check=True)
        else:
            try:
                import pysam
                pysam.tabix_compress(sorted_tmp, args.output_vcf, force=True)
                pysam.tabix_index(args.output_vcf, preset="vcf", force=True)
            except Exception as exc:
                raise RuntimeError(
                    f"Cannot BGZF-compress and tabix-index {args.output_vcf}: neither bgzip/tabix CLI nor pysam succeeded ({exc})"
                ) from exc
        if os.path.exists(sorted_tmp):
            os.remove(sorted_tmp)
    else:
        shutil.move(sorted_tmp, args.output_vcf)

    # -------------------------------------------------------------------------
    # STAGE 5: Refinement Performance Audit Summary & Conservation Verification
    # -------------------------------------------------------------------------
    # Compute stratified refinement fractions (guarding against zero denominators
    # on empty or single-regime VCFs). By construction, refined_cnvs + unrefined_cnvs
    # equals total_cnvs (100% zero-attrition sensitivity retention).
    pct_refined = (refined_cnvs / total_cnvs * 100.0) if total_cnvs > 0 else 0.0
    pct_focal_refined = (focal_refined / total_focal * 100.0) if total_focal > 0 else 0.0
    pct_macro_refined = (macro_refined / total_macro * 100.0) if total_macro > 0 else 0.0

    summary_lines = [
        "==========================================================================",
        " POST-CONSENSUS BREAKPOINT REFINEMENT AUDIT REPORT",
        "==========================================================================",
        f"Orthogonal SV Engine:     {engine}",
        f"Total Input CNVs:         {total_cnvs}",
        f"  - Focal (< {args.focal_threshold} bp):  {total_focal}",
        f"  - Macro (>= {args.focal_threshold} bp): {total_macro}",
        f"Refined (Base-Pair Exact):{refined_cnvs} ({pct_refined:.2f}%)",
        f"  - Focal Refined:        {focal_refined} ({pct_focal_refined:.2f}%)",
        f"  - Macro Refined:        {macro_refined} ({pct_macro_refined:.2f}%)",
        f"  - Deletions Refined:    {del_refined}",
        f"  - Duplications Refined: {dup_refined}",
        "Inferred Mutational Mechanisms at Reconciled Junctions:",
        f"  - NHEJ (0-3 bp homology):              {mech_counts.get('NHEJ', 0)}",
        f"  - MMBIR/FoSTeS (4-24 bp homology):     {mech_counts.get('MMBIR_FOSTES', 0)}",
        f"  - NAHR Candidate (>= 25 bp homology):  {mech_counts.get('NAHR_CANDIDATE', 0)}",
        f"  - Complex Insertion (> 10 bp ins):     {mech_counts.get('COMPLEX_INS', 0)}",
        f"  - Unknown (Untagged Breakends):        {mech_counts.get('UNKNOWN', 0)}",
        f"Unrefined (Exon-Bounds):  {unrefined_cnvs} ({100.0 - pct_refined:.2f}%)",
        "Clinical Sensitivity Retention: 100.0% (Zero calls discarded)",
        "==========================================================================",
    ]
    summary_text = "\n".join(summary_lines)
    print(summary_text)

    if args.summary:
        with open(args.summary, "w") as f:
            f.write(summary_text + "\n")


if __name__ == "__main__":
    __import__("sys").exit(_cnv_run_diag(main, "refine_breakpoints.py"))