#!/usr/bin/env python3
"""
merge_consensus_cohort.py

Stage 8 Metadata-Preserving Inter-Sample Reciprocal-Overlap Cohort CNV Merger.

Replaces destructive SURVIVOR merge (10,000 bp) at Stage 8, eliminating both:
  1. Total metadata erasure of Stage 6 (TOOLS, CONCORDANCE, QUAL_NORM, MEAN_QUAL_NORM,
     BEST_TOOL, QS_*, OQ_*, OAS_*, OMEGA, QC_TIER, CN, GT) and Stage 7 (PRECISE,
     IMPRECISE, SV_REFINED, ORIG_POS, ORIG_END, SLACK_DIST, HOMLEN, HOMSEQ, INSLEN,
     INSERTION, MECH, REFINED_RECIP_OVERLAP, REFINED_SIZE_SIM, SIZE_AWARE_DELTA).
  2. Disjoint focal CNV over-merging (collapsing 0%-overlapping rare pathogenic CNVs
     up to 10 kb apart into bogus common polymorphisms).

Clustering Contract:
  - Strict same-SVTYPE matching (DEL only with DEL, DUP only with DUP).
  - Bilateral reciprocal overlap: min(ovl / len_a, ovl / len_b) >= --min-recip-overlap (0.50).
  - Never drops variants within a sample (if a sample already occupies a cluster, a second
    call from that sample opens a distinct cluster).
  - Preserves ALL input sample columns in the output multi-sample VCF header (including
    0-variant samples) for exact cohort AN/AF accounting and per-sample carrier slicing.
"""

import argparse
from collections import defaultdict
import logging
import os
import sys
import pysam

logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")

SUPPORTED_CALLERS = [
    "CANOES",
    "CLAMMS",
    "XHMM",
    "GATK_GCNV",
    "CNVKIT",
    "DRAGEN",
    "EXOMEDEPTH",
]

_BIN_SIZE = 100_000

# Pseudoautosomal regions (1-based inclusive VCF coordinates) per genome build
PAR_REGIONS = {
    "GRCh38": {
        "X": [(10001, 2781479), (155701383, 156030895)],
        "Y": [(10001, 2781479), (56887903, 57217415)],
    },
    "GRCh37": {
        "X": [(60001, 2699520), (154931044, 155260560)],
        "Y": [(10001, 2649520), (59034050, 59363566)],
    },
}

_KARYOTYPE_TO_PLOIDY = {
    "M": (1, 1),
    "MALE": (1, 1),
    "1": (1, 1),
    "XY": (1, 1),
    "46,XY": (1, 1),
    "F": (2, 0),
    "FEMALE": (2, 0),
    "2": (2, 0),
    "XX": (2, 0),
    "46,XX": (2, 0),
    "45,X": (1, 0),
    "45,X0": (1, 0),
    "45,XO": (1, 0),
    "X0": (1, 0),
    "XO": (1, 0),
    "TURNER": (1, 0),
    "47,XXY": (2, 1),
    "XXY": (2, 1),
    "KLINEFELTER": (2, 1),
    "47,XYY": (1, 2),
    "XYY": (1, 2),
    "47,XXX": (3, 0),
    "XXX": (3, 0),
    "48,XXXY": (3, 1),
    "XXXY": (3, 1),
    "48,XXYY": (2, 2),
    "XXYY": (2, 2),
    "48,XXXX": (4, 0),
    "XXXX": (4, 0),
    "49,XXXXY": (4, 1),
    "XXXXY": (4, 1),
    "49,XXXYY": (3, 2),
    "XXXYY": (3, 2),
}


# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    _bin_dir = str(__import__("pathlib").Path(__file__).resolve().parent)
    if _bin_dir not in __import__("sys").path:
        __import__("sys").path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
except Exception:
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        if __import__("os").environ.get("CNV_DEBUG", "").lower() in ("1", "true", "yes"):
            __import__("sys").stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        return fn() or 0
# ---------------------------------------------------------------------------


def parse_args():
    parser = argparse.ArgumentParser(
        description="Metadata-preserving reciprocal-overlap inter-sample cohort CNV merger."
    )
    parser.add_argument(
        "--vcf-list",
        default=None,
        help="File containing one per-sample consensus VCF path per line.",
    )
    parser.add_argument(
        "--input-vcfs",
        nargs="*",
        default=[],
        help="Optional explicit list of per-sample consensus VCF paths.",
    )
    parser.add_argument(
        "--output-vcf",
        required=True,
        help="Output multi-sample cohort VCF path (.vcf or .vcf.gz).",
    )
    parser.add_argument(
        "--min-recip-overlap",
        type=float,
        default=0.50,
        help="Minimum bilateral reciprocal overlap fraction for inter-sample clustering (default: 0.50).",
    )
    parser.add_argument(
        "--min-sv-size",
        type=int,
        default=1,
        help="Minimum CNV span in bp to retain (default: 1, conserving all Stage 6/7 calls).",
    )
    parser.add_argument(
        "--sex-info",
        "--sexinfo",
        dest="sex_info",
        default=None,
        help=(
            "Optional sample sex/karyotype TSV (6-col clamms_sexinfo.tsv with ChrX_Ploidy/ChrY_Ploidy, "
            "cohort_sex_and_ploidy.tsv, or legacy 2-col SampleID\\tM|F) for sex- and karyotype-aware "
            "non-PAR chrX/chrY AN, AF, and hemizygous/ploidy-0 GT emission."
        ),
    )
    parser.add_argument(
        "--genome-build",
        choices=["auto", "GRCh38", "GRCh37"],
        default="auto",
        help="Reference genome build for PAR1/PAR2 coordinates (default: auto-detect from chrX length, else GRCh38).",
    )
    return parser.parse_args()


def _norm_chrom(chrom):
    c = str(chrom).strip()
    return c[3:] if c.lower().startswith("chr") else c


def _karyo_rank(chrom):
    c = _norm_chrom(chrom).upper()
    if c.isdigit():
        return (0, int(c), c)
    if c == "X":
        return (1, 23, c)
    if c == "Y":
        return (1, 24, c)
    if c in ("M", "MT"):
        return (1, 25, c)
    return (2, 999, c)


def _safe_info(info, key, default=None):
    try:
        if key in info:
            val = info[key]
            return val if val is not None else default
        return default
    except (KeyError, ValueError):
        return default


def _norm_svtype(rec):
    alts = rec.alts or ()
    if len(alts) == 1:
        a = alts[0].upper()
        if "DEL" in a:
            return "DEL"
        if "DUP" in a:
            return "DUP"
    svt = _safe_info(rec.info, "SVTYPE", "")
    if isinstance(svt, (list, tuple)):
        svt = svt[0] if svt else ""
    s = str(svt).upper()
    if "DEL" in s or "LOSS" in s:
        return "DEL"
    if "DUP" in s or "GAIN" in s:
        return "DUP"
    svlen = _safe_info(rec.info, "SVLEN")
    if svlen is not None:
        if isinstance(svlen, (list, tuple)):
            svlen = svlen[0] if svlen else None
        try:
            v = int(float(svlen))
            if v < 0:
                return "DEL"
            if v > 0:
                return "DUP"
        except (ValueError, TypeError):
            pass
    return s if s else "CNV"


def _resolve_end(rec):
    pos = rec.pos
    end = rec.stop
    info_end = _safe_info(rec.info, "END")
    if info_end is not None:
        try:
            end = int(info_end)
        except (ValueError, TypeError):
            pass
    if end <= pos:
        svlen = _safe_info(rec.info, "SVLEN")
        if svlen is not None:
            if isinstance(svlen, (list, tuple)):
                svlen = svlen[0] if svlen else None
            try:
                end = pos + abs(int(float(svlen)))
            except (ValueError, TypeError):
                pass
    return max(pos + 1, int(end))


def _has_alt_gt(gt):
    if not gt:
        return False
    return any(a is not None and a > 0 for a in gt)


def _count_alt_alleles(gt):
    if not gt:
        return 0
    return sum(1 for a in gt if a is not None and a > 0)


def _count_called_alleles(gt):
    if not gt:
        return 0
    return sum(1 for a in gt if a is not None)


def _normalize_gt_tuple(gt):
    """
    Normalize a VCF genotype tuple to biallelic REF/ALT indices (0/1) while strictly
    preserving native ploidy (e.g. haploid (1,) stays (1,), diploid (1, 0) -> (0, 1),
    triploid (1, 0, 0) -> (0, 0, 1)).
    """
    if not gt:
        return (0, 1)
    if len(gt) == 1:
        a = gt[0]
        if a is None:
            return (None,)
        return (1,) if a > 0 else (0,)
    if all(a is None for a in gt):
        return tuple(None for _ in gt)
    alleles = [0 if a is None else (1 if a > 0 else 0) for a in gt]
    alleles.sort()
    return tuple(alleles)


def _resolve_genome_build(genome_build, contigs):
    gb = str(genome_build or "auto").strip().lower()
    if gb in ("grch37", "hg19", "b37", "37"):
        return "GRCh37"
    if gb in ("grch38", "hg38", "b38", "38"):
        return "GRCh38"
    for cname in ("chrX", "X", "CHRX"):
        clen = contigs.get(cname)
        if clen is not None and 0 < clen < 155_500_000:
            return "GRCh37"
    return "GRCh38"


def _is_par_region(chrom_std, start, end, genome_build="GRCh38", min_par_fraction=0.50):
    """Return True if >= min_par_fraction of 1-based [start, end] on X/Y lies inside PAR1/PAR2."""
    c = str(chrom_std).strip().upper()
    intervals = PAR_REGIONS.get(genome_build, PAR_REGIONS["GRCh38"]).get(c, ())
    if not intervals:
        return False
    s_i = int(start)
    e_i = int(end)
    cnv_len = max(1, e_i - s_i + 1)
    total_ov = 0
    for ps, pe in intervals:
        ov = min(e_i, pe) - max(s_i, ps) + 1
        if ov > 0:
            total_ov += ov
    return (total_ov / float(cnv_len)) >= float(min_par_fraction)


def _parse_karyotype_token(raw_val):
    if raw_val is None:
        return None
    s = str(raw_val).strip().upper()
    if not s or s in (".", "NA", "NAN", "NONE", "U", "UNKNOWN", "INDETERMINATE", "0", "-9"):
        return None
    if s in _KARYOTYPE_TO_PLOIDY:
        return _KARYOTYPE_TO_PLOIDY[s]
    first_tok = s.split()[0]
    return _KARYOTYPE_TO_PLOIDY.get(first_tok)


def load_sex_info(sex_info_path):
    """
    Load per-sample sex-chromosome ploidies as {sample_id: (chrX_ploidy, chrY_ploidy)}.

    Supports:
      - 6-column karyotype-preserving clamms_sexinfo.tsv
        (#SampleID, SexOrKaryotype, KaryotypeCode, AneuploidyFlag, ChrX_Ploidy, ChrY_Ploidy)
      - cohort_sex_and_ploidy.tsv (with or without explicit ChrX_Ploidy/ChrY_Ploidy headers)
      - Legacy 2-column sexinfo TSV (SampleID, M/F/MALE/FEMALE/1/2/karyotype)
    """
    if not sex_info_path:
        return {}
    if not os.path.exists(sex_info_path):
        raise FileNotFoundError(f"Sex info file not found: {sex_info_path}")

    ploidy_map = {}
    sample_col = 0
    sex_col = 1
    karyo_col = None
    xp_col = None
    yp_col = None
    saw_data = False

    def _try_parse_header(tokens):
        nonlocal sample_col, sex_col, karyo_col, xp_col, yp_col
        low = [t.strip().lower() for t in tokens]
        if not low or low[0] not in ("sampleid", "sample_id", "sample", "iid"):
            return False
        sample_col = 0
        for idx, col in enumerate(low):
            if col in ("sexorkaryotype", "inferredsex", "sex", "gender"):
                sex_col = idx
            elif col in ("karyotypecode", "karyotype_code", "karyotype"):
                if karyo_col is None or "code" in col:
                    karyo_col = idx
            elif col in ("chrx_ploidy", "x_ploidy", "ploidy_x"):
                xp_col = idx
            elif col in ("chry_ploidy", "y_ploidy", "ploidy_y"):
                yp_col = idx
        return True

    with open(sex_info_path, "r", encoding="utf-8") as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith("#"):
                hdr_txt = line.lstrip("#").strip()
                hdr_parts = hdr_txt.split("\t")
                if len(hdr_parts) < 2:
                    hdr_parts = hdr_txt.split()
                if not saw_data and len(hdr_parts) >= 2:
                    _try_parse_header(hdr_parts)
                continue

            parts = line.split("\t")
            if len(parts) < 2:
                parts = line.split()
            if len(parts) < 2:
                continue

            if not saw_data and _try_parse_header(parts):
                continue
            saw_data = True

            if sample_col >= len(parts):
                continue
            sid = parts[sample_col].strip()
            if not sid:
                continue

            # Guard indeterminate/unknown rows even when numeric ploidy columns contain 0, 0
            k_raw = parts[karyo_col].strip().upper() if (karyo_col is not None and karyo_col < len(parts)) else (
                parts[2].strip().upper() if (xp_col is None and len(parts) >= 6) else ""
            )
            if k_raw in ("UNKNOWN", "INDETERMINATE"):
                continue

            # Priority 1: explicit integer ChrX_Ploidy & ChrY_Ploidy columns
            resolved = None
            cand_xp = xp_col if xp_col is not None else (4 if len(parts) >= 6 else None)
            cand_yp = yp_col if yp_col is not None else (5 if len(parts) >= 6 else None)
            if cand_xp is not None and cand_yp is not None and max(cand_xp, cand_yp) < len(parts):
                try:
                    xp = int(parts[cand_xp].strip())
                    yp = int(parts[cand_yp].strip())
                    if xp >= 0 and yp >= 0 and (xp + yp) > 0:
                        resolved = (xp, yp)
                except ValueError:
                    resolved = None

            # Priority 2: canonical karyotype code column (avoids collapsing aneuploidies via M/F)
            if resolved is None and karyo_col is not None and karyo_col < len(parts):
                resolved = _parse_karyotype_token(parts[karyo_col])

            # Priority 3: sex / SexOrKaryotype column
            if resolved is None and sex_col is not None and sex_col < len(parts):
                resolved = _parse_karyotype_token(parts[sex_col])

            if resolved is not None:
                ploidy_map[sid] = resolved

    return ploidy_map


def _expected_sample_ploidy(chrom_std, pos, end, sample_id, sex_ploidy, genome_build):
    """
    Return integer expected allele ploidy for sample_id at (chrom_std, pos, end),
    or None when sex/allosomal ploidy is unknown (no --sex-info entry for non-PAR X/Y or MT).
    """
    c = str(chrom_std).strip().upper()
    if c in ("X", "Y"):
        if _is_par_region(c, pos, end, genome_build=genome_build):
            return 2
        sp = sex_ploidy.get(sample_id)
        if sp is None:
            return None
        return int(sp[0] if c == "X" else sp[1])
    if c in ("M", "MT"):
        return None
    return 2


def _project_carrier_gt(gt_norm, expected_ploidy):
    """Project a normalized carrier ALT genotype onto expected_ploidy without inflating AC/AN."""
    if expected_ploidy is None:
        return gt_norm
    if expected_ploidy <= 0:
        return (None,)
    if expected_ploidy == 1:
        return (1,) if _count_alt_alleles(gt_norm) > 0 else (0,)
    if len(gt_norm) == expected_ploidy:
        return gt_norm
    n_alt = min(expected_ploidy, max(1, _count_alt_alleles(gt_norm)))
    return (0,) * (expected_ploidy - n_alt) + (1,) * n_alt


def _ref_gt_for_ploidy(expected_ploidy):
    """Return non-carrier reference (or missing for ploidy 0) GT tuple."""
    if expected_ploidy is None:
        return (0, 0)
    if expected_ploidy <= 0:
        return (None,)
    return (0,) * expected_ploidy


def _extract_tools_list(val):
    if val is None:
        return []
    if isinstance(val, (list, tuple)):
        items = val
    else:
        items = str(val).split(",")
    out = []
    seen = set()
    for item in items:
        tok = str(item).strip().upper()
        if tok and tok != "." and tok not in seen:
            seen.add(tok)
            out.append(tok)
    return out


def _safe_sample_get(sample, key):
    try:
        if key in sample:
            return sample[key]
    except (KeyError, ValueError):
        pass
    return None


def _bilateral_ro(pos_a, end_a, pos_b, end_b):
    ovl = min(end_a, end_b) - max(pos_a, pos_b)
    if ovl <= 0:
        return 0.0
    len_a = max(1, end_a - pos_a)
    len_b = max(1, end_b - pos_b)
    return min(ovl / float(len_a), ovl / float(len_b))


def _sample_id_from_filename(path):
    base = os.path.basename(path)
    for suf in (".vcf.gz", ".vcf"):
        if base.endswith(suf):
            base = base[:-len(suf)]
            break
    return base.split(".")[0] or base


def _collect_input_paths(args):
    paths = []
    if args.vcf_list and os.path.exists(args.vcf_list):
        with open(args.vcf_list, "r", encoding="utf-8") as fh:
            for line in fh:
                p = line.strip()
                if p:
                    paths.append(p)
    for p in args.input_vcfs:
        if p and p.strip():
            paths.append(p.strip())
    # Deduplicate preserving order
    seen = set()
    unique = []
    for p in paths:
        rp = os.path.abspath(p)
        if rp not in seen:
            seen.add(rp)
            unique.append(p)
    return unique


def merge_cohort_vcfs(
    vcf_paths,
    output_vcf,
    min_recip_overlap=0.50,
    min_sv_size=1,
    sex_info_path=None,
    genome_build="auto",
):
    """
    Merge per-sample Stage 6/7 consensus VCFs into a unified multi-sample cohort VCF
    using strict same-SVTYPE bilateral reciprocal-overlap clustering while preserving
    all Stage 6 per-caller FORMAT and Stage 7 breakpoint refinement INFO metadata.
    When sex_info_path is provided, computes sex- and karyotype-aware non-PAR chrX/chrY
    INFO/AN, INFO/AF, and hemizygous/ploidy-0 sample genotypes.
    """
    sex_ploidy = load_sex_info(sex_info_path) if sex_info_path else {}
    contigs = {}
    alts_hdr = {}
    filters_hdr = {}
    sample_order = []
    sample_set = set()
    calls_by_bucket = defaultdict(list)

    for vpath in vcf_paths:
        if not os.path.exists(vpath):
            raise FileNotFoundError(f"Input VCF not found: {vpath}")
        with pysam.VariantFile(vpath) as vf:
            for c in vf.header.contigs.values():
                if c.name not in contigs:
                    contigs[c.name] = c.length
            for a_name, a_rec in vf.header.alts.items():
                if a_name not in alts_hdr:
                    a_desc = a_rec.get("Description") if hasattr(a_rec, "get") else getattr(a_rec, "description", None)
                    alts_hdr[a_name] = str(a_desc).strip('"').replace('"', "'") if a_desc else str(a_name)
            for f_name, f_rec in vf.header.filters.items():
                if f_name not in filters_hdr:
                    f_desc = getattr(f_rec, "description", None)
                    if not f_desc and hasattr(f_rec, "get"):
                        f_desc = f_rec.get("Description")
                    filters_hdr[f_name] = str(f_desc).strip('"') if f_desc else str(f_name)

            vcf_samples = list(vf.header.samples)
            if not vcf_samples:
                fallback_sid = _sample_id_from_filename(vpath)
                vcf_samples = [fallback_sid]
            for sid in vcf_samples:
                if sid not in sample_set:
                    sample_set.add(sid)
                    sample_order.append(sid)

            for rec in vf:
                pos = rec.pos
                end = _resolve_end(rec)
                span = end - pos
                if span < min_sv_size:
                    continue
                svtype = _norm_svtype(rec)
                chrom_raw = rec.chrom
                chrom_std = _norm_chrom(chrom_raw)

                rec_filters = [f for f in rec.filter.keys() if f not in ("PASS", ".")]
                is_precise = "PRECISE" in rec.info
                info_snapshot = {
                    "is_precise": is_precise,
                    "is_imprecise": "IMPRECISE" in rec.info,
                    "sv_refined": _safe_info(rec.info, "SV_REFINED"),
                    "orig_pos": _safe_info(rec.info, "ORIG_POS"),
                    "orig_end": _safe_info(rec.info, "ORIG_END"),
                    "slack_dist": _safe_info(rec.info, "SLACK_DIST"),
                    "size_aware_delta": _safe_info(rec.info, "SIZE_AWARE_DELTA"),
                    "refined_recip_overlap": _safe_info(rec.info, "REFINED_RECIP_OVERLAP"),
                    "refined_size_sim": _safe_info(rec.info, "REFINED_SIZE_SIM"),
                    "homlen": _safe_info(rec.info, "HOMLEN"),
                    "homseq": _safe_info(rec.info, "HOMSEQ"),
                    "inslen": _safe_info(rec.info, "INSLEN"),
                    "insertion": _safe_info(rec.info, "INSERTION"),
                    "mech": _safe_info(rec.info, "MECH"),
                    "info_tools": _extract_tools_list(_safe_info(rec.info, "TOOLS", _safe_info(rec.info, "TOOL"))),
                }

                # Support both single-sample (standard Stage 6/7) and multi-sample input VCFs
                rec_snames = list(rec.samples.keys())
                for sname in rec_snames:
                    samp = rec.samples[sname]
                    raw_gt = samp.get("GT")
                    if not _has_alt_gt(raw_gt):
                        continue
                    gt_norm = _normalize_gt_tuple(raw_gt)
                    s_tools = _extract_tools_list(_safe_sample_get(samp, "TOOLS")) or info_snapshot["info_tools"]
                    conc_raw = _safe_sample_get(samp, "CONCORDANCE")
                    try:
                        concordance = int(conc_raw) if conc_raw is not None else len(s_tools)
                    except (ValueError, TypeError):
                        concordance = len(s_tools)

                    qn_raw = _safe_sample_get(samp, "QUAL_NORM")
                    if qn_raw is None and rec.qual is not None:
                        qn_raw = rec.qual
                    try:
                        qual_norm = float(qn_raw) if qn_raw is not None else None
                    except (ValueError, TypeError):
                        qual_norm = None

                    mqn_raw = _safe_sample_get(samp, "MEAN_QUAL_NORM")
                    try:
                        mean_qual_norm = float(mqn_raw) if mqn_raw is not None else qual_norm
                    except (ValueError, TypeError):
                        mean_qual_norm = qual_norm

                    cn_raw = _safe_sample_get(samp, "CN")
                    try:
                        cn_val = int(round(float(cn_raw))) if cn_raw is not None else None
                    except (ValueError, TypeError):
                        cn_val = None

                    best_tool = _safe_sample_get(samp, "BEST_TOOL")
                    best_raw = _safe_sample_get(samp, "BEST_TOOL_RAW_SCORE")
                    try:
                        best_raw = float(best_raw) if best_raw is not None else None
                    except (ValueError, TypeError):
                        best_raw = None
                    best_metric = _safe_sample_get(samp, "BEST_TOOL_METRIC")

                    omega_raw = _safe_sample_get(samp, "OMEGA")
                    try:
                        omega_val = float(omega_raw) if omega_raw is not None else None
                    except (ValueError, TypeError):
                        omega_val = None

                    tier_raw = _safe_sample_get(samp, "QC_TIER")
                    try:
                        tier_val = int(tier_raw) if tier_raw is not None else None
                    except (ValueError, TypeError):
                        tier_val = None

                    per_caller = {}
                    for cname in SUPPORTED_CALLERS:
                        qs_v = _safe_sample_get(samp, f"QS_{cname}")
                        oq_v = _safe_sample_get(samp, f"OQ_{cname}")
                        oas_v = _safe_sample_get(samp, f"OAS_{cname}")
                        if qs_v is not None or oq_v is not None or oas_v is not None:
                            try:
                                qs_f = float(qs_v) if qs_v is not None else None
                            except (ValueError, TypeError):
                                qs_f = None
                            try:
                                oq_f = float(oq_v) if oq_v is not None else None
                            except (ValueError, TypeError):
                                oq_f = None
                            per_caller[cname] = (qs_f, oq_f, str(oas_v) if oas_v is not None else None)

                    calls_by_bucket[(chrom_std, svtype)].append({
                        "sample_id": sname,
                        "chrom": chrom_raw,
                        "chrom_std": chrom_std,
                        "pos": pos,
                        "end": end,
                        "svtype": svtype,
                        "ref": rec.ref or "N",
                        "alts": tuple(rec.alts) if rec.alts else (f"<{svtype}>",),
                        "id": rec.id,
                        "qual": float(rec.qual) if rec.qual is not None else qual_norm,
                        "qual_norm": qual_norm,
                        "mean_qual_norm": mean_qual_norm,
                        "gt": gt_norm,
                        "cn": cn_val,
                        "tools": s_tools,
                        "concordance": concordance,
                        "best_tool": str(best_tool) if best_tool is not None else None,
                        "best_raw": best_raw,
                        "best_metric": str(best_metric) if best_metric is not None else None,
                        "omega": omega_val,
                        "qc_tier": tier_val,
                        "per_caller": per_caller,
                        "filters": rec_filters,
                        "info": info_snapshot,
                    })

    # Cluster calls strictly within each (chrom_std, svtype) bucket using bilateral RO >= min_recip_overlap
    clusters = []
    for (_chrom_std, _svtype), bucket_calls in calls_by_bucket.items():
        # Anchor clusters on highest-priority calls: PRECISE > high concordance > high QUAL_NORM > coords
        bucket_calls.sort(
            key=lambda c: (
                0 if c["info"]["is_precise"] else 1,
                -int(c["concordance"]),
                -(c["qual_norm"] if c["qual_norm"] is not None else -1.0),
                c["pos"],
                c["end"],
                c["sample_id"],
            )
        )
        local_clusters = []
        bin_map = defaultdict(list)

        for call in bucket_calls:
            c_pos, c_end, sid = call["pos"], call["end"], call["sample_id"]
            b_start = c_pos // _BIN_SIZE
            b_end = c_end // _BIN_SIZE
            cand_indices = set()
            for b in range(b_start, b_end + 1):
                cand_indices.update(bin_map.get(b, ()))

            best_idx = None
            best_ro = 0.0
            for idx in cand_indices:
                cl = local_clusters[idx]
                # Never overwrite or drop a second distinct event in the same sample
                if sid in cl["members"]:
                    continue
                ro = _bilateral_ro(c_pos, c_end, cl["anchor"]["pos"], cl["anchor"]["end"])
                if ro >= min_recip_overlap and ro > best_ro:
                    best_ro = ro
                    best_idx = idx

            if best_idx is not None:
                local_clusters[best_idx]["members"][sid] = call
            else:
                new_idx = len(local_clusters)
                local_clusters.append({"anchor": call, "members": {sid: call}})
                for b in range(b_start, b_end + 1):
                    bin_map[b].append(new_idx)

        clusters.extend(local_clusters)

    # Build unified multi-sample VCF header (including any contigs seen on records lacking ##contig)
    for cl in clusters:
        c_raw = cl["anchor"]["chrom"]
        if c_raw not in contigs:
            contigs[c_raw] = None

    new_header = pysam.VariantHeader()
    for c_name, c_len in contigs.items():
        if c_len is not None:
            new_header.contigs.add(c_name, c_len)
        else:
            new_header.contigs.add(c_name)
    added_alts = set()
    for alt_id, alt_desc in (("DEL", "Deletion"), ("DUP", "Duplication")):
        if alt_id not in added_alts and alt_id not in new_header.alts:
            new_header.add_meta("ALT", items=[("ID", str(alt_id)), ("Description", str(alt_desc))])
            added_alts.add(alt_id)
    for a_name, a_desc in alts_hdr.items():
        if a_name not in added_alts and a_name not in new_header.alts:
            new_header.add_meta("ALT", items=[("ID", str(a_name)), ("Description", str(a_desc).replace('"', "'"))])
            added_alts.add(a_name)
    for f_name, f_desc in filters_hdr.items():
        if f_name not in new_header.filters:
            new_header.filters.add(f_name, None, None, f_desc)

    # Cohort & refinement INFO headers
    info_defs = [
        ("END", 1, "Integer", "End position of the structural variant"),
        ("SVTYPE", 1, "String", "Type of structural variant"),
        ("SVLEN", 1, "Integer", "Difference in length between REF and ALT alleles"),
        ("AC", 1, "Integer", "Total alternate allele count across cohort carriers"),
        ("AN", 1, "Integer", "Total number of assayed alleles in the cohort (sex- and karyotype-aware on non-PAR chrX/chrY when --sex-info is provided)"),
        ("AF", 1, "Float", "Cohort alternate allele frequency (AC / AN)"),
        ("N_CARRIERS", 1, "Integer", "Number of distinct carrier samples in this cohort locus"),
        ("SUPP", 1, "Integer", "Number of supporting carrier samples (SURVIVOR-compatible alias for N_CARRIERS)"),
        ("SUPP_VEC", 1, "String", "Binary carrier support vector across cohort samples"),
        ("TOOLS", ".", "String", "Union of CNV callers supporting this locus across carriers"),
        ("NUM_TOOLS", 1, "Integer", "Number of unique CNV callers supporting this locus across carriers"),
        ("PRECISE", 0, "Flag", "Structural variant refined to single-nucleotide split-read/assembly precision"),
        ("IMPRECISE", 0, "Flag", "Coordinates are approximate exon-bounded intervals from depth callers"),
        ("SV_REFINED", 1, "String", "Orthogonal SV assembly algorithm that refined the breakpoint"),
        ("ORIG_POS", 1, "Integer", "Original exon-bounded start coordinate from read-depth consensus (1-based)"),
        ("ORIG_END", 1, "Integer", "Original exon-bounded end coordinate from read-depth consensus (1-based)"),
        ("SLACK_DIST", 1, "Integer", "Total boundary delta between depth and SV call (bp)"),
        ("SIZE_AWARE_DELTA", 1, "Integer", "Maximum allowable coordinate displacement calculated for variant size (bp)"),
        ("REFINED_RECIP_OVERLAP", 1, "Float", "Reciprocal overlap fraction between consensus CNV and refining SV"),
        ("REFINED_SIZE_SIM", 1, "Float", "Size similarity ratio between consensus CNV and refining SV"),
        ("HOMLEN", 1, "Integer", "Length of microhomology at structural breakpoint (bp)"),
        ("HOMSEQ", 1, "String", "Microhomology nucleotide sequence at reconciled structural breakpoint"),
        ("INSLEN", 1, "Integer", "Length of non-templated insertion at structural breakpoint (bp)"),
        ("INSERTION", 1, "String", "Non-templated insertion sequence at structural breakpoint"),
        ("MECH", 1, "String", "Inferred mutational mechanism at reconciled junction"),
    ]
    for name, num, typ, desc in info_defs:
        if name not in new_header.info:
            new_header.info.add(name, num, typ, desc)

    # Per-sample FORMAT headers (preserving 100% of Stage 6 annotations)
    fmt_defs = [
        ("GT", 1, "String", "Genotype"),
        ("CN", 1, "Integer", "Copy number state"),
        ("S_POS", 1, "Integer", "Sample-specific consensus start coordinate (1-based)"),
        ("S_END", 1, "Integer", "Sample-specific consensus end coordinate (1-based)"),
        ("TOOLS", ".", "String", "Names of callers supporting this CNV event in this sample"),
        ("CONCORDANCE", 1, "Integer", "Number of callers agreeing on this event in this sample"),
        ("QUAL_NORM", 1, "Float", "Maximum normalized quality score among supporting callers (0-1000 scale)"),
        ("MEAN_QUAL_NORM", 1, "Float", "Mean normalized quality score across supporting callers (0-1000 scale)"),
        ("BEST_TOOL", 1, "String", "Name of the strongest caller by normalized quality score"),
        ("BEST_TOOL_RAW_SCORE", 1, "Float", "Raw pre-normalized quality score of the strongest caller"),
        ("BEST_TOOL_METRIC", 1, "String", "Metric name of the strongest caller's raw score"),
        ("OMEGA", 1, "Float", "Sample Library Integrity Attenuation Factor"),
        ("QC_TIER", 1, "Integer", "Sample Library Diagnostic Quality Tier"),
    ]
    for cname in SUPPORTED_CALLERS:
        fmt_defs.append((f"QS_{cname}", 1, "Float", f"{cname} normalized quality score (0-1000)"))
        fmt_defs.append((f"OQ_{cname}", 1, "Float", f"{cname} original raw quality score"))
        fmt_defs.append((f"OAS_{cname}", 1, "String", f"{cname} original algorithm metric name"))

    for name, num, typ, desc in fmt_defs:
        if name not in new_header.formats:
            new_header.formats.add(name, num, typ, desc)

    for sid in sample_order:
        new_header.samples.add(sid)

    # Sort clusters by header contig order (with karyotypic fallback), then pos, end, svtype
    contig_order = {name: i for i, name in enumerate(new_header.contigs)}
    clusters.sort(
        key=lambda cl: (
            (0, contig_order[cl["anchor"]["chrom"]]) if cl["anchor"]["chrom"] in contig_order else (1, _karyo_rank(cl["anchor"]["chrom"])),
            cl["anchor"]["pos"],
            cl["anchor"]["end"],
            cl["anchor"]["svtype"],
        )
    )

    resolved_build = _resolve_genome_build(genome_build, contigs)
    tmp_out = output_vcf if not output_vcf.endswith(".gz") else output_vcf.replace(".gz", ".tmp.vcf")

    with pysam.VariantFile(tmp_out, "w", header=new_header) as out_vf:
        for cl_idx, cl in enumerate(clusters, start=1):
            anchor = cl["anchor"]
            members = cl["members"]
            svtype = anchor["svtype"]
            chrom_std = anchor["chrom_std"]
            pos = anchor["pos"]
            end = anchor["end"]
            span = max(1, end - pos)

            rec = new_header.new_record()
            rec.chrom = anchor["chrom"]
            rec.pos = pos
            rec.id = f"COHORT_{svtype}_{cl_idx}"
            rec.ref = anchor["ref"]
            rec.alts = (f"<{svtype}>",) if svtype in ("DEL", "DUP") else anchor["alts"]
            rec.stop = end  # Set AFTER pos/ref/alts so htslib writes INFO/END cleanly

            member_quals = [m["qual_norm"] for m in members.values() if m["qual_norm"] is not None]
            rec.qual = round(max(member_quals), 2) if member_quals else None

            # Preserve QC filters shared by all carriers of this locus (including singletons)
            member_filter_sets = [set(m["filters"]) for m in members.values()]
            shared_filters = set.intersection(*member_filter_sets) if member_filter_sets else set()
            added_filt = False
            for f_name in sorted(shared_filters):
                if f_name in new_header.filters:
                    rec.filter.add(f_name)
                    added_filt = True
            if not added_filt:
                rec.filter.add("PASS")

            # Resolve sex- and karyotype-aware per-sample genotypes first so AC, AN, AF
            # match the emitted VCF genotype matrix with exact conservation (0 <= AC <= AN).
            sample_gts = {}
            for sid in sample_order:
                exp_p = _expected_sample_ploidy(chrom_std, pos, end, sid, sex_ploidy, resolved_build)
                if sid in members:
                    sample_gts[sid] = _project_carrier_gt(members[sid]["gt"], exp_p)
                else:
                    sample_gts[sid] = _ref_gt_for_ploidy(exp_p)

            # Cohort INFO fields
            ac = sum(_count_alt_alleles(gt) for gt in sample_gts.values())
            total_an = sum(_count_called_alleles(gt) for gt in sample_gts.values())
            n_carriers = sum(1 for gt in sample_gts.values() if _has_alt_gt(gt))
            af = round(ac / float(total_an), 6) if total_an > 0 else 0.0
            supp_vec = "".join("1" if _has_alt_gt(sample_gts[sid]) else "0" for sid in sample_order)
            union_tools = sorted({t for m in members.values() for t in m["tools"]})

            rec.info["SVTYPE"] = svtype
            rec.info["SVLEN"] = -span if svtype == "DEL" else span
            rec.info["AC"] = ac
            rec.info["AN"] = total_an
            rec.info["AF"] = af
            rec.info["N_CARRIERS"] = n_carriers
            rec.info["SUPP"] = n_carriers
            rec.info["SUPP_VEC"] = supp_vec
            if union_tools:
                rec.info["TOOLS"] = ",".join(union_tools)
                rec.info["NUM_TOOLS"] = len(union_tools)
            else:
                rec.info["TOOLS"] = "UNKNOWN"
                rec.info["NUM_TOOLS"] = 0

            # Preserve Stage 7 breakpoint refinement INFO from anchor
            ainfo = anchor["info"]
            if ainfo["is_precise"]:
                rec.info["PRECISE"] = True
            elif ainfo["is_imprecise"]:
                rec.info["IMPRECISE"] = True
            for info_key, snap_key, cast_fn in [
                ("SV_REFINED", "sv_refined", str),
                ("ORIG_POS", "orig_pos", int),
                ("ORIG_END", "orig_end", int),
                ("SLACK_DIST", "slack_dist", int),
                ("SIZE_AWARE_DELTA", "size_aware_delta", int),
                ("REFINED_RECIP_OVERLAP", "refined_recip_overlap", float),
                ("REFINED_SIZE_SIM", "refined_size_sim", float),
                ("HOMLEN", "homlen", int),
                ("HOMSEQ", "homseq", str),
                ("INSLEN", "inslen", int),
                ("INSERTION", "insertion", str),
                ("MECH", "mech", str),
            ]:
                val = ainfo.get(snap_key)
                if val is not None and str(val) not in ("", "."):
                    try:
                        rec.info[info_key] = cast_fn(val)
                    except (ValueError, TypeError):
                        pass

            # Populate per-sample FORMAT matrix
            for sid in sample_order:
                s_obj = rec.samples[sid]
                s_obj["GT"] = sample_gts[sid]
                if sid not in members or not _has_alt_gt(sample_gts[sid]):
                    continue
                m = members[sid]
                if m["cn"] is not None:
                    s_obj["CN"] = int(m["cn"])
                s_obj["S_POS"] = int(m["pos"])
                s_obj["S_END"] = int(m["end"])
                if m["tools"]:
                    s_obj["TOOLS"] = ",".join(m["tools"])
                s_obj["CONCORDANCE"] = int(m["concordance"])
                if m["qual_norm"] is not None:
                    s_obj["QUAL_NORM"] = round(float(m["qual_norm"]), 2)
                if m["mean_qual_norm"] is not None:
                    s_obj["MEAN_QUAL_NORM"] = round(float(m["mean_qual_norm"]), 2)
                if m["best_tool"]:
                    s_obj["BEST_TOOL"] = m["best_tool"]
                if m["best_raw"] is not None:
                    s_obj["BEST_TOOL_RAW_SCORE"] = round(float(m["best_raw"]), 2)
                if m["best_metric"]:
                    s_obj["BEST_TOOL_METRIC"] = m["best_metric"]
                if m["omega"] is not None:
                    s_obj["OMEGA"] = round(float(m["omega"]), 3)
                if m["qc_tier"] is not None:
                    s_obj["QC_TIER"] = int(m["qc_tier"])
                for cname, (qs_f, oq_f, oas_s) in m["per_caller"].items():
                    if qs_f is not None:
                        s_obj[f"QS_{cname}"] = round(qs_f, 2)
                    if oq_f is not None:
                        s_obj[f"OQ_{cname}"] = round(oq_f, 2)
                    if oas_s:
                        s_obj[f"OAS_{cname}"] = oas_s

            out_vf.write(rec)

    if output_vcf.endswith(".gz"):
        pysam.tabix_compress(tmp_out, output_vcf, force=True)
        pysam.tabix_index(output_vcf, preset="vcf", force=True)
        if os.path.exists(tmp_out):
            os.remove(tmp_out)

    logging.info(
        f"Merged {len(sample_order)} samples into {len(clusters)} reciprocal-overlap "
        f"(>= {min_recip_overlap:.2f}) cohort CNV loci -> {output_vcf}"
    )


def main():
    args = parse_args()
    vcf_paths = _collect_input_paths(args)
    if not vcf_paths:
        sys.exit("Error: No input VCFs provided to merge_consensus_cohort.py.")
    merge_cohort_vcfs(
        vcf_paths=vcf_paths,
        output_vcf=args.output_vcf,
        min_recip_overlap=args.min_recip_overlap,
        min_sv_size=args.min_sv_size,
        sex_info_path=args.sex_info,
        genome_build=args.genome_build,
    )


if __name__ == "__main__":
    sys.exit(_cnv_run_diag(main, "merge_consensus_cohort.py"))
