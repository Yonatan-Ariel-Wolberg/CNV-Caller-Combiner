#!/usr/bin/env python3

"""
=================================================================================================
MODULE: Universal Multi-Population Allele Frequency Filtering & Rarity Gating Engine
REPOSITORY: CNV-Caller-Combiner
STAGE: Part 2, Phase 5, Stage 13 (Clinical Utility & Unaffected-Control Polymorphism Gating)
=================================================================================================

SCIENTIFIC RATIONALE & POPULATION GENETICS FOUNDATION:
-------------------------------------------------------------------------------------------------
In medical genetics and rare-disease diagnostics (DDD-UK, DDD-Africa, ClinGen, ACMG/AMP),
population allele frequency provides an orthogonal filter for segregating common benign copy
number polymorphisms (CNPs) from rare candidate pathogenic CNVs (Riggs et al., 2020; Richards
et al., 2015).

CRITICAL CLINICAL GENETICS SAFEGUARD (UNAFFECTED PARENTAL CONTROL BASELINE):
  Computing cohort-internal polymorphism frequencies across ascertained affected paediatric
  probands risks falsely discarding recurrent pathogenic NAHR microdeletions (such as
  22q11.2del, routinely carried by 6-10 / 505 affected children) as "common polymorphisms",
  and double-counting shared variants across multiplex families. When unaffected controls or
  parental pedigrees are supplied (--control-samples or --pedigree), Stage 13 computes internal
  polymorphism counts STRICTLY on the unaffected control cohort (e.g., the 736 unaffected
  DDD-Africa parents: 477 mothers and 259 fathers) while preserving unrelated trio founders
  (PAT=0, MAT=0) and deduplicating related non-founders within multiplex families, using a
  globally monotonic, non-decreasing ceiling (Equation 7.2):

      K_allowed(N_ctrl; alpha) = max(1, floor(alpha * N_ctrl))

  which eliminates the legacy N=99 -> 100 cliff and preserves private singletons at all N >= 1.
  Non-pseudoautosomal sex-chromosome loci apply sex-stratified allele numbers (Equation 7.3):
      AN_chrX = M_ctrl + 2 * F_ctrl,   AN_chrY = M_ctrl (excluding female chrY artifacts).
=================================================================================================
"""

import argparse
import contextlib
import gzip
import logging
import math
import os
import shutil
import sys
import tempfile

import numpy as np
import pandas as pd

# Attempt high-performance C-accelerated Tabix / VCF ingestion via pysam
try:
    import pysam
except ImportError:
    pysam = None

logging.basicConfig(level=logging.INFO, format='%(asctime)s - [%(levelname)s] - %(message)s')


# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    # Ensure sibling bin/ directory is on sys.path so lib.error_handling resolves under direct CLI calls
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
except Exception:
    # Standalone fallbacks when running outside the repository lib/ layout
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        """Write suppressed exception details to stderr when CNV_DEBUG is active."""
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        """Invoke the main callable directly when shared diagnostics are unavailable."""
        return fn() or 0
# ---------------------------------------------------------------------------

# Genome-build-aware pseudoautosomal regions (1-based inclusive coordinates)
GRCH38_PAR_REGIONS = {
    "X": [(10001, 2781479), (155701383, 156030895)],
    "Y": [(10001, 2781479), (56887903, 57217415)],
}

# Legacy GRCh37/hg19 PAR1 and PAR2 coordinates for older benchmark datasets
GRCH37_PAR_REGIONS = {
    "X": [(60001, 2699520), (154931044, 155260560)],
    "Y": [(10001, 2649520), (59034050, 59363566)],
}

# Recognised allele-frequency column and INFO-key names in external population BED/TSV tracks
NAMED_AF_HEADERS = {
    "af", "popmax_af", "af_popmax", "gnomad_af", "freq", "allele_freq",
    "allele_frequency", "maf", "pop_af",
}


def _resolve_par_table(genome_build="GRCh38"):
    """Select the PAR1/PAR2 coordinate lookup table matching GRCh37/hg19 or GRCh38/hg38."""
    gb = str(genome_build or "GRCh38").strip().lower()
    if "37" in gb or "19" in gb:
        return GRCH37_PAR_REGIONS
    return GRCH38_PAR_REGIONS


# =============================================================================
# MONOTONIC INTERNAL CARRIER CEILING (EQUATION 7.2)
# =============================================================================
# Why we define K_allowed(N_ref; alpha) = max(1, floor(alpha * N_ref)):
#   In underrepresented clinical cohorts (such as DDD-Africa), external European-
#   skewed catalogues (gnomAD-SV, DGV) omit many common African-ancestry benign
#   copy-number polymorphisms (CNPs) and capture-kit artefacts. Computing a
#   strictly cohort-internal frequency (IAF = AC / AN) removes local technical
#   artefacts and uncatalogued benign population CNPs without relying on external
#   Eurocentric databases.
#
#   Legacy threshold rules using round() or strict (< alpha) suffered from two
#   pathological boundary failures:
#     1. Small-cohort collapse (N_ref < 100 at alpha = 0.01): floor(0.01 * 50) = 0,
#        which would discard EVERY variant in a 50-sample pilot, including private
#        de novo singletons! The floor max(1, ...) protects singletons at all N >= 1.
#     2. The N = 99 -> 100 cliff: switching formulas discontinuously at N = 100
#        caused K_allowed to jump downwards as sample size increased.
#   Using max(1, floor(alpha * N_ref)) is globally monotonic non-decreasing for
#   all N_ref >= 1 and strictly bounds carrier frequency <= alpha for N >= 1/alpha.
# =============================================================================
def compute_max_allowed_carriers(n_ref, max_af=0.01):
    """
    Strictly monotonic, non-decreasing, non-collapsing carrier ceiling (Equation 7.2):

        K_allowed(N_ref; alpha) = max(1, floor(alpha * N_ref))

    Properties:
      - Monotonic non-decreasing for all integers N_ref >= 1 (zero N=99 -> 100 cliff).
      - Singleton-preserving floor K_allowed >= 1 for all N_ref >= 1 (never drops to 0).
      - Strictly enforces carrier prevalence <= alpha for all N_ref >= ceil(1 / alpha).
    """
    n_int = int(n_ref)
    if n_int < 1:
        raise ValueError(f"Reference cohort size n_ref must be >= 1, got {n_ref}")
    # Clamp negative thresholds to 0 while keeping the floor at 1 so private singletons always pass
    alpha = max(0.0, float(max_af))
    return max(1, int(np.floor(alpha * n_int)))


def _canonical_chrom(chrom):
    """Strip any leading 'chr' prefix and upper-case sex/mitochondrial contig tokens."""
    c = str(chrom).strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    return c.upper() if c.upper() in ("X", "Y", "M", "MT") else c


def normalize_svtype(svtype):
    """Normalise SV/CNV type string into canonical DEL, DUP, or upper-case token."""
    # Strip symbolic VCF angle brackets (e.g. <DEL>, <DUP>) before canonicalising
    s = str(svtype or "").strip().upper().replace("<", "").replace(">", "")
    if not s or s in (".", "NA", "NAN", "NONE"):
        return "CNV"
    if "DEL" in s or s == "LOSS":
        return "DEL"
    if "DUP" in s or s == "GAIN":
        return "DUP"
    return s


def svtypes_match(cand_svtype, ref_svtype):
    """Strict SVTYPE compatibility: DEL<->DEL/LOSS, DUP<->DUP/GAIN; never cross-match INS/INV/BND."""
    c_norm = normalize_svtype(cand_svtype)
    r_norm = normalize_svtype(ref_svtype)
    # Require exact normalised polarity equality so deletions never match duplications
    if c_norm in ("DEL", "DUP"):
        return r_norm == c_norm
    return r_norm == c_norm


# =============================================================================
# SEX-AWARE ALLOSOMAL DENOMINATOR & PAR1/PAR2 HANDLING (EQUATION 7.3)
# =============================================================================
# Why diploid 2 * N_ref fails on non-pseudoautosomal sex chromosomes:
#   - On autosomes (chr1-22) and the pseudoautosomal tips of chrX/chrY (PAR1 and
#     PAR2, where X and Y recombine freely as diploid homologues), every individual
#     carries two copies -> AN = 2 * N_ref.
#   - Outside PAR1/PAR2 on chrX: 46,XX females carry 2 X chromosomes while 46,XY
#     males are hemizygous and carry only 1 X chromosome:
#         AN_chrX = 1 * M_ctrl + 2 * F_ctrl
#     Using a naive 2 * N_ref denominator underestimates X-linked allele frequency
#     in male-heavy cohorts by up to 50%!
#   - Outside PAR1/PAR2 on chrY: only males carry a Y chromosome:
#         AN_chrY = M_ctrl
#     Females carry 0 copies (any female chrY call is a cross-mapping artefact).
#     If M_ctrl == 0 (all-female cohort), AN_chrY returns exact 0 (never clamped
#     to 1) so chrY variants are flagged untested rather than falsely excluded.
# =============================================================================
def is_par_region(chrom, start, end, genome_build="GRCh38", min_par_fraction=0.50):
    """
    Return True if >= min_par_fraction (default 50%) of interval [start, end]
    on chrX/chrY lies within PAR1 or PAR2 for the specified genome build.
    """
    c = _canonical_chrom(chrom)
    par_table = _resolve_par_table(genome_build)
    intervals = par_table.get(c, ())
    # Autosomes and mitochondrial contigs have no pseudoautosomal regions
    if not intervals:
        return False
    s_i = int(start)
    e_i = int(end)
    # Use 1-based inclusive length clamped at >= 1 bp to guard single-base/inverted bounds
    cnv_len = max(1, e_i - s_i + 1)
    total_par_ov = 0
    # Sum inclusive base-pair overlap across PAR1 and PAR2
    for ps, pe in intervals:
        ov = min(e_i, pe) - max(s_i, ps) + 1
        if ov > 0:
            total_par_ov += ov
    return (total_par_ov / float(cnv_len)) >= float(min_par_fraction)


def compute_allosomal_an(chrom, start, end, n_ref, n_males=None, n_females=None, genome_build="GRCh38"):
    """
    Compute sex-stratified allele number AN (Equation 7.3).

    Autosomes and PAR1/PAR2 return 2 * N_ref.
    Non-PAR chrX returns M + 2*F; non-PAR chrY returns M (0 when M == 0; never clamped to 1).
    """
    c = _canonical_chrom(chrom)
    # Apply hemizygous male / diploid female chromosome counts only outside PAR1/PAR2
    if c in ("X", "Y") and not is_par_region(c, start, end, genome_build=genome_build):
        if n_males is not None and n_females is not None:
            if c == "X":
                return max(0, int(n_males) + 2 * int(n_females))
            if c == "Y":
                return max(0, int(n_males))
    # Default diploid allele number for autosomes, PAR regions, or unknown sex composition
    return max(0, 2 * int(n_ref))


# =============================================================================
# GENOTYPE ALT-ALLELE COUNTING & HEMIZYGOUS MALE CAPPING
# =============================================================================
# Converts arbitrary VCF genotype encodings (phased '0|1', unphased '1/1',
# multi-allelic compound-het '1/2', half-missing '0/.', or symbolic 'HET'/'HOM')
# into exact alternate-allele dosage (0, 1, or 2):
#   - Reference ('0/0', '0|0', '0') and missing ('./.', '.') always return 0 so
#     uncalled or reference samples never inflate AC.
#   - On hemizygous male non-PAR chrX/chrY loci, diploid callers frequently emit
#     pseudo-diploid '1/1' calls. Setting is_hemizygous=True caps the count at
#     exactly 1 so male carriers match the AN_chrX = M + 2*F / AN_chrY = M scale
#     and can never push allele frequency above 1.0!
# =============================================================================
def count_gt_alleles(gt_str, is_hemizygous=False):
    """
    Return variant alt-allele count (0, 1, or 2) for a VCF genotype string.
    Reference ('0/0', '0|0', '0') and missing ('./.', '.|.', '.', '') genotypes return 0.
    Compound-het non-ref ('1/2') returns 2 (capped at 1 when is_hemizygous=True).
    """
    if gt_str is None:
        return 0
    s = str(gt_str).strip().upper()
    # Fast-reject explicit homozygous reference, half-missing ref, and missing genotypes
    if not s or s in (".", "./.", ".|.", "0", "0/0", "0|0", "0/.", "./0", "0|.", ".|0", "REF", "HOM_REF", "NA", "NAN", "NONE"):
        return 0
    # Handle symbolic text genotypes occasionally emitted by downstream tables
    if s in ("HOM", "HOM_ALT"):
        return 1 if is_hemizygous else 2
    if s == "HET":
        return 1

    # Split phased ('|') or unphased ('/') allele tokens and count non-reference alleles
    sep = "/" if "/" in s else ("|" if "|" in s else None)
    tokens = s.split(sep) if sep else [s]
    alt_count = 0
    for tok in tokens:
        t = tok.strip()
        if not t or t == ".":
            continue
        if t.isdigit():
            if int(t) > 0:
                alt_count += 1
        elif t not in ("0", "REF"):
            alt_count += 1
    if alt_count <= 0:
        return 0
    # Cap hemizygous male chrX/chrY calls at 1 allele so diploid callers cannot double-count AC
    if is_hemizygous:
        return 1
    return min(2, alt_count)


def parse_control_samples(control_samples_path):
    """
    Read unaffected control / parental sample IDs from a text/TSV file.

    Format: one sample ID per line (optional second column: FAMILY_ID for
    multiplex-family deduplication). Blank lines and '#' comments are ignored.
    """
    if not os.path.exists(control_samples_path):
        raise FileNotFoundError(f"Control samples file not found: {control_samples_path}")
    controls = set()
    sample_to_family = {}
    with open(control_samples_path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            # Ignore blank lines and shell-style comments
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            sid = parts[0].strip()
            # Skip optional header rows labelled SAMPLE/SAMPLE_ID/IID
            if sid.lower() in ("sample", "sample_id", "iid"):
                continue
            controls.add(sid)
            # Capture optional second column as family ID for multiplex deduplication
            if len(parts) >= 2:
                sample_to_family[sid] = parts[1].strip()
    return controls, sample_to_family


def parse_pedigree_detailed(ped_path):
    """
    Parse a standard 6-column PLINK pedigree file:
        FID  IID  PAT  MAT  SEX  PHENO

    PLINK coding:
      - PAT/MAT: '0' = founder (unrelated parent in trio/quad)
      - SEX:     1 = male ('M'), 2 = female ('F'), 0 = unknown
      - PHENO:   1 = unaffected control/parent, 2 = affected proband, 0/-9 = unknown

    Returns (controls, affected, sample_to_family, sample_to_sex, founders).
    """
    if not os.path.exists(ped_path):
        raise FileNotFoundError(f"Pedigree file not found: {ped_path}")
    controls = set()
    affected = set()
    sample_to_family = {}
    sample_to_sex = {}
    founders = set()
    with open(ped_path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            # Require at least the 6 standard PLINK PED columns
            if len(parts) < 6:
                continue
            fid, iid, pat, mat, sex, pheno = parts[:6]
            # Skip optional FID/IID header lines
            if fid.upper() == "FID" and iid.upper() == "IID":
                continue
            sample_to_family[iid] = fid
            # Record pedigree founders (no recorded parents) so unrelated parents count independently
            if pat in ("0", ".", "-") and mat in ("0", ".", "-"):
                founders.add(iid)
            # Map both numeric PLINK sex codes and textual M/F labels
            if sex in ("1", "M", "MALE", "m", "male"):
                sample_to_sex[iid] = "M"
            elif sex in ("2", "F", "FEMALE", "f", "female"):
                sample_to_sex[iid] = "F"
            # Separate unaffected parental controls (1) from affected probands (2)
            if pheno in ("1", "UNAFFECTED", "CONTROL", "unaffected", "control"):
                controls.add(iid)
            elif pheno in ("2", "AFFECTED", "CASE", "PROBAND", "affected", "case", "proband"):
                affected.add(iid)
    return controls, affected, sample_to_family, sample_to_sex, founders


def parse_pedigree(ped_path):
    """Backward-compatible 4-tuple wrapper around parse_pedigree_detailed."""
    controls, affected, sample_to_family, sample_to_sex, _founders = parse_pedigree_detailed(ped_path)
    return controls, affected, sample_to_family, sample_to_sex


def parse_sex_info(sex_info_path):
    """Parse two-column TSV (SampleID \\t M|F) into {sample_id: 'M'|'F'}."""
    if not os.path.exists(sex_info_path):
        raise FileNotFoundError(f"Sex info file not found: {sex_info_path}")
    sex_map = {}
    with open(sex_info_path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            sid = parts[0].strip()
            # Skip standard header rows
            if sid.lower() in ("sample", "sample_id", "sampleid", "iid"):
                continue
            # Normalise karyotype, PLINK numeric, and text sex tokens into 'M' or 'F'
            code = parts[1].strip().upper()
            if code in ("M", "MALE", "1", "XY"):
                sex_map[sid] = "M"
            elif code in ("F", "FEMALE", "2", "XX"):
                sex_map[sid] = "F"
    return sex_map


def _extract_cohort_sample_ids(cohort_vcf=None, samplesheet=None):
    """Extract exact cohort sample IDs from cohort VCF header or samplesheet."""
    # Prefer the cohort VCF #CHROM header because it reflects the exact genotyped sample set
    if cohort_vcf and os.path.exists(cohort_vcf):
        opener = gzip.open if str(cohort_vcf).endswith(".gz") else open
        with opener(cohort_vcf, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("#CHROM"):
                    cols = line.rstrip("\r\n").split("\t")
                    if len(cols) > 9:
                        return [c.strip() for c in cols[9:] if c.strip()]
                    break
    # Fall back to the first column of a CSV/TSV samplesheet while preserving input order
    if samplesheet and os.path.exists(samplesheet):
        seen = []
        seen_set = set()
        with open(samplesheet, "r", encoding="utf-8", errors="replace") as fh:
            for idx, line in enumerate(fh):
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                parts = s.split("\t") if "\t" in s else s.split(",")
                sid = parts[0].strip()
                if idx == 0 and sid.lower() in ("sample", "sampleid", "sample_id", "id", "iid"):
                    continue
                if sid and sid not in seen_set:
                    seen_set.add(sid)
                    seen.append(sid)
        if seen:
            return seen
    return None


def infer_total_samples_from_sources(cohort_vcf=None, samplesheet=None, df=None):
    """Dynamically determine total evaluated sample count N from VCF header, samplesheet, or TSV."""
    # Priority 1: count genotype columns after the 9 fixed VCF fields in #CHROM
    if cohort_vcf and os.path.exists(cohort_vcf):
        opener = gzip.open if str(cohort_vcf).endswith(".gz") else open
        with opener(cohort_vcf, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("#CHROM"):
                    cols = line.rstrip("\r\n").split("\t")
                    if len(cols) > 9:
                        return len(cols) - 9
                    break
    # Priority 2: count unique sample IDs listed in the workflow samplesheet
    if samplesheet and os.path.exists(samplesheet):
        seen = set()
        with open(samplesheet, "r", encoding="utf-8", errors="replace") as fh:
            for idx, line in enumerate(fh):
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                parts = s.split("\t") if "\t" in s else s.split(",")
                sid = parts[0].strip()
                if idx == 0 and sid.lower() in ("sample", "sampleid", "sample_id", "id", "iid"):
                    continue
                if sid:
                    seen.add(sid)
        if seen:
            return len(seen)
    # Priority 3: last-resort fallback to unique carrier IDs present in the variant TSV
    if df is not None and not df.empty and "SAMPLE" in df.columns:
        n_obs = df["SAMPLE"].astype(str).str.strip().nunique()
        if n_obs > 0:
            return int(n_obs)
    return None


def _extract_raw_info_token(record, key):
    """Read a raw key=value INFO entry from str(record) when pysam hides reserved/undeclared keys."""
    prefix = f"{key}="
    try:
        # Column 8 (index 7) holds the semicolon-delimited VCF INFO string
        cols = str(record).split("\t", 8)
        if len(cols) >= 8 and cols[7] and cols[7] != ".":
            for tok in cols[7].split(";"):
                if tok.startswith(prefix):
                    return tok[len(prefix):]
    except Exception:
        pass
    return None


def _extract_vcf_record_end(record):
    """Resolve 1-based end coordinate from INFO/END, raw INFO text, INFO/SVLEN, or record.stop."""
    # First inspect parsed INFO/END, guarding against tuple values and non-finite floats
    try:
        if "END" in record.info:
            val = record.info["END"]
            if isinstance(val, (tuple, list)):
                val = val[0] if val else None
            if val is not None:
                fv = float(val)
                if math.isfinite(fv):
                    return int(fv)
    except (KeyError, ValueError, TypeError, OverflowError):
        pass
    # htslib hides reserved INFO/END from record.info and may drift record.stop using SVLEN
    raw_end = _extract_raw_info_token(record, "END")
    if raw_end is not None:
        first_end = raw_end.split(",", 1)[0].strip()
        if first_end and first_end != ".":
            try:
                fv = float(first_end)
                if math.isfinite(fv):
                    return int(fv)
            except (ValueError, TypeError, OverflowError):
                pass
    # Fallback to POS + |SVLEN| when INFO/END is absent on symbolic structural variants
    try:
        if "SVLEN" in record.info:
            val = record.info["SVLEN"]
            if isinstance(val, (tuple, list)):
                val = val[0] if val else None
            if val is not None:
                fv = float(val)
                if math.isfinite(fv) and abs(int(fv)) > 0:
                    return int(record.pos) + abs(int(fv))
    except (KeyError, ValueError, TypeError, OverflowError):
        pass
    return int(record.stop)


def _extract_vcf_record_svtype(record):
    """Determine canonical SVTYPE from INFO/SVTYPE or symbolic ALT alleles without multiallelic bias."""
    info_t = ""
    # Prefer declared INFO/SVTYPE when populated
    try:
        if "SVTYPE" in record.info:
            val = record.info["SVTYPE"]
            if isinstance(val, (tuple, list)):
                val = val[0] if val else ""
            info_t = "" if val is None else val
    except (KeyError, ValueError):
        info_t = ""
    # Fall back to raw INFO parsing if SVTYPE was missing from the VCF header definitions
    if not info_t:
        raw_svt = _extract_raw_info_token(record, "SVTYPE")
        if raw_svt:
            info_t = raw_svt.split(",", 1)[0].strip()
    norm = normalize_svtype(info_t)
    if norm in ("DEL", "DUP"):
        return norm
    # Multi-allelic <DEL>,<DUP> decomposition guard: avoid silently biasing to alts[0] on mixed biallelic/multiallelic records
    if record.alts:
        alt_types = {normalize_svtype(a) for a in record.alts if a is not None} - {"", "CNV"}
        if len(alt_types) == 1:
            return next(iter(alt_types))
        if len(alt_types) > 1:
            return "CNV"
        return normalize_svtype(record.alts[0])
    return "CNV"


# =============================================================================
# PRE-IAF NON-VIABLE LIBRARY QUARANTINE (< 1.0x SEQUENCING FAILURE GUARD)
# =============================================================================
# Why < 1x failed libraries must be quarantined BEFORE IAF calculation:
#   A completely failed sequencing library (e.g. MeanDepth = 0.0x or 0.2x) lacks
#   reads across almost every exon in the capture panel. Read-depth CNV callers
#   interpret widespread 0x coverage as hundreds of spurious homozygous (1/1)
#   deletions across the genome.
#
#   If even 5-10 failed libraries remain in the cohort during Stage 13 IAF
#   clustering, their spurious 1/1 deletions overlap genuine rare pathogenic
#   deletions in healthy-depth probands — inflating CTRL_AC / INTERNAL_AF above
#   1% and POISONING real clinical diagnoses as "common polymorphisms"!
#   Quarantining < 1.0x libraries up-front strips their calls from the numerator
#   AND symmetrically deducts them from N_ref and AN in the denominator, as well
#   as excising their genotype columns from the rare output VCF.
# =============================================================================
def load_nonviable_samples_from_qc(qc_tsv_path, min_viable_depth=1.0):
    """
    Parse Stage 2 sample_qc_penalties.tsv or qc_summary.tsv (SampleID, MeanDepth, ...)
    and return (nonviable_sample_ids_set, all_qc_sample_ids_set, audit_rows) for libraries
    with MeanDepth < min_viable_depth (e.g. 0.0x sequencing failures that otherwise poison
    Stage 10/16 cohort-internal allele frequencies via spurious homozygous 1/1 deletions).
    """
    import csv as _csv
    nonviable = set()
    all_qc_samples = set()
    audit_rows = []
    if not qc_tsv_path or not os.path.exists(qc_tsv_path):
        return nonviable, all_qc_samples, audit_rows
    with open(qc_tsv_path, "r", encoding="utf-8", errors="replace") as fh:
        reader = _csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            return nonviable, all_qc_samples, audit_rows
        # Resolve flexible Stage 2 QC column headers case-insensitively
        col_map = {c.strip().lower(): c for c in reader.fieldnames if c}
        sid_col = col_map.get("sampleid") or col_map.get("sample_id") or col_map.get("sample")
        dep_col = col_map.get("meandepth") or col_map.get("mean_depth") or col_map.get("depth")
        br_col = col_map.get("targetbreadth10x") or col_map.get("breadth10x")
        om_col = col_map.get("omega")
        if not sid_col or not dep_col:
            return nonviable, all_qc_samples, audit_rows
        for row in reader:
            sid = (row.get(sid_col) or "").strip()
            raw_d = (row.get(dep_col) or "").strip()
            if not sid:
                continue
            all_qc_samples.add(sid)
            if not raw_d:
                continue
            try:
                depth = float(raw_d)
            except ValueError:
                continue
            # Quarantine libraries below the sequencing viability depth floor and log audit metadata
            if depth < float(min_viable_depth):
                nonviable.add(sid)
                audit_rows.append(
                    {
                        "sample_id": sid,
                        "mean_depth": depth,
                        "target_breadth_10x": (row.get(br_col) or "").strip() if br_col else "",
                        "omega": (row.get(om_col) or "").strip() if om_col else "",
                        "reason": f"NON_VIABLE_DEPTH({depth:.3f}x<{float(min_viable_depth):.2f}x)",
                    }
                )
    return nonviable, all_qc_samples, audit_rows


def load_exclude_samples_list(path):
    """Load newline/tab-delimited sample IDs (1st column) to exclude pre-IAF."""
    out = set()
    if not path or not os.path.exists(path):
        return out
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            tok = s.split()[0].strip()
            # Ignore optional header rows in exclusion manifests
            if tok.lower() in ("sample", "sample_id", "sampleid", "iid"):
                continue
            out.add(tok)
    return out


# =============================================================================
# EXACT 4-TUPLE VARIANT-KEY VCF SLICING (ELIMINATING bcftools -R/-T LEAKAGE)
# =============================================================================
# Why exact Python key matching replaces 'bcftools view -R / -T':
#   1. 'bcftools view -R regions.bed' emits a VCF record MULTIPLE TIMES whenever
#      two overlapping rare intervals hit the same site (corrupting variant counts).
#   2. 'bcftools view -T' matches purely by genomic coordinate overlap, ignoring
#      SVTYPE polarity: a rare <DEL> at chr1:10000-20000 would inadvertently leak
#      an excluded common <DUP> sitting at the exact same coordinates!
#   Matching on the exact 4-tuple (canonical_chrom, POS, END, canonical_SVTYPE)
#   with explicit deduplication guarantees 1-to-1 conservation between the rare
#   CSV table and the rare cohort VCF, while symmetrically stripping quarantined
#   non-viable sample columns and pruning sites left with zero remaining carriers.
# =============================================================================
def filter_vcf_by_rare_keys(
    input_vcf,
    rare_keys_tsv,
    output_vcf_gz,
    uncompressed_vcf=None,
    legacy_vcf_gz=None,
    exclude_samples=None,
):
    """
    Filter a cohort VCF strictly by exact passing variant keys (CHROM, POS, END, SVTYPE)
    loaded from rare_keys_tsv (output of --output-regions). Eliminates both -R duplicate
    emissions and -T --targets-overlap 1 leakage of excluded common/opposite-SVTYPE calls.
    When exclude_samples is supplied, non-viable library columns are stripped symmetrically
    and records left with zero remaining alt carriers are pruned.
    """
    # Fail loudly if pysam or either required input file is missing
    if pysam is None:
        raise RuntimeError("pysam is required for exact variant-key VCF filtering.")
    if not os.path.exists(input_vcf):
        raise FileNotFoundError(f"Input VCF not found: {input_vcf}")
    if not os.path.exists(rare_keys_tsv):
        raise FileNotFoundError(f"Rare regions/keys TSV not found: {rare_keys_tsv}")

    # Load exact 4-tuple (chrom, pos, end, svtype) keys and legacy 3-tuple coordinate keys
    exclude_set = {str(s).strip() for s in (exclude_samples or []) if str(s).strip()}
    typed_keys = set()
    coord_keys_legacy = set()
    with open(rare_keys_tsv, "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split("\t")
            if len(parts) < 3:
                continue
            if parts[1].lower() in ("pos", "start"):
                continue
            c_std = _canonical_chrom(parts[0])
            pos_i = int(parts[1])
            end_i = int(parts[2])
            if len(parts) >= 4 and parts[3].strip():
                typed_keys.add((c_std, pos_i, end_i, normalize_svtype(parts[3])))
            else:
                coord_keys_legacy.add((c_std, pos_i, end_i))

    # Normalise target output path to .gz and stage an atomic temporary uncompressed VCF in out_dir
    if output_vcf_gz.endswith(".gz"):
        final_gz = output_vcf_gz
    else:
        final_gz = output_vcf_gz + ".gz"

    out_dir = os.path.dirname(os.path.abspath(final_gz))
    os.makedirs(out_dir, exist_ok=True)
    fd, tmp_raw = tempfile.mkstemp(prefix=".filter_rare_tmp_", suffix=".vcf", dir=out_dir)
    os.close(fd)

    try:
        kept_records = []
        seen_rec_keys = set()
        with pysam.VariantFile(input_vcf) as in_vf:
            header = in_vf.header.copy()
            hdr_samples = list(header.samples)
            # Determine which VCF genotype columns survive pre-IAF non-viable sample exclusion
            active_exclude = exclude_set & set(hdr_samples)
            keep_indices = (
                [i for i, s in enumerate(hdr_samples) if s not in active_exclude]
                if active_exclude
                else None
            )
            # Capture header contig order so sorted output satisfies tabix indexing requirements
            contig_order = {name: idx for idx, name in enumerate(header.contigs)}
            # Build the sorted per-sample column strip mask and prune zero-carrier records
            for rec in in_vf:
                c_std = _canonical_chrom(rec.chrom)
                pos_i = int(rec.pos)
                end_i = _extract_vcf_record_end(rec)
                svt = _extract_vcf_record_svtype(rec)

                # Match strictly on SVTYPE-aware key first, falling back to legacy 3-column keys
                matched = (c_std, pos_i, end_i, svt) in typed_keys
                if not matched and coord_keys_legacy:
                    matched = (c_std, pos_i, end_i) in coord_keys_legacy
                if not matched:
                    continue

                # Prevent duplicate emission when an input VCF contains identical repeated lines
                dedup_key = (rec.chrom, pos_i, end_i, svt, rec.id)
                if dedup_key in seen_rec_keys:
                    continue
                seen_rec_keys.add(dedup_key)
                rec_line = str(rec)
                # Strip excluded sample columns and drop variants whose only carriers were excluded
                if keep_indices is not None:
                    rparts = rec_line.rstrip("\r\n").split("\t")
                    if len(rparts) > 9:
                        if not keep_indices:
                            continue
                        # Locate GT subfield within FORMAT so remaining carriers can be verified accurately
                        fmt_keys = rparts[8].split(":")
                        gt_idx = fmt_keys.index("GT") if "GT" in fmt_keys else -1
                        kept_vals = [rparts[9 + i] for i in keep_indices if (9 + i) < len(rparts)]
                        has_carrier = False
                        for sv in kept_vals:
                            if gt_idx >= 0:
                                sf = sv.split(":")
                                if gt_idx < len(sf) and count_gt_alleles(sf[gt_idx]) > 0:
                                    has_carrier = True
                                    break
                            elif sv not in ("./.", ".|.", ".", ""):
                                has_carrier = True
                                break
                        # Prune records left with zero alternate carriers after non-viable sample removal
                        if not has_carrier:
                            continue
                        rec_line = "\t".join(rparts[:9] + kept_vals) + "\n"
                if not rec_line.endswith("\n"):
                    rec_line += "\n"
                kept_records.append((contig_order.get(rec.chrom, 10**9), rec.chrom, pos_i, end_i, rec_line))

        # Sort surviving records in header contig + coordinate order before writing
        kept_records.sort(key=lambda x: (x[0], x[1], x[2], x[3]))
        hdr_lines = str(header).splitlines()
        out_hdr_lines = []
        # Rewrite the #CHROM header line to drop excluded samples and record a provenance meta-tag
        for hl in hdr_lines:
            if hl.startswith("#CHROM") and keep_indices is not None:
                out_hdr_lines.append(
                    f"##CNV_CALLER_COMBINER_PRE_IAF_NONVIABLE_QUARANTINE=excluded_samples={len(active_exclude)}"
                )
                hparts = hl.split("\t")
                if keep_indices:
                    out_hdr_lines.append("\t".join(hparts[:9] + [hdr_samples[i] for i in keep_indices]))
                else:
                    out_hdr_lines.append("\t".join(hparts[:8]))
            else:
                out_hdr_lines.append(hl)
        hdr_text = "\n".join(out_hdr_lines) + "\n"
        with open(tmp_raw, "w", encoding="utf-8") as out_fh:
            out_fh.write(hdr_text)
            for _, _, _, _, rec_line in kept_records:
                out_fh.write(rec_line)

        # Optionally emit an uncompressed copy for downstream tools expecting plain .vcf
        if uncompressed_vcf:
            os.makedirs(os.path.dirname(os.path.abspath(uncompressed_vcf)), exist_ok=True)
            if not (os.path.exists(uncompressed_vcf) and os.path.samefile(tmp_raw, uncompressed_vcf)):
                shutil.copy2(tmp_raw, uncompressed_vcf)

        # BGZF-compress and Tabix-index the filtered cohort VCF
        pysam.tabix_compress(tmp_raw, final_gz, force=True)
        pysam.tabix_index(final_gz, preset="vcf", force=True)

        # Optionally mirror both .vcf.gz and .tbi to a legacy filename alias
        if legacy_vcf_gz and not (os.path.exists(legacy_vcf_gz) and os.path.samefile(final_gz, legacy_vcf_gz)):
            os.makedirs(os.path.dirname(os.path.abspath(legacy_vcf_gz)), exist_ok=True)
            shutil.copy2(final_gz, legacy_vcf_gz)
            shutil.copy2(final_gz + ".tbi", legacy_vcf_gz + ".tbi")
    finally:
        # Always clean up the temporary staging VCF unless it aliases uncompressed_vcf
        if os.path.exists(tmp_raw):
            if not (uncompressed_vcf and os.path.exists(uncompressed_vcf) and os.path.samefile(tmp_raw, uncompressed_vcf)):
                os.remove(tmp_raw)

    logging.info(f"Exact rare-key VCF filter retained {len(kept_records)} unique records -> {final_gz}")
    return len(kept_records)


def parse_args():
    """
    Parses and sanitizes command-line arguments governing cohort size, unaffected control
    baselines, allele frequency thresholds, external reference population tracks, and
    exact rare-key VCF filtering.
    """
    parser = argparse.ArgumentParser(
        description="Filter cohort CNVs by unaffected-control internal AF (Eq. 7.2/7.3) and multi-population AF_POPMAX."
    )
    # Load optional CLI paths for exact-key VCF slicing, cohort TSVs, controls, and population tracks
    # Standalone exact variant-key VCF filtering mode (AUD-039)
    parser.add_argument('--filter-vcf-in', default=None,
                        help="Exact-key VCF filter mode: input cohort VCF (.vcf/.vcf.gz).")
    parser.add_argument('--rare-regions-in', default=None,
                        help="Exact-key VCF filter mode: rare_regions.tsv (CHROM, POS, END, SVTYPE).")
    parser.add_argument('--filter-vcf-out', default=None,
                        help="Exact-key VCF filter mode: output rare cohort VCF (.vcf.gz).")
    parser.add_argument('--uncompressed-vcf-out', default=None,
                        help="Optional uncompressed VCF copy path in exact-key filter mode.")
    parser.add_argument('--legacy-vcf-out', default=None,
                        help="Optional backward-compatibility .vcf.gz alias path in exact-key filter mode.")

    # Core input/output paths and rarity frequency cutoffs
    parser.add_argument('--input-tsv', default=None,
                        help="Path to flattened cohort variant TSV (CHROM, POS, END, SVTYPE, SAMPLE, GT).")
    parser.add_argument('--output-csv', default=None,
                        help="Path to write validated rare CNV CSV records (PASS_RARE).")
    parser.add_argument('--output-excluded-csv', default=None,
                        help="Optional path to write excluded common variants with exact exclusion drivers.")
    parser.add_argument('--output-regions', default=None,
                        help="Optional path to write exact passing rare CNV keys (CHROM, POS, END, SVTYPE).")
    # Cohort denominator inference sources and frequency / overlap thresholds
    parser.add_argument('--total-samples', type=int, default=None,
                        help="Total evaluated samples in cohort (N_cohort); auto-derived from --cohort-vcf/--samplesheet when omitted.")
    parser.add_argument('--cohort-vcf', default=None,
                        help="Optional cohort VCF used to dynamically infer total_samples from #CHROM header.")
    parser.add_argument('--samplesheet', default=None,
                        help="Optional samplesheet TSV used to dynamically infer total_samples when --total-samples is unset.")
    parser.add_argument('--max-af', type=float, default=0.01,
                        help="Maximum allowable internal control prevalence/AF (default: 0.01 / 1%%).")
    parser.add_argument('--max-pop-af', type=float, default=0.01,
                        help="Maximum allowable external population AF_POPMAX (default: 0.01 / 1%%).")
    parser.add_argument('--min-pop-overlap', type=float, default=0.50,
                        help="Minimum bilateral reciprocal overlap (min(ro1, ro2)) with external population CNVs (default: 0.50).")
    parser.add_argument('--genome-build', default='GRCh38',
                        help="Reference genome build for PAR1/PAR2 coordinates (GRCh38/hg38 or GRCh37/hg19; default: GRCh38).")

    # Unaffected parental control baseline & multiplex pedigree deduplication (Eq. 7.2 remediation)
    parser.add_argument('--control-samples', default=None,
                        help="Path to file listing unaffected parental/control sample IDs (optional 2nd col: FAMILY_ID). "
                             "When supplied, internal polymorphism frequencies are computed strictly on unaffected controls.")
    parser.add_argument('--pedigree', default=None,
                        help="Path to 6-column PLINK pedigree (.ped) file (FID IID PAT MAT SEX PHENO). "
                             "Identifies unaffected controls (PHENO=1), unrelated founders (PAT=0, MAT=0), multiplex families (FID), and sample sex.")
    parser.add_argument('--total-control-samples', type=int, default=None,
                        help="Explicit denominator N_ctrl for unaffected control cohort (e.g., 736 unaffected DDD-Africa parents). "
                             "Defaults to unique independent control units.")
    parser.add_argument('--sex-info', default=None,
                        help="Optional TSV (SAMPLE\\tM|F) for sex-stratified non-PAR chrX/chrY allele numbers (Eq. 7.3).")
    parser.add_argument('--no-deduplicate-families', action='store_true', default=False,
                        help="Disable multiplex-family deduplication when --pedigree or family IDs are provided.")

    # Pre-IAF non-viable library quarantine (prevents <1x failed libraries poisoning internal AF)
    parser.add_argument('--sample-qc-penalties', default=None,
                        help="Optional Stage 2 sample_qc_penalties.tsv or qc_summary.tsv (SampleID, MeanDepth) "
                             "used to quarantine non-viable (< --min-viable-depth) libraries BEFORE IAF calculation.")
    parser.add_argument('--exclude-samples', default=None,
                        help="Optional newline-delimited list of sample IDs to exclude BEFORE IAF calculation and VCF slicing.")
    parser.add_argument('--min-viable-depth', type=float, default=1.0,
                        help="Minimum mean target depth (x) required to participate in IAF baseline & rare output (default: 1.0).")
    parser.add_argument('--quarantine-nonviable-pre-iaf', action='store_true', default=False,
                        help="Enable pre-IAF exclusion of non-viable (< --min-viable-depth) samples from --sample-qc-penalties.")
    parser.add_argument('--output-nonviable-audit', default=None,
                        help="Optional TSV path logging non-viable libraries excluded prior to IAF calculation.")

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
    Fails loudly if an explicitly supplied manifest file does not exist.
    """
    pop_dict = {}

    # 1. Collect explicit named ancestral track flags (gnomAD and 1KGP LWK)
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

    # 2. Parse comma-separated NAME=PATH custom reference tracks
    if args.pop_tracks:
        for item in args.pop_tracks.split(','):
            if '=' in item:
                k, v = item.split('=', 1)
                k = k.strip().upper()
                v = v.strip()
                if k and v:
                    pop_dict[k] = v

    # 3. Load external subpopulation manifest (supports Nextflow staged basenames as fallback)
    if args.pop_tracks_manifest:
        if not os.path.exists(args.pop_tracks_manifest):
            raise FileNotFoundError(f"Population tracks manifest not found: {args.pop_tracks_manifest}")
        sep = '\t' if args.pop_tracks_manifest.endswith('.tsv') else ','
        m_df = pd.read_csv(args.pop_tracks_manifest, sep=sep)
        if not m_df.empty and len(m_df.columns) >= 2:
            col_name = m_df.columns[0]
            col_path = m_df.columns[1]
            for _, r in m_df.iterrows():
                k = str(r[col_name]).strip()
                v = str(r[col_path]).strip()
                if k and v:
                    # Handle Nextflow work-directory staging when manifest holds original absolute paths
                    if not os.path.exists(v) and os.path.exists(os.path.basename(v)):
                        v = os.path.basename(v)
                    pop_dict[k] = v

    return pop_dict


def _detect_bed_header_columns(fpath):
    """
    Inspect the first header line (starting with '#' or non-numeric col 2) of a BED/TSV track
    to detect named SVTYPE and AF column indices. Returns (has_header, svtype_idx, af_idx).
    """
    opener = gzip.open if str(fpath).endswith(".gz") else open
    try:
        with opener(fpath, "rt", encoding="utf-8", errors="replace") as fh:
            last_comment_cols = None
            first_data_cols = None
            # Peek past metadata '##' lines to capture the final '#' header and first non-comment row
            for line in fh:
                s = line.strip()
                if not s:
                    continue
                if s.startswith("##"):
                    continue
                if s.startswith("#"):
                    last_comment_cols = [c.lstrip("#").strip().lower() for c in s.split("\t")]
                    continue
                first_data_cols = [c.strip() for c in s.split("\t")]
                break
    except Exception:
        return False, None, None

    # Treat the first non-comment row as an uncommented header if column 2 is not an integer coordinate
    header_cols = None
    has_uncommented_header = False
    if first_data_cols and len(first_data_cols) >= 3:
        try:
            int(first_data_cols[1])
        except ValueError:
            header_cols = [c.lower() for c in first_data_cols]
            has_uncommented_header = True
    if header_cols is None and last_comment_cols:
        header_cols = last_comment_cols

    # Locate optional SVTYPE and AF columns strictly beyond the three mandatory BED coordinates
    svtype_idx = None
    af_idx = None
    if header_cols:
        for idx, col in enumerate(header_cols):
            if idx < 3:
                continue
            if svtype_idx is None and col in ("svtype", "sv_type", "type", "cnv_type", "cnv"):
                svtype_idx = idx
            if af_idx is None and (col in NAMED_AF_HEADERS or col.startswith("af_") or col.endswith("_af")):
                af_idx = idx
    return has_uncommented_header, svtype_idx, af_idx


def _extract_track_svtype_and_af(parts, svtype_idx=None, af_idx=None):
    """
    Extract (ref_svtype_or_None, af_float_or_None) from a BED/TSV row using explicit
    named columns or structured key=val tags — never blindly grabbing intermediate AC=1/score columns.
    """
    if len(parts) < 4:
        return None, None

    # Resolve reference SVTYPE from detected column index or standard 5-column BED col 4
    ref_svtype = None
    if svtype_idx is not None and svtype_idx < len(parts):
        ref_svtype = parts[svtype_idx]
    elif len(parts) >= 5:
        cand = str(parts[3]).strip().upper()
        if any(tok in cand for tok in ("DEL", "DUP", "LOSS", "GAIN", "INS", "INV", "BND", "CNV", "CPX", "MCNV")):
            ref_svtype = cand

    af_val = None
    # 1. Explicit named AF column from track header (bounded strictly to [0, 1])
    if af_idx is not None and af_idx < len(parts):
        try:
            v = float(parts[af_idx])
            if 0.0 <= v <= 1.0:
                af_val = v
        except (ValueError, TypeError):
            af_val = None
        return ref_svtype, af_val

    # 2. Structured INFO-style key=value pairs in columns 3+ (e.g., AF=0.04;SVTYPE=DEL)
    for field in parts[3:]:
        if "=" in str(field):
            for kv in str(field).split(";"):
                if "=" not in kv:
                    continue
                k, v = kv.split("=", 1)
                kl = k.strip().lower()
                if kl in ("svtype", "sv_type") and ref_svtype is None:
                    ref_svtype = v.strip()
                elif kl in NAMED_AF_HEADERS or kl.startswith("af_") or kl.endswith("_af"):
                    try:
                        # Take the maximum AF across any matching subpopulation key=value entries
                        fv = float(v.strip().split(",")[0])
                        if 0.0 <= fv <= 1.0 and (af_val is None or fv > af_val):
                            af_val = fv
                    except (ValueError, TypeError):
                        continue
    if af_val is not None:
        return ref_svtype, af_val

    # 3. Headerless standard tracks:
    #    - 4 columns: chrom, start, end, af
    #    - >=5 columns: chrom, start, end, svtype, [...,] af (strictly last column, never AC/score)
    raw_last = parts[-1]
    try:
        fv = float(raw_last)
        if 0.0 <= fv <= 1.0:
            af_val = fv
    except (ValueError, TypeError):
        af_val = None
    return ref_svtype, af_val


def load_population_tracks(path_dict):
    """
    Instantiates indexed Tabix handles or in-memory interval dataframes for external reference tracks.
    Fails loudly if any configured population track path does not exist.
    """
    track_objs = {}
    for pop_key, fpath in path_dict.items():
        if not fpath:
            continue
        if not os.path.exists(fpath):
            raise FileNotFoundError(f"Population reference track '{pop_key}' not found: {fpath}")
        has_header, svtype_idx, af_idx = _detect_bed_header_columns(fpath)
        loaded = False
        # Prefer C-accelerated Tabix random access when the track is bgzipped and .tbi-indexed
        if pysam is not None:
            try:
                tb = pysam.TabixFile(fpath)
                track_objs[pop_key] = {
                    "type": "tabix",
                    "obj": tb,
                    "svtype_idx": svtype_idx,
                    "af_idx": af_idx,
                }
                logging.info(f"Loaded Tabix index for subpopulation '{pop_key}' from {fpath}")
                loaded = True
            except Exception as _exc:
                _cnv_log_suppressed("filter_rare_cnvs.py:load_population_tracks", _exc)
        # Fall back to an in-memory DataFrame for unindexed plain-text or gzipped BED tracks
        if not loaded:
            df = pd.read_csv(
                fpath,
                sep='\t',
                comment='#',
                header=0 if has_header else None,
            )
            # Re-index columns positionally so downstream query_single_track uses uniform integer indices
            if has_header:
                df.columns = list(range(len(df.columns)))
            track_objs[pop_key] = {
                "type": "df",
                "obj": df,
                "svtype_idx": svtype_idx,
                "af_idx": af_idx,
            }
            logging.info(f"Loaded in-memory interval table for subpopulation '{pop_key}' ({len(df)} records) from {fpath}")
    return track_objs


# =============================================================================
# EXTERNAL MULTI-POPULATION AF_POPMAX QUERIES (TRACK & VCF)
# =============================================================================
# When external ancestral reference catalogues (e.g. gnomAD-SV AFR/NFE/SAS/EAS/
# AMR, 1000 Genomes LWK) are supplied alongside internal cohort controls, each
# candidate CNV is matched strictly under:
#   1. Bilateral reciprocal overlap: min(ov / L_cand, ov / L_ref) >= 50%,
#      stopping tiny focal exonic deletions from matching huge benign CNPs; and
#   2. Strict SVTYPE polarity parity (DEL <-> DEL/LOSS, DUP <-> DUP/GAIN),
#      ensuring a common duplication never masks a rare pathogenic deletion.
# AF_POPMAX is taken as the maximum frequency across ancestral subpopulations
# (excluding pooled 'ALL'/'GLOBAL'/'POPMAX' aggregates) so a benign polymorphism
# common in African ancestry (e.g. AF_AFR = 0.08, AF_NFE = 0.001) is correctly
# recognised and audited transparently via POPMAX_EXCLUSION_DRIVER.
# =============================================================================
def query_single_track(track_info, chrom, start, end, svtype, min_recip_overlap=0.50):
    """
    Queries an external subpopulation track and returns the maximum allele frequency
    among records matching BOTH bilateral reciprocal overlap (min(ro1, ro2) >= min_recip_overlap)
    and compatible SVTYPE (DEL<->DEL/LOSS, DUP<->DUP/GAIN).
    """
    if track_info is None:
        return 0.0

    # Try both bare and chr-prefixed contig names to handle mixed GRCh37/GRCh38 reference tracks
    chrom_clean = _canonical_chrom(chrom)
    q_chrs = [chrom_clean, f"chr{chrom_clean}"]
    cnv_start = int(start)
    cnv_end = int(end)
    cnv_len = max(1, cnv_end - cnv_start)
    svtype_idx = track_info.get("svtype_idx")
    af_idx = track_info.get("af_idx")
    max_af = 0.0

    # Branch 1: Tabix-indexed track query via pysam
    if track_info["type"] == "tabix":
        tb = track_info["obj"]
        for qc in q_chrs:
            try:
                for line in tb.fetch(qc, max(0, cnv_start - 1), cnv_end):
                    parts = line.strip().split('\t')
                    # Reject non-overlapping or invalid intervals before checking SVTYPE
                    if len(parts) < 4:
                        continue
                    try:
                        p_start = int(parts[1])
                        p_end = int(parts[2])
                    except ValueError:
                        continue
                    # Enforce bilateral reciprocal overlap so tiny exon calls never match Mb reference CNVs
                    p_len = max(1, p_end - p_start)
                    ov_len = min(cnv_end, p_end) - max(cnv_start, p_start)
                    if ov_len <= 0:
                        continue
                    ro1 = ov_len / float(cnv_len)
                    ro2 = ov_len / float(p_len)
                    if min(ro1, ro2) < float(min_recip_overlap):
                        continue
                    # Enforce SVTYPE polarity match before updating the peak subpopulation AF
                    ref_svtype, val = _extract_track_svtype_and_af(parts, svtype_idx=svtype_idx, af_idx=af_idx)
                    if ref_svtype is not None and not svtypes_match(svtype, ref_svtype):
                        continue
                    if val is not None and val > max_af:
                        max_af = val
                # Stop checking alternate contig prefix once a positive AF hit has been observed
                if max_af > 0.0:
                    break
            except (ValueError, KeyError):
                continue

    # Branch 2: In-memory DataFrame overlap scan for unindexed tracks
    elif track_info["type"] == "df":
        df = track_info["obj"]
        if df.empty or df.shape[1] < 4:
            return 0.0
        # Pre-filter to overlapping coordinate rows on the canonical chromosome before computing RO
        sub = df[
            (df[0].astype(str).apply(_canonical_chrom) == chrom_clean)
            & (pd.to_numeric(df[1], errors='coerce') < cnv_end)
            & (pd.to_numeric(df[2], errors='coerce') > cnv_start)
        ]
        for _, r in sub.iterrows():
            parts = [str(x) for x in r.tolist()]
            try:
                p_start = int(float(parts[1]))
                p_end = int(float(parts[2]))
            except (ValueError, TypeError):
                continue
            # Require bilateral reciprocal overlap >= min_recip_overlap and compatible SVTYPE
            p_len = max(1, p_end - p_start)
            ov_len = min(cnv_end, p_end) - max(cnv_start, p_start)
            if ov_len <= 0:
                continue
            ro1 = ov_len / float(cnv_len)
            ro2 = ov_len / float(p_len)
            if min(ro1, ro2) < float(min_recip_overlap):
                continue
            ref_svtype, val = _extract_track_svtype_and_af(parts, svtype_idx=svtype_idx, af_idx=af_idx)
            if ref_svtype is not None and not svtypes_match(svtype, ref_svtype):
                continue
            if val is not None and val > max_af:
                max_af = val

    return round(max_af, 5)


def parse_pop_vcfs(args):
    """
    Parses multi-population reference VCF declarations into a catalog dictionary.
    Fails loudly if any explicitly specified VCF path does not exist.
    """
    vcf_dict = {}
    # Parse comma-separated DB=PATH specifications (defaulting DB label to filename stem)
    if getattr(args, 'pop_vcfs', None):
        for item in args.pop_vcfs.split(','):
            item = item.strip()
            if not item:
                continue
            if '=' in item:
                k, v = item.split('=', 1)
                k = k.strip()
                v = v.strip()
            else:
                v = item
                k = os.path.basename(v).split('.')[0]
            if not os.path.exists(v):
                raise FileNotFoundError(f"Population reference VCF '{k}' not found: {v}")
            if k and v:
                vcf_dict[k] = v
    # Also honour the single --pop-vcf convenience flag with automatic gnomAD vs 1KGP labelling
    if getattr(args, 'pop_vcf', None):
        if not os.path.exists(args.pop_vcf):
            raise FileNotFoundError(f"Population reference VCF (--pop-vcf) not found: {args.pop_vcf}")
        db_label = "gnomAD"
        if "1kgp" in args.pop_vcf.lower() or "1000g" in args.pop_vcf.lower():
            db_label = "1KGP"
        vcf_dict.setdefault(db_label, args.pop_vcf)
    return vcf_dict


def query_multi_pop_vcf(pop_vcf_or_handle, db_label, chrom, start, end, svtype, min_recip_overlap=0.50):
    """
    Queries a multi-population reference VCF (open pysam.VariantFile handle or path)
    and extracts subpopulation allele frequencies (AF_afr, AFR_AF, etc.) strictly for
    variants satisfying bilateral reciprocal overlap (min(ro1, ro2) >= min_recip_overlap)
    and strict SVTYPE compatibility.
    """
    res = {}
    if pop_vcf_or_handle is None or pysam is None:
        return res

    chrom_clean = _canonical_chrom(chrom)
    q_chrs = [chrom_clean, f"chr{chrom_clean}"]
    cnv_start = int(start)
    cnv_end = int(end)
    cnv_len = max(1, cnv_end - cnv_start)
    # Exclude pooled/sex/count INFO suffixes so only true ancestral subpopulations drive AF_POPMAX
    aggregate_blacklist = {
        'ALL', 'GLOBAL', 'TOTAL', 'POPMAX', 'MAX', 'AN', 'AC', 'HOM', 'HET',
        'AF', 'MALE', 'FEMALE', 'XX', 'XY',
    }

    # Allow callers to pass either a reusable open VariantFile handle or a filesystem path
    own_handle = isinstance(pop_vcf_or_handle, (str, os.PathLike))
    if own_handle and not os.path.exists(pop_vcf_or_handle):
        raise FileNotFoundError(f"Population reference VCF not found: {pop_vcf_or_handle}")

    with contextlib.ExitStack() as stack:
        vf = stack.enter_context(pysam.VariantFile(pop_vcf_or_handle)) if own_handle else pop_vcf_or_handle
        for qc in q_chrs:
            try:
                for rec in vf.fetch(qc, max(0, cnv_start - 1), cnv_end):
                    # Verify bilateral reciprocal overlap and SVTYPE polarity against the reference call
                    rec_end = _extract_vcf_record_end(rec)
                    rec_len = max(1, rec_end - int(rec.pos))
                    ov_len = min(cnv_end, rec_end) - max(cnv_start, int(rec.pos))
                    if ov_len <= 0:
                        continue
                    ro1 = ov_len / float(cnv_len)
                    ro2 = ov_len / float(rec_len)
                    if min(ro1, ro2) < float(min_recip_overlap):
                        continue
                    v_type = _extract_vcf_record_svtype(rec)
                    if not svtypes_match(svtype, v_type):
                        continue
                    # Extract every ancestral subpopulation AF_* / *_AF / POP_AF_* INFO tag
                    for k, v in rec.info.items():
                        k_upper = k.upper()
                        subpop = None
                        if k_upper.startswith("POP_AF_"):
                            subpop = k_upper[len("POP_AF_"):]
                        elif k_upper.startswith("AF_"):
                            subpop = k_upper[len("AF_"):]
                        elif k_upper.endswith("_AF"):
                            subpop = k_upper[:-3]
                        if subpop and subpop not in aggregate_blacklist:
                            full_key = f"{db_label}_{subpop}"
                            try:
                                raw_v = v[0] if isinstance(v, (tuple, list)) else v
                                if raw_v is None:
                                    continue
                                val = float(raw_v)
                                # Retain the highest matching allele frequency per subpopulation
                                if 0.0 <= val <= 1.0:
                                    if full_key not in res or val > res[full_key]:
                                        res[full_key] = round(val, 5)
                            except (ValueError, TypeError):
                                continue
                if res:
                    break
            except (ValueError, KeyError):
                continue

    return res


# =============================================================================
# BILATERAL RECIPROCAL-OVERLAP COHORT CLUSTERING (RO >= 50%)
# =============================================================================
# Before computing cohort-internal recurrence (IAF), overlapping calls across
# samples must be grouped into shared polymorphism clusters without merging
# unrelated nested events (for example, a focal 2 kb single-exon deletion nested
# inside a 2 Mb syndromic deletion).
#
# Within each canonical (chromosome, SVTYPE) stratum:
#   - Intervals are sorted by ascending POS so a sweep-line scan can break early
#     as soon as pos_j >= end_i (eliminating unnecessary O(M^2) comparisons).
#   - Two intervals join the same cluster ONLY if bilateral reciprocal overlap
#     satisfies BOTH overlap / len_i >= 0.50 AND overlap / len_j >= 0.50.
#   - Deletions and duplications are stratified separately so opposite-polarity
#     events at the same locus never contaminate each other's frequency.
# =============================================================================
def cluster_cohort_cnvs(df):
    """
    Cluster overlapping cohort CNVs using bilateral reciprocal overlap (RO >= 50%),
    matching canonical CHROM and normalised SVTYPE. Returns a copy of df with integer CLUSTER_ID.
    """
    df = df.copy()
    df['CLUSTER_ID'] = -1
    # Canonicalise chromosome and SVTYPE into temporary grouping keys so chr1/1 and <DEL>/DEL cluster together
    df['_CHROM_STD'] = df['CHROM'].apply(_canonical_chrom)
    df['_SVTYPE_STD'] = df['SVTYPE'].apply(normalize_svtype)
    cluster_counter = 0

    # Sort by start coordinate within each (chrom, svtype) stratum to enable early sweep-line termination
    df_sorted = df.sort_values(by=['_CHROM_STD', '_SVTYPE_STD', 'POS', 'END'])
    groups = df_sorted.groupby(['_CHROM_STD', '_SVTYPE_STD'])
    for (_chrom, _svtype), group_df in groups:
        indices = group_df.index.tolist()
        intervals = group_df[['POS', 'END', 'SAMPLE']].values.tolist()

        for i in range(len(intervals)):
            idx_i = indices[i]
            # Skip intervals already absorbed into an earlier seed cluster
            if df.loc[idx_i, 'CLUSTER_ID'] != -1:
                continue

            current_cluster = cluster_counter
            cluster_counter += 1
            df.loc[idx_i, 'CLUSTER_ID'] = current_cluster

            pos_i, end_i, _sample_i = intervals[i]
            len_i = end_i - pos_i
            if len_i <= 0:
                continue

            # Sweep forward through overlapping candidate intervals on the same contig/SVTYPE
            for j in range(i + 1, len(intervals)):
                pos_j, end_j, _sample_j = intervals[j]
                # Since rows are start-sorted, no later interval can overlap [pos_i, end_i)
                if pos_j >= end_i:
                    break
                idx_j = indices[j]
                if df.loc[idx_j, 'CLUSTER_ID'] != -1:
                    continue

                len_j = end_j - pos_j
                if len_j <= 0:
                    continue

                # Assign to the seed cluster only when bilateral reciprocal overlap reaches >= 50%
                overlap_len = min(end_i, end_j) - max(pos_i, pos_j)
                if overlap_len > 0:
                    rec_i = overlap_len / float(len_i)
                    rec_j = overlap_len / float(len_j)
                    if rec_i >= 0.50 and rec_j >= 0.50:
                        df.loc[idx_j, 'CLUSTER_ID'] = current_cluster

    df = df.drop(columns=['_CHROM_STD', '_SVTYPE_STD'])
    return df


# =============================================================================
# UNAFFECTED PARENTAL KINSHIP DEDUPLICATION & COHORT RARITY ENGINE
# =============================================================================
# How kinship units prevent multiplex-family bias without discarding parents:
#   In trio/quad developmental-disorder cohorts (such as DDD-Africa), a family
#   typically contains an affected proband plus two UNRELATED unaffected parents
#   (mother and father, both carrying PAT=0, MAT=0 in the PLINK .ped file).
#   - Naive sample-level counting across all samples would:
#       (a) count recurrent pathogenic syndromes in affected probands (e.g.
#           22q11.2del in 6-10 / 505 children) as >1% "common polymorphisms"; and
#       (b) double-count benign familial CNPs shared across multiple siblings.
#   - Naive FID-level collapse of ALL members would erroneously collapse mother
#     and father (who are genetically unrelated founders!) into 1 unit, halving
#     the unaffected parental control denominator!
#   _resolve_kinship_unit solves both cleanly:
#     * Unrelated founders (PAT=0, MAT=0) receive distinct keys 'FID::FOUNDER::IID'
#       so both parents contribute independently to N_ctrl and AN_ctrl.
#     * Non-founder relatives sharing a family ID collapse to a single 'FID' unit.
# =============================================================================
def _resolve_kinship_unit(sid, sample_to_family, deduplicate_families, founder_samples=None):
    """
    Resolve independent kinship unit key for a control sample:
      - Unrelated pedigree founders (PAT=0, MAT=0 in PLINK .ped) in the same FID
        (e.g. mother and father of a trio) are preserved as independent units.
      - Non-founder relatives (e.g. siblings/offspring) sharing a family ID are
        collapsed into a single family unit to prevent multiplex inflation.
      - When no founder metadata is supplied (e.g. 2-col control_samples or direct
        sample_to_family dict), falls back to standard family-ID deduplication.
    """
    if not (deduplicate_families and sample_to_family):
        return sid
    fid = sample_to_family.get(sid)
    if not fid:
        return sid
    # Keep unrelated trio founders distinct within their shared family ID
    if founder_samples is not None and sid in founder_samples:
        return f"{fid}::FOUNDER::{sid}"
    return fid


def filter_cohort_cnvs(
    df,
    total_samples,
    max_af=0.01,
    max_pop_af=0.01,
    control_samples=None,
    total_control_samples=None,
    sample_to_family=None,
    deduplicate_families=True,
    sample_to_sex=None,
    pop_tracks=None,
    pop_vcfs=None,
    founder_samples=None,
    genome_build="GRCh38",
    min_pop_overlap=0.50,
    cohort_sample_ids=None,
    exclude_samples=None,
):
    """
    Core cohort rarity filtering engine (Equation 7.2 & Equation 7.3).

    When control_samples is provided, internal polymorphism recurrence is computed
    STRICTLY across the unaffected control cohort (preserving unrelated trio founders
    while deduplicating related non-founders) so recurrent pathogenic syndromes in
    affected probands (e.g. 22q11.2del in 6-10 / 505 DDD-Africa children) are NEVER
    discarded as common polymorphisms.

    When exclude_samples is provided (e.g. <1x non-viable sequencing-failure libraries),
    excluded samples are stripped from df AND symmetrically removed from reference
    denominators (control_set / cohort_sample_ids / n_ref) prior to clustering and IAF
    counting so failed libraries cannot poison internal carrier frequencies.

    Returns (passed_df, excluded_df, annotated_df).
    """
    pop_tracks = pop_tracks or {}
    pop_vcfs = pop_vcfs or {}
    sample_to_family = sample_to_family or {}
    sample_to_sex = sample_to_sex or {}

    # -------------------------------------------------------------------------
    # STEP 1: Pre-IAF Non-Viable Library Quarantine (< 1.0x Failed Libraries)
    # -------------------------------------------------------------------------
    # Remove variant rows belonging to quarantined non-viable libraries BEFORE
    # clustering or counting. Below, the identical exclude_set is subtracted from
    # control_set / cohort_sample_ids so numerator and denominator remain exact.
    exclude_set = {str(s).strip() for s in (exclude_samples or []) if str(s).strip()}
    if exclude_set:
        if not df.empty and "SAMPLE" in df.columns:
            df = df[~df["SAMPLE"].astype(str).str.strip().isin(exclude_set)].copy()

    # -------------------------------------------------------------------------
    # STEP 2: Reference Baseline & Sex-Stratified Denominator Construction
    # -------------------------------------------------------------------------
    # Preferred clinical mode (UNAFFECTED_CONTROL_BASELINE): compute IAF strictly
    # across unaffected parental / population controls so recurrent pathogenic
    # syndromes enriched in affected probands are never filtered out.
    # Fallback mode (COHORT_WIDE_FALLBACK): when no pedigree/control list exists,
    # compute IAF across all evaluated cohort samples (still excluding <1x fails).
    use_control_baseline = control_samples is not None
    raw_control_set = set(control_samples) if use_control_baseline else set()
    excluded_controls_n = len(raw_control_set & exclude_set) if use_control_baseline else 0
    control_set = (raw_control_set - exclude_set) if use_control_baseline else set()

    if use_control_baseline:
        # Group unaffected controls into independent kinship units for multiplex-safe denominators
        unit_to_members = {}
        for s in sorted(control_set):
            uk = _resolve_kinship_unit(s, sample_to_family, deduplicate_families, founder_samples=founder_samples)
            unit_to_members.setdefault(uk, []).append(s)

        if total_control_samples is not None:
            n_ref = max(1, int(total_control_samples) - excluded_controls_n)
        else:
            n_ref = max(1, len(unit_to_members))
        ref_mode = "UNAFFECTED_CONTROL_BASELINE"

        # Compute reference sex counts strictly across the SAME independent reference units
        # so AN_chrX = M_ref + 2*F_ref and AN_chrY = M_ref match the kinship-deduplicated numerator.
        if sample_to_sex:
            n_ref_males = 0
            n_ref_females = 0
            for uk, members in unit_to_members.items():
                # Unrelated founders have 1 member per unit; for collapsed multiplex families pick representative sex
                sexes = [sample_to_sex.get(m) for m in members if sample_to_sex.get(m) in ("M", "F")]
                if not sexes:
                    continue
                if "F" in sexes and "M" not in sexes:
                    n_ref_females += 1
                elif "M" in sexes and "F" not in sexes:
                    n_ref_males += 1
                else:
                    # Mixed-sex collapsed family unit without founder metadata: count first known sex
                    if sexes[0] == "M":
                        n_ref_males += 1
                    else:
                        n_ref_females += 1
            if n_ref_males == 0 and n_ref_females == 0:
                n_ref_males = n_ref_females = None
        else:
            n_ref_males = n_ref_females = None
    else:
        # Cohort-wide fallback when no unaffected parental/control list is supplied.
        # Deduct quarantined non-viable libraries symmetrically from total_samples.
        if cohort_sample_ids is not None:
            raw_cohort_set = set(cohort_sample_ids)
            excluded_in_cohort = len(raw_cohort_set & exclude_set)
            adj_cohort_ids = raw_cohort_set - exclude_set
            n_ref = max(1, int(total_samples) - excluded_in_cohort)
        else:
            adj_cohort_ids = None
            n_ref = max(1, int(total_samples) - len(exclude_set)) if exclude_set else int(total_samples)
        ref_mode = "COHORT_WIDE_FALLBACK"
        # Intersect sex_info with actual cohort sample IDs so external superset files never inflate AN
        if sample_to_sex:
            if adj_cohort_ids is not None:
                ref_sex_ids = adj_cohort_ids & set(sample_to_sex.keys())
            elif not df.empty and "SAMPLE" in df.columns and len(sample_to_sex) > n_ref:
                # Guard against superset sexinfo files inflating AN beyond total_samples
                obs_ids = set(df["SAMPLE"].astype(str).str.strip().unique())
                ref_sex_ids = (obs_ids & set(sample_to_sex.keys())) - exclude_set
            else:
                ref_sex_ids = set(sample_to_sex.keys()) - exclude_set
            n_ref_males = sum(1 for s in ref_sex_ids if sample_to_sex.get(s) == "M")
            n_ref_females = sum(1 for s in ref_sex_ids if sample_to_sex.get(s) == "F")
            if (n_ref_males + n_ref_females) == 0 or (n_ref_males + n_ref_females) > n_ref:
                if (n_ref_males + n_ref_females) > n_ref:
                    logging.warning(
                        f"sex_info contains {n_ref_males + n_ref_females} samples (> total_samples={n_ref}); "
                        f"falling back to diploid 2*N until exact cohort sample list is supplied."
                    )
                n_ref_males = n_ref_females = None
        else:
            n_ref_males = n_ref_females = None

    # Precompute the monotonic carrier ceiling K_allowed(N_ref; alpha) from Equation 7.2
    max_allowed_count = compute_max_allowed_carriers(n_ref, max_af=max_af)

    # Return schema-consistent empty DataFrames when no calls remain after sample quarantine
    if df.empty:
        empty_cols = [
            'CHROM', 'POS', 'END', 'SVTYPE', 'SAMPLE', 'GT',
            'COUNT', 'CTRL_CARRIER_COUNT', 'PROBAND_CARRIER_COUNT',
            'CTRL_AC', 'CTRL_AN', 'INTERNAL_CARRIER_FREQ', 'INTERNAL_ALLELE_FREQ',
            'INTERNAL_AF', 'IAF_BASELINE_MODE', 'AF_POPMAX', 'POPMAX_SUBPOPULATION',
            'EXCLUDING_SUBPOPULATIONS', 'POPMAX_EXCLUSION_DRIVER', 'FILTER_STATUS',
        ]
        empty = pd.DataFrame(columns=empty_cols)
        return empty.copy(), empty.copy(), empty.copy()

    # 3. Cluster cohort calls at >= 50% bilateral reciprocal overlap before counting recurrence
    df = cluster_cohort_cnvs(df)

    # Open all external multi-population VCFs ONCE via ExitStack (prevents per-cluster FD leak)
    cluster_rows = []
    all_subpops_discovered = set(pop_tracks.keys())

    with contextlib.ExitStack() as vcf_stack:
        open_pop_vcfs = {}
        for db_name, vcf_path in pop_vcfs.items():
            if not vcf_path:
                continue
            if not os.path.exists(vcf_path):
                raise FileNotFoundError(f"Population reference VCF '{db_name}' not found: {vcf_path}")
            if pysam is not None:
                open_pop_vcfs[db_name] = vcf_stack.enter_context(pysam.VariantFile(vcf_path))

        # 4. Evaluate internal recurrence and external AF_POPMAX for every CNV cluster
        for cid, grp in df.groupby('CLUSTER_ID'):
            c_chrom = grp['CHROM'].iloc[0]
            c_pos = int(grp['POS'].min())
            c_end = int(grp['END'].max())
            c_type = normalize_svtype(grp['SVTYPE'].iloc[0])
            chrom_clean = _canonical_chrom(c_chrom)
            # Determine whether this cluster lies on a non-PAR sex-chromosome segment
            is_non_par_sex = chrom_clean in ("X", "Y") and not is_par_region(
                c_chrom, c_pos, c_end, genome_build=genome_build
            )

            # Compute sex-stratified allele number AN (Equation 7.3)
            ctrl_an = compute_allosomal_an(
                c_chrom, c_pos, c_end,
                n_ref=n_ref, n_males=n_ref_males, n_females=n_ref_females,
                genome_build=genome_build,
            )

            seen_ref_units = {}
            seen_proband_samples = set()
            seen_all_samples = set()

            # Accumulate unique control kinship units (and max alt-allele dose per unit) vs probands
            for _, rec in grp.iterrows():
                sid = str(rec['SAMPLE']).strip()
                gt = str(rec.get('GT', '0/1'))
                sample_sex = sample_to_sex.get(sid)

                # Ignore non-carrier reference (0/0) or missing (./.) rows
                is_hemi = is_non_par_sex and (chrom_clean == "Y" or sample_sex == "M")
                alleles = count_gt_alleles(gt, is_hemizygous=is_hemi)
                if alleles <= 0:
                    continue

                seen_all_samples.add(sid)
                is_ref_sample = (sid in control_set) if use_control_baseline else True
                if is_ref_sample:
                    # Exclude female cross-mapping artifacts from non-PAR chrY counts (AN_Y counts males only)
                    if is_non_par_sex and chrom_clean == "Y" and sample_sex == "F":
                        continue
                    # When sex-stratified AN is active on non-PAR chrX/chrY, exclude unknown-sex controls
                    # from numerator CTRL_AC to match their exclusion from denominator CTRL_AN (guarantees AF <= 1.0)
                    if is_non_par_sex and n_ref_males is not None and n_ref_females is not None and sample_sex not in ("M", "F"):
                        continue
                    unit_key = _resolve_kinship_unit(
                        sid, sample_to_family, deduplicate_families, founder_samples=founder_samples
                    )
                    if unit_key not in seen_ref_units or alleles > seen_ref_units[unit_key]:
                        seen_ref_units[unit_key] = alleles
                else:
                    seen_proband_samples.add(sid)

            # Compute internal control carrier frequency and allele frequency with zero-denom guards
            ctrl_carrier_count = len(seen_ref_units)
            ctrl_ac = sum(seen_ref_units.values())
            proband_carrier_count = len(seen_proband_samples) if use_control_baseline else len(seen_all_samples)

            if is_non_par_sex and chrom_clean == "Y" and n_ref_males is not None:
                carrier_denom = n_ref_males
            else:
                carrier_denom = n_ref

            carrier_freq = round(ctrl_carrier_count / float(carrier_denom), 5) if carrier_denom > 0 else np.nan
            allele_freq = round(ctrl_ac / float(ctrl_an), 5) if ctrl_an > 0 else np.nan

            # Evaluate external reference subpopulations (strict bilateral RO >= min_pop_overlap & SVTYPE match)
            subpop_scores = {}
            for pop_name, track_info in pop_tracks.items():
                subpop_scores[pop_name] = query_single_track(
                    track_info, c_chrom, c_pos, c_end, c_type, min_recip_overlap=min_pop_overlap
                )
            for db_name, vf_handle in open_pop_vcfs.items():
                vcf_scores = query_multi_pop_vcf(
                    vf_handle, db_name, c_chrom, c_pos, c_end, c_type, min_recip_overlap=min_pop_overlap
                )
                for v_pop, v_af in vcf_scores.items():
                    if v_pop not in subpop_scores or v_af > subpop_scores[v_pop]:
                        subpop_scores[v_pop] = v_af
                    all_subpops_discovered.add(v_pop)

            # Identify all external subpopulations exceeding max_pop_af and determine AF_POPMAX driver
            exceeding_subpops = sorted(
                [(pop, af) for pop, af in subpop_scores.items() if af > max_pop_af],
                key=lambda x: x[1],
                reverse=True,
            )
            if subpop_scores:
                popmax_af = max(subpop_scores.values())
                top_pops = [p for p, af in subpop_scores.items() if abs(af - popmax_af) < 1e-9]
                top_pop_name = "; ".join(top_pops)
            else:
                top_pop_name = "NONE"
                popmax_af = 0.0

            # -----------------------------------------------------------------
            # STEP 4b: Dual Internal Rarity Gate (Autosomal + Sex-Stratified)
            # -----------------------------------------------------------------
            # Enforces BOTH allele frequency (IAF = AC / AN <= max_af) AND
            # carrier prevalence (K <= K_allowed(N_ref; max_af)) coherently:
            #   - Non-PAR chrY (AN = M): hemizygous, so AC == male carrier count;
            #     when M == 0 (all-female cohort, AN = 0), pass transparently
            #     rather than falsely excluding an untested locus.
            #   - Non-PAR chrX (AN = M + 2*F): cap AC against max(min_x_ac,
            #     floor(alpha * AN)) where min_x_ac = 2 if females exist (so a
            #     private singleton homozygous 1/1 female carrier is never lost
            #     in a small cohort) while also bounding K <= K_allowed(N_ref).
            #   - Autosomes & PAR1/PAR2 (AN = 2*N): preserve private singleton
            #     homozygotes (K = 1, AC = 2) while enforcing AC <= floor(alpha * AN)
            #     and K <= K_allowed(N_ref) for all larger cohorts.
            # -----------------------------------------------------------------
            if is_non_par_sex and n_ref_males is not None and n_ref_females is not None:
                if ctrl_an <= 0:
                    # Cannot exclude non-PAR chrY on 0 male controls (AN=0)
                    internal_pass = True
                    gate_metric_desc = f"AN=0 (untested on 0 males)"
                elif chrom_clean == "Y":
                    # Non-PAR chrY is hemizygous (AN = M), so AC equals male carrier count
                    max_allowed_ac = compute_max_allowed_carriers(ctrl_an, max_af=max_af)
                    internal_pass = (ctrl_ac <= max_allowed_ac)
                    gate_metric_desc = f"AC={ctrl_ac}/{ctrl_an}, AF={allele_freq:.4f} > {max_af:.4f}"
                else:
                    # Non-PAR chrX: enforce BOTH sex-stratified AF <= max_af AND carrier ceiling <= K_allowed(N_ref),
                    # preserving private singleton homozygous female carriers (AC=2, K=1) in small cohorts.
                    min_x_ac = 2 if n_ref_females > 0 else 1
                    max_allowed_ac = max(min_x_ac, int(np.floor(max(0.0, float(max_af)) * ctrl_an)))
                    internal_pass = (ctrl_ac <= max_allowed_ac) and (ctrl_carrier_count <= max_allowed_count)
                    gate_metric_desc = (
                        f"K={ctrl_carrier_count}/{n_ref} (CF={carrier_freq:.4f}), "
                        f"AC={ctrl_ac}/{ctrl_an} (AF={allele_freq:.4f}) > thresh({max_af:.4f})"
                    )
            else:
                # Diploid autosomes/PAR: preserve private singleton homozygotes (K=1, AC=2) while enforcing AF <= max_af
                max_allowed_ac = max(2, int(np.floor(max(0.0, float(max_af)) * ctrl_an))) if ctrl_an > 0 else 2
                internal_pass = (ctrl_carrier_count <= max_allowed_count) and (ctrl_ac <= max_allowed_ac)
                gate_metric_desc = (
                    f"K={ctrl_carrier_count}/{n_ref} (CF={carrier_freq:.4f} > {max_af:.4f}; "
                    f"AC={ctrl_ac}/{ctrl_an}, AF={allele_freq:.4f})"
                )

            # Combine internal cohort rarity and external multi-population AF_POPMAX gates.
            # Keeping external tracks optional and recording exact subpopulation drivers
            # guarantees full auditability when comparing African vs European frequencies.
            external_pass = (len(exceeding_subpops) == 0)

            drivers = []
            excluding_subpops_list = []

            # Map both internal and external gate failures into explicit human-readable audit categories
            if not internal_pass:
                gate_label = "INTERNAL_CONTROL_COHORT" if use_control_baseline else "INTERNAL_COHORT"
                drivers.append(f"{gate_label} ({gate_metric_desc})")
                excluding_subpops_list.append(gate_label)

            # Record every external subpopulation whose matched AF exceeded max_pop_af
            if not external_pass:
                for p, p_af in exceeding_subpops:
                    drivers.append(f"{p} (AF={p_af:.4f} > {max_pop_af:.4f})")
                    excluding_subpops_list.append(p)

            # Assign mutually exclusive FILTER_STATUS labels for downstream triage and reporting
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
                excluding_pops_str = "INTERNAL_CONTROL_COHORT" if use_control_baseline else "INTERNAL_COHORT"
            else:
                status = "PASS_RARE"
                excluding_pops_str = "NONE"
                if subpop_scores and popmax_af > 0.0:
                    driver = f"PASS (Max in {top_pop_name}: {popmax_af:.4f} <= {max_pop_af:.4f})"
                else:
                    driver = "PASS (Novel / Zero Overlap in Reference Catalogs)"

            # Emit one summary record per CNV cluster plus per-subpopulation AF_<POP> columns
            entry = {
                'CLUSTER_ID': cid,
                'COUNT': ctrl_carrier_count,
                'CTRL_CARRIER_COUNT': ctrl_carrier_count,
                'PROBAND_CARRIER_COUNT': proband_carrier_count,
                'CTRL_AC': ctrl_ac,
                'CTRL_AN': ctrl_an,
                'INTERNAL_CARRIER_FREQ': carrier_freq,
                'INTERNAL_ALLELE_FREQ': allele_freq,
                'INTERNAL_AF': allele_freq,
                'IAF_BASELINE_MODE': ref_mode,
                'AF_POPMAX': popmax_af,
                'POPMAX_SUBPOPULATION': top_pop_name,
                'EXCLUDING_SUBPOPULATIONS': excluding_pops_str,
                'POPMAX_EXCLUSION_DRIVER': driver,
                'FILTER_STATUS': status,
            }
            for p, score in subpop_scores.items():
                entry[f"AF_{p}"] = score
            cluster_rows.append(entry)

    # Zero-fill dynamically discovered VCF subpopulation AF columns across all clusters
    cluster_df = pd.DataFrame(cluster_rows)
    for p in all_subpops_discovered:
        col = f"AF_{p}"
        if col not in cluster_df.columns:
            cluster_df[col] = 0.0
        else:
            cluster_df[col] = cluster_df[col].fillna(0.0)

    # Broadcast cluster-level annotations back onto every individual sample call and partition pass/exclude
    annotated_df = pd.merge(df, cluster_df, on='CLUSTER_ID')
    passed_df = annotated_df[annotated_df['FILTER_STATUS'] == 'PASS_RARE'].copy()
    excluded_df = annotated_df[annotated_df['FILTER_STATUS'] != 'PASS_RARE'].copy()
    return passed_df, excluded_df, annotated_df


def main():
    """CLI entrypoint orchestrating exact-key VCF slicing or cohort rare-CNV frequency filtering."""
    args = parse_args()

    # =========================================================================
    # STAGE 13 EXECUTION DISPATCH (TWO COMPLEMENTARY PIPELINE MODES)
    # =========================================================================
    #   - Mode A (--filter-vcf-in): exact 4-tuple key VCF slicer invoked by
    #     FILTER_VCF_BY_RARE_REGIONS to emit the final BGZF/Tabix rare cohort
    #     VCF while stripping quarantined <1x libraries and zero-carrier sites.
    #   - Mode B (--input-tsv): full internal + multi-population rarity triage
    #     computing Equations 7.2 & 7.3, writing rare/excluded CSV audit tables
    #     and the exact-key regions TSV consumed by Mode A.
    # =========================================================================
    # Assemble pre-IAF non-viable sample exclusions (when explicitly enabled or --exclude-samples passed)
    exclude_samples = set()
    nonviable_audit_rows = []
    if args.exclude_samples:
        exclude_samples.update(load_exclude_samples_list(args.exclude_samples))
    if args.sample_qc_penalties and args.quarantine_nonviable_pre_iaf:
        nv_set, _qc_all, nv_rows = load_nonviable_samples_from_qc(
            args.sample_qc_penalties, min_viable_depth=args.min_viable_depth
        )
        exclude_samples.update(nv_set)
        nonviable_audit_rows.extend(nv_rows)
        if nv_set:
            logging.info(
                f"Pre-IAF sequencing-viability quarantine active (MeanDepth < {args.min_viable_depth:.2f}x): "
                f"excluding {len(nv_set)} non-viable library/libraries prior to IAF/VCF filtering."
            )

    # Mode A: Exact rare-key VCF filter mode (invoked by FILTER_VCF_BY_RARE_REGIONS)
    if args.filter_vcf_in:
        if not args.rare_regions_in or not args.filter_vcf_out:
            logging.error("--filter-vcf-in requires --rare-regions-in and --filter-vcf-out.")
            sys.exit(2)
        filter_vcf_by_rare_keys(
            input_vcf=args.filter_vcf_in,
            rare_keys_tsv=args.rare_regions_in,
            output_vcf_gz=args.filter_vcf_out,
            uncompressed_vcf=args.uncompressed_vcf_out,
            legacy_vcf_gz=args.legacy_vcf_out,
            exclude_samples=exclude_samples if exclude_samples else None,
        )
        return

    # Mode B: Cohort TSV rarity filtering; require input TSV and output rare CSV paths
    if not args.input_tsv or not args.output_csv:
        logging.error("--input-tsv and --output-csv are required.")
        sys.exit(2)
    if not os.path.exists(args.input_tsv):
        logging.error(f"Input TSV not found: {args.input_tsv}")
        sys.exit(1)

    control_samples = None
    sample_to_family = {}
    sample_to_sex = {}
    founder_samples = None

    # Load optional PLINK pedigree (.ped) for unaffected controls, founders, family IDs, and sex
    if args.pedigree:
        ped_ctrls, _ped_aff, ped_fam, ped_sex, ped_founders = parse_pedigree_detailed(args.pedigree)
        control_samples = set(ped_ctrls)
        sample_to_family.update(ped_fam)
        sample_to_sex.update(ped_sex)
        founder_samples = set(ped_founders)
        logging.info(
            f"Loaded PLINK pedigree {args.pedigree}: {len(ped_ctrls)} unaffected controls "
            f"({len(ped_ctrls & ped_founders)} unrelated founders), "
            f"{len(_ped_aff)} affected probands, {len(set(ped_fam.values()))} families."
        )

    # Merge any explicit unaffected control list on top of pedigree controls
    if args.control_samples:
        ctrl_ids, ctrl_fam = parse_control_samples(args.control_samples)
        if control_samples is None:
            control_samples = set(ctrl_ids)
        else:
            control_samples.update(ctrl_ids)
        sample_to_family.update(ctrl_fam)
        logging.info(f"Loaded unaffected control sample list {args.control_samples}: {len(ctrl_ids)} samples.")

    # Overlay explicit --sex-info overrides (e.g. Stage 2 inferred chromosomal sex) onto pedigree sex
    if args.sex_info:
        sample_to_sex.update(parse_sex_info(args.sex_info))

    # Load external subpopulation BED/TSV tracks and multi-population VCF catalogs
    pop_track_paths = assemble_population_paths(args)
    pop_tracks = load_population_tracks(pop_track_paths)
    pop_vcfs = parse_pop_vcfs(args)

    # Read flattened cohort variant TSV while preserving literal string genotypes (no NA coercion)
    try:
        df = pd.read_csv(args.input_tsv, sep='\t', names=['CHROM', 'POS', 'END', 'SVTYPE', 'SAMPLE', 'GT'], keep_default_na=False)
        # Drop optional header line if present in the input TSV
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

    # Resolve cohort denominator N from CLI flag, cohort VCF header, samplesheet, or control count
    total_samples = args.total_samples
    if total_samples is None or total_samples <= 0:
        inferred_n = infer_total_samples_from_sources(
            cohort_vcf=args.cohort_vcf,
            samplesheet=args.samplesheet,
            df=df,
        )
        if inferred_n is not None and inferred_n >= 1:
            total_samples = inferred_n
            logging.info(f"Dynamically inferred total_samples={total_samples} from cohort metadata.")
        elif control_samples is not None and len(control_samples) >= 1:
            total_samples = len(control_samples)
            logging.info(f"Defaulted total_samples={total_samples} from control_samples size.")
        elif df.empty:
            total_samples = 1
            logging.warning("Input TSV is empty and --total-samples was not specified; using N=1 placeholder.")
        else:
            logging.error("Critical error: --total-samples not provided and could not be inferred.")
            sys.exit(1)

    # Log the active IAF baseline mode and Equation 7.2 monotonic carrier ceiling
    deduplicate_families = not args.no_deduplicate_families
    if control_samples is not None:
        if args.total_control_samples is not None:
            n_ref = args.total_control_samples
        else:
            n_ref = max(1, len({
                _resolve_kinship_unit(s, sample_to_family, deduplicate_families, founder_samples=founder_samples)
                for s in control_samples
            }))
        max_allowed = compute_max_allowed_carriers(n_ref, max_af=args.max_af)
        logging.info(
            f"Unaffected Control Baseline Active: N_ctrl={n_ref} (family_dedup={deduplicate_families}). "
            f"Monotonic Carrier Ceiling K_allowed={max_allowed} (Carrier Freq <= {max_allowed/n_ref*100:.2f}%)."
        )
    else:
        max_allowed = compute_max_allowed_carriers(total_samples, max_af=args.max_af)
        logging.warning(
            f"No --control-samples or --pedigree supplied; running cohort-wide fallback on N={total_samples} "
            f"(K_allowed={max_allowed}). For ascertained disease cohorts (e.g. DDD-Africa), supply unaffected parental controls."
        )

    # Extract exact evaluated sample IDs to guard against superset sex-info files
    cohort_sample_ids = _extract_cohort_sample_ids(
        cohort_vcf=args.cohort_vcf,
        samplesheet=args.samplesheet,
    )

    # Run the core internal + external rarity filter
    passed_df, excluded_df, annotated_df = filter_cohort_cnvs(
        df=df,
        total_samples=total_samples,
        max_af=args.max_af,
        max_pop_af=args.max_pop_af,
        control_samples=control_samples,
        total_control_samples=args.total_control_samples,
        sample_to_family=sample_to_family,
        deduplicate_families=deduplicate_families,
        sample_to_sex=sample_to_sex,
        pop_tracks=pop_tracks,
        pop_vcfs=pop_vcfs,
        founder_samples=founder_samples,
        genome_build=args.genome_build,
        min_pop_overlap=args.min_pop_overlap,
        cohort_sample_ids=cohort_sample_ids,
        exclude_samples=exclude_samples if exclude_samples else None,
    )

    # Write optional pre-IAF non-viable library quarantine audit log
    if args.output_nonviable_audit:
        import csv as _csv
        with open(args.output_nonviable_audit, "w", encoding="utf-8", newline="") as afh:
            w = _csv.DictWriter(
                afh, fieldnames=["sample_id", "mean_depth", "target_breadth_10x", "omega", "reason"], delimiter="\t"
            )
            w.writeheader()
            for r in nonviable_audit_rows:
                w.writerow(r)

    logging.info("Allele Frequency Triage Audit:")
    logging.info(f"  - Total Evaluated Variant Records: {len(annotated_df)}")
    logging.info(f"  - Passed Rare Candidate CNVs:     {len(passed_df)} ({len(passed_df)/max(1,len(annotated_df))*100:.1f}%)")
    logging.info(f"  - Excluded Common Polymorphisms:   {len(excluded_df)} ({len(excluded_df)/max(1,len(annotated_df))*100:.1f}%)")

    # Export passing rare calls, optional excluded audit CSV, and deduplicated exact-key regions TSV
    passed_df.to_csv(args.output_csv, index=False)
    if args.output_excluded_csv:
        excluded_df.to_csv(args.output_excluded_csv, index=False)
    if args.output_regions:
        if not passed_df.empty:
            regions_df = passed_df[['CHROM', 'POS', 'END', 'SVTYPE']].copy()
            regions_df['SVTYPE'] = regions_df['SVTYPE'].apply(normalize_svtype)
            regions_df = regions_df.drop_duplicates()
            regions_df.to_csv(args.output_regions, sep='\t', header=False, index=False)
        else:
            # Always create an empty file when zero variants pass so downstream Nextflow channels stay satisfied
            open(args.output_regions, 'w').close()


if __name__ == '__main__':
    __import__("sys").exit(_cnv_run_diag(main, "filter_rare_cnvs.py"))
