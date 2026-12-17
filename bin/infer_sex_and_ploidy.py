#!/usr/bin/env python3
"""
infer_sex_and_ploidy.py

Infers sample genetic sex and sex-chromosome ploidy (46,XX, 46,XY, 45,X Turner,
47,XXX Triple-X, 47,XXY Klinefelter, 47,XYY Jacob's, 48,XXXY, 48,XXYY) using
capture-target-footprint-normalised read/coverage densities (Equation 3.8):

    R_X = (N_chrX / L_chrX^target) / rho_auto^target
    R_Y = (N_chrY / L_chrY^target) / rho_auto^target
    rho_auto^target = (sum_{c=1}^{22} N_c) / (sum_{c=1}^{22} L_c^target)

Supports:
  1. Direct on-target base coverage tables (--bedcov-files / --bedcov-dir), e.g.,
     samtools bedcov or SAMTOOLS_QC_BAM *.per_probe_depth.txt (recommended:
     immune to off-target WES background reads across all capture kits).
  2. samtools idxstats summaries (--idxstats-files / --idxstats-dir) paired with
     --target-bed (capture target BED footprint normalisation, with optional
     --on-target-fraction adjustment for legacy kits with substantial off-target
     background) and backward-compatible contig-length fallback when --target-bed
     is omitted.

Outputs:
  cohort_sex_and_ploidy.tsv
  clamms_sexinfo.tsv (ready for CLAMMS --sexinfo)
"""

import argparse
import glob
import os
import statistics
import sys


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

# Pseudoautosomal regions (0-based half-open BED coordinates) per genome build.
# Excluded in on-target bedcov mode because PAR1/PAR2 behave as diploid autosomes in both sexes.
PAR_REGIONS = {
    "GRCh38": {
        "X": [(10000, 2781479), (155701382, 156030895)],
        "Y": [(10000, 2781479), (56887902, 57217415)],
    },
    "GRCh37": {
        "X": [(60000, 2699520), (154931043, 155260560)],
        "Y": [(10000, 2649520), (59034049, 59363566)],
    },
}
# Default PAR table used when a build label is absent or unrecognised.
GRCH38_PAR_REGIONS = PAR_REGIONS["GRCh38"]

# Canonical human autosomes used to compute the diploid baseline coverage density rho_auto.
AUTOSOME_KEYS = tuple(str(i) for i in range(1, 23))


def normalize_chrom(contig):
    """Canonicalise chromosome label ('chrX' -> 'X', 'chr1' -> '1')."""
    # Strip any 'chr' prefix and uppercase sex/mitochondrial contigs for cross-tool consistency.
    c = str(contig).strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    return c.upper() if c.upper() in ("X", "Y", "M", "MT") else c


def _overlaps_par(chrom_key, start, end, genome_build="GRCh38"):
    """Return True if [start, end) overlaps PAR1 or PAR2 on chrX/chrY for the specified build."""
    build_pars = PAR_REGIONS.get(genome_build, GRCH38_PAR_REGIONS)
    # Test strict half-open overlap against both PAR1 and PAR2 boundaries.
    for ps, pe in build_pars.get(chrom_key, ()):
        if start < pe and end > ps:
            return True
    return False


def parse_target_bed_footprints(bed_path, exclude_par=True, genome_build="GRCh38"):
    """
    Compute merged (non-overlapping) capture target footprint lengths L_c^target
    per canonical chromosome ('1'..'22', 'X', 'Y') from a capture BED file.

    Overlapping tiled baits are merged per chromosome before summing lengths so
    replicated probes are never double-counted. When exclude_par=True, PAR1/PAR2
    intervals on chrX and chrY are excluded so allosomal ratios reflect strictly
    non-pseudoautosomal dosage (use exclude_par=False when normalising whole-contig
    idxstats counts that include PAR).
    """
    # Collect valid positive-length BED intervals grouped by canonical chromosome key.
    intervals_by_chr = {}
    with open(bed_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            # Fall back to whitespace splitting for non-tab capture target BEDs.
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                parts = line.strip().split()
            if len(parts) < 3:
                continue
            chrom = normalize_chrom(parts[0])
            # Skip malformed coordinate lines and empty/inverted spans.
            try:
                start = int(parts[1])
                end = int(parts[2])
            except ValueError:
                continue
            if end <= start:
                continue
            # Exclude pseudoautosomal baits when requested so non-PAR dosage stays unbiased.
            if exclude_par and _overlaps_par(chrom, start, end, genome_build=genome_build):
                continue
            intervals_by_chr.setdefault(chrom, []).append((start, end))

    # Merge overlapping or abutting intervals per chromosome so tiled baits are counted once.
    footprints = {}
    for chrom, ivs in intervals_by_chr.items():
        ivs.sort()
        merged_len = 0
        cur_s, cur_e = ivs[0]
        # Sweep start-sorted intervals and extend the active span across overlaps.
        for s, e in ivs[1:]:
            if s <= cur_e:
                if e > cur_e:
                    cur_e = e
            else:
                merged_len += cur_e - cur_s
                cur_s, cur_e = s, e
        # Accumulate the final active span for this chromosome.
        merged_len += cur_e - cur_s
        footprints[chrom] = merged_len
    return footprints


def parse_idxstats(idxstats_path):
    """Parse a samtools idxstats file and return contig lengths and mapped reads."""
    # Extract contig length (col 2) and mapped read count (col 3) from standard idxstats output.
    data = {}
    with open(idxstats_path, "r", encoding="utf-8") as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 3:
                contig = parts[0]
                length = int(parts[1])
                mapped = int(parts[2])
                data[contig] = {"length": length, "mapped": mapped}
    return data


def parse_bedcov_or_probe_depth(depth_path, exclude_par=True, genome_build="GRCh38"):
    """
    Parse samtools bedcov output or SAMTOOLS_QC_BAM *.per_probe_depth.txt and
    aggregate exact on-target cumulative base coverage and non-overlapping
    target footprint length per chromosome.

    - Headered *.per_probe_depth.txt: resolves Total_Per_Base_Depth (or
      Average_Probe_Depth/Mean_Depth * length) explicitly by column header.
    - Raw headerless samtools bedcov (3/4/5/6+ col BED): reads cumulative base
      coverage strictly from the final appended column parts[-1] (never BED score).
    - Overlapping tiled baits are trimmed/deduplicated per chromosome so replicated
      probes are never double-counted.

    Returns contig_data dict keyed by canonical chromosome ('1'..'22', 'X', 'Y')
    with {'length': L_c^target, 'mapped': cumulative_base_coverage}.
    """
    intervals_by_chr = {}
    total_depth_idx = None
    mean_depth_idx = None
    header_checked = False

    with open(depth_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            # Require at least chrom, start, end, and one coverage column.
            if len(parts) < 4:
                continue
            # Inspect the first non-comment line once to detect headered probe-depth files.
            if not header_checked:
                header_checked = True
                p0_l = parts[0].strip().lower()
                p1_l = parts[1].strip().lower()
                if p0_l in ("chr", "chrom", "chromosome") or p1_l in ("start", "pos"):
                    for i, col in enumerate(parts):
                        cl = col.strip().lower()
                        if cl in ("total_per_base_depth", "total_depth", "base_depth", "sum_depth"):
                            total_depth_idx = i
                        elif cl in ("average_probe_depth", "mean_depth", "avg_depth"):
                            mean_depth_idx = i
                    # Fall back to column 5 (or final column) if headers use custom naming.
                    if total_depth_idx is None and mean_depth_idx is None:
                        total_depth_idx = 4 if len(parts) >= 5 else (len(parts) - 1)
                    continue

            # Extract canonical chromosome key and guard zero-width intervals.
            chrom = normalize_chrom(parts[0])
            try:
                start = int(parts[1])
                end = int(parts[2])
            except ValueError:
                continue
            length = max(0, end - start)
            if length == 0:
                continue
            # Exclude PAR1/PAR2 targets on chrX/chrY when requested to keep allosomal ratios sharp.
            if exclude_par and _overlaps_par(chrom, start, end, genome_build=genome_build):
                continue

            # Extract cumulative base coverage from total-depth column, mean*length, or raw bedcov tail.
            cov_val = None
            if total_depth_idx is not None and total_depth_idx < len(parts):
                try:
                    cov_val = float(parts[total_depth_idx])
                except ValueError:
                    cov_val = None
            elif mean_depth_idx is not None and mean_depth_idx < len(parts):
                # Multiply mean probe depth by probe span to reconstruct total covered bases.
                try:
                    cov_val = float(parts[mean_depth_idx]) * length
                except ValueError:
                    cov_val = None
            else:
                # Raw samtools bedcov always appends total base coverage as the final column.
                try:
                    cov_val = float(parts[-1])
                except ValueError:
                    continue

            # Drop targets whose coverage cell could not be parsed as a finite float.
            if cov_val is None:
                continue

            intervals_by_chr.setdefault(chrom, []).append((start, end, cov_val))

    # Deduplicate overlapping tiled baits per chromosome by sorting widest-first at tied starts.
    agg = {}
    for chrom, ivs in intervals_by_chr.items():
        ivs.sort(key=lambda x: (x[0], -x[1]))
        merged_len = 0
        merged_cov = 0.0
        cur_end = -1
        for start, end, cov_val in ivs:
            if end <= cur_end:
                # Completely contained within previous interval: skip to avoid double-counting.
                continue
            if start < cur_end:
                # Partially overlapping bait: retain non-overlapping tail proportionally.
                eff_len = end - cur_end
                frac = eff_len / float(end - start)
                merged_len += eff_len
                merged_cov += cov_val * frac
            else:
                # Disjoint bait: accumulate its full length and cumulative base coverage.
                merged_len += (end - start)
                merged_cov += cov_val
            cur_end = end
        # Record per-chromosome aggregate only when positive target span exists.
        if merged_len > 0:
            agg[chrom] = {"length": merged_len, "mapped": merged_cov}
    return agg


def _lookup_contig(contig_data, canonical_key):
    """Retrieve (mapped, contig_length) for canonical chromosome key ('1', 'X', 'Y')."""
    # Check bare, 'chr'-prefixed, and uppercase 'CHR'-prefixed dictionary keys in order.
    for candidate in (canonical_key, f"chr{canonical_key}", f"CHR{canonical_key}"):
        if candidate in contig_data:
            return float(contig_data[candidate]["mapped"]), float(contig_data[candidate]["length"])
    return 0.0, 0.0


def _effective_denominator(target_len, auto_target_len, contig_len, auto_contig_len, on_target_fraction):
    """
    Compute capture-target-normalised denominator L_c^eff.

    When on_target_fraction == 1.0 (default: on-target bedcov counts or
    target-footprint normalisation), L_c^eff = L_c^target exactly.
    When raw idxstats includes off-target genomic background (0 < f_on < 1),
    blends L_c^target with off-target contig share scaled to target units so
    euploid 46,XX females remain anchored at R_X = 1.00 across legacy and
    high-specificity capture kits alike.
    """
    # Clamp on_target_fraction into [0, 1] and short-circuit when pure target normalisation applies.
    f_on = min(1.0, max(0.0, float(on_target_fraction)))
    if f_on >= 1.0 or auto_contig_len <= 0.0 or contig_len <= 0.0:
        return float(target_len)
    # Blend target footprint with scaled whole-contig background share for legacy idxstats runs.
    return f_on * float(target_len) + (1.0 - f_on) * float(contig_len) * (float(auto_target_len) / float(auto_contig_len))


def compute_allosomal_ratios(contig_data, target_footprints=None, on_target_fraction=1.0):
    """
    Compute autosomal-normalised allosomal dosage ratios (R_X, R_Y) under
    Equation 3.8 using capture target footprint lengths L_c^target when provided.
    """
    auto_mapped = 0.0
    auto_contig_len = 0.0
    auto_target_len = 0.0

    # Aggregate mapped bases/reads and footprint lengths across all 22 autosomes.
    for key in AUTOSOME_KEYS:
        m_val, c_len = _lookup_contig(contig_data, key)
        auto_mapped += m_val
        auto_contig_len += c_len
        if target_footprints is not None:
            auto_target_len += float(target_footprints.get(key, 0.0))

    # Select capture-target footprint denominator whenever a valid target BED was supplied.
    use_targets = target_footprints is not None and auto_target_len > 0.0
    auto_denom = auto_target_len if use_targets else auto_contig_len

    # Guard against empty alignments or zero-length autosome baselines.
    if auto_denom <= 0.0 or auto_mapped <= 0.0:
        return 0.0, 0.0, False

    # Compute autosomal baseline coverage density rho_auto^target (Equation 3.8).
    rho_auto = auto_mapped / auto_denom

    # ChrX ratio — guard missing allosomal target footprint / contig length (Eq. 3.8).
    x_mapped, x_contig_len = _lookup_contig(contig_data, "X")
    if use_targets:
        x_target_len = float(target_footprints.get("X", 0.0))
        if x_target_len <= 0.0:
            return 0.0, 0.0, False
        x_denom = _effective_denominator(x_target_len, auto_target_len, x_contig_len, auto_contig_len, on_target_fraction)
    else:
        x_denom = x_contig_len
    # Refuse to divide by zero when chrX is unrepresented in the alignment or capture BED.
    if x_denom <= 0.0:
        return 0.0, 0.0, False
    x_density = x_mapped / x_denom
    x_ratio = x_density / rho_auto

    # ChrY ratio — return invalid (UNKNOWN) when chrY is unbaited/absent rather than
    # coercing y_density = 0.0 (which misclassifies 46,XY males as 45,X on chrY-free panels).
    y_mapped, y_contig_len = _lookup_contig(contig_data, "Y")
    if use_targets:
        y_target_len = float(target_footprints.get("Y", 0.0))
        if y_target_len <= 0.0:
            return 0.0, 0.0, False
        y_denom = _effective_denominator(y_target_len, auto_target_len, y_contig_len, auto_contig_len, on_target_fraction)
    else:
        y_denom = y_contig_len
    if y_denom <= 0.0:
        return 0.0, 0.0, False
    # Normalise chrY target density against autosomal diploid baseline rho_auto.
    y_density = y_mapped / y_denom
    y_ratio = y_density / rho_auto

    return x_ratio, y_ratio, True


def classify_sex_and_ploidy(
    x_ratio,
    y_ratio,
    sample_id,
    male_ry_ref=0.50,
    y_presence_threshold=0.05,
    x_low_threshold=0.25,
    x_mid_threshold=0.75,
    x_high_threshold=1.25,
    y_trisomy_multiplier=1.50,
):
    """
    Mutually exclusive, exhaustive karyotypic sex and sex-chromosome aneuploidy
    decision classifier with explicit upper bounds for 47,XXX and 47,XYY.

    Under target-footprint normalisation (Equation 3.8):
      - 46,XX  (Euploid Female):      0.75 <= R_X <= 1.25, R_Y <= 0.05
      - 47,XXX (Triple-X Syndrome):   R_X > 1.25,          R_Y <= 0.05
      - 45,X   (Turner Syndrome):     0.25 <= R_X < 0.75,  R_Y <= 0.05
      - 46,XY  (Euploid Male):        0.25 <= R_X < 0.75,  0.05 < R_Y <= 1.5 * R_{Y,male}
      - 47,XYY (Jacob's Syndrome):    0.25 <= R_X < 0.75,  R_Y > 1.5 * R_{Y,male}
      - 47,XXY (Klinefelter):         0.75 <= R_X <= 1.25, 0.05 < R_Y <= 1.5 * R_{Y,male}
      - 48,XXXY (Polysomy):           R_X > 1.25,          0.05 < R_Y <= 1.5 * R_{Y,male}
      - 48,XXYY (Polysomy):           R_X >= 0.75,         R_Y > 1.5 * R_{Y,male}
      - INDETERMINATE:                R_X < 0.25 (coverage dropout / failure)
    """
    # Anchor the Y-disomy ceiling above twice the Y-presence gate to prevent false 47,XYY on low male_ry_ref.
    y_upper = max(y_presence_threshold * 2.0, float(y_trisomy_multiplier) * float(male_ry_ref))
    aneuploidy_flag = False

    # Branch 1: Severe chrX dropout (R_X < 0.25) indicates a failed library rather than biological karyotype.
    if x_ratio < x_low_threshold:
        inferred_sex = "UNKNOWN"
        karyotype = "INDETERMINATE"
        karyotype_code = "INDETERMINATE"
        chr_x_ploidy = 0
        chr_y_ploidy = 0
        confidence = "LOW"
    elif y_ratio <= y_presence_threshold:
        # Branch 2: ChrY absent (R_Y <= 0.05) -> female karyotypes: 45,X / 46,XX / 47,XXX.
        inferred_sex = "FEMALE"
        chr_y_ploidy = 0
        if x_ratio > x_high_threshold:
            # Triple-X syndrome (47,XXX): R_X exceeds 1.25 with no chrY signal.
            karyotype = "47,XXX (Triple-X)"
            karyotype_code = "47,XXX"
            chr_x_ploidy = 3
            aneuploidy_flag = True
            confidence = "HIGH" if x_ratio >= 1.35 else "MEDIUM"
        elif x_ratio >= x_mid_threshold:
            # Euploid female (46,XX): diploid chrX dosage with absent chrY.
            karyotype = "46,XX"
            karyotype_code = "46,XX"
            chr_x_ploidy = 2
            # High confidence requires R_X tightly centred around diploid 1.00 (+/- 0.15).
            confidence = "HIGH" if (0.85 <= x_ratio <= 1.15) else "MEDIUM"
        else:
            # Turner syndrome (45,X): monosomy X with no chrY signal.
            karyotype = "45,X (Turner)"
            karyotype_code = "45,X"
            chr_x_ploidy = 1
            aneuploidy_flag = True
            confidence = "HIGH" if (0.35 <= x_ratio <= 0.65) else "MEDIUM"
    else:
        # Branch 3: ChrY present (R_Y > y_presence_threshold) -> male karyotypes and polysomies.
        inferred_sex = "MALE"
        if x_ratio < x_mid_threshold:
            # Single-X males: distinguish euploid 46,XY from 47,XYY via the Y-disomy threshold.
            chr_x_ploidy = 1
            if y_ratio > y_upper:
                # Jacob's syndrome (47,XYY): haploid X with elevated Y dosage above y_upper.
                karyotype = "47,XYY (Jacob's)"
                karyotype_code = "47,XYY"
                chr_y_ploidy = 2
                aneuploidy_flag = True
                confidence = "HIGH" if y_ratio >= (1.75 * male_ry_ref) else "MEDIUM"
            else:
                karyotype = "46,XY"
                karyotype_code = "46,XY"
                chr_y_ploidy = 1
                # Assign confidence tiers based on proximity to expected haploid (R_X ~ 0.5, R_Y ~ male_ry_ref).
                if (0.35 <= x_ratio <= 0.65) and (0.50 * male_ry_ref <= y_ratio <= 1.40 * male_ry_ref):
                    confidence = "HIGH"
                elif y_ratio >= max(0.15, 0.30 * male_ry_ref):
                    confidence = "MEDIUM"
                else:
                    confidence = "LOW"
        else:
            # Multi-X + Y karyotypes (Klinefelter 47,XXY, 48,XXXY, and 48,XXYY) are always flagged as aneuploid.
            aneuploidy_flag = True
            if y_ratio > y_upper:
                # 48,XXYY tetrasomy: elevated both chrX (>=0.75) and chrY (>y_upper).
                karyotype = "48,XXYY"
                karyotype_code = "48,XXYY"
                chr_x_ploidy = 2
                chr_y_ploidy = 2
                confidence = "MEDIUM"
            elif x_ratio > x_high_threshold:
                # 48,XXXY tetrasomy: trisomy-level chrX (>1.25) plus haploid chrY.
                karyotype = "48,XXXY"
                karyotype_code = "48,XXXY"
                chr_x_ploidy = 3
                chr_y_ploidy = 1
                confidence = "MEDIUM"
            else:
                # Klinefelter syndrome (47,XXY): diploid chrX plus single chrY.
                karyotype = "47,XXY (Klinefelter)"
                karyotype_code = "47,XXY"
                chr_x_ploidy = 2
                chr_y_ploidy = 1
                confidence = "HIGH" if (0.85 <= x_ratio <= 1.15 and y_ratio >= 0.50 * male_ry_ref) else "MEDIUM"

    # Package rounded allosomal ratios alongside integer ploidy states for downstream VCF/CLAMMS consumers.
    return {
        "sample_id": sample_id,
        "inferred_sex": inferred_sex,
        "karyotype": karyotype,
        "karyotype_code": karyotype_code,
        "chrX_ratio": round(float(x_ratio), 4),
        "chrY_ratio": round(float(y_ratio), 4),
        "chrX_ploidy": chr_x_ploidy,
        "chrY_ploidy": chr_y_ploidy,
        "confidence": confidence,
        "aneuploidy_flag": aneuploidy_flag,
    }


def infer_sample_sex(
    contig_data,
    sample_id,
    target_footprints=None,
    male_ry_ref=0.50,
    on_target_fraction=1.0,
    y_presence_threshold=0.05,
    x_low_threshold=0.25,
    x_mid_threshold=0.75,
    x_high_threshold=1.25,
    y_trisomy_multiplier=1.50,
):
    """Infer genetic sex and sex-chromosome ploidy from contig_data."""
    # Compute target-normalised ratios and short-circuit to UNKNOWN if any required contig is missing.
    x_ratio, y_ratio, valid = compute_allosomal_ratios(
        contig_data=contig_data,
        target_footprints=target_footprints,
        on_target_fraction=on_target_fraction,
    )
    if not valid:
        return {
            "sample_id": sample_id,
            "inferred_sex": "UNKNOWN",
            "karyotype": "UNKNOWN",
            "karyotype_code": "UNKNOWN",
            "chrX_ratio": 0.0,
            "chrY_ratio": 0.0,
            "chrX_ploidy": 0,
            "chrY_ploidy": 0,
            "confidence": "LOW",
            "aneuploidy_flag": False,
        }

    return classify_sex_and_ploidy(
        x_ratio=x_ratio,
        y_ratio=y_ratio,
        sample_id=sample_id,
        male_ry_ref=male_ry_ref,
        y_presence_threshold=y_presence_threshold,
        x_low_threshold=x_low_threshold,
        x_mid_threshold=x_mid_threshold,
        x_high_threshold=x_high_threshold,
        y_trisomy_multiplier=y_trisomy_multiplier,
    )


def main():
    """Run cohort-wide sex and sex-chromosome ploidy inference and export cohort and CLAMMS TSVs."""
    parser = argparse.ArgumentParser(
        description="Infer sample sex and sex-chromosome ploidy using target-footprint-normalised ratios (Eq. 3.8)."
    )
    # Configure input sources (bedcov/per_probe_depth or idxstats), normalisation, and output TSV flags.
    parser.add_argument("--idxstats-dir", help="Directory containing .idxstats files.")
    parser.add_argument("--idxstats-files", nargs="*", help="List of .idxstats files.")
    parser.add_argument("--bedcov-dir", help="Directory containing samtools bedcov / .per_probe_depth.txt files.")
    parser.add_argument("--bedcov-files", nargs="*", help="List of bedcov / .per_probe_depth.txt files.")
    # Target BED and PAR-exclusion options governing Equation 3.8 denominator construction.
    parser.add_argument(
        "--target-bed",
        default=None,
        help="Capture target BED file used to compute non-PAR target footprint lengths L_c^target (recommended with idxstats).",
    )
    parser.add_argument(
        "--include-par",
        action="store_true",
        default=False,
        help="Include PAR1/PAR2 intervals when summing on-target bedcov footprints (default: exclude PAR in bedcov mode).",
    )
    parser.add_argument(
        "--genome-build",
        choices=["auto", "GRCh38", "GRCh37"],
        default="auto",
        help="Reference genome build for PAR1/PAR2 coordinates (default: auto-detect from idxstats chrX length, else GRCh38).",
    )
    # Downstream CLAMMS compatibility and optional empirical male R_Y baseline calibration flags.
    parser.add_argument(
        "--clamms-unknown-fallback",
        choices=["F", "M", "omit"],
        default="F",
        help="How to emit UNKNOWN/INDETERMINATE samples in clamms_sexinfo.tsv since CLAMMS rejects 'U' (default: F with warning).",
    )
    parser.add_argument(
        "--on-target-fraction",
        type=float,
        default=1.0,
        help="Expected fraction of idxstats reads falling on target (default: 1.0 for pure target-footprint normalisation).",
    )
    parser.add_argument(
        "--male-ry-ref",
        type=float,
        default=0.50,
        help="Expected haploid male R_Y baseline under target-footprint normalisation (default: 0.50; 47,XYY gate = 1.5 * male_ry_ref).",
    )
    parser.add_argument(
        "--calibrate-male-ry",
        action="store_true",
        default=False,
        help="Empirically calibrate male_ry_ref to the cohort median R_Y among putative males (requires >= 5 males).",
    )
    # Destination TSV paths for full cohort sex/ploidy diagnostics and CLAMMS sexinfo input.
    parser.add_argument("--output-tsv", default="cohort_sex_and_ploidy.tsv", help="Output TSV file path.")
    parser.add_argument("--clamms-sexinfo", default="clamms_sexinfo.tsv", help="Output CLAMMS-formatted sexinfo TSV.")
    args = parser.parse_args()

    exclude_par = not args.include_par

    # Discover all on-target bedcov/probe-depth and idxstats input files from directories and explicit lists.
    bedcov_files = []
    if args.bedcov_dir:
        bedcov_files.extend(glob.glob(os.path.join(args.bedcov_dir, "*.per_probe_depth.txt")))
        bedcov_files.extend(glob.glob(os.path.join(args.bedcov_dir, "*.bedcov")))
    if args.bedcov_files:
        bedcov_files.extend(args.bedcov_files)

    idxstats_files = []
    if args.idxstats_dir:
        idxstats_files.extend(glob.glob(os.path.join(args.idxstats_dir, "*.idxstats")))
    if args.idxstats_files:
        idxstats_files.extend(args.idxstats_files)

    if not bedcov_files and not idxstats_files:
        sys.exit("Error: No .idxstats or bedcov/per_probe_depth files provided or found.")

    # Auto-detect genome build (GRCh38 chrX=156,040,895 vs GRCh37 chrX=155,270,560).
    genome_build = args.genome_build
    if genome_build == "auto":
        genome_build = "GRCh38"
        if idxstats_files:
            sample_idx = parse_idxstats(sorted(set(idxstats_files))[0])
            _, x_len = _lookup_contig(sample_idx, "X")
            if 0 < x_len < 155500000:
                genome_build = "GRCh37"

    # For whole-contig idxstats, PAR reads are present in the numerator, so do NOT
    # strip PAR from target_footprints (avoids numerator/denominator PAR asymmetry).
    target_footprints = None
    if args.target_bed:
        target_footprints = parse_target_bed_footprints(
            args.target_bed,
            exclude_par=False,
            genome_build=genome_build,
        )

    # Warn operators when running idxstats without capture-target footprint normalisation.
    if idxstats_files and not bedcov_files and target_footprints is None:
        sys.stderr.write(
            "[WARNING] infer_sex_and_ploidy.py running without --target-bed or --bedcov-files; "
            "falling back to whole-chromosome contig lengths, which underestimates R_X on high-specificity WES kits.\n"
        )

    # First pass: compute (R_X, R_Y) for every sample (preferring on-target bedcov when available).
    raw_entries = []
    if bedcov_files:
        for fpath in sorted(set(bedcov_files)):
            # Strip standard QC and alignment suffixes to recover canonical SampleID.
            fname = os.path.basename(fpath)
            sample_id = (
                fname.replace(".per_probe_depth.txt", "")
                .replace(".bedcov", "")
                .replace(".bam", "")
                .replace(".cram", "")
            )
            contig_data = parse_bedcov_or_probe_depth(
                fpath,
                exclude_par=exclude_par,
                genome_build=genome_build,
            )
            # In bedcov mode contig_data already stores exact deduplicated target footprints.
            rx, ry, valid = compute_allosomal_ratios(contig_data, target_footprints=None, on_target_fraction=1.0)
            raw_entries.append((sample_id, rx, ry, valid))
    else:
        for fpath in sorted(set(idxstats_files)):
            fname = os.path.basename(fpath)
            sample_id = fname.replace(".idxstats", "").replace(".bam", "").replace(".cram", "")
            contig_data = parse_idxstats(fpath)
            rx, ry, valid = compute_allosomal_ratios(
                contig_data,
                target_footprints=target_footprints,
                on_target_fraction=args.on_target_fraction,
            )
            raw_entries.append((sample_id, rx, ry, valid))

    # Optionally calibrate the haploid male R_Y baseline from the cohort median (>=5 putative males).
    male_ry_ref = float(args.male_ry_ref)
    if args.calibrate_male_ry:
        putative_male_ry = [ry for _, rx, ry, valid in raw_entries if valid and ry > 0.05 and rx < 0.75]
        if len(putative_male_ry) >= 5:
            male_ry_ref = statistics.median(putative_male_ry)

    # Second pass: classify every sample using the finalised male_ry_ref baseline.
    results = []
    for sample_id, rx, ry, valid in raw_entries:
        if not valid:
            results.append(
                {
                    "sample_id": sample_id,
                    "inferred_sex": "UNKNOWN",
                    "karyotype": "UNKNOWN",
                    "karyotype_code": "UNKNOWN",
                    "chrX_ratio": 0.0,
                    "chrY_ratio": 0.0,
                    "chrX_ploidy": 0,
                    "chrY_ploidy": 0,
                    "confidence": "LOW",
                    "aneuploidy_flag": False,
                }
            )
        else:
            results.append(classify_sex_and_ploidy(rx, ry, sample_id, male_ry_ref=male_ry_ref))

    # Write cohort sex & ploidy TSV (with canonical ISCN karyotype code & integer X/Y ploidies).
    with open(args.output_tsv, "w", encoding="utf-8") as f:
        f.write(
            "SampleID\tInferredSex\tKaryotype\tChrX_Ratio\tChrY_Ratio\tConfidence\t"
            "AneuploidyFlag\tKaryotypeCode\tChrX_Ploidy\tChrY_Ploidy\n"
        )
        for r in results:
            f.write(
                f"{r['sample_id']}\t{r['inferred_sex']}\t{r['karyotype']}\t"
                f"{r['chrX_ratio']}\t{r['chrY_ratio']}\t{r['confidence']}\t"
                f"{r['aneuploidy_flag']}\t{r['karyotype_code']}\t"
                f"{r['chrX_ploidy']}\t{r['chrY_ploidy']}\n"
            )

    # Write karyotype-preserving sexinfo TSV:
    # Euploid 46,XY -> 'M', 46,XX -> 'F'; sex-chromosome aneuploidies emit their exact
    # KaryotypeCode (e.g., 45,X, 47,XXY, 47,XYY, 47,XXX, 48,XXXY, 48,XXYY) and NEVER
    # silently collapse to euploid M/F.
    clamms_fallback_ids = []
    aneuploid_records = []
    with open(args.clamms_sexinfo, "w", encoding="utf-8") as f:
        f.write("#SampleID\tSexOrKaryotype\tKaryotypeCode\tAneuploidyFlag\tChrX_Ploidy\tChrY_Ploidy\n")
        for r in results:
            kcode = r["karyotype_code"]
            aflag = bool(r.get("aneuploidy_flag"))
            xp = int(r["chrX_ploidy"])
            yp = int(r["chrY_ploidy"])
            if aflag:
                aneuploid_records.append(r)
                f.write(f"{r['sample_id']}\t{kcode}\t{kcode}\t{aflag}\t{xp}\t{yp}\n")
            elif kcode == "46,XY":
                f.write(f"{r['sample_id']}\tM\t{kcode}\t{aflag}\t{xp}\t{yp}\n")
            elif kcode == "46,XX":
                f.write(f"{r['sample_id']}\tF\t{kcode}\t{aflag}\t{xp}\t{yp}\n")
            else:
                # Apply the configured CLAMMS fallback only for UNKNOWN/INDETERMINATE libraries.
                clamms_fallback_ids.append(r["sample_id"])
                if args.clamms_unknown_fallback in ("F", "M"):
                    f.write(
                        f"{r['sample_id']}\t{args.clamms_unknown_fallback}\t"
                        f"{kcode}\t{aflag}\t{xp}\t{yp}\n"
                    )
    # Emit prominent clinical stderr notices for every detected sex-chromosome aneuploidy.
    if aneuploid_records:
        for r in aneuploid_records:
            sys.stderr.write(
                f"[CLINICAL ANEUPLOIDY] Sample {r['sample_id']}: inferred {r['karyotype']} "
                f"(code={r['karyotype_code']}, chrX_ploidy={r['chrX_ploidy']}, "
                f"chrY_ploidy={r['chrY_ploidy']}, R_X={r['chrX_ratio']}, R_Y={r['chrY_ratio']}); "
                f"preserved without collapsing to euploid M/F in {args.clamms_sexinfo}.\n"
            )
    # Log a warning when any samples required the CLAMMS unknown-sex fallback.
    if clamms_fallback_ids:
        action_desc = (
            f"assigned fallback '{args.clamms_unknown_fallback}'"
            if args.clamms_unknown_fallback in ("F", "M")
            else "omitted from clamms_sexinfo.tsv"
        )
        sys.stderr.write(
            f"[WARNING] {len(clamms_fallback_ids)} sample(s) had UNKNOWN/INDETERMINATE sex "
            f"({', '.join(clamms_fallback_ids[:5])}); {action_desc} for CLAMMS compatibility "
            f"(exact status preserved in {args.output_tsv}).\n"
        )

    # Summarise cohort sex and aneuploidy distribution for Nextflow execution logs.
    male_count = sum(1 for r in results if r["karyotype"] == "46,XY")
    female_count = sum(1 for r in results if r["karyotype"] == "46,XX")
    aneuploid_count = sum(1 for r in results if r.get("aneuploidy_flag"))
    unknown_count = sum(1 for r in results if r["inferred_sex"] not in ("MALE", "FEMALE"))

    print("==================================================")
    print(" INFERRED SEX AND PLOIDY SUMMARY (EQ. 3.8)")
    print("==================================================")
    print(f"Total Samples Analysed: {len(results)}")
    print(f"  - Euploid Males (46,XY):   {male_count}")
    print(f"  - Euploid Females (46,XX): {female_count}")
    print(f"  - Putative Aneuploidies:   {aneuploid_count}")
    print(f"  - Indeterminate / Unknown: {unknown_count}")
    print(f"Saved cohort sex table: {args.output_tsv}")
    print(f"Saved CLAMMS sexinfo:   {args.clamms_sexinfo}")
    print("==================================================")


if __name__ == "__main__":
    __import__("sys").exit(_cnv_run_diag(main, "infer_sex_and_ploidy.py"))
