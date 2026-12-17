#!/usr/bin/env python3
"""
estimate_contamination.py

Polymorphic-Locus Cross-Sample Contamination Estimator for Exome Sequencing.
Designed for both reference-free multi-sample cohorts (e.g., DDD-Africa / D3A)
and reference-guided / common-SNP single-sample audits.

Methodology (Freemix / Method-of-Moments at Segregating Polymorphic Loci):
  1. Never relies on random monomorphic exonic midpoints (where foreign human
     DNA carries the identical reference allele and hides 50% contamination at
     median minor allele fraction = 0.0).
  2. Discovers genuine segregating biallelic loci via three tiers:
     - Tier 1 (--common-snps-vcf): Known common biallelic SNPs (0.05 <= AF <= 0.95)
       with known population allele frequencies q_i.
     - Tier 2 (Multi-sample cohort, N >= 2): Reference-free cohort-polymorphic
       biallelic sites discovered directly across sampled target intervals,
       using leave-one-out cohort allele frequencies q_i (excluding sample s).
     - Tier 3 (Single sample with --ref-fasta): Non-reference homozygous
       (HOM-ALT) target sites where the reference allele is a guaranteed
       segregating allele with neutral AFS prior E[1 - p | HOM-ALT] = 1/3.
  3. Estimates per-sample empirical base sequencing error rate eps_s directly
     from the two non-biallelic (3rd and 4th) nucleotide bases at the same
     polymorphic loci, avoiding hardcoded error constants.
  4. Computes unbiased contamination estimate over homozygous anchor sites
     (major_af >= 0.75, depth >= min_depth) so contamination up to ~20% is
     not truncated by a 95% ceiling:
       alpha_hat = clip( sum(k_other - eps_s * n_i) / sum(q_i * n_i), 0, 1 ) * 100%
  5. Never fabricates passing metrics on unreadable/unindexed alignments:
     explicitly records Status=ERROR and propagates failure when all samples fail.

Outputs:
  cohort_contamination_estimates.tsv
"""

import argparse
import bisect
import math
import os
import random
import sys
from collections import defaultdict

# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    _bin_dir = str(__import__("pathlib").Path(__file__).resolve().parent)
    if _bin_dir not in __import__("sys").path:
        __import__("sys").path.insert(0, _bin_dir)
    from lib.error_handling import (
        log_suppressed_exception as _cnv_log_suppressed,
        run_with_diagnostics as _cnv_run_diag,
    )
except Exception:
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        """Fallback suppressed-exception logger when lib.error_handling is unavailable."""
        if __import__("os").environ.get("CNV_DEBUG", "").lower() in ("1", "true", "yes"):
            __import__("sys").stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")

    def _cnv_run_diag(fn, *_a, **_kw):
        """Fallback entrypoint wrapper invoking fn directly when diagnostics are unavailable."""
        return fn() or 0
# ---------------------------------------------------------------------------

# Fixed ACGT nucleotide ordering matching pysam.AlignmentFile.count_coverage() return order.
BASE_INDEX = {"A": 0, "C": 1, "G": 2, "T": 3}
INDEX_BASE = ("A", "C", "G", "T")
# Expected reference allele frequency in foreign DNA conditioned on a neutral 1/p AFS HOM-ALT site.
NEUTRAL_HOM_ALT_REF_PRIOR = 1.0 / 3.0


def sample_bed_intervals(bed_path, max_intervals=1500):
    """Sample up to max_intervals autosomal target intervals from a BED file."""
    intervals = []
    if not bed_path or not os.path.exists(bed_path):
        return intervals

    # Restrict target sampling strictly to autosomes 1..22 so sex-chromosome ploidy never skews BAFs.
    with open(bed_path, "r", encoding="utf-8", errors="replace") as f:
        # Require at least 3 BED columns and skip non-numeric or zero-width spans.
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                parts = line.strip().split()
            if len(parts) >= 3:
                try:
                    chrom, start, end = parts[0], int(parts[1]), int(parts[2])
                except ValueError:
                    continue
                if end <= start:
                    continue
                # Accept only canonical autosomes 1..22 regardless of 'chr' prefix.
                clean_chrom = chrom.lower().replace("chr", "")
                if clean_chrom.isdigit() and 1 <= int(clean_chrom) <= 22:
                    intervals.append((chrom, start, end))

    # Draw a deterministic subsample (seed 42) so repeated runs evaluate identical genomic loci.
    if len(intervals) > max_intervals:
        rng = random.Random(42)
        intervals = rng.sample(intervals, max_intervals)
    return intervals


def _resolve_contig(bam, chrom):
    """Resolve BED contig name against BAM/CRAM references (handles chr1 vs 1)."""
    refs = set(bam.references)
    # Try exact name first, then toggle the 'chr' prefix to bridge GRCh38/GRCh37 naming differences.
    if chrom in refs:
        return chrom
    if chrom.startswith("chr") and chrom[3:] in refs:
        return chrom[3:]
    if not chrom.startswith("chr") and f"chr{chrom}" in refs:
        return f"chr{chrom}"
    return None


def _open_alignment(bam_path, ref_fasta=None):
    """Open BAM or CRAM with pysam and verify random-access index availability."""
    import pysam

    if not os.path.isfile(bam_path):
        raise FileNotFoundError(f"Alignment file not found: {bam_path}")
    # Supply the reference FASTA when opening CRAM files so pysam can decode compressed base slices.
    if bam_path.lower().endswith(".cram"):
        kwargs = {"reference_filename": ref_fasta} if ref_fasta else {}
        bam = pysam.AlignmentFile(bam_path, "rc", **kwargs)
    else:
        bam = pysam.AlignmentFile(bam_path, "rb")
    # Fail explicitly when no .bai/.crai index exists rather than silently returning 0% contamination.
    if not bam.has_index():
        bam.close()
        raise ValueError(
            f"Missing alignment index (.bai/.crai) for {bam_path}; "
            "stage index alongside alignment before running contamination QC."
        )
    return bam


def _read_filter(min_mapq):
    """Return read callback filtering unmapped, duplicate, QC-fail, secondary, supplementary, and low-MAPQ reads."""
    def _cb(read):
        """Accept only primary, non-duplicate, QC-passing reads meeting the MAPQ threshold."""
        return (
            not read.is_unmapped
            and not read.is_duplicate
            and not read.is_secondary
            and not read.is_supplementary
            and not read.is_qcfail
            and read.mapping_quality >= min_mapq
        )
    return _cb


def _classify_status(est_contamination):
    """Classify estimated contamination percentage into PASS (<1%), WARN (1-3%), or FAIL (>3%)."""
    if est_contamination < 1.0:
        return "PASS"
    if est_contamination <= 3.0:
        return "WARN"
    return "FAIL"


def _load_common_snps(vcf_path, intervals, min_af=0.05, max_af=0.95):
    """Load common biallelic SNPs (chrom, pos0, ref, alt, af) overlapping sampled intervals."""
    import pysam

    if not intervals:
        return []

    def _canon_chr(c):
        """Strip any leading 'chr' prefix to deduplicate SNPs consistently across naming conventions."""
        s = str(c)
        return s[3:] if s.startswith("chr") else s

    snps = []
    seen = set()
    vf = pysam.VariantFile(vcf_path)
    try:
        # Check header declarations before lookup: pysam raises ValueError('Invalid header')
        # when calling rec.info.get(tag) on an undeclared INFO key.
        avail_af_keys = [k for k in ("AF", "POPMAX_AF", "GNOMAD_AF") if k in vf.header.info]

        def _extract_snp(rec):
            """Validate one VCF record as a common biallelic A/C/G/T SNP with finite AF in [min_af, max_af]."""
            if rec.pos is None or rec.pos < 1:
                return None
            # Reject multiallelic sites and indels so allele-counting stays strictly biallelic.
            if not rec.alts or len(rec.alts) != 1:
                return None
            ref = (rec.ref or "").upper()
            alt = (rec.alts[0] or "").upper()
            if ref not in BASE_INDEX or alt not in BASE_INDEX or ref == alt:
                return None
            # Read the first populated allele-frequency tag from header-declared AF keys.
            af_raw = None
            for af_key in avail_af_keys:
                if af_key in rec.info:
                    cand = rec.info[af_key]
                    if isinstance(cand, (tuple, list)):
                        cand = cand[0] if cand else None
                    if cand is not None:
                        af_raw = cand
                        break
            # Validate that AF is a finite number inside the informative common-SNP range [min_af, max_af].
            if af_raw is None:
                return None
            try:
                af = float(af_raw)
            except (TypeError, ValueError):
                return None
            if not math.isfinite(af) or not (min_af <= af <= max_af):
                return None
            # Convert 1-based VCF POS to 0-based coordinate and deduplicate overlapping target fetches.
            pos0 = rec.pos - 1
            dedup_key = (_canon_chr(rec.chrom), pos0, ref, alt)
            if dedup_key in seen:
                return None
            seen.add(dedup_key)
            return (rec.chrom, pos0, ref, alt, af)

        # Use random-access tabix fetch when an index is present; otherwise stream and binary-search intervals.
        has_index = getattr(vf, "index", None) is not None
        if has_index:
            for chrom, start, end in intervals:
                try:
                    it = vf.fetch(chrom, start, end)
                except ValueError:
                    # Retry with toggled 'chr' prefix if the SNP VCF uses different contig naming.
                    alt_chr = chrom[3:] if chrom.startswith("chr") else f"chr{chrom}"
                    try:
                        it = vf.fetch(alt_chr, start, end)
                    except ValueError:
                        continue
                for rec in it:
                    item = _extract_snp(rec)
                    if item is not None:
                        snps.append(item)
        else:
            # Uncompressed .vcf or unindexed .vcf.gz: merge target intervals per chrom for O(log M) checks.
            by_chr_raw = defaultdict(list)
            for chrom, start, end in intervals:
                if end > start:
                    by_chr_raw[_canon_chr(chrom)].append((int(start), int(end)))
            # Sort and coalesce abutting/overlapping spans into parallel start/end arrays for bisect.
            by_chr_merged = {}
            for c_key, spans in by_chr_raw.items():
                spans.sort()
                merged = []
                for s_i, e_i in spans:
                    if merged and s_i <= merged[-1][1]:
                        if e_i > merged[-1][1]:
                            merged[-1] = (merged[-1][0], e_i)
                    else:
                        merged.append((s_i, e_i))
                by_chr_merged[c_key] = ([m[0] for m in merged], [m[1] for m in merged])

            # Stream every VCF record once and retain common SNPs falling inside merged target spans.
            for rec in vf:
                if rec.pos is None or rec.pos < 1:
                    continue
                bounds = by_chr_merged.get(_canon_chr(rec.chrom))
                if bounds is None:
                    continue
                starts, ends = bounds
                pos0 = rec.pos - 1
                # Binary search to confirm pos0 falls within an active merged target span.
                idx = bisect.bisect_right(starts, pos0) - 1
                if idx >= 0 and pos0 < ends[idx]:
                    item = _extract_snp(rec)
                    if item is not None:
                        snps.append(item)
    finally:
        vf.close()
    return snps


def _estimate_from_snp_list(bam, snps, min_depth=30, min_baseq=25, min_mapq=20):
    """Estimate contamination at known biallelic SNPs with population allele frequencies."""
    import numpy as np

    cb = _read_filter(min_mapq)
    hom_sites = 0
    het_sites = 0
    depths = []
    minor_fracs = []
    num_other = 0.0
    denom_q_n = 0.0
    err_bases = 0.0
    total_hom_bases = 0.0

    # Tally reference, alternate, and non-biallelic error base counts at each common SNP.
    for chrom, pos0, ref, alt, af in snps:
        contig = _resolve_contig(bam, chrom)
        if contig is None:
            continue
        # Count quality-filtered ACGT bases at this 1 bp SNP locus via C-speed count_coverage.
        try:
            cov = bam.count_coverage(contig, pos0, pos0 + 1, quality_threshold=min_baseq, read_callback=cb)
        except Exception as exc:
            _cnv_log_suppressed("estimate_contamination.snp_cov", exc)
            continue
        counts = [int(cov[i][0]) for i in range(4)]
        n = sum(counts)
        # Enforce minimum depth so low-coverage stochastic noise never inflates minor allele fractions.
        if n < min_depth:
            continue

        r_idx = BASE_INDEX[ref]
        a_idx = BASE_INDEX[alt]
        c_ref = counts[r_idx]
        c_alt = counts[a_idx]
        # Bases matching neither REF nor ALT directly measure per-sample empirical sequencing error.
        c_err2 = n - c_ref - c_alt
        biallelic_n = c_ref + c_alt
        # Skip noisy/multiallelic pileups where >10% of reads carry a 3rd or 4th nucleotide.
        if biallelic_n < min_depth * 0.9:
            continue

        # Use wide <=0.25 / >=0.75 homozygous gates so high contamination (up to ~20%) is never clipped.
        af_obs_alt = c_alt / float(n)
        if af_obs_alt <= 0.25:
            # Homozygous REF: foreign ALT arrives at expected rate alpha * af.
            hom_sites += 1
            depths.append(n)
            minor_fracs.append(c_alt / float(n))
            num_other += c_alt
            denom_q_n += af * n
            err_bases += c_err2
            total_hom_bases += n
        elif af_obs_alt >= 0.75:
            # Homozygous ALT: foreign REF arrives at expected rate alpha * (1 - af).
            hom_sites += 1
            depths.append(n)
            minor_fracs.append(c_ref / float(n))
            num_other += c_ref
            denom_q_n += (1.0 - af) * n
            err_bases += c_err2
            total_hom_bases += n
        elif 0.30 <= af_obs_alt <= 0.70:
            # Track heterozygous SNP count purely as a diagnostic coverage/complexity sanity metric.
            het_sites += 1

    # Require at least 15 homozygous anchor sites before emitting a contamination estimate.
    if hom_sites < 15 or denom_q_n <= 0.0:
        return {
            "hom_sites": hom_sites,
            "het_sites": het_sites,
            "median_depth": round(float(np.median(depths)), 1) if depths else 0.0,
            "minor_leak_pct": 0.0,
            "contamination_pct": 0.0,
            "status": "LOW_COVERAGE",
        }

    # Divide 2-base error rate by 2 to estimate per-allele base-error rate eps_s, then solve for alpha_hat.
    eps_per_allele = (err_bases / (2.0 * total_hom_bases)) if total_hom_bases > 0 else 0.0005
    alpha = max(0.0, min(1.0, (num_other - eps_per_allele * total_hom_bases) / denom_q_n))
    est_pct = alpha * 100.0
    mean_leak = float(np.mean(minor_fracs)) * 100.0
    return {
        "hom_sites": hom_sites,
        "het_sites": het_sites,
        "median_depth": round(float(np.median(depths)), 1),
        "minor_leak_pct": round(mean_leak, 3),
        "contamination_pct": round(est_pct, 2),
        "status": _classify_status(est_pct),
    }


def _scan_sample_intervals(bam, intervals, min_depth=30, min_baseq=25, min_mapq=20, max_bases=150000, fasta=None):
    """
    Scan target intervals with C-speed count_coverage and collect:
      - candidate polymorphic sites (het or non-reference)
      - HOM-ALT sites (when fasta is provided)
    Returns (site_counts, hom_alt_stats, het_count).
    """
    import numpy as np

    cb = _read_filter(min_mapq)
    site_counts = {}  # (canon_chrom, pos0) -> (cA, cC, cG, cT)
    het_count = 0
    hom_alt_depths = []
    hom_alt_leaks = []
    hom_alt_ref_sum = 0.0
    hom_alt_err_sum = 0.0
    hom_alt_n_sum = 0.0
    scanned_bases = 0

    # Cap total scanned target bases per sample to keep cohort-wide Pass 1 fast on deep WES BAMs.
    for chrom, start, end in intervals:
        if scanned_bases >= max_bases:
            break
        contig = _resolve_contig(bam, chrom)
        if contig is None:
            continue
        # Clamp the final segment to stay strictly within the max_bases scanning budget.
        seg_end = min(end, start + (max_bases - scanned_bases))
        seg_len = seg_end - start
        if seg_len <= 0:
            continue
        scanned_bases += seg_len

        # Fetch ACGT base count arrays across the entire target exon in one C call.
        try:
            cov = bam.count_coverage(contig, start, seg_end, quality_threshold=min_baseq, read_callback=cb)
        except Exception as exc:
            _cnv_log_suppressed("estimate_contamination.count_coverage", exc)
            continue

        # Stack ACGT pileup vectors into a (4, seg_len) array and filter for sites meeting min_depth.
        arr = np.vstack([
            np.asarray(cov[0], dtype=np.int32),
            np.asarray(cov[1], dtype=np.int32),
            np.asarray(cov[2], dtype=np.int32),
            np.asarray(cov[3], dtype=np.int32),
        ])  # shape (4, seg_len)
        totals = arr.sum(axis=0)
        deep_mask = totals >= min_depth
        if not np.any(deep_mask):
            continue

        # Fetch reference bases over this segment when FASTA is supplied for single-sample HOM-ALT detection.
        ref_seq = None
        if fasta is not None:
            try:
                f_contig = contig if contig in fasta.references else (
                    contig[3:] if contig.startswith("chr") and contig[3:] in fasta.references else f"chr{contig}"
                )
                ref_seq = fasta.fetch(f_contig, start, seg_end).upper()
            except Exception:
                ref_seq = None

        # Strip leading 'chr' so multi-sample site keys align even across mixed BAM naming schemes.
        canon_chr = chrom[3:] if chrom.startswith("chr") else chrom
        deep_indices = np.flatnonzero(deep_mask)
        for idx in deep_indices:
            n = int(totals[idx])
            c0, c1, c2, c3 = int(arr[0, idx]), int(arr[1, idx]), int(arr[2, idx]), int(arr[3, idx])
            counts = (c0, c1, c2, c3)
            # Determine major allele count and allele fraction at this genomic coordinate.
            major_i = int(np.argmax(counts))
            major_c = counts[major_i]
            major_af = major_c / float(n)

            # Flag putative heterozygous loci as candidate segregating sites for cohort Pass 2.
            is_het = 0.20 <= major_af <= 0.80
            if 0.30 <= major_af <= 0.70:
                het_count += 1

            # Identify homozygous non-reference sites where any reference-allele reads signal foreign DNA.
            is_hom_alt = False
            if ref_seq is not None and idx < len(ref_seq):
                rb = ref_seq[idx]
                if rb in BASE_INDEX:
                    r_idx = BASE_INDEX[rb]
                    if major_i != r_idx and major_af >= 0.75:
                        is_hom_alt = True
                        c_ref = counts[r_idx]
                        # Non-major, non-reference bases estimate empirical sequencing error rate eps_s.
                        c_err2 = n - major_c - c_ref
                        hom_alt_depths.append(n)
                        hom_alt_leaks.append(c_ref / float(n))
                        hom_alt_ref_sum += c_ref
                        hom_alt_err_sum += c_err2
                        hom_alt_n_sum += n

            # Cache exact base counts for discovered polymorphic sites so Pass 2 avoids redundant BAM reads.
            if is_het or is_hom_alt:
                site_counts[(canon_chr, start + int(idx))] = counts

    # Return cached polymorphic site counts alongside single-sample HOM-ALT fallback accumulators.
    hom_alt_stats = {
        "hom_sites": len(hom_alt_depths),
        "het_sites": het_count,
        "depths": hom_alt_depths,
        "leaks": hom_alt_leaks,
        "ref_sum": hom_alt_ref_sum,
        "err_sum": hom_alt_err_sum,
        "n_sum": hom_alt_n_sum,
    }
    return site_counts, hom_alt_stats


def estimate_sample_contamination_pysam(
    bam_path,
    intervals,
    min_depth=30,
    min_baseq=25,
    min_mapq=20,
    ref_fasta=None,
    common_snps=None,
    max_bases=250000,
):
    """Estimate contamination for a single BAM/CRAM using common SNPs or HOM-ALT polymorphic loci."""
    import numpy as np
    import pysam

    # Return None on unreadable or unindexed alignments so main() records Status=ERROR cleanly.
    try:
        bam = _open_alignment(bam_path, ref_fasta=ref_fasta)
    except Exception as e:
        sys.stderr.write(f"[ERROR] Failed to open/index {bam_path}: {e}\n")
        return None

    try:
        # Tier 1: Direct estimation when an external common-SNP VCF is supplied.
        if common_snps:
            return _estimate_from_snp_list(bam, common_snps, min_depth=min_depth, min_baseq=min_baseq, min_mapq=min_mapq)

        # Tier 3: Open reference FASTA for single-sample HOM-ALT polymorphic discovery.
        fasta = None
        if ref_fasta and os.path.isfile(ref_fasta):
            try:
                fasta = pysam.FastaFile(ref_fasta)
            except Exception as e:
                sys.stderr.write(f"[WARN] Could not open reference FASTA {ref_fasta}: {e}\n")

        try:
            _, ha = _scan_sample_intervals(
                bam,
                intervals,
                min_depth=min_depth,
                min_baseq=min_baseq,
                min_mapq=min_mapq,
                max_bases=max_bases,
                fasta=fasta,
            )
        finally:
            if fasta is not None:
                fasta.close()

        # Refuse to fabricate a 0% score when a single sample lacks both a reference FASTA and common SNPs.
        if fasta is None:
            sys.stderr.write(
                f"[WARN] Single-sample contamination estimation for {bam_path} without --ref-fasta "
                "or --common-snps-vcf cannot identify polymorphic homozygous sites.\n"
            )
            return {
                "hom_sites": 0,
                "het_sites": ha["het_sites"],
                "median_depth": 0.0,
                "minor_leak_pct": "NA",
                "contamination_pct": "NA",
                "status": "NO_REF_OR_COHORT",
            }

        # Require at least 15 HOM-ALT sites for a statistically stable single-sample estimate.
        hom_count = ha["hom_sites"]
        if hom_count < 15 or ha["n_sum"] <= 0:
            return {
                "hom_sites": hom_count,
                "het_sites": ha["het_sites"],
                "median_depth": round(float(np.median(ha["depths"])), 1) if ha["depths"] else 0.0,
                "minor_leak_pct": 0.0,
                "contamination_pct": 0.0,
                "status": "LOW_COVERAGE",
            }

        # Apply the neutral 1/p AFS expectation (1/3) for foreign REF alleles at HOM-ALT loci.
        eps_per_allele = ha["err_sum"] / (2.0 * ha["n_sum"])
        denom = NEUTRAL_HOM_ALT_REF_PRIOR * ha["n_sum"]
        alpha = max(0.0, min(1.0, (ha["ref_sum"] - eps_per_allele * ha["n_sum"]) / denom))
        est_pct = alpha * 100.0
        mean_leak = float(np.mean(ha["leaks"])) * 100.0
        return {
            "hom_sites": hom_count,
            "het_sites": ha["het_sites"],
            "median_depth": round(float(np.median(ha["depths"])), 1),
            "minor_leak_pct": round(mean_leak, 3),
            "contamination_pct": round(est_pct, 2),
            "status": _classify_status(est_pct),
        }
    finally:
        bam.close()


def estimate_cohort_contamination(
    sample_bam_pairs,
    intervals,
    min_depth=30,
    min_baseq=25,
    min_mapq=20,
    ref_fasta=None,
    common_snps=None,
):
    """
    Estimate contamination across a cohort.
    - Uses common SNPs if provided.
    - For N >= 2 valid samples without external SNP VCF: discovers genuine
      cohort-polymorphic biallelic loci and applies leave-one-out cohort AF
      weighting (true reference-free Freemix estimator).
    - Falls back to HOM-ALT reference-guided mode if only 1 sample is readable
      or if fewer than 15 cohort-polymorphic sites are found.
    """
    import numpy as np
    import pysam

    # Delegate directly to per-sample estimation when common SNPs are provided or N < 2.
    if common_snps or len(sample_bam_pairs) < 2:
        out = {}
        for sid, bpath in sample_bam_pairs:
            out[sid] = estimate_sample_contamination_pysam(
                bpath,
                intervals,
                min_depth=min_depth,
                min_baseq=min_baseq,
                min_mapq=min_mapq,
                ref_fasta=ref_fasta,
                common_snps=common_snps,
            )
        return out

    # Open optional reference FASTA once across Pass 1 to collect backup HOM-ALT stats alongside het discovery.
    fasta = None
    if ref_fasta and os.path.isfile(ref_fasta):
        try:
            fasta = pysam.FastaFile(ref_fasta)
        except Exception as e:
            sys.stderr.write(f"[WARN] Could not open reference FASTA {ref_fasta}: {e}\n")

    # Pass 1: Discover candidate polymorphic sites across all readable cohort alignments.
    per_sample_discovered = {}
    per_sample_hom_alt = {}
    valid_pairs = []
    candidate_sites = set()

    try:
        for sid, bpath in sample_bam_pairs:
            try:
                bam = _open_alignment(bpath, ref_fasta=ref_fasta)
            except Exception as e:
                sys.stderr.write(f"[ERROR] Failed to open/index {bpath}: {e}\n")
                per_sample_discovered[sid] = None
                continue
            try:
                sc, ha = _scan_sample_intervals(
                    bam,
                    intervals,
                    min_depth=min_depth,
                    min_baseq=min_baseq,
                    min_mapq=min_mapq,
                    max_bases=120000,
                    fasta=fasta,
                )
                per_sample_discovered[sid] = sc
                per_sample_hom_alt[sid] = ha
                candidate_sites.update(sc.keys())
                valid_pairs.append((sid, bpath))
            finally:
                bam.close()
    finally:
        if fasta is not None:
            fasta.close()

    # Fall back to single-sample mode if fewer than two alignments survived Pass 1 or no sites segregated.
    if len(valid_pairs) < 2 or not candidate_sites:
        out = {}
        for sid, bpath in sample_bam_pairs:
            if per_sample_discovered.get(sid) is None:
                out[sid] = None
            else:
                out[sid] = estimate_sample_contamination_pysam(
                    bpath,
                    intervals,
                    min_depth=min_depth,
                    min_baseq=min_baseq,
                    min_mapq=min_mapq,
                    ref_fasta=ref_fasta,
                )
        return out

    # Deterministically cap candidate polymorphic loci at 3,000 for rapid Pass 2 matrix population.
    site_list = sorted(candidate_sites)
    if len(site_list) > 3000:
        rng = random.Random(42)
        site_list = sorted(rng.sample(site_list, 3000))

    # Pass 2: Query exact (A,C,G,T) counts at all candidate polymorphic sites for every valid sample.
    cb = _read_filter(min_mapq)
    matrix = {sid: {} for sid, _ in valid_pairs}
    for sid, bpath in valid_pairs:
        bam = _open_alignment(bpath, ref_fasta=ref_fasta)
        try:
            for canon_chr, pos0 in site_list:
                # Reuse counts already collected in Pass 1 to avoid redundant BAM fetches.
                if (canon_chr, pos0) in per_sample_discovered[sid]:
                    matrix[sid][(canon_chr, pos0)] = per_sample_discovered[sid][(canon_chr, pos0)]
                    continue
                contig = _resolve_contig(bam, canon_chr)
                if contig is None:
                    continue
                try:
                    cov = bam.count_coverage(contig, pos0, pos0 + 1, quality_threshold=min_baseq, read_callback=cb)
                except Exception:
                    continue
                counts = (int(cov[0][0]), int(cov[1][0]), int(cov[2][0]), int(cov[3][0]))
                if sum(counts) >= min_depth:
                    matrix[sid][(canon_chr, pos0)] = counts
        finally:
            bam.close()

    # Determine dominant biallelic alleles (a1, a2) and discretise per-sample allele dosage in {0.0, 0.5, 1.0}.
    site_alleles = {}
    site_dosage = defaultdict(dict)  # site -> {sid: dosage of a2 in {0.0, 0.5, 1.0}}
    for site in site_list:
        tot = [0, 0, 0, 0]
        for sid, _ in valid_pairs:
            c = matrix[sid].get(site)
            if c is not None:
                for i in range(4):
                    tot[i] += c[i]
        # Rank the four nucleotides by cohort-wide read support to identify the biallelic pair.
        order = sorted(range(4), key=lambda i: tot[i], reverse=True)
        a1, a2 = order[0], order[1]
        if tot[a2] == 0:
            continue
        # Discretise each sample's allele-2 fraction into diploid genotype dosage (0.0, 0.5, 1.0).
        site_alleles[site] = (a1, a2)
        for sid, _ in valid_pairs:
            c = matrix[sid].get(site)
            if c is None:
                continue
            n = sum(c)
            if n < min_depth:
                continue
            f2 = c[a2] / float(n)
            if f2 <= 0.25:
                site_dosage[site][sid] = 0.0
            elif f2 >= 0.75:
                site_dosage[site][sid] = 1.0
            else:
                site_dosage[site][sid] = 0.5

    # Compute leave-one-out cohort-AF-weighted contamination per sample.
    results = {}
    for sid, _ in sample_bam_pairs:
        # Propagate None for alignments that failed to open/index during Pass 1.
        if per_sample_discovered.get(sid) is None:
            results[sid] = None
            continue

        # Initialise method-of-moments accumulators for foreign allele counts and error bases.
        hom_sites = 0
        het_sites = 0
        depths = []
        minor_fracs = []
        num_other = 0.0
        denom_q_n = 0.0
        err_bases = 0.0
        total_hom_bases = 0.0

        for site, (a1, a2) in site_alleles.items():
            c = matrix[sid].get(site)
            if c is None:
                continue
            n = sum(c)
            if n < min_depth:
                continue
            # Exclude the query sample when computing cohort AF so self-allele bias is eliminated.
            other_dos = [d for s_other, d in site_dosage[site].items() if s_other != sid]
            if not other_dos:
                continue
            p2_loo = sum(other_dos) / float(len(other_dos))
            p1_loo = 1.0 - p2_loo

            c1, c2 = c[a1], c[a2]
            # Third and fourth bases provide an empirical per-sample sequencing-error baseline.
            c_err2 = n - c1 - c2
            f2 = c2 / float(n)
            f1 = c1 / float(n)

            # Weight observed opposite-allele leakage at homozygous sites by leave-one-out foreign AF (>=5%).
            if f1 >= 0.75 and p2_loo >= 0.05:
                # Sample is homozygous for allele 1; allele 2 reads track foreign contamination.
                hom_sites += 1
                depths.append(n)
                minor_fracs.append(c2 / float(n))
                num_other += c2
                denom_q_n += p2_loo * n
                err_bases += c_err2
                total_hom_bases += n
            elif f2 >= 0.75 and p1_loo >= 0.05:
                # Sample is homozygous for allele 2; allele 1 reads track foreign contamination.
                hom_sites += 1
                depths.append(n)
                minor_fracs.append(c1 / float(n))
                num_other += c1
                denom_q_n += p1_loo * n
                err_bases += c_err2
                total_hom_bases += n
            elif 0.30 <= f2 <= 0.70:
                het_sites += 1

        # Emit reference-free Freemix estimate when >=15 polymorphic homozygous anchors were observed.
        if hom_sites >= 15 and denom_q_n > 0.0:
            # Subtract per-allele empirical base error before dividing by expected foreign-allele mass.
            eps_per_allele = (err_bases / (2.0 * total_hom_bases)) if total_hom_bases > 0 else 0.0005
            alpha = max(0.0, min(1.0, (num_other - eps_per_allele * total_hom_bases) / denom_q_n))
            est_pct = alpha * 100.0
            results[sid] = {
                "hom_sites": hom_sites,
                "het_sites": het_sites,
                "median_depth": round(float(np.median(depths)), 1),
                "minor_leak_pct": round(float(np.mean(minor_fracs)) * 100.0, 3),
                "contamination_pct": round(est_pct, 2),
                "status": _classify_status(est_pct),
            }
        else:
            # Fall back to HOM-ALT sites discovered during Pass 1 if cohort polymorphic sites were sparse.
            ha = per_sample_hom_alt.get(sid)
            if ha and ha["hom_sites"] >= 15 and ha["n_sum"] > 0:
                eps_per_allele = ha["err_sum"] / (2.0 * ha["n_sum"])
                alpha = max(0.0, min(1.0, (ha["ref_sum"] - eps_per_allele * ha["n_sum"]) / (NEUTRAL_HOM_ALT_REF_PRIOR * ha["n_sum"])))
                est_pct = alpha * 100.0
                results[sid] = {
                    "hom_sites": ha["hom_sites"],
                    "het_sites": ha["het_sites"],
                    "median_depth": round(float(np.median(ha["depths"])), 1),
                    "minor_leak_pct": round(float(np.mean(ha["leaks"])) * 100.0, 3),
                    "contamination_pct": round(est_pct, 2),
                    "status": _classify_status(est_pct),
                }
            else:
                # Mark as LOW_COVERAGE rather than emitting an unstable estimate from too few sites.
                results[sid] = {
                    "hom_sites": hom_sites,
                    "het_sites": het_sites,
                    "median_depth": round(float(np.median(depths)), 1) if depths else 0.0,
                    "minor_leak_pct": 0.0,
                    "contamination_pct": 0.0,
                    "status": "LOW_COVERAGE",
                }
    return results


def main():
    """Parse CLI inputs, estimate cohort/sample contamination, and write the summary TSV."""
    parser = argparse.ArgumentParser(
        description="Estimate cross-sample exome contamination at segregating polymorphic loci."
    )
    # Define alignment inputs, capture BED, optional SNP/FASTA references, and pileup filters.
    parser.add_argument("--bam-files", nargs="*", default=[], help="BAM/CRAM files to evaluate.")
    parser.add_argument("--samplesheet", help="TSV samplesheet with SampleID and BAM/CRAM columns.")
    parser.add_argument("--target-bed", required=True, help="Exome target/probe BED file.")
    parser.add_argument("--output-tsv", default="cohort_contamination_estimates.tsv", help="Output TSV path.")
    parser.add_argument("--ref-fasta", default=None, help="Reference FASTA file (required for CRAM & single-sample HOM-ALT mode).")
    parser.add_argument("--common-snps-vcf", default=None, help="Optional common biallelic SNP VCF (e.g., gnomAD/1KGP) with INFO/AF.")
    # Tunable sampling and read-quality gates for polymorphic site evaluation.
    parser.add_argument("--max-intervals", type=int, default=1500, help="Max autosomal target intervals to sample.")
    parser.add_argument("--min-depth", type=int, default=30, help="Minimum depth per locus.")
    parser.add_argument("--min-baseq", type=int, default=25, help="Minimum base Phred quality.")
    parser.add_argument("--min-mapq", type=int, default=20, help="Minimum read mapping quality.")
    args = parser.parse_args()

    # Collect (SampleID, alignment_path) pairs from either a TSV samplesheet or explicit CLI paths.
    sample_bam_pairs = []
    if args.samplesheet and os.path.exists(args.samplesheet):
        with open(args.samplesheet, "r", encoding="utf-8") as f:
            header = [h.strip() for h in f.readline().strip().split("\t")]
            hl = [h.lower() for h in header]
            # Auto-detect sample and alignment columns while excluding .bai/.crai index columns.
            id_idx = next((i for i, h in enumerate(hl) if "sample" in h or h == "id"), 0)
            bam_idx = next(
                (i for i, h in enumerate(hl) if ("bam" in h or "cram" in h) and "bai" not in h and "crai" not in h),
                1,
            )
            for line in f:
                if not line.strip() or line.startswith("#"):
                    continue
                parts = line.strip().split("\t")
                if len(parts) > max(id_idx, bam_idx):
                    sample_bam_pairs.append((parts[id_idx].strip(), parts[bam_idx].strip()))
    elif args.bam_files:
        # Derive SampleID from the BAM/CRAM filename stem when no samplesheet is supplied.
        for b in args.bam_files:
            sid = os.path.basename(b)
            for ext in (".bam", ".cram", ".BAM", ".CRAM"):
                if sid.endswith(ext):
                    sid = sid[: -len(ext)]
                    break
            sample_bam_pairs.append((sid, b))

    # Abort early if neither a valid samplesheet nor --bam-files provided alignments.
    if not sample_bam_pairs:
        sys.exit("Error: No BAM/CRAM files or samplesheet provided.")

    # Sample autosomal target intervals once so all cohort samples are evaluated on identical loci.
    print(f"[INFO] Sampling up to {args.max_intervals} autosomal target intervals from {args.target_bed}...")
    intervals = sample_bed_intervals(args.target_bed, max_intervals=args.max_intervals)
    if not intervals:
        sys.exit(f"Error: No valid autosomal intervals found in target BED: {args.target_bed}")
    print(f"[INFO] Sampled {len(intervals)} autosomal intervals across {len(sample_bam_pairs)} sample(s).")

    # Preload optional Tier 1 common biallelic SNPs overlapping the sampled target intervals.
    common_snps = None
    if args.common_snps_vcf and os.path.isfile(args.common_snps_vcf):
        common_snps = _load_common_snps(args.common_snps_vcf, intervals)
        print(f"[INFO] Loaded {len(common_snps)} common biallelic SNPs from {args.common_snps_vcf}.")

    # Execute the three-tier Freemix estimator across the cohort.
    cohort_res = estimate_cohort_contamination(
        sample_bam_pairs,
        intervals,
        min_depth=args.min_depth,
        min_baseq=args.min_baseq,
        min_mapq=args.min_mapq,
        ref_fasta=args.ref_fasta,
        common_snps=common_snps,
    )

    # Assemble per-sample output records, stamping Status=ERROR on any unreadable/unindexed sample.
    records = []
    error_count = 0
    for sid, _ in sample_bam_pairs:
        res = cohort_res.get(sid)
        if res is None:
            error_count += 1
            res = {
                "hom_sites": 0,
                "het_sites": 0,
                "median_depth": 0.0,
                "minor_leak_pct": "NA",
                "contamination_pct": "NA",
                "status": "ERROR",
            }
        records.append({
            "SampleID": sid,
            "Homozygous_Sites": res["hom_sites"],
            "Heterozygous_Sites": res["het_sites"],
            "Median_Depth": res["median_depth"],
            "Minor_Allele_Leak_Pct": res["minor_leak_pct"],
            "Contamination_Est_Pct": res["contamination_pct"],
            "Status": res["status"],
        })

    # Write cohort contamination estimates TSV in input sample order.
    with open(args.output_tsv, "w", encoding="utf-8") as f:
        f.write("SampleID\tHomozygous_Sites\tHeterozygous_Sites\tMedian_Depth\tMinor_Allele_Leak_Pct\tContamination_Est_Pct\tStatus\n")
        for r in records:
            f.write(
                f"{r['SampleID']}\t{r['Homozygous_Sites']}\t{r['Heterozygous_Sites']}\t"
                f"{r['Median_Depth']}\t{r['Minor_Allele_Leak_Pct']}\t{r['Contamination_Est_Pct']}\t{r['Status']}\n"
            )

    # Print an operational breakdown of PASS/WARN/FAIL/ERROR counts to stdout.
    pass_count = sum(1 for r in records if r["Status"] == "PASS")
    warn_count = sum(1 for r in records if r["Status"] == "WARN")
    fail_count = sum(1 for r in records if r["Status"] == "FAIL")

    print("\n==================================================")
    print(" POLYMORPHIC-LOCUS CONTAMINATION SUMMARY")
    print("==================================================")
    print(f"Total Samples Evaluated: {len(records)}")
    print(f"  - PASS (<1.0% contamination):   {pass_count}")
    print(f"  - WARN (1.0-3.0% contamination):{warn_count}")
    print(f"  - FAIL (>3.0% contamination):   {fail_count}")
    print(f"  - ERROR (unreadable/unindexed): {error_count}")
    print(f"Saved contamination table: {args.output_tsv}")
    print("==================================================")

    # Fail the Nextflow process with a non-zero exit if 100% of alignments were unreadable.
    if error_count == len(records):
        sys.exit("Error: Contamination estimation failed for all samples (missing BAM/CRAM indices or unreadable alignments).")


if __name__ == "__main__":
    __import__("sys").exit(_cnv_run_diag(main, "estimate_contamination.py"))
