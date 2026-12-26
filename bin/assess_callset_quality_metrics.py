#!/usr/bin/env python3
"""
=================================================================================================
MODULE: assess_callset_quality_metrics.py
REPOSITORY: CNV-Caller-Combiner
PURPOSE: Multi-Stage Callset Quality Audit & Bioinformatic Forensic Assessment
=================================================================================================

SCIENTIFIC RATIONALE & QUALITY AUDITING:
-------------------------------------------------------------------------------------------------
Monitoring copy number variant discovery across progressive bioinformatic stages requires quantifying
callset integrity, size distribution shifts, biophysical plausibility, and sample burden anomalies:
  1. DEL/DUP Ratio Equilibrium:
     In human germline exomes, natural selection and biophysical mechanisms maintain a deletion-to-duplication
     ratio between 1.0 and 1.5. A severe imbalance (e.g. DEL/DUP > 5.0) signals pervasive hybridization dropout
     or threshold over-stringency.
  2. Single-Probe Fraction & Size Compression:
     Evaluating the proportion of single-probe events tracks false-positive noise reduction: while true
     focal single-exon CNVs exist, excessive single-probe inflation (>80%) indicates probe hybridization instability.
  3. Sample Call Burden & Outlier Isolation:
     Most healthy exomes contain 5 to 25 rare germline CNVs. Samples with >200 calls represent technical
     degradation outliers whose elevated noise requires flagging.

CROSS-STAGE TELEMETRY:
-------------------------------------------------------------------------------------------------
Evaluates callsets across all 10 pipeline stages:
  - Stage 1: Raw caller emissions
  - Stage 2: Quality-filtered VCFs
  - Stage 3: Phred-normalised records
  - Stage 4: Intra-sample merged consensus (Truvari/SURVIVOR)
  - Stage 5: Breakpoint-refined (SvABA/DRAGEN breakends)
  - Stage 6: Cohort-merged & Rarity-filtered (AF_internal <= 1%)
  - Stage 7: CatBoost machine learning prioritized (P >= 0.50)
  - Stage 8: AnnotSV functionally annotated
  - Stage 9: ACMG/ClinGen Class 1-5 clinically stratified
=================================================================================================
"""

import argparse
import glob
import gzip
import os
import sys
from bisect import bisect_left
import numpy as np
import pandas as pd


# --- Shared CNV-Caller-Combiner error-handling & exact interval utilities ---
try:
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
    from lib.interval_utils import build_interval_index as _build_interval_index, count_overlaps as _count_overlaps
    from lib.sample_burden_qc import classify_sample_burden_records as _classify_sample_burden_records
except Exception:
    # Provide lightweight fallbacks when executed outside the repository tree
    _build_interval_index = None
    _count_overlaps = None
    _classify_sample_burden_records = None
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        """Log suppressed exceptions to stderr when CNV_DEBUG is enabled."""
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        """Run fn directly when shared diagnostic helpers are unavailable."""
        return fn() or 0
# ---------------------------------------------------------------------------

# Parse CLI flags for multi-stage VCF inputs, quarantine thresholds, and optional exports.
def parse_args():
    """Parse CLI arguments for callset quality auditing, quarantine rules, and attrition tracking."""
    parser = argparse.ArgumentParser(description="Assess CNV callset quality metrics.")
    # Input VCF globs, pipeline stage identifier, and caller profile overrides.
    parser.add_argument("--vcf-files", nargs="+", required=True, help="Input VCF file(s) or glob pattern.")
    parser.add_argument("--stage-name", required=True, help="Descriptive name of the pipeline callset stage.")
    parser.add_argument("--caller", default=None, help="Optional explicit caller name for caller-specific sample burden disqualification thresholds (auto-inferred from --stage-name if omitted).")
    # Sample-level noise quarantine cutoffs (total burden, hom-DEL bursts, DEL:DUP collapse, aneuploidy shield).
    parser.add_argument("--outlier-threshold", type=float, default=None, help="Optional explicit per-sample call-count disqualification cutoff (overrides caller/adaptive Tukey fence).")
    parser.add_argument("--hom-del-cutoff", type=int, default=20, help="Per-sample homozygous (1/1) deletion burst threshold for clinical quarantine flagging (default: 20).")
    parser.add_argument("--del-dup-ratio-cutoff", type=float, default=5.0, help="Per-sample DEL:DUP polarity collapse threshold when DEL burden is elevated (default: 5.0).")
    parser.add_argument("--aneuploidy-chrom-frac", type=float, default=0.70, help="Single-chromosome call concentration fraction protecting suspected aneuploidy from noise quarantine (default: 0.70).")
    parser.add_argument("--output-quarantine-tsv", default=None, help="Optional TSV path listing flagged samples classified as POOR_QUALITY_LIBRARY_NOISE vs SUSPECTED_ANEUPLOIDY_OR_LOCALISED.")
    # Cross-stage attrition chaining and output report destinations.
    parser.add_argument("--stage-num", type=int, default=None, help="Stage sequence number across the 15-stage workflow (1-15).")
    parser.add_argument("--previous-stage-summary", default=None, help="Path to previous stage quality summary file or JSON.")
    parser.add_argument("--is-invariant-stage", action="store_true", default=False, help="Enforce non-decrease assertion (Delta N == 0, Delta Probes == 0).")
    parser.add_argument("--probes-bed", default=None, help="Target capture probes BED file.")
    parser.add_argument("--output-summary", required=True, help="Output text summary report path.")
    parser.add_argument("--output-csv", default=None, help="Optional detailed per-variant CSV path.")
    parser.add_argument("--output-json", default=None, help="Optional JSON summary path.")
    return parser.parse_args()


# Caller- and stage-specific per-sample call-burden disqualification floors
# Anchored in Babadi et al. (Nat. Genet. 2023, GATK-gCNV >200 raw / >35 QS>20),
# Plagnol et al. (2012), Fromer et al. (2012), Backenroth et al. (2014),
# Packer et al. (2016), Talevich et al. (2016), and empirical DDD-UK 90-exome distributions.
CALLER_BURDEN_FLOORS = {
    # caller_key: (raw_floor, filtered_floor)
    "canoes": (30, 25),
    "clamms": (50, 30),
    "cnvkit": (30, 20),
    "exomedepth": (300, 140),
    "gcnv": (200, 55),
    "xhmm": (250, 125),
    "dragen_cnv": (500, 350),
    "dragen_sv": (50, 50),
    "svaba": (300, 300),
    "rare_postmerge": (50, 50),
    "generic": (200, 200),
}


def resolve_caller_burden_floor(stage_name, caller_override=None):
    """
    Resolve (caller_key, stage_tier, floor_calls) from --caller and --stage-name.
    """
    sname = (stage_name or "").lower()
    raw_caller = (caller_override or "").strip().lower()
    probe_text = f"{raw_caller} {sname}"

    # Determine whether the stage represents raw calls, quality-filtered calls, or rare post-merge CNVs
    if any(tok in sname for tok in ("rare", "frequency", "iaf", "insilico", "catboost", "acmg", "annot")):
        stage_tier = "rare_postmerge"
    elif any(tok in sname for tok in ("quality_filtered", "filtered", "normalis", "normaliz", "merged", "refined", "consensus")):
        stage_tier = "filtered"
    elif "raw" in sname or "1_raw" in sname:
        stage_tier = "raw"
    else:
        stage_tier = "filtered"

    # Match the most specific caller profile first (e.g. DRAGEN SV before DRAGEN CNV)
    caller_key = "generic"
    if "dragen" in probe_text and ("_sv" in probe_text or "dragen-sv" in probe_text or "dragen_sv" in probe_text or "manta" in probe_text):
        caller_key = "dragen_sv"
    elif "dragen" in probe_text:
        caller_key = "dragen_cnv"
    elif "svaba" in probe_text:
        caller_key = "svaba"
    elif "canoes" in probe_text:
        caller_key = "canoes"
    elif "clamms" in probe_text:
        caller_key = "clamms"
    elif "cnvkit" in probe_text:
        caller_key = "cnvkit"
    elif "exomedepth" in probe_text:
        caller_key = "exomedepth"
    elif "gcnv" in probe_text or "gatk" in probe_text:
        caller_key = "gcnv"
    elif "xhmm" in probe_text:
        caller_key = "xhmm"
    elif stage_tier == "rare_postmerge":
        caller_key = "rare_postmerge"

    # Enforce the strict 50-call ceiling for generic rare post-merge callsets
    raw_floor, filt_floor = CALLER_BURDEN_FLOORS[caller_key]
    if stage_tier == "rare_postmerge" and caller_key == "generic":
        return ("rare_postmerge", stage_tier, 50)
    floor_val = raw_floor if stage_tier == "raw" else filt_floor
    return (caller_key, stage_tier, floor_val)


def audit_stage_attrition(stage_current, stage_previous, stage_num, is_invariant_stage=False):
    """
    Audits probe and variant counts between sequential stages and verifies invariants.
    """
    # Normalise list/set or scalar variant and probe counts for both current and previous stages
    v_curr = len(stage_current['variants']) if isinstance(stage_current.get('variants'), (list, set)) else int(stage_current.get('variants', 0))
    p_curr = len(stage_current['probes']) if isinstance(stage_current.get('probes'), (list, set)) else int(stage_current.get('probes', 0))
    v_prev = len(stage_previous['variants']) if isinstance(stage_previous.get('variants'), (list, set)) else int(stage_previous.get('variants', 0))
    p_prev = len(stage_previous['probes']) if isinstance(stage_previous.get('probes'), (list, set)) else int(stage_previous.get('probes', 0))

    # Compute percentage reduction relative to the immediately preceding stage
    attrition_variant_pct = ((v_prev - v_curr) / v_prev) * 100 if v_prev > 0 else 0.0
    attrition_probe_pct   = ((p_prev - p_curr) / p_prev) * 100 if p_prev > 0 else 0.0

    print(f"--- Stage {stage_num}: Attrition Audit ---")
    print(f"  Variants: {v_prev:,} -> {v_curr:,} (Reduction: {attrition_variant_pct:.2f}%)")
    print(f"  Probes:   {p_prev:,} -> {p_curr:,} (Reduction: {attrition_probe_pct:.2f}%)")

    # Enforce strict non-decrease invariants on annotation/normalisation pass-through stages
    if is_invariant_stage:
        assert v_curr == v_prev, (
            f"INVARIANT VIOLATION at Stage {stage_num}: "
            f"Variant count decreased from {v_prev} to {v_curr}!"
        )
        assert p_curr == p_prev, (
            f"INVARIANT VIOLATION at Stage {stage_num}: "
            f"Probe count decreased from {p_prev} to {p_curr}!"
        )
        print(f"  [PASSED] Invariant verified: 100% preservation across Stage {stage_num}.")

    return {
        'stage_num': stage_num,
        'prev_variants': v_prev,
        'prev_probes': p_prev,
        'variants': v_curr,
        'probes': p_curr,
        'variant_attrition_pct': attrition_variant_pct,
        'probe_attrition_pct': attrition_probe_pct,
        'is_invariant_stage': is_invariant_stage
    }


def parse_previous_stage_metrics(filepath):
    """Extracts variant count and total probe count from a previous stage report."""
    # Return None immediately when no previous summary file is supplied or present on disk.
    if not filepath or not os.path.exists(filepath):
        return None
    counts = {'variants': 0, 'probes': 0}
    # Support both structured JSON telemetry files and plain-text summary reports.
    try:
        if filepath.endswith('.json'):
            import json
            # Read total call and probe keys emitted by an earlier stage's --output-json file.
            with open(filepath, 'r') as f:
                d = json.load(f)
                counts['variants'] = d.get('total_calls', d.get('variants', 0))
                counts['probes'] = d.get('total_probes', d.get('probes', 0))
        else:
            # Scan formatted plain-text summary headers and fallback arrow-formatted attrition rows.
            with open(filepath, 'r', encoding='utf-8', errors='replace') as f:
                for line in f:
                    line = line.strip()
                    if line.startswith('Total CNV Calls:'):
                        counts['variants'] = int(line.split(':', 1)[1].replace(',', '').strip())
                    elif (
                        line.startswith('Total Evaluated Probes:')
                        or line.startswith('Total Footprint Probes:')
                        or line.startswith('Current Stage Footprint Probes:')
                    ):
                        counts['probes'] = int(line.split(':', 1)[1].split('(')[0].replace(',', '').strip())
                    elif 'Variants:' in line and '->' in line:
                        parts = line.split('->')
                        counts['variants'] = int(parts[1].split('(')[0].replace(',', '').strip())
    except Exception as e:
        sys.stderr.write(f"Warning: Failed parsing previous summary {filepath}: {e}\n")
    return counts


def standardize_chrom(c):
    """Strip any leading 'chr' prefix so GRCh37/GRCh38 chromosome keys match uniformly."""
    # Normalise both 'chr1' and '1' representations onto bare contig identifiers.
    c_str = str(c).strip()
    if c_str.lower().startswith("chr"):
        return c_str[3:]
    return c_str


def load_probes(probes_bed_path):
    """Load target capture BED intervals per chromosome into fast overlap lookup indices."""
    # Skip probe indexing gracefully when no target capture BED is provided.
    if not probes_bed_path or not os.path.exists(probes_bed_path):
        return None
    raw_by_chrom = {}
    # Parse valid 0-based half-open BED intervals while skipping header and browser lines.
    try:
        with open(probes_bed_path, "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                    continue
                parts = line.split("\t")
                if len(parts) < 3:
                    continue
                chrom = standardize_chrom(parts[0])
                # Discard malformed or inverted intervals where end <= start.
                try:
                    start = int(parts[1])
                    end = int(parts[2])
                except ValueError:
                    continue
                if end <= start:
                    continue
                raw_by_chrom.setdefault(chrom, []).append((start, end))

        # Build shared IntervalIndex trees when available, else store sorted start/end arrays.
        probes_by_chrom = {}
        for chrom, ivs in raw_by_chrom.items():
            if _build_interval_index is not None:
                probes_by_chrom[chrom] = _build_interval_index(ivs)
            else:
                paired = sorted(ivs)
                probes_by_chrom[chrom] = {
                    "starts": [p[0] for p in paired],
                    "ends": [p[1] for p in paired],
                }
        return probes_by_chrom
    except Exception as e:
        sys.stderr.write(f"Warning: Failed to load probes BED {probes_bed_path}: {e}\n")
        return None


def count_overlapping_probes(probes_by_chrom, chrom, start, end):
    """Exact overlap count against 0-based BED intervals (AUD-082; zero 50 kb cutoff)."""
    # Return None when probes were not loaded or contig has no capture targets.
    if not probes_by_chrom or chrom not in probes_by_chrom:
        return None
    entry = probes_by_chrom[chrom]
    if end <= start:
        return 0
    # Use the shared O(log N + k) interval index when available, otherwise perform exact linear scan.
    if _count_overlaps is not None and not isinstance(entry, dict):
        return _count_overlaps(entry, start, end)
    # Linear fallback verifies strict half-open interval overlap (s < end and e > start).
    starts = entry["starts"]
    ends = entry["ends"]
    return sum(1 for s, e in zip(starts, ends) if s < end and e > start)


def parse_vcf_records(filepath, probes_by_chrom=None, header_samples_out=None):
    """Parse variant coordinates, SV types, probe support, and carrier/hom-DEL status from a VCF."""
    records = []
    opener = gzip.open if filepath.endswith(".gz") else open
    sample_ids = []

    try:
        with opener(filepath, "rt", encoding="utf-8", errors="replace") as f:
            for line in f:
                # Extract sample column headers and seed header_samples_out for 0-call tracking
                if line.startswith("#"):
                    if line.startswith("#CHROM"):
                        parts = line.strip().split("\t")
                        if len(parts) > 9:
                            sample_ids = parts[9:]
                        if header_samples_out is not None:
                            if sample_ids:
                                header_samples_out.update(sample_ids)
                            else:
                                fname_sample = os.path.basename(filepath).split(".")[0].split("_")[0]
                                if fname_sample:
                                    header_samples_out.add(fname_sample)
                    continue

                parts = line.strip().split("\t")
                if len(parts) < 8:
                    continue

                # Parse core locus fields and optional numeric QUAL value
                chrom = standardize_chrom(parts[0])
                try:
                    pos = int(parts[1])
                except ValueError:
                    continue

                # Extract REF/ALT alleles, numeric QUAL, FILTER tag, and raw INFO payload.
                ref = parts[3]
                alt = parts[4]
                qual_str = parts[5]
                try:
                    qual = float(qual_str) if qual_str not in (".", "", "NA") else None
                except ValueError:
                    qual = None
                filter_status = parts[6]
                info = parts[7]

                # Determine END coordinate (AUD-089: fallback to pos + svlen when END absent).
                end = pos + max(1, len(ref))
                has_explicit_end = False
                svlen = None
                svtype = "CNV"

                # Scan INFO key-value pairs for END, SVLEN, and SVTYPE tags.
                for tag in info.split(";"):
                    if tag.startswith("END="):
                        try:
                            end = int(tag.split("=", 1)[1])
                            has_explicit_end = True
                        except ValueError as _exc:
                            _cnv_log_suppressed("assess_callset_quality_metrics.py:end", _exc)
                    elif tag.startswith("SVLEN="):
                        try:
                            svlen = abs(int(tag.split("=", 1)[1].split(",")[0]))
                        except ValueError as _exc:
                            _cnv_log_suppressed("assess_callset_quality_metrics.py:svlen", _exc)
                    elif tag.startswith("SVTYPE="):
                        svtype = tag.split("=", 1)[1].strip().upper()

                # Synthesise END from SVLEN only when no explicit INFO/END tag was present.
                if not has_explicit_end and svlen is not None and svlen > 0:
                    end = pos + svlen

                # Infer SVTYPE from symbolic ALT alleles when INFO/SVTYPE is missing or generic.
                if alt in ("<DEL>", "DEL"):
                    svtype = "DEL"
                elif alt in ("<DUP>", "DUP"):
                    svtype = "DUP"
                elif svtype not in ("DEL", "DUP"):
                    if "DEL" in alt:
                        svtype = "DEL"
                    elif "DUP" in alt:
                        svtype = "DUP"

                # Prefer positive INFO/SVLEN; otherwise derive positive span from end - pos.
                length = svlen if (svlen is not None and svlen > 0) else max(1, end - pos)

                # Overlapping probes using 0-based BED query start (AUD-082 / AUD-089).
                probe_count = count_overlapping_probes(probes_by_chrom, chrom, max(0, pos - 1), end)

                # Associated samples + homozygous deletion carriers (AUD-089: bounds-checked GT/CN extraction).
                samples_with_variant = []
                hom_del_samples = []
                is_autosome = chrom not in ("chrX", "chrY", "chrM", "chrMT")
                if len(parts) > 9 and sample_ids:
                    # Locate GT and CN offsets dynamically from column 9 FORMAT specification.
                    fmt_keys = parts[8].split(":")
                    gt_idx = fmt_keys.index("GT") if "GT" in fmt_keys else -1
                    cn_idx = fmt_keys.index("CN") if "CN" in fmt_keys else -1
                    for s_idx, s_val in enumerate(parts[9:]):
                        if s_idx < len(sample_ids):
                            s_name = sample_ids[s_idx]
                            s_fields = s_val.split(":")
                            is_carrier = False
                            is_hom_alt = False
                            # Inspect GT when present; fall back to non-missing sample entry otherwise.
                            if gt_idx >= 0:
                                if gt_idx < len(s_fields):
                                    s_gt = s_fields[gt_idx]
                                    if s_gt not in ("0/0", "0|0", "./.", ".|.", ".", "0", ""):
                                        is_carrier = True
                                        # Identify biallelic homozygous alternative genotypes (e.g. 1/1).
                                        alleles = [a for a in s_gt.replace("|", "/").split("/") if a not in ("", ".")]
                                        if len(alleles) >= 2 and all(a != "0" for a in alleles):
                                            is_hom_alt = True
                            else:
                                if s_val not in ("./.", ".|.", ".", ""):
                                    is_carrier = True
                            if is_carrier:
                                samples_with_variant.append(s_name)
                                # Flag homozygous deletions via 1/1 genotype or autosomal CN==0.
                                if svtype == "DEL":
                                    if is_hom_alt:
                                        hom_del_samples.append(s_name)
                                    elif is_autosome and cn_idx >= 0 and cn_idx < len(s_fields):
                                        try:
                                            if int(float(s_fields[cn_idx])) == 0:
                                                hom_del_samples.append(s_name)
                                        except ValueError:
                                            pass
                else:
                    # Single-sample VCF without FORMAT/sample columns: derive sample name from filename.
                    fname_sample = os.path.basename(filepath).split(".")[0].split("_")[0]
                    samples_with_variant = [fname_sample]

                # Append normalised variant record for cohort aggregation and CSV export.
                records.append({
                    "chrom": chrom,
                    "pos": pos,
                    "end": end,
                    "length": length,
                    "svtype": svtype,
                    "qual": qual,
                    "filter": filter_status,
                    "probes": probe_count,
                    "samples": samples_with_variant,
                    "hom_del_samples": hom_del_samples,
                    "num_samples": len(samples_with_variant)
                })

    except Exception as e:
        sys.stderr.write(f"Warning: Error reading VCF {filepath}: {e}\n")

    return records


def compute_subset_metrics(sub_df, sample_ids_list, total_records, caller_floor=200.0, explicit_cutoff=None, stage_tier="filtered"):
    """Computes size, probe, quality, and adaptive caller-aware sample burden metrics."""
    # Return zeroed summary structure cleanly when a subset (e.g. DUP-only) has no calls
    count = len(sub_df)
    if count == 0:
        eff_cut = float(explicit_cutoff) if explicit_cutoff is not None else float(caller_floor)
        return {
            "count": 0,
            "pct": 0.0,
            "len_min": 0, "len_q25": 0, "len_median": 0, "len_mean": 0.0, "len_q75": 0, "len_max": 0, "len_iqr": 0,
            "footprint_mb": 0.0,
            "probe_median": 0.0, "probe_mean": 0.0, "single_probe_pct": 0.0, "multi_probe_pct": 0.0,
            "qual_min": 0.0, "qual_median": 0.0, "qual_mean": 0.0, "qual_max": 0.0,
            "sample_mean": 0.0, "sample_median": 0.0, "sample_std": 0.0,
            "sample_p95": 0.0, "sample_max": 0,
            "tukey_outer_fence": 0.0, "mad_5sigma_fence": 0.0,
            "outlier_cutoff": eff_cut, "outlier_samples": 0, "outlier_sample_ids": []
        }

    # Express subset call count as a percentage of the overall evaluated callset.
    pct = (count / total_records) * 100.0 if total_records > 0 else 0.0

    # Compute size distribution quantiles (min, Q25, median, mean, Q75, max, IQR) and Mb footprint.
    lengths = sub_df["length"].values
    len_min = int(np.min(lengths))
    len_q25 = int(np.percentile(lengths, 25))
    len_median = int(np.median(lengths))
    len_mean = float(np.mean(lengths))
    len_q75 = int(np.percentile(lengths, 75))
    len_max = int(np.max(lengths))
    len_iqr = len_q75 - len_q25
    footprint_mb = float(np.sum(lengths)) / 1e6

    # Compute target-probe overlap statistics including single-probe (1) vs multi-probe (>=3) shares.
    probe_vals = [p for p in sub_df["probes"].dropna().values if p is not None]
    if probe_vals:
        probe_median = float(np.median(probe_vals))
        probe_mean = float(np.mean(probe_vals))
        single_probe_pct = (sum(1 for p in probe_vals if p == 1) / len(probe_vals)) * 100.0
        multi_probe_pct = (sum(1 for p in probe_vals if p >= 3) / len(probe_vals)) * 100.0
    else:
        # Emit zeros cleanly when no target capture BED was supplied for probe counting.
        probe_median, probe_mean, single_probe_pct, multi_probe_pct = 0.0, 0.0, 0.0, 0.0

    # Summarise non-missing numeric QUAL scores across the variant subset.
    qual_vals = [q for q in sub_df["qual"].dropna().values if q is not None and not np.isnan(q)]
    if qual_vals:
        qual_min = float(np.min(qual_vals))
        qual_median = float(np.median(qual_vals))
        qual_mean = float(np.mean(qual_vals))
        qual_max = float(np.max(qual_vals))
    else:
        qual_min, qual_median, qual_mean, qual_max = 0.0, 0.0, 0.0, 0.0

    # Tally per-sample call burden across all cohort samples (including 0-call controls).
    sample_sub_counts = {s: 0 for s in sample_ids_list}
    for rec_samples in sub_df["samples"]:
        for s in rec_samples:
            sample_sub_counts[s] = sample_sub_counts.get(s, 0) + 1

    # Compute robust Tukey (Q75 + 3*IQR) and MAD-based (1.4826 consistency factor) fences.
    counts_arr = list(sample_sub_counts.values()) if sample_sub_counts else []
    if counts_arr:
        arr_f = np.asarray(counts_arr, dtype=float)
        sample_mean = float(np.mean(arr_f))
        sample_median = float(np.median(arr_f))
        sample_std = float(np.std(arr_f))
        sample_p95 = float(np.percentile(arr_f, 95))
        sample_max = int(np.max(arr_f))
        q25, q75 = np.percentile(arr_f, [25, 75])
        tukey_outer_fence = float(q75 + 3.0 * (q75 - q25))
        mad = float(np.median(np.abs(arr_f - sample_median)))
        mad_5sigma_fence = float(sample_median + 5.0 * 1.4826 * mad)
        # Select effective outlier cutoff based on explicit override, rare clinical cap, or adaptive fence.
        if explicit_cutoff is not None:
            outlier_cutoff = float(explicit_cutoff)
        elif stage_tier == "rare_postmerge":
            # Clinical rare-CNV ceiling (<=50 rare IAF<1% calls) must never be inflated by a noisy batch.
            outlier_cutoff = float(caller_floor)
        elif len(counts_arr) >= 5:
            # Require at least 5 samples before allowing an adaptive Tukey fence above the caller floor.
            outlier_cutoff = max(float(caller_floor), tukey_outer_fence)
        else:
            outlier_cutoff = float(caller_floor)
        outlier_sample_ids = sorted(s for s, c in sample_sub_counts.items() if c > outlier_cutoff)
        outlier_samples = len(outlier_sample_ids)
    else:
        # Handle cohorts with no identifiable sample columns safely.
        sample_mean = sample_median = sample_std = sample_p95 = 0.0
        sample_max = 0
        tukey_outer_fence = mad_5sigma_fence = 0.0
        outlier_cutoff = float(explicit_cutoff) if explicit_cutoff is not None else float(caller_floor)
        outlier_sample_ids = []
        outlier_samples = 0

    # Return unified dictionary consumed by both text reports and JSON telemetry exports.
    return {
        "count": count,
        "pct": pct,
        "len_min": len_min, "len_q25": len_q25, "len_median": len_median, "len_mean": len_mean,
        "len_q75": len_q75, "len_max": len_max, "len_iqr": len_iqr,
        "footprint_mb": footprint_mb,
        "probe_median": probe_median, "probe_mean": probe_mean,
        "single_probe_pct": single_probe_pct, "multi_probe_pct": multi_probe_pct,
        "qual_min": qual_min, "qual_median": qual_median, "qual_mean": qual_mean, "qual_max": qual_max,
        "sample_mean": sample_mean, "sample_median": sample_median, "sample_std": sample_std,
        "sample_p95": sample_p95, "sample_max": sample_max,
        "tukey_outer_fence": tukey_outer_fence, "mad_5sigma_fence": mad_5sigma_fence,
        "outlier_cutoff": outlier_cutoff, "outlier_samples": outlier_samples,
        "outlier_sample_ids": outlier_sample_ids
    }


def classify_sample_burden_anomalies(
    df,
    unique_samples,
    caller_floor,
    outlier_cutoff,
    hom_del_cutoff=20,
    del_dup_ratio_cutoff=5.0,
    aneuploidy_chrom_frac=0.70,
    min_scatter_chroms=3,
):
    """
    Classify each sample into:
      - PASS
      - SUSPECTED_ANEUPLOIDY_OR_LOCALISED (flagged burden concentrated on 1 chrom >= 70%; protected from noise drop)
      - POOR_QUALITY_LIBRARY_NOISE (excess burden, hom-DEL burst >20, or DEL:DUP >5:1 polarity collapse scattered across chroms)
    """
    # Accumulate per-sample total, DEL, DUP, hom-DEL, and per-chromosome call distributions.
    per_sample = {
        s: {"total": 0, "del": 0, "dup": 0, "hom_del": 0, "chroms": {}}
        for s in unique_samples
    }
    if not df.empty:
        # Scan every variant row once to attribute call polarity and chromosome scatter per carrier.
        has_hom = "hom_del_samples" in df.columns
        for row in df.itertuples(index=False):
            chrom = getattr(row, "chrom", "NA")
            svt = getattr(row, "svtype", "CNV")
            for s in getattr(row, "samples", []):
                st = per_sample.setdefault(s, {"total": 0, "del": 0, "dup": 0, "hom_del": 0, "chroms": {}})
                st["total"] += 1
                if svt == "DEL":
                    st["del"] += 1
                elif svt == "DUP":
                    st["dup"] += 1
                st["chroms"][chrom] = st["chroms"].get(chrom, 0) + 1
            if has_hom:
                # Track homozygous deletion carriers independently to catch coverage-dropout storms.
                for hs in getattr(row, "hom_del_samples", []):
                    st = per_sample.setdefault(hs, {"total": 0, "del": 0, "dup": 0, "hom_del": 0, "chroms": {}})
                    st["hom_del"] += 1

    # Delegate to shared lib/sample_burden_qc.py so Stage 14 auditing and Stage 16 quarantine stay 100% aligned.
    if _classify_sample_burden_records is not None:
        return _classify_sample_burden_records(
            per_sample=per_sample,
            caller_floor=caller_floor,
            outlier_cutoff=outlier_cutoff,
            hom_del_cutoff=hom_del_cutoff,
            del_dup_ratio_cutoff=del_dup_ratio_cutoff,
            aneuploidy_chrom_frac=aneuploidy_chrom_frac,
            min_scatter_chroms=min_scatter_chroms,
            min_viable_depth=None,
            mega_hom_del_bp=0,
        )

    # Collect per-sample classifications and summary lists for each anomaly failure mode (standalone fallback).
    classifications = []
    poor_quality_ids = []
    aneuploidy_ids = []
    hom_del_burst_ids = []
    polarity_collapse_ids = []

    # Evaluate every sample against excess burden, homozygous-DEL burst, and DEL:DUP polarity collapse rules.
    for s in sorted(per_sample.keys()):
        st = per_sample[s]
        tot = st["total"]
        dels = st["del"]
        dups = st["dup"]
        hom_dels = st["hom_del"]
        chrom_map = st["chroms"]
        n_chroms = len(chrom_map)
        # Measure single-chromosome concentration to distinguish true aneuploidy from genome-wide noise.
        if chrom_map and tot > 0:
            dom_chrom, dom_cnt = max(chrom_map.items(), key=lambda kv: (kv[1], kv[0]))
            dom_frac = dom_cnt / float(tot)
        else:
            dom_chrom, dom_frac = "NA", 0.0

        # Compute per-sample DEL:DUP ratio and collect all triggered anomaly reason codes.
        dd_ratio = (dels / float(dups)) if dups > 0 else (float("inf") if dels > 0 else 0.0)
        reasons = []
        if tot > outlier_cutoff:
            reasons.append(f"EXCESS_BURDEN({tot}>{outlier_cutoff:.1f})")
        if hom_dels > hom_del_cutoff:
            reasons.append(f"HOM_DEL_BURST({hom_dels}>{hom_del_cutoff})")
            hom_del_burst_ids.append(s)
        if (tot > outlier_cutoff or dels >= caller_floor) and (dups == 0 or dd_ratio > del_dup_ratio_cutoff):
            ratio_lbl = "inf" if dd_ratio == float("inf") else f"{dd_ratio:.1f}"
            reasons.append(f"POLARITY_COLLAPSE(DEL:DUP={ratio_lbl})")
            polarity_collapse_ids.append(s)

        # Protect chromosome-localised events (e.g. trisomy 21 / Turner syndrome) unless hom-DEL burst occurs.
        if not reasons:
            status = "PASS"
        elif dom_frac >= aneuploidy_chrom_frac and hom_dels <= hom_del_cutoff:
            status = "SUSPECTED_ANEUPLOIDY_OR_LOCALISED"
            aneuploidy_ids.append(s)
        elif n_chroms >= min_scatter_chroms or dom_frac < aneuploidy_chrom_frac:
            status = "POOR_QUALITY_LIBRARY_NOISE"
            poor_quality_ids.append(s)
        else:
            status = "SUSPECTED_ANEUPLOIDY_OR_LOCALISED"
            aneuploidy_ids.append(s)

        # Record structured per-sample diagnostic fields for optional quarantine TSV export.
        classifications.append({
            "sample_id": s,
            "status": status,
            "reasons": ";".join(reasons) if reasons else "PASS",
            "total_calls": tot,
            "del_calls": dels,
            "dup_calls": dups,
            "hom_del_calls": hom_dels,
            "del_dup_ratio": None if dd_ratio == float("inf") else round(dd_ratio, 3),
            "dominant_chrom": dom_chrom,
            "dominant_chrom_frac": round(dom_frac, 4),
            "chroms_affected": n_chroms,
        })

    return {
        "poor_quality_count": len(poor_quality_ids),
        "aneuploidy_review_count": len(aneuploidy_ids),
        "hom_del_burst_count": len(hom_del_burst_ids),
        "polarity_collapse_count": len(polarity_collapse_ids),
        "poor_quality_sample_ids": poor_quality_ids,
        "aneuploidy_sample_ids": aneuploidy_ids,
        "hom_del_cutoff": hom_del_cutoff,
        "del_dup_ratio_cutoff": del_dup_ratio_cutoff,
        "aneuploidy_chrom_frac": aneuploidy_chrom_frac,
        "per_sample": classifications,
    }


def main():
    """CLI entrypoint that evaluates callset VCF quality metrics, quarantine flags, and stage attrition."""
    args = parse_args()

    # Expand any glob patterns in vcf_files into a deduplicated, deterministic path list
    all_vcfs = []
    for pattern in args.vcf_files:
        expanded = glob.glob(pattern)
        if expanded:
            all_vcfs.extend(expanded)
        elif os.path.exists(pattern):
            all_vcfs.append(pattern)

    # Emit clean zero-call summaries if no matching VCF inputs exist
    all_vcfs = sorted(list(set(all_vcfs)))
    if not all_vcfs:
        sys.stderr.write(f"Error: No valid VCF files found for pattern: {args.vcf_files}\n")
        with open(args.output_summary, "w", encoding="utf-8") as f:
            f.write(f"# CNV Quality Metrics Assessment: {args.stage_name}\nTotal CNVs: 0\nTotal CNV Calls: 0\nDeletions (DEL): 0 (0.0%)\nDuplications (DUP): 0 (0.0%)\nDEL / DUP Ratio: N/A\nMedian Length: 0 bp\nTotal Genomic Footprint: 0.00 Mb\nMedian Probes per CNV: 0.0\nMean Calls per Sample: 0.0\n")
        if args.output_csv:
            pd.DataFrame(columns=["chrom", "pos", "end", "length", "svtype", "qual", "filter", "probes", "num_samples"]).to_csv(args.output_csv, index=False)
        return

    # Load target capture probes and aggregate variant records across all input VCFs
    probes_by_chrom = load_probes(args.probes_bed)

    all_records = []
    all_header_samples = set()
    sample_call_counts = {}

    for vcf in all_vcfs:
        recs = parse_vcf_records(vcf, probes_by_chrom, header_samples_out=all_header_samples)
        all_records.extend(recs)
        for r in recs:
            for s in r["samples"]:
                sample_call_counts[s] = sample_call_counts.get(s, 0) + 1

    # Seed 0-call samples declared in VCF headers so per-sample burden statistics are unbiased (AUD-089)
    for hs in sorted(all_header_samples):
        sample_call_counts.setdefault(hs, 0)

    # Write zero-variant reports cleanly when all input VCFs are empty
    total_cnvs = len(all_records)
    if total_cnvs == 0:
        with open(args.output_summary, "w", encoding="utf-8") as f:
            f.write(f"# CNV Quality Metrics Assessment: {args.stage_name}\nTotal CNVs: 0\nTotal CNV Calls: 0\nDeletions (DEL): 0 (0.0%)\nDuplications (DUP): 0 (0.0%)\nDEL / DUP Ratio: N/A\nMedian Length: 0 bp\nTotal Genomic Footprint: 0.00 Mb\nMedian Probes per CNV: 0.0\nMean Calls per Sample: 0.0\n")
        if args.output_csv:
            pd.DataFrame(columns=["chrom", "pos", "end", "length", "svtype", "qual", "filter", "probes", "num_samples"]).to_csv(args.output_csv, index=False)
        return

    # Partition variants into DEL, DUP, and other/complex subsets
    df = pd.DataFrame(all_records)
    unique_samples = sorted(sample_call_counts.keys())
    num_unique_samples = len(unique_samples)

    del_df = df[df["svtype"] == "DEL"]
    dup_df = df[df["svtype"] == "DUP"]
    other_df = df[~df["svtype"].isin(["DEL", "DUP"])]

    # Resolve caller- and stage-specific burden disqualification profile
    caller_key, stage_tier, caller_floor = resolve_caller_burden_floor(args.stage_name, args.caller)

    # Compute subset metrics with caller-aware adaptive disqualification cutoff
    tot_m = compute_subset_metrics(
        df, unique_samples, total_cnvs, caller_floor=caller_floor, explicit_cutoff=args.outlier_threshold, stage_tier=stage_tier
    )
    del_m = compute_subset_metrics(
        del_df, unique_samples, total_cnvs, caller_floor=caller_floor, explicit_cutoff=args.outlier_threshold, stage_tier=stage_tier
    )
    dup_m = compute_subset_metrics(
        dup_df, unique_samples, total_cnvs, caller_floor=caller_floor, explicit_cutoff=args.outlier_threshold, stage_tier=stage_tier
    )
    # Classify outlier libraries into scattered technical noise vs chromosome-localised aneuploidy
    anomaly_audit = classify_sample_burden_anomalies(
        df,
        unique_samples,
        caller_floor=caller_floor,
        outlier_cutoff=tot_m["outlier_cutoff"],
        hom_del_cutoff=args.hom_del_cutoff,
        del_dup_ratio_cutoff=args.del_dup_ratio_cutoff,
        aneuploidy_chrom_frac=args.aneuploidy_chrom_frac,
    )
    other_count = len(other_df)
    other_pct = (other_count / total_cnvs) * 100.0 if total_cnvs > 0 else 0.0

    # Format DEL/DUP equilibrium ratio safely when zero duplications are present
    del_dup_ratio = (del_m["count"] / dup_m["count"]) if dup_m["count"] > 0 else float("inf")
    ratio_str = f"{del_dup_ratio:.2f}" if del_dup_ratio != float("inf") else "inf"

    # Assemble the multi-section plain-text audit report
    summary_text = f"""====================================================================================================
CNV CALLSET QUALITY METRICS ASSESSMENT REPORT
====================================================================================================
Stage:                          {args.stage_name}
Input Files Evaluated:          {len(all_vcfs)} VCFs
Total CNV Calls:                {total_cnvs:,}
Deletions (DEL):                {del_m['count']:,} ({del_m['pct']:.1f}%)
Duplications (DUP):             {dup_m['count']:,} ({dup_m['pct']:.1f}%)
Other / Complex:                {other_count:,} ({other_pct:.1f}%)
DEL / DUP Ratio:                {ratio_str}
Unique Samples:                 {num_unique_samples:,}

====================================================================================================
3-WAY QUALITY METRIC COMPARISON: TOTAL CNVS vs DELETIONS (DEL) vs DUPLICATIONS (DUP)
====================================================================================================
Metric                          Total CNVs             Deletions (DEL)        Duplications (DUP)    
----------------------------------------------------------------------------------------------------
Total Calls                     {tot_m['count']:<22,d} {f"{del_m['count']:,} ({del_m['pct']:.1f}%)":<22s} {f"{dup_m['count']:,} ({dup_m['pct']:.1f}%)":<22s}
DEL / DUP Ratio                 {ratio_str:<22s} {"-":<22s} {"-":<22s}
Median Size (bp)                {f"{tot_m['len_median']:,} bp":<22s} {f"{del_m['len_median']:,} bp":<22s} {f"{dup_m['len_median']:,} bp":<22s}
Mean Size (bp)                  {f"{tot_m['len_mean']:,.1f} bp":<22s} {f"{del_m['len_mean']:,.1f} bp":<22s} {f"{dup_m['len_mean']:,.1f} bp":<22s}
Interquartile Range (IQR)       {f"{tot_m['len_iqr']:,} bp":<22s} {f"{del_m['len_iqr']:,} bp":<22s} {f"{dup_m['len_iqr']:,} bp":<22s}
Min - Max Size (bp)             {f"{tot_m['len_min']:,} - {tot_m['len_max']:,}":<22s} {f"{del_m['len_min']:,} - {del_m['len_max']:,}":<22s} {f"{dup_m['len_min']:,} - {dup_m['len_max']:,}":<22s}
Total Footprint (Mb)            {f"{tot_m['footprint_mb']:.2f} Mb":<22s} {f"{del_m['footprint_mb']:.2f} Mb":<22s} {f"{dup_m['footprint_mb']:.2f} Mb":<22s}
Median Probes per CNV           {f"{tot_m['probe_median']:.1f}":<22s} {f"{del_m['probe_median']:.1f}":<22s} {f"{dup_m['probe_median']:.1f}":<22s}
Mean Probes per CNV             {f"{tot_m['probe_mean']:.1f}":<22s} {f"{del_m['probe_mean']:.1f}":<22s} {f"{dup_m['probe_mean']:.1f}":<22s}
Single-Probe Calls (%)          {f"{tot_m['single_probe_pct']:.1f}%":<22s} {f"{del_m['single_probe_pct']:.1f}%":<22s} {f"{dup_m['single_probe_pct']:.1f}%":<22s}
Multi-Probe Calls (>=3, %)      {f"{tot_m['multi_probe_pct']:.1f}%":<22s} {f"{del_m['multi_probe_pct']:.1f}%":<22s} {f"{dup_m['multi_probe_pct']:.1f}%":<22s}
Median Quality (QUAL)           {f"{tot_m['qual_median']:.1f}":<22s} {f"{del_m['qual_median']:.1f}":<22s} {f"{dup_m['qual_median']:.1f}":<22s}
Mean Quality (QUAL)             {f"{tot_m['qual_mean']:.1f}":<22s} {f"{del_m['qual_mean']:.1f}":<22s} {f"{dup_m['qual_mean']:.1f}":<22s}
Mean Calls per Sample           {f"{tot_m['sample_mean']:.1f}":<22s} {f"{del_m['sample_mean']:.1f}":<22s} {f"{dup_m['sample_mean']:.1f}":<22s}
Median Calls per Sample         {f"{tot_m['sample_median']:.1f}":<22s} {f"{del_m['sample_median']:.1f}":<22s} {f"{dup_m['sample_median']:.1f}":<22s}
====================================================================================================

--------------------------------------------------------------------------------
1. Variant Classification Breakdown
--------------------------------------------------------------------------------
Deletions (DEL):                {del_m['count']:,} ({del_m['pct']:.1f}%)
Duplications (DUP):             {dup_m['count']:,} ({dup_m['pct']:.1f}%)
Other / Complex:                {other_count:,} ({other_pct:.1f}%)
DEL / DUP Ratio:                {ratio_str}

--------------------------------------------------------------------------------
2. Genomic Size & Footprint Distribution (bp)
--------------------------------------------------------------------------------
Median Length:                  {tot_m['len_median']:,} bp
Median Length (DEL):            {del_m['len_median']:,} bp
Median Length (DUP):            {dup_m['len_median']:,} bp
Mean Length:                    {tot_m['len_mean']:,.1f} bp
Mean Length (DEL):              {del_m['len_mean']:,.1f} bp
Mean Length (DUP):              {dup_m['len_mean']:,.1f} bp
Interquartile Range (IQR):      {tot_m['len_iqr']:,} bp
Total Genomic Footprint:        {tot_m['footprint_mb']:.2f} Mb
Total Genomic Footprint (DEL):  {del_m['footprint_mb']:.2f} Mb
Total Genomic Footprint (DUP):  {dup_m['footprint_mb']:.2f} Mb

--------------------------------------------------------------------------------
3. Target Probe Support Metrics
--------------------------------------------------------------------------------
Median Probes per CNV:          {tot_m['probe_median']:.1f}
Median Probes per CNV (DEL):    {del_m['probe_median']:.1f}
Median Probes per CNV (DUP):    {dup_m['probe_median']:.1f}
Mean Probes per CNV:            {tot_m['probe_mean']:.1f}
Single-Probe Calls (1 probe):   {tot_m['single_probe_pct']:.1f}%
Multi-Probe Calls (>=3 probes): {tot_m['multi_probe_pct']:.1f}%

--------------------------------------------------------------------------------
4. Quality Score Distribution (QUAL)
--------------------------------------------------------------------------------
Minimum QUAL:                   {tot_m['qual_min']:.1f}
Median QUAL:                    {tot_m['qual_median']:.1f}
Mean QUAL:                      {tot_m['qual_mean']:.1f}
Maximum QUAL:                   {tot_m['qual_max']:.1f}

--------------------------------------------------------------------------------
5. Sample Burden & Cohort Uniformity
--------------------------------------------------------------------------------
Mean Calls per Sample:          {tot_m['sample_mean']:.1f}
Mean Calls per Sample (DEL):    {del_m['sample_mean']:.1f}
Mean Calls per Sample (DUP):    {dup_m['sample_mean']:.1f}
Median Calls per Sample:        {tot_m['sample_median']:.1f}
StdDev Calls per Sample:        {tot_m['sample_std']:.1f}
P95 / Max Calls per Sample:     {tot_m['sample_p95']:.1f} / {tot_m['sample_max']:,}
Caller Burden Profile:          {caller_key} ({stage_tier}; floor={caller_floor})
Adaptive Fences (Q75+3*IQR / Med+5*MAD): {tot_m['tukey_outer_fence']:.1f} / {tot_m['mad_5sigma_fence']:.1f}
Disqualification Cutoff:        >{tot_m['outlier_cutoff']:.1f} calls/sample
Outlier Samples (>{tot_m['outlier_cutoff']:.0f} calls): {tot_m['outlier_samples']}
Poor-Quality Noise Quarantine:  {anomaly_audit['poor_quality_count']} (scattered library noise; hom-DEL>{args.hom_del_cutoff}: {anomaly_audit['hom_del_burst_count']}, DEL:DUP>{args.del_dup_ratio_cutoff:.1f}: {anomaly_audit['polarity_collapse_count']})
Suspected Aneuploidy / Local:   {anomaly_audit['aneuploidy_review_count']} (>= {int(args.aneuploidy_chrom_frac*100)}% calls on 1 chrom; protected from noise drop)
================================================================================
"""

    # Inject total footprint probe count into Section 3 for cross-stage attrition tracking.
    curr_probes_count = int(df['probes'].sum()) if 'probes' in df.columns else 0
    summary_text = summary_text.replace(
        f"Multi-Probe Calls (>=3 probes): {tot_m['multi_probe_pct']:.1f}%",
        f"Multi-Probe Calls (>=3 probes): {tot_m['multi_probe_pct']:.1f}%\nTotal Footprint Probes:         {curr_probes_count:,}",
    )
    stage_current = {'variants': total_cnvs, 'probes': curr_probes_count}
    audit_telemetry = None

    # Compare against the preceding stage summary when supplied and assert invariants if requested.
    if args.previous_stage_summary:
        stage_prev = parse_previous_stage_metrics(args.previous_stage_summary)
        if stage_prev:
            stage_num = args.stage_num if args.stage_num is not None else 0
            # Verify variant/probe attrition and fail loudly on invariant violations.
            audit_telemetry = audit_stage_attrition(
                stage_current, stage_prev, stage_num, is_invariant_stage=args.is_invariant_stage
            )
            # Append Section 6 attrition telemetry to the plain-text report.
            telemetry_block = f"""
--------------------------------------------------------------------------------
6. Multi-Stage Telemetry & Attrition Invariant Audit
--------------------------------------------------------------------------------
Stage Number:                   {stage_num}
Previous Stage Variants:        {audit_telemetry['prev_variants']:,}
Current Stage Variants:         {total_cnvs:,} (Step Attrition: {audit_telemetry['variant_attrition_pct']:.2f}%)
Current Stage Footprint Probes: {curr_probes_count:,} (Step Attrition: {audit_telemetry['probe_attrition_pct']:.2f}%)
Invariant Verification:         {"[PASSED] Invariant Verified (Delta=0)" if args.is_invariant_stage else "Filtering Gate"}
================================================================================
"""
            summary_text += telemetry_block

    # Write formatted text summary report to disk.
    with open(args.output_summary, "w", encoding="utf-8") as f:
        f.write(summary_text)

    # Export non-PASS sample quarantine table for clinical QC review when requested.
    if args.output_quarantine_tsv:
        q_rows = [r for r in anomaly_audit["per_sample"] if r["status"] != "PASS"]
        q_cols = [
            "sample_id", "status", "reasons", "total_calls", "del_calls", "dup_calls",
            "hom_del_calls", "del_dup_ratio", "dominant_chrom", "dominant_chrom_frac", "chroms_affected",
        ]
        pd.DataFrame(q_rows, columns=q_cols).to_csv(args.output_quarantine_tsv, sep="\t", index=False)

    # Save detailed per-variant CSV if requested.
    if args.output_csv:
        export_df = df[["chrom", "pos", "end", "length", "svtype", "qual", "filter", "probes", "num_samples"]]
        export_df.to_csv(args.output_csv, index=False)

    # Save structured JSON telemetry for downstream attrition and dashboard ingestion.
    if args.output_json:
        import json
        # Serialise headline counts, size footprint, sample-burden fences, and quarantine summaries.
        json_data = {
            "stage_name": args.stage_name,
            "stage_num": args.stage_num,
            "total_calls": total_cnvs,
            "total_probes": curr_probes_count,
            "deletions": del_m["count"],
            "duplications": dup_m["count"],
            # Represent infinite DEL:DUP ratios as JSON null so strict JSON parsers accept the file.
            "del_dup_ratio": del_dup_ratio if del_dup_ratio != float("inf") else None,
            "median_size_bp": tot_m["len_median"],
            "total_footprint_mb": tot_m["footprint_mb"],
            "samples_evaluated": num_unique_samples,
            # Embed per-sample burden statistics and adaptive quarantine cutoffs.
            "sample_burden": {
                "caller_profile": caller_key,
                "stage_tier": stage_tier,
                "caller_floor": caller_floor,
                "mean_calls_per_sample": tot_m["sample_mean"],
                "median_calls_per_sample": tot_m["sample_median"],
                "p95_calls_per_sample": tot_m["sample_p95"],
                "max_calls_per_sample": tot_m["sample_max"],
                "tukey_outer_fence": tot_m["tukey_outer_fence"],
                "mad_5sigma_fence": tot_m["mad_5sigma_fence"],
                "disqualification_cutoff": tot_m["outlier_cutoff"],
                "outlier_samples": tot_m["outlier_samples"],
                "poor_quality_noise_samples": anomaly_audit["poor_quality_count"],
                "suspected_aneuploidy_samples": anomaly_audit["aneuploidy_review_count"],
                "hom_del_burst_samples": anomaly_audit["hom_del_burst_count"],
                "polarity_collapse_samples": anomaly_audit["polarity_collapse_count"],
                "hom_del_cutoff": args.hom_del_cutoff,
                "del_dup_ratio_cutoff": args.del_dup_ratio_cutoff,
                "aneuploidy_chrom_frac": args.aneuploidy_chrom_frac,
            },
            "audit_telemetry": audit_telemetry
        }
        with open(args.output_json, "w", encoding="utf-8") as jf:
            json.dump(json_data, jf, indent=2)

    # Echo summary report to stdout for Nextflow process log capture.
    print(summary_text)


# Run under the shared diagnostics wrapper when executed as a standalone script.
if __name__ == "__main__":
    __import__("sys").exit(_cnv_run_diag(main, "assess_callset_quality_metrics.py"))