#!/usr/bin/env python3
"""
bin/quarantine_outlier_samples.py

Opt-in clinical & cohort sample-burden quarantine engine for CNV-Caller-Combiner.
Evaluates a cohort or per-sample VCF using the caller-aware adaptive Tukey outer fence
(max(T_floor, Q75 + 3*IQR)), homozygous (1/1) deletion burst (>20), and DEL:DUP polarity
collapse (>5:1) rules from bin/lib/sample_burden_qc.py.

Safety invariants:
  1. ONLY samples classified as POOR_QUALITY_LIBRARY_NOISE (scattered genome-wide noise)
     are quarantined from the output VCF.
  2. Samples classified as SUSPECTED_ANEUPLOIDY_OR_LOCALISED (>= 70% of calls on a single
     chromosome) are strictly PROTECTED and retained in the VCF for clinical review.
  3. Variants carried solely by quarantined samples are pruned; shared variants retain all
     remaining non-quarantined samples intact.
  4. Emits a valid header-only VCF even if 100% of samples are quarantined (never crashes
     downstream AnnotSV/bcftools/Truvari processes).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import pathlib
import sys
from typing import Dict, List, Set

# Add bin/ to sys.path so shared lib.sample_burden_qc imports work from any working directory.
_BIN_DIR = str(pathlib.Path(__file__).resolve().parent)
if _BIN_DIR not in sys.path:
    sys.path.insert(0, _BIN_DIR)

from lib.sample_burden_qc import (
    classify_sample_burden_records,
    compute_robust_burden_fences,
    resolve_caller_burden_floor,
)


def _std_chrom(chrom: str) -> str:
    """Normalise a contig label to 'chr'-prefixed form for autosome/sex-chrom checks."""
    c = str(chrom).strip()
    # Ensure consistent 'chr' prefixes before comparing against chrX/chrY/chrM sets.
    if not c.startswith("chr"):
        c = f"chr{c}"
    return c


def _open_vcf_text(path: str):
    """Open a plain-text or gzipped VCF file for UTF-8 line streaming."""
    # Replace malformed bytes rather than crashing on stray non-UTF-8 INFO strings.
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.endswith(".gz") else open(
        path, "r", encoding="utf-8", errors="replace"
    )


def _parse_svtype(alt: str, info: str) -> str:
    """Extract canonical CNV polarity ('DEL', 'DUP', or fallback 'CNV') from INFO and ALT."""
    svtype = "CNV"
    # Read INFO/SVTYPE first as the baseline classification.
    for tag in info.split(";"):
        if tag.startswith("SVTYPE="):
            svtype = tag.split("=", 1)[1].strip().upper()
            break
    # Override with explicit DEL/DUP symbolic ALT tokens when present.
    if alt in ("<DEL>", "DEL") or "DEL" in alt:
        svtype = "DEL"
    elif alt in ("<DUP>", "DUP") or "DUP" in alt:
        svtype = "DUP"
    return svtype


def _parse_variant_span(pos_str: str, info: str) -> int:
    """Compute variant genomic span in base pairs from POS/END or fallback SVLEN."""
    try:
        pos = int(pos_str)
    except ValueError:
        return 0
    end_val = None
    svlen_val = None
    # Inspect INFO tags for END and absolute SVLEN values.
    for tag in info.split(";"):
        if tag.startswith("END="):
            try:
                end_val = int(float(tag.split("=", 1)[1]))
            except ValueError:
                pass
        elif tag.startswith("SVLEN="):
            try:
                svlen_val = abs(int(float(tag.split("=", 1)[1].split(",")[0])))
            except ValueError:
                pass
    # Prefer END - POS when valid; fall back to SVLEN when END is absent or inverted.
    if end_val is not None and end_val >= pos:
        return end_val - pos
    if svlen_val is not None:
        return svlen_val
    return 0


def load_sample_mean_depths(qc_tsv_path: str) -> Dict[str, float]:
    """Load SampleID -> MeanDepth map from sample_qc_penalties.tsv or qc_summary.tsv."""
    depths: Dict[str, float] = {}
    if not qc_tsv_path or not os.path.exists(qc_tsv_path):
        return depths
    with open(qc_tsv_path, "r", encoding="utf-8", errors="replace") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            return depths
        # Match sample and depth column headers case-insensitively across Stage 2 QC schemas.
        col_map = {c.strip().lower(): c for c in reader.fieldnames if c}
        sid_col = col_map.get("sampleid") or col_map.get("sample_id") or col_map.get("sample")
        dep_col = col_map.get("meandepth") or col_map.get("mean_depth") or col_map.get("depth")
        if not sid_col or not dep_col:
            return depths
        # Stream each QC row and store finite numeric depths keyed by sample ID.
        for row in reader:
            sid = (row.get(sid_col) or "").strip()
            raw_d = (row.get(dep_col) or "").strip()
            if not sid or not raw_d:
                continue
            # Skip non-numeric depth placeholders (e.g. 'NA') without failing the cohort load.
            try:
                depths[sid] = float(raw_d)
            except ValueError:
                continue
    return depths


def scan_vcf_per_sample(vcf_path: str, mega_hom_del_bp: int = 1000000):
    """Stream a VCF and tally per-sample CNV burden, polarity, homozygous deletions, and chromosome spread."""
    sample_ids: List[str] = []
    per_sample: Dict[str, Dict] = {}

    with _open_vcf_text(vcf_path) as fh:
        for line in fh:
            if line.startswith("#"):
                # Initialise zeroed burden counters for every sample declared in #CHROM so 0-call samples are kept.
                if line.startswith("#CHROM"):
                    parts = line.rstrip("\r\n").split("\t")
                    if len(parts) > 9:
                        sample_ids = parts[9:]
                        for s in sample_ids:
                            per_sample.setdefault(
                                s,
                                {
                                    "total": 0,
                                    "del": 0,
                                    "dup": 0,
                                    "hom_del": 0,
                                    "mega_hom_del": 0,
                                    "mean_depth": None,
                                    "chroms": {},
                                },
                            )
                continue
            parts = line.rstrip("\r\n").split("\t")
            # Ignore truncated lines or headerless site-only VCFs lacking sample genotypes.
            if len(parts) < 10 or not sample_ids:
                continue
            chrom = _std_chrom(parts[0])
            # Restrict CN=0 and megabase homozygous-deletion viability checks to autosomes (hemizygous male chrX/Y is normal).
            is_autosome = chrom not in ("chrX", "chrY", "chrM", "chrMT")
            svtype = _parse_svtype(parts[4], parts[7])
            var_span = _parse_variant_span(parts[1], parts[7])
            # Resolve FORMAT indices once per record for fast per-sample extraction.
            fmt_keys = parts[8].split(":")
            gt_idx = fmt_keys.index("GT") if "GT" in fmt_keys else -1
            cn_idx = fmt_keys.index("CN") if "CN" in fmt_keys else -1
            spos_idx = fmt_keys.index("S_POS") if "S_POS" in fmt_keys else -1
            send_idx = fmt_keys.index("S_END") if "S_END" in fmt_keys else -1

            # Walk each sample genotype column and update per-sample CNV tallies.
            for idx, s_val in enumerate(parts[9:]):
                # Stop safely if a malformed VCF row has extra trailing columns beyond #CHROM.
                if idx >= len(sample_ids):
                    break
                s_name = sample_ids[idx]
                s_fields = s_val.split(":")
                is_carrier = False
                is_hom_alt = False
                # Detect non-reference carriers and homozygous-alternate genotypes (e.g. 1/1 or 1|1).
                if gt_idx >= 0 and gt_idx < len(s_fields):
                    gt = s_fields[gt_idx]
                    if gt not in ("0/0", "0|0", "./.", ".|.", ".", "0", ""):
                        is_carrier = True
                        # Split phased or unphased alleles and verify at least two non-zero copies.
                        alleles = [a for a in gt.replace("|", "/").split("/") if a not in ("", ".")]
                        if len(alleles) >= 2 and all(a != "0" for a in alleles):
                            is_hom_alt = True
                # Treat non-empty sample fields without a GT subfield as active carriers.
                elif gt_idx < 0 and s_val not in ("./.", ".|.", ".", ""):
                    is_carrier = True

                # Only non-reference carriers contribute to sample burden and polarity counts.
                if is_carrier:
                    st = per_sample[s_name]
                    st["total"] += 1
                    if svtype == "DEL":
                        st["del"] += 1
                        is_hom_del_event = is_hom_alt
                        # Also flag autosomal CN=0 deletions even when a caller encodes GT as 0/1.
                        if not is_hom_del_event and is_autosome and cn_idx >= 0 and cn_idx < len(s_fields):
                            try:
                                if int(float(s_fields[cn_idx])) == 0:
                                    is_hom_del_event = True
                            except ValueError:
                                pass
                        if is_hom_del_event:
                            st["hom_del"] += 1
                            # Prefer sample-specific S_POS/S_END breakpoints from merged cohort VCFs when present.
                            eff_span = var_span
                            if spos_idx >= 0 and send_idx >= 0 and max(spos_idx, send_idx) < len(s_fields):
                                try:
                                    sp = int(float(s_fields[spos_idx]))
                                    se = int(float(s_fields[send_idx]))
                                    if se > sp:
                                        eff_span = se - sp
                                except ValueError:
                                    pass
                            # Count biologically non-viable >=1 Mb autosomal homozygous deletions as a hard QC signal.
                            if is_autosome and mega_hom_del_bp > 0 and eff_span >= mega_hom_del_bp:
                                st["mega_hom_del"] += 1
                    # Tally duplications separately to evaluate DEL:DUP polarity collapse.
                    elif svtype == "DUP":
                        st["dup"] += 1
                    # Track per-chromosome call counts so single-chromosome aneuploidy can be distinguished from noise.
                    st["chroms"][chrom] = st["chroms"].get(chrom, 0) + 1

    return sample_ids, per_sample


def filter_vcf_excluding_samples(
    in_vcf: str,
    out_vcf: str,
    quarantine_set: Set[str],
    uncompressed_out: str = "",
) -> Dict[str, int]:
    """Write VCF removing quarantined sample columns and records with 0 remaining alt carriers."""
    # Stage an uncompressed VCF first so bgzip+tabix compression can produce an indexed .vcf.gz cleanly.
    tmp_plain = uncompressed_out if uncompressed_out else (
        out_vcf[:-3] if out_vcf.endswith(".gz") else out_vcf
    )
    pathlib.Path(tmp_plain).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(out_vcf).parent.mkdir(parents=True, exist_ok=True)

    # Initialise record counters and column keep-map before streaming the input VCF.
    records_in = 0
    records_kept = 0
    keep_indices: List[int] = []
    all_samples_dropped = False

    with _open_vcf_text(in_vcf) as fin, open(tmp_plain, "w", encoding="utf-8") as fout:
        for line in fin:
            # Copy meta-information header lines verbatim into the filtered VCF.
            if line.startswith("##"):
                fout.write(line)
                continue
            if line.startswith("#CHROM"):
                # Stamp provenance metadata documenting how many noisy samples were excluded.
                fout.write(
                    f"##CNV_CALLER_COMBINER_SAMPLE_QUARANTINE=excluded_poor_quality_samples={len(quarantine_set)}\n"
                )
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) > 9:
                    samples = parts[9:]
                    # Compute 0-based indices of retained samples to slice every subsequent record.
                    keep_indices = [i for i, s in enumerate(samples) if s not in quarantine_set]
                    if keep_indices:
                        kept_samples = [samples[i] for i in keep_indices]
                        fout.write("\t".join(parts[:9] + kept_samples) + "\n")
                    else:
                        # Emit a valid 8-column header-only VCF if every sample is quarantined.
                        all_samples_dropped = True
                        fout.write("\t".join(parts[:8]) + "\n")
                else:
                    fout.write(line)
                continue

            records_in += 1
            # Skip all variant lines when no retained samples remain to keep the VCF spec-compliant.
            if all_samples_dropped:
                continue
            parts = line.rstrip("\r\n").split("\t")
            # Pass site-only records through unchanged when no sample columns exist.
            if len(parts) <= 9 or not keep_indices:
                fout.write(line)
                records_kept += 1
                continue

            # Slice retained sample columns and prune records that no longer have any non-reference carrier.
            fmt_keys = parts[8].split(":")
            gt_idx = fmt_keys.index("GT") if "GT" in fmt_keys else -1
            kept_vals = [parts[9 + i] for i in keep_indices if (9 + i) < len(parts)]
            has_remaining_carrier = False
            for sv in kept_vals:
                if gt_idx >= 0:
                    sf = sv.split(":")
                    if gt_idx < len(sf) and sf[gt_idx] not in ("0/0", "0|0", "./.", ".|.", ".", "0", ""):
                        has_remaining_carrier = True
                        break
                elif sv not in ("./.", ".|.", ".", ""):
                    has_remaining_carrier = True
                    break

            # Emit the variant only if at least one non-quarantined sample carries an alternate call.
            if has_remaining_carrier:
                fout.write("\t".join(parts[:9] + kept_vals) + "\n")
                records_kept += 1

    # Prefer bgzip + tabix indexing via pysam; fall back to standard gzip when pysam is unavailable.
    if out_vcf.endswith(".gz"):
        try:
            import pysam

            pysam.tabix_compress(tmp_plain, out_vcf, force=True)
            pysam.tabix_index(out_vcf, preset="vcf", force=True)
        except Exception:
            # Fall back to standard gzip compression when pysam/htslib is not installed.
            with open(tmp_plain, "rb") as f_in, gzip.open(out_vcf, "wb") as f_out:
                f_out.write(f_in.read())
        # Remove the temporary uncompressed staging file unless the caller requested a plain mirror.
        if not uncompressed_out and tmp_plain != out_vcf and os.path.exists(tmp_plain):
            os.remove(tmp_plain)
    elif out_vcf != tmp_plain:
        # Mirror plain VCF output when a distinct uncompressed output path was specified.
        with open(tmp_plain, "rb") as f_in, open(out_vcf, "wb") as f_out:
            f_out.write(f_in.read())

    return {"records_in": records_in, "records_kept": records_kept, "records_pruned": records_in - records_kept}


def main() -> int:
    """Run CLI sample-burden classification, quarantine noisy libraries from the VCF, and emit audit reports."""
    ap = argparse.ArgumentParser(description="Opt-in caller-aware poor-quality sample quarantine for CNV VCFs.")
    ap.add_argument("--input-vcf", required=True, help="Input cohort/sample VCF (.vcf or .vcf.gz).")
    ap.add_argument("--output-vcf", required=True, help="Output quarantined VCF (.vcf or .vcf.gz).")
    ap.add_argument("--uncompressed-vcf-out", default="", help="Optional plain .vcf mirror output path.")
    ap.add_argument("--stage-name", default="6_frequency_filtered_rare_CNVs", help="Pipeline stage name.")
    ap.add_argument("--caller", default=None, help="Optional caller name override.")
    ap.add_argument("--outlier-threshold", type=float, default=None, help="Optional explicit burden cutoff override.")
    ap.add_argument("--hom-del-cutoff", type=int, default=20, help="Homozygous (1/1) deletion burst cutoff (default: 20).")
    ap.add_argument("--del-dup-ratio-cutoff", type=float, default=5.0, help="DEL:DUP polarity collapse cutoff (default: 5.0).")
    ap.add_argument("--aneuploidy-chrom-frac", type=float, default=0.70, help="Single-chrom concentration fraction protecting aneuploidy (default: 0.70).")
    ap.add_argument("--sample-qc-penalties", default=None, help="Optional Stage 2 sample QC/penalties TSV (SampleID, MeanDepth) for <1x non-viable library quarantine.")
    ap.add_argument("--min-viable-depth", type=float, default=1.0, help="Minimum viable mean target depth in x when --sample-qc-penalties is supplied (default: 1.0).")
    ap.add_argument("--mega-hom-del-bp", type=int, default=1000000, help="Autosomal homozygous (1/1) deletion size ceiling in bp triggering viability quarantine (0 disables; default: 1000000).")
    ap.add_argument("--output-audit-tsv", required=True, help="Output TSV listing per-sample classification.")
    ap.add_argument("--output-summary-json", default="", help="Optional JSON telemetry output path.")
    args = ap.parse_args()

    # Resolve caller/stage burden floor and scan per-sample call metrics from the input VCF.
    caller_key, stage_tier, caller_floor = resolve_caller_burden_floor(args.stage_name, args.caller)
    sample_ids, per_sample = scan_vcf_per_sample(args.input_vcf, mega_hom_del_bp=args.mega_hom_del_bp)
    # Attach Stage 2 mean target depth when provided so <1x failed libraries are caught unconditionally.
    qc_depths = load_sample_mean_depths(args.sample_qc_penalties) if args.sample_qc_penalties else {}
    for s in sample_ids:
        if s in qc_depths:
            per_sample[s]["mean_depth"] = qc_depths[s]
    # Compute adaptive Tukey/MAD fences and classify samples while protecting single-chromosome aneuploidy.
    counts = [per_sample[s]["total"] for s in sample_ids]
    fences = compute_robust_burden_fences(
        counts, caller_floor=caller_floor, explicit_cutoff=args.outlier_threshold, stage_tier=stage_tier
    )
    audit = classify_sample_burden_records(
        per_sample=per_sample,
        caller_floor=caller_floor,
        outlier_cutoff=fences["outlier_cutoff"],
        hom_del_cutoff=args.hom_del_cutoff,
        del_dup_ratio_cutoff=args.del_dup_ratio_cutoff,
        aneuploidy_chrom_frac=args.aneuploidy_chrom_frac,
        min_viable_depth=args.min_viable_depth if args.sample_qc_penalties else None,
        mega_hom_del_bp=args.mega_hom_del_bp,
    )

    # Filter ONLY poor-quality scattered-noise libraries out of the VCF; keep aneuploidy suspects intact.
    quarantine_set = set(audit["poor_quality_sample_ids"])
    vcf_stats = filter_vcf_excluding_samples(
        in_vcf=args.input_vcf,
        out_vcf=args.output_vcf,
        quarantine_set=quarantine_set,
        uncompressed_out=args.uncompressed_vcf_out,
    )

    # Write the per-sample classification ledger for clinical QC review and reproducibility.
    audit_cols = [
        "sample_id", "status", "reasons", "total_calls", "del_calls", "dup_calls",
        "hom_del_calls", "mega_hom_del_calls", "mean_depth", "del_dup_ratio",
        "dominant_chrom", "dominant_chrom_frac", "chroms_affected",
    ]
    pathlib.Path(args.output_audit_tsv).parent.mkdir(parents=True, exist_ok=True)
    with open(args.output_audit_tsv, "w", encoding="utf-8", newline="") as tfh:
        w = csv.DictWriter(tfh, fieldnames=audit_cols, delimiter="\t")
        w.writeheader()
        for row in audit["per_sample"]:
            w.writerow(row)

    # Assemble cohort-level telemetry and persist JSON summary when requested.
    summary = {
        "stage_name": args.stage_name,
        "caller_profile": caller_key,
        "stage_tier": stage_tier,
        "caller_floor": caller_floor,
        "samples_total": len(sample_ids),
        "samples_quarantined_noise": audit["poor_quality_count"],
        "samples_protected_aneuploidy": audit["aneuploidy_review_count"],
        "samples_retained": len(sample_ids) - audit["poor_quality_count"],
        "fences": fences,
        "hom_del_burst_count": audit["hom_del_burst_count"],
        "polarity_collapse_count": audit["polarity_collapse_count"],
        "nonviable_depth_count": audit["nonviable_depth_count"],
        "mega_hom_del_count": audit["mega_hom_del_count"],
        "vcf_stats": vcf_stats,
    }
    if args.output_summary_json:
        pathlib.Path(args.output_summary_json).parent.mkdir(parents=True, exist_ok=True)
        with open(args.output_summary_json, "w", encoding="utf-8") as jfh:
            json.dump(summary, jfh, indent=2)

    # Emit a concise single-line operational summary for Nextflow logs.
    print(
        f"[QUARANTINE_OUTLIER_SAMPLES] profile={caller_key}({stage_tier}) cutoff=>{fences['outlier_cutoff']:.1f} | "
        f"samples={len(sample_ids)} quarantined_noise={audit['poor_quality_count']} "
        f"protected_aneuploidy={audit['aneuploidy_review_count']} | "
        f"records={vcf_stats['records_in']}->{vcf_stats['records_kept']}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
