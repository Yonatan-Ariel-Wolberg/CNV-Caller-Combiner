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

_BIN_DIR = str(pathlib.Path(__file__).resolve().parent)
if _BIN_DIR not in sys.path:
    sys.path.insert(0, _BIN_DIR)

from lib.sample_burden_qc import (
    classify_sample_burden_records,
    compute_robust_burden_fences,
    resolve_caller_burden_floor,
)


def _std_chrom(chrom: str) -> str:
    c = str(chrom).strip()
    if not c.startswith("chr"):
        c = f"chr{c}"
    return c


def _open_vcf_text(path: str):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.endswith(".gz") else open(
        path, "r", encoding="utf-8", errors="replace"
    )


def _parse_svtype(alt: str, info: str) -> str:
    svtype = "CNV"
    for tag in info.split(";"):
        if tag.startswith("SVTYPE="):
            svtype = tag.split("=", 1)[1].strip().upper()
            break
    if alt in ("<DEL>", "DEL") or "DEL" in alt:
        svtype = "DEL"
    elif alt in ("<DUP>", "DUP") or "DUP" in alt:
        svtype = "DUP"
    return svtype


def scan_vcf_per_sample(vcf_path: str):
    sample_ids: List[str] = []
    per_sample: Dict[str, Dict] = {}

    with _open_vcf_text(vcf_path) as fh:
        for line in fh:
            if line.startswith("#"):
                if line.startswith("#CHROM"):
                    parts = line.rstrip("\r\n").split("\t")
                    if len(parts) > 9:
                        sample_ids = parts[9:]
                        for s in sample_ids:
                            per_sample.setdefault(
                                s, {"total": 0, "del": 0, "dup": 0, "hom_del": 0, "chroms": {}}
                            )
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 10 or not sample_ids:
                continue
            chrom = _std_chrom(parts[0])
            is_autosome = chrom not in ("chrX", "chrY", "chrM", "chrMT")
            svtype = _parse_svtype(parts[4], parts[7])
            fmt_keys = parts[8].split(":")
            gt_idx = fmt_keys.index("GT") if "GT" in fmt_keys else -1
            cn_idx = fmt_keys.index("CN") if "CN" in fmt_keys else -1

            for idx, s_val in enumerate(parts[9:]):
                if idx >= len(sample_ids):
                    break
                s_name = sample_ids[idx]
                s_fields = s_val.split(":")
                is_carrier = False
                is_hom_alt = False
                if gt_idx >= 0 and gt_idx < len(s_fields):
                    gt = s_fields[gt_idx]
                    if gt not in ("0/0", "0|0", "./.", ".|.", ".", "0", ""):
                        is_carrier = True
                        alleles = [a for a in gt.replace("|", "/").split("/") if a not in ("", ".")]
                        if len(alleles) >= 2 and all(a != "0" for a in alleles):
                            is_hom_alt = True
                elif gt_idx < 0 and s_val not in ("./.", ".|.", ".", ""):
                    is_carrier = True

                if is_carrier:
                    st = per_sample[s_name]
                    st["total"] += 1
                    if svtype == "DEL":
                        st["del"] += 1
                        if is_hom_alt:
                            st["hom_del"] += 1
                        elif is_autosome and cn_idx >= 0 and cn_idx < len(s_fields):
                            try:
                                if int(float(s_fields[cn_idx])) == 0:
                                    st["hom_del"] += 1
                            except ValueError:
                                pass
                    elif svtype == "DUP":
                        st["dup"] += 1
                    st["chroms"][chrom] = st["chroms"].get(chrom, 0) + 1

    return sample_ids, per_sample


def filter_vcf_excluding_samples(
    in_vcf: str,
    out_vcf: str,
    quarantine_set: Set[str],
    uncompressed_out: str = "",
) -> Dict[str, int]:
    """Write VCF removing quarantined sample columns and records with 0 remaining alt carriers."""
    tmp_plain = uncompressed_out if uncompressed_out else (
        out_vcf[:-3] if out_vcf.endswith(".gz") else out_vcf
    )
    pathlib.Path(tmp_plain).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(out_vcf).parent.mkdir(parents=True, exist_ok=True)

    records_in = 0
    records_kept = 0
    keep_indices: List[int] = []
    all_samples_dropped = False

    with _open_vcf_text(in_vcf) as fin, open(tmp_plain, "w", encoding="utf-8") as fout:
        for line in fin:
            if line.startswith("##"):
                fout.write(line)
                continue
            if line.startswith("#CHROM"):
                fout.write(
                    f"##CNV_CALLER_COMBINER_SAMPLE_QUARANTINE=excluded_poor_quality_samples={len(quarantine_set)}\n"
                )
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) > 9:
                    samples = parts[9:]
                    keep_indices = [i for i, s in enumerate(samples) if s not in quarantine_set]
                    if keep_indices:
                        kept_samples = [samples[i] for i in keep_indices]
                        fout.write("\t".join(parts[:9] + kept_samples) + "\n")
                    else:
                        all_samples_dropped = True
                        fout.write("\t".join(parts[:8]) + "\n")
                else:
                    fout.write(line)
                continue

            records_in += 1
            if all_samples_dropped:
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) <= 9 or not keep_indices:
                fout.write(line)
                records_kept += 1
                continue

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

            if has_remaining_carrier:
                fout.write("\t".join(parts[:9] + kept_vals) + "\n")
                records_kept += 1

    if out_vcf.endswith(".gz"):
        try:
            import pysam

            pysam.tabix_compress(tmp_plain, out_vcf, force=True)
            pysam.tabix_index(out_vcf, preset="vcf", force=True)
        except Exception:
            with open(tmp_plain, "rb") as f_in, gzip.open(out_vcf, "wb") as f_out:
                f_out.write(f_in.read())
        if not uncompressed_out and tmp_plain != out_vcf and os.path.exists(tmp_plain):
            os.remove(tmp_plain)
    elif out_vcf != tmp_plain:
        with open(tmp_plain, "rb") as f_in, open(out_vcf, "wb") as f_out:
            f_out.write(f_in.read())

    return {"records_in": records_in, "records_kept": records_kept, "records_pruned": records_in - records_kept}


def main() -> int:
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
    ap.add_argument("--output-audit-tsv", required=True, help="Output TSV listing per-sample classification.")
    ap.add_argument("--output-summary-json", default="", help="Optional JSON telemetry output path.")
    args = ap.parse_args()

    caller_key, stage_tier, caller_floor = resolve_caller_burden_floor(args.stage_name, args.caller)
    sample_ids, per_sample = scan_vcf_per_sample(args.input_vcf)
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
    )

    quarantine_set = set(audit["poor_quality_sample_ids"])
    vcf_stats = filter_vcf_excluding_samples(
        in_vcf=args.input_vcf,
        out_vcf=args.output_vcf,
        quarantine_set=quarantine_set,
        uncompressed_out=args.uncompressed_vcf_out,
    )

    audit_cols = [
        "sample_id", "status", "reasons", "total_calls", "del_calls", "dup_calls",
        "hom_del_calls", "del_dup_ratio", "dominant_chrom", "dominant_chrom_frac", "chroms_affected",
    ]
    pathlib.Path(args.output_audit_tsv).parent.mkdir(parents=True, exist_ok=True)
    with open(args.output_audit_tsv, "w", encoding="utf-8", newline="") as tfh:
        w = csv.DictWriter(tfh, fieldnames=audit_cols, delimiter="\t")
        w.writeheader()
        for row in audit["per_sample"]:
            w.writerow(row)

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
        "vcf_stats": vcf_stats,
    }
    if args.output_summary_json:
        pathlib.Path(args.output_summary_json).parent.mkdir(parents=True, exist_ok=True)
        with open(args.output_summary_json, "w", encoding="utf-8") as jfh:
            json.dump(summary, jfh, indent=2)

    print(
        f"[QUARANTINE_OUTLIER_SAMPLES] profile={caller_key}({stage_tier}) cutoff=>{fences['outlier_cutoff']:.1f} | "
        f"samples={len(sample_ids)} quarantined_noise={audit['poor_quality_count']} "
        f"protected_aneuploidy={audit['aneuploidy_review_count']} | "
        f"records={vcf_stats['records_in']}->{vcf_stats['records_kept']}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
