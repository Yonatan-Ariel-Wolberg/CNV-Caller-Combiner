#!/usr/bin/env python3
"""
merge_sample_vcfs_pysam.py

Pure-pysam equivalent of Truvari's MERGE_VCFS pre-collapse step so multi-caller
VCF merging + Truvari intra-sample collapsing execute inside a single `truvari`
container task (eliminating 1 SLURM job hop per sample):
  1. Normalises single-sample headers to the canonical `sample_id`.
  2. Injects `INFO/TOOL` provenance from filename when absent (explicit 7-caller match).
  3. Splits multi-allelic records into biallelic records (`bcftools norm -m -any` semantics)
     and retains strictly called alternate alleles (`GT="alt"`).
  4. Merges headers cleanly across callers, sorts in contig order, bgzips, and tabix-indexes.
"""

from __future__ import annotations

import argparse
import os
import re
import tempfile
from typing import Dict, List, Optional, Tuple

import pysam


def infer_caller_tag(vcf_path: str) -> str:
    """Explicit 7-caller filename provenance match (mirrors modules-truvari.nf MERGE_VCFS)."""
    base = os.path.basename(vcf_path).lower()
    if any(tok in base for tok in ("exomedepth", "exome_depth", "exome-depth")):
        return "EXOMEDEPTH"
    if any(tok in base for tok in ("gatk-gcnv", "gatk_gcnv", "gcnv", "gatk")):
        return "GATK_GCNV"
    if "canoes" in base:
        return "CANOES"
    if "clamms" in base:
        return "CLAMMS"
    if "xhmm" in base:
        return "XHMM"
    if any(tok in base for tok in ("cnvkit", "cnv-kit", "cnv_kit")):
        return "CNVKIT"
    if "dragen" in base:
        return "DRAGEN"
    return ""


def _parse_meta_id(header_line: str) -> Optional[str]:
    m = re.search(r"ID=([^,>]+)", header_line)
    return m.group(1) if m else None


def _parse_meta_number(header_line: str) -> str:
    m = re.search(r"Number=([^,>]+)", header_line)
    return m.group(1) if m else "."


def _subset_info_value(val: str, number: str, alt_idx: int) -> str:
    """Subset comma-separated INFO values for multi-allelic split (1-based alt_idx)."""
    parts = val.split(",")
    if number == "A" and len(parts) >= alt_idx:
        return parts[alt_idx - 1]
    if number == "R" and len(parts) > alt_idx:
        return f"{parts[0]},{parts[alt_idx]}"
    return val


def _subset_fmt_value(val: str, number: str, alt_idx: int) -> str:
    """Subset comma-separated FORMAT values for multi-allelic split (1-based alt_idx)."""
    if val in (".", "./.", ".|."):
        return val
    parts = val.split(",")
    if number == "A" and len(parts) >= alt_idx:
        return parts[alt_idx - 1]
    if number == "R" and len(parts) > alt_idx:
        return f"{parts[0]},{parts[alt_idx]}"
    if number == "G":
        # Diploid genotype likelihoods (0/0, 0/k, k/k) in standard VCF order: idx(a,b) = b*(b+1)//2 + a
        i00 = 0
        i0k = alt_idx * (alt_idx + 1) // 2
        ikk = i0k + alt_idx
        if len(parts) > ikk:
            return f"{parts[i00]},{parts[i0k]},{parts[ikk]}"
    return val


def _remap_gt_for_allele(gt_str: str, alt_idx: int) -> Optional[str]:
    """Map a multi-allelic GT string onto biallelic allele `alt_idx`; return None if not called."""
    sep = "|" if "|" in gt_str else "/"
    raw_alleles = re.split(r"[/|]", gt_str)
    mapped: List[str] = []
    has_this_alt = False
    for tok in raw_alleles:
        if tok == ".":
            mapped.append(".")
        else:
            try:
                idx = int(tok)
            except ValueError:
                mapped.append(".")
                continue
            if idx == alt_idx:
                mapped.append("1")
                has_this_alt = True
            else:
                mapped.append("0")
    if not has_this_alt:
        return None
    return sep.join(mapped) if len(mapped) > 1 else mapped[0]


def _gt_has_alt(gt_str: str) -> bool:
    for tok in re.split(r"[/|]", gt_str):
        if tok not in ("", ".", "0"):
            try:
                if int(tok) > 0:
                    return True
            except ValueError:
                continue
    return False


def _record_stop_from_fields(pos: int, ref: str, info_col: str) -> int:
    m = re.search(r"(?:^|;)END=(\d+)(?:;|$)", info_col)
    if m:
        return max(pos, int(m.group(1)))
    return pos + max(len(ref), 1) - 1


def merge_sample_vcfs(
    sample_id: str,
    input_vcfs: List[str],
    output_vcf_gz: str,
) -> str:
    """Concatenate, normalise, split multi-allelics, filter GT='alt', sort, bgzip & index."""
    valid_vcfs = [
        p for p in input_vcfs
        if p and not p.endswith(".tbi") and not p.endswith(".csi") and os.path.exists(p)
    ]

    contig_lines: List[str] = []
    contig_seen: Dict[str, int] = {}
    meta_by_kind: Dict[Tuple[str, str], str] = {}
    other_meta: List[str] = []
    info_numbers: Dict[str, str] = {}
    fmt_numbers: Dict[str, str] = {}

    # Records stored as (contig_idx, chrom, pos, stop, order_tie, line_str)
    records: List[Tuple[int, str, int, int, int, str]] = []
    tie_idx = 0

    for vcf_path in valid_vcfs:
        caller_tag = infer_caller_tag(vcf_path)
        local_info_num: Dict[str, str] = {}
        local_fmt_num: Dict[str, str] = {}
        with pysam.VariantFile(vcf_path) as vf:
            for line in str(vf.header).splitlines():
                if not line.startswith("##"):
                    continue
                if line.startswith("##fileformat="):
                    continue
                if line.startswith("##contig=<"):
                    cid = _parse_meta_id(line)
                    if cid and cid not in contig_seen:
                        contig_seen[cid] = len(contig_lines)
                        contig_lines.append(line)
                    continue
                m_kind = re.match(r"^##([A-Za-z0-9_]+)=<", line)
                if m_kind:
                    kind = m_kind.group(1)
                    mid = _parse_meta_id(line)
                    if kind == "INFO" and mid:
                        local_info_num[mid] = _parse_meta_number(line)
                        info_numbers.setdefault(mid, local_info_num[mid])
                    elif kind == "FORMAT" and mid:
                        local_fmt_num[mid] = _parse_meta_number(line)
                        fmt_numbers.setdefault(mid, local_fmt_num[mid])
                    key = (kind, mid or line)
                    if key not in meta_by_kind:
                        meta_by_kind[key] = line
                else:
                    if line not in other_meta:
                        other_meta.append(line)

            n_samples = len(vf.header.samples)
            for rec in vf:
                raw_line = str(rec).rstrip("\r\n")
                fields = raw_line.split("\t")
                if len(fields) < 8 or not fields[0]:
                    continue

                chrom = fields[0]
                try:
                    pos = int(fields[1])
                except ValueError:
                    continue
                ref = fields[3]
                alts = fields[4].split(",") if fields[4] and fields[4] != "." else []
                info_col = fields[7]

                # Ensure INFO/TOOL provenance if caller_tag resolved and missing
                if caller_tag:
                    if info_col in ("", "."):
                        info_col = f"TOOL={caller_tag}"
                    elif not re.search(r"(^|;)TOOL=", info_col):
                        info_col = f"{info_col};TOOL={caller_tag}"
                fields[7] = info_col

                if chrom not in contig_seen:
                    contig_seen[chrom] = len(contig_lines)
                    contig_lines.append(f"##contig=<ID={chrom}>")
                c_idx = contig_seen[chrom]

                has_sample = len(fields) >= 10 and n_samples >= 1
                fmt_keys = fields[8].split(":") if has_sample else []
                sample_vals = fields[9].split(":") if has_sample else []
                gt_pos = fmt_keys.index("GT") if "GT" in fmt_keys else -1
                gt_val = sample_vals[gt_pos] if (gt_pos >= 0 and gt_pos < len(sample_vals)) else ""

                if len(alts) <= 1:
                    if has_sample and gt_pos >= 0 and not _gt_has_alt(gt_val):
                        continue
                    out_fields = fields[:10] if has_sample else (fields[:8] + ["GT", "0/1"])
                    stop = _record_stop_from_fields(pos, ref, info_col)
                    tie_idx += 1
                    records.append((c_idx, chrom, pos, stop, tie_idx, "\t".join(out_fields)))
                else:
                    # Split multi-allelic record (bcftools norm -m -any + view -i 'GT="alt"')
                    for alt_idx, alt_allele in enumerate(alts, start=1):
                        if has_sample and gt_pos >= 0:
                            new_gt = _remap_gt_for_allele(gt_val, alt_idx)
                            if new_gt is None:
                                continue
                        else:
                            new_gt = "0/1"

                        # Subset A/R INFO fields
                        if info_col not in ("", "."):
                            new_info_parts = []
                            for tok in info_col.split(";"):
                                if "=" in tok:
                                    k, v = tok.split("=", 1)
                                    num = local_info_num.get(k, info_numbers.get(k, "."))
                                    if num in ("A", "R"):
                                        v = _subset_info_value(v, num, alt_idx)
                                    new_info_parts.append(f"{k}={v}")
                                else:
                                    new_info_parts.append(tok)
                            split_info = ";".join(new_info_parts)
                        else:
                            split_info = info_col

                        if has_sample:
                            new_svals = []
                            for fi, fk in enumerate(fmt_keys):
                                sv = sample_vals[fi] if fi < len(sample_vals) else "."
                                if fi == gt_pos:
                                    new_svals.append(new_gt)
                                else:
                                    fnum = local_fmt_num.get(fk, fmt_numbers.get(fk, "."))
                                    if fnum in ("A", "R", "G"):
                                        sv = _subset_fmt_value(sv, fnum, alt_idx)
                                    new_svals.append(sv)
                            out_fields = [
                                chrom, fields[1], fields[2], ref, alt_allele,
                                fields[5], fields[6], split_info,
                                ":".join(fmt_keys), ":".join(new_svals),
                            ]
                        else:
                            out_fields = [
                                chrom, fields[1], fields[2], ref, alt_allele,
                                fields[5], fields[6], split_info, "GT", new_gt,
                            ]

                        stop = _record_stop_from_fields(pos, ref, split_info)
                        tie_idx += 1
                        records.append((c_idx, chrom, pos, stop, tie_idx, "\t".join(out_fields)))

    # Ensure mandatory header entries exist
    if ("INFO", "TOOL") not in meta_by_kind:
        meta_by_kind[("INFO", "TOOL")] = (
            '##INFO=<ID=TOOL,Number=1,Type=String,Description="CNV calling algorithm provenance">'
        )
    if ("FORMAT", "GT") not in meta_by_kind:
        meta_by_kind[("FORMAT", "GT")] = (
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
        )

    records.sort(key=lambda r: (r[0], r[1], r[2], r[3], r[4]))

    out_dir = os.path.dirname(os.path.abspath(output_vcf_gz)) or "."
    os.makedirs(out_dir, exist_ok=True)
    fd, tmp_vcf = tempfile.mkstemp(prefix=".merged_sample_", suffix=".vcf", dir=out_dir)
    os.close(fd)
    try:
        with open(tmp_vcf, "w", encoding="utf-8") as fh:
            fh.write("##fileformat=VCFv4.2\n")
            for line in other_meta:
                fh.write(line + "\n")
            for line in contig_lines:
                fh.write(line + "\n")
            for kind in ("ALT", "FILTER", "INFO", "FORMAT"):
                for (k, _), line in meta_by_kind.items():
                    if k == kind:
                        fh.write(line + "\n")
            for (k, _), line in meta_by_kind.items():
                if k not in ("ALT", "FILTER", "INFO", "FORMAT"):
                    fh.write(line + "\n")
            fh.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}\n")
            for rec in records:
                fh.write(rec[5] + "\n")

        pysam.tabix_compress(tmp_vcf, output_vcf_gz, force=True)
        pysam.tabix_index(output_vcf_gz, preset="vcf", force=True)
    finally:
        if os.path.exists(tmp_vcf):
            os.remove(tmp_vcf)

    return output_vcf_gz


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Merge, reheader, split multi-allelics, filter GT='alt', sort, and index per-sample caller VCFs."
    )
    parser.add_argument("--sample-id", required=True, help="Canonical sample ID")
    parser.add_argument("--output", required=True, help="Output bgzipped VCF path (.vcf.gz)")
    parser.add_argument("vcfs", nargs="+", help="Per-caller input VCF files")
    args = parser.parse_args(argv)

    merge_sample_vcfs(
        sample_id=args.sample_id,
        input_vcfs=args.vcfs,
        output_vcf_gz=args.output,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
