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
    # Check distinctive caller substrings case-insensitively to stamp INFO/TOOL when missing.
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
    # Return empty string when no recognised caller token appears in the basename.
    return ""


def _parse_meta_id(header_line: str) -> Optional[str]:
    """Extract the ID=<token> attribute from a structured VCF meta-header line."""
    # Match the identifier value up to the next comma or closing angle bracket.
    m = re.search(r"ID=([^,>]+)", header_line)
    return m.group(1) if m else None


def _parse_meta_number(header_line: str) -> str:
    """Extract the VCF Number=<card> attribute (e.g. '1', 'A', 'R', 'G', '.') from a header line."""
    # Default to unbounded cardinality '.' when Number is omitted in non-standard headers.
    m = re.search(r"Number=([^,>]+)", header_line)
    return m.group(1) if m else "."


def _subset_info_value(val: str, number: str, alt_idx: int) -> str:
    """Subset comma-separated INFO values for multi-allelic split (1-based alt_idx)."""
    parts = val.split(",")
    # Number=A stores one entry per ALT allele; Number=R prepends the REF entry at index 0.
    if number == "A" and len(parts) >= alt_idx:
        return parts[alt_idx - 1]
    if number == "R" and len(parts) > alt_idx:
        return f"{parts[0]},{parts[alt_idx]}"
    # Leave fixed-cardinality or malformed INFO values untouched to prevent data loss.
    return val


def _subset_fmt_value(val: str, number: str, alt_idx: int) -> str:
    """Subset comma-separated FORMAT values for multi-allelic split (1-based alt_idx)."""
    # Preserve standard missing-value sentinels directly without splitting.
    if val in (".", "./.", ".|."):
        return val
    parts = val.split(",")
    # Slice per-ALT (Number=A) and REF+ALT (Number=R) FORMAT vectors to the active allele.
    if number == "A" and len(parts) >= alt_idx:
        return parts[alt_idx - 1]
    if number == "R" and len(parts) > alt_idx:
        return f"{parts[0]},{parts[alt_idx]}"
    if number == "G":
        # Diploid genotype likelihoods (0/0, 0/k, k/k) in standard VCF order: idx(a,b) = b*(b+1)//2 + a.
        i00 = 0
        i0k = alt_idx * (alt_idx + 1) // 2
        ikk = i0k + alt_idx
        # Emit the projected biallelic triple only when the source array is long enough.
        if len(parts) > ikk:
            return f"{parts[i00]},{parts[i0k]},{parts[ikk]}"
    return val


def _remap_gt_for_allele(gt_str: str, alt_idx: int) -> Optional[str]:
    """Map a multi-allelic GT string onto biallelic allele `alt_idx`; return None if not called."""
    # Preserve original phasing separator ('|' vs '/') while projecting alt_idx -> '1' and all others -> '0'.
    sep = "|" if "|" in gt_str else "/"
    raw_alleles = re.split(r"[/|]", gt_str)
    mapped: List[str] = []
    has_this_alt = False
    for tok in raw_alleles:
        if tok == ".":
            mapped.append(".")
        else:
            # Coerce malformed non-integer allele tokens to missing rather than crashing.
            try:
                idx = int(tok)
            except ValueError:
                mapped.append(".")
                continue
            # Mark the target alternate allele as '1' and collapse all other alleles to '0'.
            if idx == alt_idx:
                mapped.append("1")
                has_this_alt = True
            else:
                mapped.append("0")
    # Return None if this specific alternate allele was not called in the sample (GT="alt" semantics).
    if not has_this_alt:
        return None
    # Preserve haploid genotypes without inserting a spurious separator.
    return sep.join(mapped) if len(mapped) > 1 else mapped[0]


def _gt_has_alt(gt_str: str) -> bool:
    """Return True if a VCF GT string contains at least one positive non-reference allele index."""
    # Split phased or unphased alleles and check for any positive integer index.
    for tok in re.split(r"[/|]", gt_str):
        if tok not in ("", ".", "0"):
            try:
                if int(tok) > 0:
                    return True
            except ValueError:
                continue
    return False


def _record_stop_from_fields(pos: int, ref: str, info_col: str) -> int:
    """Extract 1-based record stop position from INFO/END (or REF length fallback) for coordinate sorting."""
    # Prefer explicit symbolic SV INFO/END when present, clamping below POS defensively.
    m = re.search(r"(?:^|;)END=(\d+)(?:;|$)", info_col)
    if m:
        return max(pos, int(m.group(1)))
    # Fall back to the 1-based inclusive span of the REF allele for sequence-resolved calls.
    return pos + max(len(ref), 1) - 1


def merge_sample_vcfs(
    sample_id: str,
    input_vcfs: List[str],
    output_vcf_gz: str,
) -> str:
    """Concatenate, normalise, split multi-allelics, filter GT='alt', sort, bgzip & index."""
    # Ignore sidecar index files (.tbi/.csi) and non-existent paths passed by wildcard globs.
    valid_vcfs = [
        p for p in input_vcfs
        if p and not p.endswith(".tbi") and not p.endswith(".csi") and os.path.exists(p)
    ]

    # Collect deduplicated contigs, structured meta headers, and per-tag Number cardinalities across callers.
    contig_lines: List[str] = []
    contig_seen: Dict[str, int] = {}
    meta_by_kind: Dict[Tuple[str, str], str] = {}
    other_meta: List[str] = []
    info_numbers: Dict[str, str] = {}
    fmt_numbers: Dict[str, str] = {}

    # Records stored as (contig_idx, chrom, pos, stop, order_tie, line_str) for deterministic sorting.
    records: List[Tuple[int, str, int, int, int, str]] = []
    tie_idx = 0

    # Iterate over each surviving caller VCF to accumulate unified headers and variant records.
    for vcf_path in valid_vcfs:
        caller_tag = infer_caller_tag(vcf_path)
        local_info_num: Dict[str, str] = {}
        local_fmt_num: Dict[str, str] = {}
        with pysam.VariantFile(vcf_path) as vf:
            # Merge VCF header definitions while recording caller-local INFO/FORMAT Number attributes.
            for line in str(vf.header).splitlines():
                if not line.startswith("##"):
                    continue
                # Omit caller-specific fileformat lines because a single VCFv4.2 header is emitted later.
                if line.startswith("##fileformat="):
                    continue
                if line.startswith("##contig=<"):
                    # Preserve first-seen contig ordering across callers for coordinate sorting.
                    cid = _parse_meta_id(line)
                    if cid and cid not in contig_seen:
                        contig_seen[cid] = len(contig_lines)
                        contig_lines.append(line)
                    continue
                # Parse structured meta-lines (INFO, FORMAT, FILTER, ALT) and deduplicate by (kind, ID).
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
                    # Retain unstructured meta-lines (e.g. source, reference) once in discovery order.
                    if line not in other_meta:
                        other_meta.append(line)

            # Stream every variant record, inject INFO/TOOL, split multiallelics, and enforce GT="alt".
            n_samples = len(vf.header.samples)
            for rec in vf:
                raw_line = str(rec).rstrip("\r\n")
                fields = raw_line.split("\t")
                # Skip truncated or malformed lines lacking the eight mandatory VCF core columns.
                if len(fields) < 8 or not fields[0]:
                    continue

                chrom = fields[0]
                # Guard against non-numeric POS strings in corrupted caller records.
                try:
                    pos = int(fields[1])
                except ValueError:
                    continue
                ref = fields[3]
                alts = fields[4].split(",") if fields[4] and fields[4] != "." else []
                info_col = fields[7]

                # Ensure INFO/TOOL provenance if caller_tag resolved and missing.
                if caller_tag:
                    if info_col in ("", "."):
                        info_col = f"TOOL={caller_tag}"
                    elif not re.search(r"(^|;)TOOL=", info_col):
                        info_col = f"{info_col};TOOL={caller_tag}"
                fields[7] = info_col

                # Synthesise a ##contig header entry on the fly if a caller emitted an undeclared contig.
                if chrom not in contig_seen:
                    contig_seen[chrom] = len(contig_lines)
                    contig_lines.append(f"##contig=<ID={chrom}>")
                c_idx = contig_seen[chrom]

                # Extract sample GT field position and value when a sample column is present.
                has_sample = len(fields) >= 10 and n_samples >= 1
                fmt_keys = fields[8].split(":") if has_sample else []
                sample_vals = fields[9].split(":") if has_sample else []
                gt_pos = fmt_keys.index("GT") if "GT" in fmt_keys else -1
                gt_val = sample_vals[gt_pos] if (gt_pos >= 0 and gt_pos < len(sample_vals)) else ""

                if len(alts) <= 1:
                    # Drop homozygous-reference / missing calls so Truvari only sees active CNVs.
                    if has_sample and gt_pos >= 0 and not _gt_has_alt(gt_val):
                        continue
                    # Synthesise a heterozygous GT column when a sites-only caller VCF is supplied.
                    out_fields = fields[:10] if has_sample else (fields[:8] + ["GT", "0/1"])
                    stop = _record_stop_from_fields(pos, ref, info_col)
                    tie_idx += 1
                    records.append((c_idx, chrom, pos, stop, tie_idx, "\t".join(out_fields)))
                else:
                    # Split multi-allelic record (bcftools norm -m -any + view -i 'GT="alt"').
                    for alt_idx, alt_allele in enumerate(alts, start=1):
                        # Retain only alternate alleles explicitly called in the sample genotype.
                        if has_sample and gt_pos >= 0:
                            new_gt = _remap_gt_for_allele(gt_val, alt_idx)
                            if new_gt is None:
                                continue
                        else:
                            # Default sites-only multi-allelic records to heterozygous calls.
                            new_gt = "0/1"

                        # Subset Number=A and Number=R INFO fields to match the single emitted ALT allele.
                        if info_col not in ("", "."):
                            new_info_parts = []
                            for tok in info_col.split(";"):
                                if "=" in tok:
                                    k, v = tok.split("=", 1)
                                    # Prefer caller-local Number metadata before falling back to merged definitions.
                                    num = local_info_num.get(k, info_numbers.get(k, "."))
                                    if num in ("A", "R"):
                                        v = _subset_info_value(v, num, alt_idx)
                                    new_info_parts.append(f"{k}={v}")
                                else:
                                    # Keep flag-style INFO tags unchanged on every split record.
                                    new_info_parts.append(tok)
                            split_info = ";".join(new_info_parts)
                        else:
                            split_info = info_col

                        # Subset Number=A/R/G FORMAT fields and substitute the remapped biallelic GT.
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
                            # Emit a minimal GT-only sample column when splitting sites-only inputs.
                            out_fields = [
                                chrom, fields[1], fields[2], ref, alt_allele,
                                fields[5], fields[6], split_info, "GT", new_gt,
                            ]

                        # Record the split biallelic variant with updated stop coordinates for sorting.
                        stop = _record_stop_from_fields(pos, ref, split_info)
                        tie_idx += 1
                        records.append((c_idx, chrom, pos, stop, tie_idx, "\t".join(out_fields)))

    # Ensure mandatory INFO/TOOL and FORMAT/GT definitions exist even if all input VCFs were empty.
    if ("INFO", "TOOL") not in meta_by_kind:
        meta_by_kind[("INFO", "TOOL")] = (
            '##INFO=<ID=TOOL,Number=1,Type=String,Description="CNV calling algorithm provenance">'
        )
    if ("FORMAT", "GT") not in meta_by_kind:
        meta_by_kind[("FORMAT", "GT")] = (
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
        )

    # Sort deterministically by contig index, coordinates, and original caller-ingestion tie-breaker.
    records.sort(key=lambda r: (r[0], r[1], r[2], r[3], r[4]))

    # Write merged VCFv4.2 text to a temporary staging file before bgzip + tabix indexing.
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
            # Emit structured meta-headers in canonical VCF order (ALT, FILTER, INFO, FORMAT, others).
            for kind in ("ALT", "FILTER", "INFO", "FORMAT"):
                for (k, _), line in meta_by_kind.items():
                    if k == kind:
                        fh.write(line + "\n")
            # Emit any non-standard structured meta-headers after the four core categories.
            for (k, _), line in meta_by_kind.items():
                if k not in ("ALT", "FILTER", "INFO", "FORMAT"):
                    fh.write(line + "\n")
            # Reheader the single output sample column to the canonical pipeline sample_id.
            fh.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}\n")
            for rec in records:
                fh.write(rec[5] + "\n")

        # Compress with BGZF and build a companion .tbi tabix index for Truvari ingestion.
        pysam.tabix_compress(tmp_vcf, output_vcf_gz, force=True)
        pysam.tabix_index(output_vcf_gz, preset="vcf", force=True)
    finally:
        # Remove the temporary plain VCF staging file even if tabix indexing fails.
        if os.path.exists(tmp_vcf):
            os.remove(tmp_vcf)

    return output_vcf_gz


def main(argv: list[str] | None = None) -> int:
    """Parse CLI arguments and merge per-caller VCFs for a single sample."""
    # Configure CLI flags mirroring the Nextflow MERGE_VCFS pre-collapse process contract.
    parser = argparse.ArgumentParser(
        description="Merge, reheader, split multi-allelics, filter GT='alt', sort, and index per-sample caller VCFs."
    )
    parser.add_argument("--sample-id", required=True, help="Canonical sample ID")
    parser.add_argument("--output", required=True, help="Output bgzipped VCF path (.vcf.gz)")
    parser.add_argument("vcfs", nargs="+", help="Per-caller input VCF files")
    args = parser.parse_args(argv)

    # Execute pure-pysam pre-collapse merge and return POSIX exit 0 on completion.
    merge_sample_vcfs(
        sample_id=args.sample_id,
        input_vcfs=args.vcfs,
        output_vcf_gz=args.output,
    )
    return 0


# Propagate the integer exit code cleanly when invoked as a standalone script.
if __name__ == "__main__":
    raise SystemExit(main())
