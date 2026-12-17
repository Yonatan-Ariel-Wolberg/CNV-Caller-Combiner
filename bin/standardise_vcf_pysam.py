#!/usr/bin/env python3
"""
standardise_vcf_pysam.py

Pure-pysam equivalent of BGZIP_SORT_INDEX_VCF for fused intra-caller VCF
standardisation (eliminating separate per-sample bcftools SLURM micro-jobs):
  1. Reheaders single-sample VCFs to the canonical sample ID (stripping .md).
  2. Declares and populates INFO/TOOL=<tool_annot> on every variant record.
  3. Coordinate-sorts records in header contig order.
  4. Compresses with bgzip (pysam.tabix_compress) and indexes with tabix (.tbi).

Handles 0-record (header-only) VCFs cleanly without crashing downstream tools.
"""

from __future__ import annotations

import argparse
import os
import re
import sys
import tempfile

import pysam


def canonical_sample_id(filename: str) -> str:
    """Derive canonical sample ID from a raw caller VCF filename (mirrors bgzip-sort-index.nf)."""
    # Strip caller suffixes (underscore or dot-delimited), VCF stage tags, and mark-duplicates '.md'.
    name = os.path.basename(filename)
    name = re.sub(
        r"(?i)_(CANOES|CLAMMS|XHMM|CNVKIT|GATK[-_]?GCNV|GCNV|DRAGEN|EXOMEDEPTH|SVABA).*",
        "",
        name,
    )
    name = re.sub(
        r"(?i)\.(raw\.)?(canoes|clamms|xhmm|cnvkit|gatk[-_]?gcnv|gcnv|dragen|exomedepth|svaba).*",
        "",
        name,
    )
    name = re.sub(r"(?i)(\.sorted|\.filtered|\.cnv|\.annotated)*\.(vcf|vcf\.gz)$", "", name)
    name = re.sub(r"(?i)\.vcf$", "", name)
    name = re.sub(r"(?i)\.md$", "", name)
    return name


def standardise_vcf(
    input_vcf: str,
    output_vcf_gz: str,
    tool_annot: str,
    sample_id: str | None = None,
) -> str:
    """Reheader, tag INFO/TOOL, coordinate-sort, bgzip, and tabix-index a VCF."""
    # Resolve target canonical sample name and strip any trailing Picard '.md' suffix.
    target_sid = (sample_id or canonical_sample_id(input_vcf)).strip()
    target_sid = re.sub(r"(?i)\.md$", "", target_sid)

    with pysam.VariantFile(input_vcf) as vf_in:
        old_samples = list(vf_in.header.samples)
        new_hdr = vf_in.header.copy()

        # Reheader single-sample VCF cleanly to target_sid when the raw caller header differs.
        reheader_single = len(old_samples) == 1 and old_samples[0] != target_sid
        if reheader_single:
            hdr_lines = str(new_hdr).splitlines()
            rebuilt = pysam.VariantHeader()
            # Copy all meta lines except ##fileformat (which VariantHeader initialises automatically).
            for line in hdr_lines:
                if line.startswith("##"):
                    if line.startswith("##fileformat="):
                        continue
                    try:
                        rebuilt.add_line(line)
                    except Exception:
                        pass
            rebuilt.add_sample(target_sid)
            new_hdr = rebuilt

        # Declare INFO/TOOL provenance in the VCF header before stamping records.
        if "TOOL" not in new_hdr.info:
            new_hdr.info.add("TOOL", 1, "String", "Calling tool")

        # Buffer all records and coordinate-sort strictly by header contig index for tabix compatibility.
        contig_order = {name: idx for idx, name in enumerate(new_hdr.contigs)}
        records = []
        for rec in vf_in:
            records.append(rec)

        records.sort(key=lambda r: (contig_order.get(r.chrom, 999999), r.chrom, r.pos, r.stop))

        # Stage uncompressed output inside output_vcf_gz's directory so compression stays atomic.
        out_dir = os.path.dirname(os.path.abspath(output_vcf_gz)) or "."
        os.makedirs(out_dir, exist_ok=True)
        fd, tmp_vcf = tempfile.mkstemp(prefix=".std_vcf_", suffix=".vcf", dir=out_dir)
        os.close(fd)
        try:
            # Write directly through pysam when sample names match; switch to text rewrite if reheadered.
            with pysam.VariantFile(tmp_vcf, "w", header=new_hdr) as vf_out:
                for rec in records:
                    if reheader_single:
                        line_str = str(rec)
                        fields = line_str.rstrip("\r\n").split("\t")
                        if len(fields) >= 8:
                            info_col = fields[7]
                            if info_col in ("", "."):
                                fields[7] = f"TOOL={tool_annot}"
                            elif not re.search(r"(^|;)TOOL=", info_col):
                                fields[7] = f"{info_col};TOOL={tool_annot}"
                            else:
                                fields[7] = re.sub(r"(^|;)TOOL=[^;]*", rf"\1TOOL={tool_annot}", info_col)
                        # Defer to full text serialisation below so htslib sample-header mismatches cannot occur.
                        vf_out.close()
                        break
                    else:
                        rec.info["TOOL"] = tool_annot
                        vf_out.write(rec)

            if reheader_single:
                # Re-write cleanly as text to preserve 100% of FORMAT/INFO fields under the new sample name.
                with open(tmp_vcf, "w", encoding="utf-8") as fh:
                    fh.write(str(new_hdr))
                    for rec in records:
                        fields = str(rec).rstrip("\r\n").split("\t")
                        if len(fields) >= 8:
                            info_col = fields[7]
                            # Inject or overwrite INFO/TOOL without disturbing existing INFO annotations.
                            if info_col in ("", "."):
                                fields[7] = f"TOOL={tool_annot}"
                            elif not re.search(r"(^|;)TOOL=", info_col):
                                fields[7] = f"{info_col};TOOL={tool_annot}"
                            else:
                                fields[7] = re.sub(r"(^|;)TOOL=[^;]*", rf"\1TOOL={tool_annot}", info_col)
                        fh.write("\t".join(fields) + "\n")

            # Bgzip-compress and build the .tbi tabix index required by Truvari and bcftools.
            pysam.tabix_compress(tmp_vcf, output_vcf_gz, force=True)
            pysam.tabix_index(output_vcf_gz, preset="vcf", force=True)
        finally:
            # Always clean up the temporary plain VCF staging file on exit.
            if os.path.exists(tmp_vcf):
                os.remove(tmp_vcf)

    return output_vcf_gz


def main(argv: list[str] | None = None) -> int:
    """Parse CLI options and run pure-pysam single-caller VCF standardisation."""
    parser = argparse.ArgumentParser(
        description="Standardise (reheader, tag INFO/TOOL, sort, bgzip, tabix) a caller VCF using pysam."
    )
    parser.add_argument("--input-vcf", required=True, help="Input VCF or VCF.gz path")
    parser.add_argument("--output-vcf-gz", required=True, help="Output bgzipped VCF (.vcf.gz) path")
    parser.add_argument("--tool", required=True, help="Calling tool provenance tag for INFO/TOOL")
    parser.add_argument("--sample-id", default=None, help="Canonical sample ID (inferred from filename if omitted)")
    args = parser.parse_args(argv)

    # Delegate standardisation to standardise_vcf and return POSIX exit 0 on success.
    standardise_vcf(
        input_vcf=args.input_vcf,
        output_vcf_gz=args.output_vcf_gz,
        tool_annot=args.tool,
        sample_id=args.sample_id,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
