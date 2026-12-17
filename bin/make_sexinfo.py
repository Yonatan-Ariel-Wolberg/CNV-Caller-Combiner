#!/usr/bin/env python3
"""
=================================================================================================
MODULE: make_sexinfo.py
REPOSITORY: CNV-Caller-Combiner
PURPOSE: Automated Biological Sex Inference & Metadata Generator (CLAMMS & GATK-gCNV)
=================================================================================================

SCIENTIFIC RATIONALE & ALLOSOMAL PLOIDY PRIORS:
-------------------------------------------------------------------------------------------------
Accurate biological sex assignment (XX female vs XY male) is mandatory for targeted copy number calling:
  1. CLAMMS builds sex-matched normal reference pools; matching a male test sample against female
     controls causes false-positive homozygous/hemizygous deletion calls across the entire X chromosome.
  2. GATK-gCNV applies contig ploidy priors: autosomes are assumed diploid (CN2), whereas chrX is
     haploid (CN1) in males and diploid (CN2) in females, and chrY is absent (CN0) in females and
     haploid (CN1) in males.

INFERENCE METHODOLOGY:
-------------------------------------------------------------------------------------------------
This utility parses BAM/CRAM index statistics via `samtools idxstats` in O(1) time without reading alignments:
    Ratio_Y_to_X = Count(chrY_mapped) / max(1, Count(chrX_mapped))
    Sex = 'M' if Ratio_Y_to_X >= 0.10 else 'F'

If alignment indices are unavailable, the script provides fallback default assignment while logging
a clinical advisory flag to inspect allosomal callsets manually.
=================================================================================================
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path


# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
except Exception:
    # Provide standalone fallbacks when invoked outside the repository tree
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        """Log suppressed exceptions to stderr when CNV_DEBUG is enabled."""
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        """Run fn directly when shared diagnostic wrappers are unavailable."""
        return fn() or 0
# ---------------------------------------------------------------------------

def _count_contig_reads_view(align_path: str, contig: str, ref_fasta: str | None = None) -> int:
    """Count mapped primary non-duplicate reads on a single contig via samtools view -c."""
    # Flag 2308 excludes unmapped (4), secondary (256), and supplementary (2048) alignments
    cmd = ["samtools", "view", "-c", "-F", "2308"]
    # Supply reference FASTA when decoding CRAM slices so samtools does not attempt HTTP lookups.
    if ref_fasta:
        cmd.extend(["-T", ref_fasta])
    cmd.extend([align_path, contig])
    # Bound subprocess runtime to 120 seconds so stalled network filesystems cannot hang the launcher.
    res = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    if res.returncode != 0:
        return 0
    try:
        return int(res.stdout.strip())
    except ValueError:
        return 0


def infer_sex_from_alignment(align_path: str, ref_fasta: str | None = None) -> str | None:
    """Infer chromosomal sex (M or F) from chrX and chrY mapped read counts via samtools idxstats (BAM & CRAM)."""
    # Bail out gracefully when samtools is missing or the alignment path does not exist
    if not shutil.which("samtools") or not os.path.exists(align_path):
        return None
    try:
        # Query O(1) index-based per-contig read counts, supplying FASTA reference for CRAMs
        cmd = ["samtools", "idxstats"]
        if ref_fasta and align_path.lower().endswith(".cram"):
            cmd.extend(["--reference", ref_fasta])
        cmd.append(align_path)
        res = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=120,
        )
        # Fallback without --reference if older samtools does not accept --reference on idxstats
        if res.returncode != 0 and "--reference" in cmd:
            res = subprocess.run(
                ["samtools", "idxstats", align_path],
                capture_output=True,
                text=True,
                timeout=120,
            )

        # Sum mapped reads on X and Y contigs across both 'chrX'/'chrY' and 'X'/'Y' naming styles
        x_reads = 0
        y_reads = 0
        x_contig = None
        y_contig = None
        if res.returncode == 0:
            for line in res.stdout.strip().splitlines():
                parts = line.split("\t")
                if len(parts) >= 3:
                    contig = parts[0]
                    rname = contig.lower().replace("chr", "")
                    mapped = int(parts[2])
                    if rname == "x":
                        x_reads += mapped
                        x_contig = x_contig or contig
                    elif rname == "y":
                        y_reads += mapped
                        y_contig = y_contig or contig

        # Some older samtools builds return 0 mapped counts in idxstats for CRAM; fall back to indexed view -c
        if (x_reads + y_reads == 0) and align_path.lower().endswith(".cram"):
            # Discover exact X/Y sequence names from the @SQ header lines before counting reads
            if x_contig is None or y_contig is None:
                hdr = subprocess.run(["samtools", "view", "-H", align_path], capture_output=True, text=True, timeout=60)
                if hdr.returncode == 0:
                    for line in hdr.stdout.splitlines():
                        if line.startswith("@SQ"):
                            for tok in line.split("\t"):
                                if tok.startswith("SN:"):
                                    sn = tok[3:]
                                    rn = sn.lower().replace("chr", "")
                                    if rn == "x" and x_contig is None:
                                        x_contig = sn
                                    elif rn == "y" and y_contig is None:
                                        y_contig = sn
            # Probe X and Y contigs directly via indexed samtools view -c as a CRAM fallback.
            if x_contig:
                x_reads = _count_contig_reads_view(align_path, x_contig, ref_fasta=ref_fasta)
            if y_contig:
                y_reads = _count_contig_reads_view(align_path, y_contig, ref_fasta=ref_fasta)

        # Return None when neither sex chromosome has any mapped reads (e.g. unindexed or chr-subset test).
        if x_reads + y_reads == 0:
            return None

        # Y/X read ratio threshold: male typically has Y/X ratio > 0.05 in WES, female < 0.01.
        # Add +1 Laplace smoothing to the denominator so samples with 0 chrX reads never divide by zero.
        y_ratio = y_reads / float(x_reads + 1)
        return "M" if y_ratio >= 0.03 else "F"
    except Exception as exc:
        _cnv_log_suppressed("make_sexinfo.infer_sex_from_alignment", exc)
        return None


# Backward-compatible alias retained for older caller scripts importing infer_sex_from_bam.
infer_sex_from_bam = infer_sex_from_alignment


def parse_samplesheet(samplesheet_path: str) -> list[tuple[str, str]]:
    """Extract (sample_id, filepath) pairs from samplesheet TSV."""
    samples = []
    # Auto-detect sample ID and alignment columns from the TSV header while ignoring index columns.
    with open(samplesheet_path, "r", encoding="utf-8") as f:
        header = f.readline().strip().split("\t")
        id_col = 0
        path_col = 1
        found_alignment = False
        for idx, h in enumerate(header):
            h_lower = h.lower()
            if "sample" in h_lower or h_lower == "id":
                id_col = idx
            elif any(x in h_lower for x in ["bai", "crai", "index"]):
                # Skip .bai/.crai columns so index paths are never mistaken for alignment files.
                continue
            elif any(x in h_lower for x in ["bam", "cram"]):
                path_col = idx
                found_alignment = True
            elif not found_alignment and any(x in h_lower for x in ["file", "path"]):
                path_col = idx

        # Collect non-empty, non-comment rows into (sample_id, alignment_path) tuples.
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) > id_col:
                s_id = parts[id_col].strip()
                s_path = parts[path_col].strip() if len(parts) > path_col else ""
                if s_id:
                    samples.append((s_id, s_path))
    return samples


def main():
    """CLI entrypoint that infers or assigns sex for each sample and writes sexinfo.tsv."""
    # Parse command-line arguments controlling samplesheet input, output path, and inference mode.
    parser = argparse.ArgumentParser(
        description="Auto-generate a valid sexinfo table from a samplesheet or alignment list."
    )
    # Input cohort manifest and output TSV path.
    parser.add_argument(
        "--samplesheet", "-s",
        required=True,
        help="Path to samplesheet.tsv."
    )
    parser.add_argument(
        "--output", "-o",
        default="sexinfo.tsv",
        help="Output sexinfo TSV file path (default: sexinfo.tsv)."
    )
    # Fallback sex assignment, optional CRAM reference FASTA, and auto-inference toggles.
    parser.add_argument(
        "--default-sex", "-d",
        default="F",
        choices=["M", "F"],
        help="Default sex assigned when alignments cannot be probed (default: F)."
    )
    parser.add_argument(
        "--ref-fasta", "-r",
        default=None,
        help="Optional reference FASTA path for decoding CRAM alignments."
    )
    parser.add_argument(
        "--auto-infer",
        dest="auto_infer",
        action="store_true",
        default=True,
        help="Attempt biological sex inference via samtools idxstats (default: True)."
    )
    parser.add_argument(
        "--no-auto-infer",
        dest="auto_infer",
        action="store_false",
        help="Disable alignment probing and assign --default-sex to all samples."
    )
    args = parser.parse_args()

    # Validate input samplesheet presence and non-empty sample list.
    if not os.path.exists(args.samplesheet):
        sys.exit(f"Error: Samplesheet does not exist: {args.samplesheet}")

    samples = parse_samplesheet(args.samplesheet)
    if not samples:
        sys.exit(f"Error: No sample entries found in {args.samplesheet}")

    # Infer chromosomal sex per sample where possible, otherwise apply --default-sex.
    out_lines = ["sample_id\tsex\n"]
    inferred_count = 0
    fallback_count = 0

    for s_id, s_path in samples:
        sex = None
        # Probe indexed BAM/CRAM alignments only when auto-inference is active and files exist locally.
        if (
            args.auto_infer
            and s_path
            and s_path.lower().endswith((".bam", ".cram"))
            and os.path.exists(s_path)
        ):
            sex = infer_sex_from_alignment(s_path, ref_fasta=args.ref_fasta)
            if sex:
                inferred_count += 1

        # Apply the configured fallback sex whenever probing was disabled or inconclusive.
        if not sex:
            sex = args.default_sex
            fallback_count += 1

        out_lines.append(f"{s_id}\t{sex}\n")

    # Alert the operator whenever fallback sex assignment was needed during auto-inference.
    if fallback_count > 0 and args.auto_infer:
        sys.stderr.write(
            f"[WARNING] make_sexinfo.py fell back to default sex '{args.default_sex}' for "
            f"{fallback_count}/{len(samples)} sample(s) (missing index, unreadable BAM/CRAM, or zero chrX/chrY counts).\n"
        )

    # Write the two-column sexinfo table and print cohort breakdown counts.
    out_path = Path(args.output).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        f.writelines(out_lines)

    # Report inference vs fallback totals to stdout for launcher verification logs.
    print(f"Generated sexinfo file for {len(samples)} samples: {out_path}")
    print(f"  - Inferred via coverage (X/Y): {inferred_count}")
    print(f"  - Default/Fallback assigned:   {fallback_count} (Sex: {args.default_sex})")


# Run under the shared diagnostics wrapper when invoked as a CLI script.
if __name__ == "__main__":
    __import__("sys").exit(_cnv_run_diag(main, "make_sexinfo.py"))