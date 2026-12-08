#!/usr/bin/env python3
"""
=================================================================================================
MODULE: make_samplesheet.py
REPOSITORY: CNV-Caller-Combiner
PURPOSE: Automated Cohort Alignment Discovery & Samplesheet Generator
=================================================================================================

PURPOSE & AUTOMATED PRE-FLIGHT AUDITING:
-------------------------------------------------------------------------------------------------
To eliminate manual formatting errors and facilitate high-throughput clinical deployment, this utility
scans user-specified input directories, detects whole-exome sequencing alignments (BAM or CRAM),
verifies companion index files (.bai or .crai), sanitizes sample identifiers, and formats standardized
two-column or three-column TSV samplesheets consumed by Nextflow.

KEY FEATURES:
-------------------------------------------------------------------------------------------------
  1. Universal Alignment Support: Detects .bam/.bai pairs or .cram/.crai pairs automatically.
  2. Index Validation: Verifies that indices exist in standard formats (.bam.bai or .bai; .cram.crai or .crai).
  3. Identifier Sanitization: Strips technical suffixes (.sorted, .aligned, .dedup, .raw, .md) to ensure
     sample IDs match clinical manifests and cohort metadata.
  4. Header Formatting: Emits TSV with header columns: SampleID, BAM, BAI (or SampleID, CRAM, CRAI).
=================================================================================================
"""

from __future__ import annotations

import argparse
import os
import re
import sys
from pathlib import Path


# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
except Exception:
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        return fn() or 0
# ---------------------------------------------------------------------------

def clean_sample_id(filename: str) -> str:
    """Derive a clean SampleID from a file name."""
    name = Path(filename).name
    name = re.sub(r'\.(bam|cram)(\.(bai|crai))?$', '', name, flags=re.I)
    name = re.sub(r'\.md$', '', name, flags=re.I)
    name = re.sub(r'\.(sorted|aligned|dedup|recal|raw)$', '', name, flags=re.I)
    return name


def find_index(align_path: Path, ext_type: str) -> Path | None:
    """Find the index file corresponding to a BAM or CRAM file."""
    if ext_type == "bam":
        candidates = [
            align_path.with_suffix(align_path.suffix + ".bai"),
            align_path.with_suffix(".bai"),
        ]
    else:
        candidates = [
            align_path.with_suffix(align_path.suffix + ".crai"),
            align_path.with_suffix(".crai"),
        ]
    for c in candidates:
        if c.is_file():
            return c
    return None


def main():
    parser = argparse.ArgumentParser(
        description="Auto-generate a validated samplesheet from a folder of BAMs or CRAMs."
    )
    parser.add_argument(
        "--input-dir", "-i",
        required=True,
        help="Directory containing BAM or CRAM alignment files (scanned recursively)."
    )
    parser.add_argument(
        "--output", "-o",
        default="samplesheet.tsv",
        help="Output TSV samplesheet path (default: samplesheet.tsv)."
    )
    parser.add_argument(
        "--type", "-t",
        choices=["auto", "bam", "cram"],
        default="auto",
        help="Alignment file type to search for (default: auto-detect)."
    )
    parser.add_argument(
        "--max-samples", "-m",
        type=int,
        default=None,
        help="Optional limit on the number of samples to include (useful for testing)."
    )

    args = parser.parse_args()
    input_dir = Path(args.input_dir).resolve()

    if not input_dir.is_dir():
        sys.stderr.write(f"❌ Error: Input directory does not exist: {input_dir}\n")
        sys.exit(1)

    print(f"🔍 Scanning directory: {input_dir} ...")

    bams = sorted(input_dir.rglob("*.bam")) if args.type in ["auto", "bam"] else []
    crams = sorted(input_dir.rglob("*.cram")) if args.type in ["auto", "cram"] else []

    if args.type == "auto":
        if crams and not bams:
            chosen_type = "cram"
            files = crams
        elif bams and not crams:
            chosen_type = "bam"
            files = bams
        elif crams and bams:
            if len(bams) >= len(crams):
                chosen_type = "bam"
                files = bams
            else:
                chosen_type = "cram"
                files = crams
        else:
            sys.stderr.write(f"❌ No .bam or .cram files found inside {input_dir}\n")
            sys.exit(1)
    elif args.type == "bam":
        chosen_type = "bam"
        files = bams
    else:
        chosen_type = "cram"
        files = crams

    if not files:
        sys.stderr.write(f"❌ No .{chosen_type} files found in {input_dir}\n")
        sys.exit(1)

    print(f"✅ Found {len(files)} {chosen_type.upper()} file(s). Validating index pairs...")

    rows = []
    missing_indices = []
    seen_ids = set()

    for f in files:
        idx = find_index(f, chosen_type)
        if not idx:
            missing_indices.append(f)
            continue

        base_sid = clean_sample_id(f.name)
        sid = base_sid
        if sid in seen_ids:
            suffix = 2
            while f"{base_sid}_{suffix}" in seen_ids:
                suffix += 1
            sid = f"{base_sid}_{suffix}"
        seen_ids.add(sid)

        rows.append((sid, str(f.resolve()), str(idx.resolve())))

    if missing_indices:
        print(f"⚠️ Warning: {len(missing_indices)} file(s) missing an index (.{chosen_type}.bai / .{chosen_type}.crai):")
        for m in missing_indices[:5]:
            print(f"   - {m.name}")
        if len(missing_indices) > 5:
            print(f"   ... and {len(missing_indices) - 5} more.")
        print("💡 Hint: Generate missing indices with: samtools index <file>")

    if not rows:
        sys.stderr.write("❌ No valid alignment/index pairs found. Cannot create samplesheet.\n")
        sys.exit(1)

    if args.max_samples and args.max_samples > 0:
        rows = rows[:args.max_samples]
        print(f"ℹ️ Capped at {len(rows)} sample(s) as requested.")

    out_path = Path(args.output).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)

    header = "SampleID\tBAM\tBAI\n" if chosen_type == "bam" else "SampleID\tCRAM\tCRAI\n"
    with open(out_path, "w") as out:
        out.write(header)
        for sid, align, idx in rows:
            out.write(f"{sid}\t{align}\t{idx}\n")

    print(f"🎉 Successfully created samplesheet with {len(rows)} samples!")
    print(f"📁 Saved to: {out_path}\n")
    print("Top 3 entries preview:")
    for sid, align, idx in rows[:3]:
        print(f"   • {sid} -> {Path(align).name} (Index: {Path(idx).name})")
    print()

if __name__ == "__main__":
    __import__("sys").exit(_cnv_run_diag(main, "make_samplesheet.py"))