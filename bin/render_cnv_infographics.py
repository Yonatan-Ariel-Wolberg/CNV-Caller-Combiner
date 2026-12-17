#!/usr/bin/env python3
"""
render_cnv_infographics.py - Automated CNV Visualizer and Infographic Generator
Compatible with SeeNV (Bradshaw et al., J Mol Diagn 2023) and standalone cluster execution.

Generates standardized visual infographic cards for candidate CNVs by contrasting
target sample exonic read depth (strictly restricted to captured target probes with
zero-coverage bases included via `samtools depth -aa -b`) against flanking probed exons
and cohort background distributions.
"""

import argparse
import glob
import gzip
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile


# Header emitted for every infographics_summary.tsv manifest (even when zero calls are rendered)
SUMMARY_HEADER = "SampleID\tCHROM\tSTART\tEND\tSVTYPE\tSIZE_BP\tCALLERS\tACMG_CLASS\tINFOGRAPHIC\n"


def parse_args():
    """Parse CLI arguments for VCF, BAM, target BED, SeeNV reference DB, and output directory."""
    # Configure mandatory alignment/VCF inputs alongside optional SeeNV reference DB flags.
    parser = argparse.ArgumentParser(description="Render SeeNV-style CNV infographics.")
    parser.add_argument("--vcf", required=True, help="Input CNV VCF (e.g. consensus refined or ACMG classified)")
    parser.add_argument("--bam", required=True, help="Target sample BAM file")
    parser.add_argument("--bai", required=False, help="Target sample BAI file")
    parser.add_argument("--sample_id", required=True, help="Sample identifier")
    # Optional exome target intervals, reference FASTA, and output cap/directory settings.
    parser.add_argument("--probes", required=False, help="Target capture intervals BED file")
    parser.add_argument("--ref", required=False, help="Reference FASTA")
    parser.add_argument("--outdir", default="infographics", help="Output directory for infographics")
    parser.add_argument("--max_calls", type=int, default=50, help="Maximum candidate calls to render (prioritizes high-confidence/ACMG)")
    parser.add_argument("--ref_db", required=False, help="SeeNV ReferenceDB directory (if pre-computed)")
    parser.add_argument("--cohort_bams", nargs="*", default=[], help="Optional list of cohort BAMs for background distribution")
    parser.add_argument("--threads", type=int, default=4, help="Number of compute threads")
    return parser.parse_args()


def _canonical_chrom(chrom):
    """Normalise chromosome names by stripping 'chr' and upper-casing allosomes/mitochondria."""
    # Strip any leading 'chr' prefix so VCF and BED contig keys compare identically.
    c = str(chrom).strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    return c.upper() if c.upper() in ("X", "Y", "M", "MT") else c


def _strip_md(sid):
    """Remove trailing '.md' duplicate-marking suffix when matching sample IDs in VCF headers."""
    # Aligns markdup-suffixed BAM stems with bare clinical sample IDs in cohort VCF headers.
    s = str(sid).strip()
    return s[:-3] if s.endswith(".md") else s


def _is_sample_alt_carrier(fmt_str, sample_str):
    """Return True if a VCF FORMAT/sample column carries a non-reference CNV genotype or TY tag."""
    if not sample_str:
        return False
    # Inspect GT alleles first (supporting both phased '|' and unphased '/' separators).
    fmt_map = dict(zip(fmt_str.split(":"), sample_str.split(":")))
    gt = fmt_map.get("GT", "").strip()
    if gt and gt not in (".", "./.", ".|."):
        sep = "/" if "/" in gt else ("|" if "|" in gt else None)
        toks = [t.strip() for t in (gt.split(sep) if sep else [gt]) if t.strip()]
        # Reject homozygous reference calls (0/0) and confirm at least one positive ALT allele index.
        if toks and all(t == "0" for t in toks):
            return False
        if any(t.isdigit() and int(t) > 0 for t in toks):
            return True
        if any(t != "." for t in toks):
            return False
    # Fall back to SURVIVOR's per-sample TY tag when GT is missing or uninformative.
    ty = fmt_map.get("TY", "").strip().upper()
    if ty and ty not in ("NAN", ".", "0", "0/0", ""):
        return True
    return False


def extract_candidates(vcf_path, max_calls=50, sample_id=None):
    """
    Extract candidate CNVs from VCF for `sample_id` (carrier-only filtering when
    the VCF is multi-sample or sample_id is provided), prioritizing ACMG 4/5 and
    high caller concordance.
    """
    open_fn = gzip.open if vcf_path.endswith(".gz") else open
    candidates = []
    target_clean = _strip_md(sample_id) if sample_id else None
    sample_idx = None
    multi_sample = False

    with open_fn(vcf_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("##"):
                continue
            # Locate the target sample column index from the #CHROM header row
            if line.startswith("#CHROM"):
                cols = line.rstrip("\r\n").split("\t")
                samples = cols[9:]
                multi_sample = len(samples) > 1
                if sample_id:
                    for i, s in enumerate(samples):
                        if s == sample_id or _strip_md(s) == target_clean:
                            sample_idx = i
                            break
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 8:
                continue

            # Restrict cohort or sample-matched VCFs strictly to rows where sample_id is a carrier
            if sample_id and multi_sample:
                if sample_idx is None or len(parts) <= 9 + sample_idx:
                    continue
                if not _is_sample_alt_carrier(parts[8], parts[9 + sample_idx]):
                    continue
            elif sample_id and sample_idx is not None and len(parts) > 9 + sample_idx:
                if not _is_sample_alt_carrier(parts[8], parts[9 + sample_idx]):
                    continue

            chrom, pos_s, vid, ref, alt, qual, filt, info = parts[:8]
            try:
                pos = max(1, int(pos_s))
            except ValueError:
                continue

            # Parse key-value and flag tags from the INFO column
            info_dict = {}
            if info and info != ".":
                for item in info.split(";"):
                    if "=" in item:
                        k, v = item.split("=", 1)
                        info_dict[k] = v
                    elif item:
                        info_dict[item] = True

            # Derive valid 1-based END coordinate from INFO/END, INFO/SVLEN, or REF length
            if "END" in info_dict and str(info_dict["END"]).lstrip("-").isdigit():
                end = int(info_dict["END"])
            elif "SVLEN" in info_dict:
                try:
                    svlen = abs(int(str(info_dict["SVLEN"]).split(",")[0]))
                    end = pos + max(1, svlen)
                except ValueError:
                    end = pos + max(1, len(ref) - 1)
            else:
                end = pos + max(1, len(ref) - 1)
            if end <= pos:
                end = pos + 1

            # Standardise SVTYPE into DEL, DUP, or generic CNV
            raw_svtype = str(info_dict.get("SVTYPE", "")).upper()
            combined_type = f"{raw_svtype} {alt} {vid}".upper()
            if "DEL" in combined_type or "LOSS" in raw_svtype:
                svtype = "DEL"
            elif "DUP" in combined_type or "GAIN" in raw_svtype:
                svtype = "DUP"
            else:
                svtype = raw_svtype or "CNV"

            # Extract supporting caller names and concordance counts from INFO or per-sample FORMAT
            callers = str(info_dict.get("TOOLS", info_dict.get("CALLERS", "")) or "")
            raw_nc = info_dict.get("NUM_TOOLS", info_dict.get("NUM_CALLERS", info_dict.get("SUPP", None)))
            # Fall back to per-sample FORMAT/TOOLS & FORMAT/CONCORDANCE in cohort VCFs
            if sample_idx is not None and len(parts) > 9 + sample_idx:
                s_fmt_map = dict(zip(parts[8].split(":"), parts[9 + sample_idx].split(":")))
                if not callers or callers == ".":
                    ftools = s_fmt_map.get("TOOLS", "")
                    if ftools and ftools != ".":
                        callers = ftools
                if raw_nc in (None, "", "."):
                    fconc = s_fmt_map.get("CONCORDANCE", "")
                    if fconc and fconc != ".":
                        raw_nc = fconc
            caller_tokens = [t.strip() for t in re.split(r"[,;|]+", callers) if t.strip() and t.strip() != "."]
            try:
                num_callers = int(float(raw_nc)) if raw_nc not in (None, "", ".") else (len(caller_tokens) or 1)
            except (ValueError, TypeError):
                num_callers = len(caller_tokens) or 1

            # Rank candidates by clinical ACMG severity first, then multi-caller support
            acmg_class = str(info_dict.get("ACMG_CLASS", "") or "").strip()

            priority = 0
            if acmg_class == "5":
                priority += 100
            elif acmg_class == "4":
                priority += 50
            elif acmg_class == "3":
                priority += 20
            priority += num_callers * 10

            candidates.append({
                "chrom": chrom,
                "start": pos,
                "end": end,
                "svtype": svtype,
                "size": end - pos,
                "callers": ",".join(caller_tokens) if caller_tokens else callers,
                "num_callers": num_callers,
                "acmg_class": acmg_class,
                "priority": priority,
            })

    # Keep the top max_calls highest-priority variants for infographic rendering
    candidates.sort(key=lambda x: x["priority"], reverse=True)
    return candidates[:max_calls]


def load_probes_by_chrom(probes_bed):
    """Load 0-based half-open target intervals from probes BED, merged per canonical chromosome."""
    by_chrom = {}
    if not probes_bed or not os.path.exists(probes_bed):
        return by_chrom
    # Parse valid BED intervals across gzipped or plain-text capture target files
    opener = gzip.open if str(probes_bed).endswith(".gz") else open
    with opener(probes_bed, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#") or s.startswith("track") or s.startswith("browser"):
                continue
            parts = s.split("\t")
            if len(parts) < 3:
                continue
            try:
                st = max(0, int(parts[1]))
                en = int(parts[2])
            except ValueError:
                continue
            if en <= st:
                continue
            by_chrom.setdefault(_canonical_chrom(parts[0]), []).append((st, en))

    # Merge overlapping probes per chromosome so no base is double-counted
    merged = {}
    for c, ivs in by_chrom.items():
        ivs.sort()
        out = []
        for st, en in ivs:
            if out and st <= out[-1][1]:
                out[-1] = (out[-1][0], max(out[-1][1], en))
            else:
                out.append((st, en))
        merged[c] = out
    return merged


def slice_probes_for_window(probes_by_chrom, chrom, win_start1, win_end1):
    """
    Return clipped 0-based half-open probe intervals [(s0, e0), ...] overlapping
    1-based inclusive window [win_start1, win_end1], plus total probed bp.
    """
    if not probes_by_chrom or win_end1 < win_start1:
        return [], 0
    # Convert 1-based inclusive genomic bounds into 0-based half-open BED bounds
    w_s0 = max(0, int(win_start1) - 1)
    w_e0 = int(win_end1)
    ivs = probes_by_chrom.get(_canonical_chrom(chrom), [])
    clipped = []
    total_bp = 0
    # Clip overlapping merged probes to the requested window (early-exiting past w_e0)
    for p_s, p_e in ivs:
        if p_e <= w_s0:
            continue
        if p_s >= w_e0:
            break
        cs = max(p_s, w_s0)
        ce = min(p_e, w_e0)
        if ce > cs:
            clipped.append((cs, ce))
            total_bp += (ce - cs)
    return clipped, total_bp


def build_depth_command(bam_path, chrom, start1, end1, sliced_bed_path=None):
    """Build zero-inclusive (`-aa`) samtools depth command, restricted to `-b sliced_bed_path` when probes exist."""
    # Pass -aa so 0x bases inside homozygous deletions are included in the true mean depth denominator.
    if sliced_bed_path:
        return ["samtools", "depth", "-aa", "-b", sliced_bed_path, bam_path]
    return ["samtools", "depth", "-aa", "-r", f"{chrom}:{start1}-{end1}", bam_path]


def compute_region_mean_depth(bam_path, chrom, start1, end1, probes_by_chrom=None):
    """
    Compute true mean read depth including ALL zero-coverage positions (`-aa`) and strictly
    restricted to target capture probes (`-b`) when `probes_by_chrom` is provided.
    Returns (mean_depth_float, total_evaluated_bp).
    """
    # Guard against degenerate or inverted 1-based coordinate spans.
    start1 = max(1, int(start1))
    end1 = int(end1)
    if end1 < start1:
        return 0.0, 0

    sliced_bed = None
    total_bp = end1 - start1 + 1
    try:
        # Write clipped exome target probes to a temp BED so intronic 0x bases never dilute exonic depth.
        if probes_by_chrom:
            clipped, probed_bp = slice_probes_for_window(probes_by_chrom, chrom, start1, end1)
            if probed_bp <= 0:
                return 0.0, 0
            total_bp = probed_bp
            fd, sliced_bed = tempfile.mkstemp(prefix="seenv_probes_", suffix=".bed")
            with os.fdopen(fd, "w", encoding="utf-8") as bf:
                for cs, ce in clipped:
                    bf.write(f"{chrom}\t{cs}\t{ce}\n")

        # Run samtools depth (or pysam fallback) across the target region.
        cmd = build_depth_command(bam_path, chrom, start1, end1, sliced_bed_path=sliced_bed)
        if shutil.which("samtools"):
            res = subprocess.run(cmd, capture_output=True, text=True)
            depth_str = res.stdout if res.returncode == 0 else ""
        else:
            # Use pysam.depth when running inside a Python-only image lacking samtools CLI.
            try:
                import pysam
                depth_str = pysam.depth(*cmd[2:])
            except Exception:
                depth_str = ""

        # Divide total read-depth sum by exact evaluated base count (including 0x positions).
        depth_sum = 0
        for line in depth_str.splitlines():
            parts = line.split("\t")
            if len(parts) >= 3:
                try:
                    depth_sum += int(parts[2])
                except ValueError:
                    continue
        return (depth_sum / float(total_bp)) if total_bp > 0 else 0.0, total_bp
    finally:
        # Always remove temporary BED files created for target-restricted depth queries.
        if sliced_bed and os.path.exists(sliced_bed):
            os.remove(sliced_bed)


def compute_normalized_copy_ratio(cov_target, cov_left, cov_right, left_bp=1, right_bp=1):
    """
    Compute robust flanking baseline and normalized target/baseline copy ratio:
      - Uses mean of both flanks when both have valid coverage (>0 and >0 bp).
      - Uses the single valid flank (never halving it!) when one flank is unprobed/0x
        (e.g., telomeric/centromeric boundaries).
      - Returns (0.0, NaN) when neither flank has coverage (never fabricates baseline=1.0).
    """
    # Collect only flanking windows with positive probed span and non-zero depth.
    valid_flanks = []
    if left_bp > 0 and cov_left > 0.0:
        valid_flanks.append(float(cov_left))
    if right_bp > 0 and cov_right > 0.0:
        valid_flanks.append(float(cov_right))
    if not valid_flanks:
        return 0.0, float("nan")
    # Average valid flanks (1 or 2) so one-sided chromosome-end flanks are never biased by 2x.
    baseline = sum(valid_flanks) / float(len(valid_flanks))
    return baseline, float(cov_target) / baseline


def _format_acmg_badge(acmg):
    """Map an ACMG/ClinGen class code (1-5) to a human-readable badge label and hex colour."""
    # Colour-code ACMG pathogenicity tiers from crimson (Class 5) to slate (Class 1/NA).
    a = str(acmg or "").strip()
    labels = {
        "5": ("ACMG Class 5 (Pathogenic)", "#d90429"),
        "4": ("ACMG Class 4 (Likely Pathogenic)", "#f77f00"),
        "3": ("ACMG Class 3 (VUS)", "#457b9d"),
        "2": ("ACMG Class 2 (Likely Benign)", "#2a9d8f"),
        "1": ("ACMG Class 1 (Benign)", "#6c757d"),
    }
    if a in labels:
        return labels[a]
    return ("ACMG Unclassified (NA)", "#6c757d")


def write_summary_tsv(summary_path, rows):
    """Write the infographics_summary.tsv index mapping each candidate CNV to its PNG path."""
    # Always emit SUMMARY_HEADER so Nextflow downstream stages receive a valid TSV even on 0 calls.
    with open(summary_path, "w", encoding="utf-8") as sum_f:
        sum_f.write(SUMMARY_HEADER)
        for row in rows:
            sum_f.write("\t".join(str(x) for x in row) + "\n")


def render_fallback_infographics(candidates, bam_path, sample_id, outdir, probes_bed=None):
    """Render static infographic cards using matplotlib and target-aware zero-inclusive depth."""
    # Configure headless Agg backend before importing pyplot
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(outdir, exist_ok=True)
    summary_path = os.path.join(outdir, "infographics_summary.tsv")
    probes_by_chrom = load_probes_by_chrom(probes_bed) if probes_bed else {}
    summary_rows = []

    # Generate one three-panel diagnostic card per candidate CNV
    for call in candidates:
        chrom = call["chrom"]
        start = call["start"]
        end = call["end"]
        svtype = call["svtype"]
        size_bp = call["size"]
        callers = call["callers"] or "Consensus"
        acmg = call["acmg_class"] or "NA"

        # Flanking window (1x size clamped to [25 kb, 200 kb]) for local diploid depth baseline
        flank = max(min(size_bp, 200000), 25000)
        win_start = max(1, start - flank)
        win_end = end + flank

        # Compute on-target read depth for upstream flank, CNV interval, and downstream flank
        cov_left, left_bp = compute_region_mean_depth(bam_path, chrom, win_start, max(win_start, start - 1), probes_by_chrom)
        cov_target, target_bp = compute_region_mean_depth(bam_path, chrom, start, end, probes_by_chrom)
        cov_right, right_bp = compute_region_mean_depth(bam_path, chrom, end + 1, win_end, probes_by_chrom)

        # Normalise target depth against valid flanking exons and select expected het copy ratio
        baseline, norm_ratio = compute_normalized_copy_ratio(cov_target, cov_left, cov_right, left_bp, right_bp)
        has_baseline = baseline > 0.0 and not math.isnan(norm_ratio)

        # Configure 2x2 grid layout (tall depth bar chart on left, metadata + verdict cards on right).
        expected_ratio = 0.5 if svtype == "DEL" else (1.5 if svtype == "DUP" else 1.0)

        fig = plt.figure(figsize=(12, 6.5), dpi=150)
        gs = fig.add_gridspec(2, 2, width_ratios=[1.8, 1], height_ratios=[1, 1.2], hspace=0.35, wspace=0.25)

        # Colour deletions crimson, duplications navy, and generic CNVs neutral grey.
        sv_color = "#e63946" if svtype == "DEL" else ("#1d3557" if svtype == "DUP" else "#6c757d")
        bg_color = "#f8f9fa"
        fig.patch.set_facecolor("#ffffff")

        # Panel 1: Relative Exonic Depth Profile contrasting target against upstream/downstream flanks.
        ax1 = fig.add_subplot(gs[:, 0])
        regions = ["Upstream Flank", f"CNV Target ({svtype})", "Downstream Flank"]
        depths = [cov_left, cov_target, cov_right]
        ratios = [
            (cov_left / baseline) if (has_baseline and left_bp > 0) else 0.0,
            norm_ratio if has_baseline else 0.0,
            (cov_right / baseline) if (has_baseline and right_bp > 0) else 0.0,
        ]

        # Plot bar profile with reference dashed lines at diploid 1.0x and expected het CNV ratio.
        bar_colors = ["#a8dadc", sv_color, "#a8dadc"]
        bars = ax1.bar(regions, ratios, color=bar_colors, width=0.55, edgecolor="#333333", linewidth=1.2)
        ax1.axhline(1.0, color="#666666", linestyle="--", linewidth=1, label="Diploid Baseline (1.0x ratio)")
        if svtype in ("DEL", "DUP"):
            ax1.axhline(expected_ratio, color=sv_color, linestyle=":", linewidth=1.5, label=f"Expected Het {svtype} Ratio ({expected_ratio:.1f}x)")

        # Distinguish exonic probe-restricted depth from raw genomic window depth on the y-axis label.
        depth_mode_label = "On-Target Exonic" if probes_by_chrom else "Window"
        ax1.set_ylabel(f"Normalized {depth_mode_label} Read-Depth Ratio", fontsize=11, fontweight="bold")
        ax1.set_ylim(0, max(max(ratios) * 1.35, 2.2))
        ax1.set_title(f"Read-Depth Architecture: {chrom}:{start:,}-{end:,}", fontsize=12, fontweight="bold", pad=12)
        ax1.grid(axis="y", linestyle=":", alpha=0.6)
        ax1.legend(loc="upper right", frameon=True, fontsize=9)

        # Label each bar with both normalised ratio and raw mean depth in x-coverage.
        for bar, d, r in zip(bars, depths, ratios):
            yval = bar.get_height()
            r_str = f"{r:.2f}x" if has_baseline else "NA"
            ax1.text(bar.get_x() + bar.get_width() / 2.0, yval + 0.05, f"{r_str}\n({d:.1f}x cov)", ha="center", va="bottom", fontsize=9, fontweight="bold")

        # Panel 2: Clinical & Evidence Metadata Card with colour-coded ACMG tier badge.
        ax2 = fig.add_subplot(gs[0, 1])
        ax2.axis("off")
        badge_text, acmg_badge_color = _format_acmg_badge(acmg)
        ratio_disp = f"{norm_ratio:.2f}x (Observed)" if has_baseline else "NA (Insufficient flank coverage)"

        # Format monospace metadata block for quick visual sign-out during MDT review.
        card_text = (
            f"Sample ID:        {sample_id}\n"
            f"Variant:          {svtype} ({size_bp:,} bp)\n"
            f"Coordinates:      {chrom}:{start:,}-{end:,}\n"
            f"Consensus:        {callers}\n"
            f"Supporting Tools: {call['num_callers']} callers\n"
            f"Depth Ratio:      {ratio_disp}\n"
            f"Target Bases:     {target_bp:,} bp ({depth_mode_label})"
        )
        ax2.text(0.05, 0.95, "Clinical Curation Evidence", fontsize=12, fontweight="bold", transform=ax2.transAxes, va="top")
        ax2.text(0.05, 0.78, card_text, fontsize=9.2, family="monospace", transform=ax2.transAxes, va="top", linespacing=1.35)
        ax2.text(0.05, 0.05, f"[{badge_text}]", fontsize=10.5, fontweight="bold", color=acmg_badge_color, transform=ax2.transAxes)

        # Panel 3: Technical Validation Recommendation (verdict strictly consistent with is_validated).
        ax3 = fig.add_subplot(gs[1, 1])
        ax3.axis("off")
        ax3.set_facecolor(bg_color)

        # Classify technical read-depth concordance (<=0.65x for DEL, >=1.30x for DUP).
        is_validated = has_baseline and (
            (svtype == "DEL" and norm_ratio <= 0.65) or (svtype == "DUP" and norm_ratio >= 1.30)
        )
        # Render an explicit insufficient-flanks, supported, or discordant clinical action banner.
        if not has_baseline:
            status_title = "TECHNICAL EVIDENCE: INSUFFICIENT FLANKS"
            status_color = "#e76f51"
            concordance_line = "• Flanking regions lack sufficient probed coverage for baseline"
            action_line = "Inspect directly in IGV and verify target capture coverage"
        elif is_validated:
            status_title = "TECHNICAL EVIDENCE: SUPPORTED"
            status_color = "#2a9d8f"
            concordance_line = f"• Observed depth ratio ({norm_ratio:.2f}x) concordant with {svtype}"
            action_line = "Proceed to clinical sign-off"
        else:
            status_title = "TECHNICAL EVIDENCE: DISCORDANT / CHECK FLANKS"
            status_color = "#e76f51"
            concordance_line = f"• Observed depth ratio ({norm_ratio:.2f}x) discordant with expected {svtype}"
            action_line = "Inspect in IGV for split reads, mosaicism, or capture artifacts"

        verdict_text = (
            f"Technical Assessment:\n"
            f"{concordance_line}\n"
            f"• Baseline Flanking Depth: {baseline:.1f}x\n"
            f"• Target Region Depth:     {cov_target:.1f}x\n"
            f"• Action: {action_line}"
        )
        ax3.text(0.05, 0.95, status_title, fontsize=10.5, fontweight="bold", color=status_color, transform=ax3.transAxes, va="top")
        ax3.text(0.05, 0.70, verdict_text, fontsize=9, family="sans-serif", transform=ax3.transAxes, va="top", linespacing=1.3)

        # Sanitise filenames for filesystem portability, save PNG card, and close figure to free RAM.
        safe_chrom = re.sub(r"[^A-Za-z0-9._-]", "_", chrom)
        safe_sid = re.sub(r"[^A-Za-z0-9._-]", "_", sample_id)
        img_filename = f"{safe_sid}_{safe_chrom}_{start}_{end}_{svtype}.png"
        img_path = os.path.join(outdir, img_filename)
        plt.savefig(img_path, bbox_inches="tight", dpi=150)
        plt.close(fig)

        summary_rows.append((sample_id, chrom, start, end, svtype, size_bp, callers, acmg, img_path))

    # Write final manifest indexing all rendered fallback infographic PNGs.
    write_summary_tsv(summary_path, summary_rows)


def main():
    """CLI entrypoint that extracts carrier CNVs and renders SeeNV or native fallback infographics."""
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    summary_path = os.path.join(args.outdir, "infographics_summary.tsv")

    # Extract carrier-filtered candidate CNVs; write an empty header-only TSV when none exist
    candidates = extract_candidates(args.vcf, max_calls=args.max_calls, sample_id=args.sample_id)
    if not candidates:
        print(f"[SeeNV Visualizer] No carrier CNV candidates found for {args.sample_id} in {args.vcf}. Exiting.")
        write_summary_tsv(summary_path, [])
        sys.exit(0)
    print(f"[SeeNV Visualizer] Extracted {len(candidates)} carrier candidates for {args.sample_id}.")

    # Prefer official SeeNV binary when installed with a real pre-computed cohort ReferenceDB
    seenv_bin = shutil.which("seenv")
    has_official_ref_db = (
        seenv_bin
        and args.probes
        and args.ref_db
        and os.path.exists(args.ref_db)
        and not os.path.exists(os.path.join(args.ref_db, "cohort_reference_ready.marker"))
    )
    if has_official_ref_db:
        print(f"[SeeNV Visualizer] Official SeeNV binary detected at {seenv_bin}. Running SeeNV pipeline...")
        # Stage sample list and 0-based candidate calls BED for SeeNV invocation
        sample_list = os.path.join(args.outdir, "sample_list.tsv")
        calls_bed = os.path.join(args.outdir, "candidate_calls.bed")
        with open(sample_list, "w", encoding="utf-8") as f:
            f.write(f"{args.sample_id}\t{os.path.abspath(args.bam)}\n")
        with open(calls_bed, "w", encoding="utf-8") as f:
            for c in candidates:
                start0 = max(0, int(c["start"]) - 1)
                f.write(f"{c['chrom']}\t{start0}\t{c['end']}\t{c['svtype']}\t{args.sample_id}\n")

        cmd = [
            seenv_bin, "-p",
            "-i", sample_list,
            "-s", args.probes,
            "-c", calls_bed,
            "-r", args.ref_db,
            "-o", args.outdir,
            "-t", str(args.threads),
        ]
        res = subprocess.run(cmd)
        if res.returncode == 0:
            # Always emit mandatory infographics_summary.tsv when official SeeNV succeeds (AUD-045)
            # Search recursively because SeeNV may write PNGs inside sample subdirectories
            rendered_pngs = sorted(glob.glob(os.path.join(args.outdir, "**", "*.png"), recursive=True))
            promoted_pngs = []
            # Promote nested PNGs to outdir root so Nextflow publishDir globbing captures every card
            for p in rendered_pngs:
                if os.path.dirname(os.path.abspath(p)) != os.path.abspath(args.outdir):
                    dst = os.path.join(args.outdir, os.path.basename(p))
                    if not os.path.exists(dst):
                        shutil.copy2(p, dst)
                    promoted_pngs.append(dst)
                else:
                    promoted_pngs.append(p)
            rendered_pngs = promoted_pngs
            # Map each candidate call to its corresponding rendered PNG filename
            summary_rows = []
            for idx, c in enumerate(candidates):
                matched_img = next(
                    (p for p in rendered_pngs if str(c["start"]) in os.path.basename(p) or str(max(0, c["start"] - 1)) in os.path.basename(p)),
                    rendered_pngs[idx] if idx < len(rendered_pngs) else "seenv_rendered",
                )
                summary_rows.append((
                    args.sample_id, c["chrom"], c["start"], c["end"], c["svtype"],
                    c["size"], c["callers"] or "Consensus", c["acmg_class"] or "NA", matched_img,
                ))
            write_summary_tsv(summary_path, summary_rows)
            print("[SeeNV Visualizer] Official SeeNV infographic rendering complete.")
            return

    # Fall back to the native target-aware matplotlib infographic renderer
    print("[SeeNV Visualizer] Rendering clinical infographic cards via native target-aware engine...")
    render_fallback_infographics(candidates, args.bam, args.sample_id, args.outdir, args.probes)
    print(f"[SeeNV Visualizer] Generated infographics successfully in {args.outdir}/")


if __name__ == "__main__":
    main()
