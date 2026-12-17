#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/**
 * MODULE: modules-igv.nf
 *
 * Implements headless, zero-data-retention IGV report generation using
 * Broad Institute's igv-reports tool.
 *
 * Generates standalone, self-contained HTML reports with embedded igv.js
 * that can be opened in any web browser completely offline.
 *
 * Clinical safety invariants (AUD-044):
 *   - Defensively subsets multi-sample cohort VCFs to strictly alt-carrier
 *     variants for `sample_id` so one patient's CNVs are never overlaid on
 *     another patient's BAM.
 *   - Handles BGZF-compressed .vcf.gz properly (never raw `grep` on binary .gz).
 *   - Clamps coordinates safely (`pos >= 1`, `end >= pos`) and fails loudly
 *     on `create_report` errors instead of emitting fake warning HTML.
 */

/**
 * Generates an offline, standalone HTML IGV report for a single sample using `create_report`.
 * Extracts strictly alternate-allele carrier variants for `sample_id` (preventing cross-patient
 * BAM/VCF overlays), clamps coordinates, and splits megabase CNVs exceeding `igv_max_span_bp`
 * into left/right breakpoint windows so embedded HTML stays memory-safe.
 * Emits: `report` tuple `(sample_id, <sample_id>_igv_report.html)`.
 */
process GENERATE_IGV_REPORT {
    tag "${sample_id}"
    label 'igv_reports'
    publishDir "${params.outdir}/igv_reports", mode: params.get('publish_dir_mode', 'copy')

    input:
    // Per-sample VCF (single- or multi-sample), coordinate-sorted BAM/BAI, and reference FASTA/FAI
    tuple val(sample_id), path(vcf), path(bam), path(bai)
    path fasta
    path fasta_fai

    output:
    tuple val(sample_id), path("${sample_id}_igv_report.html"), emit: report

    script:
    // Flanking read window (bp) around each locus and maximum span before splitting into breakpoint pairs
    def flank_bp    = (params.get('igv_flanking', null) != null) ? (params.igv_flanking as int) : 10000
    def max_span_bp = (params.get('igv_max_span_bp', null) != null) ? (params.igv_max_span_bp as int) : 200000
    """
    #!/bin/bash
    set -euo pipefail

    # 1. Extract strictly carrier-only variants for ${sample_id} from plain or .vcf.gz input,
    #    clamping coordinates to valid 1-based genomic bounds (pos >= 1, end >= pos), and
    #    splitting CNVs exceeding igv_max_span_bp (default 200 kb) into left/right breakpoint
    #    windows so standalone HTML embedding cannot trigger multi-hundred-MB OOMs.
    n_calls=\$(python3 - "${vcf}" "${sample_id}" "${sample_id}.carrier_only.vcf" "${max_span_bp}" << 'PYEOF'
import gzip
import sys

in_path, target_sid, out_path = sys.argv[1], sys.argv[2], sys.argv[3]
max_span_bp = int(sys.argv[4])
# Transparently read plain VCF or BGZF/gzipped VCF inputs
opener = gzip.open if in_path.endswith(".gz") else open

def strip_md(s):
    # Normalise duplicate-marked sample IDs (ending in .md) when matching VCF header columns
    return s[:-3] if s.endswith(".md") else s

def is_alt_carrier(fmt_str, sample_val):
    # Return True only if this sample carries a non-reference alternate allele at this locus
    if not sample_val:
        return False
    fmt_keys = fmt_str.split(":")
    vals = sample_val.split(":")
    fmt_map = dict(zip(fmt_keys, vals))
    gt = fmt_map.get("GT", "").strip()
    if gt and gt not in (".", "./.", ".|."):
        sep = "/" if "/" in gt else ("|" if "|" in gt else None)
        toks = [t.strip() for t in (gt.split(sep) if sep else [gt]) if t.strip()]
        if toks and all(t == "0" for t in toks):
            return False
        if any(t.isdigit() and int(t) > 0 for t in toks):
            return True
        if any(t != "." for t in toks):
            return False
    # Fallback for SURVIVOR-style cohort VCFs where GT is missing but TY indicates call
    ty = fmt_map.get("TY", "").strip().upper()
    if ty and ty not in ("NAN", ".", "0", "0/0", ""):
        return True
    return False

target_clean = strip_md(target_sid)
sample_idx = None
multi_sample = False
kept = 0

with opener(in_path, "rt", encoding="utf-8", errors="replace") as fin, open(out_path, "w", encoding="utf-8") as fout:
    for line in fin:
        if line.startswith("##"):
            fout.write(line)
            continue
        if line.startswith("#CHROM"):
            # Declare custom breakpoint-split INFO tags before emitting the single-sample header
            if max_span_bp > 0:
                fout.write('##INFO=<ID=ORIG_POS,Number=1,Type=Integer,Description="Original 1-based start before IGV large-CNV breakpoint window split">\\n')
                fout.write('##INFO=<ID=ORIG_END,Number=1,Type=Integer,Description="Original 1-based end before IGV large-CNV breakpoint window split">\\n')
                fout.write('##INFO=<ID=ORIG_SVLEN,Number=1,Type=Integer,Description="Original span (bp) before IGV large-CNV breakpoint window split">\\n')
                fout.write('##INFO=<ID=BP_SIDE,Number=1,Type=String,Description="Breakpoint window side (LEFT or RIGHT) for CNVs exceeding igv_max_span_bp">\\n')
            cols = line.rstrip("\\r\\n").split("\\t")
            samples = cols[9:]
            multi_sample = len(samples) > 1
            for i, s in enumerate(samples):
                if s == target_sid or strip_md(s) == target_clean:
                    sample_idx = i
                    break
            if sample_idx is not None:
                fout.write("\\t".join(cols[:9] + [samples[sample_idx]]) + "\\n")
            elif not multi_sample:
                fout.write(line)
            else:
                # Target sample absent from multi-sample cohort VCF -> emit 0 variants (never mix patients!)
                fout.write("\\t".join(cols[:9] + [target_sid]) + "\\n")
            continue

        if not line.strip():
            continue
        parts = line.rstrip("\\r\\n").split("\\t")
        if len(parts) < 8:
            continue

        # Enforce strict carrier-only subsetting so unrelated cohort calls are excluded
        if multi_sample:
            if sample_idx is None or len(parts) <= 9 + sample_idx:
                continue
            if not is_alt_carrier(parts[8], parts[9 + sample_idx]):
                continue
            out_parts = parts[:9] + [parts[9 + sample_idx]]
        elif sample_idx is not None and len(parts) > 9 + sample_idx:
            if not is_alt_carrier(parts[8], parts[9 + sample_idx]):
                continue
            out_parts = parts[:9] + [parts[9 + sample_idx]]
        else:
            out_parts = parts

        # Clamp 1-based POS >= 1 and INFO/END >= POS to prevent negative/invalid flanking ranges
        try:
            pos = max(1, int(out_parts[1]))
        except ValueError:
            continue
        out_parts[1] = str(pos)
        info_tokens = out_parts[7].split(";") if out_parts[7] not in ("", ".") else []
        fixed_info = []
        end_pos = pos
        for tok in info_tokens:
            if tok.startswith("END="):
                try:
                    ev = max(pos, int(tok.split("=", 1)[1]))
                    end_pos = ev
                    fixed_info.append(f"END={ev}")
                except ValueError:
                    fixed_info.append(tok)
            else:
                fixed_info.append(tok)

        # Split oversized CNVs into compact LEFT and RIGHT breakpoint records to bound HTML memory
        span_bp = end_pos - pos
        if max_span_bp > 0 and span_bp > max_span_bp:
            base_id = out_parts[2] if out_parts[2] not in ("", ".") else f"{out_parts[0]}_{pos}_{end_pos}"
            non_end = [t for t in fixed_info if not t.startswith("END=")]
            for side, bp_coord in (("LEFT", pos), ("RIGHT", end_pos)):
                bp_parts = list(out_parts)
                bp_parts[1] = str(bp_coord)
                bp_parts[2] = f"{base_id}_{side}_BP"
                bp_info = non_end + [
                    f"END={bp_coord}",
                    f"ORIG_POS={pos}",
                    f"ORIG_END={end_pos}",
                    f"ORIG_SVLEN={span_bp}",
                    f"BP_SIDE={side}",
                ]
                bp_parts[7] = ";".join(bp_info)
                fout.write("\\t".join(bp_parts) + "\\n")
                kept += 1
        else:
            out_parts[7] = ";".join(fixed_info) if fixed_info else "."
            fout.write("\\t".join(out_parts) + "\\n")
            kept += 1

print(kept)
PYEOF
)

    # 2. Render the standalone IGV HTML when carrier calls exist; otherwise emit a clean empty-state page
    if [ "\${n_calls}" -gt 0 ]; then
        create_report "${sample_id}.carrier_only.vcf" \\
            --fasta "${fasta}" \\
            --tracks "${bam}" \\
            --flanking ${flank_bp} \\
            --output "${sample_id}_igv_report.html" \\
            --standalone
        # Fail loudly if igv-reports exits cleanly but writes a zero-byte HTML report
        if [ ! -s "${sample_id}_igv_report.html" ]; then
            echo "ERROR: create_report produced empty HTML for ${sample_id} (\${n_calls} carrier variants)." >&2
            exit 1
        fi
    else
        echo "<html><body><h3>No CNV calls to display for ${sample_id}</h3></body></html>" > "${sample_id}_igv_report.html"
    fi
    """

    stub:
    """
    # Create an empty HTML placeholder for Nextflow -stub-run checks
    touch ${sample_id}_igv_report.html
    """
}
