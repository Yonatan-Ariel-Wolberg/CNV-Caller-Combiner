#!/usr/bin/env python3
"""
summarize_results.py

Results aggregator for CNV-Caller-Combiner.
Scans the pipeline output directory, tallies ACMG clinical classifications using
RFC-4180-safe csv.DictReader parsing, pairs every tier count with its exact source file,
deduplicates per-sample pathogenic variant counts, ranks candidate pathogenic genes
by recurrence, and generates CLINICAL_SUMMARY_REPORT.md.
"""

import argparse
import csv
import datetime
import re
import sys
from collections import Counter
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

_INVALID_GENE_TOKENS = {"", ".", "-", "NA", "NAN", "NONE", "<NA>"}


def _detect_delimiter(sample_line: str, path: Path) -> str:
    if path.suffix.lower() == ".tsv" or "\t" in sample_line:
        return "\t"
    return ","


def _find_col(fieldnames, candidates):
    lookup = {c.strip().lower(): c for c in (fieldnames or []) if c}
    for cand in candidates:
        if cand in lookup:
            return lookup[cand]
    return None


def summarize_acmg_files(outdir: Path) -> dict:
    tier_best = {
        tier: (-1, None, Counter(), {})
        for tier in ("ACMG_5", "ACMG_4", "ACMG_4_5", "ACMG_3", "ACMG_2", "ACMG_1", "ACMG_NA")
    }

    # Search for stratified TSVs/CSVs (supports both ACMG_4_5 and ACMG4_5 naming styles)
    files = sorted(set(list(outdir.rglob("*ACMG*.tsv")) + list(outdir.rglob("*ACMG*.csv"))))
    tier_patterns = [
        ("ACMG_4_5", ("ACMG_4_5", "ACMG4_5")),
        ("ACMG_5",   ("ACMG_5",   "ACMG5")),
        ("ACMG_4",   ("ACMG_4",   "ACMG4")),
        ("ACMG_3",   ("ACMG_3",   "ACMG3")),
        ("ACMG_2",   ("ACMG_2",   "ACMG2")),
        ("ACMG_1",   ("ACMG_1",   "ACMG1")),
        ("ACMG_NA",  ("ACMG_NA",  "ACMGNA")),
    ]

    for fpath in files:
        stem = fpath.stem.upper()
        tier = None
        for canonical_tier, aliases in tier_patterns:
            if any(alias in stem for alias in aliases):
                tier = canonical_tier
                break
        if not tier:
            continue

        try:
            with open(fpath, "r", encoding="utf-8", errors="replace", newline="") as fh:
                first_line = fh.readline()
                if not first_line.strip():
                    continue
                delim = _detect_delimiter(first_line, fpath)
                fh.seek(0)
                reader = csv.DictReader(fh, delimiter=delim)
                if not reader.fieldnames:
                    continue

                gene_col = _find_col(reader.fieldnames, ["overlapped_genes", "gene_name", "genes", "gene", "symbol", "annotsv_genes"])
                sample_col = _find_col(reader.fieldnames, ["sample", "sampleid", "sample_id", "samples"])
                chrom_col = _find_col(reader.fieldnames, ["chrom", "sv_chrom", "chr"])
                pos_col = _find_col(reader.fieldnames, ["pos", "sv_start", "start"])
                end_col = _find_col(reader.fieldnames, ["end", "sv_end"])
                type_col = _find_col(reader.fieldnames, ["svtype", "sv_type", "cnv_type", "type"])

                count = 0
                file_genes = Counter()
                file_sample_keys = {}

                for row in reader:
                    if not any(str(v or "").strip() for v in row.values()):
                        continue
                    first_val = str(next(iter(row.values()), "") or "").strip()
                    if first_val.startswith("#"):
                        continue
                    count += 1

                    if tier in ("ACMG_5", "ACMG_4", "ACMG_4_5"):
                        if gene_col:
                            raw_g = str(row.get(gene_col, "") or "")
                            row_genes = {
                                g.strip()
                                for g in re.split(r"[;,|]+", raw_g)
                                if g.strip() and g.strip().upper() not in _INVALID_GENE_TOKENS
                            }
                            for g in row_genes:
                                file_genes[g] += 1
                        if sample_col:
                            s = str(row.get(sample_col, "") or "").strip()
                            if s:
                                vkey = (
                                    str(row.get(chrom_col, "") if chrom_col else ""),
                                    str(row.get(pos_col, "") if pos_col else count),
                                    str(row.get(end_col, "") if end_col else ""),
                                    str(row.get(type_col, "") if type_col else ""),
                                )
                                file_sample_keys.setdefault(s, set()).add(vkey)

                prev_count, _, _, _ = tier_best[tier]
                if count > prev_count:
                    tier_best[tier] = (count, str(fpath), file_genes, file_sample_keys)
        except Exception as _exc:
            _cnv_log_suppressed("summarize_results.py:summarize_acmg_files", _exc)

    summary = {
        "ACMG_5": max(0, tier_best["ACMG_5"][0]),
        "ACMG_4": max(0, tier_best["ACMG_4"][0]),
        "ACMG_4_5": max(0, tier_best["ACMG_4_5"][0]),
        "ACMG_3": max(0, tier_best["ACMG_3"][0]),
        "ACMG_2": max(0, tier_best["ACMG_2"][0]),
        "ACMG_1": max(0, tier_best["ACMG_1"][0]),
        "ACMG_NA": max(0, tier_best["ACMG_NA"][0]),
        "total": 0,
        "pathogenic_genes": set(),
        "pathogenic_gene_counts": Counter(),
        "sample_counts": {},
        "files_found": {},
    }

    for tier, (cnt, best_path, _, _) in tier_best.items():
        if best_path is not None:
            summary["files_found"][tier] = best_path

    summary["total"] = sum(
        summary[t] for t in ("ACMG_5", "ACMG_4", "ACMG_3", "ACMG_2", "ACMG_1", "ACMG_NA")
    )

    # Deduplicate pathogenic genes & per-sample counts cleanly: prefer combined ACMG_4_5 if present,
    # otherwise union ACMG_5 and ACMG_4 without double-counting identical variants.
    dedup_sample_sets = {}
    if tier_best["ACMG_4_5"][1] is not None:
        sources = [tier_best["ACMG_4_5"]]
    else:
        sources = [tier_best["ACMG_5"], tier_best["ACMG_4"]]

    for _, path_found, genes_ctr, sample_sets in sources:
        if path_found is None:
            continue
        summary["pathogenic_gene_counts"].update(genes_ctr)
        for s, vkeys in sample_sets.items():
            dedup_sample_sets.setdefault(s, set()).update(vkeys)

    summary["pathogenic_genes"] = set(summary["pathogenic_gene_counts"].keys())
    summary["sample_counts"] = {s: len(vkeys) for s, vkeys in dedup_sample_sets.items()}
    return summary


def main():
    parser = argparse.ArgumentParser(
        description="Aggregate and summarize CNV-Caller-Combiner output results."
    )
    parser.add_argument(
        "--results-dir", "-r",
        required=True,
        help="Directory containing the pipeline results (e.g. /path/to/outdir/balanced)."
    )
    parser.add_argument(
        "--output", "-o",
        default=None,
        help="Path to save the Markdown summary report (default: <results-dir>/CLINICAL_SUMMARY_REPORT.md)."
    )
    args = parser.parse_args()

    results_dir = Path(args.results_dir).resolve()
    if not results_dir.is_dir():
        sys.stderr.write(f"Error: Results directory does not exist: {results_dir}\n")
        sys.exit(1)

    print(f"Analyzing pipeline results in: {results_dir} ...")
    summary = summarize_acmg_files(results_dir)

    out_file = Path(args.output) if args.output else (results_dir / "CLINICAL_SUMMARY_REPORT.md")
    now_str = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")

    report_lines = [
        "# CNV-Caller-Combiner: Executive Summary Report",
        "",
        f"**Run Directory:** `{results_dir}`  ",
        f"**Date Generated:** `{now_str}`  ",
        f"**Total Classified Rare Calls (Classes 1-5 + NA):** **{summary['total']}**  ",
        "",
        "---",
        "",
        "## 1. Clinical ACMG Classification Breakdown",
        "",
        "The cohort consensus variants were filtered and stratified into standard clinical tiers according to ACMG/ClinGen guidelines:",
        "",
        "| ACMG Tier | Clinical Significance | Variant Count | Key File Location |",
        "| :--- | :--- | :--- | :--- |",
        f"| **ACMG Class 5** | 🔴 **Pathogenic** | **{summary['ACMG_5']}** | `{summary['files_found'].get('ACMG_5', 'Pending / Under Process')}` |",
        f"| **ACMG Class 4** | 🟠 **Likely Pathogenic** | **{summary['ACMG_4']}** | `{summary['files_found'].get('ACMG_4', 'Pending / Under Process')}` |",
        f"| **ACMG Classes 4 & 5** | 🚨 **High-Confidence Diagnostic** | **{summary['ACMG_4_5']}** | `{summary['files_found'].get('ACMG_4_5', 'Pending / Under Process')}` |",
        f"| **ACMG Class 3** | 🟡 **Variant of Uncertain Significance (VUS)** | **{summary['ACMG_3']}** | `{summary['files_found'].get('ACMG_3', 'Pending / Under Process')}` |",
        f"| **ACMG Class 2** | 🟢 Likely Benign | {summary['ACMG_2']} | `{summary['files_found'].get('ACMG_2', 'Pending / Under Process')}` |",
        f"| **ACMG Class 1** | ⚪ Benign | {summary['ACMG_1']} | `{summary['files_found'].get('ACMG_1', 'Pending / Under Process')}` |",
        f"| **ACMG Class NA** | Unclassified / Novel | {summary['ACMG_NA']} | `{summary['files_found'].get('ACMG_NA', 'Pending / Under Process')}` |",
        "",
        "---",
        "",
        "## 2. Top Pathogenic Candidate Genes Affected (Ranked by Recurrence)",
        "",
    ]

    if summary["pathogenic_gene_counts"]:
        ranked_genes = sorted(
            summary["pathogenic_gene_counts"].items(),
            key=lambda kv: (-kv[1], kv[0]),
        )[:25]
        report_lines.append(
            f"Identified **{len(summary['pathogenic_genes'])}** unique genes across "
            f"**{len(summary['sample_counts'])}** carrier samples in pathogenic/likely-pathogenic loci:"
        )
        report_lines.append("")
        report_lines.append(", ".join([f"`{g}` ({n})" for g, n in ranked_genes]))
        if len(summary["pathogenic_genes"]) > 25:
            report_lines.append(f"\n*(and {len(summary['pathogenic_genes']) - 25} more...)*")
        report_lines.append("")
    else:
        report_lines.append("*(No pathogenic genes identified or annotation step in progress)*\n")

    report_lines.extend([
        "---",
        "",
        "## 3. How to View Your Results",
        "",
        "1. **In Microsoft Excel or LibreOffice**:",
        f"   - Open the primary high-confidence file: `{summary['files_found'].get('ACMG_4_5', 'consensus_acmg_reports/*_Rare_CNVs_ACMG4_5.csv')}`",
        "2. **In IGV (Integrative Genomics Viewer)**:",
        f"   - Load the refined consensus VCF: `{results_dir}/consensus_refined/*.vcf.gz`",
        f"   - Load your patient BAM: `{results_dir}/../converted_bams/*.bam`",
        "3. **In Web Browser**:",
        f"   - Open the interactive MultiQC report: `{results_dir}/multiqc_report.html`",
        "",
        "---",
        "*Report generated automatically by CNV-Caller-Combiner.*",
    ])

    report_text = "\n".join(report_lines)
    with open(out_file, "w", encoding="utf-8") as f:
        f.write(report_text + "\n")

    print(f"Summary report successfully written to: {out_file}\n")
    print("=" * 60)
    print(f"  Pathogenic Variants (Class 5):        {summary['ACMG_5']}")
    print(f"  Likely Pathogenic (Class 4):          {summary['ACMG_4']}")
    print(f"  Combined Pathogenic Tier (Class 4/5): {summary['ACMG_4_5']}")
    print(f"  Variants of Uncertain Sig (Class 3):  {summary['ACMG_3']}")
    print("=" * 60)


if __name__ == "__main__":
    __import__("sys").exit(_cnv_run_diag(main, "summarize_results.py"))
