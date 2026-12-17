#!/usr/bin/env python3
"""
annotate_strvctvre.py
=====================
Annotates CNV calls (AnnotSV TSV or CNV TSV/CSV) with StrVCTVRE deleteriousness scores
(Sharo et al., Am J Hum Genet 2021) using strict bilateral reciprocal overlap (>= 50%)
and SVTYPE matching (DEL<->DEL/LOSS, DUP<->DUP/GAIN).

StrVCTVRE scores range from 0.0 (benign) to 1.0 (highly pathogenic):
  - Score >= 0.58: 83% sensitivity at 95% specificity for pathogenic exonic SVs.
  - Score >= 0.80: High-confidence pathogenic structural variant.
"""

import argparse
import gzip
import math
import os
import shutil
import subprocess
import sys
import tempfile
import numpy as np
import pandas as pd
# Allow optional pysam import so CLI-only scoring still runs when tabix is unused.
try:
    import pysam
except ImportError:
    pysam = None


# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
except Exception:
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        """Fallback suppressed-exception logger when lib.error_handling is unavailable."""
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        """Fallback entrypoint wrapper executing fn directly when diagnostics are unavailable."""
        return fn() or 0
# ---------------------------------------------------------------------------


def parse_args():
    """Parse CLI arguments for tabix lookup and optional dynamic StrVCTVRE scoring."""
    parser = argparse.ArgumentParser(description="Annotate CNVs with StrVCTVRE deleteriousness scores.")
    parser.add_argument("--input", "-i", required=True, help="Input AnnotSV TSV or CNV TSV/CSV.")
    parser.add_argument("--output", "-o", required=True, help="Output TSV path with StrVCTVRE annotations.")
    parser.add_argument("--strvctvre-tabix", "-s", default=None, help="Path to precomputed StrVCTVRE tabix TSV (.tsv.gz).")
    parser.add_argument("--strvctvre-script", default=None, help="Optional path to StrVCTVRE.py (or strvctvre CLI) for dynamic Random Forest scoring of novel exonic CNVs.")
    parser.add_argument("--phylop-bw", default=None, help="Optional path to UCSC phyloP100way bigWig (e.g. hg38.phyloP100way.bw) used with --strvctvre-script.")
    parser.add_argument("--strvctvre-python", default=None, help="Optional Python interpreter to execute --strvctvre-script (defaults to current sys.executable).")
    parser.add_argument("--genome-build", default="GRCh38", choices=["GRCh38", "GRCh37", "hg38", "hg19"])
    parser.add_argument("--min-recip-overlap", type=float, default=0.50, help="Minimum bilateral reciprocal overlap (default: 0.50).")
    return parser.parse_args()


def _normalize_svtype(sv_type):
    """Map DEL/LOSS and DUP/GAIN strings (with optional angle brackets) to canonical SV types."""
    s = str(sv_type or "").strip().upper().replace("<", "").replace(">", "")
    # Normalise AnnotSV and VCF symbolic polarity tokens so DEL/DUP matches are exact.
    if "DEL" in s or s == "LOSS":
        return "DEL"
    if "DUP" in s or s == "GAIN":
        return "DUP"
    return s or "CNV"


def _sniff_delimiter(path):
    """Detect tab vs comma delimiter across .tsv, .txt, .bed, .csv, and .gz inputs."""
    lower = str(path).lower()
    # Trust standard tabular genomic extensions immediately without opening the file.
    if lower.endswith((".tsv", ".tsv.gz", ".bed", ".bed.gz")) or ".tsv." in lower:
        return "\t"
    opener = gzip.open if lower.endswith(".gz") else open
    # Inspect the first non-blank line to disambiguate .txt or generic tabular files.
    try:
        with opener(path, "rt", encoding="utf-8-sig", errors="replace") as fh:
            for line in fh:
                s = line.strip()
                if s:
                    if "\t" in line and line.count("\t") >= line.count(","):
                        return "\t"
                    if "," in line:
                        return ","
                    break
    except OSError:
        pass
    # Fall back to extension-based default if sniffing fails.
    return "," if lower.endswith((".csv", ".csv.gz")) else "\t"


def lookup_strvctvre_tabix(tabix_obj, chrom, start, end, sv_type, min_recip_overlap=0.50):
    """
    Query StrVCTVRE tabix file for variants satisfying bilateral reciprocal overlap
    (min(ro1, ro2) >= min_recip_overlap) and SVTYPE compatibility, returning the maximum
    deleteriousness score in [0.0, 1.0]. Supports both 4-column (chrom, start, end, score)
    and 5+-column (chrom, start, end, svtype, score) tabix BED/TSV files.
    """
    if tabix_obj is None:
        return np.nan
    # Validate finite numeric coordinates before converting to integer tabix bounds.
    try:
        q_start_f = float(start)
        q_end_f = float(end)
        if not (math.isfinite(q_start_f) and math.isfinite(q_end_f)):
            return np.nan
        q_start = int(q_start_f)
        q_end = int(q_end_f)
    except (ValueError, TypeError, OverflowError):
        return np.nan
    # Convert 1-based VCF/AnnotSV POS to 0-based half-open BED start for exact tabix overlap.
    q_start0 = max(0, q_start - 1)
    if q_end <= q_start0:
        return np.nan

    # Prepare both chr-prefixed and bare contig names to bridge GRCh38/hg38 tabix naming differences.
    q_len = max(1, q_end - q_start0)
    chrom_str = str(chrom).strip()
    chrom_clean = chrom_str[3:] if chrom_str.lower().startswith("chr") else chrom_str
    queries = [chrom_str, f"chr{chrom_clean}" if chrom_str == chrom_clean else chrom_clean]
    cand_type = _normalize_svtype(sv_type)

    max_score = np.nan
    for qchr in queries:
        try:
            for row in tabix_obj.fetch(qchr, q_start0, q_end):
                fields = row.strip().split("\t")
                # Require at least chrom, start, end, and score columns.
                if len(fields) < 4:
                    continue
                try:
                    r_start_f = float(fields[1])
                    r_end_f = float(fields[2])
                    if not (math.isfinite(r_start_f) and math.isfinite(r_end_f)):
                        continue
                    r_start = int(r_start_f)
                    r_end = int(r_end_f)
                except (ValueError, TypeError, OverflowError):
                    continue
                # Enforce strict bilateral reciprocal overlap on half-open intervals.
                r_len = max(1, r_end - r_start)
                ov_len = min(q_end, r_end) - max(q_start0, r_start)
                if ov_len <= 0:
                    continue
                ro1 = ov_len / float(q_len)
                ro2 = ov_len / float(r_len)
                if min(ro1, ro2) < float(min_recip_overlap):
                    continue

                score = np.nan
                if len(fields) == 4:
                    # 4-column untyped BED: chrom, start, end, score (accept strictly [0, 1]).
                    try:
                        fv = float(fields[3])
                        if math.isfinite(fv) and 0.0 <= fv <= 1.0:
                            score = fv
                    except ValueError:
                        continue
                else:
                    # 5+-column typed BED/TSV: chrom, start, end, svtype, score.
                    rec_type = _normalize_svtype(fields[3])
                    # Block DEL-vs-DUP cross-matching while allowing generic CNV/SV records.
                    type_ok = (
                        rec_type == cand_type
                        or rec_type in ("CNV", "SV")
                        or cand_type in ("CNV", "SV")
                    )
                    if not type_ok:
                        continue
                    try:
                        fv = float(fields[4])
                        if math.isfinite(fv) and 0.0 <= fv <= 1.0:
                            score = fv
                    except ValueError:
                        continue

                # Retain the highest deleteriousness score among all qualifying overlaps.
                if not np.isnan(score) and (np.isnan(max_score) or score > max_score):
                    max_score = score
            # Stop searching alternate contig prefixes once a valid score is found.
            if not np.isnan(max_score):
                break
        except (ValueError, KeyError):
            # Ignore contigs absent from the tabix index and try the alternate prefix.
            continue

    return max_score


def _norm_chrom_chr(chrom):
    """Normalise contig labels to 'chr'-prefixed form expected by StrVCTVRE BED input."""
    s = str(chrom or "").strip()
    if not s:
        return ""
    return s if s.lower().startswith("chr") else f"chr{s}"


def score_via_strvctvre_cli(
    intervals,
    strvctvre_script,
    genome_build="GRCh38",
    phylop_bw=None,
    python_bin=None,
):
    """
    Dynamically score unique (chrom_chr, start0, end, DEL|DUP) intervals by invoking
    StrVCTVRE.py (Sharo et al., AJHG 2022) on a temporary 4-column BED file.
    Returns dict: (chrom_chr, start0, end, svtype) -> float score in [0.0, 1.0].
    """
    if not intervals or not strvctvre_script:
        return {}
    # Resolve bare command names on PATH if an explicit file path was not supplied.
    if not os.path.exists(strvctvre_script):
        exe = shutil.which(strvctvre_script)
        if not exe:
            raise FileNotFoundError(f"StrVCTVRE script/executable not found: {strvctvre_script}")
        strvctvre_script = exe

    # Standardise UCSC aliases (hg38/hg19) to StrVCTVRE's expected GRCh38/GRCh37 labels.
    build_arg = "GRCh38" if str(genome_build).lower() in ("grch38", "hg38") else "GRCh37"
    score_map = {}

    # Run StrVCTVRE in an isolated temporary directory so parallel Nextflow tasks never collide.
    with tempfile.TemporaryDirectory(prefix="strvctvre_cli_") as tmpdir:
        in_bed = os.path.join(tmpdir, "strvctvre_in.bed")
        out_bed = os.path.join(tmpdir, "strvctvre_out.bed")
        written = 0
        # Emit only valid, positive-length DEL/DUP intervals sorted deterministically.
        with open(in_bed, "w", encoding="utf-8") as fh:
            for chrom_chr, s0, e, svt in sorted(intervals):
                if svt not in ("DEL", "DUP"):
                    continue
                if e <= s0:
                    continue
                fh.write(f"{chrom_chr}\t{s0}\t{e}\t{svt}\n")
                written += 1
        if written == 0:
            return {}

        # Invoke Python scripts through the designated interpreter and binaries directly.
        if str(strvctvre_script).endswith(".py"):
            cmd = [python_bin or sys.executable, strvctvre_script]
        else:
            cmd = [strvctvre_script]
        cmd.extend(["-i", in_bed, "-o", out_bed, "-f", "bed", "-a", build_arg])
        # Attach phyloP100way conservation track when provided for dynamic Random Forest scoring.
        if phylop_bw:
            if not os.path.exists(phylop_bw):
                raise FileNotFoundError(f"StrVCTVRE phyloP bigWig not found: {phylop_bw}")
            cmd.extend(["-p", phylop_bw])

        # Execute from StrVCTVRE's install directory so its relative data assets load cleanly.
        cwd = os.path.dirname(os.path.abspath(strvctvre_script)) if str(strvctvre_script).endswith(".py") else None
        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, cwd=cwd, timeout=1800)
        if res.returncode != 0:
            raise RuntimeError(
                f"StrVCTVRE CLI failed (exit {res.returncode}): {res.stderr.strip() or res.stdout.strip()}"
            )
        if not os.path.exists(out_bed):
            raise FileNotFoundError(f"StrVCTVRE CLI exited 0 but did not produce {out_bed}")

        # Parse scored BED output back into a (chrom, start0, end, svtype) -> max_score lookup.
        with open(out_bed, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if not line.strip() or line.startswith("#") or line.lower().startswith("chrom\t"):
                    continue
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) < 5:
                    continue
                c_key = _norm_chrom_chr(fields[0])
                try:
                    s0 = int(float(fields[1]))
                    e = int(float(fields[2]))
                except ValueError:
                    continue
                svt = _normalize_svtype(fields[3])
                # StrVCTVRE appends the score in column 5 (0-indexed 4) or last numeric column.
                sc_val = np.nan
                for tok in (fields[4], fields[-1]):
                    try:
                        fv = float(tok)
                        if math.isfinite(fv) and 0.0 <= fv <= 1.0:
                            sc_val = fv
                            break
                    except ValueError:
                        continue
                # Retain the maximum valid score if duplicate interval rows are emitted.
                if not np.isnan(sc_val):
                    key = (c_key, s0, e, svt)
                    if key not in score_map or sc_val > score_map[key]:
                        score_map[key] = sc_val
    return score_map


def main():
    """Annotate input CNV/AnnotSV rows with precomputed tabix and/or dynamic StrVCTVRE scores."""
    args = parse_args()

    # Open optional precomputed tabix score database and fail fast if the path or pysam is missing.
    tabix_obj = None
    if args.strvctvre_tabix:
        if not os.path.exists(args.strvctvre_tabix):
            sys.exit(f"ERROR: Specified --strvctvre-tabix file does not exist: {args.strvctvre_tabix}")
        if pysam is None:
            sys.exit("ERROR: pysam is required to read --strvctvre-tabix.")
        try:
            tabix_obj = pysam.TabixFile(args.strvctvre_tabix)
            print(f"[INFO] Opened StrVCTVRE tabix database at {args.strvctvre_tabix}")
        except Exception as e:
            sys.exit(f"ERROR: Could not open StrVCTVRE tabix file {args.strvctvre_tabix}: {e}")
    # Auto-resolve container-bundled StrVCTVRE CLI when --phylop-bw is supplied without --strvctvre-script.
    resolved_strv_script = args.strvctvre_script
    if not resolved_strv_script and args.phylop_bw:
        for cand in (
            shutil.which("strvctvre"),
            "/opt/StrVCTVRE/StrVCTVRE.py",
            os.path.join(os.environ.get("STRVCTVRE_HOME", ""), "StrVCTVRE.py") if os.environ.get("STRVCTVRE_HOME") else None,
        ):
            if cand and os.path.exists(cand):
                resolved_strv_script = cand
                break

    # Emit NaN rather than fabricating placeholder scores when neither backend is configured.
    if not args.strvctvre_tabix and not resolved_strv_script:
        print("[INFO] No --strvctvre-tabix or containerised StrVCTVRE CLI + --phylop-bw active; StrVCTVRE_score will be recorded as NaN (strict anti-synthesis policy).")

    # Read input table with UTF-8 BOM tolerance and detected delimiter.
    sep = _sniff_delimiter(args.input)
    try:
        df = pd.read_csv(args.input, sep=sep, encoding="utf-8-sig", low_memory=False)
    except Exception as e:
        sys.exit(f"Failed to read {args.input}: {e}")

    # Preserve schema compatibility on empty input tables by emitting an empty StrVCTVRE_score column.
    if df.empty:
        df["StrVCTVRE_score"] = []
        df.to_csv(args.output, sep="\t", index=False)
        return

    # Auto-detect coordinate and SVTYPE column names across AnnotSV and generic CNV tables.
    chrom_col = next((c for c in ["SV_chrom", "CHROM", "chrom", "chr"] if c in df.columns), None)
    start_col = next((c for c in ["SV_start", "POS", "start"] if c in df.columns), None)
    end_col = next((c for c in ["SV_end", "END", "end"] if c in df.columns), None)
    type_col = next((c for c in ["SV_type", "SVTYPE", "svtype", "cnv_type"] if c in df.columns), None)

    # First pass: query precomputed tabix scores and collect unique uncached intervals for CLI fallback.
    row_keys = []
    scores = []
    missing_intervals = set()
    try:
        for _, row in df.iterrows():
            val = np.nan
            rkey = None
            if chrom_col and start_col and end_col:
                chrom = row[chrom_col]
                start = row[start_col]
                end = row[end_col]
                sv_type = row[type_col] if type_col else "CNV"
                # Build normalised 0-based half-open lookup key for potential dynamic CLI scoring.
                try:
                    sf = float(start)
                    ef = float(end)
                    if math.isfinite(sf) and math.isfinite(ef):
                        s0 = max(0, int(sf) - 1)
                        e0 = int(ef)
                        if e0 > s0:
                            rkey = (_norm_chrom_chr(chrom), s0, e0, _normalize_svtype(sv_type))
                except (ValueError, TypeError, OverflowError):
                    rkey = None
                if tabix_obj:
                    val = lookup_strvctvre_tabix(
                        tabix_obj, chrom, start, end, sv_type, min_recip_overlap=args.min_recip_overlap
                    )
            if np.isnan(val) and rkey is not None:
                missing_intervals.add(rkey)
            row_keys.append(rkey)
            scores.append(val)
    finally:
        # Always release the htslib tabix file descriptor even if row parsing fails.
        if tabix_obj is not None:
            tabix_obj.close()

    # Second pass: dynamically score unique uncached intervals in one batched StrVCTVRE CLI call.
    if resolved_strv_script and missing_intervals:
        cli_map = score_via_strvctvre_cli(
            missing_intervals,
            strvctvre_script=resolved_strv_script,
            genome_build=args.genome_build,
            phylop_bw=args.phylop_bw,
            python_bin=args.strvctvre_python,
        )
        for idx, rkey in enumerate(row_keys):
            if np.isnan(scores[idx]) and rkey in cli_map:
                scores[idx] = cli_map[rkey]
        print(f"[INFO] Dynamic StrVCTVRE CLI scored {len(cli_map)}/{len(missing_intervals)} unique DEL/DUP intervals.")

    # Append scores (retaining NaN for unscored records) and write the annotated TSV.
    missing_count = sum(1 for v in scores if np.isnan(v))
    df["StrVCTVRE_score"] = scores
    df.to_csv(args.output, sep="\t", index=False)
    print(f"[SUCCESS] Appended StrVCTVRE_score to {len(df)} records ({missing_count} missing/NaN). Saved to {args.output}")


if __name__ == "__main__":
    __import__("sys").exit(_cnv_run_diag(main, "annotate_strvctvre.py"))
