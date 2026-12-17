#!/usr/bin/env python3
"""
Purpose:
    Live terminal progress, telemetry, and SLURM queue monitor for
    CNV-Caller-Combiner Nextflow runs. Groups tasks into the canonical 7
    pipeline phases, reports Completed / Cached / Running / Failed counts,
    peak RSS, aggregate CPU-hours, failed task hashes, and live SLURM queue
    status.
Usage:
    python3 bin/monitor_run.py [--outdir DIR] [--trace FILE] [--log FILE]
                               [--watch SECONDS] [--json]
Inputs:
    Nextflow trace file (outdir/pipeline_info/*_trace.txt or exec_reports/),
    optional .nextflow.log, and optional live `squeue -u $USER` output.
Outputs:
    Formatted progress dashboard to stdout (or machine-readable JSON with --json).
Author/Context: CNV-Caller-Combiner Monitoring & Operations Suite
"""

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

# Canonical 7-phase process-name classifier (matches active Nextflow DSL2 names)
PHASE_RULES = [
    ("Phase 1: Forensics, QC & Tractability", re.compile(
        r"CONVERT_.*_VERIFIED|ALIGN_FASTQ|SAMTOOLS_QC|QUALIMAP|MULTIQC|INFER_SEX|ESTIMATE_CONTAMINATION|RUN_MOSDEPTH|BUILD_CONSENSUS|SLICE_BAM_FOR_SVABA|DOWNLOAD_1KGP"
    )),
    ("Phase 2: Callers, Filter & Normalise", re.compile(
        r"CANOES|CLAMMS|XHMM|GATK_DOC|COMBINE_DOC|CNVKIT|GENERATE_ACCESS|AUTOBIN|(?:^|:)COVERAGE(?:\s|\(|$)|CREATE_POOLED_REFERENCE|CALL_CNV|EXPORT_RESULTS|EXOMEDEPTH|PLOIDY|PREPROCESS_INTERVALS|ANNOTATE_INTERVALS|COLLECT_READ_COUNTS|FILTER_INTERVALS|SCATTER_INTERVALS|GERMLINE_CNV_CALLER|POSTPROCESS_CALLS|SVABA|DRAGEN|UPLOAD_CRAM|START_ANALYSIS|CHECK_ANALYSIS|DOWNLOAD_ANALYSIS|FILTER_.*_(?:QUALITY|FULL)|NORM_.*_(?:FULL|GATHER)|NORMALISE_CNV_QUALITY|NORMALISE|PICARD|GENERATE_WINDOWS|SAMTOOLS_DOC|NORMALIZE_DOC|CREATE_PCA|TRAIN_MODELS|CALL_CNVS|RUN_PCA|FILTER_ZSCORE|FILTER_RD|DISCOVER_CNVS|GENOTYPE_CNVS|SPLIT_VCF"
    )),
    ("Phase 3: Consensus Merge & Refinement", re.compile(
        r"TRUVARI|SURVIVOR|MERGE_VCFS|COLLAPSE_VCFS|REFINE_CONSENSUS_BREAKPOINTS|MERGE_CONSENSUS_COHORT|BGZIP_INDEX_COHORT|SANITIZE_COHORT|BCFTOOLS_FLATTEN"
    )),
    ("Phase 4: Feature DB & CatBoost ML", re.compile(
        r"COMPUTE_TARGET_COVERAGE|EXTRACT_FEATURES|BUILD_COHORT_FEATURE_DATABASE|TRAIN_XGBOOST|RUN_CATBOOST_PREDICT"
    )),
    ("Phase 5: Adaptive IAF Gating", re.compile(
        r"FILTER_RARE_CNVS|FILTER_VCF_BY_RARE_REGIONS|SPLIT_COHORT_VCF"
    )),
    ("Phase 6: AnnotSV & ACMG Tiering", re.compile(
        r"DOWNLOAD_ANNOTSV_DB|RUN_ANNOTSV|ADD_ACMG_ANNOTATIONS|STRATIFY_VCF_BY_ACMG|RUN_CLASSIFYCNV|PHEN2GENE"
    )),
    ("Phase 7: Visualisation & Evaluation", re.compile(
        r"SEENV_|GENERATE_IGV_REPORT|EVALUATE_|PLOT_EVALUATION|ANALYZE_CNV_QUALITY|ASSESS_CALLSET|COMPILE_ALL_STAGES|GENERATE_ATTRITION|DENET_"
    )),
]


# --- Shared CNV-Caller-Combiner error-handling & CNV_DEBUG=1 diagnostics ---
try:
    _bin_dir = str(__import__('pathlib').Path(__file__).resolve().parent)
    if _bin_dir not in __import__('sys').path:
        __import__('sys').path.insert(0, _bin_dir)
    from lib.error_handling import log_suppressed_exception as _cnv_log_suppressed, run_with_diagnostics as _cnv_run_diag
except Exception:
    # Provide standalone fallbacks when invoked outside the repository tree
    def _cnv_log_suppressed(_ctx, _exc, *_a, **_kw):
        """Log a suppressed exception to stderr when CNV_DEBUG is enabled."""
        if __import__('os').environ.get('CNV_DEBUG', '').lower() in ('1', 'true', 'yes'):
            __import__('sys').stderr.write(f"[DEBUG] Suppressed {type(_exc).__name__} in {_ctx}: {_exc}\n")
    def _cnv_run_diag(fn, *_a, **_kw):
        """Run a callable directly when shared diagnostic helpers are unavailable."""
        return fn() or 0
# ---------------------------------------------------------------------------

def classify_phase(proc_name: str) -> str:
    """Map a Nextflow process name to its canonical pipeline phase label."""
    # Upper-case process identifiers for case-insensitive matching against PHASE_RULES.
    upper = proc_name.upper()
    # Evaluate ordered phase regexes from Phase 1 through Phase 7.
    for phase_label, pat in PHASE_RULES:
        if pat.search(upper):
            return phase_label
    return "Other / Utility Tasks"


def parse_memory_gb(val: str) -> float:
    """Convert Nextflow trace memory strings (e.g. '4.2 GB', '512 MB', '1048576') to GiB."""
    # Ignore empty or placeholder trace cells.
    if not val or val.strip() in ("-", "N/A", "0"):
        return 0.0
    s = val.strip().upper()
    m = re.match(r"^([0-9.]+)\s*([KMGT]?B)?$", s)
    if not m:
        return 0.0
    num = float(m.group(1))
    unit = m.group(2) or "B"
    # Scale parsed quantities into binary GiB.
    scale = {"B": 1 / (1024**3), "KB": 1 / (1024**2), "MB": 1 / 1024, "GB": 1.0, "TB": 1024.0}
    return num * scale.get(unit, 0.0)


def parse_duration_sec(val: str) -> float:
    """Convert Nextflow duration strings (e.g. '1h 12m 5s', '450ms', '12.3s') to seconds."""
    # Ignore missing or placeholder trace duration entries.
    if not val or val.strip() in ("-", "N/A"):
        return 0.0
    s = val.strip().lower()
    total = 0.0
    # Accumulate days, hours, minutes, seconds, and milliseconds in order.
    for amount, unit in re.findall(r"([0-9.]+)\s*(d|h|ms|m|s)", s):
        v = float(amount)
        if unit == "d":
            total += v * 86400.0
        elif unit == "h":
            total += v * 3600.0
        elif unit == "m":
            total += v * 60.0
        elif unit == "s":
            total += v
        elif unit == "ms":
            total += v / 1000.0
    return total


def find_latest_trace(outdir: Path | None) -> Path | None:
    """Locate the newest Nextflow trace file in pipeline_info/ or legacy exec_reports/."""
    candidates = []
    search_roots = []
    # Check user-specified output directory before falling back to the current working directory.
    if outdir:
        search_roots.extend([outdir / "pipeline_info", outdir / "exec_reports", outdir])
    search_roots.extend([Path.cwd() / "pipeline_info", Path.cwd() / "exec_reports"])
    # Collect all candidate *trace*.txt files across existing reporting subdirectories.
    for root in search_roots:
        if root.is_dir():
            candidates.extend(root.glob("*trace*.txt"))
    if not candidates:
        return None
    # Select the most recently modified trace file across all candidate roots.
    return max(candidates, key=lambda p: p.stat().st_mtime)


def parse_trace_file(trace_path: Path) -> dict:
    """Aggregate Nextflow trace rows by pipeline phase and status."""
    # Initialise per-phase counters, overall totals, and recent failure history
    phases = defaultdict(lambda: {"completed": 0, "cached": 0, "running": 0, "failed": 0, "peak_rss_gb": 0.0})
    failed_tasks = []
    totals = {"completed": 0, "cached": 0, "running": 0, "failed": 0, "peak_rss_gb": 0.0, "cpu_hours": 0.0}

    with open(trace_path, "r", encoding="utf-8", errors="ignore") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            name = (row.get("name") or "").strip()
            status = (row.get("status") or "").strip().upper()
            if not name:
                continue
            # Classify task into its pipeline phase and parse resource usage columns
            phase = classify_phase(name)
            rss_gb = parse_memory_gb(row.get("peak_rss", ""))
            rt_sec = parse_duration_sec(row.get("realtime", "") or row.get("duration", ""))
            cpus_raw = (row.get("cpus") or "1").strip()
            cpus = float(cpus_raw) if cpus_raw.replace(".", "", 1).isdigit() else 1.0

            # Increment status buckets; charge CPU-hours only for freshly executed completed tasks
            if status == "COMPLETED":
                phases[phase]["completed"] += 1
                totals["completed"] += 1
                totals["cpu_hours"] += (rt_sec / 3600.0) * cpus
            elif status == "CACHED":
                phases[phase]["cached"] += 1
                totals["cached"] += 1
            elif status in ("RUNNING", "SUBMITTED"):
                phases[phase]["running"] += 1
                totals["running"] += 1
            elif status in ("FAILED", "ABORTED"):
                phases[phase]["failed"] += 1
                totals["failed"] += 1
                failed_tasks.append({
                    "hash": (row.get("hash") or "").strip(),
                    "name": name,
                    "exit": (row.get("exit") or "").strip(),
                    "attempt": (row.get("attempt") or "").strip(),
                })

            # Track high-water mark RSS at both phase and pipeline scope
            if rss_gb > phases[phase]["peak_rss_gb"]:
                phases[phase]["peak_rss_gb"] = round(rss_gb, 2)
            if rss_gb > totals["peak_rss_gb"]:
                totals["peak_rss_gb"] = round(rss_gb, 2)

    totals["cpu_hours"] = round(totals["cpu_hours"], 2)
    # Keep only the 10 most recent failures to keep dashboard output concise
    return {
        "trace_file": str(trace_path),
        "totals": totals,
        "phases": dict(phases),
        "failed_tasks": failed_tasks[-10:],
    }


def query_slurm_queue() -> dict:
    """Query live SLURM queue counts for the current user when squeue is available."""
    # Bail out cleanly on non-SLURM workstations or when USER is unset
    if shutil.which("squeue") is None:
        return {"available": False}
    user = os.environ.get("USER", "")
    if not user:
        return {"available": False}
    try:
        # Query compact pipe-delimited fields with a short timeout so the dashboard never hangs
        res = subprocess.run(
            ["squeue", "-u", user, "-h", "-o", "%i|%t|%j|%M|%R"],
            capture_output=True,
            text=True,
            timeout=10,
        )
        if res.returncode != 0:
            return {"available": False}
        running = 0
        pending = 0
        sample_jobs = []
        # Tally running/pending jobs and keep up to 8 example rows for display
        for line in res.stdout.splitlines():
            parts = line.strip().split("|")
            if len(parts) < 5:
                continue
            jid, st, jname, elapsed, reason = parts[0], parts[1], parts[2], parts[3], parts[4]
            if st == "R":
                running += 1
            elif st == "PD":
                pending += 1
            if len(sample_jobs) < 8:
                sample_jobs.append({"jobid": jid, "state": st, "name": jname, "time": elapsed, "node_or_reason": reason})
        return {"available": True, "running": running, "pending": pending, "total": running + pending, "jobs": sample_jobs}
    except Exception:
        return {"available": False}


def render_dashboard(snapshot: dict) -> str:
    """Format a collected telemetry snapshot into an ASCII terminal dashboard."""
    # Print the fixed-width dashboard header banner.
    lines = []
    lines.append("=" * 84)
    lines.append("  CNV-Caller-Combiner — Live Pipeline Progress & Telemetry Monitor")
    lines.append("=" * 84)

    # Render trace summary totals, per-phase breakdown, and recent failed task hashes.
    trace_data = snapshot.get("trace")
    if trace_data:
        t = trace_data["totals"]
        lines.append(f"  Trace File   : {trace_data['trace_file']}")
        lines.append(
            f"  Task Totals  : Completed={t['completed']}  Cached={t['cached']}  "
            f"Running={t['running']}  Failed={t['failed']}  "
            f"PeakRSS={t['peak_rss_gb']:.2f} GB  CPU-Hours={t['cpu_hours']:.2f}"
        )
        lines.append("-" * 84)
        lines.append(f"  {'Pipeline Phase':<42s} {'Done':>6s} {'Cache':>6s} {'Run':>5s} {'Fail':>5s} {'PeakGB':>8s}")
        lines.append("-" * 84)
        # Preserve canonical phase ordering regardless of insertion order.
        ordered = [lbl for lbl, _ in PHASE_RULES] + ["Other / Utility Tasks"]
        for lbl in ordered:
            if lbl not in trace_data["phases"]:
                continue
            p = trace_data["phases"][lbl]
            lines.append(
                f"  {lbl:<42s} {p['completed']:6d} {p['cached']:6d} {p['running']:5d} {p['failed']:5d} {p['peak_rss_gb']:8.2f}"
            )
        # List up to 10 recent failing task hashes with a hint to debug_last_failed.sh.
        if trace_data["failed_tasks"]:
            lines.append("-" * 84)
            lines.append("  Recent Failed Tasks (inspect via ./debug_last_failed.sh):")
            for ft in trace_data["failed_tasks"]:
                lines.append(f"    [{ft['hash']}] {ft['name']} (exit={ft['exit']}, attempt={ft['attempt']})")
    else:
        lines.append("  Trace File   : None found yet (pass --outdir <dir> or --trace <file>)")

    # Append live SLURM queue summary when squeue data was successfully queried.
    slurm = snapshot.get("slurm", {})
    if slurm.get("available"):
        lines.append("-" * 84)
        lines.append(
            f"  SLURM Queue  : Running={slurm['running']}  Pending={slurm['pending']}  Total={slurm['total']}"
        )
        # Display sample running/pending jobs with elapsed time and nodelist/reason.
        for j in slurm.get("jobs", []):
            lines.append(f"    {j['jobid']:>9s}  {j['state']:<2s}  {j['time']:>10s}  {j['name']:<32s}  {j['node_or_reason']}")
    lines.append("=" * 84)
    return "\n".join(lines)


def parse_nextflow_log_summary(log_path: Path) -> dict | None:
    """Extract lightweight status/error hints from .nextflow.log if available."""
    # Return None cleanly when no Nextflow log file exists at log_path.
    if not log_path or not log_path.is_file():
        return None
    try:
        # Scan for Nextflow process error markers and clean completion banner.
        txt = log_path.read_text(encoding="utf-8", errors="ignore")
        errors = re.findall(r"Error executing process > '([^']+)'", txt)
        completed = "Execution complete -- Goodbye" in txt
        return {
            "log_file": str(log_path),
            "completed": completed,
            "error_count": len(errors),
            "last_error_process": errors[-1] if errors else None,
        }
    except Exception as exc:
        _cnv_log_suppressed("monitor_run.parse_nextflow_log_summary", exc)
        return None


def collect_snapshot(args) -> dict:
    """Gather a single timestamped snapshot of trace, Nextflow log, and SLURM queue state."""
    # Resolve explicit or auto-discovered trace and log paths.
    trace_path = Path(args.trace) if args.trace else find_latest_trace(Path(args.outdir) if args.outdir else None)
    trace_data = parse_trace_file(trace_path) if (trace_path and trace_path.is_file()) else None
    log_path = Path(args.log) if args.log else (Path(".nextflow.log") if Path(".nextflow.log").is_file() else None)
    log_data = parse_nextflow_log_summary(log_path) if log_path else None
    # Query live SLURM status unless explicitly suppressed via --no-slurm.
    slurm_data = query_slurm_queue() if not args.no_slurm else {"available": False}
    return {"timestamp": time.strftime("%Y-%m-%d %H:%M:%S"), "trace": trace_data, "log": log_data, "slurm": slurm_data}


def main() -> int:
    """CLI entrypoint supporting single-shot and live watch-mode monitoring."""
    # Parse monitoring target paths, refresh cadence, and output format flags.
    parser = argparse.ArgumentParser(description="Monitor CNV-Caller-Combiner Nextflow & SLURM execution.")
    parser.add_argument("--outdir", "-o", default=None, help="Pipeline output directory containing pipeline_info/")
    parser.add_argument("--trace", "-t", default=None, help="Explicit path to Nextflow trace.txt")
    parser.add_argument("--log", "-l", default=None, help="Optional path to .nextflow.log")
    parser.add_argument("--watch", "-w", type=int, default=0, help="Refresh interval in seconds (0 = single snapshot)")
    parser.add_argument("--json", action="store_true", help="Emit machine-readable JSON snapshot")
    parser.add_argument("--no-slurm", action="store_true", help="Skip live squeue query")
    args = parser.parse_args()

    # Poll continuously when --watch > 0, clearing the terminal between refreshes.
    while True:
        snap = collect_snapshot(args)
        if args.json:
            print(json.dumps(snap, indent=2))
        else:
            # Reset cursor to top-left via ANSI escape sequence in watch mode.
            if args.watch > 0:
                print("\033[2J\033[H", end="")
            print(render_dashboard(snap))
        if args.watch <= 0:
            break
        time.sleep(args.watch)
    return 0


# Execute under the shared diagnostics wrapper when invoked directly.
if __name__ == "__main__":
    __import__("sys").exit(_cnv_run_diag(main, "monitor_run.py"))