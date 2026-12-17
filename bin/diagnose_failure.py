#!/usr/bin/env python3
"""
Purpose:
    Automated root-cause failure classifier and incident report generator for
    CNV-Caller-Combiner Nextflow runs. Scans .nextflow.log, Nextflow trace
    files, and failing task work directories (.exitcode, .command.err,
    .command.out) to classify failures into actionable categories and suggest
    exact recovery commands.
Usage:
    python3 bin/diagnose_failure.py [--outdir DIR] [--work-dir DIR]
                                    [--log FILE] [--task-dir DIR]
                                    [--report-dir DIR] [--json]
Inputs:
    Nextflow log (.nextflow.log), trace file, and/or failing task work dir.
Outputs:
    Actionable console diagnosis plus optional JSON & Markdown incident reports
    under <report-dir>/failure_diagnosis_<timestamp>.{json,md}.
Author/Context: CNV-Caller-Combiner Diagnostics & Error-Handling Suite
"""

import argparse
import csv
import json
import os
import re
import sys
import time
from pathlib import Path
from typing import Optional

# Ordered diagnostic signatures (specific root causes checked before generic ones).
# Earlier rules take precedence so FIPS and OOM root causes are never masked by generic errors.
DIAGNOSTIC_RULES = [
    # Rule 1: Host FIPS-140-3 crypto enforcement breaking containerised TLS/JVM/Go runtimes
    {
        "category": "FIPS_CRYPTO_INCOMPATIBILITY",
        "severity": "HIGH",
        "exit_codes": set(),
        "patterns": [
            r"FIPS mode is enabled.*OpenSSL backend is unavailable",
            r"SunPKCS11-FIPS",
            r"ProviderException.*FIPS",
            r"(?:error|failed|cannot|unable|panic).*crypto/fips_enabled",
            r"(?:panic|fatal|error|cannot|unsupported).*?(?:GOFIPS|fips140)",
            r"fips140.*?(?:error|panic|not supported|requires|failed)",
        ],
        "summary": "Host kernel enforces RHEL/Rocky 9 FIPS-140-3, incompatible with containerised OpenSSL/JVM/Go crypto.",
        "remediation": [
            "Re-run with portable bind fallback: `-profile ...,fips_bind` (or `--fips_strategy bind`).",
            "Confirm `assets/fips_disabled` exists and run `python3 bin/validate_run.py --params <params.json>`.",
        ],
    },
    # Rule 2: Out-of-memory kills by Linux cgroups, SLURM, JVM, C++, or Python allocators
    {
        "category": "OOM_MEMORY_EXHAUSTION",
        "severity": "HIGH",
        "exit_codes": {137, 134, 139, 247},
        "patterns": [
            r"OutOfMemoryError",
            r"std::bad_alloc",
            r"MemoryError",
            r"oom-kill|Out Of Memory|cgroup out-of-memory|Killed\s*$",
            r"Cannot allocate memory",
            r"Exceeded job memory limit",
        ],
        "summary": "Task exhausted allocated RAM (killed by cgroup/SLURM OOM killer or JVM heap cap).",
        "remediation": [
            "Nextflow automatically retries exit 137 with linear memory escalation (`M_base * task.attempt`).",
            "If retries exhausted, raise `--max_memory 128.GB` (or `256.GB`) and bump the process rule in `conf/resources.config`, then resume with `-resume`.",
        ],
    },
    # Rule 3: Scheduler timeouts, preemptions, or transient parallel filesystem stalls
    {
        "category": "WALLTIME_OR_PREEMPTION",
        "severity": "MEDIUM",
        "exit_codes": {104, 125, 130, 140, 143, 255},
        "patterns": [
            r"DUE TO TIME LIMIT",
            r"PREEMPTED",
            r"SIGTERM|SIGXCPU",
            r"Stale file handle|Input/output error",
            r"slurmstepd: error:.*CANCELLED",
        ],
        "summary": "Task exceeded SLURM walltime limit, was preempted by the scheduler, or hit a transient storage glitch.",
        "remediation": [
            "Increase `--max_time` or the process walltime in `conf/resources.config`, or enable `-profile scratch` for I/O-heavy steps.",
            "Resume cleanly from completed tasks with `-resume`.",
        ],
    },
    # Rule 4: Apptainer/Singularity pull, SquashFS mount, or missing binary errors
    {
        "category": "CONTAINER_RUNTIME_OR_MOUNT",
        "severity": "HIGH",
        "exit_codes": {126, 127},
        "patterns": [
            r"FATAL:\s+container creation failed",
            r"FATAL:\s+While pulling",
            r"squashfs|fuse.*mount|mount hook function failure",
            r"Unable to find image|manifest unknown|unauthorized: authentication required",
            r"command not found",
        ],
        "summary": "Container runtime failed to pull/mount an OCI/SIF image or locate a tool binary inside the container.",
        "remediation": [
            "On air-gapped HPC clusters, pre-pull images with `./bin/lock_containers.sh --pull-offline /path/to/sif_cache` and pass `--offline_sif_dir /path/to/sif_cache`.",
            "Verify host paths are bind-mounted via `--bind_paths` and test with `python3 bin/validate_run.py --params <params.json>`.",
        ],
    },
    # Rule 5: Deterministic missing files, broken indexes, contig mismatches, or bad schemas
    {
        "category": "INPUT_SCHEMA_OR_INDEX_ERROR",
        "severity": "HIGH",
        "exit_codes": {2, 65, 66, 78},
        "patterns": [
            r"No such file or directory|FileNotFoundError",
            r"truncated file|EOF marker is absent",
            r"index file.*not found|Failed to load index|(?:missing|not found|cannot open|failed to (?:open|load|read)|corrupt|older than).*?\.(?:bai|crai|fai)\b|\.(?:bai|crai|fai)\b.*?(?:not found|missing|no such file|corrupt|failed)",
            r"contig.*not found|sequence dictionary|KeyError|Missing required column",
            r"Invalid VCF|header line|ParseException",
        ],
        "summary": "Deterministic input error: missing/truncated alignment, missing index (.bai/.crai/.fai/.dict), contig mismatch, or malformed schema.",
        "remediation": [
            "Run `python3 bin/validate_run.py --params <params.json>` to pinpoint missing inputs or indexes.",
            "Confirm reference FASTA, .fai, .dict, and BED contig naming style (`chr1` vs `1`) match your BAM/CRAM headers.",
        ],
    },
    # Rule 6: Upstream CNV caller numerical or cohort-size degeneracy
    {
        "category": "STATISTICAL_OR_COHORT_DEGENERACY",
        "severity": "MEDIUM",
        "exit_codes": set(),
        "patterns": [
            r"insufficient.*samples|fewer than.*samples",
            r"singular matrix|Lapack|SVD.*failed|non-conformable",
            r"No intervals remaining|0 targets|empty VCF|no variants",
            r"ZeroDivisionError|all NaN",
        ],
        "summary": "Upstream statistical model hit degenerate inputs (too few correlated reference samples or zero overlapping intervals).",
        "remediation": [
            "Verify Cohort QC passed samples (`>=15` recommended for CANOES/ExomeDepth/XHMM) and check target BED overlap against BAM contigs.",
            "Re-run with `-profile debug` (or `CNV_DEBUG=1`) to inspect per-sample coverage matrices.",
        ],
    },
]


def classify_failure(exit_code: Optional[int], stderr_text: str, stdout_text: str = "") -> dict:
    """Classify a task failure from its exit code and stderr/stdout text (preferring stderr over stdout)."""
    # 1. Pattern match on stderr first so benign stdout/env dumps cannot hijack classification.
    for search_text in (stderr_text, stdout_text):
        if not search_text:
            continue
        # Evaluate each diagnostic rule in priority order and stop at the first regex hit.
        for rule in DIAGNOSTIC_RULES:
            for pat in rule["patterns"]:
                m = re.search(pat, search_text, re.IGNORECASE | re.MULTILINE)
                if m:
                    return {
                        "category": rule["category"],
                        "severity": rule["severity"],
                        "matched_signal": m.group(0).strip(),
                        "exit_code": exit_code,
                        "summary": rule["summary"],
                        "remediation": rule["remediation"],
                    }
    # 2. Fall back to exit-code taxonomy when logs contain no known signature string.
    if exit_code is not None:
        # Map POSIX/SLURM/sysexits return codes (e.g. 137 OOM, 140 timeout, 66 missing input).
        for rule in DIAGNOSTIC_RULES:
            if exit_code in rule["exit_codes"]:
                return {
                    "category": rule["category"],
                    "severity": rule["severity"],
                    "matched_signal": f"exit_code={exit_code}",
                    "exit_code": exit_code,
                    "summary": rule["summary"],
                    "remediation": rule["remediation"],
                }
    # 3. Return a generic fallback instructing the operator to inspect stderr locally.
    return {
        "category": "UNKNOWN_RUNTIME_ERROR",
        "severity": "MEDIUM",
        "matched_signal": f"exit_code={exit_code}",
        "exit_code": exit_code,
        "summary": "Unclassified non-zero process failure. Inspect the stderr excerpt below.",
        "remediation": [
            "Re-run the failing task locally via `./debug_last_failed.sh` with `CNV_DEBUG=1`.",
            "Re-run Nextflow with `-profile debug -resume` to stream full logs and cache hash keys.",
        ],
    }


def locate_failed_task_dir(
    task_dir: Optional[str],
    nf_log: Optional[str],
    work_dir: Optional[str],
    outdir: Optional[str],
) -> tuple[Optional[Path], str]:
    """Locate the most recent failed task directory and its process name."""
    # Honour an explicit --task-dir override before searching logs or work directories
    if task_dir:
        p = Path(task_dir)
        return (p if p.is_dir() else None), "specified-task"

    proc_name = "unknown-process"
    # 1. Fast parse of .nextflow.log — ONLY match Work dir: inside 'Error executing process >' blocks
    log_path = Path(nf_log) if nf_log else Path(".nextflow.log")
    if log_path.is_file():
        txt = log_path.read_text(encoding="utf-8", errors="ignore")
        err_blocks = re.findall(
            r"Error executing process > '([^']+)'[\s\S]{0,6000}?Work dir:\s*(\S+)",
            txt,
        )
        # Walk error blocks newest-first and verify the task directory genuinely failed
        for p_cand, w_cand in reversed(err_blocks):
            cp = Path(w_cand.strip())
            if not cp.is_dir():
                continue
            ec_file = cp / ".exitcode"
            if ec_file.is_file():
                try:
                    # Skip directories that later succeeded on retry or manual re-execution
                    if int(ec_file.read_text(encoding="utf-8", errors="ignore").strip() or "0") == 0:
                        continue
                except ValueError:
                    pass
            elif not ((cp / ".command.sh").is_file() or (cp / ".command.run").is_file()):
                continue
            return cp, p_cand

    # 2. Check latest trace file under outdir/pipeline_info or exec_reports.
    search_dirs = []
    if outdir:
        search_dirs.extend([Path(outdir) / "pipeline_info", Path(outdir) / "exec_reports"])
    search_dirs.extend([Path("pipeline_info"), Path("exec_reports")])
    traces = []
    for sd in search_dirs:
        if sd.is_dir():
            traces.extend(sd.glob("*trace*.txt"))
    if traces:
        # Resolve the newest FAILED/ABORTED row's two-level Nextflow work hash.
        latest = max(traces, key=lambda p: p.stat().st_mtime)
        wbase = Path(work_dir or "work")
        with open(latest, encoding="utf-8", errors="ignore") as fh:
            # Scan trace rows bottom-up so the most recent failed attempt is returned first.
            for row in reversed(list(csv.DictReader(fh, delimiter="\t"))):
                if (row.get("status") or "").strip().upper() in ("FAILED", "ABORTED"):
                    h = (row.get("hash") or "").strip()
                    proc_name = (row.get("name") or proc_name).strip()
                    # Expand Nextflow's abbreviated 'ab/cdef12' hash prefix to the full directory path.
                    if "/" in h and wbase.is_dir():
                        prefix, rest = h.split("/", 1)
                        matches = list((wbase / prefix).glob(f"{rest}*"))
                        if matches:
                            return matches[0], proc_name

    # 3. Fallback shallow scan of work_dir for the most recently modified non-zero .exitcode
    wbase = Path(work_dir or "work")
    if wbase.is_dir():
        newest = None
        newest_mtime = -1.0
        # Walk two-level Nextflow hash buckets (work/ab/cdef123...)
        for p1 in wbase.iterdir():
            if not p1.is_dir():
                continue
            for p2 in p1.iterdir():
                ec = p2 / ".exitcode"
                if ec.is_file():
                    try:
                        # Track whichever non-zero .exitcode file has the newest modification time
                        code = int(ec.read_text().strip() or "0")
                        if code != 0:
                            mt = ec.stat().st_mtime
                            if mt > newest_mtime:
                                newest_mtime = mt
                                newest = p2
                    except ValueError:
                        pass
        if newest is not None:
            return newest, proc_name

    # No failed task could be located across logs, traces, or work directories
    return None, proc_name


def inspect_task_dir(tdir: Path, proc_name: str) -> dict:
    """Read exit code, stderr, stdout, and script snippet from a Nextflow work directory."""
    # Read integer exit code if Nextflow finished writing .exitcode before termination
    exit_code: Optional[int] = None
    ec_file = tdir / ".exitcode"
    if ec_file.is_file():
        try:
            exit_code = int(ec_file.read_text(encoding="utf-8", errors="ignore").strip())
        except ValueError:
            exit_code = None

    # Prefer .command.err and fall back to combined .command.log when stderr was merged
    stderr_text = ""
    if (tdir / ".command.err").is_file():
        stderr_text = (tdir / ".command.err").read_text(encoding="utf-8", errors="ignore")
    elif (tdir / ".command.log").is_file():
        stderr_text = (tdir / ".command.log").read_text(encoding="utf-8", errors="ignore")

    # Read stdout as a secondary diagnostic signal
    stdout_text = ""
    if (tdir / ".command.out").is_file():
        stdout_text = (tdir / ".command.out").read_text(encoding="utf-8", errors="ignore")

    # Classify root cause and capture the final 25 lines of stderr for incident reports.
    diagnosis = classify_failure(exit_code, stderr_text, stdout_text)
    stderr_tail = [l for l in stderr_text.splitlines()[-25:]]

    # Package UTC timestamp, process identity, work dir, diagnosis, and stderr excerpt.
    return {
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "process": proc_name,
        "task_dir": str(tdir),
        "diagnosis": diagnosis,
        "stderr_tail": stderr_tail,
    }


def format_markdown(report: dict) -> str:
    """Render a structured failure diagnosis dictionary as a Markdown incident report."""
    # Assemble report metadata, root-cause summary, and numbered remediation steps.
    d = report["diagnosis"]
    lines = [
        "# CNV-Caller-Combiner — Automated Failure Diagnosis Report",
        "",
        f"- **Timestamp (UTC):** `{report['timestamp']}`",
        f"- **Process:** `{report['process']}`",
        f"- **Task Work Dir:** `{report['task_dir']}`",
        f"- **Category:** `{d['category']}` (Severity: **{d['severity']}**, Exit: `{d['exit_code']}`)",
        f"- **Matched Signal:** `{d['matched_signal']}`",
        "",
        "## Root-Cause Summary",
        d["summary"],
        "",
        "## Recommended Remediation",
    ]
    # Emit each remediation instruction as a Markdown numbered list item.
    for step in d["remediation"]:
        lines.append(f"1. {step}")
    # Embed the captured stderr tail inside a fenced text block.
    lines.extend([
        "",
        "## Last 25 Lines of `.command.err`",
        "```text",
        *(report["stderr_tail"] or ["(empty stderr)"]),
        "```",
        "",
    ])
    return "\n".join(lines)


def main() -> int:
    """CLI entrypoint that locates, classifies, and reports the latest failed Nextflow task."""
    # Parse CLI arguments for log, trace, work directory, and report output paths.
    parser = argparse.ArgumentParser(description="Diagnose failed CNV-Caller-Combiner Nextflow tasks.")
    parser.add_argument("--outdir", default=None, help="Pipeline output directory")
    parser.add_argument("--work-dir", "-w", default="work", help="Nextflow work directory")
    parser.add_argument("--log", "-l", default=".nextflow.log", help="Path to .nextflow.log")
    parser.add_argument("--task-dir", default=None, help="Explicit failing task work directory")
    parser.add_argument("--report-dir", default=None, help="Write JSON & Markdown incident reports to this directory")
    parser.add_argument("--json", action="store_true", help="Print structured JSON diagnosis to stdout")
    args = parser.parse_args()

    # Locate the most recent failing task work directory across log, trace, and work tree.
    tdir, proc_name = locate_failed_task_dir(args.task_dir, args.log, args.work_dir, args.outdir)
    if tdir is None:
        # Exit cleanly with status 0 when no failed tasks exist in the inspected run.
        msg = {"status": "NO_FAILED_TASK_FOUND", "message": "No failed Nextflow task directory found."}
        if args.json:
            print(json.dumps(msg, indent=2))
        else:
            print("[OK] No failed Nextflow task found in log/trace/work directory.")
        return 0

    # Inspect logs and classify the root cause.
    report = inspect_task_dir(tdir, proc_name)

    # Persist timestamped JSON and Markdown incident reports when requested.
    if args.report_dir:
        rdir = Path(args.report_dir)
        rdir.mkdir(parents=True, exist_ok=True)
        stamp = time.strftime("%Y%m%d_%H%M%S")
        (rdir / f"failure_diagnosis_{stamp}.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        (rdir / f"failure_diagnosis_{stamp}.md").write_text(format_markdown(report), encoding="utf-8")

    # Emit either machine-readable JSON or a human-friendly terminal diagnosis box.
    if args.json:
        print(json.dumps(report, indent=2))
    else:
        # Print structured category, severity, exit signal, and numbered remediation steps.
        d = report["diagnosis"]
        print("=" * 76)
        print(f"  FAILURE DIAGNOSIS : {d['category']} [{d['severity']}]")
        print("=" * 76)
        print(f"  Process        : {report['process']}")
        print(f"  Task Work Dir  : {report['task_dir']}")
        print(f"  Exit Code      : {d['exit_code']} (Signal: {d['matched_signal']})")
        print(f"  Summary        : {d['summary']}")
        print("  Remediation    :")
        for idx, step in enumerate(d["remediation"], 1):
            print(f"    {idx}. {step}")
        # Include the last 12 lines of stderr for immediate operator triage.
        if report["stderr_tail"]:
            print("-" * 76)
            print("  Stderr Excerpt :")
            for l in report["stderr_tail"][-12:]:
                print(f"    {l}")
        print("=" * 76)
    return 0


# Invoke CLI entrypoint and propagate its exit status.
if __name__ == "__main__":
    sys.exit(main())
