#!/usr/bin/env python3
"""
aggregate_denet_telemetry.py

Aggregates raw per-task `denet` JSONL traces (produced by global opt-in
`beforeScript`/`afterScript` hooks or `DENET_PROFILE_COMMAND`) into:
  1. denet_cohort_telemetry_summary.tsv  (per-task resource & perf_hw metrics)
  2. denet_process_rollup.tsv            (per-Nextflow-process summary statistics)
  3. denet_cohort_telemetry_summary.json (combined structured JSON)

Uses Python 3 standard library only so it runs both inside `containers/denet.sif`
and directly on HPC head nodes during Nextflow `workflow.onComplete`.
"""

import argparse
import csv
import json
import pathlib
import re
import statistics
import sys
from collections import defaultdict


TASK_FILENAME_RE = re.compile(
    r"^(?P<process>.+?)\.(?P<index>\d+)\.(?P<attempt>\d+)\.denet\.jsonl$"
)


def parse_jsonl(path: pathlib.Path) -> dict:
    m = TASK_FILENAME_RE.match(path.name)
    if m:
        process_name = m.group("process")
        task_index = int(m.group("index"))
        attempt = int(m.group("attempt"))
    else:
        process_name = path.name.replace(".denet.jsonl", "")
        task_index = 0
        attempt = 1

    host = ""
    samples = 0
    first_ts_ms = None
    last_ts_ms = None
    peak_rss_kb = 0
    peak_vms_kb = 0
    cpu_values = []
    max_threads = 0
    max_procs = 0
    max_disk_read_bytes = 0
    max_disk_write_bytes = 0
    max_uptime_secs = 0
    total_cycles = 0
    total_instructions = 0
    total_cache_refs = 0
    total_cache_misses = 0

    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            rec = json.loads(line)
        except Exception:
            continue

        kind = rec.get("kind")
        if kind == "env":
            host = rec.get("host", host) or host
            continue
        if kind != "tree":
            ts = rec.get("ts_ms")
            if isinstance(ts, (int, float)):
                if first_ts_ms is None:
                    first_ts_ms = int(ts)
                last_ts_ms = int(ts)
            continue

        ts = rec.get("ts_ms")
        if isinstance(ts, (int, float)):
            if first_ts_ms is None:
                first_ts_ms = int(ts)
            last_ts_ms = int(ts)

        agg = rec.get("aggregated") or rec.get("parent") or {}
        samples += 1

        rss_kb = int(agg.get("mem_rss_kb", 0) or 0)
        vms_kb = int(agg.get("mem_vms_kb", 0) or 0)
        cpu = float(agg.get("cpu_usage", 0.0) or 0.0)
        threads = int(agg.get("thread_count", 0) or 0)
        procs = int(agg.get("process_count", 0) or 0)
        d_read = int(agg.get("disk_read_bytes", 0) or 0)
        d_write = int(agg.get("disk_write_bytes", 0) or 0)
        uptime = int(agg.get("uptime_secs", 0) or 0)

        peak_rss_kb = max(peak_rss_kb, rss_kb)
        peak_vms_kb = max(peak_vms_kb, vms_kb)
        cpu_values.append(cpu)
        max_threads = max(max_threads, threads)
        max_procs = max(max_procs, procs)
        max_disk_read_bytes = max(max_disk_read_bytes, d_read)
        max_disk_write_bytes = max(max_disk_write_bytes, d_write)
        max_uptime_secs = max(max_uptime_secs, uptime)

        perf = agg.get("perf") or {}
        total_cycles += int(perf.get("cycles", 0) or 0)
        total_instructions += int(perf.get("instructions", 0) or 0)
        total_cache_refs += int(perf.get("cache_refs", 0) or 0)
        total_cache_misses += int(perf.get("cache_misses", 0) or 0)

    duration_secs = (
        round((last_ts_ms - first_ts_ms) / 1000.0, 2)
        if first_ts_ms is not None and last_ts_ms is not None and last_ts_ms >= first_ts_ms
        else float(max_uptime_secs)
    )
    peak_cpu = max(cpu_values) if cpu_values else 0.0
    mean_cpu = (sum(cpu_values) / len(cpu_values)) if cpu_values else 0.0
    mean_ipc = round(total_instructions / total_cycles, 3) if total_cycles > 0 else None
    llc_miss_pct = (
        round(100.0 * total_cache_misses / total_cache_refs, 2)
        if total_cache_refs > 0
        else None
    )

    return {
        "task_file": path.name,
        "process_name": process_name,
        "task_index": task_index,
        "attempt": attempt,
        "host": host,
        "samples": samples,
        "duration_secs": duration_secs,
        "peak_rss_kb": peak_rss_kb,
        "peak_rss_mb": round(peak_rss_kb / 1024.0, 2),
        "peak_vms_mb": round(peak_vms_kb / 1024.0, 2),
        "peak_cpu_percent": round(peak_cpu, 2),
        "mean_cpu_percent": round(mean_cpu, 2),
        "max_threads": max_threads,
        "max_processes": max_procs,
        "disk_read_mb": round(max_disk_read_bytes / (1024.0 * 1024.0), 2),
        "disk_write_mb": round(max_disk_write_bytes / (1024.0 * 1024.0), 2),
        "mean_ipc": mean_ipc if mean_ipc is not None else "",
        "llc_miss_rate_pct": llc_miss_pct if llc_miss_pct is not None else "",
    }


def build_process_rollup(tasks: list) -> list:
    grouped = defaultdict(list)
    for row in tasks:
        grouped[row["process_name"]].append(row)

    rollup = []
    for proc in sorted(grouped):
        rows = grouped[proc]
        rss_vals = [r["peak_rss_mb"] for r in rows]
        cpu_vals = [r["peak_cpu_percent"] for r in rows]
        dur_vals = [r["duration_secs"] for r in rows]
        ipc_vals = [r["mean_ipc"] for r in rows if isinstance(r["mean_ipc"], (int, float))]
        llc_vals = [
            r["llc_miss_rate_pct"]
            for r in rows
            if isinstance(r["llc_miss_rate_pct"], (int, float))
        ]
        rollup.append(
            {
                "process_name": proc,
                "task_count": len(rows),
                "median_duration_secs": round(statistics.median(dur_vals), 2),
                "max_duration_secs": round(max(dur_vals), 2),
                "median_peak_rss_mb": round(statistics.median(rss_vals), 2),
                "max_peak_rss_mb": round(max(rss_vals), 2),
                "median_peak_cpu_percent": round(statistics.median(cpu_vals), 2),
                "max_peak_cpu_percent": round(max(cpu_vals), 2),
                "max_threads": max(r["max_threads"] for r in rows),
                "max_processes": max(r["max_processes"] for r in rows),
                "total_disk_read_mb": round(sum(r["disk_read_mb"] for r in rows), 2),
                "total_disk_write_mb": round(sum(r["disk_write_mb"] for r in rows), 2),
                "mean_ipc": round(statistics.mean(ipc_vals), 3) if ipc_vals else "",
                "mean_llc_miss_rate_pct": round(statistics.mean(llc_vals), 2) if llc_vals else "",
            }
        )
    return rollup


def main() -> int:
    parser = argparse.ArgumentParser(description="Aggregate denet JSONL telemetry traces.")
    parser.add_argument("--input-dir", required=True, help="Directory containing *.denet.jsonl files")
    parser.add_argument("--outdir", required=True, help="Output directory for summary TSV/JSON files")
    args = parser.parse_args()

    in_dir = pathlib.Path(args.input_dir)
    out_dir = pathlib.Path(args.outdir)
    out_dir.mkdir(parents=True, exist_ok=True)

    jsonl_files = sorted(in_dir.glob("*.denet.jsonl"))
    tasks = [parse_jsonl(p) for p in jsonl_files]
    rollup = build_process_rollup(tasks)

    task_fields = [
        "task_file",
        "process_name",
        "task_index",
        "attempt",
        "host",
        "samples",
        "duration_secs",
        "peak_rss_kb",
        "peak_rss_mb",
        "peak_vms_mb",
        "peak_cpu_percent",
        "mean_cpu_percent",
        "max_threads",
        "max_processes",
        "disk_read_mb",
        "disk_write_mb",
        "mean_ipc",
        "llc_miss_rate_pct",
    ]
    with (out_dir / "denet_cohort_telemetry_summary.tsv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=task_fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(tasks)

    rollup_fields = [
        "process_name",
        "task_count",
        "median_duration_secs",
        "max_duration_secs",
        "median_peak_rss_mb",
        "max_peak_rss_mb",
        "median_peak_cpu_percent",
        "max_peak_cpu_percent",
        "max_threads",
        "max_processes",
        "total_disk_read_mb",
        "total_disk_write_mb",
        "mean_ipc",
        "mean_llc_miss_rate_pct",
    ]
    with (out_dir / "denet_process_rollup.tsv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=rollup_fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rollup)

    with (out_dir / "denet_cohort_telemetry_summary.json").open("w", encoding="utf-8") as f:
        json.dump({"task_count": len(tasks), "tasks": tasks, "process_rollup": rollup}, f, indent=2)

    print(
        f"[denet] Aggregated {len(tasks)} task traces across {len(rollup)} processes -> {out_dir}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
