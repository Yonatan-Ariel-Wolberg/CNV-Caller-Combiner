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
import math
import pathlib
import re
import statistics
import sys
from collections import defaultdict


# Regex extracting process name, task index, and retry attempt from denet trace filenames
TASK_FILENAME_RE = re.compile(
    r"^(?P<process>.+?)\.(?P<index>\d+)\.(?P<attempt>\d+)\.denet\.jsonl$"
)

# Minimum hardware perf counter floors to reject transient shell-startup distortion
MIN_PERF_CYCLES = 1_000_000_000
MIN_PERF_CACHE_REFS = 1_000_000
MIN_PERF_TICKS = 5

# Thresholds classifying a short live-attach probe of an already-running process
ATTACH_PROBE_MIN_START_UPTIME_SECS = 30.0
ATTACH_PROBE_MAX_COVERAGE_FRAC = 0.50


def _is_finite_number(val) -> bool:
    """Return True if val is a finite numeric value (excluding booleans)."""
    # Guard against bool (which subclasses int in Python), NaN, and +/-Inf
    return isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(val)


def _compute_dt_weights(ts_list: list) -> list:
    """Compute trailing dt_ms interval weights for adaptive-polling denet traces."""
    # Handle empty and single-sample traces immediately
    n = len(ts_list)
    if n == 0:
        return []
    if n == 1:
        return [1.0]
    weights = [0.0] * n
    prev_ts = ts_list[0]
    first_pos = None
    # Assign each sample a weight equal to the elapsed milliseconds since the previous sample
    for i in range(1, n):
        cur_ts = ts_list[i]
        if cur_ts is not None and prev_ts is not None and cur_ts > prev_ts:
            dt = float(cur_ts - prev_ts)
            weights[i] = dt
            if first_pos is None:
                first_pos = dt
        # Advance the reference timestamp only when timestamps are valid and non-decreasing
        if cur_ts is not None and (prev_ts is None or cur_ts >= prev_ts):
            prev_ts = cur_ts
    # Fall back to uniform weighting if no positive interval was observed
    if first_pos is None:
        return [1.0] * n
    # Give the initial sample the first observed positive interval so it is not dropped
    weights[0] = first_pos
    return weights


def _weighted_quantile(values: list, weights: list, q: float) -> float:
    """Compute a non-negative time-weighted empirical quantile."""
    if not values:
        return 0.0
    # Keep strictly positive-weight observations and sort by metric value ascending
    pairs = sorted((float(v), float(w)) for v, w in zip(values, weights) if w > 0.0)
    total_w = sum(w for _, w in pairs)
    # Fall back to unweighted order statistics if all weights are missing or zero
    if not pairs or total_w <= 0.0:
        s_vals = sorted(float(v) for v in values)
        if q == 0.5:
            return float(statistics.median(s_vals))
        idx = min(len(s_vals) - 1, max(0, int(math.ceil(q * len(s_vals)) - 1)))
        return s_vals[idx]
    # Walk the cumulative weight distribution until reaching the requested quantile target
    target = q * total_w
    cum = 0.0
    for idx, (val, w) in enumerate(pairs):
        cum += w
        # For an exact half-weight split on the median, average the two boundary values
        if q == 0.5 and math.isclose(cum, target, rel_tol=1e-12, abs_tol=1e-12) and idx + 1 < len(pairs):
            return 0.5 * (val + pairs[idx + 1][0])
        if cum >= target:
            return val
    return pairs[-1][0]


def parse_jsonl(path: pathlib.Path) -> dict:
    """Parse a single denet JSONL trace file into a per-task telemetry summary dictionary."""
    # Extract Nextflow process name, task index, and attempt number from the trace filename
    m = TASK_FILENAME_RE.match(path.name)
    if m:
        process_name = m.group("process")
        task_index = int(m.group("index"))
        attempt = int(m.group("attempt"))
    else:
        process_name = path.name.replace(".denet.jsonl", "")
        task_index = 0
        attempt = 1

    # Initialise per-task accumulators for memory, CPU, I/O, timing, and hardware perf counters
    host = ""
    samples = 0
    tree_first_ts_ms = None
    tree_last_ts_ms = None
    other_first_ts_ms = None
    other_last_ts_ms = None
    peak_rss_kb = 0
    peak_vms_kb = 0
    rss_values_kb = []
    cpu_values = []
    ts_values_ms = []
    max_threads = 0
    max_procs = 0
    max_disk_read_bytes = 0
    max_disk_write_bytes = 0
    first_uptime_secs = None
    max_uptime_secs = 0.0
    total_cycles = 0
    total_instructions = 0
    total_cache_refs = 0
    total_cache_misses = 0
    perf_cycle_ticks = 0
    perf_cache_ticks = 0
    self_denet_pids = set()

    # Stream each JSONL record, tolerating blank or partially truncated trailing lines
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            rec = json.loads(line)
        except Exception:
            continue

        # Dispatch records by denet event type: host env, child spawn, tree sample, or metadata
        kind = rec.get("kind")
        if kind == "env":
            host = rec.get("host", host) or host
            continue
        if kind == "child":
            # Record PIDs belonging to denet itself so its own footprint can be subtracted later
            exe = str(rec.get("exe", "") or "")
            cmd = rec.get("cmd") or []
            cmd0 = str(cmd[0]) if cmd else ""
            if exe.endswith("/denet") or cmd0.endswith("/denet") or cmd0 == "denet":
                if isinstance(rec.get("pid"), int):
                    self_denet_pids.add(rec["pid"])
            continue
        if kind != "tree":
            # Track non-tree timestamps as a fallback span when tree records lack timestamps
            ts = rec.get("ts_ms")
            if _is_finite_number(ts):
                ts_f = float(ts)
                if other_first_ts_ms is None:
                    other_first_ts_ms = ts_f
                other_last_ts_ms = ts_f
            continue

        # Record sample timestamp boundaries across process-tree snapshots
        ts = rec.get("ts_ms")
        ts_f = float(ts) if _is_finite_number(ts) else None
        if ts_f is not None:
            if tree_first_ts_ms is None:
                tree_first_ts_ms = ts_f
            tree_last_ts_ms = ts_f

        # Prefer tree-wide aggregated metrics, falling back to parent metrics if absent
        agg = rec.get("aggregated") or rec.get("parent") or {}
        samples += 1

        # Extract instantaneous memory, CPU, concurrency, disk I/O, and uptime readings
        rss_kb = int(agg.get("mem_rss_kb", 0) or 0)
        vms_kb = int(agg.get("mem_vms_kb", 0) or 0)
        cpu = float(agg.get("cpu_usage", 0.0) or 0.0)
        threads = int(agg.get("thread_count", 0) or 0)
        procs = int(agg.get("process_count", 0) or 0)
        d_read = int(agg.get("disk_read_bytes", 0) or 0)
        d_write = int(agg.get("disk_write_bytes", 0) or 0)
        raw_uptime = agg.get("uptime_secs")
        uptime = float(raw_uptime) if (_is_finite_number(raw_uptime) and raw_uptime >= 0) else 0.0
        if raw_uptime is not None and _is_finite_number(raw_uptime) and first_uptime_secs is None:
            first_uptime_secs = uptime

        # Eliminate self-monitoring observer bias when denet runs as a background child of $$
        children = rec.get("children") or []
        if children and rec.get("aggregated"):
            for ch in children:
                ch_pid = ch.get("pid")
                ch_cmd = str(ch.get("command", "") or "")
                if ch_pid in self_denet_pids or ch_cmd == "denet":
                    cm = ch.get("metrics") or {}
                    rss_kb = max(0, rss_kb - int(cm.get("mem_rss_kb", 0) or 0))
                    vms_kb = max(0, vms_kb - int(cm.get("mem_vms_kb", 0) or 0))
                    cpu = max(0.0, cpu - float(cm.get("cpu_usage", 0.0) or 0.0))
                    threads = max(0, threads - int(cm.get("thread_count", 0) or 0))
                    procs = max(0, procs - 1)
                    d_read = max(0, d_read - int(cm.get("disk_read_bytes", 0) or 0))
                    d_write = max(0, d_write - int(cm.get("disk_write_bytes", 0) or 0))

        # Update running high-water marks and time-series arrays for weighted quantiles
        peak_rss_kb = max(peak_rss_kb, rss_kb)
        peak_vms_kb = max(peak_vms_kb, vms_kb)
        rss_values_kb.append(rss_kb)
        cpu_values.append(cpu)
        ts_values_ms.append(ts_f)
        max_threads = max(max_threads, threads)
        max_procs = max(max_procs, procs)
        max_disk_read_bytes = max(max_disk_read_bytes, d_read)
        max_disk_write_bytes = max(max_disk_write_bytes, d_write)
        max_uptime_secs = max(max_uptime_secs, uptime)

        # Accumulate hardware performance counters when available from Linux perf_event
        perf = agg.get("perf") or {}
        if isinstance(perf, dict):
            c = int(perf.get("cycles", 0) or 0)
            ins = int(perf.get("instructions", 0) or 0)
            cr = int(perf.get("cache_refs", 0) or 0)
            cm = int(perf.get("cache_misses", 0) or 0)
            if c > 0:
                total_cycles += c
                total_instructions += max(0, ins)
                perf_cycle_ticks += 1
            if cr > 0:
                total_cache_refs += cr
                total_cache_misses += max(0, cm)
                perf_cache_ticks += 1

    # Derive probe duration and flag traces captured via mid-run live-attach probes
    eff_first_ts = tree_first_ts_ms if tree_first_ts_ms is not None else other_first_ts_ms
    eff_last_ts = tree_last_ts_ms if tree_first_ts_ms is not None else other_last_ts_ms
    has_ts_span = eff_first_ts is not None and eff_last_ts is not None and eff_last_ts >= eff_first_ts
    probe_span_secs = round((eff_last_ts - eff_first_ts) / 1000.0, 2) if has_ts_span else 0.0
    duration_secs = (
        round(max(probe_span_secs, max_uptime_secs), 2)
        if has_ts_span
        else round(max_uptime_secs, 2)
    )
    # A trace is an attach probe if polling began well after start and covered <50% of runtime
    is_attach_probe = bool(
        has_ts_span
        and max_uptime_secs > 0.0
        and (max_uptime_secs - probe_span_secs) >= ATTACH_PROBE_MIN_START_UPTIME_SECS
        and probe_span_secs < ATTACH_PROBE_MAX_COVERAGE_FRAC * max_uptime_secs
        and (first_uptime_secs is None or first_uptime_secs >= ATTACH_PROBE_MIN_START_UPTIME_SECS)
    )

    # Compute time-weighted CPU and RSS summaries to counter adaptive polling cadence bias
    dt_weights = _compute_dt_weights(ts_values_ms)
    total_w = sum(dt_weights)
    peak_cpu = max(cpu_values) if cpu_values else 0.0
    mean_cpu = (
        (sum(c * w for c, w in zip(cpu_values, dt_weights)) / total_w)
        if (cpu_values and total_w > 0.0)
        else ((sum(cpu_values) / len(cpu_values)) if cpu_values else 0.0)
    )
    p95_cpu = _weighted_quantile(cpu_values, dt_weights, 0.95) if cpu_values else 0.0
    median_rss_kb = _weighted_quantile(rss_values_kb, dt_weights, 0.5) if rss_values_kb else 0.0
    rss_spike_ratio = round((peak_rss_kb / median_rss_kb), 2) if median_rss_kb > 0 else 1.0

    # Gate IPC and LLC miss metrics behind minimum sample floors to suppress noise
    mean_ipc = (
        round(total_instructions / total_cycles, 3)
        if total_cycles >= MIN_PERF_CYCLES and perf_cycle_ticks >= MIN_PERF_TICKS
        else None
    )
    llc_miss_pct = (
        round(100.0 * total_cache_misses / total_cache_refs, 2)
        if total_cache_refs >= MIN_PERF_CACHE_REFS and perf_cache_ticks >= MIN_PERF_TICKS
        else None
    )

    # Return public metrics plus private raw perf totals (prefixed with _) for exact rollups
    return {
        "task_file": path.name,
        "process_name": process_name,
        "task_index": task_index,
        "attempt": attempt,
        "host": host,
        "samples": samples,
        "duration_secs": duration_secs,
        "probe_span_secs": probe_span_secs,
        "is_attach_probe": is_attach_probe,
        "peak_rss_kb": peak_rss_kb,
        "peak_rss_mb": round(peak_rss_kb / 1024.0, 2),
        "median_rss_mb": round(median_rss_kb / 1024.0, 2),
        "rss_spike_ratio": rss_spike_ratio,
        "peak_vms_mb": round(peak_vms_kb / 1024.0, 2),
        "peak_cpu_percent": round(peak_cpu, 2),
        "p95_cpu_percent": round(p95_cpu, 2),
        "mean_cpu_percent": round(mean_cpu, 2),
        "max_threads": max_threads,
        "max_processes": max_procs,
        "disk_read_mb": round(max_disk_read_bytes / (1024.0 * 1024.0), 2),
        "disk_write_mb": round(max_disk_write_bytes / (1024.0 * 1024.0), 2),
        "mean_ipc": mean_ipc if mean_ipc is not None else "",
        "llc_miss_rate_pct": llc_miss_pct if llc_miss_pct is not None else "",
        "_total_cycles": total_cycles,
        "_total_instructions": total_instructions,
        "_total_cache_refs": total_cache_refs,
        "_total_cache_misses": total_cache_misses,
        "_perf_cycle_ticks": perf_cycle_ticks,
        "_perf_cache_ticks": perf_cache_ticks,
    }


def build_process_rollup(tasks: list) -> list:
    """Aggregate per-task denet records into per-Nextflow-process summary statistics."""
    # Group task summaries by canonical Nextflow process name
    grouped = defaultdict(list)
    for row in tasks:
        grouped[row["process_name"]].append(row)

    rollup = []
    for proc in sorted(grouped):
        rows = grouped[proc]
        rss_vals = [r["peak_rss_mb"] for r in rows]
        cpu_vals = [r["peak_cpu_percent"] for r in rows]
        # Prefer full-lifetime durations over truncated attach-probe windows when available
        full_dur_vals = [r["duration_secs"] for r in rows if not r.get("is_attach_probe", False)]
        dur_vals = full_dur_vals if full_dur_vals else [r["duration_secs"] for r in rows]

        # Sum raw hardware perf counters across all tasks of this process for exact ratio weighting
        sum_cycles = sum(int(r.get("_total_cycles", 0) or 0) for r in rows)
        sum_instr = sum(int(r.get("_total_instructions", 0) or 0) for r in rows)
        sum_crefs = sum(int(r.get("_total_cache_refs", 0) or 0) for r in rows)
        sum_cmisses = sum(int(r.get("_total_cache_misses", 0) or 0) for r in rows)
        has_cycle_ticks = any("_perf_cycle_ticks" in r for r in rows)
        has_cache_ticks = any("_perf_cache_ticks" in r for r in rows)
        sum_cycle_ticks = sum(int(r.get("_perf_cycle_ticks", 0) or 0) for r in rows)
        sum_cache_ticks = sum(int(r.get("_perf_cache_ticks", 0) or 0) for r in rows)

        # Compute cycle-weighted IPC when raw counters clear thresholds, else fall back to duration-weighted IPC
        if sum_cycles >= MIN_PERF_CYCLES and (not has_cycle_ticks or sum_cycle_ticks >= MIN_PERF_TICKS):
            weighted_ipc = round(sum_instr / sum_cycles, 3)
        elif sum_cycles > 0:
            weighted_ipc = ""
        else:
            ipc_pairs = [
                (r["mean_ipc"], float(r.get("duration_secs", 0.0) or 0.0))
                for r in rows
                if isinstance(r.get("mean_ipc"), (int, float))
            ]
            if ipc_pairs:
                w_sum = sum(w for _, w in ipc_pairs)
                weighted_ipc = round(
                    (sum(v * w for v, w in ipc_pairs) / w_sum) if w_sum > 0 else statistics.mean(v for v, _ in ipc_pairs),
                    3,
                )
            else:
                weighted_ipc = ""

        # Compute reference-weighted LLC miss rate, falling back to duration-weighted mean if raw totals are absent
        if sum_crefs >= MIN_PERF_CACHE_REFS and (not has_cache_ticks or sum_cache_ticks >= MIN_PERF_TICKS):
            weighted_llc = round(100.0 * sum_cmisses / sum_crefs, 2)
        elif sum_crefs > 0:
            weighted_llc = ""
        else:
            llc_pairs = [
                (r["llc_miss_rate_pct"], float(r.get("duration_secs", 0.0) or 0.0))
                for r in rows
                if isinstance(r.get("llc_miss_rate_pct"), (int, float))
            ]
            if llc_pairs:
                w_sum = sum(w for _, w in llc_pairs)
                weighted_llc = round(
                    (sum(v * w for v, w in llc_pairs) / w_sum) if w_sum > 0 else statistics.mean(v for v, _ in llc_pairs),
                    2,
                )
            else:
                weighted_llc = ""

        # Append the consolidated per-process telemetry metrics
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
                "mean_ipc": weighted_ipc,
                "mean_llc_miss_rate_pct": weighted_llc,
            }
        )
    return rollup


def main() -> int:
    """CLI entrypoint that aggregates denet JSONL traces into TSV and JSON summaries."""
    # Parse CLI arguments and ensure the output directory exists
    parser = argparse.ArgumentParser(description="Aggregate denet JSONL telemetry traces.")
    parser.add_argument("--input-dir", required=True, help="Directory containing *.denet.jsonl files")
    parser.add_argument("--outdir", required=True, help="Output directory for summary TSV/JSON files")
    args = parser.parse_args()

    in_dir = pathlib.Path(args.input_dir)
    out_dir = pathlib.Path(args.outdir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Parse all trace files in deterministic sorted order and compute process rollups
    jsonl_files = sorted(in_dir.glob("*.denet.jsonl"))
    tasks = [parse_jsonl(p) for p in jsonl_files]
    rollup = build_process_rollup(tasks)

    # Write per-task telemetry table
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

    # Write per-process aggregated rollup table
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

    # Strip internal underscore-prefixed perf accumulators before exporting combined JSON
    clean_tasks = [{k: v for k, v in t.items() if not k.startswith("_")} for t in tasks]
    with (out_dir / "denet_cohort_telemetry_summary.json").open("w", encoding="utf-8") as f:
        json.dump({"task_count": len(clean_tasks), "tasks": clean_tasks, "process_rollup": rollup}, f, indent=2)

    # Emit a concise completion summary to stderr
    print(
        f"[denet] Aggregated {len(tasks)} task traces across {len(rollup)} processes -> {out_dir}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
