/*
 * =====================================================================================
 * Telemetry Module: denet (https://github.com/btraven00/denet)
 * =====================================================================================
 * Provides lightweight, recursive child-process resource profiling (CPU%, RSS/VMEM,
 * disk I/O, thread & process counts) emitted as structured JSONL traces, summary JSON,
 * and aggregated cohort summary tables for HPC optimization and Chapter 6 benchmarking.
 *
 * Verified against denet 0.11.2 inside containers/denet.sif:
 *   denet --json --interval <ms> --write-env --out <file>.jsonl run -- bash -c '<cmd>'
 */

process DENET_PROFILE_COMMAND {
    tag "${task_label}"
    publishDir "${params.outdir}/telemetry/denet/raw", mode: 'copy'

    input:
    tuple val(task_label), val(command_str)

    output:
    tuple val(task_label), path("${task_label}.denet.jsonl"), emit: jsonl
    path("${task_label}.denet.summary.json"), emit: summary
    path("${task_label}.denet.stats.txt"), emit: stats

    script:
    def interval_ms = params.get('denet_interval_ms', 500)
    """
    denet \\
        --json \\
        --interval ${interval_ms} \\
        --write-env \\
        --out ${task_label}.denet.jsonl \\
        run -- bash -c '${command_str.replace("'", "'\"'\"'")}'

    denet stats ${task_label}.denet.jsonl > ${task_label}.denet.stats.txt || true

    python3 - << 'PYEOF'
import json, pathlib

p = pathlib.Path("${task_label}.denet.jsonl")
peak_rss_kb = 0
peak_vms_kb = 0
peak_cpu = 0.0
max_threads = 0
max_procs = 0
max_disk_read_bytes = 0
max_disk_write_bytes = 0
max_uptime_secs = 0
samples = 0

if p.exists():
    for line in p.read_text(encoding="utf-8", errors="replace").splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            rec = json.loads(line)
        except Exception:
            continue
        if rec.get("kind") != "tree":
            continue
        agg = rec.get("aggregated") or rec.get("parent") or {}
        samples += 1
        rss_kb = agg.get("mem_rss_kb", 0) or 0
        vms_kb = agg.get("mem_vms_kb", 0) or 0
        cpu = agg.get("cpu_usage", 0.0) or 0.0
        threads = agg.get("thread_count", 0) or 0
        procs = agg.get("process_count", 0) or 0
        d_read = agg.get("disk_read_bytes", 0) or 0
        d_write = agg.get("disk_write_bytes", 0) or 0
        uptime = agg.get("uptime_secs", 0) or 0

        peak_rss_kb = max(peak_rss_kb, int(rss_kb))
        peak_vms_kb = max(peak_vms_kb, int(vms_kb))
        peak_cpu = max(peak_cpu, float(cpu))
        max_threads = max(max_threads, int(threads))
        max_procs = max(max_procs, int(procs))
        max_disk_read_bytes = max(max_disk_read_bytes, int(d_read))
        max_disk_write_bytes = max(max_disk_write_bytes, int(d_write))
        max_uptime_secs = max(max_uptime_secs, int(uptime))

summary = {
    "task_label": "${task_label}",
    "samples": samples,
    "peak_rss_kb": peak_rss_kb,
    "peak_rss_mb": round(peak_rss_kb / 1024.0, 2),
    "peak_vms_mb": round(peak_vms_kb / 1024.0, 2),
    "peak_cpu_percent": round(peak_cpu, 2),
    "max_threads": max_threads,
    "max_processes": max_procs,
    "disk_read_mb": round(max_disk_read_bytes / (1024.0 * 1024.0), 2),
    "disk_write_mb": round(max_disk_write_bytes / (1024.0 * 1024.0), 2),
    "uptime_secs": max_uptime_secs,
}
pathlib.Path("${task_label}.denet.summary.json").write_text(json.dumps(summary, indent=2) + "\\n")
PYEOF
    """
}

process DENET_AGGREGATE_TELEMETRY {
    tag "denet_summary"
    publishDir "${params.outdir}/telemetry/denet", mode: 'copy'

    input:
    path(summary_jsons)

    output:
    path("denet_cohort_telemetry_summary.tsv"), emit: tsv
    path("denet_cohort_telemetry_summary.json"), emit: json

    script:
    """
    python3 - << 'PYEOF'
import glob, json, csv

rows = []
for fn in sorted(glob.glob("*.denet.summary.json")):
    with open(fn, encoding="utf-8") as f:
        rows.append(json.load(f))

with open("denet_cohort_telemetry_summary.json", "w", encoding="utf-8") as f:
    json.dump(rows, f, indent=2)

fieldnames = [
    "task_label",
    "samples",
    "peak_rss_kb",
    "peak_rss_mb",
    "peak_vms_mb",
    "peak_cpu_percent",
    "max_threads",
    "max_processes",
    "disk_read_mb",
    "disk_write_mb",
    "uptime_secs",
]
with open("denet_cohort_telemetry_summary.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\\t", extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)
PYEOF
    """
}
