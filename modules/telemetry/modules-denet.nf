/*
 * =====================================================================================
 * Telemetry Module: denet (https://github.com/btraven00/denet)
 * =====================================================================================
 * Provides lightweight, recursive child-process resource profiling (CPU%, RSS/VMEM,
 * disk I/O, thread & process counts, hardware perf counters) emitted as structured
 * JSONL traces and unified 18-column summaries matching bin/aggregate_denet_telemetry.py.
 *
 * Verified against denet 0.11.2 inside containers/denet.sif:
 *   denet --json --interval <ms> --write-env --out <file>.jsonl run -- bash -c '<cmd>'
 */

process DENET_PROFILE_COMMAND {
    tag "${task_label}"
    publishDir "${params.outdir}/telemetry/denet/raw", mode: params.get('publish_dir_mode', 'copy')

    input:
    tuple val(task_label), val(command_str)

    output:
    tuple val(task_label), path("${safe_label}.denet.jsonl"), emit: jsonl
    path("${safe_label}.denet.summary.json"), emit: summary
    path("${safe_label}.denet.stats.txt"), emit: stats

    script:
    def interval_ms = params.get('denet_interval_ms', 500)
    safe_label = task_label.toString().replaceAll(/[^A-Za-z0-9._-]/, '_')
    """
    set -euo pipefail
    denet \\
        --json \\
        --interval ${interval_ms} \\
        --write-env \\
        --out "${safe_label}.denet.jsonl" \\
        run -- bash -c '${command_str.replace("'", "'\"'\"'")}'

    denet stats "${safe_label}.denet.jsonl" > "${safe_label}.denet.stats.txt" || true

    # Delegate JSONL parsing via sys.argv (never interpolating unescaped strings into Python literals)
    python3 - "${safe_label}.denet.jsonl" "${safe_label}.denet.summary.json" "${projectDir}/bin" << 'PYEOF'
import json
import pathlib
import sys

jsonl_path = pathlib.Path(sys.argv[1])
out_path = pathlib.Path(sys.argv[2])
bin_dir = sys.argv[3]
if bin_dir not in sys.path:
    sys.path.insert(0, bin_dir)

from aggregate_denet_telemetry import parse_jsonl

summary = parse_jsonl(jsonl_path)
out_path.write_text(json.dumps(summary, indent=2) + "\\n", encoding="utf-8")
PYEOF
    """
}

process DENET_AGGREGATE_TELEMETRY {
    tag "denet_summary"
    publishDir "${params.outdir}/telemetry/denet", mode: params.get('publish_dir_mode', 'copy')

    input:
    path(telemetry_inputs)

    output:
    path("denet_cohort_telemetry_summary.tsv"), emit: tsv
    path("denet_cohort_telemetry_summary.json"), emit: json
    path("denet_process_rollup.tsv"), emit: rollup, optional: true

    script:
    """
    set -euo pipefail
    if ls *.denet.jsonl 1>/dev/null 2>&1; then
        python3 ${projectDir}/bin/aggregate_denet_telemetry.py \\
            --input-dir . \\
            --outdir .
    else
        # Unified 18-column schema aggregation from *.denet.summary.json inputs
        python3 - "${projectDir}/bin" << 'PYEOF'
import csv
import glob
import json
import pathlib
import sys

bin_dir = sys.argv[1]
if bin_dir not in sys.path:
    sys.path.insert(0, bin_dir)

from aggregate_denet_telemetry import build_process_rollup

rows = []
for fn in sorted(glob.glob("*.denet.summary.json")):
    with open(fn, encoding="utf-8") as f:
        rec = json.load(f)
    if "process_name" not in rec:
        rec["process_name"] = rec.get("task_label", pathlib.Path(fn).stem)
    if "task_file" not in rec:
        rec["task_file"] = fn
    rec.setdefault("task_index", 0)
    rec.setdefault("attempt", 1)
    rec.setdefault("host", "")
    rec.setdefault("duration_secs", float(rec.get("uptime_secs", 0) or 0))
    rec.setdefault("mean_cpu_percent", rec.get("peak_cpu_percent", 0.0))
    rec.setdefault("mean_ipc", "")
    rec.setdefault("llc_miss_rate_pct", "")
    rows.append(rec)

rollup = build_process_rollup(rows)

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
with open("denet_cohort_telemetry_summary.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=task_fields, delimiter="\\t", extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)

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
with open("denet_process_rollup.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=rollup_fields, delimiter="\\t", extrasaction="ignore")
    w.writeheader()
    w.writerows(rollup)

clean_rows = [{k: v for k, v in r.items() if not k.startswith("_")} for r in rows]
with open("denet_cohort_telemetry_summary.json", "w", encoding="utf-8") as f:
    json.dump({"task_count": len(clean_rows), "tasks": clean_rows, "process_rollup": rollup}, f, indent=2)
PYEOF
    fi
    """
}
