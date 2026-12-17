#!/usr/bin/env python3
"""
optimise_resources_from_denet.py

Closed-loop HPC resource optimiser for CNV-Caller-Combiner.
Ingests high-resolution `denet` JSONL process-tree traces (and/or Nextflow
`*_trace.txt` files across one or more cohorts), diagnoses waste, OOM risk,
timeout risk, CPU thread oversubscription, spiky memory allocations, and
storage I/O bottlenecks, and emits:

  1. resource_optimisation_report.tsv   (per-process quantitative telemetry audit)
  2. resource_optimisation_report.md    (human-readable diagnostics & savings summary)
  3. resources.recommended.config       (drop-in Nextflow process resource config)

Uses Python 3 standard library only so it runs cleanly on HPC head nodes
(including inside Nextflow `workflow.onComplete`) and inside containers.
"""

from __future__ import annotations

import argparse
import csv
import glob
import math
import pathlib
import re
import statistics
import sys
from collections import defaultdict
from typing import Collection, Dict, List, Optional, Tuple

# Ensure sibling bin/aggregate_denet_telemetry.py is importable
SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from aggregate_denet_telemetry import parse_jsonl  # noqa: E402

# Discrete SLURM-friendly allocation tiers for RAM (GiB), CPUs, and walltime (hours).
# Snapping recommendations onto standard tiers improves cluster backfill scheduling.
MEM_TIERS_GB = [2, 3, 4, 6, 8, 10, 12, 16, 20, 24, 32, 48, 64, 96, 128]
CPU_TIERS = [1, 2, 4, 8, 16, 32]
TIME_TIERS_H = [1, 2, 3, 4, 6, 8, 12, 24, 36, 48, 72]

# Substrings identifying JVM-based tasks that require extra heap/GC overhead headroom.
# GATK and Picard allocate off-heap and GC survivor space beyond live Python/C++ RSS.
JVM_PROCESS_HINTS = (
    "GATK",
    "PICARD",
    "COLLECT_READ_COUNTS",
    "POSTPROCESS_CALLS",
    "FILTER_INTERVALS",
    "DETERMINE_PLOIDY",
    "PREPROCESS_INTERVALS",
    "ANNOTATE_INTERVALS",
    "SCATTER_INTERVALS",
    "GERMLINE_CNV_CALLER",
    "CALC_GC_",
)

# Minimum binary GiB safety floors for cohort-level matrix/joint-inference processes
# whose RAM footprint scales O(N) with sample count N (prevents shrinking on pilot cohorts).
COHORT_SCALING_MEM_FLOORS_GB: Dict[str, int] = {
    "GERMLINE_CNV_CALLER_COHORT": 16,
    "DETERMINE_PLOIDY_COHORT": 8,
    "FILTER_INTERVALS": 8,
    "RUN_XHMM": 8,
    "RUN_CANOES": 8,
    "RUN_EXOMEDEPTH": 4,
    "CREATE_POOLED_REFERENCE": 6,
    "SEENV_BUILD_COHORT_DB": 8,
    "RUN_CATBOOST_ABLATION": 16,
}

# Exit codes emitted by SLURM when a job is terminated for exceeding walltime
SLURM_TIMEOUT_EXITS = ("140", "143")


def snap_up(val: float, tiers: List[int]) -> int:
    """Round a positive resource estimate up to the nearest discrete cluster tier."""
    # Return the first tier meeting or exceeding val, clamping to the maximum tier
    for t in tiers:
        if val <= t:
            return t
    return tiers[-1]


def percentile(sorted_vals: List[float], q: float) -> float:
    """Return the nearest-rank q-th percentile from an ascending list of floats."""
    if not sorted_vals:
        return 0.0
    # Clamp index bounds so extreme quantiles (q <= 0 or q >= 1) remain safe
    idx = min(len(sorted_vals) - 1, max(0, int(math.ceil(q * len(sorted_vals)) - 1)))
    return sorted_vals[idx]


def parse_mem_gb(raw: Optional[str]) -> float:
    """Parse Nextflow/IEC memory strings into binary GiB (1024^3 bytes)."""
    # Treat empty or dash placeholders from trace files as zero
    s = (raw or "").strip()
    if not s or s == "-":
        return 0.0
    m = re.match(r"^((?:\d+(?:\.\d*)?|\.\d+))\s*([KMGTP]i?B|B)?$", s, re.I)
    if not m:
        return 0.0
    v = float(m.group(1))
    unit = (m.group(2) or "B").upper()
    # Map both SI-style and IEC-style trace labels onto binary GiB scaling factors
    scale = {
        "B": 1.0 / (1024.0 ** 3),
        "KB": 1.0 / (1024.0 ** 2),
        "KIB": 1.0 / (1024.0 ** 2),
        "MB": 1.0 / 1024.0,
        "MIB": 1.0 / 1024.0,
        "GB": 1.0,
        "GIB": 1.0,
        "TB": 1024.0,
        "TIB": 1024.0,
        "PB": 1024.0 ** 2,
        "PIB": 1024.0 ** 2,
    }
    return v * scale.get(unit, 0.0)


def parse_dur_secs(raw: Optional[str]) -> float:
    """Parse Nextflow duration strings (e.g. '1h 12m 5s', '250ms') into seconds."""
    s = (raw or "").strip()
    if not s or s == "-":
        return 0.0
    # Sum each numeric value-unit token found in the formatted duration string
    tot = 0.0
    for v, u in re.findall(r"([\d.]+)(ms|s|m|h|d)", s):
        tot += float(v) * {"ms": 1e-3, "s": 1.0, "m": 60.0, "h": 3600.0, "d": 86400.0}[u]
    return tot


def parse_cpu_pct(raw: Optional[str]) -> float:
    """Parse Nextflow '%cpu' column text into a float percentage."""
    # Parse Nextflow '%cpu' text after stripping trailing '%' signs and placeholder dashes.
    s = (raw or "").strip().replace("%", "")
    if not s or s == "-":
        return 0.0
    try:
        return float(s)
    except ValueError:
        return 0.0


# Flattened workflow, phase, and subworkflow prefixes emitted in denet trace filenames.
# Ordered outer-to-inner so iterative stripping recovers the true Nextflow leaf process name.
_DENET_WORKFLOW_PREFIXES = (
    "RUN_BENCHMARK_PIPELINE_",
    "RUN_PANGENOME_REALIGNMENT_",
    "RUN_PANGENOME_BAM_REALIGNMENT_",
    "RUN_PANGENOME_CRAM_REALIGNMENT_",
    "RUN_PANGENOME_FASTQ_ALIGNMENT_",
    "RESOLVE_PANGENOME_INDEX_",
    "RUN_CLINICAL_DEPLOYMENT_",
    "RUN_CONSENSUS_ANNOTATION_",
    "RUN_FEATURE_EXTRACTION_",
    "PHASE1_PREPROCESSING_",
    "PHASE2_FILTER_NORMALISE_",
    "PHASE2_CALLING_",
    "PHASE3_MERGING_",
    "PHASE4_FEATURES_AND_DB_",
    "PHASE4_CATBOOST_",
    "PHASE4_ML_",
    "PHASE5_EVALUATION_",
    "PHASE6_TO_8_CLINICAL_",
    "PHASE6_IAF_FILTER_",
    "PHASE7_ANNOTATE_AND_SCORE_",
    "PHASE8_VISUALISATION_",
    "BUILD_COHORT_FEATURE_DATABASE_",
    "RUN_BREAKPOINT_REFINEMENT_",
    "MERGE_CONSENSUS_COHORT_",
    "EVALUATE_COMPARATIVE_",
    "RUN_CATBOOST_PREDICT_",
    "RUN_CATBOOST_TRAIN_",
    "FEATURE_EXTRACTION_",
    "RUN_CLASSIFYCNV_",
    "GATK_GCNV_",
    "EXOMEDEPTH_",
    "CNVKIT_",
    "CLAMMS_",
    "CANOES_",
    "XHMM_",
    "SVABA_",
    "DRAGEN_",
    "TRUVARI_",
    "SURVIVOR_",
    "bcftoolsFlattenCohort_",
    "filterRareCnvs_",
    "filterVcfByRareRegions_",
    "addACMGAnnotations_",
    "runAnnotSV_",
    "runClassifyCNV_",
    "stratifyVcfByAcmg_",
    "sanitizeCohortVcf_",
    "runIGV_",
    "runSeeNV_",
)

# Leaf process names that already contain prefix-like tokens and must not be stripped further
_PROTECTED_LEAF_NAMES = frozenset({
    "TRUVARI_MERGE_AND_COLLAPSE",
    "RUN_CATBOOST_PREDICT_PROC",
    "RUN_CATBOOST_TRAIN_PROC",
    "BUILD_COHORT_FEATURE_DATABASE_PROC",
    "RUN_MERGE_CONSENSUS_COHORT",
})

# Regex matching per-caller normalisation alias prefixes (e.g. NORM_XHMM_FULL_)
_NORM_ALIAS_PREFIX_RE = re.compile(r"^NORM_[A-Z0-9]+_(?:FULL|GATHER)_")


def canonical_proc_name(raw_name: str, known_leaf_names: Optional[Collection[str]] = None) -> str:
    """Normalize Nextflow process paths and denet safe-filename prefixes to leaf process names.

    Handles colon-delimited Nextflow trace names, arbitrarily nested workflow/phase/subworkflow
    flattened denet filenames (e.g. ``RUN_BENCHMARK_PIPELINE_PHASE2_CALLING_GATK_GCNV_COLLECT_READ_COUNTS``
    or ``RUN_PANGENOME_BAM_REALIGNMENT_RUN_PANGENOME_FASTQ_ALIGNMENT_VG_GIRAFFE_SURJECT_TO_BAM``),
    and optional trace-guided longest-suffix resolution so 100% of denet and trace records join.
    """
    # Drop sample tag suffixes in parentheses and take the final colon-delimited segment if present
    name = raw_name.split(" (")[0].strip()
    if ":" in name:
        return name.split(":")[-1].strip()

    # Use trace-observed leaf names for exact or longest-suffix matching before heuristic stripping
    if known_leaf_names:
        # Match exact leaf names first; otherwise resolve the longest '_<LEAF>' suffix.
        if name in known_leaf_names:
            return name
        best_leaf = ""
        for leaf in known_leaf_names:
            if len(leaf) > len(best_leaf) and name.endswith("_" + leaf):
                best_leaf = leaf
        if best_leaf:
            return best_leaf

    # Iteratively peel nested workflow -> phase -> subworkflow/alias prefixes until stable.
    changed = True
    while changed:
        changed = False
        if name in _PROTECTED_LEAF_NAMES:
            break
        # Strip NORM_<CALLER>_{FULL,GATHER}_ dynamic module aliases before general prefixes.
        m_norm = _NORM_ALIAS_PREFIX_RE.match(name)
        if m_norm and len(name) > m_norm.end():
            name = name[m_norm.end():]
            changed = True
            continue
        for prefix in _DENET_WORKFLOW_PREFIXES:
            if name.startswith(prefix) and len(name) > len(prefix):
                candidate = name[len(prefix):]
                # Avoid over-stripping down to a bare suffix token such as PROC or VCF.
                if candidate == "PROC" or "_" not in candidate and candidate in ("VCF", "BED", "CSV", "TSV"):
                    continue
                name = candidate
                changed = True
                break
    return name


def load_denet_records(
    denet_dirs: List[str],
    known_leaf_names: Optional[Collection[str]] = None,
) -> Dict[str, List[dict]]:
    """Load and group non-empty denet JSONL trace summaries by canonical process name."""
    grouped: Dict[str, List[dict]] = defaultdict(list)
    # Walk each provided denet telemetry directory while silently skipping absent paths.
    for d in denet_dirs:
        p = pathlib.Path(d)
        if not p.exists():
            continue
        # Parse every trace file and discard empty captures with zero samples.
        for jf in sorted(p.glob("*.denet.jsonl")):
            rec = parse_jsonl(jf)
            if rec.get("samples", 0) <= 0:
                continue
            proc = canonical_proc_name(rec["process_name"], known_leaf_names=known_leaf_names)
            grouped[proc].append(rec)
    return grouped


def load_trace_records(trace_patterns: List[str]) -> Tuple[Dict[str, List[dict]], Dict[str, List[dict]]]:
    """Load Nextflow trace files matching glob patterns into completed and failed task maps."""
    completed: Dict[str, List[dict]] = defaultdict(list)
    failures: Dict[str, List[dict]] = defaultdict(list)
    paths: List[pathlib.Path] = []
    # Expand each CLI glob pattern or literal file path
    for pat in trace_patterns:
        matches = sorted(glob.glob(pat))
        if matches:
            paths.extend(pathlib.Path(m) for m in matches)
        elif pathlib.Path(pat).is_file():
            paths.append(pathlib.Path(pat))

    # Deduplicate resolved paths so overlapping globs do not double-count tasks
    seen = set()
    for path in paths:
        rp = path.resolve()
        if rp in seen:
            continue
        seen.add(rp)
        with path.open("r", encoding="utf-8", errors="replace") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                name = (row.get("name") or "").strip()
                # Skip empty lines or corrupted timestamp rows injected into trace logs
                if not name or re.match(r"^\d{4}-\d{2}-\d{2}", name):
                    continue
                proc = canonical_proc_name(name)
                status = (row.get("status") or "").strip().upper()
                exit_str = (row.get("exit") or "").strip()
                raw_read_bytes = (row.get("read_bytes") or "").strip()
                has_read_bytes = bool(raw_read_bytes and raw_read_bytes != "-")
                rchar_gb = parse_mem_gb(row.get("rchar"))
                wchar_gb = parse_mem_gb(row.get("wchar"))
                # Normalise per-task memory, CPU, duration, and I/O fields into a uniform record
                rec = {
                    "source": path.name,
                    "status": status,
                    "exit": exit_str,
                    "attempt": int(row["attempt"]) if (row.get("attempt") or "").isdigit() else 1,
                    "peak_rss_gb": parse_mem_gb(row.get("peak_rss")),
                    "req_mem_gb": parse_mem_gb(row.get("memory")),
                    "cpu_pct": parse_cpu_pct(row.get("%cpu")),
                    "req_cpus": int(row["cpus"]) if (row.get("cpus") or "").isdigit() else 0,
                    "duration_secs": parse_dur_secs(row.get("realtime")),
                    "req_time_secs": parse_dur_secs(row.get("time")),
                    "read_gb": rchar_gb,
                    "write_gb": wchar_gb,
                    "rchar_gb": rchar_gb,
                    "wchar_gb": wchar_gb,
                    "read_bytes_gb": parse_mem_gb(raw_read_bytes) if has_read_bytes else 0.0,
                    "has_read_bytes": has_read_bytes,
                }
                # Route failures (including OOM/timeout exits) separately from successful runs
                if status in ("FAILED", "ABORTED") or exit_str in ("137", "140", "143"):
                    failures[proc].append(rec)
                if status in ("COMPLETED", "CACHED") and (rec["peak_rss_gb"] > 0 or rec["duration_secs"] > 0):
                    completed[proc].append(rec)
    return completed, failures


def synthesise_recommendations(
    denet_by_proc: Dict[str, List[dict]],
    trace_by_proc: Dict[str, List[dict]],
    fails_by_proc: Dict[str, List[dict]],
    mem_headroom: float = 1.35,
    jvm_headroom: float = 1.50,
    time_headroom: float = 1.60,
    min_mem_gb: int = 2,
) -> List[dict]:
    """Compute calibrated CPU, RAM, and walltime recommendations plus diagnostic flags per process."""
    all_procs = sorted(set(denet_by_proc) | set(trace_by_proc) | set(fails_by_proc))
    rows: List[dict] = []

    for proc in all_procs:
        d_list = denet_by_proc.get(proc, [])
        t_list = trace_by_proc.get(proc, [])
        f_list = fails_by_proc.get(proc, [])
        # Skip processes that have failure rows only with no empirical usage measurements
        if not d_list and not t_list:
            continue

        # Merge RSS (GiB), CPU (%), duration (secs), physical disk read vs syscall rchar
        d_full = [r for r in d_list if not r.get("is_attach_probe", False)]
        d_rss = [r["peak_rss_mb"] / 1024.0 for r in d_list]
        t_rss = [r["peak_rss_gb"] for r in t_list if r["peak_rss_gb"] > 0]
        rss_all = sorted(d_rss + t_rss)

        # Strict separation: instantaneous peak CPU (denet) vs lifetime average CPU (trace / dt-weighted denet)
        d_cpu_peak = [r["peak_cpu_percent"] for r in d_list]
        d_cpu_p95 = [r.get("p95_cpu_percent", r["peak_cpu_percent"]) for r in d_list]
        d_cpu_mean_full = [r["mean_cpu_percent"] for r in d_full]
        d_cpu_mean_all = [r["mean_cpu_percent"] for r in d_list]
        t_cpu_avg = [r["cpu_pct"] for r in t_list if r["cpu_pct"] > 0]

        # Exclude short live-attach probe windows from dur_all whenever full-run durations exist
        d_dur = [r["duration_secs"] for r in d_full if r.get("duration_secs", 0) > 0]
        t_dur = [r["duration_secs"] for r in t_list if r["duration_secs"] > 0]
        dur_all = sorted(d_dur + t_dur)
        if not dur_all:
            dur_all = sorted(r["duration_secs"] for r in d_list if r.get("duration_secs", 0) > 0)

        # Strict separation: physical storage read_bytes (denet / trace read_bytes) vs syscall rchar
        d_phys_read = [r["disk_read_mb"] / 1024.0 for r in d_list]
        t_phys_read = [r["read_bytes_gb"] for r in t_list if r.get("has_read_bytes", False)]
        phys_read_all = d_phys_read + t_phys_read
        has_phys_read = bool(phys_read_all)
        max_phys_read_gb = max(phys_read_all) if phys_read_all else 0.0
        t_rchar = [r.get("rchar_gb", r.get("read_gb", 0.0)) for r in t_list]
        max_rchar_gb = max(t_rchar) if t_rchar else 0.0
        max_read_gb = max_phys_read_gb

        # Extract the highest currently requested SLURM allocations seen in Nextflow traces
        req_mem_vals = [r["req_mem_gb"] for r in t_list if r["req_mem_gb"] > 0]
        req_cpu_vals = [r["req_cpus"] for r in t_list if r["req_cpus"] > 0]
        req_time_vals = [r["req_time_secs"] for r in t_list if r["req_time_secs"] > 0]

        cur_mem_gb = max(req_mem_vals) if req_mem_vals else 0.0
        cur_cpus = max(req_cpu_vals) if req_cpu_vals else 0
        cur_time_h = (max(req_time_vals) / 3600.0) if req_time_vals else 0.0

        # Summarise peak and 95th-percentile resource envelopes
        max_rss_gb = rss_all[-1] if rss_all else 0.0
        p95_rss_gb = percentile(rss_all, 0.95)
        denet_peak_cpu_pct = max(d_cpu_peak) if d_cpu_peak else 0.0
        denet_p95_cpu_pct = max(d_cpu_p95) if d_cpu_p95 else 0.0
        trace_max_avg_cpu_pct = max(t_cpu_avg) if t_cpu_avg else 0.0
        trace_p95_avg_cpu_pct = percentile(sorted(t_cpu_avg), 0.95) if t_cpu_avg else 0.0

        # Prefer full-run denet means blended with trace averages to avoid attach-probe bias
        if d_cpu_mean_full:
            avg_cpu_pct = (
                statistics.mean(d_cpu_mean_full + t_cpu_avg)
                if t_cpu_avg
                else statistics.mean(d_cpu_mean_full)
            )
        elif t_cpu_avg:
            avg_cpu_pct = statistics.mean(t_cpu_avg)
        elif d_cpu_mean_all:
            avg_cpu_pct = statistics.mean(d_cpu_mean_all)
        else:
            avg_cpu_pct = 0.0

        # Lifetime average %cpu is a lower bound on true sustained p95 and instantaneous peak
        sustained_cpu_pct = max(denet_p95_cpu_pct, trace_p95_avg_cpu_pct)
        max_cpu_pct = denet_peak_cpu_pct if d_cpu_peak else trace_max_avg_cpu_pct
        peak_bound_cpu_pct = max(denet_peak_cpu_pct, trace_max_avg_cpu_pct)
        max_dur_secs = dur_all[-1] if dur_all else 0.0
        p95_dur_secs = percentile(dur_all, 0.95)
        max_threads = max((r.get("max_threads", 0) for r in d_list), default=0)
        max_spike_ratio = max((r.get("rss_spike_ratio", 1.0) for r in d_list), default=1.0)

        # Count explicit OOM (SIGKILL 137) and SLURM timeout kills across failed attempts
        oom_count = sum(1 for r in f_list if r["exit"] == "137")
        timeout_count = sum(1 for r in f_list if r["exit"] in SLURM_TIMEOUT_EXITS)

        # Recommend memory with JVM-aware headroom and O(N) cohort-matrix safety floor
        proc_upper = proc.upper()
        is_jvm = any(h in proc_upper for h in JVM_PROCESS_HINTS)
        headroom = jvm_headroom if is_jvm else mem_headroom
        mem_basis = max(max_rss_gb * headroom, min_mem_gb)
        # Escalate memory by 1.5x over the failed request whenever an OOM kill was observed
        if oom_count > 0 and cur_mem_gb > 0:
            mem_basis = max(mem_basis, cur_mem_gb * 1.5)
        cohort_base_floor = max(
            (floor for hint, floor in COHORT_SCALING_MEM_FLOORS_GB.items() if hint in proc_upper),
            default=0,
        )
        cohort_floor_applied = False
        if cohort_base_floor > 0:
            # Protect cohort-wide processes from being aggressively downsized based on small test runs
            cohort_floor_gb = max(
                float(cohort_base_floor),
                float(math.ceil(0.5 * cur_mem_gb)) if cur_mem_gb > 0 else 0.0,
            )
            if mem_basis < cohort_floor_gb:
                mem_basis = cohort_floor_gb
                cohort_floor_applied = True
        rec_mem_gb = snap_up(mem_basis, MEM_TIERS_GB)

        # Recommend CPUs from sustained/average parallelism:
        # - On multi-CPU tasks (cur_cpus >= 2), never downgrade to 1 CPU if sustained or average CPU > 105%.
        # - On 1-CPU / unspecified tasks, ignore transient JVM/R GC bursts (<=150% p95, <=175% peak).
        active_cpu_pct = max(sustained_cpu_pct, avg_cpu_pct)
        if cur_cpus >= 2:
            # Preserve current multi-core request if no empirical CPU signal was captured.
            if active_cpu_pct == 0.0 and peak_bound_cpu_pct == 0.0:
                rec_cpus = cur_cpus
            elif active_cpu_pct <= 105.0 and peak_bound_cpu_pct <= 150.0:
                # Downgrade genuinely single-threaded tasks to 1 CPU to improve SLURM throughput.
                rec_cpus = 1
            else:
                # Size cores from sustained utilisation blended with 75% of burst peak plus 5% margin.
                eff_cores = max(active_cpu_pct, peak_bound_cpu_pct * 0.75) / 100.0
                rec_cpus = max(2, snap_up(math.ceil(eff_cores * 1.05), CPU_TIERS))
                if rec_cpus > 8 and cur_cpus < 16:
                    rec_cpus = 8
        elif sustained_cpu_pct <= 150.0 and peak_bound_cpu_pct <= 175.0:
            # Keep single-core tasks at 1 CPU when brief GC spikes stay below burst thresholds.
            rec_cpus = 1
        else:
            eff_cores = max(active_cpu_pct, peak_bound_cpu_pct * 0.75) / 100.0
            rec_cpus = snap_up(math.ceil(eff_cores * 1.05), CPU_TIERS)
            # Keep single-sample / shard tasks backfill-friendly (<= 8 cores unless already configured >=16).
            if rec_cpus > 8 and cur_cpus < 16:
                rec_cpus = 8

        # Recommend walltime with safety headroom (doubling past limit if timeouts occurred).
        time_basis_h = max(1.0, (max_dur_secs / 3600.0) * time_headroom)
        if timeout_count > 0 and cur_time_h > 0:
            time_basis_h = max(time_basis_h, cur_time_h * 2.0)
        rec_time_h = snap_up(time_basis_h, TIME_TIERS_H)

        # Assign actionable diagnostic flags for hazards, over-allocation, I/O pressure, and spikes.
        flags: List[str] = []
        # Flag OOM risk above 85% of requested RAM; flag waste below 35% on >=6 GiB tasks.
        if oom_count > 0 or (cur_mem_gb > 0 and max_rss_gb > 0.85 * cur_mem_gb):
            flags.append("MEM_UNDERALLOCATED_OOM_RISK")
        elif cur_mem_gb >= 6.0 and max_rss_gb > 0 and max_rss_gb < 0.35 * cur_mem_gb:
            flags.append("MEM_OVERALLOCATED")

        # Note when the O(N) cohort memory safety floor prevented pilot-run downsizing.
        if cohort_floor_applied:
            flags.append("COHORT_O_N_MEMORY_SCALING_FLOOR")

        # Flag walltime hazard whenever observed runtime exceeds 75% of the requested limit.
        if timeout_count > 0 or (cur_time_h > 0 and (max_dur_secs / 3600.0) > 0.75 * cur_time_h):
            flags.append("TIME_TIMEOUT_RISK")

        # Flag thread oversubscription (e.g. unpinned OpenMP/BLAS) or under-utilised multi-core requests.
        oversub_thresh = 180.0 if cur_cpus == 1 else 135.0 * cur_cpus
        if cur_cpus > 0 and peak_bound_cpu_pct > oversub_thresh:
            flags.append("CPU_OVERSUBSCRIBED_PIN_OMP")
        elif (
            cur_cpus >= 2
            and active_cpu_pct > 0
            and rec_cpus < cur_cpus
            and (
                active_cpu_pct <= 105.0
                or (
                    cur_cpus >= 4
                    and active_cpu_pct <= 50.0 * cur_cpus
                    and peak_bound_cpu_pct <= 60.0 * cur_cpus
                )
            )
        ):
            flags.append("CPU_OVERALLOCATED")

        # Identify storage-bound processes reading >=50 GiB while CPU utilisation remains below 1 core.
        if has_phys_read and max_phys_read_gb >= 50.0 and avg_cpu_pct < 95.0:
            flags.append("IO_BOUND_USE_SCRATCH_OR_SMALLER_BATCH")

        # Identify sharp transient memory spikes relative to median RSS footprint.
        if d_list and max_spike_ratio >= 2.5 and max_rss_gb >= 4.0:
            flags.append("SPIKY_MEMORY_OPTIMISABLE")

        # Mark healthy processes explicitly so reports distinguish audited tasks from gaps.
        if not flags:
            flags.append("WELL_SIZED")

        # Tag telemetry provenance so operators know whether denet, trace, or both informed the row.
        source_tag = (
            "denet+trace" if (d_list and t_list) else ("denet" if d_list else "trace")
        )

        # Record the complete quantitative telemetry and recommendation row
        rows.append(
            {
                "process_name": proc,
                "source": source_tag,
                "n_denet": len(d_list),
                "n_trace": len(t_list),
                "oom_137": oom_count,
                "timeout_140": timeout_count,
                "cur_cpus": cur_cpus,
                "cur_mem_gb": round(cur_mem_gb, 1),
                "cur_time_h": round(cur_time_h, 1),
                "p95_rss_gb": round(p95_rss_gb, 2),
                "max_rss_gb": round(max_rss_gb, 2),
                "rss_spike_ratio": round(max_spike_ratio, 2),
                "avg_cpu_pct": round(avg_cpu_pct, 1),
                "sustained_cpu_pct": round(sustained_cpu_pct, 1),
                "max_cpu_pct": round(max_cpu_pct, 1),
                "max_threads": max_threads,
                "p95_dur_min": round(p95_dur_secs / 60.0, 1),
                "max_dur_min": round(max_dur_secs / 60.0, 1),
                "max_read_gb": round(max_read_gb, 1),
                "max_rchar_gb": round(max_rchar_gb, 1),
                "rec_cpus": rec_cpus,
                "rec_mem_gb": rec_mem_gb,
                "rec_time_h": rec_time_h,
                "mem_delta_gb": round(rec_mem_gb - cur_mem_gb, 1) if cur_mem_gb > 0 else 0.0,
                "diagnostics": ";".join(flags),
            }
        )

    # Sort highest-risk failures and largest resource consumers to the top of all reports
    rows.sort(key=lambda r: (-r["oom_137"], -r["timeout_140"], -r["max_rss_gb"], -r["max_dur_min"]))
    return rows


def write_recommended_config(rows: List[dict], out_path: pathlib.Path) -> None:
    """Emit a drop-in Nextflow process configuration with calibrated resource ceilings."""
    # Emit Groovy header and cluster-cap clamping helper so overrides respect params.max_*
    lines = [
        "/*",
        " * =============================================================================",
        " * resources.recommended.config",
        " * =============================================================================",
        " * Auto-generated by bin/optimise_resources_from_denet.py from empirical denet",
        " * and Nextflow execution telemetry. Apply directly via:",
        " *   nextflow run main.nf -profile wits,medium,balanced -c resources.recommended.config",
        " * =============================================================================",
        " */",
        "",
        "def denetClampResource(obj, type) {",
        "    if (type == 'memory') {",
        "        try {",
        "            def cap = (params.max_memory ?: '128.GB') as nextflow.util.MemoryUnit",
        "            return (obj.compareTo(cap) == 1) ? cap : obj",
        "        } catch (all) { return obj }",
        "    } else if (type == 'time') {",
        "        try {",
        "            def cap = (params.max_time ?: '72.h') as nextflow.util.Duration",
        "            return (obj.compareTo(cap) == 1) ? cap : obj",
        "        } catch (all) { return obj }",
        "    } else if (type == 'cpus') {",
        "        try {",
        "            return Math.min(obj as int, (params.max_cpus ?: 32) as int)",
        "        } catch (all) { return obj }",
        "    }",
        "    return obj",
        "}",
        "",
        "process {",
    ]
    for r in rows:
        # Emit calibrated overrides for non-trivial or flagged processes; skip tiny well-sized utilities.
        if r["max_rss_gb"] < 0.25 and r["max_dur_min"] < 5.0 and r["diagnostics"] == "WELL_SIZED":
            continue
        # Embed empirical telemetry context directly above each withName selector for reviewability.
        comment = (
            f"    // {r['process_name']} ({r['source']}, N={r['n_denet'] + r['n_trace']}): "
            f"peakRSS={r['max_rss_gb']}GB, maxCPU={r['max_cpu_pct']}%, maxTime={r['max_dur_min']}m | {r['diagnostics']}"
        )
        lines.append(comment)
        lines.append(f"    withName: '{r['process_name']}' {{")
        # Use static cpus=1 for single-threaded tasks and clamped retry-escalating closures otherwise.
        if r["rec_cpus"] == 1:
            lines.append("        cpus   = 1")
        else:
            lines.append(f"        cpus   = {{ denetClampResource({r['rec_cpus']}, 'cpus') }}")
        lines.append(f"        memory = {{ denetClampResource({r['rec_mem_gb']}.GB * task.attempt, 'memory') }}")
        lines.append(f"        time   = {{ denetClampResource({r['rec_time_h']}.h * task.attempt, 'time') }}")
        # Enable optional node-local scratch staging for I/O-bound processes when configured.
        if "IO_BOUND_USE_SCRATCH_OR_SMALLER_BATCH" in r["diagnostics"]:
            lines.append("        scratch = { params.get('use_scratch', false) ? (params.get('scratch_dir', null) ?: true) : false }")
        lines.append("    }")
    lines.append("}")
    lines.append("")
    # Persist the generated Nextflow config override in UTF-8.
    out_path.write_text("\n".join(lines), encoding="utf-8")


def write_markdown_report(rows: List[dict], out_path: pathlib.Path) -> None:
    """Write a concise Markdown summary highlighting hazards, I/O pressure, and savings."""
    # Partition audited processes into risk, waste, and I/O-bound categories
    hazards = [
        r for r in rows
        if any(k in r["diagnostics"] for k in ("OOM_RISK", "TIMEOUT_RISK", "CPU_OVERSUBSCRIBED"))
    ]
    waste = [
        r for r in rows
        if any(k in r["diagnostics"] for k in ("MEM_OVERALLOCATED", "CPU_OVERALLOCATED"))
    ]
    io_bound = [r for r in rows if "IO_BOUND" in r["diagnostics"]]

    # Build top-level counts and the Markdown comparison table header
    md = [
        "# Denet + Nextflow Resource Optimisation Report",
        "",
        f"- **Processes audited**: `{len(rows)}`",
        f"- **Crash / oversubscription hazards**: `{len(hazards)}`",
        f"- **Over-allocated processes (SLURM backfill savings)**: `{len(waste)}`",
        f"- **I/O-bound candidates (`-profile scratch` / smaller batches)**: `{len(io_bound)}`",
        "",
        "## Priority Findings",
        "",
        "| Process | Source | N | Peak RSS | Cur → Rec Mem | Max CPU | Cur → Rec CPU | Max Time | Cur → Rec Time | Diagnostics |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    # List unique priority processes ordered by severity: hazards -> I/O-bound -> waste
    shown = []
    for grp in (hazards, io_bound, waste):
        for r in grp:
            if r["process_name"] not in shown:
                shown.append(r["process_name"])
                cur_m = f"{r['cur_mem_gb']}G" if r["cur_mem_gb"] > 0 else "-"
                cur_c = str(r["cur_cpus"]) if r["cur_cpus"] > 0 else "-"
                cur_t = f"{r['cur_time_h']}h" if r["cur_time_h"] > 0 else "-"
                md.append(
                    f"| `{r['process_name']}` | {r['source']} | {r['n_denet'] + r['n_trace']} "
                    f"| {r['max_rss_gb']} GB | {cur_m} → **{r['rec_mem_gb']}G** "
                    f"| {r['max_cpu_pct']}% | {cur_c} → **{r['rec_cpus']}** "
                    f"| {r['max_dur_min']}m | {cur_t} → **{r['rec_time_h']}h** "
                    f"| `{r['diagnostics']}` |"
                )
    if not shown:
        md.append("| *(All audited processes are well sized)* | - | 0 | - | - | - | - | - | - | `WELL_SIZED` |")
    # Append drop-in command showing how to apply the generated config without editing repo files
    md.append("")
    md.append("## Applying Recommendations")
    md.append("")
    md.append("Test or override directly on your next run without modifying repository files:")
    md.append("```bash")
    md.append("nextflow run main.nf -profile wits,medium,balanced,denet -c <outdir>/telemetry/denet/resources.recommended.config -resume")
    md.append("```")
    md.append("")
    out_path.write_text("\n".join(md), encoding="utf-8")


def main() -> int:
    """CLI entrypoint coordinating telemetry loading, optimisation, and report generation."""
    # Parse command-line inputs and headroom multipliers
    parser = argparse.ArgumentParser(
        description="Optimise Nextflow process resource allocations from denet JSONL and/or Nextflow trace files."
    )
    parser.add_argument(
        "--denet-dir",
        action="append",
        default=[],
        help="Directory containing *.denet.jsonl files (may be repeated)",
    )
    parser.add_argument(
        "--trace",
        action="append",
        default=[],
        help="Nextflow *_trace.txt file or glob pattern (may be repeated)",
    )
    parser.add_argument("--outdir", required=True, help="Output directory for reports & recommended config")
    parser.add_argument("--mem-headroom", type=float, default=1.35, help="Memory headroom multiplier (default: 1.35)")
    parser.add_argument("--jvm-headroom", type=float, default=1.50, help="JVM memory headroom multiplier (default: 1.50)")
    parser.add_argument("--time-headroom", type=float, default=1.60, help="Walltime headroom multiplier (default: 1.60)")
    parser.add_argument("--min-mem-gb", type=int, default=2, help="Minimum memory floor in GB (default: 2)")
    args = parser.parse_args()

    # Ensure output directory exists before writing TSV, Markdown, and Nextflow config artefacts.
    out_dir = pathlib.Path(args.outdir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Load trace records first so their leaf process names guide denet filename resolution.
    trace_by_proc, fails_by_proc = load_trace_records(args.trace)
    known_leaves = set(trace_by_proc) | set(fails_by_proc)
    denet_by_proc = load_denet_records(args.denet_dir, known_leaf_names=known_leaves)

    # Synthesise per-process recommendations and diagnostic flags.
    rows = synthesise_recommendations(
        denet_by_proc,
        trace_by_proc,
        fails_by_proc,
        mem_headroom=args.mem_headroom,
        jvm_headroom=args.jvm_headroom,
        time_headroom=args.time_headroom,
        min_mem_gb=args.min_mem_gb,
    )

    # Define deterministic column ordering for the machine-readable TSV telemetry audit.
    tsv_fields = [
        "process_name",
        "source",
        "n_denet",
        "n_trace",
        "oom_137",
        "timeout_140",
        "cur_cpus",
        "cur_mem_gb",
        "cur_time_h",
        "p95_rss_gb",
        "max_rss_gb",
        "rss_spike_ratio",
        "avg_cpu_pct",
        "sustained_cpu_pct",
        "max_cpu_pct",
        "max_threads",
        "p95_dur_min",
        "max_dur_min",
        "max_read_gb",
        "max_rchar_gb",
        "rec_cpus",
        "rec_mem_gb",
        "rec_time_h",
        "mem_delta_gb",
        "diagnostics",
    ]
    tsv_path = out_dir / "resource_optimisation_report.tsv"
    with tsv_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=tsv_fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    # Write human-readable Markdown report and Nextflow config override file
    md_path = out_dir / "resource_optimisation_report.md"
    cfg_path = out_dir / "resources.recommended.config"
    write_markdown_report(rows, md_path)
    write_recommended_config(rows, cfg_path)

    # Print completion notice to stderr so stdout remains clean for callers
    print(
        f"[denet-opt] Audited {len(rows)} processes -> {tsv_path.name}, {md_path.name}, {cfg_path.name}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
