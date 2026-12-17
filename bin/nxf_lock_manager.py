#!/usr/bin/env python3
"""
nxf_lock_manager.py
Unified, strictly workflow-scoped Nextflow & Apptainer/Singularity cache and lock manager
for CNV-Caller-Combiner.

Strict Scope Isolation Guarantees:
- NEVER touches Nextflow locks outside a verified CNV-Caller-Combiner repository root
  (must contain `containers/container_manifest.lock.json` and `main.nf` or `cnv-caller-combiner.nf`).
- NEVER touches container images, pull locks, or temp blobs in a shared Apptainer/Singularity
  cache that do not belong to `containers/container_manifest.lock.json`.
  Foreign images, foreign `.*.img.lock` files, and unscoped generic `tmp-copy-*` blobs are
  strictly ignored and never modified or deleted.
- Kernel flock()/lockf() probing + local PID + SLURM workdir-aware self-job exclusion:
  automatically excludes the calling $SLURM_JOB_ID so sbatch scripts can safely run `clean`
  WITHOUT `--force` while protecting any live sibling Nextflow run.
- Zero external dependencies: pure standard Python 3.

Usage:
  python3 bin/nxf_lock_manager.py status [--project-dir DIR] [--json]
  python3 bin/nxf_lock_manager.py clean [--project-dir DIR] [--dry-run] [--include-cache] [--force]
  python3 bin/nxf_lock_manager.py cache-status [--cache-dir DIR] [--manifest FILE] [--json]
  python3 bin/nxf_lock_manager.py cache-clean [--cache-dir DIR] [--manifest FILE] [--purge-corrupt] [--dry-run]
  python3 bin/nxf_lock_manager.py cache-sync --src SRC_DIR --dst DST_DIR [--manifest FILE] [--dry-run]
  python3 bin/nxf_lock_manager.py preflight [--manifest FILE] [--cache-dirs DIR1,DIR2] [--strict] [--json]
"""

from __future__ import annotations

import argparse
import errno
import fcntl
import glob
import json
import os
import shutil
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path
from typing import Any

# Minimum plausible byte size for a valid container SIF/IMG (rejects 0-byte / text-error stubs)
MIN_VALID_SIF_BYTES = 1024 * 1024  # 1 MiB

# Known magic signatures in Singularity/Apptainer SIF or SquashFS container images
SIF_MAGIC_SIGNATURES = (
    b"#!/usr/bin/env run-singularity",
    b"#!/usr/bin/env apptainer",
    b"SIF_MAGIC",
    b"hsqs",  # little-endian SquashFS
    b"sqsh",  # big-endian SquashFS
)

# Default location of the repository's canonical container manifest lockfile
DEFAULT_MANIFEST_PATH = str(
    Path(__file__).resolve().parent.parent / "containers" / "container_manifest.lock.json"
)


def is_cnv_caller_combiner_repo(project_dir: str) -> tuple[bool, str]:
    """Verify project_dir is a genuine CNV-Caller-Combiner checkout before mutating locks."""
    root = Path(project_dir).resolve()
    manifest = root / "containers" / "container_manifest.lock.json"
    # Require both a recognised Nextflow entrypoint and the pipeline container manifest
    has_entry = (root / "cnv-caller-combiner.nf").is_file() or (root / "main.nf").is_file()
    if not has_entry:
        return False, f"Missing main.nf / cnv-caller-combiner.nf in {root}"
    if not manifest.is_file():
        return False, f"Missing containers/container_manifest.lock.json in {root}"
    # Parse the manifest and assert its pipeline identifier matches this workflow
    try:
        meta = json.loads(manifest.read_text(encoding="utf-8"))
        if meta.get("pipeline") != "CNV-Caller-Combiner":
            return False, f"Manifest pipeline is '{meta.get('pipeline')}', not 'CNV-Caller-Combiner'"
    except Exception as exc:
        return False, f"Unreadable manifest {manifest}: {exc}"
    return True, str(manifest)


def load_manifest_sif_whitelist(manifest_path: str | None = None) -> set[str]:
    """Return the exact set of .img and .sif filenames owned by CNV-Caller-Combiner."""
    # Refuse to operate on missing or third-party container manifests
    mpath = Path(manifest_path or DEFAULT_MANIFEST_PATH)
    if not mpath.is_file():
        raise FileNotFoundError(f"CNV-Caller-Combiner container manifest not found: {mpath}")
    data = json.loads(mpath.read_text(encoding="utf-8"))
    if data.get("pipeline") != "CNV-Caller-Combiner":
        raise ValueError(f"Refusing non-CNV-Caller-Combiner manifest: {mpath}")
    # Include both .img and .sif extensions because Apptainer/Singularity caches vary by version
    allowed: set[str] = set()
    for entry in (data.get("containers") or {}).values():
        sif_name = (entry.get("sif_filename") or "").strip()
        if not sif_name:
            continue
        allowed.add(sif_name)
        if sif_name.endswith(".img"):
            allowed.add(sif_name[:-4] + ".sif")
        elif sif_name.endswith(".sif"):
            allowed.add(sif_name[:-4] + ".img")
    return allowed


def _match_manifest_scoped_name(filename: str, allowed_sifs: set[str]) -> tuple[str | None, str | None]:
    """Classify filename strictly against CNV-Caller-Combiner's manifest whitelist.

    Returns (category, owner_sif) where category is one of:
      'image', 'lock', 'partial', or (None, None) if foreign/unscoped.
    """
    # Exact match for a final container image owned by this pipeline
    if filename in allowed_sifs:
        return "image", filename
    # Match lock files or staging temp files tied explicitly to a whitelisted container name
    for sif in allowed_sifs:
        if filename == f".{sif}.lock" or filename == f"{sif}.lock":
            return "lock", sif
        if (
            filename == f"{sif}.tmp"
            or (filename.startswith(f"{sif}.pulling.") and filename.endswith(".tmp"))
            or (filename.startswith(f".sync.{sif}.") and filename.endswith(".tmp"))
        ):
            return "partial", sif
    # Anything not explicitly anchored to the manifest is treated as foreign and ignored
    return None, None


def is_file_flock_held(path: str) -> bool:
    """Probe via non-blocking POSIX flock() / lockf() whether another process holds a kernel lock."""
    # Reject missing files before attempting to open a file descriptor.
    if not os.path.isfile(path):
        return False
    fd = None
    try:
        # Open read-write when possible (required by lockf on Linux), falling back to read-only.
        try:
            fd = os.open(path, os.O_RDWR)
        except OSError:
            fd = os.open(path, os.O_RDONLY)
        # First probe BSD flock() exclusive contention (non-blocking).
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
            fcntl.flock(fd, fcntl.LOCK_UN)
        except OSError as exc:
            # EACCES/EAGAIN/EWOULDBLOCK indicates another live process owns the lock.
            if exc.errno in (errno.EACCES, errno.EAGAIN, errno.EWOULDBLOCK):
                return True
        # Next probe POSIX fcntl/lockf() exclusive contention (used by Java/LevelDB).
        try:
            fcntl.lockf(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
            fcntl.lockf(fd, fcntl.LOCK_UN)
        except OSError as exc:
            if exc.errno in (errno.EACCES, errno.EAGAIN, errno.EWOULDBLOCK):
                return True
        return False
    except OSError:
        return False
    finally:
        # Always release the descriptor to avoid leaking open handles during directory scans.
        if fd is not None:
            try:
                os.close(fd)
            except OSError:
                pass


def is_valid_sif_image(path: str, min_bytes: int = MIN_VALID_SIF_BYTES) -> tuple[bool, str]:
    """Verify a .img/.sif file is non-empty, >= min_bytes, and contains SIF/SquashFS magic bytes."""
    # Reject missing paths, directories, and truncated stubs below the 1 MiB threshold.
    try:
        st = os.stat(path)
    except OSError as exc:
        return False, f"stat_error:{exc.errno}"
    if not os.path.isfile(path):
        return False, "not_a_regular_file"
    if st.st_size < min_bytes:
        return False, f"too_small:{st.st_size}_bytes"
    # Inspect the first 4 KiB for Singularity/Apptainer SIF or SquashFS magic headers.
    try:
        with open(path, "rb") as fh:
            head = fh.read(4096)
    except OSError as exc:
        return False, f"read_error:{exc.errno}"
    # Require at least one recognised container header signature to reject HTML/JSON error downloads.
    if any(sig in head for sig in SIF_MAGIC_SIGNATURES):
        return True, "valid_sif"
    return False, "unrecognised_header"


def get_active_nextflow_pids() -> list[int]:
    """Detect local running Nextflow / Java master processes for current user."""
    pids: list[int] = []
    my_pid = os.getpid()
    # Query pgrep scoped to the current user and exclude this helper script's own PID
    try:
        current_user = os.getenv("USER", "")
        cmd = ["pgrep", "-u", current_user, "-f", r"nextflow.*\.jar|nextflow run"]
        out = subprocess.check_output(cmd, stderr=subprocess.DEVNULL, text=True)
        for line in out.strip().splitlines():
            if line.strip():
                pid = int(line.strip())
                if pid != my_pid:
                    pids.append(pid)
    except Exception:
        pass
    return pids


def get_active_container_pull_pids() -> list[int]:
    """Detect local running apptainer/singularity pull or build processes for current user."""
    pids: list[int] = []
    my_pid = os.getpid()
    # Detect active pull/build/oci commands so in-flight partial blobs are never deleted
    try:
        current_user = os.getenv("USER", "")
        cmd = ["pgrep", "-u", current_user, "-f", r"(apptainer|singularity)\s+(pull|build|oci)"]
        out = subprocess.check_output(cmd, stderr=subprocess.DEVNULL, text=True)
        for line in out.strip().splitlines():
            if line.strip():
                pid = int(line.strip())
                if pid != my_pid:
                    pids.append(pid)
    except Exception:
        pass
    return pids


def get_active_slurm_jobs(exclude_job_id: str | None = None) -> list[dict[str, str]]:
    """Detect active SLURM master jobs that might be running Nextflow for the user."""
    jobs: list[dict[str, str]] = []
    current_user = os.getenv("USER", "")
    if not current_user:
        return jobs
    excl = str(exclude_job_id).strip() if exclude_job_id else ""
    try:
        # Request job ID, name, state, reason, and submission working directory (%Z)
        cmd = ["squeue", "-u", current_user, "-h", "-o", "%i|%j|%T|%R|%Z"]
        out = subprocess.check_output(cmd, stderr=subprocess.DEVNULL, text=True)
        for line in out.strip().splitlines():
            parts = line.strip().split("|")
            if len(parts) >= 3:
                job_id, job_name, state = parts[0].strip(), parts[1].strip(), parts[2].strip()
                # Exclude the calling SLURM job (or matching array parent) to avoid self-blocking
                if excl and (job_id == excl or job_id.split("_")[0] == excl.split("_")[0]):
                    continue
                if state in ("RUNNING", "CONFIGURING", "COMPLETING"):
                    # Ignore interactive login shells so users can clean locks from interactive nodes
                    name_lower = job_name.lower()
                    if name_lower in ("bash", "sh", "zsh", "tcsh", "login", "interactive"):
                        continue
                    jobs.append(
                        {
                            "id": job_id,
                            "name": job_name,
                            "state": state,
                            "workdir": parts[4].strip() if len(parts) > 4 else "",
                        }
                    )
    except Exception:
        pass
    return jobs


def _slurm_jobs_matching_project(slurm_jobs: list[dict[str, str]], project_dir: str) -> list[dict[str, str]]:
    """Filter SLURM jobs strictly to those running inside project_dir (or unknown workdir conservatively)."""
    norm_proj = os.path.realpath(project_dir)
    matched: list[dict[str, str]] = []
    for job in slurm_jobs:
        wd = (job.get("workdir") or "").strip()
        # Conservatively retain jobs with unknown working directories to prevent false-positive cleans
        if not wd:
            matched.append(job)
            continue
        # Match exact, nested child, or enclosing parent paths after resolving symlinks
        norm_wd = os.path.realpath(wd)
        if norm_wd == norm_proj or norm_wd.startswith(norm_proj + os.sep) or norm_proj.startswith(norm_wd + os.sep):
            matched.append(job)
    return matched


def find_nxf_locks(project_dir: str) -> list[str]:
    """Find all LevelDB LOCK files strictly inside project_dir/.nextflow/cache."""
    # Canonicalise cache root before scanning session subdirectories
    cache_root = os.path.realpath(os.path.join(project_dir, ".nextflow", "cache"))
    if not os.path.isdir(cache_root):
        return []
    candidates = glob.glob(os.path.join(cache_root, "*", "db", "LOCK"))
    candidates.extend(glob.glob(os.path.join(cache_root, "db", "LOCK")))
    # Guard against symlink escape outside project_dir/.nextflow/cache
    safe: list[str] = []
    for p in sorted(set(candidates)):
        real_p = os.path.realpath(p)
        if real_p.startswith(cache_root + os.sep):
            safe.append(p)
    return safe


def parse_session_from_lock(lock_path: str) -> str:
    """Extract session UUID from lock path."""
    # Expect layout .../.nextflow/cache/<session_uuid>/db/LOCK
    parts = lock_path.split(os.sep)
    try:
        db_idx = parts.index("db")
        if db_idx > 0 and parts[db_idx - 1] != "cache":
            return parts[db_idx - 1]
    except ValueError:
        pass
    return "unknown_session"


def inspect_locks(
    project_dir: str,
    exclude_job_id: str | None = None,
) -> tuple[list[dict[str, Any]], bool]:
    """Analyze all Nextflow LevelDB lock files under project_dir and classify as ACTIVE or ORPHANED."""
    # Gather lock files alongside live local Nextflow PIDs and project-scoped SLURM jobs
    lock_files = find_nxf_locks(project_dir)
    local_pids = get_active_nextflow_pids()
    if exclude_job_id is None:
        exclude_job_id = os.getenv("SLURM_JOB_ID")
    # Support older monkeypatched test doubles that accept zero arguments
    try:
        slurm_jobs = get_active_slurm_jobs(exclude_job_id=exclude_job_id)
    except TypeError:
        slurm_jobs = get_active_slurm_jobs()
    project_slurm_jobs = _slurm_jobs_matching_project(slurm_jobs, project_dir)

    # Treat any live local PID or project-scoped SLURM job as an active Nextflow session.
    is_nextflow_running = bool(local_pids or project_slurm_jobs)
    results: list[dict[str, Any]] = []
    now = time.time()

    # Evaluate every discovered LevelDB LOCK file for age and kernel-level lock ownership.
    for l_path in lock_files:
        session_id = parse_session_from_lock(l_path)
        # Compute human-readable modification timestamp and age in minutes.
        try:
            mtime = os.path.getmtime(l_path)
            age_sec = max(0.0, now - mtime)
            mtime_str = datetime.fromtimestamp(mtime).strftime("%Y-%m-%d %H:%M:%S")
        except OSError:
            mtime = now
            age_sec = 0.0
            mtime_str = "unknown"

        # Probe POSIX/BSD locks directly on the file descriptor to catch remote or same-node writers.
        flock_held = is_file_flock_held(l_path)

        # NEVER classify a lock as ORPHANED purely because age >= 24h while a kernel flock,
        # live local Nextflow PID, or SLURM master job in this project is actively running.
        if flock_held:
            status = "ACTIVE"
            reason = "Kernel flock/lockf actively held by live process"
            is_nextflow_running = True
        elif is_nextflow_running:
            status = "ACTIVE"
            reason = (
                f"Active local PIDs: {local_pids} or SLURM jobs: "
                f"{[j['id'] for j in project_slurm_jobs]}"
            )
        else:
            status = "ORPHANED"
            reason = "No kernel lock, active Nextflow PID, or SLURM job holds this lock"

        # Record structured status fields for both CLI table formatting and --json output.
        results.append(
            {
                "path": l_path,
                "session": session_id,
                "mtime": mtime_str,
                "age_min": round(age_sec / 60.0, 1),
                "flock_held": flock_held,
                "status": status,
                "reason": reason,
            }
        )

    return results, is_nextflow_running


def resolve_default_cache_dirs(explicit_dirs: str | None = None) -> list[str]:
    """Return deduplicated container cache directories in priority order."""
    raw: list[str] = []
    # Prefer CLI-supplied paths; otherwise read Nextflow Apptainer/Singularity environment defaults
    if explicit_dirs:
        for tok in explicit_dirs.replace(":", ",").split(","):
            if tok.strip():
                raw.append(os.path.expanduser(tok.strip()))
    else:
        for env_var in ("NXF_APPTAINER_CACHEDIR", "NXF_SINGULARITY_CACHEDIR"):
            val = os.getenv(env_var, "").strip()
            if val:
                raw.append(os.path.expanduser(val))
        raw.append(os.path.expanduser("~/.apptainer/cache"))
    # Deduplicate normalised absolute paths while preserving priority order
    seen: set[str] = set()
    out: list[str] = []
    for d in raw:
        norm = os.path.abspath(d)
        if norm not in seen:
            seen.add(norm)
            out.append(norm)
    return out


def inspect_container_cache(
    cache_dir: str,
    manifest_path: str | None = None,
    min_age_min: float = 15.0,
) -> dict[str, Any]:
    """Audit ONLY CNV-Caller-Combiner manifest-owned files inside cache_dir.

    Foreign pipeline images, foreign locks, and unscoped generic temp files are counted
    as `foreign_ignored_count` and NEVER flagged for modification or deletion.
    """
    # Load the strict filename whitelist before touching or inspecting the cache directory
    allowed_sifs = load_manifest_sif_whitelist(manifest_path)
    cache_path = Path(cache_dir)
    report: dict[str, Any] = {
        "cache_dir": str(cache_path),
        "manifest": manifest_path or DEFAULT_MANIFEST_PATH,
        "exists": cache_path.is_dir(),
        "valid_images": [],
        "corrupt_images": [],
        "stale_locks": [],
        "active_locks": [],
        "orphan_partials": [],
        "foreign_ignored_count": 0,
        "reclaimable_bytes": 0,
        "reclaimable_mb": 0.0,
    }
    # Return an empty exists=False audit cleanly when the cache directory has not been created yet.
    if not cache_path.is_dir():
        return report

    # Snapshot active container pull PIDs once so in-flight pulls are never flagged as orphans.
    pull_pids = get_active_container_pull_pids()
    now = time.time()

    # Classify each top-level file strictly against the pipeline manifest whitelist.
    for entry in sorted(cache_path.iterdir(), key=lambda p: p.name):
        if entry.is_dir():
            continue
        name = entry.name
        # Skip and count foreign files without ever inspecting or deleting them.
        category, owner_sif = _match_manifest_scoped_name(name, allowed_sifs)
        if category is None:
            report["foreign_ignored_count"] += 1
            continue

        # Capture file size and modification age safely against concurrent removals.
        try:
            st = entry.stat()
            size = st.st_size
            age_min = max(0.0, (now - st.st_mtime) / 60.0)
        except OSError:
            continue

        # Categorise lock files as active vs stale using flock() plus recent pull heuristics
        if category == "lock":
            held = is_file_flock_held(str(entry)) or (bool(pull_pids) and age_min < min_age_min)
            rec = {
                "path": str(entry),
                "name": name,
                "owner_sif": owner_sif,
                "age_min": round(age_min, 1),
                "flock_held": held,
            }
            if held:
                report["active_locks"].append(rec)
            else:
                report["stale_locks"].append(rec)
        # Categorise partial download blobs and mark safe for removal once pulls finish or age out
        elif category == "partial":
            rec = {
                "path": str(entry),
                "name": name,
                "owner_sif": owner_sif,
                "size_bytes": size,
                "size_mb": round(size / (1024 * 1024), 2),
                "age_min": round(age_min, 1),
                "safe_to_remove": (not pull_pids) or (age_min >= min_age_min),
            }
            report["orphan_partials"].append(rec)
            if rec["safe_to_remove"]:
                report["reclaimable_bytes"] += size
        # Validate manifest-owned SIF/IMG images via size floor and magic bytes
        elif category == "image":
            ok, reason = is_valid_sif_image(str(entry))
            rec = {
                "path": str(entry),
                "name": name,
                "size_mb": round(size / (1024 * 1024), 2),
                "reason": reason,
            }
            if ok:
                report["valid_images"].append(rec)
            else:
                report["corrupt_images"].append(rec)

    report["reclaimable_mb"] = round(report["reclaimable_bytes"] / (1024 * 1024), 2)
    return report


def clean_container_cache(
    cache_dir: str,
    manifest_path: str | None = None,
    min_age_min: float = 15.0,
    purge_corrupt: bool = False,
    dry_run: bool = False,
    force: bool = False,
) -> dict[str, Any]:
    """Remove ONLY CNV-Caller-Combiner manifest-owned stale locks, partial pulls, and optional corrupt stubs."""
    # Run a read-only audit first so all removals stay strictly within manifest scope
    audit = inspect_container_cache(cache_dir, manifest_path=manifest_path, min_age_min=min_age_min)
    removed: list[str] = []
    skipped: list[str] = []
    reclaimed = 0

    # Step 1: Purge stale pull lock files (active locks are never touched)
    for lock in audit["stale_locks"]:
        if dry_run:
            removed.append(f"[DRY-RUN] {lock['path']}")
        else:
            try:
                os.remove(lock["path"])
                removed.append(lock["path"])
            except OSError:
                skipped.append(lock["path"])

    # Step 2: Purge orphaned partial pull/sync temp files unless protected by an active pull
    for partial in audit["orphan_partials"]:
        if not partial["safe_to_remove"] and not force:
            skipped.append(partial["path"])
            continue
        if dry_run:
            removed.append(f"[DRY-RUN] {partial['path']}")
            reclaimed += partial["size_bytes"]
        else:
            try:
                os.remove(partial["path"])
                removed.append(partial["path"])
                reclaimed += partial["size_bytes"]
            except OSError:
                skipped.append(partial["path"])

    # Step 3: Optionally purge corrupt/truncated manifest-owned .img/.sif stubs
    if purge_corrupt:
        for bad in audit["corrupt_images"]:
            if dry_run:
                removed.append(f"[DRY-RUN] {bad['path']}")
            else:
                try:
                    os.remove(bad["path"])
                    removed.append(bad["path"])
                except OSError:
                    skipped.append(bad["path"])

    # Return a clean summary dict with removed/skipped inventories and reclaimed space.
    return {
        "cache_dir": cache_dir,
        "manifest": audit["manifest"],
        "dry_run": dry_run,
        "removed_count": len(removed),
        "skipped_count": len(skipped),
        "foreign_ignored_count": audit["foreign_ignored_count"],
        "reclaimed_mb": round(reclaimed / (1024 * 1024), 2),
        "removed": removed,
        "skipped": skipped,
    }


def sync_container_cache(
    src_dir: str,
    dst_dir: str,
    manifest_path: str | None = None,
    dry_run: bool = False,
) -> dict[str, Any]:
    """Atomically sync ONLY CNV-Caller-Combiner manifest-owned valid SIF/IMG images from src_dir to dst_dir."""
    # Enforce strict manifest whitelisting before reading source mirror or creating destination dir.
    allowed_sifs = load_manifest_sif_whitelist(manifest_path)
    src_path = Path(src_dir)
    dst_path = Path(dst_dir)
    summary: dict[str, Any] = {
        "src_dir": str(src_path),
        "dst_dir": str(dst_path),
        "manifest": manifest_path or DEFAULT_MANIFEST_PATH,
        "synced": [],
        "already_present": [],
        "skipped_invalid_src": [],
        "foreign_ignored_count": 0,
        "dry_run": dry_run,
    }
    if not src_path.is_dir():
        return summary
    if not dry_run:
        dst_path.mkdir(parents=True, exist_ok=True)

    # Copy each verified manifest-owned image via a PID-scoped temp file and atomic os.replace()
    for entry in sorted(src_path.iterdir(), key=lambda p: p.name):
        if entry.is_dir():
            continue
        if entry.name not in allowed_sifs:
            summary["foreign_ignored_count"] += 1
            continue
        # Validate the resolved source image before copying to avoid propagating corrupt mirrors
        real_src = entry.resolve()
        ok_src, reason_src = is_valid_sif_image(str(real_src))
        if not ok_src:
            summary["skipped_invalid_src"].append({"name": entry.name, "reason": reason_src})
            continue

        # Skip images that already exist and pass validation at the destination
        target = dst_path / entry.name
        if target.exists():
            ok_dst, _ = is_valid_sif_image(str(target))
            if ok_dst:
                summary["already_present"].append(entry.name)
                continue

        if dry_run:
            summary["synced"].append(f"[DRY-RUN] {entry.name}")
            continue

        # Stage to a temporary filename in the destination directory for POSIX atomic rename
        tmp_target = dst_path / f".sync.{entry.name}.{os.getpid()}.tmp"
        try:
            shutil.copy2(str(real_src), str(tmp_target))
            ok_tmp, reason_tmp = is_valid_sif_image(str(tmp_target))
            if not ok_tmp:
                raise RuntimeError(f"Post-copy SIF validation failed ({reason_tmp})")
            os.replace(str(tmp_target), str(target))
            summary["synced"].append(entry.name)
        finally:
            # Clean up any leftover staging file if the copy or validation raised an exception
            if tmp_target.exists():
                try:
                    tmp_target.unlink()
                except OSError:
                    pass
    return summary


def preflight_manifest(
    manifest_path: str,
    cache_dirs: list[str],
    required_keys: list[str] | None = None,
) -> dict[str, Any]:
    """Check CNV-Caller-Combiner container_manifest.lock.json entries across cache_dirs."""
    # Verify manifest identity before scanning cache directories
    data = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    if data.get("pipeline") != "CNV-Caller-Combiner":
        raise ValueError(f"Refusing non-CNV-Caller-Combiner manifest: {manifest_path}")
    containers = data.get("containers") or {}
    present: list[dict[str, Any]] = []
    missing: list[dict[str, Any]] = []
    corrupt: list[dict[str, Any]] = []

    # Check every required container across all candidate cache roots (trying both .img and .sif)
    for name, entry in sorted(containers.items()):
        if required_keys and name not in required_keys:
            continue
        sif_name = entry.get("sif_filename", "")
        alt_name = sif_name[:-4] + ".sif" if sif_name.endswith(".img") else sif_name[:-4] + ".img"
        found_valid = None
        found_corrupt = None
        for cdir in cache_dirs:
            for cand_name in (sif_name, alt_name):
                if not cand_name:
                    continue
                cand = os.path.join(cdir, cand_name)
                if os.path.exists(cand):
                    ok, reason = is_valid_sif_image(cand)
                    if ok:
                        found_valid = cand
                        break
                    found_corrupt = (cand, reason)
            if found_valid:
                break

        # Record the container status as valid, corrupt, or missing
        if found_valid:
            present.append({"name": name, "path": found_valid, "uri": entry.get("uri", "")})
        elif found_corrupt:
            corrupt.append(
                {"name": name, "path": found_corrupt[0], "reason": found_corrupt[1], "uri": entry.get("uri", "")}
            )
        else:
            missing.append({"name": name, "sif_filename": sif_name, "uri": entry.get("uri", "")})

    return {
        "manifest": manifest_path,
        "cache_dirs": cache_dirs,
        "total_checked": len(present) + len(missing) + len(corrupt),
        "present_count": len(present),
        "missing_count": len(missing),
        "corrupt_count": len(corrupt),
        "ready": (len(missing) == 0 and len(corrupt) == 0),
        "present": present,
        "missing": missing,
        "corrupt": corrupt,
    }


def cmd_status(project_dir: str, as_json: bool = False) -> int:
    """Print the current Nextflow LevelDB lock status report for project_dir."""
    results, is_running = inspect_locks(project_dir)
    if as_json:
        print(json.dumps({"project_dir": project_dir, "is_running": is_running, "locks": results}, indent=2))
        return 0
    # Render a formatted human-readable lock status table
    print("=" * 80)
    print(f" NEXTFLOW LOCK STATUS REPORT (CNV-Caller-Combiner): {project_dir}")
    print("=" * 80)
    if not results:
        print("  ✓ No Nextflow LOCK files detected. Cache directory is clean.")
        print("=" * 80)
        return 0

    print(f" Found {len(results)} LOCK file(s):")
    print(f" {'SESSION UUID':<38} {'AGE (min)':<10} {'STATUS':<18} {'MODIFIED'}")
    print("-" * 80)
    for r in results:
        status_label = "ACTIVE" if r["status"] == "ACTIVE" else "ORPHANED"
        flock_tag = " [flock]" if r.get("flock_held") else ""
        print(f" {r['session']:<38} {r['age_min']:<10} {status_label + flock_tag:<18} {r['mtime']}")
    print("-" * 80)
    if is_running:
        print("  Notice: Active Nextflow process(es) detected. Active locks are protected.")
    print("=" * 80)
    return 0


def cmd_clean(
    project_dir: str,
    force: bool = False,
    unsafe_force: bool = False,
    dry_run: bool = False,
    include_cache: bool = False,
    cache_dir: str | None = None,
    manifest_path: str | None = None,
) -> int:
    """Safely remove orphaned Nextflow LevelDB locks (and optionally stale cache artefacts)."""
    # Hard guardrail: refuse to touch any directory that is not a verified pipeline checkout
    ok_repo, info = is_cnv_caller_combiner_repo(project_dir)
    if not ok_repo:
        print(
            f"✗ REFUSED: {project_dir} is not a verified CNV-Caller-Combiner repository ({info}). "
            "No locks or caches were modified.",
            file=sys.stderr,
        )
        return 2

    resolved_manifest = manifest_path or info
    results, _ = inspect_locks(project_dir)
    removed_count = 0
    preserved_count = 0

    # Iterate over discovered locks, strictly protecting live kernel locks and active runs
    if not results:
        print("✓ No CNV-Caller-Combiner Nextflow LOCK files found. Nothing to clean.")
    else:
        for r in results:
            lock_file = r["path"]
            # Live kernel flock() overrides even --force; only --unsafe-force can bypass it
            if r.get("flock_held") and not unsafe_force:
                print(
                    f"⚠️  PROTECTED: Live kernel flock held on session {r['session']} "
                    f"(Path: {lock_file}). Refusing to corrupt active LevelDB."
                )
                preserved_count += 1
                continue
            if r["status"] == "ACTIVE" and not force:
                print(f"⚠️  PRESERVED: Active lock for session {r['session']} ({r['reason']}).")
                print("   (Use --force only if you confirmed no sibling run shares this project).")
                preserved_count += 1
                continue

            if dry_run:
                print(f"[DRY-RUN] Would remove orphaned lock for session {r['session']} ({lock_file})")
                removed_count += 1
                continue

            try:
                os.remove(lock_file)
                print(f"✓ REMOVED: Orphaned lock for session {r['session']} (Path: {lock_file})")
                removed_count += 1
            except OSError as exc:
                print(f"✗ ERROR: Could not remove {lock_file}: {exc}", file=sys.stderr)

        print("-" * 80)
        print(f"Clean complete: {removed_count} lock(s) removed, {preserved_count} active lock(s) preserved.")

    # Optionally follow up by cleaning manifest-scoped container locks and partial blobs
    if include_cache:
        for cdir in resolve_default_cache_dirs(cache_dir):
            res = clean_container_cache(cdir, manifest_path=resolved_manifest, dry_run=dry_run, force=force)
            print(
                f"CNV-Caller-Combiner cache [{cdir}]: removed {res['removed_count']} manifest-scoped item(s), "
                f"reclaimed {res['reclaimed_mb']:.2f} MB ({res['foreign_ignored_count']} foreign file(s) untouched)."
            )
    return 0


def main() -> None:
    """Parse CLI subcommands and dispatch lock or container cache management actions."""
    # Register top-level options and all six operational subcommands
    parser = argparse.ArgumentParser(
        description="CNV-Caller-Combiner Scoped Nextflow & Apptainer Cache/Lock Manager."
    )
    parser.add_argument(
        "--project-dir",
        default=os.getcwd(),
        help="Path to CNV-Caller-Combiner repository root (default: current directory).",
    )
    subparsers = parser.add_subparsers(dest="command", help="Available subcommands")

    # Subcommand: status
    st_p = subparsers.add_parser("status", help="List CNV-Caller-Combiner Nextflow locks and kernel/SLURM liveness.")
    st_p.add_argument("--json", action="store_true", help="Emit JSON output.")

    # Subcommand: clean
    clean_p = subparsers.add_parser("clean", help="Safely purge orphaned CNV-Caller-Combiner locks.")
    clean_p.add_argument("--force", action="store_true", help="Override SLURM/PID check (still protects live kernel flock).")
    clean_p.add_argument("--unsafe-force", action="store_true", help="Override even live kernel flock (expert recovery only).")
    clean_p.add_argument("--dry-run", action="store_true", help="Preview deletions without removing files.")
    clean_p.add_argument("--include-cache", action="store_true", help="Also clean manifest-owned stale container locks/partials.")
    clean_p.add_argument("--cache-dir", default=None, help="Container cache directory for --include-cache.")
    clean_p.add_argument("--manifest", default=None, help="Path to CNV-Caller-Combiner container_manifest.lock.json.")

    # Subcommand: cache-status
    cs_p = subparsers.add_parser("cache-status", help="Audit CNV-Caller-Combiner manifest containers inside cache dir.")
    cs_p.add_argument("--cache-dir", default=None, help="Container cache directory (default: env or ~/.apptainer/cache).")
    cs_p.add_argument("--manifest", default=None, help="Path to CNV-Caller-Combiner container_manifest.lock.json.")
    cs_p.add_argument("--json", action="store_true", help="Emit JSON output.")

    # Subcommand: cache-clean
    cc_p = subparsers.add_parser("cache-clean", help="Clean ONLY CNV-Caller-Combiner manifest-owned stale locks/partials.")
    cc_p.add_argument("--cache-dir", default=None, help="Container cache directory (default: env or ~/.apptainer/cache).")
    cc_p.add_argument("--manifest", default=None, help="Path to CNV-Caller-Combiner container_manifest.lock.json.")
    cc_p.add_argument("--min-age-min", type=float, default=15.0, help="Min age (minutes) before treating partial blobs as orphaned.")
    cc_p.add_argument("--purge-corrupt", action="store_true", help="Also delete corrupt/zero-byte manifest-owned .img/.sif stubs.")
    cc_p.add_argument("--dry-run", action="store_true", help="Preview deletions without removing files.")
    cc_p.add_argument("--force", action="store_true", help="Clean manifest-owned partial blobs regardless of age.")

    # Subcommand: cache-sync
    sy_p = subparsers.add_parser("cache-sync", help="Atomically sync ONLY CNV-Caller-Combiner manifest SIFs from mirror cache.")
    sy_p.add_argument("--src", required=True, help="Source mirror cache directory.")
    sy_p.add_argument("--dst", required=True, help="Destination active cache directory.")
    sy_p.add_argument("--manifest", default=None, help="Path to CNV-Caller-Combiner container_manifest.lock.json.")
    sy_p.add_argument("--dry-run", action="store_true", help="Preview sync without copying.")

    # Subcommand: preflight
    pf_p = subparsers.add_parser("preflight", help="Verify CNV-Caller-Combiner manifest containers exist locally.")
    pf_p.add_argument("--manifest", default=None, help="Path to container_manifest.lock.json.")
    pf_p.add_argument("--cache-dirs", default=None, help="Comma- or colon-separated cache directories to search.")
    pf_p.add_argument("--required", default=None, help="Optional comma-separated subset of manifest container keys.")
    pf_p.add_argument("--strict", action="store_true", help="Exit 2 if any container is missing or corrupt.")
    pf_p.add_argument("--json", action="store_true", help="Emit JSON output.")

    # Default to read-only status inspection when no subcommand is supplied.
    args = parser.parse_args()
    project_dir = os.path.abspath(args.project_dir)
    manifest_arg = getattr(args, "manifest", None) or DEFAULT_MANIFEST_PATH

    # Dispatch the chosen operational subcommand and exit with its status code.
    cmd = args.command or "status"
    if cmd == "status":
        sys.exit(cmd_status(project_dir, as_json=getattr(args, "json", False)))
    elif cmd == "clean":
        # Purge orphaned LevelDB locks (and optionally stale manifest-owned cache artefacts).
        sys.exit(
            cmd_clean(
                project_dir,
                force=args.force,
                unsafe_force=args.unsafe_force,
                dry_run=args.dry_run,
                include_cache=args.include_cache,
                cache_dir=args.cache_dir,
                manifest_path=manifest_arg,
            )
        )
    elif cmd == "cache-status":
        # Inspect all resolved cache directories and append manifest preflight summary if available.
        cdirs = resolve_default_cache_dirs(args.cache_dir)
        audits = [inspect_container_cache(d, manifest_path=manifest_arg) for d in cdirs]
        payload: dict[str, Any] = {"caches": audits}
        if os.path.isfile(manifest_arg):
            payload["preflight"] = preflight_manifest(manifest_arg, cdirs)
        # Emit machine-readable JSON or a human-friendly per-cache summary block.
        if args.json:
            print(json.dumps(payload, indent=2))
        else:
            for a in audits:
                print("=" * 80)
                print(f" CNV-CALLER-COMBINER CONTAINER CACHE AUDIT: {a['cache_dir']}")
                print("=" * 80)
                print(f"  Manifest-owned valid SIFs : {len(a['valid_images'])}")
                print(f"  Manifest-owned corrupt    : {len(a['corrupt_images'])}")
                print(f"  Active pull locks         : {len(a['active_locks'])}")
                print(f"  Stale pull locks          : {len(a['stale_locks'])}")
                print(f"  Manifest partial blobs    : {len(a['orphan_partials'])} ({a['reclaimable_mb']:.2f} MB)")
                print(f"  Foreign files untouched   : {a['foreign_ignored_count']}")
                # Print individual stale locks, orphaned partial blobs, and corrupt stubs.
                for item in a["stale_locks"]:
                    print(f"    [STALE LOCK] {item['name']} (age {item['age_min']}m)")
                for item in a["orphan_partials"]:
                    print(f"    [ORPHAN TMP] {item['name']} ({item['size_mb']:.1f} MB, age {item['age_min']}m)")
                for item in a["corrupt_images"]:
                    print(f"    [CORRUPT]    {item['name']} ({item['reason']})")
        sys.exit(0)
    elif cmd == "cache-clean":
        # Clean each configured cache directory and emit structured JSON summaries.
        for cdir in resolve_default_cache_dirs(args.cache_dir):
            res = clean_container_cache(
                cdir,
                manifest_path=manifest_arg,
                min_age_min=args.min_age_min,
                purge_corrupt=args.purge_corrupt,
                dry_run=args.dry_run,
                force=args.force,
            )
            print(json.dumps(res, indent=2))
        sys.exit(0)
    elif cmd == "cache-sync":
        # Mirror manifest-owned containers atomically from source to destination.
        res = sync_container_cache(args.src, args.dst, manifest_path=manifest_arg, dry_run=args.dry_run)
        print(json.dumps(res, indent=2))
        sys.exit(0)
    elif cmd == "preflight":
        # Verify offline container availability and exit 2 under --strict if any image is missing/corrupt.
        if not os.path.isfile(manifest_arg):
            print(f"ERROR: Manifest not found: {manifest_arg}", file=sys.stderr)
            sys.exit(2)
        cdirs = resolve_default_cache_dirs(args.cache_dirs)
        req_keys = [k.strip() for k in args.required.split(",") if k.strip()] if args.required else None
        res = preflight_manifest(manifest_arg, cdirs, required_keys=req_keys)
        if args.json:
            print(json.dumps(res, indent=2))
        else:
            # Summarise present, missing, and corrupt images with an exact recovery command.
            print(
                f"CNV-Caller-Combiner preflight: {res['present_count']}/{res['total_checked']} valid, "
                f"{res['missing_count']} missing, {res['corrupt_count']} corrupt."
            )
            for m in res["missing"]:
                print(f"  [MISSING] {m['name']:16s} -> {m['sif_filename']} ({m['uri']})")
            for c in res["corrupt"]:
                print(f"  [CORRUPT] {c['name']:16s} -> {c['path']} ({c['reason']})")
            if not res["ready"]:
                target_dir = cdirs[0] if cdirs else "~/.apptainer/cache"
                print(f"Action (on login node with internet): ./bin/lock_containers.sh --pull-offline {target_dir}")
        sys.exit(0 if (res["ready"] or not args.strict) else 2)
    else:
        parser.print_help()
        sys.exit(1)


# Run CLI dispatcher when invoked directly.
if __name__ == "__main__":
    main()
