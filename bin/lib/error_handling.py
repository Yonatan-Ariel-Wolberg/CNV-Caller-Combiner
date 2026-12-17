#!/usr/bin/env python3
"""
Purpose:
    Shared error-handling, structured logging, exit-code taxonomy, and debug
    diagnostics library for all CNV-Caller-Combiner Python scripts.
Usage:
    from lib.error_handling import (
        setup_logging, run_with_diagnostics, require_file, require_dir,
        require_columns, log_suppressed_exception, EX_OK, EX_DATAERR, EX_NOINPUT,
    )
Environment Variables:
    CNV_DEBUG      : Set to '1'/'true'/'yes' to enable DEBUG logging and full tracebacks.
    CNV_ERROR_JSON : Optional path to write structured JSON error context on failure.
Author/Context: CNV-Caller-Combiner Shared Diagnostics Library
"""

from __future__ import annotations

import json
import logging
import os
import platform
import subprocess
import sys
import time
import traceback
from pathlib import Path
from typing import Callable, Iterable, Optional

# Standardised POSIX / sysexits exit codes (aligned with nextflow.config fail-fast vs retry classes)
EX_OK = 0          # Clean success
EX_ERROR = 1       # Generic runtime/internal error (fail-fast)
EX_USAGE = 2       # CLI usage / argument error (fail-fast)
EX_DATAERR = 65    # Malformed input data, schema, or header mismatch (fail-fast)
EX_NOINPUT = 66    # Missing input file or directory (fail-fast)
EX_IOERR = 74      # Filesystem I/O or permission error
EX_CONFIG = 78     # Invalid pipeline configuration or environment (fail-fast)
EX_OOM = 137       # Memory exhaustion (triggers Nextflow linear RAM retry)

# Per-process registry counting suppressed parsing/IO warnings by context and exception type.
_SUPPRESSED_COUNTS: dict[str, int] = {}


def is_debug_enabled(explicit: Optional[bool] = None) -> bool:
    """Return True if debugging is enabled via CLI flag or CNV_DEBUG env var."""
    # Prefer an explicit caller flag over the ambient environment variable.
    if explicit is not None:
        return bool(explicit)
    return os.environ.get("CNV_DEBUG", "").strip().lower() in ("1", "true", "yes", "on", "debug")


def setup_logging(
    script_name: str,
    debug: Optional[bool] = None,
    log_file: Optional[str] = None,
) -> logging.Logger:
    """Configure consistent timestamped stderr logging with optional DEBUG verbosity."""
    dbg = is_debug_enabled(debug)
    level = logging.DEBUG if dbg else logging.INFO
    fmt = "%(asctime)s [%(levelname)s] [%(name)s] %(message)s"
    datefmt = "%Y-%m-%d %H:%M:%S"

    # Reset existing handlers and disable root propagation to prevent duplicated log lines.
    logger = logging.getLogger(script_name)
    logger.setLevel(level)
    logger.handlers.clear()
    logger.propagate = False

    # Route all operational messages to stderr so stdout remains clean for piped data outputs.
    stream_handler = logging.StreamHandler(sys.stderr)
    stream_handler.setLevel(level)
    stream_handler.setFormatter(logging.Formatter(fmt=fmt, datefmt=datefmt))
    logger.addHandler(stream_handler)

    # Mirror logs to disk when a persistent diagnostic log file path is requested.
    if log_file:
        Path(log_file).parent.mkdir(parents=True, exist_ok=True)
        fh = logging.FileHandler(log_file, encoding="utf-8")
        fh.setLevel(level)
        fh.setFormatter(logging.Formatter(fmt=fmt, datefmt=datefmt))
        logger.addHandler(fh)

    # Record runtime context once at startup in debug mode for HPC triage.
    if dbg:
        logger.debug(
            "CNV_DEBUG enabled | python=%s | host=%s | cwd=%s | argv=%s",
            platform.python_version(),
            platform.node(),
            os.getcwd(),
            sys.argv,
        )
    return logger


def log_suppressed_exception(
    context: str,
    exc: BaseException,
    logger: Optional[logging.Logger] = None,
    max_verbose: int = 5,
) -> None:
    """
    Replace silent `except ...: pass` blocks with rate-limited structured debug logging
    so malformed records are never silently swallowed when CNV_DEBUG=1 is active.
    """
    # Always increment the summary counter even when debug logging is inactive.
    key = f"{context}:{type(exc).__name__}"
    count = _SUPPRESSED_COUNTS.get(key, 0) + 1
    _SUPPRESSED_COUNTS[key] = count
    if not is_debug_enabled():
        return
    # Emit the first max_verbose occurrences, then a single truncation notice to prevent log floods.
    if count <= max_verbose:
        msg = f"Suppressed {type(exc).__name__} in {context} (occurrence #{count}): {exc}"
        if logger is not None:
            logger.debug(msg)
        else:
            sys.stderr.write(f"[DEBUG] {msg}\n")
    elif count == max_verbose + 1:
        msg = f"Further suppressed {type(exc).__name__} occurrences in {context} silenced..."
        if logger is not None:
            logger.debug(msg)
        else:
            sys.stderr.write(f"[DEBUG] {msg}\n")


def get_suppressed_summary() -> dict[str, int]:
    """Return a snapshot of suppressed-exception counters for diagnostics."""
    return dict(_SUPPRESSED_COUNTS)


def require_file(path: str | Path, label: str = "Input file", non_empty: bool = False) -> Path:
    """Validate that a required file exists, is readable, and optionally non-empty."""
    # Fail fast with specific exception types mapped to EX_NOINPUT, EX_IOERR, or EX_DATAERR.
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"{label} does not exist: {p}")
    if not p.is_file():
        raise FileNotFoundError(f"{label} is not a regular file: {p}")
    if not os.access(p, os.R_OK):
        raise PermissionError(f"{label} is not readable: {p}")
    # Reject 0-byte truncated upstream outputs when non-empty content is mandatory.
    if non_empty and p.stat().st_size == 0:
        raise ValueError(f"{label} is empty (0 bytes): {p}")
    return p


def require_dir(path: str | Path, label: str = "Directory") -> Path:
    """Validate that a required directory exists and is accessible."""
    p = Path(path)
    # Guard against missing or non-directory paths before invoking downstream tools.
    if not p.exists() or not p.is_dir():
        raise FileNotFoundError(f"{label} does not exist or is not a directory: {p}")
    return p


def require_columns(columns: Iterable[str], required: Iterable[str], context: str = "input table") -> None:
    """Validate that all required columns exist in a header/DataFrame."""
    # Report all missing column names together alongside the observed header for quick debugging.
    col_set = set(columns)
    missing = [c for c in required if c not in col_set]
    if missing:
        raise ValueError(f"Missing required column(s) in {context}: {', '.join(missing)} (found: {sorted(col_set)})")


def _write_error_json(payload: dict) -> None:
    """Persist structured failure diagnostics to CNV_ERROR_JSON when configured."""
    out = os.environ.get("CNV_ERROR_JSON", "").strip()
    if not out:
        return
    # Never let a secondary error-report write failure mask the original exception exit code.
    try:
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        Path(out).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    except Exception:
        pass


def classify_exception(exc: BaseException) -> tuple[int, str, str]:
    """Map a Python exception to (exit_code, category, actionable_remediation)."""
    # Missing files fail fast (EX_NOINPUT) so SLURM does not burn retries on bad input paths.
    if isinstance(exc, FileNotFoundError):
        return (
            EX_NOINPUT,
            "MISSING_INPUT_FILE",
            "Verify input paths, reference FASTA/.fai/.dict files, and container bind mounts (--bind_paths / params).",
        )
    # Permission failures map to EX_IOERR to highlight container bind or cache directory issues.
    if isinstance(exc, PermissionError):
        return (
            EX_IOERR,
            "PERMISSION_DENIED",
            "Check filesystem permissions, read-only mounts, or set --annotsv_cache_dir / --outdir to a writable path.",
        )
    # MemoryError maps to 137 so Nextflow's linear RAM escalation policy retries automatically.
    if isinstance(exc, MemoryError):
        return (
            EX_OOM,
            "OOM_MEMORY_EXHAUSTION",
            "Increase task memory allocation in conf/resources.config or raise --max_memory (Nextflow retries exit 137).",
        )
    # Schema, parsing, and missing-key errors fail fast (EX_DATAERR) rather than retrying.
    if isinstance(exc, (ValueError, KeyError, json.JSONDecodeError)):
        return (
            EX_DATAERR,
            "INPUT_SCHEMA_OR_DATA_ERROR",
            "Verify input TSV/VCF/BED columns, contig naming (chr1 vs 1), and non-empty records (re-run with CNV_DEBUG=1 for traceback).",
        )
    # Preserve the underlying child exit code (e.g. 137 OOM or 140 walltime) for external tools.
    if isinstance(exc, subprocess.CalledProcessError):
        code = exc.returncode if isinstance(exc.returncode, int) and exc.returncode != 0 else EX_ERROR
        return (
            code,
            "SUBPROCESS_FAILURE",
            f"External command failed (exit={code}): {exc.cmd}. Check tool container environment and stderr above.",
        )
    # Catch remaining OS/filesystem faults (disk full, stale NFS handles) under EX_IOERR.
    if isinstance(exc, OSError):
        return (
            EX_IOERR,
            "FILESYSTEM_IO_ERROR",
            "Check disk quota, temporary scratch space (--use_scratch), and parallel filesystem health.",
        )
    # Default fallback for unexpected runtime bugs.
    return (
        EX_ERROR,
        "UNEXPECTED_RUNTIME_ERROR",
        "Re-run with -profile debug (or CNV_DEBUG=1) and run `python3 bin/diagnose_failure.py` for full diagnostics.",
    )


def run_with_diagnostics(
    main_fn: Callable[[], Optional[int]],
    script_name: Optional[str] = None,
    debug: Optional[bool] = None,
) -> int:
    """
    Execute `main_fn` inside a structured error-handling boundary that emits
    actionable diagnostics, maps exceptions to deterministic exit codes, and
    prints full tracebacks when CNV_DEBUG=1 is enabled.
    """
    # Initialise script logger and monotonic wall-clock timer before running the entrypoint.
    name = script_name or Path(sys.argv[0]).name
    dbg = is_debug_enabled(debug)
    logger = setup_logging(name, debug=dbg)
    t0 = time.monotonic()

    try:
        rc = main_fn()
        elapsed = time.monotonic() - t0
        suppressed = get_suppressed_summary()
        if dbg:
            logger.debug("Completed %s cleanly in %.2fs (suppressed=%s)", name, elapsed, suppressed)
        return int(rc) if isinstance(rc, int) else EX_OK
    except SystemExit as se:
        # Preserve integer exit codes (including argparse EX_USAGE=2) and clean None exits.
        if isinstance(se.code, int):
            return se.code
        if se.code is None:
            return EX_OK
        # Convert string-valued sys.exit("message") into stderr output plus structured JSON.
        msg = str(se.code).strip()
        if msg:
            sys.stderr.write(f"{msg}\n")
            sys.stderr.flush()
            _write_error_json({
                "timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                "script": name,
                "argv": sys.argv,
                "cwd": os.getcwd(),
                "exit_code": EX_ERROR,
                "category": "SYSTEM_EXIT",
                "exception_type": "SystemExit",
                "message": msg,
                "remediation": "Inspect the error message above and verify CLI arguments and input files.",
                "elapsed_sec": round(time.monotonic() - t0, 3),
                "suppressed_warnings": get_suppressed_summary(),
            })
        return EX_ERROR
    except KeyboardInterrupt:
        # Return standard POSIX SIGINT exit code (128 + 2 = 130) on interactive cancellation.
        logger.error("Interrupted by user (SIGINT).")
        return 130
    except BaseException as exc:
        # Classify unhandled exceptions, log remediation guidance, and capture full traceback JSON.
        elapsed = time.monotonic() - t0
        exit_code, category, hint = classify_exception(exc)
        tb_str = traceback.format_exc()
        logger.error("=" * 72)
        logger.error("SCRIPT FAILURE: %s", name)
        logger.error("  Category    : %s (exit=%d)", category, exit_code)
        logger.error("  Exception   : %s: %s", type(exc).__name__, exc)
        logger.error("  Elapsed     : %.2fs", elapsed)
        logger.error("  Remediation : %s", hint)
        # Surface the tail of child stderr on subprocess failures so logs remain self-contained.
        if isinstance(exc, subprocess.CalledProcessError) and getattr(exc, "stderr", None):
            logger.error("  Child stderr: %s", str(exc.stderr).strip()[-1000:])
        logger.error("=" * 72)
        # Always print tracebacks in debug mode or for uncategorised internal failures.
        if dbg or category == "UNEXPECTED_RUNTIME_ERROR":
            sys.stderr.write(tb_str + "\n")
        _write_error_json({
            "timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "script": name,
            "argv": sys.argv,
            "cwd": os.getcwd(),
            "exit_code": exit_code,
            "category": category,
            "exception_type": type(exc).__name__,
            "message": str(exc),
            "remediation": hint,
            "elapsed_sec": round(elapsed, 3),
            "suppressed_warnings": get_suppressed_summary(),
            "traceback": tb_str,
        })
        return exit_code
