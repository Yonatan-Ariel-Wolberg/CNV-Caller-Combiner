#!/usr/bin/env python3
"""
Tests for comprehensive workflow debugging (-profile debug, CNV_DEBUG=1),
shared Python/Bash/R error-handling libraries (bin/lib/), and automated
root-cause failure classification (bin/diagnose_failure.py).
"""

import json
import os
import py_compile
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
BIN_DIR = REPO_ROOT / "bin"


def test_shared_error_libraries_exist_and_compile():
    py_lib = BIN_DIR / "lib" / "error_handling.py"
    sh_lib = BIN_DIR / "lib" / "common_debug.sh"
    r_lib  = BIN_DIR / "lib" / "r_error_handling.R"
    diag   = BIN_DIR / "diagnose_failure.py"

    for p in (py_lib, sh_lib, r_lib, diag):
        assert p.is_file(), f"Missing diagnostics artefact: {p}"

    py_compile.compile(str(py_lib), doraise=True)
    py_compile.compile(str(diag), doraise=True)
    res = subprocess.run(["bash", "-n", str(sh_lib)], capture_output=True, text=True)
    assert res.returncode == 0, f"Syntax error in common_debug.sh: {res.stderr}"


def test_python_error_handling_library_exit_codes_and_json_report(tmp_path):
    sys.path.insert(0, str(BIN_DIR))
    from lib.error_handling import (
        EX_DATAERR,
        EX_NOINPUT,
        EX_OOM,
        require_columns,
        require_file,
        run_with_diagnostics,
    )

    err_json = tmp_path / "err.json"
    os.environ["CNV_ERROR_JSON"] = str(err_json)
    os.environ["CNV_DEBUG"] = "1"
    try:
        rc_missing = run_with_diagnostics(lambda: require_file(tmp_path / "nope.bam", "BAM"), "test_missing")
        assert rc_missing == EX_NOINPUT
        payload = json.loads(err_json.read_text(encoding="utf-8"))
        assert payload["category"] == "MISSING_INPUT_FILE"
        assert payload["exit_code"] == EX_NOINPUT

        rc_schema = run_with_diagnostics(lambda: require_columns(["a", "b"], ["a", "c"], "TSV"), "test_schema")
        assert rc_schema == EX_DATAERR

        def raise_oom():
            raise MemoryError("simulated OOM")

        assert run_with_diagnostics(raise_oom, "test_oom") == EX_OOM
    finally:
        os.environ.pop("CNV_ERROR_JSON", None)
        os.environ.pop("CNV_DEBUG", None)


def test_bash_common_debug_err_trap_and_retry(tmp_path):
    sh_lib = BIN_DIR / "lib" / "common_debug.sh"
    # Test ERR trap captures script name, line number, and failing command
    failing_script = tmp_path / "fail_demo.sh"
    failing_script.write_text(
        f"#!/usr/bin/env bash\n"
        f"source '{sh_lib}'\n"
        f"cnv_strict_mode\n"
        f"false\n",
        encoding="utf-8",
    )
    res = subprocess.run(["bash", str(failing_script)], capture_output=True, text=True)
    assert res.returncode != 0
    assert "BASH SCRIPT FAILURE" in res.stderr
    assert "fail_demo.sh (line 4)" in res.stderr

    # Test require_file returns EX_NOINPUT (66)
    req_script = tmp_path / "req_demo.sh"
    req_script.write_text(
        f"#!/usr/bin/env bash\n"
        f"source '{sh_lib}'\n"
        f"cnv_strict_mode\n"
        f"require_file '{tmp_path}/does_not_exist.bed' 'target BED'\n",
        encoding="utf-8",
    )
    res2 = subprocess.run(["bash", str(req_script)], capture_output=True, text=True)
    assert res2.returncode == 66
    assert "Missing target BED" in res2.stderr


@pytest.mark.parametrize(
    "exit_code,stderr_text,expected_category",
    [
        (1, "FIPS mode is enabled, but the required OpenSSL backend is unavailable", "FIPS_CRYPTO_INCOMPATIBILITY"),
        (137, "slurmstepd: error: Detected 1 oom-kill event(s). Killed", "OOM_MEMORY_EXHAUSTION"),
        (140, "slurmstepd: error: *** JOB 12345 CANCELLED DUE TO TIME LIMIT ***", "WALLTIME_OR_PREEMPTION"),
        (255, "FATAL:   container creation failed: mount hook function failure", "CONTAINER_RUNTIME_OR_MOUNT"),
        (66, "FileNotFoundError: Input BAM index .bai not found", "INPUT_SCHEMA_OR_INDEX_ERROR"),
        (1, "Error: SVD failed on singular matrix with insufficient samples", "STATISTICAL_OR_COHORT_DEGENERACY"),
        (1, "Some completely custom unexpected message", "UNKNOWN_RUNTIME_ERROR"),
    ],
)
def test_diagnose_failure_classifies_all_root_causes(tmp_path, exit_code, stderr_text, expected_category):
    task_dir = tmp_path / "work" / "ab" / "123456"
    task_dir.mkdir(parents=True)
    (task_dir / ".exitcode").write_text(str(exit_code), encoding="utf-8")
    (task_dir / ".command.err").write_text(stderr_text + "\n", encoding="utf-8")
    rep_dir = tmp_path / "pipeline_info"

    res = subprocess.run(
        [
            "python3",
            str(BIN_DIR / "diagnose_failure.py"),
            "--task-dir",
            str(task_dir),
            "--report-dir",
            str(rep_dir),
            "--json",
        ],
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert res.returncode == 0, res.stderr
    data = json.loads(res.stdout)
    assert data["diagnosis"]["category"] == expected_category
    assert list(rep_dir.glob("failure_diagnosis_*.json"))
    assert list(rep_dir.glob("failure_diagnosis_*.md"))


def test_zero_bare_except_across_bin_python_scripts():
    offenders = []
    for p in sorted(BIN_DIR.glob("*.py")):
        if p.is_symlink():
            continue
        if re.search(r"^\s*except\s*:", p.read_text(encoding="utf-8", errors="ignore"), re.M):
            offenders.append(p.name)
    assert offenders == [], f"Bare 'except:' found in bin/: {offenders}"


@pytest.mark.skipif(shutil.which("nextflow") is None, reason="nextflow not in PATH")
def test_nextflow_debug_profile_resolves_and_enables_cnv_debug():
    res = subprocess.run(
        ["nextflow", "config", str(REPO_ROOT), "-profile", "standard,test,debug", "-flat"],
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert res.returncode == 0, res.stderr
    assert "params.debug_mode = true" in res.stdout
    assert "dumpHashes = true" in res.stdout
    assert "process.debug = true" in res.stdout
    assert "process.maxRetries = 0" in res.stdout

    help_res = subprocess.run(["bash", str(REPO_ROOT / "launch.sh"), "--help"], capture_output=True, text=True)
    assert help_res.returncode == 0
    assert "--diagnose" in help_res.stdout
