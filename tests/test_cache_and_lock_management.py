"""Regression tests for strictly workflow-scoped Nextflow & Apptainer cache and lock management."""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
import time
from pathlib import Path
from unittest import mock

REPO_ROOT = Path(__file__).resolve().parent.parent
BIN_DIR = REPO_ROOT / "bin"


def _load_nlm():
    spec = importlib.util.spec_from_file_location("nxf_lock_manager", BIN_DIR / "nxf_lock_manager.py")
    mod = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    spec.loader.exec_module(mod)
    return mod


def _make_valid_sif(path: Path, size_bytes: int = 1024 * 1024 + 4096) -> Path:
    header = b"#!/usr/bin/env run-singularity\n\x00SIF_MAGIC\x00"
    path.write_bytes(header + b"\x00" * (size_bytes - len(header)))
    return path


def _make_fake_cnv_repo(root: Path) -> Path:
    """Create a minimal verified CNV-Caller-Combiner repo structure inside tmp_path."""
    root.mkdir(parents=True, exist_ok=True)
    (root / "main.nf").write_text("// stub\n", encoding="utf-8")
    m_dir = root / "containers"
    m_dir.mkdir(parents=True, exist_ok=True)
    manifest = m_dir / "container_manifest.lock.json"
    manifest.write_text(
        json.dumps(
            {
                "pipeline": "CNV-Caller-Combiner",
                "containers": {
                    "pysam": {
                        "uri": "docker://quay.io/biocontainers/pysam:0.23.3--py313hd07c5dd_2",
                        "sif_filename": "quay.io-biocontainers-pysam-0.23.3--py313hd07c5dd_2.img",
                    },
                    "catboost_train": {
                        "uri": "docker://ywolberg/cnv-caller-combiner:catboost-train-1.0.0",
                        "sif_filename": "ywolberg-cnv-caller-combiner-catboost-train-1.0.0.img",
                    },
                },
            }
        ),
        encoding="utf-8",
    )
    return manifest


def test_refuses_to_touch_locks_outside_cnv_caller_combiner_repo(tmp_path):
    """cmd_clean MUST refuse with exit code 2 on any non-CNV-Caller-Combiner directory."""
    nlm = _load_nlm()
    foreign_repo = tmp_path / "other_nfcore_pipeline"
    foreign_lock = foreign_repo / ".nextflow" / "cache" / "sess-foreign" / "db" / "LOCK"
    foreign_lock.parent.mkdir(parents=True)
    foreign_lock.write_text("", encoding="utf-8")

    with mock.patch.object(nlm, "get_active_nextflow_pids", return_value=[]), \
         mock.patch.object(nlm, "get_active_slurm_jobs", return_value=[]):
        rc = nlm.cmd_clean(str(foreign_repo), force=True)
    assert rc == 2
    assert foreign_lock.exists(), "Foreign workflow Nextflow lock must NEVER be deleted!"


def test_flock_held_nextflow_lock_protected_even_under_force(tmp_path):
    """A genuinely kernel-flock-held LevelDB LOCK must never be removed by --force."""
    nlm = _load_nlm()
    _make_fake_cnv_repo(tmp_path)
    lock_file = tmp_path / ".nextflow" / "cache" / "sess-live" / "db" / "LOCK"
    lock_file.parent.mkdir(parents=True)
    lock_file.write_text("", encoding="utf-8")

    holder = subprocess.Popen(
        [
            sys.executable,
            "-c",
            "import fcntl, sys, time; f=open(sys.argv[1],'r+'); fcntl.flock(f, fcntl.LOCK_EX); print('LOCKED', flush=True); time.sleep(30)",
            str(lock_file),
        ],
        stdout=subprocess.PIPE,
        text=True,
    )
    try:
        assert holder.stdout is not None
        assert holder.stdout.readline().strip() == "LOCKED"
        with mock.patch.object(nlm, "get_active_nextflow_pids", return_value=[]), \
             mock.patch.object(nlm, "get_active_slurm_jobs", return_value=[]):
            results, running = nlm.inspect_locks(str(tmp_path))
            assert running is True
            assert results[0]["status"] == "ACTIVE"
            assert results[0]["flock_held"] is True

            rc = nlm.cmd_clean(str(tmp_path), force=True)
            assert rc == 0
            assert lock_file.exists(), "Live kernel-locked file was wrongly deleted by --force"
    finally:
        holder.terminate()
        holder.wait(timeout=5)

    with mock.patch.object(nlm, "get_active_nextflow_pids", return_value=[]), \
         mock.patch.object(nlm, "get_active_slurm_jobs", return_value=[]):
        rc = nlm.cmd_clean(str(tmp_path), force=False)
        assert rc == 0
        assert not lock_file.exists()


def test_self_slurm_job_exclusion_and_cross_project_isolation(tmp_path):
    """SLURM jobs in unrelated directories must not block stale CNV-Caller-Combiner lock cleanup."""
    nlm = _load_nlm()
    proj_a = tmp_path / "proj_a"
    proj_b = tmp_path / "proj_b"
    _make_fake_cnv_repo(proj_a)
    proj_b.mkdir(parents=True)
    lock_a = proj_a / ".nextflow" / "cache" / "sess-a" / "db" / "LOCK"
    lock_a.parent.mkdir(parents=True)
    lock_a.write_text("", encoding="utf-8")

    with mock.patch.object(nlm, "get_active_nextflow_pids", return_value=[]), \
         mock.patch.object(
             nlm,
             "get_active_slurm_jobs",
             return_value=[{"id": "9001", "name": "other-run", "state": "RUNNING", "workdir": str(proj_b)}],
         ):
        results, running = nlm.inspect_locks(str(proj_a))
        assert running is False
        assert results[0]["status"] == "ORPHANED"

    with mock.patch.object(nlm, "get_active_nextflow_pids", return_value=[]), \
         mock.patch.object(
             nlm,
             "get_active_slurm_jobs",
             return_value=[{"id": "9002", "name": "sibling-run", "state": "RUNNING", "workdir": str(proj_a)}],
         ):
        results, running = nlm.inspect_locks(str(proj_a))
        assert running is True
        assert results[0]["status"] == "ACTIVE"


def test_shared_cache_strictly_ignores_foreign_pipeline_files(tmp_path):
    """cache-clean and cache-sync must ONLY touch CNV-Caller-Combiner manifest containers, leaving foreign files untouched."""
    nlm = _load_nlm()
    manifest = _make_fake_cnv_repo(tmp_path / "repo")
    src = tmp_path / "shared_mirror"
    dst = tmp_path / "shared_cache"
    src.mkdir()
    dst.mkdir()

    # Source mirror has 1 CNV-Caller-Combiner image + 1 foreign pipeline image
    cb_name = "ywolberg-cnv-caller-combiner-catboost-train-1.0.0.img"
    ps_name = "quay.io-biocontainers-pysam-0.23.3--py313hd07c5dd_2.img"
    _make_valid_sif(src / cb_name)
    _make_valid_sif(src / "nfcore-rnaseq-star-2.7.img")

    # Shared destination cache has foreign files + CNV-Caller-Combiner stale lock/partial/stub
    foreign_img = dst / "nfcore-sarek-bwa.img"
    foreign_img.write_bytes(b"corrupt-or-foreign")
    foreign_lock = dst / ".nfcore-sarek-bwa.img.lock"
    foreign_lock.write_text("", encoding="utf-8")
    generic_tmp = dst / "tmp-copy-foreign-999"
    generic_tmp.write_bytes(b"x" * 2048)

    own_lock = dst / f".{cb_name}.lock"
    own_lock.write_text("", encoding="utf-8")
    own_partial = dst / f"{cb_name}.pulling.1234.tmp"
    own_partial.write_bytes(b"x" * 4096)
    own_corrupt = dst / ps_name
    own_corrupt.write_bytes(b"")

    old_ts = time.time() - 3600
    for p in (foreign_lock, generic_tmp, own_lock, own_partial):
        os.utime(p, (old_ts, old_ts))

    with mock.patch.object(nlm, "get_active_container_pull_pids", return_value=[]):
        cleaned = nlm.clean_container_cache(str(dst), manifest_path=str(manifest), purge_corrupt=True, dry_run=False)
        assert cleaned["removed_count"] == 3
        assert cleaned["foreign_ignored_count"] == 3
        # CNV-Caller-Combiner stale artifacts removed
        assert not own_lock.exists()
        assert not own_partial.exists()
        assert not own_corrupt.exists()
        # Foreign files 100% UNTOUCHED
        assert foreign_img.exists()
        assert foreign_lock.exists()
        assert generic_tmp.exists()

    # Sync copies ONLY CNV-Caller-Combiner manifest image, ignoring foreign nfcore-rnaseq-star-2.7.img
    synced = nlm.sync_container_cache(str(src), str(dst), manifest_path=str(manifest), dry_run=False)
    assert synced["synced"] == [cb_name]
    assert synced["foreign_ignored_count"] == 1
    assert (dst / cb_name).exists()
    assert not (dst / "nfcore-rnaseq-star-2.7.img").exists()


def test_manifest_preflight_and_config_hardening(tmp_path):
    """Manifest includes pysam; preflight catches missing images; nextflow.config sets pullTimeout and PYTHONNOUSERSITE."""
    nlm = _load_nlm()
    manifest = json.loads((REPO_ROOT / "containers" / "container_manifest.lock.json").read_text(encoding="utf-8"))
    assert "pysam" in manifest["containers"]
    assert "catboost_train" in manifest["containers"]

    c1 = tmp_path / "c1"
    c2 = tmp_path / "c2"
    c1.mkdir()
    c2.mkdir()
    _make_valid_sif(c1 / manifest["containers"]["pysam"]["sif_filename"])
    _make_valid_sif(c2 / manifest["containers"]["catboost_train"]["sif_filename"])

    res = nlm.preflight_manifest(
        str(REPO_ROOT / "containers" / "container_manifest.lock.json"),
        [str(c1), str(c2)],
        required_keys=["pysam", "catboost_train"],
    )
    assert res["ready"] is True
    assert res["present_count"] == 2

    cfg = (REPO_ROOT / "nextflow.config").read_text(encoding="utf-8")
    assert "PYTHONNOUSERSITE=1" in cfg
    assert "pullTimeout" in cfg
    assert "container_cache_dirs" in cfg
    assert "1048576L" in cfg

    exec_cfg = (REPO_ROOT / "conf" / "executors.config").read_text(encoding="utf-8")
    assert "PYTHONNOUSERSITE=1" in exec_cfg
    assert "1048576L" in exec_cfg
