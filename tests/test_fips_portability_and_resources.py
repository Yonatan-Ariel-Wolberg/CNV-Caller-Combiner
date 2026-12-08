#!/usr/bin/env python3
"""
Tests for portable multi-tier FIPS compatibility, modular resource scaling,
reproducibility hygiene, and cloud/HPC profile portability in CNV-Caller-Combiner.
"""

import glob
import json
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent


def test_bundled_fips_disabled_asset():
    stub = REPO_ROOT / "assets" / "fips_disabled"
    assert stub.is_file(), "Repository must bundle assets/fips_disabled for portable FIPS bind fallback"
    assert stub.read_text(encoding="utf-8").strip() == "0"


def test_no_legacy_fips_zero_in_any_params_json():
    offenders = []
    for p in sorted(glob.glob(str(REPO_ROOT / "params" / "**" / "*.json"), recursive=True)):
        txt = Path(p).read_text(encoding="utf-8")
        if "fips_zero" in txt or "/proc/sys/crypto/fips_enabled" in txt:
            offenders.append(os.path.relpath(p, REPO_ROOT))
    assert offenders == [], f"Legacy personal fips_zero bind mounts remain in: {offenders}"


def test_nextflow_schema_and_container_lock_are_valid_json():
    schema = json.loads((REPO_ROOT / "nextflow_schema.json").read_text(encoding="utf-8"))
    assert "definitions" in schema
    assert "fips_strategy" in schema["definitions"]["portability_and_fips"]["properties"]

    lock = json.loads((REPO_ROOT / "containers" / "container_manifest.lock.json").read_text(encoding="utf-8"))
    assert len(lock["containers"]) >= 20
    for name, entry in lock["containers"].items():
        assert entry["uri"].startswith("docker://"), f"Container {name} URI must start with docker://"
        assert entry["sif_filename"].endswith(".img") or entry["sif_filename"].endswith(".sif")


def test_portable_params_template_has_no_institutional_paths():
    tpl = json.loads((REPO_ROOT / "templates" / "params-portable.json").read_text(encoding="utf-8"))
    raw = json.dumps(tpl)
    for forbidden in ("/home/ywolberg", "/dataG", "/dataB", "/spaces", "fips_zero"):
        assert forbidden not in raw, f"Portable template must not contain '{forbidden}'"
    assert tpl["fips_strategy"] == "auto"


def test_wits_profile_preserves_cleanenv_and_bind_paths():
    cfg = (REPO_ROOT / "nextflow.config").read_text(encoding="utf-8")
    m = re.search(r"\bwits\s*\{(.*?)^\s{4}\}", cfg, re.DOTALL | re.MULTILINE)
    assert m, "wits profile not found in nextflow.config"
    wits_block = m.group(1)
    assert "--cleanenv" in wits_block, "wits profile must preserve --cleanenv for container isolation"
    assert "bindMountFlags" in wits_block, "wits profile must compose bind mounts via bindMountFlags"
    assert "params.bind_paths" in wits_block, "wits profile must preserve user params.bind_paths"
    assert "params.runOptions" in wits_block, "wits profile must preserve user params.runOptions"


def test_modular_configs_exist_and_avoid_latest_tags():
    assert (REPO_ROOT / "conf" / "resources.config").is_file()
    assert (REPO_ROOT / "conf" / "executors.config").is_file()
    assert (REPO_ROOT / "docs" / "FIPS_AND_PORTABILITY.md").is_file()
    assert (REPO_ROOT / "bin" / "lock_containers.sh").is_file()

    seenv_df = (REPO_ROOT / "containers" / "Dockerfile.seenv").read_text(encoding="utf-8")
    assert ":latest" not in seenv_df, "Dockerfile.seenv must not use mutable :latest base tag"
    denet_df = (REPO_ROOT / "containers" / "Dockerfile.denet").read_text(encoding="utf-8")
    assert "FROM rust:slim" not in denet_df, "Dockerfile.denet must pin Rust base tag"


def test_nextflow_end_to_end_config_has_no_bare_syntax_error():
    txt = (REPO_ROOT / "nextflow_end_to_end.config").read_text(encoding="utf-8")
    for line in txt.splitlines():
        assert line.strip() != "process execution", "Stray bare 'process execution' line breaks Nextflow config parsing"


@pytest.mark.skipif(shutil.which("nextflow") is None, reason="nextflow not in PATH")
@pytest.mark.parametrize(
    "profile",
    [
        "standard",
        "docker,small,balanced",
        "podman,small,balanced",
        "slurm,apptainer,medium,balanced",
        "slurm,apptainer,fips_bind,medium,balanced",
        "wits,medium,balanced",
        "wits,fips_bind,strict,scratch,medium,balanced",
        "awsbatch,large,balanced",
        "test,standard",
    ],
)
def test_nextflow_config_resolves_all_profiles(profile):
    res = subprocess.run(
        ["nextflow", "config", str(REPO_ROOT), "-profile", profile, "-flat"],
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert res.returncode == 0, f"nextflow config failed for -profile {profile}:\n{res.stderr}"
    if "wits" in profile:
        assert "--cleanenv" in res.stdout
    if "fips_bind" in profile:
        assert "params.fips_strategy = 'bind'" in res.stdout
    if "test" in profile:
        assert "params.max_cpus = 2" in res.stdout


@pytest.mark.skipif(shutil.which("nextflow") is None, reason="nextflow not in PATH")
def test_nextflow_run_preview_and_stub_instantiate_executor_config(tmp_path):
    """Verify actual nextflow run (not only nextflow config) constructs ExecutorConfig cleanly."""
    vcf_dir = tmp_path / "vcfs"
    vcf_dir.mkdir()
    (vcf_dir / "sample1.vcf").write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        encoding="utf-8",
    )
    for prof, mode_flag in [
        ("wits,medium,balanced", "-preview"),
        ("slurm,apptainer,medium", "-preview"),
        ("standard,test", "-stub-run"),
    ]:
        res = subprocess.run(
            [
                "nextflow",
                "-log",
                str(tmp_path / f"nf_{prof.replace(',', '_')}.log"),
                "run",
                str(REPO_ROOT / "main.nf"),
                "-profile",
                prof,
                "--workflow",
                "normalise",
                "--vcf_dir",
                str(vcf_dir),
                "--caller",
                "CANOES",
                "--outdir",
                str(tmp_path / f"out_{prof.replace(',', '_')}"),
                "-w",
                str(tmp_path / f"work_{prof.replace(',', '_')}"),
                mode_flag,
            ],
            cwd=str(tmp_path),
            capture_output=True,
            text=True,
            timeout=90,
        )
        assert res.returncode == 0, f"nextflow run failed for -profile {prof} {mode_flag}:\n{res.stdout}\n{res.stderr}"
        assert "Cannot coerce" not in res.stderr and "Cannot coerce" not in res.stdout
        assert "Access to undefined parameter `offline_sif_dir`" not in res.stdout


def test_no_broken_file_urls_or_stale_wits_cluster_in_docs():
    doc_files = [
        REPO_ROOT / "README.md",
        REPO_ROOT / "BEGINNER_GUIDE.md",
        REPO_ROOT / "bin" / "README.md",
        REPO_ROOT / "modules" / "README.md",
        REPO_ROOT / "params" / "README.md",
        REPO_ROOT / "sbatch" / "README.md",
        REPO_ROOT / "tests" / "README.md",
        REPO_ROOT / "docs" / "CALLER_WORKFLOWS.md",
    ] + sorted((REPO_ROOT / "docs" / "modules").glob("*.md"))
    for df in doc_files:
        txt = df.read_text(encoding="utf-8")
        assert "file:///home/ywolberg" not in txt, f"Broken absolute file:// link in {df.relative_to(REPO_ROOT)}"
        assert "wits_cluster" not in txt, f"Stale nonexistent profile 'wits_cluster' in {df.relative_to(REPO_ROOT)}"


def test_publish_dir_mode_wired_across_all_modules():
    offenders = []
    for nf in sorted((REPO_ROOT / "modules").rglob("*.nf")):
        if nf.is_symlink():
            continue
        txt = nf.read_text(encoding="utf-8")
        if re.search(r"publishDir\b[^\n]*?\bmode\s*:\s*['\"]copy['\"]", txt):
            offenders.append(str(nf.relative_to(REPO_ROOT)))
    assert offenders == [], f"Modules still hardcode publishDir mode:'copy' instead of params.publish_dir_mode: {offenders}"


def test_configurable_annotsv_cache_cohort_prefix_and_canoes_contigs():
    cfg = (REPO_ROOT / "nextflow.config").read_text(encoding="utf-8")
    assert "annotsv_cache_dir" in cfg
    assert "cohort_prefix" in cfg
    assert "chromosomes" in cfg

    ann = (REPO_ROOT / "modules" / "annotation" / "annotsv.nf").read_text(encoding="utf-8")
    assert "annotsv_cache_dir" in ann
    assert "DDD_Cohort_" not in ann
    assert "RUN_CLASSIFYCNV" not in ann

    ccnv = (REPO_ROOT / "modules" / "annotation" / "classifycnv.nf").read_text(encoding="utf-8")
    assert "workflow RUN_CLASSIFYCNV" in ccnv
    assert "process CLASSIFYCNV_PREP_BED" in ccnv
    assert "process CLASSIFYCNV_SCORE" in ccnv
    assert "process CLASSIFYCNV_ANNOTATE_VCF" in ccnv
    assert "publish_dir_mode" in ccnv
    assert not (REPO_ROOT / "modules" / "annotation" / "annotation.nf").exists()

    af = (REPO_ROOT / "modules" / "filters" / "allele-frequency-filters.nf").read_text(encoding="utf-8")
    assert "filter_rare_cnvs.py" in af
    assert "DDD_Cohort_" not in af
    assert (REPO_ROOT / "bin" / "filter_rare_cnvs.py").is_file()
    assert (REPO_ROOT / "bin" / "filter-rare-cnvs-ddduk-90.py").exists()

    canoes = (REPO_ROOT / "modules" / "callers" / "modules-canoes.nf").read_text(encoding="utf-8")
    assert "detectAutosomes" in canoes


def test_bundled_smoke_test_fixture_and_nextflow_stub(tmp_path):
    fixture_dir = REPO_ROOT / "tests" / "fixtures" / "smoke_test"
    params_file = fixture_dir / "params-smoke-test.json"
    assert (fixture_dir / "vcfs" / "SMOKE_01.canoes.vcf").is_file()
    assert (fixture_dir / "targets_chr22.bed").is_file()
    assert (fixture_dir / "sexinfo.tsv").is_file()
    assert params_file.is_file()
    data = json.loads(params_file.read_text(encoding="utf-8"))
    assert data["cohort_prefix"] == "SmokeCohort"
    if shutil.which("nextflow") is not None:
        res = subprocess.run(
            [
                "nextflow",
                "-log",
                str(tmp_path / "smoke.log"),
                "run",
                str(REPO_ROOT / "main.nf"),
                "-profile",
                "standard,test,low_disk",
                "-params-file",
                str(params_file),
                "--vcf_dir",
                str(fixture_dir / "vcfs"),
                "--outdir",
                str(tmp_path / "out_smoke"),
                "-w",
                str(tmp_path / "work_smoke"),
                "-stub-run",
            ],
            cwd=str(tmp_path),
            capture_output=True,
            text=True,
            timeout=90,
        )
        assert res.returncode == 0, f"Smoke test failed:\n{res.stdout}\n{res.stderr}"


def test_merger_and_ref_harmonisation_and_lifecycle_hooks():
    main_txt = (REPO_ROOT / "main.nf").read_text(encoding="utf-8") + "\n" + (REPO_ROOT / "lib" / "WorkflowUtils.groovy").read_text(encoding="utf-8")
    assert ("resolved_ref" in main_txt or "resolvedRef" in main_txt) and ".fai" in main_txt and ".dict" in main_txt
    assert "resolve_merger_mode" in main_txt
    assert "workflow.onComplete" in main_txt
    assert "workflow.onError" in main_txt
    assert "monitor_run.py" in main_txt

    cfg_txt = (REPO_ROOT / "nextflow.config").read_text(encoding="utf-8")
    assert "${params.outdir}/pipeline_info/" in cfg_txt

    dev_doc = REPO_ROOT / "docs" / "DEVELOPER_GUIDE.md"
    assert dev_doc.is_file()
    assert "file:///home/ywolberg" not in dev_doc.read_text(encoding="utf-8")


def test_summarize_results_handles_acmg4_5_csv_and_overlapped_genes(tmp_path):
    report_dir = tmp_path / "consensus_acmg_reports"
    report_dir.mkdir()
    (report_dir / "Cohort_Rare_CNVs_ACMG4_5.csv").write_text(
        "CHROM,POS,END,SVTYPE,SAMPLE,OVERLAPPED_GENES,ACMG_class\n"
        "chr22,18900000,21400000,DEL,PROBAND_1,TBX1;COMT,5\n"
        "chr16,29650000,30200000,DUP,PROBAND_2,MAPK3,4\n",
        encoding="utf-8",
    )
    (report_dir / "Cohort_Rare_CNVs_ACMG5.csv").write_text(
        "CHROM,POS,END,SVTYPE,SAMPLE,OVERLAPPED_GENES,ACMG_class\n"
        "chr22,18900000,21400000,DEL,PROBAND_1,TBX1;COMT,5\n",
        encoding="utf-8",
    )
    res = subprocess.run(
        ["python3", str(REPO_ROOT / "bin" / "summarize_results.py"), "--results-dir", str(tmp_path)],
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert res.returncode == 0, res.stderr
    md = (tmp_path / "CLINICAL_SUMMARY_REPORT.md").read_text(encoding="utf-8")
    assert "| **ACMG Class 5** | 🔴 **Pathogenic** | **1** |" in md
    assert "| **ACMG Classes 4 & 5** | 🚨 **High-Confidence Diagnostic** | **2** |" in md
    assert "`TBX1`" in md and "`COMT`" in md and "`MAPK3`" in md


def test_monitor_run_parses_trace_phases_and_failures(tmp_path):
    pinfo = tmp_path / "pipeline_info"
    pinfo.mkdir()
    (pinfo / "local_2026-11-25_trace.txt").write_text(
        "task_id\thash\tnative_id\tname\tstatus\texit\tsubmit\tduration\trealtime\t%cpu\tpeak_rss\tpeak_vmem\trchar\twchar\tattempt\tcpus\tmemory\ttime\n"
        "1\taa/111111\t101\tCONVERT_CRAM_TO_BAM_VERIFIED (S1)\tCOMPLETED\t0\t00:00\t2m\t2m\t100%\t2.5 GB\t4 GB\t0\t0\t1\t4\t8 GB\t6h\n"
        "2\tbb/222222\t102\tRUN_CANOES (chr1)\tCACHED\t0\t00:00\t1m\t1m\t100%\t1.2 GB\t2 GB\t0\t0\t1\t1\t4 GB\t4h\n"
        "3\tcc/333333\t103\tGERMLINE_CNV_CALLER_COHORT (shard_0)\tFAILED\t137\t00:00\t10m\t10m\t400%\t24.0 GB\t28 GB\t0\t0\t1\t8\t24 GB\t24h\n"
        "4\tdd/444444\t104\tRUN_ANNOTSV (cohort)\tCOMPLETED\t0\t00:00\t3m\t3m\t95%\t4.1 GB\t6 GB\t0\t0\t1\t1\t8 GB\t4h\n",
        encoding="utf-8",
    )
    res = subprocess.run(
        ["python3", str(REPO_ROOT / "bin" / "monitor_run.py"), "--outdir", str(tmp_path), "--json", "--no-slurm"],
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert res.returncode == 0, res.stderr
    snap = json.loads(res.stdout)
    totals = snap["trace"]["totals"]
    assert totals["completed"] == 2
    assert totals["cached"] == 1
    assert totals["failed"] == 1
    assert totals["peak_rss_gb"] == 24.0
    assert len(snap["trace"]["failed_tasks"]) == 1
    assert snap["trace"]["failed_tasks"][0]["hash"] == "cc/333333"

    help_res = subprocess.run(
        ["bash", str(REPO_ROOT / "launch.sh"), "--help"],
        capture_output=True,
        text=True,
        timeout=15,
    )
    assert help_res.returncode == 0
    assert "--status" in help_res.stdout and "--debug" in help_res.stdout


@pytest.mark.parametrize(
    "profile",
    [
        "wits,medium,balanced",
        "wits,large,balanced",
        "wits,scratch,medium,balanced",
        "slurm,apptainer,biobank,balanced",
    ],
)
def test_profiles_preserve_label_containers(profile):
    """Regression guard: profile withLabel blocks must never overwrite container directives."""
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not installed")
    res = subprocess.run(
        ["nextflow", "config", str(REPO_ROOT), "-profile", profile],
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert res.returncode == 0, res.stderr
    cfg = res.stdout
    for lbl in ("gatk", "bwa", "picard", "xhmm", "canoes", "exomedepth", "clamms_bedtools", "cnvkit", "train", "annotsv"):
        m = re.search(rf"withLabel:{lbl}\s*\{{(.*?)\n\s*\}}", cfg, flags=re.S)
        assert m is not None, f"withLabel:{lbl} missing in profile {profile}"
        assert "container =" in m.group(1), (
            f"withLabel:{lbl} lost its container directive under -profile {profile}:\n{m.group(0)}"
        )
    for tier in ("large_mem", "gpu_or_high_cpu"):
        m = re.search(rf"withLabel:{tier}\s*\{{(.*?)\n\s*\}}", cfg, flags=re.S)
        assert m is not None, f"withLabel:{tier} missing in profile {profile}"
        assert "time =" in m.group(1), f"withLabel:{tier} lost its time directive under -profile {profile}"


def test_denet_profile_self_subtraction_and_resource_optimiser(tmp_path):
    """Verify -profile denet resolves cleanly, denet self-overhead is subtracted, and optimiser emits valid config."""
    if shutil.which("nextflow"):
        res = subprocess.run(
            ["nextflow", "config", str(REPO_ROOT), "-profile", "wits,medium,balanced,denet", "-flat"],
            capture_output=True,
            text=True,
            timeout=60,
        )
        assert res.returncode == 0, res.stderr
        assert "params.enable_denet_telemetry = true" in res.stdout
        assert "params.denet_auto_optimise = true" in res.stdout

    raw_dir = tmp_path / "denet_raw"
    raw_dir.mkdir()
    # Synthetic denet JSONL where denet itself appears as child PID 9999 (2048 KB, 10% CPU, 2 threads)
    (raw_dir / "RUN_BENCHMARK_PIPELINE_EXOMEDEPTH_GEN_EXOMEDEPTH_COUNTS.1.1.denet.jsonl").write_text(
        "\n".join([
            json.dumps({"kind": "env", "ts_ms": 1000, "host": "n05"}),
            json.dumps({"kind": "child", "ts_ms": 1005, "pid": 9999, "ppid": 100, "cmd": ["/bin/denet", "attach", "100"], "exe": "/bin/denet"}),
            json.dumps({
                "kind": "tree", "ts_ms": 1500,
                "children": [
                    {"pid": 9999, "command": "denet", "metrics": {"cpu_usage": 10.0, "mem_rss_kb": 2048, "mem_vms_kb": 4096, "thread_count": 2, "disk_read_bytes": 0, "disk_write_bytes": 0}},
                    {"pid": 1001, "command": "bedtools", "metrics": {"cpu_usage": 68.0, "mem_rss_kb": 3 * 1024 * 1024, "mem_vms_kb": 4 * 1024 * 1024, "thread_count": 1, "disk_read_bytes": 60 * 1024**3, "disk_write_bytes": 0}},
                ],
                "aggregated": {"cpu_usage": 78.0, "mem_rss_kb": 3 * 1024 * 1024 + 2048, "mem_vms_kb": 4 * 1024 * 1024 + 4096, "thread_count": 3, "process_count": 2, "disk_read_bytes": 60 * 1024**3, "disk_write_bytes": 0, "uptime_secs": 3600},
            }),
            json.dumps({
                "kind": "tree", "ts_ms": 3601500,
                "children": [
                    {"pid": 9999, "command": "denet", "metrics": {"cpu_usage": 8.0, "mem_rss_kb": 2048, "mem_vms_kb": 4096, "thread_count": 2, "disk_read_bytes": 0, "disk_write_bytes": 0}},
                ],
                "aggregated": {"cpu_usage": 76.0, "mem_rss_kb": 3 * 1024 * 1024 + 2048, "mem_vms_kb": 4 * 1024 * 1024 + 4096, "thread_count": 3, "process_count": 2, "disk_read_bytes": 60 * 1024**3, "disk_write_bytes": 0, "uptime_secs": 3600},
            }),
        ]) + "\n",
        encoding="utf-8",
    )
    trace_file = tmp_path / "sample_trace.txt"
    trace_file.write_text(
        "task_id\thash\tnative_id\tname\tstatus\texit\tsubmit\tduration\trealtime\t%cpu\tpeak_rss\tpeak_vmem\trchar\twchar\tattempt\tcpus\tmemory\ttime\n"
        "1\taa/1\t10\tEXOMEDEPTH:GEN_EXOMEDEPTH_COUNTS (b0)\tFAILED\t140\t00:00\t2h\t2h\t70%\t3.7 GB\t4 GB\t60 GB\t0\t1\t1\t2 GB\t2h\n"
        "2\taa/2\t11\tGATK_GCNV:GERMLINE_CNV_CALLER_COHORT (s0)\tCOMPLETED\t0\t00:00\t60m\t60m\t1200%\t2.0 GB\t4 GB\t2 GB\t0\t1\t8\t24 GB\t24h\n",
        encoding="utf-8",
    )

    out_dir = tmp_path / "opt_out"
    agg_res = subprocess.run(
        ["python3", str(REPO_ROOT / "bin" / "aggregate_denet_telemetry.py"), "--input-dir", str(raw_dir), "--outdir", str(out_dir)],
        capture_output=True, text=True, timeout=30,
    )
    assert agg_res.returncode == 0, agg_res.stderr
    summary = json.loads((out_dir / "denet_cohort_telemetry_summary.json").read_text(encoding="utf-8"))
    t0 = summary["tasks"][0]
    assert t0["peak_rss_mb"] == 3072.0, f"denet self-RSS was not subtracted: {t0}"
    assert t0["peak_cpu_percent"] == 68.0, f"denet self-CPU was not subtracted: {t0}"
    assert t0["max_threads"] == 1, f"denet self-threads were not subtracted: {t0}"

    opt_res = subprocess.run(
        [
            "python3", str(REPO_ROOT / "bin" / "optimise_resources_from_denet.py"),
            "--denet-dir", str(raw_dir),
            "--trace", str(trace_file),
            "--outdir", str(out_dir),
        ],
        capture_output=True, text=True, timeout=30,
    )
    assert opt_res.returncode == 0, opt_res.stderr
    rec_cfg = (out_dir / "resources.recommended.config").read_text(encoding="utf-8")
    report_md = (out_dir / "resource_optimisation_report.md").read_text(encoding="utf-8")
    assert "withName: 'GEN_EXOMEDEPTH_COUNTS'" in rec_cfg
    assert "TIME_TIMEOUT_RISK" in report_md
    assert "MEM_OVERALLOCATED" in report_md
    assert "CPU_OVERSUBSCRIBED_PIN_OMP" in report_md


def test_pangenome_realign_module_config_and_stub(tmp_path):
    """Verify vg pangenome realignment module, zero hardcoded paths, params files, and Nextflow stub DAG."""
    pg_mod = REPO_ROOT / "modules" / "alignment" / "modules-pangenome.nf"
    assert pg_mod.is_file()
    pg_txt = pg_mod.read_text(encoding="utf-8")
    for forbidden in ("/spaces/", "/dataG/", "/dataB/", "/home/ywolberg", "s3-us-west-2.amazonaws.com", "hprc-v2.1-mc-grch38.d46"):
        assert forbidden not in pg_txt, f"Hard-coded path/URL '{forbidden}' found in modules-pangenome.nf"

    # Verify Wits and portable pangenome params files exist and obey portability rules
    wits_pg = json.loads((REPO_ROOT / "params" / "wits" / "params-pangenome-wits.json").read_text(encoding="utf-8"))
    assert wits_pg["workflow"] == "pangenome_realign"
    assert wits_pg["pangenome_gbz"] and wits_pg["pangenome_dist"] and wits_pg["pangenome_min"] and wits_pg["pangenome_zipcodes"]
    for portable_rel in ("params/general/params-pangenome.json", "templates/params-pangenome-portable.json"):
        raw = (REPO_ROOT / portable_rel).read_text(encoding="utf-8")
        json.loads(raw)
        for forbidden in ("/home/ywolberg", "/dataG", "/dataB", "/spaces"):
            assert forbidden not in raw, f"Institutional path '{forbidden}' leaked into {portable_rel}"

    lock = json.loads((REPO_ROOT / "containers" / "container_manifest.lock.json").read_text(encoding="utf-8"))
    assert "vg" in lock["containers"] and lock["containers"]["vg"]["uri"].startswith("docker://quay.io/biocontainers/vg:")

    schema = json.loads((REPO_ROOT / "nextflow_schema.json").read_text(encoding="utf-8"))
    wf_enum = schema["definitions"]["workflow_options"]["properties"]["workflow"]["enum"]
    assert "pangenome_realign" in wf_enum and "pangenome_align_fastq" in wf_enum

    if shutil.which("nextflow"):
        # Verify BAM -> FASTQ -> vg giraffe (-z zipcodes) -> GRCh38 BAM/CRAM stub DAG end-to-end via -params-file
        ref = tmp_path / "ref.fa"
        fai = tmp_path / "ref.fa.fai"
        bam = tmp_path / "S1.bam"
        bai = tmp_path / "S1.bam.bai"
        ss = tmp_path / "bams.tsv"
        pg_dir = tmp_path / "hprc_stub"
        pg_dir.mkdir()
        gbz = pg_dir / "graph.d46.gbz"
        dist = pg_dir / "graph.d46.dist"
        minf = pg_dir / "graph.d46.shortread.withzip.min"
        zipf = pg_dir / "graph.d46.shortread.zipcodes"
        for p in (gbz, dist, minf, zipf):
            p.write_bytes(b"stub")
        params_json = tmp_path / "params_pg_stub.json"
        params_json.write_text(
            json.dumps({
                "workflow": "pangenome_realign",
                "run_stub_dag": True,
                "samplesheet_bams": str(ss),
                "ref": str(ref),
                "fai": str(fai),
                "pangenome_gbz": str(gbz),
                "pangenome_dist": str(dist),
                "pangenome_min": str(minf),
                "pangenome_zipcodes": str(zipf),
                "pangenome_output_format": "both",
                "outdir": str(tmp_path / "pg_out"),
            }),
            encoding="utf-8",
        )
        nocontainer_cfg = tmp_path / "stub_nocontainer.config"
        nocontainer_cfg.write_text(
            "apptainer.enabled = false\nsingularity.enabled = false\ndocker.enabled = false\n",
            encoding="utf-8",
        )
        ref.write_text(">chr1\nACGT\n", encoding="utf-8")
        fai.write_text("chr1\t4\t6\t4\t5\n", encoding="utf-8")
        bam.write_bytes(b"stub_bam")
        bai.write_bytes(b"stub_bai")
        ss.write_text(f"SampleID\tBAM\tBAI\nS1\t{bam}\t{bai}\n", encoding="utf-8")
        nf_env = dict(os.environ, NXF_DISABLE_CHECK_LATEST="true", NXF_OFFLINE="true")
        res = subprocess.run(
            [
                "nextflow",
                "-log", str(tmp_path / "pg_stub.log"),
                "run", str(REPO_ROOT / "main.nf"),
                "-c", str(nocontainer_cfg),
                "-profile", "standard,test",
                "-params-file", str(params_json),
                "-w", str(tmp_path / "pg_work"),
                "-stub-run",
            ],
            cwd=str(tmp_path),
            env=nf_env,
            capture_output=True,
            text=True,
            timeout=180,
        )
        assert res.returncode == 0, f"pangenome_realign stub-run failed:\n{res.stdout}\n{res.stderr}"
        trace_files = list((tmp_path / "pg_out" / "pipeline_info").glob("*_trace.txt"))
        assert trace_files, f"Expected Nextflow trace file in pg_out/pipeline_info; stdout:\n{res.stdout}"
        trace_txt = trace_files[0].read_text(encoding="utf-8")
        for proc in (
            "CONVERT_BAM_TO_FASTQ_VERIFIED",
            "EXTRACT_PANGENOME_REF_PATHS",
            "VG_GIRAFFE_SURJECT_TO_BAM",
            "FINALISE_PANGENOME_BAM",
            "CONVERT_BAM_TO_CRAM_VERIFIED",
        ):
            assert proc in trace_txt, f"Expected process {proc} in trace:\n{trace_txt}"



