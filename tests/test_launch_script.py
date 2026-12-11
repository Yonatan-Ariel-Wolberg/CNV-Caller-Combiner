#!/usr/bin/env python3
"""Unit tests for launch.sh unified launcher script."""

import json
from pathlib import Path
import subprocess
import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
LAUNCH_SCRIPT = REPO_ROOT / "launch.sh"


def _run(args, cwd=None, timeout=20):
    return subprocess.run(
        ["bash", str(LAUNCH_SCRIPT), *args],
        cwd=str(cwd) if cwd else None,
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        timeout=timeout,
    )


def test_launch_script_help():
    res = _run(["--help"])
    assert res.returncode == 0
    for token in (
        "CNV-Caller-Combiner Unified Launcher",
        "--input-dir",
        "--samplesheet",
        "--profile",
        "--validate-only",
        "--generate-sbatch",
        "--status",
        "--debug",
        "--diagnose",
        "--pretrained-model",
    ):
        assert token in res.stdout


def test_launch_script_syntax():
    res = subprocess.run(["bash", "-n", str(LAUNCH_SCRIPT)], capture_output=True, text=True)
    assert res.returncode == 0, res.stderr


@pytest.mark.parametrize(
    "argv,expected_err",
    [
        (["--unknown-flag-xyz"], "Unknown option"),
        (["-i"], "requires a value"),
        (["--output-dir"], "requires a value"),
        (["--workflow", "bogus_mode", "--validate-only"], "Unsupported --workflow"),
        (["--profile", "ultra", "--validate-only"], "Invalid --profile"),
        (["--build", "hg18", "--validate-only"], "Invalid --build"),
        (["--fips-strategy", "magic", "--validate-only"], "Invalid --fips-strategy"),
        (["--merger", "lumpy", "--validate-only"], "Invalid --merger"),
        (["--ml-pathway", "Z", "--validate-only"], "Invalid --ml-pathway"),
        (["--max-cpus", "16GB", "--validate-only"], "positive integer"),
        (["--max-af", "0", "--validate-only"], "float in (0, 1]"),
        (["--max-af", "1.5", "--validate-only"], "float in (0, 1]"),
        (["--sexinfo", "/nonexistent/sex.tsv", "--validate-only"], "Sexinfo not found"),
        (["-w", "evaluate", "--validate-only"], "requires --vcf-dir"),
        (["--train-ml", "-i", "/tmp", "-o", "/tmp/x", "--validate-only"], "--train-ml requires --truth-bed"),
    ],
)
def test_launch_script_rejects_invalid_args(argv, expected_err):
    res = _run(argv)
    assert res.returncode != 0
    assert "unbound variable" not in res.stderr
    assert expected_err in res.stderr


def test_launch_script_headless_missing_outdir_does_not_hang(tmp_path):
    ss = tmp_path / "ss.tsv"
    ss.write_text("SampleID\tBAM\tBAI\nS1\t/tmp/s1.bam\t/tmp/s1.bam.bai\n")
    res = _run(["--samplesheet", str(ss), "--batch"])
    assert res.returncode != 0
    assert "Missing required --output-dir" in res.stderr


def test_launch_script_input_dir_and_samplesheet_mutually_exclusive(tmp_path):
    bdir = tmp_path / "bams"
    bdir.mkdir()
    ss = tmp_path / "ss.tsv"
    ss.write_text("SampleID\tBAM\tBAI\n")
    res = _run(["-i", str(bdir), "--samplesheet", str(ss), "-o", str(tmp_path / "out"), "--validate-only"])
    assert res.returncode != 0
    assert "not both" in res.stderr


def test_launch_script_workflow_and_build_with_help():
    for flag, val in [("--workflow", "cloud"), ("--build", "hg38"), ("--enable-igv", None)]:
        argv = [flag, val, "--help"] if val else [flag, "--help"]
        res = _run(argv)
        assert res.returncode == 0
        assert flag in res.stdout


def test_launch_script_summary_flag(tmp_path):
    res = _run(["--summary", str(tmp_path)])
    assert res.returncode == 0
    assert "Analyzing pipeline results in" in res.stdout


def test_launch_script_diagnostic_relative_paths_and_sbatch(tmp_path):
    """End-to-end headless --generate-sbatch from an external cwd with relative paths."""
    ref_dir = tmp_path / "refs"
    ref_dir.mkdir()
    # Alphabetically earlier phix.fa must be deprioritised in favour of GRCh38 FASTA
    (ref_dir / "aaa_phix.fa").write_text(">phiX\nACGT\n")
    fasta = ref_dir / "primary_GRCh38.fa"
    fasta.write_text(">chr1\nACGT\n")
    (ref_dir / "primary_GRCh38.fa.fai").write_text("chr1\t4\t6\t4\t5\n")
    (ref_dir / "primary_GRCh38.dict").write_text("@HD\tVN:1.6\n")
    bed = ref_dir / "targets.bed"
    bed.write_text("chr1\t0\t4\tp1\n")
    ilist = ref_dir / "targets.interval_list"
    ilist.write_text("@HD\tVN:1.6\nchr1\t1\t4\t+\tp1\n")
    (ref_dir / "refFlat.txt").write_text("G1\tT1\tchr1\t+\t0\t4\t0\t4\t1\t0,\t4,\n")

    cram = tmp_path / "s1.cram"
    cram.write_bytes(b"CRAM")
    (tmp_path / "s1.cram.crai").write_bytes(b"CRAI")
    ss = tmp_path / "cohort.tsv"
    # Intentionally store .cram under BAM header + trailing blank lines
    ss.write_text(f"SampleID\tBAM\tBAI\nS1\t{cram}\t{cram}.crai\n\n")
    sex = tmp_path / "sex.tsv"
    sex.write_text("S1\tF\n")
    cbed = tmp_path / "consensus.bed"
    cbed.write_text("chr1\t0\t4\n")
    pen = tmp_path / "omega.tsv"
    pen.write_text("SampleID\tOmega\nS1\t0.98\n")
    model = tmp_path / "frozen.cbm"
    model.write_bytes(b"CBM")
    cal = tmp_path / "frozen.calibration.json"
    cal.write_text("{}\n")
    extra_cfg = tmp_path / "extra.config"
    extra_cfg.write_text("process.maxRetries = 2\n")

    out_rel = "out with space"
    res = _run(
        [
            "--workflow=diagnostic",
            "--samplesheet=cohort.tsv",
            f"--output-dir={out_rel}",
            "--sexinfo=sex.tsv",
            "--ref-dir=refs",
            "--consensus-bed=consensus.bed",
            "--sample-qc-penalties=omega.tsv",
            "--pretrained-model=frozen.cbm",
            "-e", "slurm,medium",
            "--use-scratch",
            "--denet",
            "--max-cpus=8",
            "--max-memory=64.GB",
            "--nice=500",
            "-c", "extra.config",
            "--skip-preflight",
            "--generate-sbatch",
        ],
        cwd=tmp_path,
    )
    assert res.returncode == 0, res.stderr

    out_dir = tmp_path / out_rel
    params = json.loads((out_dir / "params-diagnostic-balanced.json").read_text(encoding="utf-8"))
    assert params["workflow"] == "diagnostic"
    assert params["ref"] == str(fasta)
    assert params["samplesheet_crams"] == str(ss)
    assert "samplesheet_bams" not in params
    for alias in ("targets", "target_bed", "probes", "probes_bed", "standard_bed"):
        assert params[alias] == str(bed)
    assert params["interval_list"] == str(ilist)
    assert params["exome_targets"] == str(ilist)
    assert params["consensus_bed"] == str(cbed)
    assert params["sample_qc_penalties"] == str(pen)
    assert params["catboost_pretrained_model"] == str(model)
    assert params["catboost_calibrator_json"] == str(cal)
    assert params["skip_ml_training"] is False
    assert params["run_dragen"] is False
    assert params["enable_dragen"] is False
    assert params["ml_pathway"] == "B"
    assert params["min_callers_per_sample"] == 1
    assert params["max_cpus"] == 8
    assert str(REPO_ROOT) in params["bind_paths"].split(",")

    sb = out_dir / "run_pipeline.sbatch"
    assert sb.is_file()
    chk = subprocess.run(["bash", "-n", str(sb)], capture_output=True, text=True)
    assert chk.returncode == 0, chk.stderr
    sb_txt = sb.read_text(encoding="utf-8")
    assert "#SBATCH --requeue" in sb_txt
    assert "#SBATCH --signal=B:TERM@300" in sb_txt
    assert "#SBATCH --nice=500" in sb_txt
    assert "slurm_checkpoint.sh" in sb_txt
    assert "ckpt_init" in sb_txt
    assert "ckpt_guard_done" in sb_txt
    assert "ckpt_check_nxf_lock" in sb_txt
    assert "ckpt_exec" in sb_txt
    assert "source /etc/profile.d/modules.sh" in sb_txt
    assert "NXF_PROFILE='slurm,medium,scratch,denet,balanced'" in sb_txt
    assert sb_txt.count("medium") == 1
    assert 'cd "${OUTDIR}"' in sb_txt
    assert "-resume" in sb_txt


def test_launch_script_evaluate_workflow(tmp_path):
    vcf_dir = tmp_path / "vcfs"
    vcf_dir.mkdir()
    truth = tmp_path / "truth.bed"
    truth.write_text("chr1\t0\t100\tDEL\tS1\n")
    bed = tmp_path / "targets.bed"
    bed.write_text("chr1\t0\t100\n")
    res = _run(
        [
            "-w", "evaluate",
            "--vcf-dir", "vcfs",
            "--truth-bed", "truth.bed",
            "--target-bed", "targets.bed",
            "--caller", "CANOES",
            "-o", "eval_out",
            "--skip-preflight",
            "--generate-sbatch",
        ],
        cwd=tmp_path,
    )
    assert res.returncode == 0, res.stderr
    params = json.loads((tmp_path / "eval_out" / "params-evaluate-balanced.json").read_text())
    assert params["workflow"] == "evaluate"
    assert params["vcf_dir"] == str(vcf_dir)
    assert params["truth_bed"] == str(truth)
    assert params["caller"] == "CANOES"
    assert "samplesheet_bams" not in params
    # Standalone mode explicitly writes null for unset optional asset paths
    assert params["refflat"] is None
    assert params["annotsv_db"] is None


def test_launch_script_has_no_institutional_or_home_paths():
    txt = LAUNCH_SCRIPT.read_text(encoding="utf-8")
    for forbidden in ("/dataG", "/spaces", "/dataB", "/opt/exp_soft", "${HOME}", "$HOME"):
        assert forbidden not in txt, f"Found hardcoded host path token in launch.sh: {forbidden}"


def test_launch_script_refuses_missing_reference_without_preset(tmp_path):
    ss = tmp_path / "ss.tsv"
    ss.write_text("SampleID\tBAM\tBAI\nS1\t/tmp/s1.bam\t/tmp/s1.bam.bai\n")
    res = _run(["--samplesheet", str(ss), "-o", str(tmp_path / "out"), "--skip-preflight", "--validate-only"])
    assert res.returncode != 0
    assert "Missing required reference FASTA" in res.stderr


def test_launch_script_extra_config_omits_unset_nulls(tmp_path):
    ss = tmp_path / "ss.tsv"
    ss.write_text("SampleID\tBAM\tBAI\nS1\t/tmp/s1.bam\t/tmp/s1.bam.bai\n")
    sex = tmp_path / "sex.tsv"
    sex.write_text("S1\tM\n")
    cfg = tmp_path / "site.config"
    cfg.write_text("params.ref = '/site/ref.fa'\nparams.target_bed = '/site/targets.bed'\n")
    res = _run(
        [
            "--samplesheet", str(ss),
            "--sexinfo", str(sex),
            "-c", str(cfg),
            "-o", str(tmp_path / "out"),
            "--skip-preflight",
            "--validate-only",
        ]
    )
    assert res.returncode == 0, res.stderr
    params = json.loads((tmp_path / "out" / "params-local-balanced.json").read_text())
    for omitted in ("ref", "fasta", "targets", "target_bed", "probes_bed", "refflat", "annotsv_db"):
        assert omitted not in params, f"Unset key '{omitted}' must be omitted when -c is supplied"


def test_launch_script_params_file_preset_and_bind_paths(tmp_path):
    ss = tmp_path / "ss.tsv"
    ss.write_text("SampleID\tBAM\tBAI\nS1\t/tmp/s1.bam\t/tmp/s1.bam.bai\n")
    sex = tmp_path / "sex.tsv"
    sex.write_text("S1\tF\n")
    preset = tmp_path / "site_preset.json"
    preset.write_text(json.dumps({
        "workflow": "diagnostic",
        "filter_profile": "high_precision",
        "ref": "/preset/GRCh38.fa",
        "target_bed": "/preset/probes.bed",
        "refflat": "/preset/refFlat.txt",
        "sexinfo": str(sex),
        "bind_paths": "/preset",
    }))
    res = _run(
        [
            "--params-file", str(preset),
            "--samplesheet", str(ss),
            "--bind-paths", "/customA,/customB",
            "-o", str(tmp_path / "out"),
            "--skip-preflight",
            "--validate-only",
        ]
    )
    assert res.returncode == 0, res.stderr
    params = json.loads((tmp_path / "out" / "params-diagnostic-high_precision.json").read_text())
    assert params["workflow"] == "diagnostic"
    assert params["filter_profile"] == "high_precision"
    assert params["ref"] == "/preset/GRCh38.fa"
    assert params["target_bed"] == "/preset/probes.bed"
    assert params["refflat"] == "/preset/refFlat.txt"
    assert params["sexinfo"] == str(sex)
    binds = params["bind_paths"].split(",")
    for expected in ("/preset", "/customA", "/customB", str(REPO_ROOT)):
        assert expected in binds
    for forbidden in ("/spaces", "/dataG", "/dataB"):
        assert forbidden not in binds

