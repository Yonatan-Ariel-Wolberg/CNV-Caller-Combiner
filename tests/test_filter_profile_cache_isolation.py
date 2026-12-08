#!/usr/bin/env python3
"""
Regression and LIVE Nextflow -resume cache-isolation test suite for Stage 5
caller quality filters (modules/filters/quality-filters.nf) and Stage 6 quality
normalisation (modules/normalise/normalise-quality.nf).

Guards permanently against:
  1. Silent Nextflow -resume AST TaskHasher collisions across `balanced`,
     `max_sensitivity`, and `high_precision` profiles when thresholds were
     hidden exclusively inside top-level Groovy helper functions.
  2. Regressions in CNVkit |FOLD_CHANGE_LOG| >= cnvkit_abs_log2_min filtering
     (0.35 max_sensitivity / 0.45 balanced / 0.55 high_precision / 0 disabled).
  3. Config / JSON / schema drift across nextflow.config, nextflow_schema.json,
     and all 12 params/*/params-filter-*.json files.
"""

import glob
import gzip
import json
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
QUALITY_FILTERS_NF = REPO_ROOT / "modules" / "filters" / "quality-filters.nf"
NORMALISE_QUALITY_NF = REPO_ROOT / "modules" / "normalise" / "normalise-quality.nf"
NEXTFLOW_CONFIG = REPO_ROOT / "nextflow.config"
NEXTFLOW_SCHEMA = REPO_ROOT / "nextflow_schema.json"


def _extract_process_blocks(nf_path: Path) -> dict[str, str]:
    txt = nf_path.read_text(encoding="utf-8")
    blocks: dict[str, str] = {}
    for m in re.finditer(r"process\s+(\w+)\s*\{(.*?)(?=\nprocess\s|\nworkflow\s|\Z)", txt, re.S):
        blocks[m.group(1)] = m.group(2)
    return blocks


def _extract_cnvkit_awk_program(min_size: int, min_probes: int, abs_log2_min: float) -> str:
    """Extract the exact AWK program from FILTER_CNVKIT_QUALITY and substitute Nextflow vars."""
    blocks = _extract_process_blocks(QUALITY_FILTERS_NF)
    body = blocks["FILTER_CNVKIT_QUALITY"]
    m = re.search(r"\| awk '(.*?)' > temp_filtered\.vcf", body, re.S)
    assert m is not None, "Could not locate AWK filter block in FILTER_CNVKIT_QUALITY"
    awk_src = m.group(1)
    # Undo Groovy triple-double-quote escaping used inside quality-filters.nf
    awk_src = awk_src.replace("\\$", "$")
    awk_src = awk_src.replace("\\\\", "\\")
    awk_src = awk_src.replace('\\"', '"')
    awk_src = awk_src.replace("${min_size}", str(min_size))
    awk_src = awk_src.replace("${min_probes}", str(min_probes))
    awk_src = awk_src.replace("${abs_log2_min}", str(abs_log2_min))
    return awk_src


def _find_bcftools_sif() -> Path | None:
    candidates = [
        Path.home() / ".apptainer" / "cache" / "quay.io-biocontainers-bcftools-1.23.1--hb2cee57_0.img",
        Path("/spaces/ywolberg/nxf_cache/quay.io-biocontainers-bcftools-1.23.1--hb2cee57_0.img"),
    ]
    for c in candidates:
        if c.is_file():
            return c
    return None


# =============================================================================
# 1. STATIC AST & SIGNATURE PARITY TESTS
# =============================================================================


class TestFilterProfileCacheContracts:
    """Verify every Stage 5 filter and Stage 6 normaliser process exposes all
    relevant params directly in process script scope for Nextflow TaskHasher."""

    EXPECTED_FILTER_PARAMS = {
        "FILTER_CANOES_QUALITY": ["params.filter_profile", "params.canoes_q_some_min", "params.canoes_min_size"],
        "FILTER_CLAMMS_QUALITY": [
            "params.filter_profile",
            "params.clamms_q_some_min",
            "params.clamms_q_exact_del_min",
            "params.clamms_q_exact_dup_min",
        ],
        "FILTER_XHMM_QUALITY": [
            "params.filter_profile",
            "params.xhmm_sq_min",
            "params.xhmm_ndq_min",
            "params.xhmm_eq_min",
            "params.xhmm_min_size",
        ],
        "FILTER_CNVKIT_QUALITY": [
            "params.filter_profile",
            "params.cnvkit_min_size",
            "params.cnvkit_min_probes",
            "params.cnvkit_abs_log2_min",
        ],
        "FILTER_GCNV_QUALITY": [
            "params.filter_profile",
            "params.gcnv_qs_del_min",
            "params.gcnv_qs_dup_min",
            "params.gcnv_single_interval_qs_min",
        ],
        "FILTER_DRAGEN_QUALITY": [
            "params.filter_profile",
            "params.dragen_qual_min",
            "params.dragen_min_bc",
            "params.dragen_min_size",
        ],
        "FILTER_DRAGEN_SV_QUALITY": ["params.filter_profile", "params.dragen_sv_qual_min"],
        "FILTER_SVABA_QUALITY": ["params.filter_profile", "params.svaba_qual_min"],
        "FILTER_EXOMEDEPTH_QUALITY": [
            "params.filter_profile",
            "params.exomedepth_bf_min",
            "params.exomedepth_min_size",
        ],
    }

    def test_all_9_filter_processes_expose_params_and_signature(self):
        blocks = _extract_process_blocks(QUALITY_FILTERS_NF)
        assert set(self.EXPECTED_FILTER_PARAMS.keys()).issubset(set(blocks.keys()))

        for proc_name, required_refs in self.EXPECTED_FILTER_PARAMS.items():
            body = blocks[proc_name]
            script_match = re.search(r"\bscript:\s*(.*)", body, re.S)
            assert script_match is not None, f"{proc_name} missing script: block"
            script_body = script_match.group(1)
            for ref in required_refs:
                assert ref in script_body, f"{proc_name} must directly dereference {ref} inside script:"
            assert "# NXF_FILTER_SIGNATURE=" in script_body, (
                f"{proc_name} must embed '# NXF_FILTER_SIGNATURE=' in bash script body"
            )

    def test_normalise_process_exposes_params_and_signature(self):
        blocks = _extract_process_blocks(NORMALISE_QUALITY_NF)
        assert "NORMALISE_CNV_QUALITY_SCORES_PROC" in blocks
        script_match = re.search(r"\bscript:\s*(.*)", blocks["NORMALISE_CNV_QUALITY_SCORES_PROC"], re.S)
        assert script_match is not None
        script_body = script_match.group(1)
        for ref in [
            "params.enable_probe_length_harmonisation",
            "params.filter_profile",
            "params.clamms_q_exact_del_min",
            "params.clamms_q_exact_dup_min",
        ]:
            assert ref in script_body, f"NORMALISE_CNV_QUALITY_SCORES_PROC missing direct {ref}"
        assert "# NXF_NORM_SIGNATURE=" in script_body

    def test_cnvkit_abs_log2_min_config_schema_and_json_parity(self):
        expected = {
            "max_sensitivity": 0.35,
            "balanced": 0.45,
            "high_precision": 0.55,
        }
        # 1. All params/*/params-filter-*.json files (12 with local gitignored params/ddd-uk/, 9 in public CI)
        json_files = sorted(glob.glob(str(REPO_ROOT / "params" / "*" / "params-filter-*.json")))
        has_ddd_uk = (REPO_ROOT / "params" / "ddd-uk").is_dir()
        expected_count = 12 if has_ddd_uk else 9
        assert len(json_files) == expected_count, (
            f"Expected {expected_count} params-filter-*.json files, found {len(json_files)}"
        )
        for jf in json_files:
            data = json.loads(Path(jf).read_text(encoding="utf-8"))
            prof = data["filter_profile"]
            assert prof in expected
            assert data.get("cnvkit_abs_log2_min") == pytest.approx(expected[prof]), (
                f"{jf} has wrong cnvkit_abs_log2_min={data.get('cnvkit_abs_log2_min')}"
            )

        # 2. nextflow_schema.json
        schema = json.loads(NEXTFLOW_SCHEMA.read_text(encoding="utf-8"))
        wf_props = schema["definitions"]["workflow_options"]["properties"]
        assert "cnvkit_abs_log2_min" in wf_props
        assert wf_props["cnvkit_abs_log2_min"]["default"] is None

        # 3. nextflow.config top-level + profile blocks
        cfg_txt = NEXTFLOW_CONFIG.read_text(encoding="utf-8")
        assert re.search(r"cnvkit_abs_log2_min\s*=\s*null", cfg_txt)
        for prof, val in expected.items():
            prof_block = re.search(rf"\b{prof}\s*\{{\s*params\s*\{{(.*?)\}}\s*\}}", cfg_txt, re.S)
            assert prof_block is not None, f"Missing {prof} block in nextflow.config"
            assert re.search(rf"cnvkit_abs_log2_min\s*=\s*{val}\b", prof_block.group(1)), (
                f"nextflow.config profile {prof} missing cnvkit_abs_log2_min = {val}"
            )


# =============================================================================
# 2. FUNCTIONAL CNVKIT |FOLD_CHANGE_LOG| AWK GATE TESTS
# =============================================================================


class TestCNVkitAbsLog2Gate:
    """Exercise the exact FILTER_CNVKIT_QUALITY AWK logic against realistic VCF rows."""

    SAMPLE_VCF = "\n".join([
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr7,length=159345973>",
        "##contig=<ID=chr18,length=80373285>",
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">',
        '##INFO=<ID=FOLD_CHANGE_LOG,Number=1,Type=Float,Description="Log2 fold change">',
        '##INFO=<ID=PROBES,Number=1,Type=Integer,Description="Probe count">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
        # 1. Deep true DEL: len=20kb, probes=10, |log2|=1.037 -> PASS ALL profiles
        "chr7\t10000\tDEL_STRONG\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=30000;FOLD_CHANGE_LOG=-1.03722;PROBES=10\tGT\t0/1",
        # 2. High-confidence DUP: len=15kb, probes=6, |log2|=0.589 -> PASS ALL profiles
        "chr18\t100000\tDUP_HIGH\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=115000;FOLD_CHANGE_LOG=0.589397;PROBES=6\tGT\t0/1",
        # 3. Balanced boundary DUP: len=6kb, probes=3, |log2|=0.450 -> PASS max_sens & balanced; DROP high_prec
        "chr18\t200000\tDUP_BAL_EDGE\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=206000;FOLD_CHANGE_LOG=0.45;PROBES=3\tGT\t0/1",
        # 4. Low-amplitude off-target noise DUP: len=425kb, probes=9, |log2|=0.416 -> PASS max_sens; DROP balanced & high_prec
        "chr18\t300000\tDUP_NOISE_041\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=725000;FOLD_CHANGE_LOG=0.415757;PROBES=9\tGT\t0/1",
        # 5. Sub-threshold gentle dip DEL: len=50kb, probes=12, |log2|=0.25 -> DROP ALL active profiles; PASS only if abs_log2_min=0
        "chr18\t800000\tDEL_NOISE_025\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=850000;FOLD_CHANGE_LOG=-0.25;PROBES=12\tGT\t0/1",
        # 6. Small 2-probe DEL with strong log2: len=2kb, probes=2, |log2|=0.80 -> PASS max_sens only
        "chr18\t900000\tDEL_SMALL_2P\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=902000;FOLD_CHANGE_LOG=-0.80;PROBES=2\tGT\t0/1",
        # 7. Record missing FOLD_CHANGE_LOG: len=15kb, probes=6 -> must NOT be falsely dropped by abs_log2 gate
        "chr18\t950000\tDEL_NO_LOG2\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=965000;PROBES=6\tGT\t0/1",
    ]) + "\n"

    def _run_awk(self, min_size: int, min_probes: int, abs_log2_min: float) -> list[str]:
        awk_prog = _extract_cnvkit_awk_program(min_size, min_probes, abs_log2_min)
        proc = subprocess.run(
            ["awk", awk_prog],
            input=self.SAMPLE_VCF,
            text=True,
            capture_output=True,
            check=True,
        )
        return [
            line.split("\t")[2]
            for line in proc.stdout.splitlines()
            if line and not line.startswith("#")
        ]

    def test_cnvkit_awk_profiles_strictly_monotonic_and_exact(self):
        ids_max = self._run_awk(min_size=1000, min_probes=2, abs_log2_min=0.35)
        ids_bal = self._run_awk(min_size=5000, min_probes=3, abs_log2_min=0.45)
        ids_hp = self._run_awk(min_size=10000, min_probes=5, abs_log2_min=0.55)
        ids_off = self._run_awk(min_size=5000, min_probes=3, abs_log2_min=0.0)

        assert ids_max == [
            "DEL_STRONG", "DUP_HIGH", "DUP_BAL_EDGE", "DUP_NOISE_041", "DEL_SMALL_2P", "DEL_NO_LOG2"
        ]
        assert ids_bal == ["DEL_STRONG", "DUP_HIGH", "DUP_BAL_EDGE", "DEL_NO_LOG2"]
        assert ids_hp == ["DEL_STRONG", "DUP_HIGH", "DEL_NO_LOG2"]
        assert ids_off == ["DEL_STRONG", "DUP_HIGH", "DUP_BAL_EDGE", "DUP_NOISE_041", "DEL_NOISE_025", "DEL_NO_LOG2"]
        assert len(ids_max) > len(ids_bal) > len(ids_hp)


# =============================================================================
# 3. LIVE NEXTFLOW -resume HASH-ISOLATION END-TO-END TEST
# =============================================================================


class TestLiveNextflowResumeCacheIsolation:
    """Run real Nextflow 25.10 with -resume against a shared work directory across
    balanced, max_sensitivity, high_precision, repeat-balanced, and --filter_profile
    override modes to prove ZERO cross-profile cache collisions and working
    same-profile cache hits."""

    @staticmethod
    def _count_vcf_records(vcf_gz: Path) -> int:
        with gzip.open(vcf_gz, "rt", encoding="utf-8") as fh:
            return sum(1 for line in fh if line and not line.startswith("#"))

    @staticmethod
    def _parse_process_hashes(stdout: str) -> dict[str, tuple[str, bool]]:
        """Return {proc_name: (work_hash, is_cached)} from Nextflow log output."""
        found: dict[str, tuple[str, bool]] = {}
        for line in stdout.splitlines():
            m = re.search(
                r"\[([0-9a-f]{2}/[0-9a-f]{6})\]\s+(Cached process|Submitted process)\s+>\s+(\S+)",
                line,
            )
            if m:
                found[m.group(3)] = (m.group(1), m.group(2) == "Cached process")
        return found

    def test_live_nextflow_resume_separates_all_profiles_and_reuses_same_profile(self, tmp_path):
        nxf_bin = shutil.which("nextflow") or "/opt/exp_soft/bioinf/nextflow/25.10/nextflow"
        apptainer_bin = shutil.which("apptainer") or shutil.which("singularity")
        bcftools_sif = _find_bcftools_sif()
        if not Path(nxf_bin).is_file() or not apptainer_bin or bcftools_sif is None:
            pytest.skip("Live Nextflow + Apptainer + cached bcftools SIF required")

        # Stage minimal synthetic raw VCF inputs (ExomeDepth + CNVkit)
        inputs_dir = tmp_path / "inputs"
        inputs_dir.mkdir()
        ed_vcf = inputs_dir / "SAMPLE1.raw.exomedepth.cnv.vcf"
        ed_vcf.write_text(
            "\n".join([
                "##fileformat=VCFv4.2",
                "##contig=<ID=chr1,length=248956422>",
                '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
                '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">',
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
                '##FORMAT=<ID=BF,Number=1,Type=Float,Description="Bayes factor">',
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1",
                # BF=6, len=400 -> max_sensitivity only (BF>=5, size>=0)
                "chr1\t1000\tED1\tN\t<DEL>\t6\tLowQual\tSVTYPE=DEL;END=1400\tGT:BF\t0/1:6.0",
                # BF=15, len=800 -> max_sensitivity & balanced (BF>=10, size>=500)
                "chr1\t5000\tED2\tN\t<DEL>\t15\tPASS\tSVTYPE=DEL;END=5800\tGT:BF\t0/1:15.0",
                # BF=50, len=5000 -> all 3 profiles (BF>=30, size>=1000)
                "chr1\t10000\tED3\tN\t<DUP>\t50\tPASS\tSVTYPE=DUP;END=15000\tGT:BF\t0/1:50.0",
            ]) + "\n",
            encoding="utf-8",
        )

        cnvkit_vcf = inputs_dir / "SAMPLE1.raw.cnvkit.cnv.vcf"
        cnvkit_vcf.write_text(TestCNVkitAbsLog2Gate.SAMPLE_VCF, encoding="utf-8")

        # Driver workflow importing the REAL quality-filters.nf module
        driver_nf = tmp_path / "driver.nf"
        driver_nf.write_text(
            f"""
nextflow.enable.dsl=2
include {{ FILTER_EXOMEDEPTH_QUALITY; FILTER_CNVKIT_QUALITY }} from '{QUALITY_FILTERS_NF}'

workflow {{
    ch_ed     = Channel.of(['EXOMEDEPTH_full', [file('{ed_vcf}')]])
    ch_cnvkit = Channel.of(['CNVKIT_full',     [file('{cnvkit_vcf}')]])
    FILTER_EXOMEDEPTH_QUALITY(ch_ed)
    FILTER_CNVKIT_QUALITY(ch_cnvkit)
}}
""".lstrip(),
            encoding="utf-8",
        )

        # Lightweight override config using local executor + pre-cached bcftools SIF (zero network pull)
        override_cfg = tmp_path / "override.config"
        override_cfg.write_text(
            f"""
apptainer.enabled = true
apptainer.autoMounts = true
singularity.enabled = false
docker.enabled = false
process {{
    executor = 'local'
    withLabel: bcftools {{
        container = '{bcftools_sif}'
    }}
}}
""".lstrip(),
            encoding="utf-8",
        )

        work_dir = tmp_path / "work"
        env = os.environ.copy()
        env["NXF_ANSI_LOG"] = "false"
        env["NXF_HOME"] = str(Path.home() / ".nextflow")
        env["NXF_OFFLINE"] = "true"

        def run_nxf(tag: str, extra_args: list[str]) -> tuple[dict[str, tuple[str, bool]], Path]:
            outdir = tmp_path / f"out_{tag}"
            cmd = [
                nxf_bin,
                "-C", str(NEXTFLOW_CONFIG),
                "run", str(driver_nf),
                "-c", str(override_cfg),
                "-w", str(work_dir),
                "--outdir", str(outdir),
                *extra_args,
            ]
            proc = subprocess.run(
                cmd,
                cwd=str(tmp_path),
                env=env,
                text=True,
                capture_output=True,
                timeout=180,
            )
            assert proc.returncode == 0, (
                f"Nextflow run '{tag}' failed (rc={proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
            )
            return self._parse_process_hashes(proc.stdout), outdir

        # 1. Balanced (cold)
        h_bal_1, out_bal_1 = run_nxf("bal_1", ["-profile", "balanced"])
        # 2. Max Sensitivity (-resume on SAME work_dir -> MUST NOT hit balanced cache!)
        h_max, out_max = run_nxf("max", ["-profile", "max_sensitivity", "-resume"])
        # 3. High Precision (-resume on SAME work_dir -> MUST NOT hit balanced or max cache!)
        h_hp, out_hp = run_nxf("hp", ["-profile", "high_precision", "-resume"])
        # 4. Balanced repeat (-resume on SAME work_dir -> MUST hit Run 1 cache!)
        h_bal_2, out_bal_2 = run_nxf("bal_2", ["-profile", "balanced", "-resume"])
        # 5. CLI --filter_profile max_sensitivity (no -profile block -> params.*_min are null!)
        h_cli_max, out_cli_max = run_nxf("cli_max", ["--filter_profile", "max_sensitivity", "-resume"])

        for proc in ("FILTER_EXOMEDEPTH_QUALITY", "FILTER_CNVKIT_QUALITY"):
            assert proc in h_bal_1 and proc in h_max and proc in h_hp and proc in h_bal_2 and proc in h_cli_max
            # Distinct hashes across all 3 profiles
            hashes_3 = {h_bal_1[proc][0], h_max[proc][0], h_hp[proc][0]}
            assert len(hashes_3) == 3, (
                f"CACHE COLLISION for {proc}: bal={h_bal_1[proc]}, max={h_max[proc]}, hp={h_hp[proc]}"
            )
            # Neither max_sensitivity nor high_precision may hit cache on first run
            assert h_max[proc][1] is False, f"{proc} max_sensitivity falsely hit cache!"
            assert h_hp[proc][1] is False, f"{proc} high_precision falsely hit cache!"
            # Balanced repeat MUST reuse exact Run 1 hash from cache
            assert h_bal_2[proc][0] == h_bal_1[proc][0], f"{proc} balanced repeat lost cache hash!"
            assert h_bal_2[proc][1] is True, f"{proc} balanced repeat failed to reuse cache!"
            # CLI --filter_profile max_sensitivity MUST NEVER collide with balanced!
            assert h_cli_max[proc][0] != h_bal_1[proc][0], (
                f"{proc} --filter_profile max_sensitivity collided with balanced cache!"
            )

        # Verify actual filtered call counts obey strict monotonicity AND exact thresholds
        ed_max_n = self._count_vcf_records(out_max / "EXOMEDEPTH_full/filtered_vcfs/SAMPLE1.quality-filtered.raw.exomedepth.cnv.vcf.gz")
        ed_bal_n = self._count_vcf_records(out_bal_1 / "EXOMEDEPTH_full/filtered_vcfs/SAMPLE1.quality-filtered.raw.exomedepth.cnv.vcf.gz")
        ed_hp_n  = self._count_vcf_records(out_hp / "EXOMEDEPTH_full/filtered_vcfs/SAMPLE1.quality-filtered.raw.exomedepth.cnv.vcf.gz")
        ed_cli_n = self._count_vcf_records(out_cli_max / "EXOMEDEPTH_full/filtered_vcfs/SAMPLE1.quality-filtered.raw.exomedepth.cnv.vcf.gz")
        assert (ed_max_n, ed_bal_n, ed_hp_n) == (3, 2, 1)
        assert ed_cli_n == 3

        ck_max_n = self._count_vcf_records(out_max / "CNVKIT_full/filtered_vcfs/SAMPLE1.quality-filtered.raw.cnvkit.cnv.vcf.gz")
        ck_bal_n = self._count_vcf_records(out_bal_1 / "CNVKIT_full/filtered_vcfs/SAMPLE1.quality-filtered.raw.cnvkit.cnv.vcf.gz")
        ck_hp_n  = self._count_vcf_records(out_hp / "CNVKIT_full/filtered_vcfs/SAMPLE1.quality-filtered.raw.cnvkit.cnv.vcf.gz")
        ck_cli_n = self._count_vcf_records(out_cli_max / "CNVKIT_full/filtered_vcfs/SAMPLE1.quality-filtered.raw.cnvkit.cnv.vcf.gz")
        assert (ck_max_n, ck_bal_n, ck_hp_n) == (6, 4, 3)
        assert ck_cli_n == 6
