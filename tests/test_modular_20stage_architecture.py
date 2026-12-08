#!/usr/bin/env python3
"""
Regression tests for the simplified 2-Part, 8-Phase, 20-Stage modular architecture,
Staged == Continuous parity, self-contained -profile test, 100% containerisation,
and FAIR release hygiene.
"""

import json
import os
import re
from pathlib import Path

import pytest


REPO_ROOT = Path(__file__).resolve().parent.parent


class TestModular20StageArchitecture:
    """Verify lib/WorkflowUtils.groovy, 6 phase subworkflows, and thin main.nf router."""

    EXPECTED_SUBWORKFLOWS = [
        "subworkflows/phase1_preprocessing.nf",
        "subworkflows/phase2_calling.nf",
        "subworkflows/phase3_merging.nf",
        "subworkflows/phase4_ml.nf",
        "subworkflows/phase5_evaluation.nf",
        "subworkflows/phase6_to_8_clinical.nf",
    ]

    def test_groovy_library_defines_all_20_canonical_stages(self):
        utils_path = REPO_ROOT / "lib" / "WorkflowUtils.groovy"
        assert utils_path.is_file(), "lib/WorkflowUtils.groovy must exist"
        txt = utils_path.read_text(encoding="utf-8")
        stage_nums = [int(m) for m in re.findall(r"stage:\s*(\d+),", txt)]
        assert stage_nums == list(range(1, 21)), (
            f"WorkflowUtils.CANONICAL_STAGES must define sequential stages 1..20, got {stage_nums}"
        )

    @pytest.mark.parametrize("rel_path", EXPECTED_SUBWORKFLOWS)
    def test_phase_subworkflow_exists_and_is_dsl2(self, rel_path):
        p = REPO_ROOT / rel_path
        assert p.is_file(), f"Missing modular phase subworkflow: {rel_path}"
        txt = p.read_text(encoding="utf-8")
        assert "nextflow.enable.dsl=2" in txt
        assert "workflow PHASE" in txt

    def test_main_nf_is_cleanly_modularised(self):
        main_txt = (REPO_ROOT / "main.nf").read_text(encoding="utf-8")
        line_count = len(main_txt.splitlines())
        assert line_count < 1450, (
            f"main.nf should remain a clean modular router (<1450 lines, down from 2,635), currently {line_count} lines"
        )
        for rel_path in self.EXPECTED_SUBWORKFLOWS:
            assert f"./{rel_path}" in main_txt, f"main.nf must include ./{rel_path}"

    @pytest.mark.parametrize(
        "standalone_mode",
        [
            "pangenome_realign",
            "qc",
            "mosdepth_consensus",
            "canoes",
            "clamms",
            "cnvkit",
            "exomedepth",
            "gcnv",
            "xhmm",
            "dragen",
            "svaba",
            "filter",
            "normalise",
            "merge",
            "truvari",
            "survivor",
            "refine",
            "cohort_merge",
            "feature_extraction",
            "cohort_db",
            "train",
            "predict",
            "evaluate",
            "iaf",
            "annotate",
            "classifycnv",
            "seenv",
            "igv",
            "visualize",
        ],
    )
    def test_every_stage_exposed_in_schema_and_main_router(self, standalone_mode):
        schema = json.loads((REPO_ROOT / "nextflow_schema.json").read_text(encoding="utf-8"))
        wf_enum = schema["definitions"]["workflow_options"]["properties"]["workflow"]["enum"]
        assert standalone_mode in wf_enum, (
            f"nextflow_schema.json workflow enum missing standalone stage '{standalone_mode}'"
        )
        main_txt = (REPO_ROOT / "main.nf").read_text(encoding="utf-8")
        assert f"'{standalone_mode}'" in main_txt, (
            f"main.nf switch router missing standalone stage '{standalone_mode}'"
        )

    def test_prebuilt_caller_vcfs_and_frozen_gcnv_contracts(self):
        schema = json.loads((REPO_ROOT / "nextflow_schema.json").read_text(encoding="utf-8"))
        props = schema["definitions"]["workflow_options"]["properties"]
        for key in ("prebuilt_caller_vcfs", "publish_gcnv_models", "gcnv_pretrained_model_dir"):
            assert key in props, f"nextflow_schema.json missing parameter '{key}'"
        phase2_txt = (REPO_ROOT / "subworkflows" / "phase2_calling.nf").read_text(encoding="utf-8")
        assert "prebuilt_caller_vcfs" in phase2_txt
        assert "discover_prebuilt_raw_vcfs" in phase2_txt
        gcnv_txt = (REPO_ROOT / "modules" / "callers" / "modules-gatk-gcnv.nf").read_text(encoding="utf-8")
        assert "publish_gcnv_models" in gcnv_txt
        assert "gcnv_pretrained_model_dir" in gcnv_txt


class TestContainerisationTestProfileAndFAIR:
    """Guarantee 100% process containerisation, self-contained -profile test, and FAIR files."""

    def test_every_process_in_modules_declares_container_or_label(self):
        nf_cfg = (REPO_ROOT / "nextflow.config").read_text(encoding="utf-8")
        with_name_patterns = re.findall(r"withName:\s*['\"]([^'\"]+)['\"]", nf_cfg)
        uncontainerised = []
        for nf_file in sorted((REPO_ROOT / "modules").rglob("*.nf")):
            txt = nf_file.read_text(encoding="utf-8")
            for m in re.finditer(r"(?m)^\s*process\s+([A-Za-z0-9_]+)\s*\{", txt):
                proc_name = m.group(1)
                start = m.end()
                depth = 1
                i = start
                while i < len(txt) and depth > 0:
                    if txt[i] == "{":
                        depth += 1
                    elif txt[i] == "}":
                        depth -= 1
                    i += 1
                body = txt[start:i]
                has_local = bool(re.search(r"(?m)^\s*(label|container)\s+", body))
                has_cfg = any(re.fullmatch(pat, proc_name) for pat in with_name_patterns)
                if not has_local and not has_cfg:
                    uncontainerised.append(f"{nf_file.relative_to(REPO_ROOT)}::{proc_name}")
        assert uncontainerised == [], (
            f"Every pipeline process must declare a container/label or match a nextflow.config withName container selector; missing on: {uncontainerised}"
        )

    def test_self_contained_test_profile_and_fair_artifacts_exist(self):
        for rel in (
            "conf/test.config",
            "pytest.ini",
            "CITATION.cff",
            "CHANGELOG.md",
            ".zenodo.json",
            "containers/Dockerfile.classifycnv",
            "docs/ARCHITECTURE_20_STAGES.md",
            "docs/DEVELOPER_GUIDE.md",
            "BEGINNER_GUIDE.md",
        ):
            assert (REPO_ROOT / rel).is_file(), f"Required documentation/FAIR artifact missing: {rel}"
        zenodo = json.loads((REPO_ROOT / ".zenodo.json").read_text(encoding="utf-8"))
        assert zenodo["license"] == "MIT"
        assert zenodo["upload_type"] == "software"
