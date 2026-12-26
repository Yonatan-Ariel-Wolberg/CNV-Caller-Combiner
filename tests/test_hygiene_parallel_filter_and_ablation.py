#!/usr/bin/env python3
"""Unit tests for default-preserving caller hygiene, SeeNV/IGV hardening,
attrition funnel pass-through/ACMG labels, per-sample parallel FILTER_*_QUALITY,
native truth_bed CatBoost fallback, and --workflow ablation integration.
"""
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent


def test_nextflow_schema_valid_json_and_keys():
    schema = json.loads((REPO / "nextflow_schema.json").read_text(encoding="utf-8"))
    wf_enum = schema["definitions"]["workflow_options"]["properties"]["workflow"]["enum"]
    assert "ablation" in wf_enum
    hyg = schema["definitions"]["caller_and_visualisation_hygiene"]["properties"]
    for key in (
        "clamms_insert_size",
        "clamms_knn_k",
        "canoes_max_calls_per_chr",
        "skip_acmg_stratification",
        "igv_flanking",
        "igv_max_span_bp",
        "seenv_max_calls",
        "catboost_exclude_pangenome_features",
        "pangenome_refgaps_bed",
        "ablation_pangenome_features_dir",
        "ablation_linear_features_dir",
        "ablation_truth_bed",
        "ablation_family_map",
        "ablation_zero_shot_model",
    ):
        assert key in hyg, f"Missing schema key: {key}"


def test_nextflow_config_no_unused_or_duplicate_keys():
    cfg = (REPO / "nextflow.config").read_text(encoding="utf-8")
    assert "cnvkit_gq_threshold" not in cfg
    assert cfg.count("skip_acmg_stratification") == 1
    assert "skip_acmg_stratification = false" in cfg
    assert "clamms_insert_size       = 200" in cfg
    assert "clamms_knn_k             = 20" in cfg
    assert "canoes_max_calls_per_chr = 50" in cfg
    assert "igv_max_span_bp              = 200000" in cfg
    for gkey in (
        "gcnv_class_coherence_length",
        "gcnv_cnv_coherence_length",
        "gcnv_enable_bias_factors",
        "gcnv_interval_psi_scale",
        "gcnv_sample_psi_scale",
        "gcnv_log_mean_bias_sd",
    ):
        assert cfg.count(f"{gkey} ") + cfg.count(f"{gkey}=") == 1, f"Duplicate {gkey}"


def test_caller_hygiene_wires_params_and_fixes_elvis():
    clamms_nf = (REPO / "modules/callers/modules-clamms.nf").read_text(encoding="utf-8")
    assert "params.get('clamms_insert_size'" in clamms_nf
    assert "export INSERT_SIZE=${insert_size}" in clamms_nf
    assert "params.get('clamms_knn_k'" in clamms_nf
    assert "${knn_k}" in clamms_nf

    ref_r = (REPO / "bin/custom_ref_panel.R").read_text(encoding="utf-8")
    assert "min(knn.k, length(cand.idx))" in ref_r

    canoes_nf = (REPO / "modules/callers/modules-canoes.nf").read_text(encoding="utf-8")
    assert "numrefs = 30" in canoes_nf
    assert "params.canoes_max_calls_per_chr = 50" in canoes_nf
    assert "NO_REF_SAMPLES_FILE" in canoes_nf
    assert "${max_calls_chr}" in canoes_nf

    canoes_r = (REPO / "bin/run_canoes.R").read_text(encoding="utf-8")
    assert "max_calls_per_chr" in canoes_r
    assert "nrow(pass_calls) >= max_calls_per_chr" in canoes_r

    ed_nf = (REPO / "modules/callers/modules-exomedepth.nf").read_text(encoding="utf-8")
    assert "params.exomedepth_min_correlation != null" in ed_nf
    assert "params.exomedepth_transition_prob != null" in ed_nf


def test_visualisation_hardening_and_resources():
    res_cfg = (REPO / "conf/resources.config").read_text(encoding="utf-8")
    for pname in (
        "GENERATE_IGV_REPORT",
        "SEENV_BUILD_COHORT_DB",
        "SEENV_GENERATE_INFOGRAPHICS",
        "RUN_CATBOOST_ABLATION",
    ):
        assert f"withName: '{pname}'" in res_cfg

    igv_nf = (REPO / "modules/visualization/modules-igv.nf").read_text(encoding="utf-8")
    assert "igv_max_span_bp" in igv_nf
    assert "_LEFT_BP" in igv_nf or "{side}_BP" in igv_nf
    assert "ORIG_SVLEN" in igv_nf

    seenv_nf = (REPO / "modules/visualization/modules-seenv.nf").read_text(encoding="utf-8")
    assert "[SeeNV WARNING]" in seenv_nf
    assert "--bind_paths" in seenv_nf
    assert re.search(
        r"set -euo pipefail\s*\n(?:\s*#[^\n]*\n)*\s*render_cnv_infographics\.py",
        seenv_nf,
    )


def test_per_sample_parallel_filters_no_collect_barrier():
    p2 = (REPO / "subworkflows/phase2_calling.nf").read_text(encoding="utf-8")
    for line in p2.splitlines():
        if "FILTER_" in line and ("_FULL(" in line or "_QUALITY(" in line):
            assert ".collect()" not in line, f"Serial .collect() barrier remains: {line.strip()}"
    qf = (REPO / "modules/filters/quality-filters.nf").read_text(encoding="utf-8")
    assert "probes_norm_chr.bed" in qf
    assert "probes_norm_nochr.bed" in qf
    assert qf.count("pattern: '*.vcf.gz*'") == 9


def test_attrition_funnel_passthrough_and_acmg_csv(tmp_path):
    eval_dir = tmp_path / "eval"
    eval_dir.mkdir()
    rdir = tmp_path / "res"
    (rdir / "consensus_acmg_reports").mkdir(parents=True)
    for fname, cnt in [
        ("1_raw_CANOES_quality_summary.txt", 1000),
        ("2_quality_filtered_CANOES_quality_summary.txt", 400),
        ("4_merged_intrasample_quality_summary.txt", 300),
        ("6_cohort_merged_quality_summary.txt", 200),
        ("8_af_filtered_quality_summary.txt", 80),
        ("10_classifycnv_scored_quality_summary.txt", 80),
    ]:
        (eval_dir / fname).write_text(f"Total CNV Calls: {cnt}\n", encoding="utf-8")
    (rdir / "consensus_acmg_reports" / "Cohort_Rare_CNVs_ACMG4_5.csv").write_text(
        "CHROM,POS,END\nchr1,100,200\nchr2,300,400\nchr3,500,600\n",
        encoding="utf-8",
    )

    out_prefix = tmp_path / "funnel"
    cmd = [
        sys.executable,
        str(REPO / "bin/generate_attrition_funnel.py"),
        "--results-dir", str(rdir),
        "--eval-dir", str(eval_dir),
        "--pathway", "B",
        "--output-prefix", str(out_prefix),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    md = (tmp_path / "funnel_table.md").read_text(encoding="utf-8")
    # Stage 6 ML skipped -> must carry forward 200 (not 0 / -100%)
    assert "6. CatBoost Machine Learning Validation (Skipped)** | **200** | `0.0%`" in md
    assert "−100.0%" not in md
    # Stage 8 must pick up ACMG4_5 CSV count = 3 instead of falsely printing skipped
    assert "8. ACMG Class 4/5 Prioritisation** | **3**" in md
    assert "Skipped (pass-through; run_svaba/run_refinement=false" in md
    assert proc.returncode == 0


def test_native_truth_bed_fallback_and_ablation_wiring():
    p4 = (REPO / "subworkflows/phase4_ml.nf").read_text(encoding="utf-8")
    assert "WorkflowUtils.isParamSet(params, 'truth_bed')" in p4
    main_nf = (REPO / "main.nf").read_text(encoding="utf-8")
    assert "case['ablation']:" in main_nf
    assert "CATBOOST_ABLATION(" in main_nf
    assert "is_param_set('truth_bed')" in main_nf
    assert (REPO / "modules/ml/modules-ablation.nf").is_file()
    assert (REPO / "modules/ml/catboost-ablation.nf").is_symlink()
    assert (REPO / "bin/run_pangenome_catboost_ablation.py").is_file()

    # Syntax-compile the ablation script cleanly
    subprocess.run(
        [sys.executable, "-m", "py_compile", str(REPO / "bin/run_pangenome_catboost_ablation.py")],
        check=True,
    )


def test_1kgp_and_dddafrica_params_enable_full_nextflow_stages():
    for rel in (
        "params/1kgp/params-1kgp-transferability.json",
        "params/1kgp/params-1kgp-eur-control.json",
        "params/1kgp/params-1kgp-afr-pangenome-stage2-local.json",
        "params/1kgp/params-1kgp-eur-pangenome-stage2-local.json",
    ):
        d = json.loads((REPO / rel).read_text(encoding="utf-8"))
        assert d["skip_ml_training"] is False, rel
        assert d["run_svaba"] is True, rel
        assert d["run_refinement"] is True, rel
    ddda = json.loads((REPO / "params/ddd-africa/params-diagnostic-wits-ddd-africa.json").read_text(encoding="utf-8"))
    assert ddda["run_svaba"] is True
    assert ddda["run_refinement"] is True
    assert ddda["skip_ml_training"] is False


def test_ablation_apply_id_map_safely_preserves_and_resolves_overlap(tmp_path):
    pd = pytest.importorskip("pandas")
    sys.path.insert(0, str(REPO / "bin"))
    import importlib
    ab_mod = importlib.import_module("run_pangenome_catboost_ablation")

    mp = tmp_path / "ids.map"
    mp.write_text("S_A1\tS_B1\nS_A2\tS_B2\n", encoding="utf-8")

    # 1. Direct overlap already maximal -> must NOT destroy match via forward map
    truth_a = pd.DataFrame({"sample_id": ["S_A1", "S_A2"]})
    kept = ab_mod.apply_id_map_safely(truth_a, {"S_A1", "S_A2"}, str(mp))
    assert list(kept["sample_id"]) == ["S_A1", "S_A2"]

    # 2. Forward mapping needed (truth=A, features=B)
    fwd = ab_mod.apply_id_map_safely(truth_a, {"S_B1", "S_B2"}, str(mp))
    assert list(fwd["sample_id"]) == ["S_B1", "S_B2"]

    # 3. Reverse mapping needed (truth=B, features=A)
    truth_b = pd.DataFrame({"sample_id": ["S_B1", "S_B2"]})
    rev = ab_mod.apply_id_map_safely(truth_b, {"S_A1", "S_A2"}, str(mp))
    assert list(rev["sample_id"]) == ["S_A1", "S_A2"]

    # 4. Source enforces loud zero-positive guard
    src = (REPO / "bin/run_pangenome_catboost_ablation.py").read_text(encoding="utf-8")
    assert "Zero truth positives matched in pangenome matrix" in src
    assert "Zero truth positives matched in linear matrix" in src
