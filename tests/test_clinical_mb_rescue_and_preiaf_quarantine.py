#!/usr/bin/env python3
"""
Regression tests for:
  1. Hybrid Clinical Mb-Scale Rescue (--clinical-mb-rescue) in train_predict_catboost.py
  2. Pre-IAF sequencing-viability (<1x) library quarantine in filter_rare_cnvs.py
     (including direct TRUTH_12 0.0x-library IAF poisoning prevention)
  3. Dual-layer viability + mega-hom-DEL firewall in quarantine_outlier_samples.py
  4. Nextflow module, config, and schema wiring parity
"""
from __future__ import annotations

import json
import pathlib
import sys

import pandas as pd
import pytest

REPO = pathlib.Path(__file__).resolve().parent.parent
BIN_DIR = REPO / "bin"
if str(BIN_DIR) not in sys.path:
    sys.path.insert(0, str(BIN_DIR))

import filter_rare_cnvs as frc
import quarantine_outlier_samples as qos
from lib.sample_burden_qc import classify_sample_burden_records


# ---------------------------------------------------------------------------
# 1. Hybrid Clinical Mb-Scale Rescue
# ---------------------------------------------------------------------------
def _import_catboost_rescue_helper():
    """Load should_rescue_large_clinical_cnv cleanly even if catboost/pysam absent."""
    src = (BIN_DIR / "train_predict_catboost.py").read_text(encoding="utf-8")
    ns: dict = {}
    start = src.index("def should_rescue_large_clinical_cnv(")
    end = src.index("\n\ndef _carrier_rescue_span_and_k(")
    exec(src[start:end], ns)
    return ns["should_rescue_large_clinical_cnv"]


def test_should_rescue_large_clinical_cnv_boundary_conditions():
    fn = _import_catboost_rescue_helper()
    # Disabled -> always False
    assert fn(5_000_000, 6, enabled=False) is False
    # Below 1 Mb -> False even with 6 callers
    assert fn(999_999, 6, enabled=True, min_bp=1_000_000, min_callers=2) is False
    # >= 1 Mb but single-caller k=1 -> False (prevents k=1 Mb artefact bursts)
    assert fn(4_500_000, 1, enabled=True, min_bp=1_000_000, min_callers=2) is False
    # Exact boundary: 1.0 Mb and k=2 -> True
    assert fn(1_000_000, 2, enabled=True, min_bp=1_000_000, min_callers=2) is True
    # Multi-Mb syndromic CNV with k=4 -> True
    assert fn(4_834_436, 4, enabled=True, min_bp=1_000_000, min_callers=2) is True
    # Bad/None inputs fail closed
    assert fn(None, 4, enabled=True) is False
    assert fn("bad", "2", enabled=True) is False


# ---------------------------------------------------------------------------
# 2. Pre-IAF Sequencing-Viability (<1x) Quarantine & IAF Poisoning Prevention
# ---------------------------------------------------------------------------
def test_pre_iaf_quarantine_prevents_zero_depth_iaf_poisoning(tmp_path):
    """
    Reproduces the exact DDD-Africa 8.78 Mb chr11 DEL poisoning scenario:
    N=355 probands: 1 real 0/1 carrier (33.8x) + 3 empty 0.0x libraries emitting
    spurious 1/1 deletions at the identical locus -> K=4/355 (1.13% > 1.0%) fails IAF.
    With pre-IAF <1x quarantine, the 3 empty libraries are removed BEFORE IAF,
    adjusting N_ref=352 and rescuing the real carrier (K=1/352 = 0.28%).
    """
    qc_tsv = tmp_path / "sample_qc_penalties.tsv"
    lines = ["SampleID\tOmega\tQualityTier\tMeanDepth\tTargetBreadth10x"]
    cohort_ids = []
    for i in range(1, 353):
        sid = f"S{i:03d}"
        cohort_ids.append(sid)
        lines.append(f"{sid}\t1.0\t1\t35.0\t0.80")
    for z in ("Z001", "Z002", "Z003"):
        cohort_ids.append(z)
        lines.append(f"{z}\t0.1\t3\t0.0\t0.0")
    qc_tsv.write_text("\n".join(lines) + "\n", encoding="utf-8")

    nv_set, all_qc, nv_rows = frc.load_nonviable_samples_from_qc(str(qc_tsv), min_viable_depth=1.0)
    assert nv_set == {"Z001", "Z002", "Z003"}
    assert len(all_qc) == 355
    assert len(nv_rows) == 3

    df = pd.DataFrame(
        [
            {"CHROM": "chr11", "POS": 24304529, "END": 33142168, "SVTYPE": "DEL", "SAMPLE": "S001", "GT": "0/1"},
            {"CHROM": "chr11", "POS": 24304529, "END": 33142168, "SVTYPE": "DEL", "SAMPLE": "Z001", "GT": "1/1"},
            {"CHROM": "chr11", "POS": 24304529, "END": 33142168, "SVTYPE": "DEL", "SAMPLE": "Z002", "GT": "1/1"},
            {"CHROM": "chr11", "POS": 24304529, "END": 33142168, "SVTYPE": "DEL", "SAMPLE": "Z003", "GT": "1/1"},
        ]
    )

    # Without pre-IAF quarantine: poisoned K=4/355 -> EXCLUDED_INTERNAL_AF
    passed_raw, excl_raw, _ = frc.filter_cohort_cnvs(
        df=df.copy(),
        total_samples=355,
        max_af=0.01,
        cohort_sample_ids=cohort_ids,
    )
    assert len(passed_raw) == 0
    assert len(excl_raw) == 4
    assert excl_raw.iloc[0]["FILTER_STATUS"] == "EXCLUDED_INTERNAL_AF"

    # With pre-IAF quarantine: Z001..Z003 removed & N_ref adjusted 355 -> 352 -> S001 RESCUED!
    passed_q, excl_q, _ = frc.filter_cohort_cnvs(
        df=df.copy(),
        total_samples=355,
        max_af=0.01,
        cohort_sample_ids=cohort_ids,
        exclude_samples=nv_set,
    )
    assert len(excl_q) == 0
    assert len(passed_q) == 1
    row = passed_q.iloc[0]
    assert row["SAMPLE"] == "S001"
    assert int(row["CTRL_CARRIER_COUNT"]) == 1
    assert int(row["CTRL_AC"]) == 1
    assert int(row["CTRL_AN"]) == 704  # 2 * 352
    assert row["FILTER_STATUS"] == "PASS_RARE"


def test_pre_iaf_quarantine_adjusts_control_baseline_denominator():
    df = pd.DataFrame(
        [
            {"CHROM": "chr2", "POS": 100000, "END": 200000, "SVTYPE": "DEL", "SAMPLE": "PROBAND_1", "GT": "0/1"},
            {"CHROM": "chr2", "POS": 100000, "END": 200000, "SVTYPE": "DEL", "SAMPLE": "CTRL_BAD", "GT": "1/1"},
        ]
    )
    ctrls = {f"CTRL_{i:03d}" for i in range(1, 100)} | {"CTRL_BAD"}
    passed, _, _ = frc.filter_cohort_cnvs(
        df=df,
        total_samples=101,
        max_af=0.01,
        control_samples=ctrls,
        exclude_samples={"CTRL_BAD"},
    )
    assert len(passed) == 1
    assert int(passed.iloc[0]["CTRL_CARRIER_COUNT"]) == 0
    assert int(passed.iloc[0]["CTRL_AN"]) == 198  # 2 * 99 viable controls


# ---------------------------------------------------------------------------
# 3. Dual-Layer Viability + Mega-Hom-DEL Quarantine vs Aneuploidy Protection
# ---------------------------------------------------------------------------
def test_dual_layer_viability_and_mega_hom_del_quarantine():
    per_sample = {
        # Normal viable sample
        "S_OK": {"total": 4, "del": 2, "dup": 2, "hom_del": 0, "mega_hom_del": 0, "mean_depth": 38.0, "chroms": {"chr1": 2, "chr2": 2}},
        # Sub-threshold 0.0x library (only 12 calls, <50 and <20 hom-DEL) -> MUST be quarantined!
        "S_ZERO_DEPTH": {"total": 12, "del": 12, "dup": 0, "hom_del": 12, "mega_hom_del": 0, "mean_depth": 0.0, "chroms": {"chr6": 12}},
        # Mega homozygous deletion (>=1 Mb 1/1) -> MUST be quarantined even if single-chrom!
        "S_MEGA_HOM": {"total": 3, "del": 3, "dup": 0, "hom_del": 1, "mega_hom_del": 1, "mean_depth": 25.0, "chroms": {"chr12": 3}},
        # True heterozygous trisomy 21 / localised aneuploidy -> MUST be PROTECTED!
        "S_TRISOMY21": {"total": 60, "del": 0, "dup": 60, "hom_del": 0, "mega_hom_del": 0, "mean_depth": 40.0, "chroms": {"chr21": 55, "chr1": 5}},
        # Viable clinical proband below burden ceiling (31 het DELs, 0 DUPs, 0 hom-DELs, 38.4x) -> MUST PASS!
        "S_VIABLE_HET_DELS": {"total": 31, "del": 31, "dup": 0, "hom_del": 0, "mega_hom_del": 0, "mean_depth": 38.42, "chroms": {f"chr{i}": 2 for i in range(1, 14)}},
    }
    audit = classify_sample_burden_records(
        per_sample=per_sample,
        caller_floor=50,
        outlier_cutoff=50.0,
        hom_del_cutoff=20,
        del_dup_ratio_cutoff=5.0,
        aneuploidy_chrom_frac=0.70,
        min_viable_depth=1.0,
        mega_hom_del_bp=1_000_000,
    )
    by_id = {r["sample_id"]: r for r in audit["per_sample"]}
    assert by_id["S_OK"]["status"] == "PASS"
    assert by_id["S_VIABLE_HET_DELS"]["status"] == "PASS"
    assert by_id["S_ZERO_DEPTH"]["status"] == "POOR_QUALITY_LIBRARY_NOISE"
    assert "NON_VIABLE_DEPTH" in by_id["S_ZERO_DEPTH"]["reasons"]
    assert by_id["S_MEGA_HOM"]["status"] == "POOR_QUALITY_LIBRARY_NOISE"
    assert "MEGA_HOM_DEL" in by_id["S_MEGA_HOM"]["reasons"]
    assert by_id["S_TRISOMY21"]["status"] == "SUSPECTED_ANEUPLOIDY_OR_LOCALISED"
    assert audit["nonviable_depth_count"] == 1
    assert audit["mega_hom_del_count"] == 1


# ---------------------------------------------------------------------------
# 4. Nextflow Config, Schema, and Module Wiring Parity
# ---------------------------------------------------------------------------
def test_nextflow_config_schema_and_modules_wire_new_hardening_params():
    cfg_txt = (REPO / "nextflow.config").read_text(encoding="utf-8")
    schema = json.loads((REPO / "nextflow_schema.json").read_text(encoding="utf-8"))
    all_schema_props = {}
    for g in schema.get("definitions", {}).values():
        all_schema_props.update(g.get("properties", {}))
    all_schema_props.update(schema.get("properties", {}))

    expected_params = [
        "catboost_clinical_mb_rescue",
        "catboost_clinical_mb_rescue_min_bp",
        "catboost_clinical_mb_rescue_min_callers",
        "quarantine_nonviable_pre_iaf",
        "quarantine_min_viable_depth",
        "quarantine_mega_hom_del_bp",
    ]
    for p in expected_params:
        assert p in cfg_txt, f"Missing {p} in nextflow.config"
        assert p in all_schema_props, f"Missing {p} in nextflow_schema.json"

    pred_nf = (REPO / "modules/ml/modules-predict.nf").read_text(encoding="utf-8")
    assert "--clinical-mb-rescue" in pred_nf

    af_nf = (REPO / "modules/filters/allele-frequency-filters.nf").read_text(encoding="utf-8")
    assert "--quarantine-nonviable-pre-iaf" in af_nf
    assert "--sample-qc-penalties" in af_nf

    sq_nf = (REPO / "modules/filters/sample-quarantine.nf").read_text(encoding="utf-8")
    assert "--mega-hom-del-bp" in sq_nf
    assert "--sample-qc-penalties" in sq_nf
