#!/usr/bin/env python3
"""
Unit & end-to-end invariant regression tests for:
  1. evaluate_analytical_validity_stages_by_combo.py (Stage-by-stage x 192-combo empirical engine)
  2. Stage-pure monotonicity (no Stage 2 / Stage 4 cross-stage mixing in evaluate_all_suites_combinations_stratified.py)
  3. Nextflow wiring of EVALUATE_ANALYTICAL_VALIDITY_COMBOS in main.nf & performance-metric-evaluation.nf
"""

import importlib.util
from pathlib import Path
import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
BIN_DIR = REPO_ROOT / "bin"


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


stage_mod = _load(
    "evaluate_analytical_validity_stages_by_combo",
    BIN_DIR / "evaluate_analytical_validity_stages_by_combo.py",
)
eval_suites_mod = _load(
    "evaluate_all_suites_combinations_stratified",
    BIN_DIR / "evaluate_all_suites_combinations_stratified.py",
)


def _write_synthetic_suite(tmp_path: Path, drop_stage4_tp: bool = False, wipe_stage6_tools: bool = False):
    """
    Build a miniature, 100% deterministic multi-stage suite with 2 samples (S1, S2),
    10 capture probes on chr1, and 2 ground-truth CNVs:
      - S1 DEL chr1:1000-3000 (probes 0,1) -> called by 3 callers (CANOES, CNVkit, GATK-gCNV)
      - S2 DUP chr1:5000-7000 (probes 4,5) -> called by 1 caller (ExomeDepth) after quality filtering
      - S1 FP DEL chr1:8000-9000 (probe 7) -> called by CLAMMS raw, filtered out at Stage 2
      - S2 FP DEL chr1:9000-10000 (probe 8) -> survives Stage 2/4/5/6 (1 caller: XHMM), rejected by Stage 7 CatBoost
    """
    probes_bed = tmp_path / "probes.bed"
    probes_lines = [f"chr1\t{i * 1000}\t{i * 1000 + 500}\n" for i in range(10)]
    probes_bed.write_text("".join(probes_lines), encoding="utf-8")

    truth_bed = tmp_path / "truth.bed"
    truth_bed.write_text(
        "chr1\t1000\t2500\tDEL\tS1\n"
        "chr1\t5000\t6500\tDUP\tS2\n",
        encoding="utf-8",
    )

    rdir = tmp_path / "suite_out"
    comp = rdir / "evaluate-results" / "comparative"
    comp.mkdir(parents=True)

    # Stage 1 Raw BEDs (per caller)
    (comp / "1_raw_CANOES_raw_Control_QC_TRUVARI_callset.bed").write_text("chr1\t1000\t2500\tDEL\tS1\n", encoding="utf-8")
    (comp / "1_raw_CNVKIT_raw_Control_QC_TRUVARI_callset.bed").write_text("chr1\t1000\t2500\tDEL\tS1\n", encoding="utf-8")
    (comp / "1_raw_GCNV_raw_Control_QC_TRUVARI_callset.bed").write_text("chr1\t1000\t2500\tDEL\tS1\n", encoding="utf-8")
    (comp / "1_raw_EXOMEDEPTH_raw_Control_QC_TRUVARI_callset.bed").write_text("chr1\t5000\t6500\tDUP\tS2\n", encoding="utf-8")
    (comp / "1_raw_CLAMMS_raw_Control_QC_TRUVARI_callset.bed").write_text("chr1\t8000\t8500\tDEL\tS1\n", encoding="utf-8")
    (comp / "1_raw_XHMM_raw_Control_QC_TRUVARI_callset.bed").write_text("chr1\t9000\t9500\tDEL\tS2\n", encoding="utf-8")

    # Stage 2 Quality Filtered BEDs (CLAMMS FP removed; all other calls survive)
    (comp / "2_quality_filtered_CANOES_filtered_Control_QC_TRUVARI_callset.bed").write_text("chr1\t1000\t2500\tDEL\tS1\n", encoding="utf-8")
    (comp / "2_quality_filtered_CNVKIT_filtered_Control_QC_TRUVARI_callset.bed").write_text("chr1\t1000\t2500\tDEL\tS1\n", encoding="utf-8")
    (comp / "2_quality_filtered_GCNV_filtered_Control_QC_TRUVARI_callset.bed").write_text("chr1\t1000\t2500\tDEL\tS1\n", encoding="utf-8")
    (comp / "2_quality_filtered_EXOMEDEPTH_filtered_Control_QC_TRUVARI_callset.bed").write_text("chr1\t5000\t6500\tDUP\tS2\n", encoding="utf-8")
    (comp / "2_quality_filtered_CLAMMS_filtered_Control_QC_TRUVARI_callset.bed").write_text("", encoding="utf-8")
    (comp / "2_quality_filtered_XHMM_filtered_Control_QC_TRUVARI_callset.bed").write_text("chr1\t9000\t9500\tDEL\tS2\n", encoding="utf-8")

    # Stage 3 Normalised BEDs (strict zero-attrition parity with Stage 2)
    for c in ("CANOES", "CNVKIT", "GCNV", "EXOMEDEPTH", "CLAMMS", "XHMM"):
        src = comp / f"2_quality_filtered_{c}_filtered_Control_QC_TRUVARI_callset.bed"
        dst = comp / f"3_normalised_{c}_Control_QC_TRUVARI_callset.bed"
        dst.write_text(src.read_text(encoding="utf-8"), encoding="utf-8")

    vcf_hdr_single = (
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">\n'
        '##INFO=<ID=TOOLS,Number=.,Type=String,Description="Supporting tools">\n'
        '##INFO=<ID=NUM_TOOLS,Number=1,Type=Integer,Description="Num tools">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
        '##FORMAT=<ID=TOOLS,Number=.,Type=String,Description="Tools">\n'
    )

    # Stage 4 Intra-Sample Merged VCFs (out_TRUVARI/<sample>/*.intra-sample-merged.*.vcf.gz)
    # S1: 3 caller calls collapse into 1 physical record with TOOLS=CANOES,CNVKIT,GATK_GCNV!
    # S2: 1 TP (EXOMEDEPTH) + 1 FP (XHMM)
    s1_s4_dir = rdir / "out_TRUVARI" / "S1"
    s2_s4_dir = rdir / "out_TRUVARI" / "S2"
    s1_s4_dir.mkdir(parents=True)
    s2_s4_dir.mkdir(parents=True)

    s1_s4_body = (
        "" if drop_stage4_tp else
        "chr1\t1001\t.\tN\t<DEL>\t300\tPASS\tEND=2500;SVTYPE=DEL;TOOLS=CANOES,CNVKIT,GATK_GCNV;NUM_TOOLS=3\tGT:TOOLS\t0/1:CANOES,CNVKIT,GATK_GCNV\n"
    )
    s2_s4_body = (
        "chr1\t5001\t.\tN\t<DUP>\t250\tPASS\tEND=6500;SVTYPE=DUP;TOOLS=EXOMEDEPTH;NUM_TOOLS=1\tGT:TOOLS\t0/1:EXOMEDEPTH\n"
        "chr1\t9001\t.\tN\t<DEL>\t120\tPASS\tEND=9500;SVTYPE=DEL;TOOLS=XHMM;NUM_TOOLS=1\tGT:TOOLS\t0/1:XHMM\n"
    )

    import gzip
    with gzip.open(s1_s4_dir / "S1.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz", "wt") as fh:
        fh.write(vcf_hdr_single + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" + s1_s4_body)
    with gzip.open(s2_s4_dir / "S2.intra-sample-merged.quality-normalised.quality-filtered.raw.cnv.vcf.gz", "wt") as fh:
        fh.write(vcf_hdr_single + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\n" + s2_s4_body)

    # Stage 5 Refined VCFs (strict zero-attrition parity with Stage 4)
    ref_dir = rdir / "consensus_refined"
    ref_dir.mkdir(parents=True)
    with gzip.open(ref_dir / "S1.breakpoint-refined.intra-sample-merged.vcf.gz", "wt") as fh:
        fh.write(vcf_hdr_single + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" + s1_s4_body)
    with gzip.open(ref_dir / "S2.breakpoint-refined.intra-sample-merged.vcf.gz", "wt") as fh:
        fh.write(vcf_hdr_single + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\n" + s2_s4_body)

    # Stage 6 Inter-Sample Cohort Merged VCF
    coh_dir = rdir / "consensus_cohort"
    coh_dir.mkdir(parents=True)
    vcf_hdr_coh = (
        vcf_hdr_single
        + '##FORMAT=<ID=S_POS,Number=1,Type=Integer,Description="Sample start">\n'
        + '##FORMAT=<ID=S_END,Number=1,Type=Integer,Description="Sample end">\n'
        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
    )
    t_s1 = "UNKNOWN" if wipe_stage6_tools else "CANOES,CNVKIT,GATK_GCNV"
    t_s2_tp = "UNKNOWN" if wipe_stage6_tools else "EXOMEDEPTH"
    t_s2_fp = "UNKNOWN" if wipe_stage6_tools else "XHMM"
    coh_lines = []
    if not drop_stage4_tp:
        coh_lines.append(
            f"chr1\t1001\t.\tN\t<DEL>\t300\tPASS\tEND=2500;SVTYPE=DEL;TOOLS={t_s1}\tGT:TOOLS:S_POS:S_END\t0/1:{t_s1}:1001:2500\t0/0:.:.:.\n"
        )
    coh_lines.append(
        f"chr1\t5001\t.\tN\t<DUP>\t250\tPASS\tEND=6500;SVTYPE=DUP;TOOLS={t_s2_tp}\tGT:TOOLS:S_POS:S_END\t0/0:.:.:.\t0/1:{t_s2_tp}:5001:6500\n"
    )
    coh_lines.append(
        f"chr1\t9001\t.\tN\t<DEL>\t120\tPASS\tEND=9500;SVTYPE=DEL;TOOLS={t_s2_fp}\tGT:TOOLS:S_POS:S_END\t0/0:.:.:.\t0/1:{t_s2_fp}:9001:9500\n"
    )
    with gzip.open(coh_dir / "cohort.inter-sample-merged.breakpoint-refined.vcf.gz", "wt") as fh:
        fh.write(vcf_hdr_coh + "".join(coh_lines))

    # Stage 7 CatBoost In Silico Validated VCF (rejects S2 XHMM FP, retains both TPs!)
    cb_dir = rdir / "catboost_prediction" / "predicted_vcfs"
    cb_dir.mkdir(parents=True)
    with gzip.open(cb_dir / "cohort.catboost-validated.inter-sample-merged.vcf.gz", "wt") as fh:
        fh.write(vcf_hdr_coh + "".join(coh_lines[:-1]))

    return rdir, truth_bed, probes_bed


class TestAnalyticalValidityStageCombos:
    def test_compliant_7stage_192combo_invariants_pass_with_zero_fabrication(self, tmp_path):
        rdir, truth_bed, probes_bed = _write_synthetic_suite(tmp_path)
        out_tsv = tmp_path / "combos.tsv"
        out_md = tmp_path / "invariants.md"
        out_json = tmp_path / "invariants.json"

        df, checks = stage_mod.run_stage_by_combo_evaluation(
            results_dir=str(rdir),
            truth_bed=str(truth_bed),
            probes_bed=str(probes_bed),
            output_tsv=str(out_tsv),
            output_invariant_md=str(out_md),
            output_invariant_json=str(out_json),
            strict_invariants=True,
        )

        # Every invariant must PASS on a compliant suite
        by_id = {c["check_id"]: c for c in checks}
        assert by_id["INV-1_NORMALISATION_ZERO_ATTRITION"]["status"] == "PASS"
        assert by_id["INV-2_STAGE4_MERGE_K1_CONSERVATION"]["status"] == "PASS"
        assert by_id["INV-3_CONSENSUS_K_MONOTONICITY"]["status"] == "PASS"
        assert by_id["INV-4_REFINEMENT_ZERO_ATTRITION"]["status"] == "PASS"
        assert by_id["INV-5_COHORT_MERGE_CARRIER_CONSERVATION"]["status"] == "PASS"

        # Verify exact Stage 4 physical VCF consensus behavior for All-6:
        # k>=1: 3 calls (2 TP: S1 3-caller DEL + S2 1-caller DUP; 1 FP: S2 XHMM), 4 TP probes, 2/2 truth vars
        # k>=2: 1 call (S1 3-caller DEL only), 2 TP probes, 1/2 truth vars, 0 FP
        # k>=3: 1 call (S1 3-caller DEL only), 2 TP probes, 1/2 truth vars, 0 FP
        # k>=4: 0 calls, 0 TP probes, 0/2 truth vars
        all6_str = ",".join(stage_mod.CANONICAL_CALLERS)
        s4_all6 = df[
            (df["Stage"] == "4_merged_intrasample")
            & (df["Callers"] == all6_str)
            & (df["CNV_Type"] == "Total CNVs")
            & (df["Size_Stratum"] == "Total CNVs")
        ].set_index("Min_K")

        assert int(s4_all6.loc[1, "Total_Called_Variants"]) == 3
        assert int(s4_all6.loc[1, "Detected_Truth_Variants"]) == 2
        assert int(s4_all6.loc[1, "TP_Probes"]) == 4
        assert int(s4_all6.loc[1, "FP_Probes"]) == 1

        assert int(s4_all6.loc[2, "Total_Called_Variants"]) == 1
        assert int(s4_all6.loc[2, "Detected_Truth_Variants"]) == 1
        assert int(s4_all6.loc[2, "TP_Probes"]) == 2
        assert int(s4_all6.loc[2, "FP_Probes"]) == 0

        assert int(s4_all6.loc[3, "Total_Called_Variants"]) == 1
        assert int(s4_all6.loc[4, "Total_Called_Variants"]) == 0
        assert int(s4_all6.loc[6, "Total_Called_Variants"]) == 0

        # Verify Stage 7 CatBoost removed the 1 FP while preserving both TPs (Precision=1.0, Recall=1.0)
        s7_k1 = df[
            (df["Stage"] == "7_insilico_validated")
            & (df["Callers"] == all6_str)
            & (df["Min_K"] == 1)
            & (df["CNV_Type"] == "Total CNVs")
            & (df["Size_Stratum"] == "Total CNVs")
        ].iloc[0]
        assert int(s7_k1["Total_Called_Variants"]) == 2
        assert int(s7_k1["Detected_Truth_Variants"]) == 2
        assert int(s7_k1["FP_Probes"]) == 0
        assert float(s7_k1["Precision_Probes"]) == pytest.approx(1.0)
        assert float(s7_k1["Recall_Probes"]) == pytest.approx(1.0)

        assert out_tsv.exists() and out_md.exists() and out_json.exists()

    def test_detects_tp_loss_at_stage4_k1_merging(self, tmp_path):
        rdir, truth_bed, probes_bed = _write_synthetic_suite(tmp_path, drop_stage4_tp=True)
        _, checks = stage_mod.run_stage_by_combo_evaluation(
            results_dir=str(rdir),
            truth_bed=str(truth_bed),
            probes_bed=str(probes_bed),
            strict_invariants=False,
        )
        by_id = {c["check_id"]: c for c in checks}
        assert by_id["INV-2_STAGE4_MERGE_K1_CONSERVATION"]["status"] == "FAIL"

    def test_detects_stage6_metadata_wipe(self, tmp_path):
        rdir, truth_bed, probes_bed = _write_synthetic_suite(tmp_path, wipe_stage6_tools=True)
        _, checks = stage_mod.run_stage_by_combo_evaluation(
            results_dir=str(rdir),
            truth_bed=str(truth_bed),
            probes_bed=str(probes_bed),
            strict_invariants=False,
        )
        by_id = {c["check_id"]: c for c in checks}
        assert by_id["INV-5_COHORT_MERGE_CARRIER_CONSERVATION"]["status"] == "FAIL"

    def test_no_stage2_stage4_cross_mixing_in_suite_evaluator_and_nextflow_wired(self):
        src = (BIN_DIR / "evaluate_all_suites_combinations_stratified.py").read_text(encoding="utf-8")
        assert "stage4_merged_p" in src
        # Must NOT reset acc_p[(full_union_key, 1, ...)] while leaving k=2..6 on Stage 2
        assert "acc_p[(full_union_key, 1, t, sz)] = [0, 0, 0, 0]" not in src

        main_nf = (REPO_ROOT / "main.nf").read_text(encoding="utf-8") + "\n" + (REPO_ROOT / "subworkflows" / "phase5_evaluation.nf").read_text(encoding="utf-8")
        perf_nf = (REPO_ROOT / "modules" / "evaluation" / "performance-metric-evaluation.nf").read_text(encoding="utf-8")
        assert "EVALUATE_ANALYTICAL_VALIDITY_COMBOS" in main_nf
        assert "process EVALUATE_ANALYTICAL_VALIDITY_COMBOS" in perf_nf
        assert "evaluate_analytical_validity_stages_by_combo.py" in perf_nf
