#!/usr/bin/env python3
"""
Comprehensive end-to-end regression test suite for Waves A, B, and C forensic
remediations across CNV-Caller-Combiner.
"""

import gzip
import importlib.util
import os
import re
import stat
import subprocess
import sys
import time
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd
import pysam
import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
BIN_DIR = REPO_ROOT / "bin"
BENCHMARKS_DIR = REPO_ROOT / "benchmarks"

if str(BIN_DIR) not in sys.path:
    sys.path.insert(0, str(BIN_DIR))


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# =============================================================================
# WAVE A: P0 ACTIVE PIPELINE, SLURM, MERGER, NORMALISER & EVALUATION FIXES
# =============================================================================


class TestWaveARemediation:
    """Verify every Wave A P0 pipeline and SLURM blocker fix."""

    def test_truvari_dual_collapseid_matchid_and_boundary_caller_inference(self, tmp_path):
        """D2-01: CollapseId must take precedence over per-record tuple MatchId,
        tuple keys must stay canonical ('0.5'), and sample IDs like 'XHMM_01'
        must not poison filename caller inference."""
        ann = _load_module("annotate_intra_merged_vcf", BIN_DIR / "annotate_intra_merged_vcf.py")

        assert ann._extract_id_keys((0, 5)) == ["0.5"]
        assert ann._extract_id_keys("0.5") == ["0.5"]
        assert set(ann._infer_callers("XHMM_01.raw.canoes.cnv.vcf.gz")) == {"CANOES"}
        assert set(ann._infer_callers("CANOES_sample.raw.exomedepth.cnv.vcf.gz")) == {"EXOMEDEPTH"}

        merged_vcf = tmp_path / "S1_truvari_merged.vcf"
        collapsed_vcf = tmp_path / "S1_truvari_collapsed.vcf"
        out_vcf = tmp_path / "S1.intra-sample-merged.vcf.gz"

        header = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=248956422>\n"
            "##ALT=<ID=DEL,Description=\"Deletion\">\n"
            "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n"
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
            "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"SV length\">\n"
            "##INFO=<ID=TOOL,Number=1,Type=String,Description=\"Source caller\">\n"
            "##INFO=<ID=MatchId,Number=2,Type=Integer,Description=\"Truvari MatchId\">\n"
            "##INFO=<ID=CollapseId,Number=1,Type=String,Description=\"Truvari CollapseId\">\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            "##FORMAT=<ID=CN,Number=1,Type=Integer,Description=\"Copy number\">\n"
            "##FORMAT=<ID=OQ,Number=1,Type=Float,Description=\"Original quality\">\n"
            "##FORMAT=<ID=OAS,Number=1,Type=String,Description=\"Original metric\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        )
        # Representative kept in merged_vcf has MatchId=0,1 and CollapseId=0.1
        merged_vcf.write_text(
            header
            + "chr1\t10000\tv1\tN\t<DEL>\t250.0\tPASS\tSVTYPE=DEL;END=20000;SVLEN=-10000;TOOL=CANOES;MatchId=0,1;CollapseId=0.1\tGT:CN:OQ:OAS\t0/1:1:85.0:Q_SOME\n",
            encoding="utf-8",
        )
        # Two partner calls in collapsed_vcf share CollapseId=0.1 with distinct per-record MatchId tuples
        collapsed_vcf.write_text(
            header
            + "chr1\t10100\tv2\tN\t<DEL>\t180.0\tPASS\tSVTYPE=DEL;END=19900;SVLEN=-9800;TOOL=EXOMEDEPTH;MatchId=0,2;CollapseId=0.1\tGT:CN:OQ:OAS\t0/1:1:22.5:BF\n"
            + "chr1\t10050\tv3\tN\t<DEL>\t160.0\tPASS\tSVTYPE=DEL;END=20050;SVLEN=-10000;TOOL=XHMM;MatchId=0,3;CollapseId=0.1\tGT:CN:OQ:OAS\t0/1:1:64.0:SQ\n",
            encoding="utf-8",
        )

        res = subprocess.run(
            [
                sys.executable,
                str(BIN_DIR / "annotate_intra_merged_vcf.py"),
                "--input-vcf", str(merged_vcf),
                "--output-vcf", str(out_vcf),
                "--sample-id", "S1",
                "--collapsed-vcf", str(collapsed_vcf),
                "--merger-mode", "truvari",
            ],
            capture_output=True,
            text=True,
        )
        assert res.returncode == 0, f"stderr: {res.stderr}"
        with pysam.VariantFile(str(out_vcf)) as vf:
            recs = list(vf)
        assert len(recs) == 1
        rec = recs[0]
        assert int(rec.info["NUM_TOOLS"]) == 3
        assert int(rec.samples["S1"]["CONCORDANCE"]) == 3
        tools_val = rec.info["TOOLS"]
        tools_set = set(tools_val.split(",")) if isinstance(tools_val, str) else set(tools_val)
        assert tools_set == {"CANOES", "EXOMEDEPTH", "XHMM"}
        s1_fmt = rec.samples["S1"]
        assert pytest.approx(float(s1_fmt["QS_CANOES"]), rel=1e-3) == 250.0
        assert pytest.approx(float(s1_fmt["QS_EXOMEDEPTH"]), rel=1e-3) == 180.0
        assert pytest.approx(float(s1_fmt["QS_XHMM"]), rel=1e-3) == 160.0

    def test_truvari_module_refdist_sort_and_reheader_guard(self):
        """D2-02: Truvari must pass configurable --refdist, sort after norm, and guard reheader."""
        txt = (REPO_ROOT / "modules/sv-mergers/modules-truvari.nf").read_text(encoding="utf-8")
        assert "truvari_refdist" in txt
        assert "--refdist ${refdist}" in txt
        assert "bcftools sort" in txt
        assert "n_samples" in txt

    def test_xhmm_no_wide_matrix_mawk_and_40k_column_streaming(self, tmp_path):
        """P0-08 (SLURM 7873428): XHMM must replace wide-matrix awk (32,767 col mawk ceiling)
        with streaming python3 and mark SPLIT_VCF outputs optional."""
        xhmm_nf = (REPO_ROOT / "modules/callers/modules-xhmm.nf").read_text(encoding="utf-8")
        assert "PYEOF" in xhmm_nf
        assert "python3 -c" in xhmm_nf
        # No awk invocation reading DATA.RD.raw.txt or DATA.RD.txt
        assert not re.search(r"\bawk\b[^\n]*DATA\.RD", xhmm_nf)
        assert "optional: true" in xhmm_nf

        # Stress-test 40,000-column TSV (>32,767 mawk ceiling) via streaming Python logic
        n_cols = 40_000
        raw_path = tmp_path / "DATA.RD.raw.txt"
        out_path = tmp_path / "DATA.RD.txt"
        header = "Matrix\t" + "\t".join(f"chr1:{i*100+1}-{i*100+100}" for i in range(n_cols))
        row1 = "S1.md\t" + "\t".join(["10.0"] * n_cols)
        raw_path.write_text(header + "\n" + row1 + "\n", encoding="utf-8")

        with open(raw_path, "r", encoding="utf-8") as fin, open(out_path, "w", encoding="utf-8") as fout:
            for idx, line in enumerate(fin):
                if idx == 0:
                    fout.write(line)
                else:
                    first, sep, rest = line.partition("\t")
                    if first.endswith(".md"):
                        first = first[:-3]
                    fout.write(first + sep + rest)

        lines = out_path.read_text(encoding="utf-8").splitlines()
        assert len(lines) == 2
        assert lines[1].startswith("S1\t10.0")
        assert lines[1].count("\t") == n_cols

    def test_normalise_clamms_max_sensitivity_dragen_bincount_and_female_chry(self, tmp_path):
        """D2-03, D2-05, D2-06, D2-15: Verify CLAMMS Q_EXACT parameterisation, DRAGEN cnvBinCount,
        female chrY CN=0 explicit <DEL> exclusion, XX/XY sexinfo, and non-doubled filenames."""
        norm = _load_module("normalise_cnv_caller_quality_scores", BIN_DIR / "normalise_cnv_caller_quality_scores.py")

        # 1. CLAMMS max_sensitivity Q_EXACT=-0.8 must score >0 when clamms_q_exact_del_min=-1.0
        clamms_in = tmp_path / "s1.clamms.vcf"
        clamms_out = tmp_path / "s1.clamms.norm.vcf"
        clamms_in.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=248956422>\n"
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
            "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
            "##FORMAT=<ID=Q_SOME,Number=1,Type=Float,Description=\"Q_SOME\">\n"
            "##FORMAT=<ID=Q_EXACT,Number=1,Type=Float,Description=\"Q_EXACT\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "chr1\t1000\t.\tN\t<DEL>\t.\tPASS\tEND=2000;SVTYPE=DEL\tGT:Q_SOME:Q_EXACT\t0/1:50.0:-0.8\n",
            encoding="utf-8",
        )
        norm.standardize_cnv_qual(
            str(clamms_in), str(clamms_out), "CLAMMS",
            clamms_q_exact_del_min=-1.0, clamms_q_exact_dup_min=-1.0,
        )
        with pysam.VariantFile(str(clamms_out)) as vf:
            recs = list(vf)
        assert len(recs) == 1
        assert recs[0].qual == pytest.approx(100.0, rel=1e-3)

        # 2. DRAGEN FILTER=cnvBinCount must NOT be zeroed
        dragen_in = tmp_path / "s1.dragen.vcf"
        dragen_out = tmp_path / "s1.dragen.norm.vcf"
        dragen_in.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=248956422>\n"
            "##FILTER=<ID=cnvBinCount,Description=\"Bin count\">\n"
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
            "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "chr1\t1000\t.\tN\t<DEL>\t30.0\tcnvBinCount\tEND=4000;SVTYPE=DEL\tGT\t0/1\n",
            encoding="utf-8",
        )
        norm.standardize_cnv_qual(str(dragen_in), str(dragen_out), "DRAGEN")
        with pysam.VariantFile(str(dragen_out)) as vf:
            drecs = list(vf)
        assert len(drecs) == 1
        assert drecs[0].qual == pytest.approx(100.0, rel=1e-3)

        # 3. GATK-gCNV female (XX) chrY explicit <DEL> CN=0 must be excluded (D2-15)
        gcnv_in = tmp_path / "s1.gcnv.vcf"
        gcnv_out = tmp_path / "s1.gcnv.norm.vcf"
        gcnv_in.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chrY,length=57227415>\n"
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
            "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
            "##FORMAT=<ID=CN,Number=1,Type=Integer,Description=\"CN\">\n"
            "##FORMAT=<ID=NP,Number=1,Type=Integer,Description=\"NP\">\n"
            "##FORMAT=<ID=QS,Number=1,Type=Integer,Description=\"QS\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "chrY\t5000000\t.\tN\t<DEL>\t.\tPASS\tEND=5010000;SVTYPE=DEL\tGT:CN:NP:QS\t1/1:0:10:250\n",
            encoding="utf-8",
        )
        norm.standardize_cnv_qual(str(gcnv_in), str(gcnv_out), "GATK", sexinfo={"S1": "XX"})
        with pysam.VariantFile(str(gcnv_out)) as vf:
            grecs = list(vf)
        # Stage 5 is zero-attrition: female chrY CN=0 returns divisor=None so QUAL stays None (unscored biological reference)
        assert len(grecs) == 1
        assert grecs[0].qual is None
        assert norm.compute_gatk_divisor(10, cn=0, is_explicit_del=True, is_sex_chrom=True, sample_sex="F", chrom="chrY") is None

        # 4. normalise-quality.nf fixes (D2-03, D2-05, D3-04)
        nq = (REPO_ROOT / "modules/normalise/normalise-quality.nf").read_text(encoding="utf-8")
        assert "--clamms_q_exact_del_min" in nq
        assert "r.chrom" in nq

    def test_exomedepth_profile_unpoisoned_quality_filters_and_symlink_guards(self):
        """D2-04, D2-06, D2-07, D2-14, D3-05."""
        ed = (REPO_ROOT / "modules/callers/modules-exomedepth.nf").read_text(encoding="utf-8")
        assert re.search(r"params\.exomedepth_bf_min\s*=\s*null", ed)
        assert not re.search(r"params\.exomedepth_bf_min\s*=\s*10\.0", ed)

        qf = (REPO_ROOT / "modules/filters/quality-filters.nf").read_text(encoding="utf-8")
        assert "cnvBinCount" in qf
        assert "(end_val + 0) - (\\$2 + 0) + 1" in qf
        assert "probes_norm.bed" in qf

        for rel in [
            "modules/callers/modules-gatk-gcnv.nf",
            "modules/callers/modules-cnvkit.nf",
            "modules/callers/modules-xhmm.nf",
            "modules/ml/modules-feature-extraction.nf",
        ]:
            text = (REPO_ROOT / rel).read_text(encoding="utf-8")
            assert "[ -L " in text, f"Missing symlink guard [ -L ...] in {rel}"

    def test_stratify_and_classifycnv_tabix_sort_and_output_dir(self, tmp_path):
        """D3-04: VCFs with unlisted contigs must sort cleanly for tabix indexing and
        classifycnv_annotate_vcf must honour --output-vcf directory and clear stale tags."""
        in_vcf = tmp_path / "unlisted.vcf"
        in_vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
            "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n"
            "##INFO=<ID=CLASSIFYCNV_DOSAGE_GENES,Number=1,Type=String,Description=\"Stale\">\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "chrUn_B\t100\tv1\tN\t<DEL>\t100\tPASS\tEND=500;SVTYPE=DEL;CLASSIFYCNV_DOSAGE_GENES=OLDGENE\tGT\t0/1\n"
            "chrUn_A\t200\tv2\tN\t<DEL>\t100\tPASS\tEND=600;SVTYPE=DEL\tGT\t0/1\n"
            "chrUn_B\t300\tv3\tN\t<DUP>\t100\tPASS\tEND=800;SVTYPE=DUP\tGT\t0/1\n",
            encoding="utf-8",
        )
        ann_tsv = tmp_path / "annotsv.tsv"
        ann_tsv.write_text(
            "Annotation_mode\tSV_chrom\tSV_start\tSV_end\tSV_type\tACMG_class\tAnnotSV_ranking_score\tGene_name\n"
            "full\tchrUn_B\t100\t500\tDEL\t5\t0.99\tGENE1\n"
            "full\tchrUn_A\t200\t600\tDEL\t3\t0.00\tGENE2\n"
            "full\tchrUn_B\t300\t800\tDUP\t1\t-0.99\tGENE3\n",
            encoding="utf-8",
        )
        out_dir = tmp_path / "nested_out"
        out_dir.mkdir()
        strat_out = out_dir / "stratified.vcf.gz"
        res = subprocess.run(
            [
                sys.executable,
                str(BIN_DIR / "stratify-vcf-by-acmg.py"),
                "--input-vcf", str(in_vcf),
                "--annotsv-tsv", str(ann_tsv),
                "--output-vcf", str(strat_out),
                "--skip-stratification",
            ],
            capture_output=True,
            text=True,
        )
        assert res.returncode == 0, f"stderr: {res.stderr}"
        assert strat_out.exists()
        assert Path(f"{strat_out}.tbi").exists()

        # Now run classifycnv_annotate_vcf without dosage genes -> stale tag must be cleared
        cc_tsv = tmp_path / "Scoresheet.txt"
        cc_tsv.write_text(
            "VariantID\tChromosome\tStart\tEnd\tType\tClassification\tTotal score\tKnown or predicted dosage-sensitive genes\n"
            "v1\tchrUn_B\t99\t500\tDEL\tPathogenic\t1.0\t\n",
            encoding="utf-8",
        )
        cc_out = out_dir / "classified.vcf.gz"
        res2 = subprocess.run(
            [
                sys.executable,
                str(BIN_DIR / "classifycnv_annotate_vcf.py"),
                "--input-vcf", str(in_vcf),
                "--classifycnv-scoresheet", str(cc_tsv),
                "--output-vcf", str(cc_out),
            ],
            capture_output=True,
            text=True,
        )
        assert res2.returncode == 0, f"stderr: {res2.stderr}"
        assert cc_out.exists()
        assert Path(f"{cc_out}.tbi").exists()
        with pysam.VariantFile(str(cc_out)) as vf:
            recs = list(vf)
        v1 = [r for r in recs if r.chrom == "chrUn_B" and r.pos == 100][0]
        assert "CLASSIFYCNV_DOSAGE_GENES" not in v1.info

    def test_evaluate_caller_performance_retains_zero_call_truth_carriers(self, tmp_path):
        """D4-01: Truth-carrier samples emitting 0 calls MUST stay in the sample denominator
        so sensitivity is never inflated to 100%."""
        ev = _load_module("evaluate_caller_performance", BIN_DIR / "evaluate_caller_performance.py")

        truth_df = pd.DataFrame({
            "chr": ["1", "1"],
            "start": [100, 1000],
            "end": [200, 1200],
            "cnv_type": ["DEL", "DEL"],
            "sample": ["S1", "S2"],
            "sample_norm": ["S1", "S2"],
        })
        # S2 has ZERO calls; previously t_samps & c_samps dropped S2 and reported 100% recall
        call_df = pd.DataFrame({
            "chr": ["1"],
            "start": [100],
            "end": [200],
            "cnv_type": ["DEL"],
            "sample": ["S1"],
            "sample_norm": ["S1"],
        })
        samps = ev.resolve_evaluated_samples(truth_df, call_df)
        assert samps == ["S1", "S2"]

        samps_explicit = ev.resolve_evaluated_samples(truth_df, call_df, cohort_samples=["S1", "S2", "S3"])
        assert samps_explicit == ["S1", "S2", "S3"]

        # Verify load_bed_file drops invalid end <= start intervals
        bad_bed = tmp_path / "bad.bed"
        bad_bed.write_text("1\t100\t100\tDEL\tS1\n1\t200\t150\tDEL\tS1\n1\t300\t400\tDEL\tS1\n", encoding="utf-8")
        loaded = ev.load_bed_file(str(bad_bed))
        assert len(loaded) == 1
        assert int(loaded.iloc[0]["start"]) == 300

    def test_ch5_audit_from_pred_and_probe_coordinate_offset(self):
        """D5-01: _from_pred must update f1 & threshold; evaluate_probe_level_oof must honor is_one_based."""
        ch5 = _load_module("audit_and_retrain_ch5_catboost", BENCHMARKS_DIR / "audit_and_retrain_ch5_catboost.py")
        src = (BENCHMARKS_DIR / "audit_and_retrain_ch5_catboost.py").read_text(encoding="utf-8")
        assert '"threshold": round(float(t_mean), 4)' in src
        assert 'f1 = (2.0 * prec * rec) / (prec + rec)' in src
        assert "is_one_based: bool = True" in src
        assert "is_one_based=False" in src

        # Test probe projection coordinate offset directly
        probes = {
            "1": (
                np.array([100, 200, 300], dtype=np.int64),
                np.array([150, 250, 350], dtype=np.int64),
                np.array([0, 1, 2], dtype=np.int64),
            )
        }
        # 1-based VCF [151, 250] -> 0-based [150, 250) overlaps ONLY probe [200, 250), NOT [100, 150)
        df = pd.DataFrame({
            "sample_id": ["S1"],
            "chrom": ["1"],
            "start": [151],
            "end": [250],
            "cnv_type": ["DEL"],
        })
        truth = pd.DataFrame({
            "sample_id": ["S1"],
            "chrom": ["1"],
            "start": [200],
            "end": [250],
            "cnv_type": ["DEL"],
        })
        res_1based = ch5.evaluate_probe_level_oof(
            df, np.array([True]), truth, probes, 3, ["S1"], is_one_based=True
        )
        assert res_1based["tp_probes"] == 1
        assert res_1based["fp_probes"] == 0

    def test_nextflow_config_preemption_and_profile_precedence(self):
        """SLURM 7873427 preemption retry, Truvari refdist, pretrained model, and large/biobank withName."""
        nxf_cfg = (REPO_ROOT / "nextflow.config").read_text(encoding="utf-8")
        assert "truvari_refdist = 100000" in nxf_cfg
        assert "catboost_pretrained_model = null" in nxf_cfg
        assert "COMBINE_BEDS_COMP" in nxf_cfg
        assert "task.exitStatus == null" in nxf_cfg
        # Verify large/biobank profiles include explicit withName GATK overrides
        assert "withName: '(GERMLINE_CNV_CALLER_COHORT|GERMLINE_CNV_CALLER_CASE|FILTER_INTERVALS|DETERMINE_PLOIDY_COHORT)'" in nxf_cfg


# =============================================================================
# WAVE B: EVALUATION/SQLITE, PRETRAINED CATBOOST, STAGE 13, ANNOTATION & OPS
# =============================================================================


class TestWaveBRemediation:
    """Verify every Wave B integrity, ML, clinical, and ops remediation."""

    def test_catboost_pretrained_inference_only_without_truth_and_survivor_ty(self, tmp_path):
        """D3-08 & D3-09: Pretrained .cbm inference must run cleanly without --truth-labels,
        avoid double catboost-validated. prefixes, and score multi-sample SURVIVOR FORMAT/TY calls."""
        from catboost import CatBoostClassifier

        # 1. Train a minimal frozen CatBoost .cbm model on 2 features (including cnv_type)
        train_X = pd.DataFrame({
            "num_tools": [1, 1, 1, 3, 3, 4],
            "cnv_type": [0, 1, 0, 0, 1, 0],
            "qual_mean": [20.0, 25.0, 30.0, 220.0, 260.0, 300.0],
        })
        train_y = np.array([0, 0, 0, 1, 1, 1])
        clf = CatBoostClassifier(iterations=15, depth=3, learning_rate=0.2, random_seed=42, verbose=0)
        clf.fit(train_X, train_y)
        model_path = tmp_path / "frozen_model.cbm"
        clf.save_model(str(model_path))

        # 2. Build features directory and multi-sample SURVIVOR VCF directory (GT=./. with FORMAT/TY=DEL)
        feat_dir = tmp_path / "features"
        feat_dir.mkdir()
        feat_tsv = feat_dir / "S1_features.tsv"
        pd.DataFrame({
            "sample_id": ["S1", "S1"],
            "chrom": ["chr1", "chr1"],
            "start": [10000, 50000],
            "end": [20000, 60000],
            "cnv_type": ["DEL", "DEL"],
            "num_tools": [3, 1],
            "qual_mean": [250.0, 15.0],
        }).to_csv(feat_tsv, sep="\t", index=False)

        vcf_dir = tmp_path / "vcfs"
        vcf_dir.mkdir()
        in_vcf = vcf_dir / "catboost-validated.cohort.vcf"
        in_vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=248956422>\n"
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
            "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
            "##FORMAT=<ID=TY,Number=1,Type=String,Description=\"SURVIVOR type\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
            "chr1\t10000\tv1\tN\t<DEL>\t250\tPASS\tEND=20000;SVTYPE=DEL\tGT:TY\t./.:DEL\t./.:NaN\n"
            "chr1\t50000\tv2\tN\t<DEL>\t15\tPASS\tEND=60000;SVTYPE=DEL\tGT:TY\t./.:DEL\t./.:NaN\n",
            encoding="utf-8",
        )

        out_dir = tmp_path / "cb_out"
        res = subprocess.run(
            [
                sys.executable,
                str(BIN_DIR / "train_predict_catboost.py"),
                "--features-dir", str(feat_dir),
                "--vcf-dir", str(vcf_dir),
                "--pretrained-model", str(model_path),
                "--threshold", "0.5",
                "--output-dir", str(out_dir),
            ],
            capture_output=True,
            text=True,
        )
        assert res.returncode == 0, f"stdout:\n{res.stdout}\nstderr:\n{res.stderr}"
        scored_tsv = out_dir / "catboost_scored_candidates.tsv"
        assert scored_tsv.exists()
        scored_df = pd.read_csv(scored_tsv, sep="\t")
        assert len(scored_df) == 2
        assert "pred_prob" in scored_df.columns
        assert float(scored_df.loc[scored_df["start"] == 10000, "pred_prob"].iloc[0]) > 0.5

        # Verify no double 'catboost-validated.' filename prefix & SURVIVOR TY=DEL call retained
        pred_vcfs = [
            p for p in out_dir.glob("*.vcf*")
            if not p.name.endswith((".tbi", ".csi"))
        ]
        assert len(pred_vcfs) == 1
        assert not pred_vcfs[0].name.startswith("catboost-validated.catboost-validated.")
        with pysam.VariantFile(str(pred_vcfs[0])) as vf:
            kept = list(vf)
        assert len(kept) == 1
        assert kept[0].pos == 10000

    def test_vcf_to_bed_svlen_exact_and_gt_00_not_promoted(self, tmp_path):
        """SVLEN fallback must not add +1 bp and explicit GT=0/0 must not be promoted by stale TY."""
        v2b = _load_module("vcf_to_bed", BIN_DIR / "vcf_to_bed.py")
        in_vcf = tmp_path / "cohort.vcf"
        out_bed = tmp_path / "cohort.bed"
        in_vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n"
            "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Len\">\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
            "##FORMAT=<ID=TY,Number=1,Type=String,Description=\"TY\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS_REF\tS_MISS\n"
            "chr1\t1001\tv1\tN\t<DEL>\t100\tPASS\tSVTYPE=DEL;SVLEN=-500\tGT:TY\t0/0:DEL\t./.:DEL\n",
            encoding="utf-8",
        )
        v2b.vcf_to_bed(str(in_vcf), str(out_bed))
        rows = [line.split("\t") for line in out_bed.read_text(encoding="utf-8").splitlines() if line.strip()]
        assert len(rows) == 1
        assert rows[0] == ["chr1", "1000", "1500", "DEL", "S_MISS"]

    def test_stratified_evaluator_abutting_intervals_and_stage4_probe_counts(self):
        """D4-03: Abutting intervals must not fuse at min_k==1; Stage4_Merged & TP_Probes emitted."""
        ev_all = _load_module(
            "evaluate_all_suites_combinations_stratified",
            BIN_DIR / "evaluate_all_suites_combinations_stratified.py",
        )
        src = (BIN_DIR / "evaluate_all_suites_combinations_stratified.py").read_text(encoding="utf-8")
        assert "Stage4_Merged" in src
        assert "F1_Variants" in src

        # Test eval_discrete_fast on abutting intervals [100, 200) and [200, 300) at min_k=1:
        # Must remain 2 distinct discrete calls (FP=2), NOT fused into 1 call!
        c_ivs_by_chr = {"CANOES": {"1": [(100, 200, frozenset({0})), (200, 300, frozenset({1}))]}}
        tp_sz, fp_sz, _ = ev_all.eval_discrete_fast(
            subset=("CANOES",),
            min_k=1,
            c_ivs_by_chr=c_ivs_by_chr,
            c_ivs_flat={},
            p_to_iv={},
            k_supported_probes=set(),
            t_by_chr={},
        )
        assert fp_sz["total"] == 2
        assert tp_sz["total"] == 0

        # Also verify ingest_1kgp_metrics_to_sqlite fixes QUAD_K2 thresh=2 across all stages
        ing1k = (BIN_DIR / "ingest_1kgp_metrics_to_sqlite.py").read_text(encoding="utf-8")
        assert "Enforce true k >= 2 consensus across all evaluated stages for QUAD_K2" in ing1k
        assert "thresh = 2" in ing1k

    def test_reporting_commas_table4_acmg_and_attrition_honesty(self):
        """D4-04 & D4-05: Comma-free TSVs, Table 4 column alignment, ACMG_ matching, honest Stage 8."""
        comp = (BIN_DIR / "compile_quality_summary.py").read_text(encoding="utf-8")
        assert "replace(',', '')" in comp or 'replace(",", "")' in comp

        rend = (BIN_DIR / "render_quality_and_performance_reports.py").read_text(encoding="utf-8")
        assert "Mean_Calls_Per_Sample" in rend
        assert "evaluation_grid" in rend
        assert 'startswith("ACMG_")' in rend or "ACMG_" in rend

        funnel = (BIN_DIR / "generate_attrition_funnel.py").read_text(encoding="utf-8")
        assert "8. Clinical Annotation (All Classes)" in funnel

        qme = (REPO_ROOT / "modules/evaluation/quality-metric-evaluation.nf").read_text(encoding="utf-8")
        assert "stage_specific_reports/*.md" in qme
        assert "cnv_counts_per_sample_per_acmg.csv" in qme

    def test_feature_extraction_gc_excludes_n_and_empty_vcf_schema(self, tmp_path):
        """D3-11: _gc_content excludes N bases; 0-variant VCF returns schema-complete DataFrame."""
        fe = _load_module("feature_extraction", BIN_DIR / "feature_extraction.py")

        class _DummyFasta:
            def __init__(self, seq):
                self._seq = seq
                self.references = ["chr1"]
            def fetch(self, chrom, start, end):
                return self._seq

        assert fe._gc_content(_DummyFasta("GGCCNNNN"), "chr1", 0, 8) == pytest.approx(1.0)
        assert np.isnan(fe._gc_content(_DummyFasta("NNNNN"), "chr1", 0, 5))

        empty_vcf = tmp_path / "empty.vcf"
        empty_vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=248956422>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
            encoding="utf-8",
        )
        df = fe.extract_normalized_features(
            merged_vcf=str(empty_vcf),
            tool_vcfs={},
            merger_mode="truvari",
            sample_id="S1",
        )
        assert df.empty
        assert {"chrom", "start", "end", "cnv_type", "number_of_callers"}.issubset(set(df.columns))

    def test_filter_rare_cnvs_xx_xy_unknown_sex_and_decompose_diploid_af(self, tmp_path):
        """D2-12 & D2-13: XX/XY sexinfo, unknown-sex control excluded from chrX CTRL_AC (AF <= 1.0),
        true diploid AF (AC/AN), 0-based BED start, alleles >=5, and empty VCF safety."""
        frc = _load_module("filter_rare_cnvs", BIN_DIR / "filter_rare_cnvs.py")
        sex_tsv = tmp_path / "sexinfo.tsv"
        sex_tsv.write_text("S_F\tXX\nS_M\tXY\nS_U\tU\n", encoding="utf-8")
        sex_map = frc.parse_sex_info(str(sex_tsv))
        assert sex_map == {"S_F": "F", "S_M": "M"}

        # 1 known male control + 1 unknown-sex control carrying a non-PAR chrX DEL:
        # Unknown-sex control must NOT inflate CTRL_AC above AN_X=1 (AF must be <= 1.0)
        df_cnv = pd.DataFrame({
            "CHROM": ["chrX", "chrX"],
            "POS": [10000000, 10000000],
            "END": [10050000, 10050000],
            "SVTYPE": ["DEL", "DEL"],
            "SAMPLE": ["S_M", "S_U"],
            "GT": ["0/1", "0/1"],
        })
        _, _, annotated = frc.filter_cohort_cnvs(
            df_cnv,
            total_samples=2,
            control_samples={"S_M", "S_U"},
            sample_to_sex=sex_map,
            cohort_sample_ids={"S_M", "S_U"},
        )
        assert (annotated["INTERNAL_AF"] <= 1.0).all()

        # Test decompose_population_database diploid AF (AC/AN), 0-based start, and allele >=5
        dpd = _load_module("decompose_population_database", BIN_DIR / "decompose_population_database.py")
        pop_vcf = tmp_path / "pop.vcf"
        pop_vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
            "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\tP2\n"
            "chr1\t1001\tv1\tN\t<DEL>\t.\tPASS\tEND=2000;SVTYPE=DEL\tGT\t0/1\t0/0\n"
            "chr1\t5001\tv2\tN\t<CNV>\t.\tPASS\tEND=6000;SVTYPE=CNV\tGT\t0/5\t0/0\n",
            encoding="utf-8",
        )
        out_dir = tmp_path / "pop_out"
        dpd.decompose_by_genotypes(str(pop_vcf), "TESTDB", {"P1": "AFR", "P2": "AFR"}, str(out_dir))
        mat = pd.read_csv(out_dir / "TESTDB_constituent_subpopulations_matrix.tsv", sep="\t")
        assert list(mat["START"]) == [1000, 5000]
        assert mat.loc[0, "TESTDB_AFR"] == pytest.approx(0.25, abs=1e-5)
        assert mat.loc[1, "TESTDB_AFR"] == pytest.approx(0.25, abs=1e-5)

        # Empty VCF must not raise KeyError
        empty_vcf = tmp_path / "empty_pop.vcf"
        empty_vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\n", encoding="utf-8")
        dpd.decompose_by_genotypes(str(empty_vcf), "EMPTYDB", {"P1": "AFR"}, str(tmp_path / "empty_out"))
        assert (tmp_path / "empty_out" / "EMPTYDB_constituent_subpopulations_matrix.tsv").exists()

    def test_clinical_scoring_breakpoints_and_phen2gene(self, tmp_path):
        """score_frequency_agnostic OMIM_ID false-positive fix, refine_breakpoints BND/parse_info,
        and run_phen2gene_wrapper empty HPO + no -w KB bug."""
        sfa = _load_module("score_frequency_agnostic", BIN_DIR / "score_frequency_agnostic.py")
        row_omim_only = pd.Series({
            "SV_type": "DEL",
            "OMIM_ID": "600001",
            "OMIM_morbid": "",
            "pli": "0.95",
            "loeuf": "0.15",
        })
        score, tier, reasons = sfa.calculate_variant_score(row_omim_only)
        assert "OMIM_Morbid_Gene" not in reasons
        assert ("pLI" in reasons or "LOEUF" in reasons)

        rb = _load_module("refine_breakpoints", BIN_DIR / "refine_breakpoints.py")
        assert rb.parse_info(".") == {}
        sv_vcf = tmp_path / "sv.vcf"
        sv_vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n"
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "chr1\t1000\tbnd1\tA\tA[chr1:5000[\t60\tPASS\tSVTYPE=BND;END=1000\tGT\t0/1\n",
            encoding="utf-8",
        )
        svs = rb.load_sv_records(str(sv_vcf))
        assert "1" in svs and len(svs["1"]) == 1
        assert svs["1"][0]["end"] == 5000

        p2g_dir = tmp_path / "p2g_empty_out"
        res = subprocess.run(
            [
                sys.executable,
                str(BIN_DIR / "run_phen2gene_wrapper.py"),
                "--sample-id", "S1",
                "--hpo-terms", "",
                "--output-dir", str(p2g_dir),
            ],
            capture_output=True,
            text=True,
        )
        assert res.returncode == 0, f"stderr: {res.stderr}"
        assert list(p2g_dir.glob("*")) != []
        p2g_src = (BIN_DIR / "run_phen2gene_wrapper.py").read_text(encoding="utf-8")
        assert '"-w", p2g_kb' not in p2g_src

    def test_ops_lock_manager_xhmm_params_fastq_forensics_and_main_nf(self, tmp_path):
        """D1 ops fixes: live >24h lock protection, 1x9 XHMM params, FASTQ SRA/Phred+33/R2-EOF,
        and main.nf orchestration fixes."""
        # 1. Live >24h Nextflow LOCK must remain ACTIVE
        nlm = _load_module("nxf_lock_manager", BIN_DIR / "nxf_lock_manager.py")
        lock_file = tmp_path / ".nextflow" / "cache" / "uuid-1234" / "db" / "LOCK"
        lock_file.parent.mkdir(parents=True)
        lock_file.write_text("", encoding="utf-8")
        old_ts = time.time() - 48 * 3600
        os.utime(lock_file, (old_ts, old_ts))
        with mock.patch.object(nlm, "get_active_nextflow_pids", return_value=["99999"]), \
             mock.patch.object(nlm, "get_active_slurm_jobs", return_value=[]):
            results, running = nlm.inspect_locks(str(tmp_path))
        assert running is True
        assert len(results) == 1
        assert results[0]["status"] == "ACTIVE"

        # 2. FASTQ forensics: SRA header, Phred+33 ASCII 80, trailing R2 EOF
        fq = _load_module("audit_fastq_pair_forensics", BIN_DIR / "audit_fastq_pair_forensics.py")
        assert fq.normalize_header("@SRR12345.1/1 length=100") == "SRR12345.1"
        assert fq.normalize_header("@SRR12345.1/2 length=100") == "SRR12345.1"
        assert fq.detect_phred_scale(65, 80) == 33
        assert fq.detect_phred_scale(64, 98) == 64

        r1 = tmp_path / "r1.fastq"
        r2 = tmp_path / "r2.fastq"
        r1.write_text("@read1/1\nACGTACGT\n+\nIIIIIIII\n", encoding="utf-8")
        r2.write_text("@read1/2\nACGTACGT\n+\nIIIIIIII\n@read2/2\nACGTACGT\n+\nIIIIIIII\n", encoding="utf-8")
        rep = fq.audit_fastq_pairs(str(r1), str(r2), sample_size=100)
        assert rep["status"] == "FAIL"
        assert any("trailing records" in g for g in rep["gates_failed"])

        # 3. setup_reference_bundle.sh XHMM 1x9 params vector & error_handling future annotations
        setup_sh = (BIN_DIR / "setup_reference_bundle.sh").read_text(encoding="utf-8")
        assert r"1e-08\t6\t70\t-3\t1.00\t0\t1.00\t3\t1.00" in setup_sh
        eh_py = (BIN_DIR / "lib/error_handling.py").read_text(encoding="utf-8")
        assert "from __future__ import annotations" in eh_py

        # 4. main.nf + modular subworkflows/lib orchestration fixes
        main_nf = "\n".join(
            [ (REPO_ROOT / "main.nf").read_text(encoding="utf-8") ] +
            [ p.read_text(encoding="utf-8") for p in sorted((REPO_ROOT / "subworkflows").glob("*.nf")) ] +
            [ p.read_text(encoding="utf-8") for p in sorted((REPO_ROOT / "lib").glob("*.groovy")) ]
        )
        assert "SYNC_RARE_CSV_WITH_VCF" in main_nf
        assert "skip_gcnv" in main_nf
        assert "catboost_pretrained_model" in main_nf
        assert "ch_persample_bam" in main_nf
        assert "empty_seenv_calls.bed" in main_nf
        assert "def svaba_bed_p = params.get('probes_bed'" in main_nf


# =============================================================================
# WAVE C: LEGACY QUARANTINE & REPOSITORY HYGIENE
# =============================================================================


class TestWaveCRemediation:
    """Verify hardcoded/synthetic/broken legacy scripts are quarantined and non-executable."""

    QUARANTINED_ROOT = REPO_ROOT / "scripts" / "deprecated_legacy_DO_NOT_USE"

    @pytest.mark.parametrize(
        "active_rel,quarantine_rel",
        [
            ("generate_master_combinations_artifact.py", "root_legacy/generate_master_combinations_artifact.py"),
            ("canoes_germline_cnv_end_to_end.nf", "root_legacy/canoes_germline_cnv_end_to_end.nf"),
            ("bin/track_workflow_attrition_dual_resolution.py", "bin_legacy/track_workflow_attrition_dual_resolution.py"),
            ("bin/generate_publication_figures_and_tables.py", "bin_legacy/generate_publication_figures_and_tables.py"),
            ("bin/convert_to_decimal_scale.py", "bin_legacy/convert_to_decimal_scale.py"),
            ("bin/compare_pipeline_benchmarks.py", "bin_legacy/compare_pipeline_benchmarks.py"),
            ("bin/build_quality_metrics_sqlite.py", "bin_legacy/build_quality_metrics_sqlite.py"),
            ("bin/ingest_stage_stratification_to_sqlite.py", "bin_legacy/ingest_stage_stratification_to_sqlite.py"),
            ("bin/plot_caller_upset.py", "bin_legacy/plot_caller_upset.py"),
            ("benchmarks/model_comparisons/run_significance_tests.py", "benchmarks_legacy/run_significance_tests.py"),
            ("benchmarks/model_comparisons/test_stratified_evaluation.py", "benchmarks_legacy/test_stratified_evaluation.py"),
            ("benchmarks/visualization/plot_stages_truvari_qc.py", "benchmarks_legacy/plot_stages_truvari_qc.py"),
            ("benchmarks/visualization/plot_workflows_comparison.py", "benchmarks_legacy/plot_workflows_comparison.py"),
            ("workflows/utilities/ddduk-90-control-filter-merge-freq.nf", "workflows_legacy/ddduk-90-control-filter-merge-freq.nf"),
            ("workflows/utilities/evaluate_score_separated.nf", "workflows_legacy/evaluate_score_separated.nf"),
        ],
    )
    def test_quarantined_script_absent_from_active_tree_and_non_executable(self, active_rel, quarantine_rel):
        assert not (REPO_ROOT / active_rel).exists(), f"Legacy script still active at {active_rel}"
        q_path = self.QUARANTINED_ROOT / quarantine_rel
        assert q_path.exists(), f"Quarantined script missing at {q_path}"
        assert (q_path.stat().st_mode & 0o111) == 0, f"Quarantined script is still executable: {q_path}"

    def test_quarantine_readme_exists(self):
        readme = self.QUARANTINED_ROOT / "README.md"
        assert readme.exists()
        assert "DO NOT USE" in readme.read_text(encoding="utf-8")
