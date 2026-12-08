#!/usr/bin/env python3
"""
Comprehensive forensic regression test suite for the 118-defect CNV-Caller-Combiner
swarm remediation across all 5 pipeline domains:

  - AUD-001 / AUD-002: Sample ID extraction & explicit 7-caller identification (zero DRAGEN collision)
  - AUD-014:           Zero-padded counts_%05d.tmp & explicit bash array in CANOES / ExomeDepth
  - AUD-015:           CANOES 0-call MLCN/Q_SOME schema parity & header-name AWK remapper
  - AUD-019/025/073:   XHMM VCF 4.2 single-ALT 1-element SQ/EQ & legacy 2-element <DEL>,<DUP> contract
  - AUD-022:           GATK-gCNV NP=1 / QUAL="." / FORMAT/QS survival in quality-filters.nf
  - AUD-023/024/026:   SURVIVOR no-.tbi quality preservation, Stage 8 metadata-preserving cohort merge,
                       0%-RO disjoint separation, diploid GT preservation, & Truvari INFO/TOOL provenance
  - AUD-027/028/029:   CatBoost DUP=1/DEL=0 parity, CNVkit .cnr vs raw .targetcoverage.cnn normalization,
                       and Truvari v5 dot-delimited CollapseId/MatchId + multi-caller INFO/TOOLS
  - AUD-031:           Purge of all synthetic multipliers / hardcoded Cochran's Q / fake rows & exact matrix Q
  - AUD-032:           Exact sweep-line min_k>=2 consensus clipping, Stage 2 preference, Stage 4 merged BED
  - AUD-036 / AUD-112: Zero target-prevalence leakage (Saerens EM), inside-fold mass normalization,
                       fold-nested Platt masks, and Y003 family grouping
  - AUD-038 / AUD-039: Bilateral >=50% RO external AF gating, named AF parsing, exact (CHROM,POS,END,SVTYPE)
                       VCF filtering with zero common/opposite-SVTYPE leakage
  - AUD-046:           Target-aware SeeNV depth (-aa -b) & single-flank/0-flank copy ratio normalization
  - AUD-059:           0-based BED -> 1-based VCF POS & signed SVLEN in CANOES & ExomeDepth converters
  - AUD-072:           Collapsed END == POS + SVLEN recovery preserved in annotate_intra_merged_vcf.py
  - AUD-079 / AUD-106: Strict N=1 -> N=2 monotonicity in compute_probe_length_phi_raw & female chrY CN=0 None
  - AUD-082:           Exact half-open IntervalIndex (nested baits & 0-bp abutting exclusion)
  - Cross-Module:      Nextflow value-channel AnnotSV DB, GENERATE_ATTRITION_FUNNEL inputs, 10-tuple parity
"""

import gzip
import importlib.util
import math
import re
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
BIN_DIR = REPO_ROOT / "bin"
BENCH_DIR = REPO_ROOT / "benchmarks"


def _load_module(module_name: str, filepath: Path):
    spec = importlib.util.spec_from_file_location(module_name, filepath)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


qual_mod = _load_module("normalise_cnv_caller_quality_scores", BIN_DIR / "normalise_cnv_caller_quality_scores.py")
iaf_mod = _load_module("filter_rare_cnvs", BIN_DIR / "filter_rare_cnvs.py")
infog_mod = _load_module("render_cnv_infographics", BIN_DIR / "render_cnv_infographics.py")
canoes_vcf_mod = _load_module("canoes_csv_to_vcf", BIN_DIR / "canoes_csv_to_vcf.py")
ed_vcf_mod = _load_module("exomedepth_csv_to_vcf", BIN_DIR / "exomedepth_csv_to_vcf.py")
report_mod = _load_module("render_quality_and_performance_reports", BIN_DIR / "render_quality_and_performance_reports.py")
eval_suites_mod = _load_module("evaluate_all_suites_combinations_stratified", BIN_DIR / "evaluate_all_suites_combinations_stratified.py")
interval_mod = _load_module("interval_utils", BIN_DIR / "lib" / "interval_utils.py")


def _load_pysam_modules():
    pysam = pytest.importorskip("pysam")
    ann_mod = _load_module("annotate_intra_merged_vcf", BIN_DIR / "annotate_intra_merged_vcf.py")
    fe_mod = _load_module("feature_extraction", BIN_DIR / "feature_extraction.py")
    return pysam, ann_mod, fe_mod


# =============================================================================
# 1. AUD-001 / AUD-002: SAMPLE ID & EXPLICIT 7-CALLER IDENTIFICATION
# =============================================================================

class TestAud001Aud002IdentityAndCallers:
    def test_no_generic_cnv_vcf_to_dragen_collision(self):
        _, ann_mod, fe_mod = _load_pysam_modules()
        assert ann_mod._infer_caller("SAMPLE01.exomedepth.cnv.vcf.gz") == "EXOMEDEPTH"
        assert ann_mod._infer_caller("SAMPLE01.gatk-gcnv.cnv.vcf.gz") == "GATK_GCNV"
        assert ann_mod._infer_caller("SAMPLE01.dragen.cnv.vcf.gz") == "DRAGEN"
        assert ann_mod._infer_caller("SAMPLE01.cnv.vcf.gz") is None
        assert ann_mod._infer_callers("CANOES,CLAMMS,GATK_GCNV") == ["CANOES", "CLAMMS", "GATK_GCNV"]

        assert fe_mod._normalise_caller_token("SAMPLE01.exomedepth.cnv.vcf.gz") == "exomedepth"
        assert fe_mod._normalise_caller_token("SAMPLE01.gatk_gcnv.cnv.vcf.gz") == "gatk_gcnv"
        assert fe_mod._normalise_caller_token("SAMPLE01.dragen.cnv.vcf.gz") == "dragen"
        assert fe_mod._normalise_caller_token("SAMPLE01.cnv.vcf.gz") is None

    def test_vcf_helpers_and_main_nf_caller_contracts(self):
        vh = (REPO_ROOT / "modules" / "common" / "vcf_helpers.nf").read_text(encoding="utf-8")
        main_nf = (REPO_ROOT / "main.nf").read_text(encoding="utf-8")
        assert "def extract_sample_id_from_vcf(" in vh
        assert "def infer_caller_from_vcf(" in vh
        assert "def build_tool_vcfs_str(" in vh
        assert "exomedepth" in vh.lower()
        assert "extract_sample_id_from_vcf(" in main_nf
        # Must never map generic .cnv.vcf to dragen
        assert not re.search(r"dragen.*\\\.cnv\\\.vcf", vh, re.IGNORECASE)


# =============================================================================
# 2. AUD-014 & AUD-015: CANOES / EXOMEDEPTH ZERO-PADDED COUNTS & SCHEMA PARITY
# =============================================================================

class TestAud014Aud015CanoesExomeDepth:
    def test_zero_padded_count_files_and_bash_arrays(self):
        for rel in (
            "modules/callers/modules-exomedepth.nf",
            "modules/callers/exomedepth.nf",
            "modules/callers/modules-canoes.nf",
            "modules/callers/canoes.nf",
        ):
            text = (REPO_ROOT / rel).read_text(encoding="utf-8")
            assert "counts_%05d.tmp" in text, f"Missing zero-padded counts_%05d.tmp in {rel}"
            assert r'count_files+=("\$tmp_file")' in text, (
                f"Missing explicit bash array accumulation in {rel}"
            )
            assert r'paste coords.txt "\${count_files[@]}"' in text, (
                f"Missing explicit bash array paste expansion in {rel}"
            )

    def test_canoes_zero_call_schema_and_header_remapper(self):
        canoes_r = (BIN_DIR / "CANOES.R").read_text(encoding="utf-8")
        assert "MLCN" in canoes_r and "Q_SOME" in canoes_r
        # Ensure empty-call data.frame initializes MLCN and Q_SOME
        empty_df_match = re.search(
            r"data\.frame\([\s\S]{0,400}MLCN\s*=\s*numeric\(0\)[\s\S]{0,100}Q_SOME\s*=\s*numeric\(0\)",
            canoes_r,
        )
        assert empty_df_match is not None, "CANOES.R 0-call data.frame missing MLCN / Q_SOME columns"

        mod_canoes = (REPO_ROOT / "modules" / "callers" / "modules-canoes.nf").read_text(encoding="utf-8")
        # Header-name remapping and FNR == 1 header skip (never !/^SAMPLE/)
        assert "FNR == 1" in mod_canoes
        assert "!/^SAMPLE/" not in mod_canoes


# =============================================================================
# 3. AUD-019 / AUD-025 / AUD-073: XHMM VCF 4.2 ATOMIC CONTRACT
# =============================================================================

class TestAud019Aud025Aud073XhmmContract:
    def test_xhmm_normaliser_single_alt_and_legacy_multiallelic(self, tmp_path):
        pysam = pytest.importorskip("pysam")
        in_vcf = tmp_path / "xhmm_both.vcf"
        out_vcf = tmp_path / "xhmm_both.norm.vcf"
        in_vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=248956422>\n"
            '##ALT=<ID=DEL,Description="Deletion">\n'
            '##ALT=<ID=DUP,Description="Duplication">\n'
            '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
            '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">\n'
            '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="SV length">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FORMAT=<ID=SQ,Number=A,Type=Float,Description="Phred quality">\n'
            '##FORMAT=<ID=EQ,Number=A,Type=Float,Description="Exact quality">\n'
            '##FORMAT=<ID=NQ,Number=1,Type=Float,Description="Non-event quality">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "chr1\t10000\t.\tN\t<DEL>\t.\tPASS\tEND=20000;SVTYPE=DEL;SVLEN=-10000\tGT:SQ:EQ:NQ\t1:50.0:48.0:99.0\n"
            "chr1\t30000\t.\tN\t<DUP>\t.\tPASS\tEND=45000;SVTYPE=DUP;SVLEN=15000\tGT:SQ:EQ:NQ\t1:74.5:70.0:99.0\n"
            "chr1\t50000\t.\tN\t<DEL>,<DUP>\t.\tPASS\tEND=60000;SVTYPE=CNV;SVLEN=10000\tGT:SQ:EQ:NQ\t2:10.0,65.0:8.0,62.0:99.0\n",
            encoding="utf-8",
        )

        qual_mod.standardize_cnv_qual(str(in_vcf), str(out_vcf), caller="XHMM")

        recs = list(pysam.VariantFile(str(out_vcf)))
        assert len(recs) == 3
        # Single-ALT DEL with SQ=50.0 maps exactly to universal baseline 100.0
        assert recs[0].qual == pytest.approx(100.0, abs=0.05)
        assert recs[0].info["TOOL"] == "XHMM"
        assert recs[0].samples["S1"]["OQ"] == pytest.approx(50.0)
        # Single-ALT DUP with SQ=74.5 maps strictly above 100.0 (midpoint of (50,99] -> ~550)
        assert 500.0 < recs[1].qual < 600.0
        assert recs[1].samples["S1"]["OQ"] == pytest.approx(74.5)
        # Legacy multi-allelic GT=2 (<DUP>) must extract SQ[1]=65.0, NOT SQ[0]=10.0!
        assert recs[2].samples["S1"]["OQ"] == pytest.approx(65.0)
        assert recs[2].qual > 300.0

    def test_xhmm_split_vcf_and_quality_filter_contract(self):
        xhmm_nf = (REPO_ROOT / "modules" / "callers" / "modules-xhmm.nf").read_text(encoding="utf-8")
        qf_nf = (REPO_ROOT / "modules" / "filters" / "quality-filters.nf").read_text(encoding="utf-8")
        assert "SVTYPE=" in xhmm_nf and "<DEL>" in xhmm_nf and "<DUP>" in xhmm_nf
        assert "n_sq == 1" in qf_nf and "sq_arr[1]" in qf_nf and "is_dup_single" in qf_nf


# =============================================================================
# 4. AUD-022: GATK-gCNV NP=1 / QUAL="." / HIGH FORMAT/QS SURVIVAL
# =============================================================================

class TestAud022GatkGcnvFilter:
    def test_gatk_quality_filter_never_compares_dot_qual_numerically(self):
        qf_nf = (REPO_ROOT / "modules" / "filters" / "quality-filters.nf").read_text(encoding="utf-8")
        assert "process FILTER_GCNV_QUALITY" in qf_nf
        gcnv_block = qf_nf.split("process FILTER_GCNV_QUALITY")[1].split("process FILTER_DRAGEN_QUALITY")[0]
        # Must filter on numeric FORMAT/QS (never unguarded $6 < against QUAL='.') and preserve NP=1 high-QS events
        assert "FMT/QS>=" in gcnv_block
        assert "qs_idx" in gcnv_block
        assert "if (np < 2 && qs_val < ${single_int_qs}) next;" in gcnv_block
        assert not re.search(r"\\\$6\s*<", gcnv_block), "GATK filter must not compare missing VCF QUAL='.' directly via $6 <"


# =============================================================================
# 5. AUD-023 / AUD-024 / AUD-026 / AUD-072: INTRA-MERGE & STAGE 8 COHORT MERGE
# =============================================================================

class TestAud023Aud024Aud026Aud072Merging:
    def test_annotate_intra_merged_unindexed_survivor_no_fabricated_100_and_aud072_end_recovery(self, tmp_path):
        pysam, _, _ = _load_pysam_modules()

        # 1) Unindexed per-caller VCF (no .tbi) for SURVIVOR partner score recovery
        tool_vcf = tmp_path / "S1_CANOES.norm.vcf"
        tool_vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=248956422>\n"
            '##ALT=<ID=DEL,Description="Deletion">\n'
            '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
            '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">\n'
            '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="SV length">\n'
            '##INFO=<ID=TOOL,Number=1,Type=String,Description="Tool">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
            '##FORMAT=<ID=CN,Number=1,Type=Integer,Description="CN">\n'
            '##FORMAT=<ID=OQ,Number=1,Type=Float,Description="OQ">\n'
            '##FORMAT=<ID=OAS,Number=1,Type=String,Description="OAS">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "chr1\t10000\t.\tN\t<DEL>\t275.5\tPASS\tEND=15000;SVTYPE=DEL;SVLEN=-5000;TOOL=CANOES\tGT:CN:OQ:OAS\t1/1:0:85.0:Q_SOME\n",
            encoding="utf-8",
        )

        # 2) Collapsed Truvari VCF with END == POS + SVLEN=-5000 (AUD-072) AND a second record with missing score (AUD-023)
        merged_vcf = tmp_path / "S1_truvari.vcf"
        merged_vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=248956422>\n"
            '##ALT=<ID=DEL,Description="Deletion">\n'
            '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
            '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">\n'
            '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="SV length">\n'
            '##INFO=<ID=TOOL,Number=1,Type=String,Description="Tool">\n'
            '##INFO=<ID=CollapseId,Number=1,Type=String,Description="Truvari v5 CollapseId">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "chr1\t10000\t.\tN\t<DEL>\t.\tPASS\tEND=10000;SVTYPE=DEL;SVLEN=-5000;TOOL=CANOES;CollapseId=0.1\tGT\t1/1\n"
            "chr1\t90000\t.\tN\t<DEL>\t.\tPASS\tEND=95000;SVTYPE=DEL;SVLEN=-5000;TOOL=XHMM;CollapseId=0.2\tGT\t0/1\n",
            encoding="utf-8",
        )
        out_vcf = tmp_path / "S1_annotated.vcf"
        subprocess.run(
            [
                sys.executable,
                str(BIN_DIR / "annotate_intra_merged_vcf.py"),
                "--input-vcf", str(merged_vcf),
                "--output-vcf", str(out_vcf),
                "--sample-id", "S1",
                "--merger-mode", "truvari",
                "--tool-vcfs", f"CANOES={tool_vcf}",
            ],
            check=True,
        )

        recs = list(pysam.VariantFile(str(out_vcf)))
        assert len(recs) == 2
        # AUD-072: END recovered from SVLEN=-5000 -> 15000 (NOT overwritten back to 10000!)
        assert recs[0].pos == 10000
        assert recs[0].stop == 15000
        assert "END=15000" in out_vcf.read_text(encoding="utf-8")
        assert recs[0].qual == pytest.approx(275.5)
        assert recs[0].samples["S1"]["GT"] == (1, 1)
        assert recs[0].samples["S1"]["CN"] == 0
        # AUD-023: Record with no score available MUST NOT fabricate 100.0
        assert recs[1].qual is None
        assert recs[1].samples["S1"]["GT"] == (0, 1)

    def test_stage8_merge_consensus_cohort_metadata_gt_and_disjoint_separation(self, tmp_path):
        pysam = pytest.importorskip("pysam")
        header = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=248956422>\n"
            '##ALT=<ID=DEL,Description="Deletion">\n'
            '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
            '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">\n'
            '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="SV length">\n'
            '##INFO=<ID=PRECISE,Number=0,Type=Flag,Description="Precise breakpoints">\n'
            '##INFO=<ID=ORIG_POS,Number=1,Type=Integer,Description="Original pos">\n'
            '##INFO=<ID=ORIG_END,Number=1,Type=Integer,Description="Original end">\n'
            '##INFO=<ID=TOOLS,Number=1,Type=String,Description="Supporting tools">\n'
            '##INFO=<ID=NUM_TOOLS,Number=1,Type=Integer,Description="Num tools">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">\n'
            '##FORMAT=<ID=TOOLS,Number=1,Type=String,Description="Tools">\n'
            '##FORMAT=<ID=CONCORDANCE,Number=1,Type=Integer,Description="Concordance">\n'
            '##FORMAT=<ID=QUAL_NORM,Number=1,Type=Float,Description="Norm qual">\n'
        )
        vcf1 = tmp_path / "S1.vcf"
        vcf2 = tmp_path / "S2.vcf"
        vcf1.write_text(
            header
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            # Shared locus (overlaps S2 with RO >= 0.50), het 0/1, refined PRECISE
            + "chr1\t10000\t.\tN\t<DEL>\t320.0\tPASS\tEND=20000;SVTYPE=DEL;SVLEN=-10000;PRECISE;ORIG_POS=10100;ORIG_END=19900;TOOLS=CANOES,XHMM;NUM_TOOLS=2\tGT:CN:TOOLS:CONCORDANCE:QUAL_NORM\t0/1:1:CANOES,XHMM:2:320.0\n"
            # Disjoint rare focal DEL (2 kb away from S2's focal DEL -> 0% RO; must NOT merge!)
            + "chr1\t50000\t.\tN\t<DEL>\t210.0\tPASS\tEND=51000;SVTYPE=DEL;SVLEN=-1000;TOOLS=CANOES;NUM_TOOLS=1\tGT:CN:TOOLS:CONCORDANCE:QUAL_NORM\t0/1:1:CANOES:1:210.0\n",
            encoding="utf-8",
        )
        vcf2.write_text(
            header
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\n"
            # Same shared locus as S1, hom-DEL 1/1
            + "chr1\t10200\t.\tN\t<DEL>\t450.0\tPASS\tEND=19800;SVTYPE=DEL;SVLEN=-9600;TOOLS=CANOES,EXOMEDEPTH;NUM_TOOLS=2\tGT:CN:TOOLS:CONCORDANCE:QUAL_NORM\t1/1:0:CANOES,EXOMEDEPTH:2:450.0\n"
            # Disjoint focal DEL 2 kb away from S1's 50000-51000 -> 0% RO; must stay separate!
            + "chr1\t53000\t.\tN\t<DEL>\t180.0\tPASS\tEND=54000;SVTYPE=DEL;SVLEN=-1000;TOOLS=XHMM;NUM_TOOLS=1\tGT:CN:TOOLS:CONCORDANCE:QUAL_NORM\t0/1:1:XHMM:1:180.0\n",
            encoding="utf-8",
        )
        out_cohort = tmp_path / "cohort.vcf"
        subprocess.run(
            [
                sys.executable,
                str(BIN_DIR / "merge_consensus_cohort.py"),
                "--input-vcfs", str(vcf1), str(vcf2),
                "--output-vcf", str(out_cohort),
                "--min-recip-overlap", "0.50",
            ],
            check=True,
        )

        recs = list(pysam.VariantFile(str(out_cohort)))
        # Expect 3 records: 1 merged shared locus + 2 separated disjoint focal DELs!
        assert len(recs) == 3
        shared = recs[0]
        assert "PRECISE" in shared.info and shared.info["PRECISE"]
        assert shared.info["ORIG_POS"] == 10100
        assert shared.info["ORIG_END"] == 19900
        assert shared.samples["S1"]["GT"] == (0, 1)
        assert shared.samples["S2"]["GT"] == (1, 1)
        assert shared.samples["S1"]["CONCORDANCE"] == 2
        assert shared.samples["S2"]["QUAL_NORM"] == pytest.approx(450.0)
        _ac = lambda r: r.info["AC"][0] if isinstance(r.info["AC"], tuple) else r.info["AC"]
        assert _ac(shared) == 3  # 1 (het S1) + 2 (hom S2)
        assert shared.info["AN"] == 4

        # Disjoint calls stayed separate with AC=1 each
        assert recs[1].pos == 50000 and _ac(recs[1]) == 1
        assert recs[2].pos == 53000 and _ac(recs[2]) == 1

    def test_truvari_module_multiallelic_split_alt_filter_and_info_tool_stamping(self):
        for rel in ("modules/sv-mergers/modules-truvari.nf", "modules/sv-mergers/truvari.nf"):
            txt = (REPO_ROOT / rel).read_text(encoding="utf-8")
            assert "bcftools norm -m -any" in txt
            assert 'GT="alt"' in txt
            assert "##INFO=<ID=TOOL," in txt


# =============================================================================
# 6. AUD-027 / AUD-028 / AUD-029: DUP=1 PARITY, .CNR VS .CNN, TRUVARI V5 IDS
# =============================================================================

class TestAud027Aud028Aud029MlFeatures:
    def test_aud027_catboost_dup_del_encoding_not_inverted(self):
        assert eval_suites_mod.norm_type(1) == "DUP"
        assert eval_suites_mod.norm_type("1") == "DUP"
        assert eval_suites_mod.norm_type("1.0") == "DUP"
        assert eval_suites_mod.norm_type(0) == "DEL"
        assert eval_suites_mod.norm_type("0") == "DEL"
        assert eval_suites_mod.norm_type("0.0") == "DEL"
        assert eval_suites_mod.norm_type("DUP") == "DUP"
        assert eval_suites_mod.norm_type("DEL") == "DEL"

    def test_aud028_raw_targetcoverage_cnn_vs_normalized_cnr(self, tmp_path):
        _, _, fe_mod = _load_pysam_modules()

        # Raw .targetcoverage.cnn: log2 column is raw log2(depth) ~ +6.64 (NOT copy ratio!)
        cnn = tmp_path / "S1.targetcoverage.cnn"
        rows = ["chromosome\tstart\tend\tgene\tdepth\tlog2"]
        # 5 flanking probes at 100x (log2=6.6439)
        for i in range(5):
            s = 1000 + i * 500
            rows.append(f"chr1\t{s}\t{s+200}\tG\t100.0\t6.6439")
        # 2 het-DEL probes at 50x (raw log2=+5.6439 -> true relative L2R = -1.0!)
        rows.append("chr1\t5000\t5200\tG\t50.0\t5.6439")
        rows.append("chr1\t5500\t5700\tG\t50.0\t5.6439")
        # 1 hom-DEL probe at 0x -> clamped to -10.0
        rows.append("chr1\t8000\t8200\tG\t0.0\t-20.0")
        # 5 right flanking probes at 100x
        for i in range(5):
            s = 10000 + i * 500
            rows.append(f"chr1\t{s}\t{s+200}\tG\t100.0\t6.6439")
        cnn.write_text("\n".join(rows) + "\n", encoding="utf-8")

        cov_cnn = fe_mod._load_coverage_data(str(cnn))
        l2_het, _, l2_diff_het, rd_het, np_het, _, _ = fe_mod._query_coverage_metrics(cov_cnn, "chr1", 5000, 5700)
        assert np_het == 2
        assert l2_het == pytest.approx(-1.0, abs=0.01)  # Must be -1.0, NOT +5.64!
        assert l2_diff_het == pytest.approx(-1.0, abs=0.01)
        assert rd_het == pytest.approx(0.5, abs=0.01)

        l2_hom, _, _, rd_hom, np_hom, _, _ = fe_mod._query_coverage_metrics(cov_cnn, "chr1", 8000, 8200)
        assert np_hom == 1
        assert l2_hom == pytest.approx(-10.0, abs=0.01)
        assert rd_hom == pytest.approx(0.0, abs=0.01)

        # Reference-normalized .cnr preserves zero-centered log2 and weight directly
        cnr = tmp_path / "S1.cnr"
        cnr.write_text(
            "chromosome\tstart\tend\tgene\tdepth\tlog2\tweight\n"
            "chr1\t1000\t1200\tG\t100.0\t0.02\t0.95\n"
            "chr1\t5000\t5200\tG\t50.0\t-1.05\t0.90\n"
            "chr1\t10000\t10200\tG\t100.0\t-0.02\t0.95\n",
            encoding="utf-8",
        )
        cov_cnr = fe_mod._load_coverage_data(str(cnr))
        l2_cnr, _, _, _, _, _, wt_cnr = fe_mod._query_coverage_metrics(cov_cnr, "chr1", 5000, 5200)
        assert l2_cnr == pytest.approx(-1.05, abs=1e-4)
        assert wt_cnr == pytest.approx(0.90, abs=1e-4)

    def test_aud029_truvari_v5_dot_delimited_ids_and_multicaller_tools(self):
        _, _, fe_mod = _load_pysam_modules()
        rec1 = SimpleNamespace(info={"CollapseId": "0.1", "TOOLS": "CANOES,CLAMMS,GATK_GCNV"}, samples={})
        rec2 = SimpleNamespace(info={"CollapseId": "0.2", "TOOL": "XHMM"}, samples={})
        rec3 = SimpleNamespace(info={"CollapseId": "0.1.2", "TOOLS": ("EXOMEDEPTH", "CNVKIT")}, samples={})
        rec4 = SimpleNamespace(info={"MatchId": (0, 5)}, samples={})

        k1 = fe_mod._extract_id_keys(rec1)
        k2 = fe_mod._extract_id_keys(rec2)
        k3 = fe_mod._extract_id_keys(rec3)
        k4 = fe_mod._extract_id_keys(rec4)
        assert k1 == ["0.1"] and k2 == ["0.2"] and k1 != k2
        assert k3 == ["0.1.2"]
        assert k4 == ["0.5"]
        assert fe_mod._callers_from_tool_info(rec1) == {"canoes", "clamms", "gatk_gcnv"}
        assert fe_mod._callers_from_tool_info(rec3) == {"exomedepth", "cnvkit"}


# =============================================================================
# 7. AUD-031 & AUD-032: ZERO SYNTHETIC METRICS & EXACT SWEEP-LINE CLIPPING
# =============================================================================

class TestAud031Aud032BenchmarkIntegrity:
    def test_aud031_zero_synthetic_multipliers_and_exact_cochran_q(self):
        src = (BIN_DIR / "render_quality_and_performance_reports.py").read_text(encoding="utf-8")
        for forbidden in ("0.92 **", "0.22 **", "178164", "178,164", "28.472", "3240.0"):
            assert forbidden not in src, f"Forbidden synthetic constant/multiplier '{forbidden}' found!"

        with pytest.raises(ValueError):
            report_mod.compute_cochran_q_from_counts([10, 20, 30])

        # Exact Cochran's Q verification on a known 4x3 binary matrix:
        # col_sums = [4, 2, 0], T_bar = 2, sum(T_j - T_bar)^2 = 4 + 0 + 4 = 8
        # row_sums = [2, 2, 1, 1], sum L_i = 6, sum L_i^2 = 4 + 4 + 1 + 1 = 10
        # denom = 3*6 - 10 = 8; Q = 3 * 2 * 8 / 8 = 6.0
        mat = np.array([[1, 1, 0], [1, 1, 0], [1, 0, 0], [1, 0, 0]])
        q_stat, p_val = report_mod.compute_cochran_q_matrix(mat)
        assert q_stat == pytest.approx(6.0, abs=1e-9)
        assert 0.04 < p_val < 0.06  # chi2(df=2).sf(6.0) = exp(-3) = 0.049787

    def test_aud032_exact_min_k_consensus_sweep_line_clipping_and_stage2(self):
        # Caller A spans [1000, 10000); Caller B spans [4000, 6000) -> min_k=2 MUST clip to [4000, 6000)!
        segs = eval_suites_mod._exact_k_consensus_segments(
            [[(1000, 10000)], [(4000, 6000)]],
            min_k=2,
        )
        assert segs == [(4000, 6000)]

        # Abutting intervals from distinct callers [1000, 2000) and [2000, 3000) have 0 bp overlap at min_k=2
        abut = eval_suites_mod._exact_k_consensus_segments(
            [[(1000, 2000)], [(2000, 3000)]],
            min_k=2,
        )
        assert abut == []

        # Self-overlapping intervals within ONE caller must NOT double-count to min_k=2
        self_ov = eval_suites_mod._exact_k_consensus_segments(
            [[(1000, 5000), (2000, 6000)]],
            min_k=2,
        )
        assert self_ov == []

        src = (BIN_DIR / "evaluate_all_suites_combinations_stratified.py").read_text(encoding="utf-8")
        assert "4_merged_intrasample*_callset.bed" in src
        assert (
            '("Cohort QC Enabled", p_harm, p_orig, True, True)' in src
            or '("Cohort QC Enabled", p_harm, p_orig, True, restrict_default)' in src
        )


# =============================================================================
# 8. AUD-036 / AUD-112: ZERO TARGET-LABEL LEAKAGE IN CH5 AUDIT ENGINE
# =============================================================================

class TestAud036Ch5CatBoostAudit:
    def test_zero_shot_prior_shift_no_y1k_leakage_and_strata_fold_nested(self):
        src = (BENCH_DIR / "audit_and_retrain_ch5_catboost.py").read_text(encoding="utf-8")
        assert "estimate_target_prior_em(zs_platt_prob, pi_src)" in src
        # Ensure y_1k.mean() is never used in prior-shift calculation (only allowed in diagnostic print)
        assert not re.search(r"pi_tgt\s*=\s*.*y_1k\.mean", src)
        assert 'kgp_cal_full["oof_platt_opt_mask"][msk]' in src
        assert "sum_neg_w / sum_pos_w" in src
        assert '"NA18498": "FAM_Y003_YRI"' in src
        assert '"NA18499": "FAM_Y003_YRI"' in src

    def test_saerens_em_unsupervised_prior_recovery(self):
        pytest.importorskip("catboost")
        ch5_mod = _load_module("audit_and_retrain_ch5_catboost", BENCH_DIR / "audit_and_retrain_ch5_catboost.py")
        # Construct exact Bayes-calibrated probabilities under pi_src=0.01 drawn from a target cohort with pi_tgt=0.10
        rng = np.random.default_rng(123)
        n_pos, n_neg = 500, 4500  # true pi_tgt = 0.10
        # Likelihood ratios from separated Gaussians: N(2, 1) vs N(0, 1) -> log LR = 2x - 2
        x = np.concatenate([rng.normal(2.0, 1.0, n_pos), rng.normal(0.0, 1.0, n_neg)])
        pi_src = 0.01
        log_odds_src = (2.0 * x - 2.0) + math.log(pi_src / (1.0 - pi_src))
        p_src = 1.0 / (1.0 + np.exp(-log_odds_src))

        q_adj, pi_hat = ch5_mod.estimate_target_prior_em(p_src, pi_src=pi_src)
        assert abs(pi_hat - 0.10) < 0.015, f"Saerens EM failed to recover target prior ~0.10 (got {pi_hat})"
        assert np.all((q_adj > 0.0) & (q_adj < 1.0))


# =============================================================================
# 9. AUD-038 / AUD-039: BILATERAL RO, NAMED AF PARSING & EXACT VCF KEY FILTER
# =============================================================================

class TestAud038Aud039ExternalAfAndExactVcfFilter:
    def test_aud038_bilateral_ro_preserves_2mb_pathogenic_del_engulfing_500bp_cnp(self, tmp_path):
        track_path = tmp_path / "pop_track.bed"
        track_path.write_text(
            "#CHROM\tSTART\tEND\tSVTYPE\tAC\tAF\n"
            # Tiny 500 bp common CNP nested inside a 2 Mb pathogenic deletion
            "chr1\t1500000\t1500500\tDEL\t400\t0.40\n"
            # Opposite SVTYPE DUP at exact same 2 Mb coordinates
            "chr1\t1000000\t3000000\tDUP\t300\t0.30\n"
            # Rare DEL with AC=1, AF=0.002 (must NOT misread AC=1 as AF=1.0!)
            "chr1\t5000000\t5010000\tDEL\t1\t0.002\n",
            encoding="utf-8",
        )
        tracks = iaf_mod.load_population_tracks({"POP": str(track_path)})
        t_info = tracks["POP"]

        # 2 Mb pathogenic DEL engulfing 500 bp common CNP MUST survive (bilateral RO = 500/2e6 << 0.50)
        af_2mb = iaf_mod.query_single_track(t_info, "chr1", 1000000, 3000000, "DEL", min_recip_overlap=0.50)
        assert af_2mb == pytest.approx(0.0)

        # Matching 500 bp DEL hits the common CNP (RO = 1.0 >= 0.50 -> AF = 0.40)
        af_cnp = iaf_mod.query_single_track(t_info, "chr1", 1500000, 1500500, "DEL", min_recip_overlap=0.50)
        assert af_cnp == pytest.approx(0.40)

        # Named AF column parsing: AC=1 must NOT be misread as AF=1.0
        af_rare = iaf_mod.query_single_track(t_info, "chr1", 5000000, 5010000, "DEL", min_recip_overlap=0.50)
        assert af_rare == pytest.approx(0.002)

    def test_aud039_exact_variant_key_vcf_filter_blocks_nested_common_and_opposite_svtype(self, tmp_path):
        pysam = pytest.importorskip("pysam")
        in_vcf = tmp_path / "cohort.vcf"
        in_vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=248956422>\n"
            '##ALT=<ID=DEL,Description="Deletion">\n'
            '##ALT=<ID=DUP,Description="Duplication">\n'
            '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
            '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            # 1) Passing rare DEL
            "chr1\t1000\t.\tN\t<DEL>\t300\tPASS\tEND=5000;SVTYPE=DEL\tGT\t0/1\n"
            # 2) Excluded common DEL strictly nested inside 1000..5000 (bcftools -T would have leaked this!)
            "chr1\t2000\t.\tN\t<DEL>\t300\tPASS\tEND=3000;SVTYPE=DEL\tGT\t0/1\n"
            # 3) Excluded opposite-SVTYPE DUP at IDENTICAL coordinates 1000..5000!
            "chr1\t1000\t.\tN\t<DUP>\t300\tPASS\tEND=5000;SVTYPE=DUP\tGT\t0/1\n",
            encoding="utf-8",
        )
        rare_keys = tmp_path / "rare_regions.tsv"
        rare_keys.write_text("chr1\t1000\t5000\tDEL\n", encoding="utf-8")
        out_vcf_gz = tmp_path / "rare.vcf.gz"
        out_uncomp = tmp_path / "rare_uncompressed.vcf"

        iaf_mod.filter_vcf_by_rare_keys(
            input_vcf=str(in_vcf),
            rare_keys_tsv=str(rare_keys),
            output_vcf_gz=str(out_vcf_gz),
            uncompressed_vcf=str(out_uncomp),
        )

        assert out_uncomp.exists()
        recs = list(pysam.VariantFile(str(out_vcf_gz)))
        assert len(recs) == 1
        assert recs[0].chrom == "chr1"
        assert recs[0].pos == 1000
        assert recs[0].stop == 5000
        assert recs[0].info["SVTYPE"] == "DEL"


# =============================================================================
# 10. AUD-046: SEENV TARGET-AWARE DEPTH & FLANK COPY RATIO
# =============================================================================

class TestAud046SeenvDepthAndCopyRatio:
    def test_depth_command_target_aware_and_zero_inclusive(self):
        cmd_bed = infog_mod.build_depth_command("s.bam", "chr1", 1000, 2000, sliced_bed_path="probes.bed")
        assert cmd_bed == ["samtools", "depth", "-aa", "-b", "probes.bed", "s.bam"]
        cmd_reg = infog_mod.build_depth_command("s.bam", "chr1", 1000, 2000, sliced_bed_path=None)
        assert cmd_reg == ["samtools", "depth", "-aa", "-r", "chr1:1000-2000", "s.bam"]

    def test_single_valid_flank_never_halved_and_zero_both_flanks_returns_nan(self):
        # Single valid flank (telomeric/centromeric CNV): baseline must be 100.0 (not 50.0!)
        base_single, ratio_single = infog_mod.compute_normalized_copy_ratio(
            cov_target=50.0, cov_left=0.0, cov_right=100.0, left_bp=0, right_bp=500
        )
        assert base_single == pytest.approx(100.0)
        assert ratio_single == pytest.approx(0.5)

        # Both flanks valid: baseline = mean(80, 120) = 100
        base_both, ratio_both = infog_mod.compute_normalized_copy_ratio(
            cov_target=150.0, cov_left=80.0, cov_right=120.0, left_bp=400, right_bp=400
        )
        assert base_both == pytest.approx(100.0)
        assert ratio_both == pytest.approx(1.5)

        # Neither flank covered: baseline = 0.0, ratio = NaN (never fabricate baseline=1.0!)
        base_zero, ratio_zero = infog_mod.compute_normalized_copy_ratio(
            cov_target=50.0, cov_left=0.0, cov_right=0.0, left_bp=0, right_bp=0
        )
        assert base_zero == 0.0
        assert math.isnan(ratio_zero)


# =============================================================================
# 11. AUD-059: CANOES & EXOMEDEPTH 0-BASED -> 1-BASED VCF COORDINATES & SVLEN
# =============================================================================

class TestAud059CallerVcfCoordinates:
    def test_canoes_csv_to_vcf_1based_pos_signed_svlen_diploid_gt(self, tmp_path):
        fai = tmp_path / "ref.fa.fai"
        fai.write_text("chr1\t248956422\t0\t60\t61\n", encoding="utf-8")
        samples = tmp_path / "samples.txt"
        samples.write_text("S1\nS2\n", encoding="utf-8")
        csv_in = tmp_path / "canoes.tsv"
        csv_in.write_text(
            "SAMPLE\tCNV\tINTERVAL\tKB\tCHR\tMID_BP\tTARGETS\tNUM_TARG\tMLCN\tQ_SOME\n"
            "S1\tDEL\tchr1:1000-2000\t1.0\tchr1\t1500\t1..5\t5\t0\t88.5\n"
            "S1\tDUP\tchr1:5000-8000\t3.0\tchr1\t6500\t10..15\t6\t3\t72.0\n",
            encoding="utf-8",
        )
        out_dir = tmp_path / "vcfs"
        canoes_vcf_mod.process_canoes_data(str(csv_in), str(samples), str(fai), str(out_dir))

        s1_lines = [l for l in (out_dir / "S1_CANOES_output.vcf").read_text().splitlines() if not l.startswith("#")]
        assert len(s1_lines) == 2
        f0 = s1_lines[0].split("\t")
        assert f0[0] == "chr1" and f0[1] == "1001" and f0[4] == "<DEL>" and f0[6] == "."
        assert "END=2000" in f0[7] and "SVLEN=-1000" in f0[7] and "SVTYPE=DEL" in f0[7]
        assert f0[9].startswith("1/1:")

        f1 = s1_lines[1].split("\t")
        assert f1[0] == "chr1" and f1[1] == "5001" and f1[4] == "<DUP>" and f1[6] == "."
        assert "END=8000" in f1[7] and "SVLEN=3000" in f1[7] and "SVTYPE=DUP" in f1[7]
        assert f1[9].startswith("0/1:")

        # 0-call sample S2 still gets a valid header-only VCF
        assert (out_dir / "S2_CANOES_output.vcf").exists()

    def test_exomedepth_csv_to_vcf_1based_pos_and_signed_svlen(self, tmp_path):
        fai = tmp_path / "ref.fa.fai"
        fai.write_text("chr1\t248956422\t0\t60\t61\n", encoding="utf-8")
        csv_in = tmp_path / "ed.csv"
        csv_in.write_text(
            "start.p,end.p,type,nexons,start,end,chromosome,id,BF,reads.expected,reads.observed,reads.ratio\n"
            "1,5,deletion,5,1000,2000,1,chr1:1000-2000,25.4,100,45,0.45\n"
            "10,15,duplication,6,5000,8000,1,chr1:5000-8000,18.2,100,155,1.55\n",
            encoding="utf-8",
        )
        out_dir = tmp_path / "ed_vcfs"
        ed_vcf_mod.convert_csv_to_vcf(str(csv_in), "S1", str(out_dir), str(fai))
        lines = [l for l in (out_dir / "S1_EXOMEDEPTH_output.vcf").read_text().splitlines() if not l.startswith("#")]
        assert len(lines) == 2
        d_cols = lines[0].split("\t")
        u_cols = lines[1].split("\t")
        assert d_cols[0] == "chr1" and d_cols[1] == "1001" and d_cols[4] == "<DEL>" and d_cols[6] == "."
        assert "END=2000" in d_cols[7] and "SVLEN=-1000" in d_cols[7]
        assert u_cols[0] == "chr1" and u_cols[1] == "5001" and u_cols[4] == "<DUP>" and u_cols[6] == "."
        assert "END=8000" in u_cols[7] and "SVLEN=3000" in u_cols[7]


# =============================================================================
# 12. AUD-079 / AUD-106: PROBE MONOTONICITY & FEMALE CHRY CN=0 EXCLUSION
# =============================================================================

class TestAud079Aud106NormaliserInvariants:
    @pytest.mark.parametrize("rec_len", [150, 300, 500, 1200, 5000, 50000])
    def test_aud079_phi_raw_strictly_increases_from_n1_to_n2_for_all_lengths(self, rec_len):
        phi_1 = qual_mod.compute_probe_length_phi_raw(n_probes=1, record_length=rec_len)
        phi_2 = qual_mod.compute_probe_length_phi_raw(n_probes=2, record_length=rec_len)
        assert phi_1 <= 1.00 + 1e-12
        assert phi_2 == pytest.approx(1.20)
        assert phi_2 > phi_1, f"Non-monotonicity at rec_len={rec_len}: phi(1)={phi_1}, phi(2)={phi_2}"

    def test_aud106_female_chry_cn0_returns_none(self):
        # 46,XX female chrY CN=0 is the normal biological reference state -> MUST return None!
        div_f_y0 = qual_mod.compute_gatk_divisor(
            n_probes=10, cn=0, is_explicit_del=False, is_explicit_dup=False,
            is_sex_chrom=True, sample_sex="F", chrom="chrY",
        )
        assert div_f_y0 is None
        # Autosomal CN=0 homozygous deletion MUST return valid unified divisor (not None)
        div_auto_0 = qual_mod.compute_gatk_divisor(
            n_probes=10, cn=0, is_explicit_del=False, is_explicit_dup=False,
            is_sex_chrom=False, sample_sex="F", chrom="chr1",
        )
        assert div_auto_0 == pytest.approx(50.0)


# =============================================================================
# 13. AUD-082: EXACT HALF-OPEN INTERVAL INDEX
# =============================================================================

class TestAud082IntervalIndex:
    def test_nested_baits_large_spans_and_abutting_exclusion(self):
        idx = interval_mod.IntervalIndex(
            [(100, 100_000), (200, 300), (200_000, 200_500)],
            payloads=["wide", "nested", "far"],
        )
        # Query inside the wide bait far beyond the nested bait (must NOT miss wide!)
        assert idx.query_payloads(50_000, 50_100) == ["wide"]
        assert idx.query_payloads(220, 250) == ["wide", "nested"]
        # Strictly abutting [100_000, 100_500) has 0 bp overlap with [100, 100_000)
        assert idx.query_payloads(100_000, 100_500) == []
        assert idx.count_overlaps(100_000, 100_500) == 0


# =============================================================================
# 14. CROSS-MODULE NEXTFLOW CONTRACT GUARDS
# =============================================================================

class TestCrossModuleNextflowContracts:
    def test_annotsv_db_value_channel_and_attrition_funnel_inputs(self):
        main_nf = "\n".join(
            [ (REPO_ROOT / "main.nf").read_text(encoding="utf-8") ] +
            [ p.read_text(encoding="utf-8") for p in sorted((REPO_ROOT / "subworkflows").glob("*.nf")) ]
        )
        # AnnotSV DB must be reusable value channels (no 1-item queue exhaustion)
        assert "Channel.value(file(params.annotsv_db))" in main_nf
        assert "DOWNLOAD_ANNOTSV_DB.out.db_dir.first()" in main_nf
        assert "Channel.fromPath(params.annotsv_db)" not in main_nf
        # GENERATE_ATTRITION_FUNNEL must receive ASSESS_CALLSET_QUALITY_METRICS.out.summary_file
        assert "all_stage_reports" in main_nf or "ASSESS_CALLSET_QUALITY_METRICS.out.summary_file" in main_nf
        assert "GENERATE_ATTRITION_FUNNEL(comp_reports_ch.collect())" not in main_nf

    def test_cnvkit_cnr_emit_and_10_tuple_feature_inputs(self):
        cnvkit_nf = (REPO_ROOT / "modules" / "callers" / "modules-cnvkit.nf").read_text(encoding="utf-8")
        main_nf = (REPO_ROOT / "main.nf").read_text(encoding="utf-8") + "\n" + (REPO_ROOT / "subworkflows" / "phase2_calling.nf").read_text(encoding="utf-8")
        vh = (REPO_ROOT / "modules" / "common" / "vcf_helpers.nf").read_text(encoding="utf-8")
        assert re.search(r"(?:emit:\s*cnr|\bcnr\s*=\s*CALL_CNV\.out\.results)", cnvkit_nf)
        assert "CNVKIT.out.cnr" in main_nf
        # build_feature_inputs returns a 10-element tuple ending with cov_f
        assert re.search(r"return\s*\[\s*sample_id\s*,\s*merged_vcf\s*,\s*collapsed_vcf_f\s*,[^]]*cov_f\s*\]", vh, re.DOTALL)

    def test_no_hardcoded_total_samples_or_permissive_max_af(self):
        nf_cfg = (REPO_ROOT / "nextflow.config").read_text(encoding="utf-8")
        af_nf = (REPO_ROOT / "modules" / "filters" / "allele-frequency-filters.nf").read_text(encoding="utf-8")
        assert re.search(r"total_samples\s*=\s*null", nf_cfg)
        assert re.search(r"max_af\s*=\s*0\.01\b", nf_cfg)
        assert re.search(r"params\.total_samples\s*=\s*null", af_nf)
        assert re.search(r"params\.max_af\s*=\s*0\.01\b", af_nf)
