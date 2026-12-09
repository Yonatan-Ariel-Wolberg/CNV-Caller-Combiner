#!/usr/bin/env python3
"""
Unit and regression tests for the forensic doctoral audit mathematical &
algorithmic remediations in CNV-Caller-Combiner:

  1. Equation 3.8 Sex & Ploidy Classifier (bin/infer_sex_and_ploidy.py):
     - Target-footprint normalisation (L_c^target) restores euploid 46,XX females
       to R_X ~ 1.00 across RefSeq/Twist, Agilent/Sanger, and Legacy capture kits.
     - Explicit upper-bound aneuploidy decision gates classify all six core
       karyotypes (46,XX, 46,XY, 45,X, 47,XXX, 47,XYY, 47,XXY) plus 48,XXXY/48,XXYY.
  2. Appendix F Quality Score Normaliser (bin/normalise_cnv_caller_quality_scores.py):
     - Eliminates GATK-gCNV 8-fold penalty against CN=0 homozygous deletions
       (CN=0 >= CN=1 and CN=0 >= DUP for identical raw QS and NP).
     - Aligns ExomeDepth baseline divisor T = 10.0 with its BF >= 10 balanced gate.
     - C^1-smooth, strictly monotonic probe-length harmonisation eliminates the
       legacy 2x discontinuous cliff at QUAL_base = 100.0 while preserving PASS calls.
  3. Equation 7.2 Adaptive Cohort IAF Filter (bin/filter_rare_cnvs.py):
     - Globally monotonic non-decreasing carrier ceiling K_allowed(N) across
       N in [1, 1000] (eliminating the N=99 -> 100 step-down cliff and N-collapse).
     - Unaffected parental control baseline (--control-samples / --pedigree) with
       multiplex-family deduplication retains recurrent pathogenic 22q11.2del
       (carried by 8/505 affected probands, 0/736 unaffected parents) while
       excluding common benign African polymorphisms (>7/736 parents).
     - Sex-stratified non-PAR allosomal allele number calibration (Eq. 7.3).
"""

import importlib.util
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pysam
import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
BIN_DIR = REPO_ROOT / "bin"


def _load_bin_module(module_name, filename):
    spec = importlib.util.spec_from_file_location(module_name, BIN_DIR / filename)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


sex_mod = _load_bin_module("infer_sex_and_ploidy", "infer_sex_and_ploidy.py")
qual_mod = _load_bin_module("normalise_cnv_caller_quality_scores", "normalise_cnv_caller_quality_scores.py")
iaf_mod = _load_bin_module("filter_rare_cnvs", "filter_rare_cnvs.py")


# =============================================================================
# 1. EQUATION 3.8: SEX & PLOIDY CLASSIFIER
# =============================================================================

# GRCh38 autosomal and allosomal reference contig lengths (bp)
GRCH38_AUTO_CONTIG_BP = 2_875_001_522
GRCH38_CHRX_CONTIG_BP = 156_040_895
GRCH38_CHRY_CONTIG_BP = 57_227_415

# Realistic capture target footprints (non-PAR) across 3 WES chemistry profiles:
#   - Twist / RefSeq Core (~33 Mb auto, high on-target specificity 95%)
#   - Agilent / Sanger (empirical probes_sanger.bed non-PAR shares: X=3.603%, Y=0.1355%)
#   - Legacy WES kit (~25% off-target genomic background, f_on = 0.75)
CAPTURE_PROFILES = {
    "twist": {
        "auto_target": 33_000_000,
        "x_target": 1_303_500,   # 3.95% of auto target (< 5.43% whole-contig)
        "y_target": 46_200,      # 0.14% of auto target
        "f_on": 0.95,
    },
    "agilent": {
        "auto_target": 86_246_686,
        "x_target": 3_107_639,   # exact probes_sanger.bed non-PAR chrX (3.603%)
        "y_target": 116_831,     # exact probes_sanger.bed non-PAR chrY (0.1355%)
        "f_on": 0.90,
    },
    "legacy": {
        "auto_target": 50_000_000,
        "x_target": 1_900_000,   # 3.80% of auto target
        "y_target": 85_000,      # 0.17% of auto target
        "f_on": 0.75,            # 25% off-target genomic background
    },
}

KARYOTYPE_DOSAGES = {
    "46,XX": (2, 0, "FEMALE", "46,XX", False),
    "46,XY": (1, 1, "MALE", "46,XY", False),
    "45,X": (1, 0, "FEMALE", "45,X (Turner)", True),
    "47,XXX": (3, 0, "FEMALE", "47,XXX (Triple-X)", True),
    "47,XYY": (1, 2, "MALE", "47,XYY (Jacob's)", True),
    "47,XXY": (2, 1, "MALE", "47,XXY (Klinefelter)", True),
}


def _simulate_wes_idxstats(profile, n_x_copies, n_y_copies, total_auto_reads=40_000_000):
    """
    Simulate realistic WES idxstats contig counts combining on-target reads
    (proportional to L_c^target * ploidy/2) and off-target background reads
    (proportional to L_c^contig * ploidy/2).
    """
    f_on = profile["f_on"]
    f_off = 1.0 - f_on

    auto_t = profile["auto_target"]
    x_t = profile["x_target"]
    y_t = profile["y_target"]

    # Distribute autosomal reads evenly across chr1..chr22
    contig_data = {}
    footprints = {}
    for i in range(1, 23):
        key = f"chr{i}"
        contig_data[key] = {
            "length": GRCH38_AUTO_CONTIG_BP // 22,
            "mapped": total_auto_reads // 22,
        }
        footprints[str(i)] = auto_t // 22

    # Expected reads relative to diploid autosomes
    auto_on = total_auto_reads * f_on
    auto_off = total_auto_reads * f_off

    x_on = auto_on * (x_t / auto_t) * (n_x_copies / 2.0)
    x_off = auto_off * (GRCH38_CHRX_CONTIG_BP / GRCH38_AUTO_CONTIG_BP) * (n_x_copies / 2.0)
    # Tiny cross-mapping floor on Y for females (0.005 * male on-target)
    if n_y_copies == 0:
        y_reads = int(round(auto_on * (y_t / auto_t) * 0.004))
    else:
        y_on = auto_on * (y_t / auto_t) * (n_y_copies / 2.0)
        y_off = auto_off * (GRCH38_CHRY_CONTIG_BP / GRCH38_AUTO_CONTIG_BP) * (n_y_copies / 2.0)
        y_reads = int(round(y_on + y_off))

    contig_data["chrX"] = {"length": GRCH38_CHRX_CONTIG_BP, "mapped": int(round(x_on + x_off))}
    contig_data["chrY"] = {"length": GRCH38_CHRY_CONTIG_BP, "mapped": y_reads}
    footprints["X"] = x_t
    footprints["Y"] = y_t
    return contig_data, footprints


class TestEquation38SexPloidyClassifier:
    """Verify Equation 3.8 target-footprint normalisation and upper aneuploidy gates."""

    @pytest.mark.parametrize("kit_name", ["twist", "agilent", "legacy"])
    @pytest.mark.parametrize("karyo_key", list(KARYOTYPE_DOSAGES.keys()))
    def test_all_six_karyotypes_across_three_capture_profiles(self, kit_name, karyo_key):
        profile = CAPTURE_PROFILES[kit_name]
        nx, ny, exp_sex, exp_karyo, exp_aneu = KARYOTYPE_DOSAGES[karyo_key]
        contig_data, footprints = _simulate_wes_idxstats(profile, nx, ny)

        res = sex_mod.infer_sample_sex(
            contig_data=contig_data,
            sample_id=f"SIM_{kit_name}_{karyo_key}",
            target_footprints=footprints,
            on_target_fraction=profile["f_on"],
        )
        assert res["inferred_sex"] == exp_sex
        assert res["karyotype"] == exp_karyo
        assert res["aneuploidy_flag"] is exp_aneu

        if karyo_key == "46,XX":
            assert 0.95 <= res["chrX_ratio"] <= 1.05
            assert res["chrY_ratio"] <= 0.05
        elif karyo_key == "46,XY":
            assert 0.45 <= res["chrX_ratio"] <= 0.55
            assert 0.45 <= res["chrY_ratio"] <= 0.55
        elif karyo_key == "47,XXX":
            assert res["chrX_ratio"] > 1.25
            assert res["chrY_ratio"] <= 0.05
        elif karyo_key == "47,XYY":
            assert res["chrY_ratio"] > 0.75

    @pytest.mark.parametrize("kit_name", ["twist", "agilent"])
    def test_legacy_whole_contig_bug_fixed_for_euploid_xx(self, kit_name):
        """
        Confirm that whole-contig normalisation pushes euploid 46,XX females
        below 0.75 (into Putative Turner 45,X) on Twist and Agilent kits, while
        target-footprint normalisation restores R_X == 1.00 cleanly.
        """
        profile = CAPTURE_PROFILES[kit_name]
        contig_data, footprints = _simulate_wes_idxstats(profile, n_x_copies=2, n_y_copies=0)

        # Legacy buggy mode (no target_footprints => whole-contig lengths)
        rx_old, _ry_old, _ = sex_mod.compute_allosomal_ratios(contig_data, target_footprints=None)
        assert rx_old < 0.75, f"Expected whole-contig bug Rx < 0.75 on {kit_name}, got {rx_old}"

        # Remediated target-footprint mode (Eq. 3.8)
        res_new = sex_mod.infer_sample_sex(
            contig_data,
            sample_id=f"XX_{kit_name}",
            target_footprints=footprints,
            on_target_fraction=profile["f_on"],
        )
        assert abs(res_new["chrX_ratio"] - 1.0) < 0.02
        assert res_new["karyotype"] == "46,XX"
        assert res_new["aneuploidy_flag"] is False

    def test_pure_on_target_bedcov_all_kits_exact(self, tmp_path):
        """Direct bedcov / per_probe_depth.txt parsing yields exact 1.00/0.50/1.50 ratios."""
        # Create synthetic bedcov files for 46,XX, 47,XXX, 47,XYY (including PAR intervals that must be excluded)
        cases = [
            ("SAMPLE_XX", 100.0, 0.2, "46,XX"),
            ("SAMPLE_XXX", 150.0, 0.2, "47,XXX (Triple-X)"),
            ("SAMPLE_XYY", 50.0, 100.0, "47,XYY (Jacob's)"),
            ("SAMPLE_XXY", 100.0, 50.0, "47,XXY (Klinefelter)"),
            ("SAMPLE_X0", 50.0, 0.2, "45,X (Turner)"),
        ]
        for sid, x_depth, y_depth, exp_karyo in cases:
            fp = tmp_path / f"{sid}.per_probe_depth.txt"
            with open(fp, "w", encoding="utf-8") as fh:
                fh.write("Chr\tStart\tEnd\tProbe_ID\tTotal_Per_Base_Depth\tAverage_Probe_Depth\n")
                # Autosomes at 100x
                for c in range(1, 23):
                    fh.write(f"chr{c}\t100000\t101000\tP{c}\t100000\t100.0\n")
                # PAR1 on chrX (diploid 100x even in males/Turner — must be excluded!)
                fh.write("chrX\t500000\t501000\tPAR1_X\t100000\t100.0\n")
                # Non-PAR chrX
                fh.write(f"chrX\t50000000\t50001000\tNONPAR_X\t{int(x_depth * 1000)}\t{x_depth}\n")
                # Non-PAR chrY
                fh.write(f"chrY\t15000000\t15001000\tNONPAR_Y\t{int(y_depth * 1000)}\t{y_depth}\n")

            cd = sex_mod.parse_bedcov_or_probe_depth(fp, exclude_par=True)
            res = sex_mod.infer_sample_sex(cd, sid)
            assert res["karyotype"] == exp_karyo

    def test_bed_footprint_merges_overlapping_baits_and_excludes_par(self, tmp_path):
        bed = tmp_path / "targets.bed"
        bed.write_text(
            "chr1\t100\t300\n"
            "chr1\t200\t400\n"          # overlaps [100,300) -> merged len = 300
            "chrX\t100000\t100500\n"    # inside PAR1 -> excluded
            "chrX\t50000000\t50001000\n"  # non-PAR -> 1000 bp
            "chrY\t15000000\t15000500\n", # non-PAR -> 500 bp
            encoding="utf-8",
        )
        fp = sex_mod.parse_target_bed_footprints(bed, exclude_par=True)
        assert fp["1"] == 300
        assert fp["X"] == 1000
        assert fp["Y"] == 500

    @pytest.mark.parametrize("on_target_fraction", [1.0, 0.80])
    def test_missing_chry_target_footprint_returns_unknown_not_turner(self, on_target_fraction):
        """A 46,XY male on a chrY-free panel BED must return UNKNOWN, never 45,X (Turner)."""
        profile = CAPTURE_PROFILES["twist"]
        contig_data, footprints = _simulate_wes_idxstats(profile, n_x_copies=1, n_y_copies=0)
        footprints_no_y = {k: v for k, v in footprints.items() if k != "Y"}

        rx, ry, valid = sex_mod.compute_allosomal_ratios(
            contig_data,
            target_footprints=footprints_no_y,
            on_target_fraction=on_target_fraction,
        )
        assert valid is False
        assert rx == 0.0 and ry == 0.0

        res = sex_mod.infer_sample_sex(
            contig_data,
            sample_id="MALE_NO_Y_BED",
            target_footprints=footprints_no_y,
            on_target_fraction=on_target_fraction,
        )
        assert res["inferred_sex"] == "UNKNOWN"
        assert res["karyotype"] == "UNKNOWN"

    def test_missing_chrx_target_or_bedcov_chry_returns_unknown(self):
        """Zero chrX target footprint or absent chrY contig in bedcov must return valid=False."""
        profile = CAPTURE_PROFILES["agilent"]
        contig_data, footprints = _simulate_wes_idxstats(profile, n_x_copies=2, n_y_copies=0)
        footprints_no_x = {k: v for k, v in footprints.items() if k != "X"}
        assert sex_mod.compute_allosomal_ratios(contig_data, target_footprints=footprints_no_x) == (0.0, 0.0, False)

        bedcov_no_y = {k: v for k, v in contig_data.items() if k not in ("Y", "chrY", "CHRY")}
        assert sex_mod.compute_allosomal_ratios(bedcov_no_y, target_footprints=None) == (0.0, 0.0, False)

        # Female with zero chrY reads but positive chrY footprint remains valid 46,XX
        res_xx = sex_mod.infer_sample_sex(
            contig_data,
            sample_id="FEMALE_ZERO_Y_READS",
            target_footprints=footprints,
            on_target_fraction=1.0,
        )
        assert res_xx["karyotype"] == "46,XX"

    def test_cli_end_to_end_with_target_bed(self, tmp_path):
        bed = tmp_path / "kit.bed"
        bed.write_text(
            "".join(f"chr{i}\t100000\t101000\n" for i in range(1, 23))
            + "chrX\t50000000\t50001000\n"
            + "chrY\t15000000\t15000200\n",
            encoding="utf-8",
        )
        idx = tmp_path / "TEST_47XXX.idxstats"
        idx.write_text(
            "".join(f"chr{i}\t100000000\t100000\t0\n" for i in range(1, 23))
            + "chrX\t156040895\t150000\t0\n"  # 1.5x per target bp -> 47,XXX
            + "chrY\t57227415\t10\t0\n",
            encoding="utf-8",
        )
        out_tsv = tmp_path / "sex.tsv"
        clamms_tsv = tmp_path / "clamms.tsv"
        cmd = [
            sys.executable,
            str(BIN_DIR / "infer_sex_and_ploidy.py"),
            "--idxstats-files", str(idx),
            "--target-bed", str(bed),
            "--output-tsv", str(out_tsv),
            "--clamms-sexinfo", str(clamms_tsv),
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
        assert proc.returncode == 0
        df = pd.read_csv(out_tsv, sep="\t")
        assert df.loc[0, "Karyotype"] == "47,XXX (Triple-X)"
        assert df.loc[0, "InferredSex"] == "FEMALE"


# =============================================================================
# 2. APPENDIX F: QUALITY SCORE NORMALISER
# =============================================================================

def _write_minimal_vcf(path, caller_tag, records):
    """Write a minimal valid VCF for testing standardize_cnv_qual end-to-end."""
    header_lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=248956422>",
        "##contig=<ID=chrX,length=156040895>",
        '##ALT=<ID=DEL,Description="Deletion">',
        '##ALT=<ID=DUP,Description="Duplication">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">',
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">',
        '##FORMAT=<ID=QS,Number=1,Type=Float,Description="GATK-gCNV Quality Score">',
        '##FORMAT=<ID=NP,Number=1,Type=Integer,Description="Number of points">',
        '##FORMAT=<ID=BF,Number=1,Type=Float,Description="ExomeDepth Bayes Factor">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1",
    ]
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(header_lines) + "\n")
        for rec in records:
            fh.write("\t".join(map(str, rec)) + "\n")


class TestAppendixFQualityNormaliser:
    """Verify GATK-gCNV CN=0 parity, ExomeDepth T=10.0, and C^1-smooth Phi(q)."""

    @pytest.mark.parametrize("qs", [50.0, 100.0, 200.0, 300.0, 400.0, 600.0])
    @pytest.mark.parametrize("np_val", [1, 3, 5, 10, 25, 100])
    def test_gatk_cn0_never_penalised_below_cn1_or_dup(self, qs, np_val):
        t_cn0 = qual_mod.compute_gatk_divisor(n_probes=np_val, cn=0, is_explicit_del=True)
        t_cn1 = qual_mod.compute_gatk_divisor(n_probes=np_val, cn=1, is_explicit_del=True)
        t_dup = qual_mod.compute_gatk_divisor(n_probes=np_val, cn=3, is_explicit_dup=True)

        q_cn0 = min(1000.0, 100.0 * (qs / t_cn0))
        q_cn1 = min(1000.0, 100.0 * (qs / t_cn1))
        q_dup = min(1000.0, 100.0 * (qs / t_dup))

        assert q_cn0 >= q_cn1, f"CN=0 ({q_cn0}) penalised below CN=1 ({q_cn1})!"
        assert q_cn0 >= q_dup, f"CN=0 ({q_cn0}) penalised below DUP ({q_dup})!"

    def test_gatk_vcf_end_to_end_and_sex_aware_ref_exclusion(self, tmp_path):
        in_vcf = tmp_path / "gatk_in.vcf"
        out_vcf = tmp_path / "gatk_out.vcf"
        sex_tsv = tmp_path / "sex.tsv"
        sex_tsv.write_text("SAMPLE1\tF\n", encoding="utf-8")

        _write_minimal_vcf(
            in_vcf,
            "GATK",
            [
                # CN=0 homozygous DEL (QS=300, NP=5) -> must NOT be penalised (600.0, not 75.0!)
                ("chr1", 10000, "DEL_CN0", "N", "<DEL>", ".", "PASS", "END=15000;SVTYPE=DEL", "GT:CN:QS:NP", "1/1:0:300:5"),
                # CN=1 heterozygous DEL (QS=300, NP=5) -> 600.0
                ("chr1", 20000, "DEL_CN1", "N", "<DEL>", ".", "PASS", "END=25000;SVTYPE=DEL", "GT:CN:QS:NP", "0/1:1:300:5"),
                # DUP (QS=300, NP=5) -> 600.0
                ("chr1", 30000, "DUP_CN3", "N", "<DUP>", ".", "PASS", "END=35000;SVTYPE=DUP", "GT:CN:QS:NP", "0/1:3:300:5"),
                # Female chrX reference segment (ALT=., CN=2) -> must remain None
                ("chrX", 40000, "REF_X", "N", ".", ".", "PASS", "END=45000", "GT:CN:QS:NP", "0/0:2:500:5"),
            ],
        )
        qual_mod.standardize_cnv_qual(str(in_vcf), str(out_vcf), caller="GATK", sexinfo=str(sex_tsv))
        quals = {}
        with pysam.VariantFile(str(out_vcf)) as vf:
            for rec in vf:
                quals[rec.id] = rec.qual

        assert quals["DEL_CN0"] == pytest.approx(600.0)
        assert quals["DEL_CN0"] >= quals["DEL_CN1"]
        assert quals["DEL_CN0"] >= quals["DUP_CN3"]
        assert quals["REF_X"] is None

    def test_exomedepth_baseline_aligned_to_bf10(self, tmp_path):
        in_vcf = tmp_path / "ed_in.vcf"
        out_vcf = tmp_path / "ed_out.vcf"
        _write_minimal_vcf(
            in_vcf,
            "EXOMEDEPTH",
            [
                ("chr1", 10000, "ED_BF10", "N", "<DEL>", ".", "PASS", "END=11000;SVTYPE=DEL", "GT:BF:NP", "0/1:10.0:2"),
                ("chr1", 20000, "ED_BF50", "N", "<DEL>", ".", "PASS", "END=25000;SVTYPE=DEL", "GT:BF:NP", "0/1:50.0:4"),
                ("chr1", 30000, "ED_BF200", "N", "<DEL>", ".", "PASS", "END=35000;SVTYPE=DEL", "GT:BF:NP", "0/1:200.0:10"),
            ],
        )
        qual_mod.standardize_cnv_qual(str(in_vcf), str(out_vcf), caller="EXOMEDEPTH")
        quals = {}
        with pysam.VariantFile(str(out_vcf)) as vf:
            for rec in vf:
                quals[rec.id] = rec.qual

        assert quals["ED_BF10"] == pytest.approx(100.0), "BF=10.0 must anchor to QUAL_base=100.0!"
        assert quals["ED_BF50"] == pytest.approx(500.0)
        assert quals["ED_BF200"] == pytest.approx(1000.0)

    @pytest.mark.parametrize("n_probes,rec_len", [(1, 75), (1, 150), (1, 300), (2, 400), (4, 1200), (30, 50000)])
    def test_probe_harmonisation_continuity_monotonicity_and_c1_at_100(self, n_probes, rec_len):
        # 1. Global monotonicity across dense grid [0, 1000]
        grid = [i * 0.5 for i in range(0, 2001)]
        vals = [qual_mod.apply_probe_length_harmonisation(q, n_probes, rec_len)[0] for q in grid]
        for a, b in zip(vals, vals[1:]):
            assert b >= a - 1e-12, f"Non-monotonic drop detected: {a} -> {b}"

        # 2. Exact continuity at QUAL_base = 100.0 (zero 2x cliff!)
        eps = 1e-4
        q_minus, _, phi_raw = qual_mod.apply_probe_length_harmonisation(100.0 - eps, n_probes, rec_len)
        q_at, _, _ = qual_mod.apply_probe_length_harmonisation(100.0, n_probes, rec_len)
        q_plus, _, _ = qual_mod.apply_probe_length_harmonisation(100.0 + eps, n_probes, rec_len)

        assert abs(q_at - q_minus) < 0.01, f"Discontinuity left of 100: {q_minus} vs {q_at}"
        assert abs(q_plus - q_at) < 0.01, f"Discontinuity right of 100: {q_at} vs {q_plus}"

        # 3. C^1 derivative continuity at q = 100 when phi_raw < 1.0
        if phi_raw < 1.0:
            left_deriv = (q_at - q_minus) / eps
            right_deriv = (q_plus - q_at) / eps
            assert left_deriv == pytest.approx(1.0, abs=1e-3)
            assert right_deriv == pytest.approx(1.0, abs=1e-3)

        # 4. PASS-preservation for threshold-passing focal calls
        assert q_at >= 100.0

    def test_probe_harmonisation_monotonic_in_probe_count(self):
        for q in [20.0, 50.0, 99.0, 100.0, 250.0]:
            scores = [qual_mod.apply_probe_length_harmonisation(q, n_p, 150 * n_p)[0] for n_p in [1, 2, 3, 5, 10, 32]]
            for a, b in zip(scores, scores[1:]):
                assert b >= a - 1e-12

    def test_probe_harmonisation_bounded_non_saturating_multi_exon_dynamic_range(self):
        """
        Verify Phi_raw <= 2.00 prevents intronic-span saturation: passing multi-exon
        CNVs with moderate confidence (q=150 vs q=350 across 10 probes / 50 kb span)
        must preserve distinct dynamic range strictly below the 1000.0 ceiling.
        """
        q150, phi150, raw150 = qual_mod.apply_probe_length_harmonisation(150.0, n_probes=10, record_length=50_000)
        q350, phi350, raw350 = qual_mod.apply_probe_length_harmonisation(350.0, n_probes=10, record_length=50_000)
        _, _, raw_huge = qual_mod.apply_probe_length_harmonisation(100.0, n_probes=500, record_length=5_000_000)
        assert 1.0 < raw150 <= 2.0
        assert raw_huge == pytest.approx(2.0)
        assert 150.0 < q150 < q350 < 1000.0, f"Dynamic range collapsed: q150={q150}, q350={q350}"

    def test_bcftools_targets_overlap_remediations_present_in_nf_modules(self):
        """Guard against regression of GATK-gCNV -T point-overlap loss and Stage 13 spatial leakage (AUD-039)."""
        qf = (REPO_ROOT / "modules" / "filters" / "quality-filters.nf").read_text(encoding="utf-8")
        af = (REPO_ROOT / "modules" / "filters" / "allele-frequency-filters.nf").read_text(encoding="utf-8")
        assert (
            'bcftools view -T "${probes_bed}" --targets-overlap 1' in qf
            or 'bcftools view -T probes_norm.bed --targets-overlap 1' in qf
        )
        assert "--filter-vcf-in" in af
        assert "bcftools view -R regions.bed.gz" not in af
        assert "bcftools view -T regions.bed.gz --targets-overlap 1" not in af


# =============================================================================
# 3. EQUATION 7.2: ADAPTIVE COHORT IAF FILTER (UNAFFECTED PARENTS & MONOTONICITY)
# =============================================================================

class TestEquation72AdaptiveIAFFilter:
    """Verify monotonicity across N in [1, 1000], parental baseline, and 22q11.2del retention."""

    @pytest.mark.parametrize("max_af", [0.005, 0.01, 0.05])
    def test_k_allowed_strictly_monotonic_non_decreasing_no_n99_cliff(self, max_af):
        vals = [iaf_mod.compute_max_allowed_carriers(n, max_af=max_af) for n in range(1, 1001)]
        # Non-collapsing floor >= 1 everywhere
        assert min(vals) >= 1
        # Monotonic non-decreasing everywhere (especially N=99 -> N=100!)
        for n in range(1, 1000):
            assert vals[n] >= vals[n - 1], (
                f"Monotonicity violation at N={n}->{n+1} (alpha={max_af}): {vals[n-1]} -> {vals[n]}"
            )
        # Verify N=99 -> 100 explicitly
        assert iaf_mod.compute_max_allowed_carriers(100, max_af=max_af) >= iaf_mod.compute_max_allowed_carriers(99, max_af=max_af)

    def test_ddd_africa_736_parent_calibration_and_allosomal_an(self):
        # 736 unaffected DDD-Africa parents (477 mothers + 259 fathers)
        assert iaf_mod.compute_max_allowed_carriers(736, max_af=0.01) == 7
        assert iaf_mod.compute_allosomal_an("chr1", 100000, 200000, n_ref=736, n_males=259, n_females=477) == 1472
        assert iaf_mod.compute_allosomal_an("chrX", 50000000, 50100000, n_ref=736, n_males=259, n_females=477) == 1213
        assert iaf_mod.compute_allosomal_an("chrY", 15000000, 15100000, n_ref=736, n_males=259, n_females=477) == 259
        # PAR1 on chrX remains diploid 2*N = 1472
        assert iaf_mod.compute_allosomal_an("chrX", 500000, 600000, n_ref=736, n_males=259, n_females=477) == 1472

    def test_22q11_2del_retained_and_common_polymorphism_excluded_under_parental_baseline(self):
        """
        Simulate DDD-Africa (N_probands = 505, N_ctrl = 736 unaffected parents):
          - 22q11.2del carried by 8 affected probands (0 unaffected parents) -> MUST PASS_RARE!
          - Common African CNP carried by 12 unaffected parents + 3 probands -> MUST EXCLUDE!
          - Multiplex-family variant carried by 4 unaffected relatives in 1 family + 5 unrelated
            parents (6 independent control families <= 7) -> MUST PASS when deduplicated!
        """
        rows = []
        # 1. Recurrent pathogenic 22q11.2del in 8 affected probands (K_proband=8 > 5, K_ctrl=0)
        for i in range(1, 9):
            rows.append(("chr22", 18900000, 21460000, "DEL", f"PROBAND_{i:03d}", "0/1"))

        # 2. Common benign African polymorphism in 12 unaffected parents + 3 probands
        for i in range(1, 13):
            rows.append(("chr8", 7100000, 7600000, "DUP", f"PARENT_{i:03d}", "0/1"))
        for i in range(1, 4):
            rows.append(("chr8", 7100000, 7600000, "DUP", f"PROBAND_{i:03d}", "0/1"))

        # 3. Multiplex-family variant: 4 unaffected relatives in FAM_MP1 + 5 unrelated parents (6 families <= 7, 9 people > 7)
        for rel in ["MP1_MOTHER", "MP1_FATHER", "MP1_AUNT", "MP1_UNCLE"]:
            rows.append(("chr16", 29600000, 30200000, "DEL", rel, "0/1"))
        for i in range(20, 25):
            rows.append(("chr16", 29600000, 30200000, "DEL", f"PARENT_{i:03d}", "0/1"))
        rows.append(("chr16", 29600000, 30200000, "DEL", "PROBAND_050", "0/1"))

        df = pd.DataFrame(rows, columns=["CHROM", "POS", "END", "SVTYPE", "SAMPLE", "GT"])

        # Construct 736 unaffected parents (477 mothers, 259 fathers)
        controls = {f"PARENT_{i:03d}" for i in range(1, 733)} | {"MP1_MOTHER", "MP1_FATHER", "MP1_AUNT", "MP1_UNCLE"}
        sample_to_family = {f"PARENT_{i:03d}": f"FAM_{i:03d}" for i in range(1, 733)}
        for rel in ["MP1_MOTHER", "MP1_FATHER", "MP1_AUNT", "MP1_UNCLE"]:
            sample_to_family[rel] = "FAM_MP1"

        passed, excluded, annotated = iaf_mod.filter_cohort_cnvs(
            df=df,
            total_samples=505 + 736,
            max_af=0.01,
            control_samples=controls,
            total_control_samples=736,
            sample_to_family=sample_to_family,
            deduplicate_families=True,
        )

        # 1. All 8 affected 22q11.2del probands MUST survive!
        del22 = passed[passed["CHROM"] == "chr22"]
        assert len(del22) == 8, f"Expected all 8 22q11.2del probands retained, got {len(del22)}"
        assert (del22["CTRL_CARRIER_COUNT"] == 0).all()
        assert (del22["PROBAND_CARRIER_COUNT"] == 8).all()

        # 2. Common African polymorphism (12/736 parents > 7) MUST be excluded!
        chr8_pass = passed[passed["CHROM"] == "chr8"]
        chr8_excl = excluded[excluded["CHROM"] == "chr8"]
        assert len(chr8_pass) == 0
        assert len(chr8_excl) == 15
        assert (chr8_excl["FILTER_STATUS"] == "EXCLUDED_INTERNAL_AF").all()

        # 3. Multiplex-family variant (6 independent control families <= 7) MUST survive!
        chr16_pass = passed[passed["CHROM"] == "chr16"]
        assert len(chr16_pass) == 10
        assert (chr16_pass["CTRL_CARRIER_COUNT"] == 6).all()

    def test_allosomal_sex_stratified_gating_and_pedigree_cli(self, tmp_path):
        """
        Verify CLI --pedigree integration:
          - Retains 22q11.2del in 8 affected probands (PHENO=2) with 0 unaffected parents (PHENO=1).
          - Excludes a non-PAR chrY polymorphism seen in 4/259 fathers (4/259 = 1.54% > 1.0%,
            exceeding sex-stratified AN_Y = 259 cap K_allowed(259)=2, even though 4/1472=0.27%).
        """
        ped_path = tmp_path / "ddd_africa.ped"
        ped_lines = []
        # 259 unaffected fathers (SEX=1, PHENO=1) + 477 unaffected mothers (SEX=2, PHENO=1)
        for i in range(1, 260):
            ped_lines.append(f"FAM_F{i}\tDAD_{i}\t0\t0\t1\t1\n")
        for i in range(1, 478):
            ped_lines.append(f"FAM_M{i}\tMOM_{i}\t0\t0\t2\t1\n")
        # 10 affected probands (PHENO=2)
        for i in range(1, 11):
            ped_lines.append(f"FAM_P{i}\tPROB_{i}\t0\t0\t1\t2\n")
        ped_path.write_text("".join(ped_lines), encoding="utf-8")

        tsv_path = tmp_path / "cohort.tsv"
        tsv_lines = [
            f"chr22\t18900000\t21460000\tDEL\tPROB_{i}\t0/1\n" for i in range(1, 9)
        ] + [
            f"chrY\t15000000\t15200000\tDEL\tDAD_{i}\t1/1\n" for i in range(1, 5)
        ] + [
            "chrY\t15000000\t15200000\tDEL\tPROB_1\t1/1\n"
        ]
        tsv_path.write_text("".join(tsv_lines), encoding="utf-8")

        out_csv = tmp_path / "rare.csv"
        excl_csv = tmp_path / "excluded.csv"
        cmd = [
            sys.executable,
            str(BIN_DIR / "filter_rare_cnvs.py"),
            "--input-tsv", str(tsv_path),
            "--output-csv", str(out_csv),
            "--output-excluded-csv", str(excl_csv),
            "--total-samples", "1241",
            "--max-af", "0.01",
            "--pedigree", str(ped_path),
            "--total-control-samples", "736",
        ]
        subprocess.run(cmd, capture_output=True, text=True, check=True)

        rare_df = pd.read_csv(out_csv)
        excl_df = pd.read_csv(excl_csv)

        assert len(rare_df[rare_df["CHROM"] == "chr22"]) == 8
        assert len(rare_df[rare_df["CHROM"] == "chrY"]) == 0
        assert len(excl_df[excl_df["CHROM"] == "chrY"]) == 5
        assert (excl_df[excl_df["CHROM"] == "chrY"]["CTRL_AN"] == 259).all()


class TestTruvariIntraSampleConcordanceAnnotation:
    """Verify Truvari v5 CollapseId <-> MatchId concordance linking and k>=1 preservation."""

    def test_collapse_id_links_multi_caller_concordance_and_preserves_k1(self, tmp_path):
        merged_vcf = tmp_path / "SAMPLE1_truvari_merged.vcf"
        collapsed_vcf = tmp_path / "SAMPLE1_truvari_collapsed.vcf"
        out_vcf = tmp_path / "SAMPLE1.intra-sample-merged.vcf.gz"

        header_common = [
            "##fileformat=VCFv4.2",
            "##contig=<ID=chr1,length=248956422>",
            '##ALT=<ID=DEL,Description="Deletion">',
            '##ALT=<ID=DUP,Description="Duplication">',
            '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">',
            '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="SV length">',
            '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">',
            '##INFO=<ID=TOOL,Number=1,Type=String,Description="Calling tool">',
            '##INFO=<ID=NumCollapsed,Number=1,Type=Integer,Description="Number collapsed">',
            '##INFO=<ID=CollapseId,Number=1,Type=String,Description="Truvari CollapseId">',
            '##INFO=<ID=MatchId,Number=.,Type=String,Description="Truvari MatchId">',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
            '##FORMAT=<ID=OQ,Number=1,Type=Float,Description="Original Quality">',
            '##FORMAT=<ID=OAS,Number=1,Type=String,Description="Original Metric">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1",
        ]
        # Two records: one multi-caller (CollapseId=6.0 -> CLAMMS + EXOMEDEPTH + CANOES -> k=3),
        # and one singleton (k=1) that must be strictly conserved under k>=1 union merging.
        merged_vcf.write_text(
            "\n".join(
                header_common
                + [
                    "chr1\t89010769\t.\tN\t<DEL>\t420.0\tPASS\tEND=89012176;SVLEN=-1408;SVTYPE=DEL;TOOL=CLAMMS;NumCollapsed=2;CollapseId=6.0\tGT:OQ:OAS\t0/1:210.0:Q_SOME",
                    "chr1\t120541778\t.\tN\t<DUP>\t250.0\tPASS\tEND=120793934;SVLEN=252157;SVTYPE=DUP;TOOL=CANOES\tGT:OQ:OAS\t0/1:82.0:Q_SOME",
                ]
            )
            + "\n",
            encoding="utf-8",
        )
        collapsed_vcf.write_text(
            "\n".join(
                header_common
                + [
                    "chr1\t89010769\t.\tN\t<DEL>\t310.0\tPASS\tEND=89012176;SVLEN=-1408;SVTYPE=DEL;TOOL=EXOMEDEPTH;MatchId=6.0\tGT:OQ:OAS\t0/1:31.0:BF",
                    "chr1\t89010770\t.\tN\t<DEL>\t500.0\tPASS\tEND=89012176;SVLEN=-1407;SVTYPE=DEL;TOOL=CANOES;MatchId=6.0\tGT:OQ:OAS\t0/1:95.0:Q_SOME",
                ]
            )
            + "\n",
            encoding="utf-8",
        )

        cmd = [
            sys.executable,
            str(BIN_DIR / "annotate_intra_merged_vcf.py"),
            "--input-vcf", str(merged_vcf),
            "--output-vcf", str(out_vcf),
            "--sample-id", "SAMPLE1",
            "--collapsed-vcf", str(collapsed_vcf),
            "--merger-mode", "truvari",
        ]
        subprocess.run(cmd, capture_output=True, text=True, check=True)

        recs = list(pysam.VariantFile(str(out_vcf)))
        assert len(recs) == 2  # Both multi-caller (k=3) and singleton (k=1) strictly conserved

        r_multi, r_single = recs[0], recs[1]
        assert r_multi.info["NUM_TOOLS"] == 3
        assert set(r_multi.info["TOOLS"]) == {"CLAMMS", "EXOMEDEPTH", "CANOES"}
        s_multi = r_multi.samples["SAMPLE1"]
        assert s_multi["CONCORDANCE"] == 3
        assert s_multi["QS_CLAMMS"] == pytest.approx(420.0)
        assert s_multi["QS_EXOMEDEPTH"] == pytest.approx(310.0)
        assert s_multi["QS_CANOES"] == pytest.approx(500.0)
        assert s_multi["BEST_TOOL"] == "CANOES"

        assert r_single.info["NUM_TOOLS"] == 1
        assert set(r_single.info["TOOLS"]) == {"CANOES"}
        assert r_single.samples["SAMPLE1"]["CONCORDANCE"] == 1
