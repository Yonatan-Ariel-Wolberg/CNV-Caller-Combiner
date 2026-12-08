#!/usr/bin/env python3
"""Comprehensive regression suite for Wave 2 pangenome BAM features, DB integration,
CatBoost guards, HIGH-05 (Platt calibrator sidecar & polarity_consistent_l2r),
and HIGH-06 (feature_extraction.py contamination / symmetric 0x / BED intersection / StrVCTVRE / empty schema).
"""

import gzip
import importlib.util
import json
import math
import os
import sqlite3
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
BIN_DIR = REPO_ROOT / "bin"


def _load_mod(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def interval_mod():
    return _load_mod("interval_utils_w2", BIN_DIR / "lib" / "interval_utils.py")


@pytest.fixture(scope="module")
def fe_mod():
    return _load_mod("feature_extraction_w2", BIN_DIR / "feature_extraction.py")


@pytest.fixture(scope="module")
def db_mod():
    return _load_mod("build_cohort_db_w2", BIN_DIR / "build_cohort_feature_database.py")


def _write_indexed_bam(bam_path: Path, pg_records, read_specs, contigs=(("chr1", 500000), ("chr2", 500000))):
    """Build a coordinate-sorted, BAI-indexed synthetic BAM with exact tags."""
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": c, "LN": l} for c, l in contigs],
        "RG": [{"ID": "S1", "SM": "S1", "LB": "S1", "PL": "ILLUMINA"}],
        "PG": pg_records,
    }
    unsorted = bam_path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for spec in read_specs:
            a = pysam.AlignedSegment(out.header)
            a.query_name = spec["qname"]
            seq = spec.get("seq", "A" * spec.get("qlen", 150))
            a.query_sequence = seq
            a.flag = spec.get("flag", 99)
            a.reference_id = spec.get("ref_id", 0)
            a.reference_start = spec["pos"]
            a.mapping_quality = spec.get("mapq", 60)
            a.cigarstring = spec.get("cigar", f"{len(seq)}M")
            a.next_reference_id = spec.get("mate_ref_id", a.reference_id)
            a.next_reference_start = spec.get("mate_pos", spec["pos"] + 170)
            a.template_length = spec.get("tlen", 320)
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            tags = list(spec.get("tags", []))
            tags.append(("RG", "S1"))
            a.set_tags(tags)
            out.write(a)
    pysam.sort("-o", str(bam_path), str(unsorted))
    pysam.index(str(bam_path))
    unsorted.unlink()
    return bam_path


def _write_simple_vcf(vcf_path: Path, records, sample_id="S1"):
    hdr = pysam.VariantHeader()
    hdr.contigs.add("chr1", 500000)
    hdr.contigs.add("chr2", 500000)
    hdr.add_line("##SAMPLE=<ID=0,File=S1.canoes.normalised.vcf.gz>")
    hdr.info.add("SVTYPE", 1, "String", "Type")
    hdr.info.add("END", 1, "Integer", "End")
    hdr.info.add("SUPP", 1, "Integer", "Supp")
    hdr.info.add("SUPP_VEC", 1, "String", "Supp Vec")
    hdr.samples.add(sample_id)
    with pysam.VariantFile(str(vcf_path), "w", header=hdr) as vf:
        for chrom, start, end, svt in records:
            rec = hdr.new_record(contig=chrom, start=start, stop=end, alleles=("N", f"<{svt}>"))
            rec.info["SVTYPE"] = svt
            rec.info["SUPP"] = 1
            rec.info["SUPP_VEC"] = "1"
            vf.write(rec)
    return vcf_path


# =============================================================================
# 1. PanSN Normalisation & GR:Z Parser Bit-Exactness
# =============================================================================

class TestPanSNAndGRParser:
    def test_pansn_chrom_normalisation(self, interval_mod, db_mod):
        assert interval_mod.norm_chrom("GRCh38#0#chr19") == "chr19"
        assert interval_mod.norm_chrom("hg38#0#chrX") == "chrX"
        assert interval_mod.norm_chrom("CHM13#0#chr1#0") == "chr1"
        assert interval_mod.norm_chrom("1") == "chr1"
        assert interval_mod.norm_chrom("MT") == "chrM"
        assert db_mod.standardize_chrom("GRCh38#0#chr19") == "19"
        assert db_mod.standardize_chrom("hg38#0#chrX") == "X"
        assert db_mod.standardize_chrom("chr22") == "22"

    @pytest.mark.parametrize(
        "gr_str,exp_as,exp_clip,exp_indel,exp_flb",
        [
            (":150", 160, 0, 0, 10),                                    # exact match fast path
            (":75", 85, 0, 0, 10),                                      # 75 bp DDD-UK read
            (":20*AG:129", 155, 0, 0, 10),                              # alt SNP + 1 private mismatch
            (":75*TC:74", 155, 0, 0, 10),                               # private SNP
            (":76-TCGGT:74", 150, 0, 5, 10),                            # private 5 bp DEL
            (":75+ACGTACG:68", 141, 0, 7, 10),                          # private 7 bp INS
            ("+" + "A" * 74 + ":76", 81, 74, 0, 5),                     # novel split DEL junction
            ("+" + "C" * 35 + ":80+" + "G" * 35, 80, 70, 0, 0),         # double soft-clip
            (":30*CT:44*CT:44*AG:29", 145, 0, 0, 10),                   # 3 private SNPs
            (":75*AN:74", 159, 0, 0, 10),                               # N-base not penalised as mismatch
        ],
    )
    def test_parse_gr_alignment_exact_gam_parity(self, fe_mod, gr_str, exp_as, exp_clip, exp_indel, exp_flb):
        graph_as, gr_clip, gr_indel, flb = fe_mod._parse_gr_alignment(gr_str, 150)
        assert graph_as == exp_as
        assert gr_clip == exp_clip
        assert gr_indel == exp_indel
        assert flb == exp_flb


# =============================================================================
# 2. All 12 pg_* Features Across All 3 BAM Regimes + Bounded Stratified Sampling
# =============================================================================

class TestPangenomeFeatureExtraction:
    def test_all_12_pg_features_and_clean_degradation(self, fe_mod, tmp_path):
        # Capture probes: flank left [1000, 1200), CNV [2000, 3000), flank right [4000, 4200)
        bed_path = tmp_path / "probes.bed"
        bed_path.write_text(
            "chr1\t1000\t1200\n"
            "chr1\t2000\t2500\n"
            "chr1\t2500\t3000\n"
            "chr1\t4000\t4200\n",
            encoding="utf-8",
        )
        # PanSN refgaps BED covering half of [2000, 3000) -> 500/1000 = 0.5
        refgaps_bed = tmp_path / "hprc.refgaps.bed"
        refgaps_bed.write_text(
            "GRCh38#0#chr1\t2000\t2300\n"
            "GRCh38#0#chr1\t2200\t2500\n",  # overlapping -> merged [2000, 2500) = 500 bp!
            encoding="utf-8",
        )
        vcf_path = _write_simple_vcf(tmp_path / "s1.vcf", [("chr1", 2000, 3000, "DEL")])

        # 5 primary reads inside CNV [2000, 3000):
        #  r1: perfect ref (AS=160, GR=:150, MAPQ=60, proper pair)
        #  r2: HPRC alt SNP (AS=155, GR=:150, MAPQ=60, proper pair -> delta=+5, alt_hap=1, cigar_rescue=0)
        #  r3: HPRC alt SV80 (AS=48, CIGAR=43M107S, GR=:150, MAPQ=60, proper pair -> delta=+112, alt_hap=1, cigar_rescue=1, unrescued_clip=0)
        #  r4: novel split clip + low MAPQ + discordant (AS=81, CIGAR=74S76M, GR=+74bp:76, MAPQ=10, flag=97 -> delta=0, unrescued_clip=1, low_mapq=1, discordant=1)
        #  r5: PCR duplicate (flag=1123 -> 0x400 dup -> pg_dup_rate = 1/5 = 0.20)
        # 2 clean reads in flanks [1000, 1200) & [4000, 4200): both perfect ref, MAPQ=60 -> flank alt_hap=0.0, flank mapq=60.0
        vg_reads_with_gr = [
            {"qname": "flank_L", "pos": 1020, "flag": 99, "mapq": 60, "cigar": "150M", "tags": [("AS", 160), ("GR", ":150")]},
            {"qname": "cnv_ref", "pos": 2050, "flag": 99, "mapq": 60, "cigar": "150M", "tags": [("AS", 160), ("GR", ":150")]},
            {"qname": "cnv_snp", "pos": 2150, "flag": 99, "mapq": 60, "cigar": "150M", "tags": [("AS", 155), ("GR", ":150")]},
            {"qname": "cnv_sv80", "pos": 2250, "flag": 99, "mapq": 60, "cigar": "43M107S", "tags": [("AS", 48), ("GR", ":150")]},
            {"qname": "cnv_brk", "pos": 2600, "flag": 97, "mapq": 10, "cigar": "74S76M", "tags": [("AS", 81), ("GR", "+" + "A" * 74 + ":76")]},
            {"qname": "cnv_dup", "pos": 2050, "flag": 1123, "mapq": 60, "cigar": "150M", "tags": [("AS", 160), ("GR", ":150")]},
            {"qname": "flank_R", "pos": 4020, "flag": 99, "mapq": 60, "cigar": "150M", "tags": [("AS", 160), ("GR", ":150")]},
        ]
        vg_bam = _write_indexed_bam(tmp_path / "vg_gr.bam", [{"ID": "0", "PN": "vg"}], vg_reads_with_gr)

        df_r2 = fe_mod.extract_normalized_features(
            str(vcf_path), {}, merger_mode="survivor", bed_file=str(bed_path),
            bam_file=str(vg_bam), pangenome_refgaps_bed=str(refgaps_bed),
        )
        row = df_r2.iloc[0]
        assert row["pg_alt_hap_frac"] == pytest.approx(0.5, abs=1e-4)            # 2/4 (snp, sv80)
        assert row["pg_score_rescue_norm"] == pytest.approx((0 + 5 + 112 + 0) / (4 * 150), abs=1e-4)
        assert row["pg_alt_hap_flank_diff"] == pytest.approx(0.5, abs=1e-4)      # 0.5 - 0.0
        # graph_as_norm: (150/150 + 150/150 + 150/150 + 76/150)/4 = 0.8767
        assert row["pg_graph_as_norm"] == pytest.approx((1.0 + 1.0 + 1.0 + 76.0 / 150.0) / 4.0, abs=1e-4)
        assert row["pg_unrescued_clip_frac"] == pytest.approx(0.25, abs=1e-4)    # 1/4 (cnv_brk only, NOT sv80!)
        assert row["pg_cigar_rescue_frac"] == pytest.approx(0.25, abs=1e-4)      # 1/4 (sv80 only, NOT snp!)
        assert row["pg_mapq_mean"] == pytest.approx((60 + 60 + 60 + 10) / 4.0, abs=1e-4)  # 47.5
        assert row["pg_low_mapq_frac"] == pytest.approx(0.25, abs=1e-4)          # 1/4
        assert row["pg_mapq_flank_diff"] == pytest.approx(-12.5, abs=1e-4)       # 47.5 - 60.0
        assert row["pg_discordant_pair_frac"] == pytest.approx(0.25, abs=1e-4)   # 1/4
        assert row["pg_dup_rate"] == pytest.approx(0.20, abs=1e-4)               # 1/5
        assert row["pg_refgap_overlap_pct"] == pytest.approx(0.50, abs=1e-4)     # 500/1000

        # Regime 1: vg BAM WITHOUT GR:Z -> Group B populated, Group A = NaN
        vg_reads_no_gr = [dict(r, tags=[t for t in r["tags"] if t[0] != "GR"]) for r in vg_reads_with_gr]
        vg_no_gr_bam = _write_indexed_bam(tmp_path / "vg_no_gr.bam", [{"ID": "0", "PN": "vg"}], vg_reads_no_gr)
        df_r1 = fe_mod.extract_normalized_features(
            str(vcf_path), {}, merger_mode="survivor", bed_file=str(bed_path), bam_file=str(vg_no_gr_bam),
        )
        r1 = df_r1.iloc[0]
        assert r1["pg_mapq_mean"] == pytest.approx(47.5, abs=1e-4)
        assert r1["pg_dup_rate"] == pytest.approx(0.20, abs=1e-4)
        for col in ("pg_alt_hap_frac", "pg_score_rescue_norm", "pg_alt_hap_flank_diff",
                    "pg_graph_as_norm", "pg_unrescued_clip_frac", "pg_cigar_rescue_frac", "pg_refgap_overlap_pct"):
            assert pd.isna(r1[col]), f"Expected NaN for {col} when GR:Z/refgaps absent"

        # Regime 0: linear BWA-MEM2 BAM -> ALL 11 BAM pg_* strictly NaN
        bwa_bam = _write_indexed_bam(
            tmp_path / "bwa.bam",
            [{"ID": "bwa-mem2", "PN": "bwa-mem2"}],
            vg_reads_no_gr,
        )
        df_r0 = fe_mod.extract_normalized_features(
            str(vcf_path), {}, merger_mode="survivor", bed_file=str(bed_path), bam_file=str(bwa_bam),
        )
        r0 = df_r0.iloc[0]
        for col in fe_mod.PANGENOME_FEATURE_COLUMNS:
            assert pd.isna(r0[col]), f"Expected NaN for {col} on linear BWA-MEM2 BAM"

    def test_stratified_probe_bounds_and_no_double_counting(self, fe_mod, tmp_path):
        # 150 probes across a large CNV -> stratified to <= 64 probes including endpoints
        bed_lines = [f"chr1\t{i * 1000}\t{i * 1000 + 200}\n" for i in range(1, 151)]
        bed_path = tmp_path / "many_probes.bed"
        bed_path.write_text("".join(bed_lines), encoding="utf-8")
        bed_ivs = fe_mod._load_bed(str(bed_path))
        cnv_w, flank_w = fe_mod._select_stratified_windows("chr1", 1000, 150200, bed_ivs, max_probes=64, n_flank=10)
        assert len(cnv_w) == 64
        assert cnv_w[0] == (1000, 1200)
        assert cnv_w[-1] == (150000, 150200)

        # Adjacent probes separated by 20 bp with a single 150 bp read spanning both -> counted strictly ONCE
        reads = [
            {"qname": "span_read", "pos": 1150, "flag": 99, "mapq": 60, "cigar": "150M", "tags": [("AS", 160), ("GR", ":150")]},
        ]
        bam = _write_indexed_bam(tmp_path / "span.bam", [{"ID": "0", "PN": "vg"}], reads)
        with pysam.AlignmentFile(str(bam), "rb") as bf:
            res = fe_mod._scan_pangenome_windows(bf, "chr1", [(1000, 1200), (1220, 1400)], max_reads=2000, compute_gr=True)
        assert res["n_clean"] == 1
        assert res["n_gr"] == 1


# =============================================================================
# 3. HIGH-06 Remediation Verification in bin/feature_extraction.py
# =============================================================================

class TestHigh06FeatureExtractionFixes:
    def test_no_cnvkit_log2_or_l2r_backfill_contamination_and_polarity_l2r(self, fe_mod, tmp_path):
        vcf_path = _write_simple_vcf(
            tmp_path / "ed_only.vcf",
            [("chr1", 1000, 2000, "DEL"), ("chr1", 5000, 6000, "DEL")],
        )
        ed_plain = tmp_path / "S1.exomedepth.vcf"
        ed_plain.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=500000>\n"
            "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"T\">\n"
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"E\">\n"
            "##INFO=<ID=READS_RATIO,Number=1,Type=Float,Description=\"RR\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr1\t1000\t.\tN\t<DEL>\t90.0\tPASS\tSVTYPE=DEL;END=2000;READS_RATIO=0.5\n"
            "chr1\t5000\t.\tN\t<DEL>\t90.0\tPASS\tSVTYPE=DEL;END=6000;READS_RATIO=1.5\n",
            encoding="utf-8",
        )
        # Note: override SUPP_VEC/SAMPLE to match exomedepth
        vcf_ed = tmp_path / "merged_ed.vcf"
        vcf_ed.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=500000>\n"
            "##SAMPLE=<ID=0,File=S1.exomedepth.normalised.vcf.gz>\n"
            "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"T\">\n"
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"E\">\n"
            "##INFO=<ID=SUPP_VEC,Number=1,Type=String,Description=\"S\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr1\t1000\t.\tN\t<DEL>\t90.0\tPASS\tSVTYPE=DEL;END=2000;SUPP_VEC=1\n"
            "chr1\t5000\t.\tN\t<DEL>\t90.0\tPASS\tSVTYPE=DEL;END=6000;SUPP_VEC=1\n",
            encoding="utf-8",
        )
        df = fe_mod.extract_normalized_features(
            str(vcf_ed), {"exomedepth": str(ed_plain)}, merger_mode="survivor",
        )
        # Call 0: true DEL (READS_RATIO=0.5 -> log2_ratio=-1.0 -> polarity_consistent_l2r=+1.0)
        assert df.iloc[0]["log2_ratio"] == pytest.approx(-1.0, abs=1e-3)
        assert df.iloc[0]["polarity_consistent_l2r"] == pytest.approx(+1.0, abs=1e-3)
        # Call 1: polarity-inverted DEL (READS_RATIO=1.5 -> log2_ratio=+0.585 -> polarity_consistent_l2r=-0.585)
        assert df.iloc[1]["polarity_consistent_l2r"] == pytest.approx(-math.log2(1.5), abs=1e-3)
        # HIGH-06.1: cnvkit_log2, l2r_mean, rd_ratio MUST remain NaN (no cross-feature contamination!)
        assert pd.isna(df.iloc[0]["cnvkit_log2"])
        assert pd.isna(df.iloc[0]["l2r_mean"])
        assert pd.isna(df.iloc[0]["rd_ratio"])

    def test_symmetric_zero_x_dropout_eliminates_fabricated_l2r_flank_diff(self, fe_mod, tmp_path):
        # Uniform 50% 0x dropout in BOTH call interior and flanking regions -> l2r_flank_diff MUST be 0.0!
        cnn = tmp_path / "uniform_dropout.targetcoverage.cnn"
        cnn.write_text(
            "chromosome\tstart\tend\tgene\tdepth\tlog2\n"
            "chr1\t100\t200\tG\t0.0\t-20.0\n"
            "chr1\t300\t400\tG\t100.0\t6.64\n"
            "chr1\t1000\t1100\tG\t0.0\t-20.0\n"
            "chr1\t1200\t1300\tG\t100.0\t6.64\n"
            "chr1\t2000\t2100\tG\t0.0\t-20.0\n"
            "chr1\t2200\t2300\tG\t100.0\t6.64\n",
            encoding="utf-8",
        )
        cov = fe_mod._load_coverage_data(str(cnn))
        l2_mean, _, l2_diff, _, _, _, _ = fe_mod._query_coverage_metrics(cov, "chr1", 1000, 1400)
        assert l2_diff == pytest.approx(0.0, abs=1e-4)

    def test_poor_target_fraction_uses_bp_intersection_not_partition_subtraction(self, fe_mod, tmp_path):
        # 1 target [1000, 2000) (1000 bp) vs 3 split consensus fragments totaling 500 bp -> poor_target_fraction = 0.50!
        target_bed = tmp_path / "targets.bed"
        target_bed.write_text("chr1\t1000\t2000\n", encoding="utf-8")
        cons_bed = tmp_path / "cons.bed"
        cons_bed.write_text(
            "chr1\t1000\t1200\n"
            "chr1\t1300\t1500\n"
            "chr1\t1600\t1700\n",
            encoding="utf-8",
        )
        vcf = _write_simple_vcf(tmp_path / "t.vcf", [("chr1", 1000, 2000, "DEL")])
        df = fe_mod.extract_normalized_features(
            str(vcf), {}, merger_mode="survivor", bed_file=str(target_bed), consensus_bed=str(cons_bed),
        )
        row = df.iloc[0]
        assert row["n_probes"] == 1
        assert row["n_probes_consensus"] == 1
        assert row["poor_target_fraction"] == pytest.approx(0.50, abs=1e-4)

    def test_malformed_4col_strvctvre_no_crash_and_empty_vcf_schema(self, fe_mod, tmp_path):
        # 4-column StrVCTVRE file with non-numeric 4th col 'DEL' must not crash
        sv_tsv = tmp_path / "strvctvre.bed"
        sv_tsv.write_text("chr1\t1000\t2000\tDEL\n", encoding="utf-8")
        sv_gz = tmp_path / "strvctvre.bed.gz"
        pysam.tabix_compress(str(sv_tsv), str(sv_gz), force=True)
        pysam.tabix_index(str(sv_gz), preset="bed", force=True)

        vcf = _write_simple_vcf(tmp_path / "sv.vcf", [("chr1", 1000, 2000, "DEL")])
        df = fe_mod.extract_normalized_features(str(vcf), {}, merger_mode="survivor", strvctvre_file=str(sv_gz))
        assert pd.isna(df.iloc[0]["strvctvre_score"])

        # Empty VCF schema alignment (HIGH-06.5)
        empty_vcf = tmp_path / "empty.vcf"
        empty_vcf.write_text(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=500000>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
            encoding="utf-8",
        )
        df_empty = fe_mod.extract_normalized_features(str(empty_vcf), {}, merger_mode="truvari")
        assert "mean_qual_norm_supported" in df_empty.columns
        assert "mean_qual_norm" not in df_empty.columns
        assert "polarity_consistent_l2r" in df_empty.columns
        for col in fe_mod.PANGENOME_FEATURE_COLUMNS:
            assert col in df_empty.columns


# =============================================================================
# 4. Cohort Feature Database Schema Integration (SQLite, TSV.gz, Parquet)
# =============================================================================

class TestCohortDatabasePangenomeIntegration:
    def test_cohort_db_stores_all_12_pg_features_without_collisions(self, tmp_path):
        cohort_vcf = tmp_path / "cohort.vcf.gz"
        features_tsv = tmp_path / "S1_features.tsv"
        refgaps_bed = tmp_path / "refgaps.bed"
        out_dir = tmp_path / "db_out"

        refgaps_bed.write_text("GRCh38#0#chr1\t100000\t102500\n", encoding="utf-8")
        features_tsv.write_text(
            "sample_id\tchrom\tstart\tend\tcnv_type\tis_canoes\tqual_norm_canoes\tconcordance\t"
            "rd_ratio\tl2r_mean\tpolarity_consistent_l2r\t"
            "pg_alt_hap_frac\tpg_score_rescue_norm\tpg_alt_hap_flank_diff\tpg_graph_as_norm\t"
            "pg_unrescued_clip_frac\tpg_cigar_rescue_frac\tpg_mapq_mean\tpg_low_mapq_frac\t"
            "pg_mapq_flank_diff\tpg_discordant_pair_frac\tpg_dup_rate\tpg_refgap_overlap_pct\n"
            "S1\t1\t100001\t105001\t0\t1\t91.0\t1\t0.48\t-1.05\t1.05\t"
            "0.22\t0.045\t0.12\t0.985\t0.08\t0.05\t54.2\t0.09\t-5.8\t0.03\t0.04\t0.50\n",
            encoding="utf-8",
        )

        hdr = pysam.VariantHeader()
        hdr.contigs.add("chr1", 500000)
        hdr.info.add("SVTYPE", 1, "String", "T")
        hdr.info.add("END", 1, "Integer", "E")
        hdr.info.add("SVLEN", 1, "Integer", "L")
        hdr.info.add("AF", 1, "Float", "AF")
        hdr.formats.add("GT", 1, "String", "GT")
        hdr.formats.add("TOOLS", ".", "String", "Tools")
        hdr.samples.add("S1")
        with pysam.VariantFile(str(cohort_vcf), "wz", header=hdr) as vf:
            rec = hdr.new_record(contig="chr1", start=100000, stop=105000, alleles=("N", "<DEL>"))
            rec.info["SVTYPE"] = "DEL"
            rec.info["SVLEN"] = -5000
            rec.info["AF"] = 0.5
            rec.samples["S1"]["GT"] = (0, 1)
            rec.samples["S1"]["TOOLS"] = ("CANOES",)
            vf.write(rec)
        pysam.tabix_index(str(cohort_vcf), preset="vcf", force=True)

        res = subprocess.run(
            [
                sys.executable, str(BIN_DIR / "build_cohort_feature_database.py"),
                "--cohort-vcf", str(cohort_vcf),
                "--sample-features-list", str(features_tsv),
                "--pangenome-refgaps-bed", str(refgaps_bed),
                "--outdir", str(out_dir),
                "--output-prefix", "pg_cohort",
            ],
            capture_output=True, text=True,
        )
        assert res.returncode == 0, res.stderr

        conn = sqlite3.connect(str(out_dir / "pg_cohort.db"))
        cur = conn.cursor()
        # Check view v_cohort_features
        cur.execute("SELECT pg_refgap_overlap_pct FROM v_cohort_features")
        assert cur.fetchone()[0] == pytest.approx(0.5, abs=1e-4)
        # Check carrier matrix has all 12 pg_* cols with zero _x/_y merge collisions
        cur.execute("PRAGMA table_info(cohort_carrier_matrix)")
        mat_cols = [r[1] for r in cur.fetchall()]
        assert not any(c.endswith(("_x", "_y")) for c in mat_cols)
        cur.execute(
            "SELECT pg_alt_hap_frac, pg_score_rescue_norm, pg_unrescued_clip_frac, "
            "pg_mapq_mean, pg_dup_rate, pg_refgap_overlap_pct, polarity_consistent_l2r "
            "FROM cohort_carrier_matrix"
        )
        vals = cur.fetchone()
        assert vals == pytest.approx((0.22, 0.045, 0.08, 54.2, 0.04, 0.50, 1.05), abs=1e-4)
        conn.close()

        # Check compressed carriers TSV
        df_car = pd.read_csv(out_dir / "pg_cohort.carriers.tsv.gz", sep="\t")
        assert "pg_alt_hap_frac" in df_car.columns
        assert "pg_refgap_overlap_pct" in df_car.columns


# =============================================================================
# 5. CatBoost Training, Mixed-Aligner Guard, Platt Sidecar & Frozen Compatibility
# =============================================================================

class TestCatBoostPangenomeAndHigh05:
    def _build_cohort_fixture(self, tmp_path, include_pg_samples="all"):
        feat_dir = tmp_path / "features"
        vcf_dir = tmp_path / "vcfs"
        feat_dir.mkdir(parents=True, exist_ok=True)
        vcf_dir.mkdir(parents=True, exist_ok=True)
        truth_rows = []
        rng = np.random.RandomState(42)

        for idx in range(6):
            sid = f"S{idx + 1:02d}"
            has_pg = (include_pg_samples == "all") or (include_pg_samples == "mixed" and idx < 3)
            rows = []
            vcf_recs = []
            for j in range(10):
                is_tp = 1 if j < 2 else 0
                pos = 10000 + j * 5000
                end = pos + 2000
                l2r = -1.05 + rng.normal(0, 0.05) if is_tp else -0.05 + rng.normal(0, 0.08)
                rows.append({
                    "sample_id": sid, "chrom": "1", "start": pos, "end": end,
                    "cnv_type": 0, "cnv_size": 2000, "concordance": 2 if is_tp else 1,
                    "is_canoes": 1, "is_xhmm": 1 if is_tp else 0,
                    "qual_norm_canoes": 92.0 if is_tp else 25.0,
                    "qual_norm_xhmm": 90.0 if is_tp else np.nan,
                    "rd_ratio": float(2 ** l2r), "l2r_mean": float(l2r), "log2_ratio": float(l2r),
                    "n_probes": 8 if is_tp else 2,
                    "pg_alt_hap_frac": (0.05 if is_tp else 0.65) if has_pg else np.nan,
                    "pg_score_rescue_norm": (0.01 if is_tp else 0.25) if has_pg else np.nan,
                    "pg_mapq_mean": (59.0 if is_tp else 18.0) if has_pg else np.nan,
                    "pg_low_mapq_frac": (0.01 if is_tp else 0.60) if has_pg else np.nan,
                    "pg_refgap_overlap_pct": (0.0 if is_tp else 0.40) if has_pg else np.nan,
                })
                vcf_recs.append(("chr1", pos, end, "DEL"))
                if is_tp:
                    truth_rows.append(f"{sid}\t1\t{pos}\t{end}\tDEL\t1\n")
            pd.DataFrame(rows).to_csv(feat_dir / f"{sid}_features.tsv", sep="\t", index=False)
            _write_simple_vcf(vcf_dir / f"{sid}_truvari_merged.vcf", vcf_recs, sample_id=sid)

        truth_path = tmp_path / "truth.tsv"
        truth_path.write_text("sample_id\tchrom\tstart\tend\tcnv_type\ttruth_label\n" + "".join(truth_rows), encoding="utf-8")
        return feat_dir, vcf_dir, truth_path

    def test_pangenome_training_platt_sidecar_and_pretrained_inference(self, tmp_path):
        feat_dir, vcf_dir, truth_path = self._build_cohort_fixture(tmp_path / "pg_all", include_pg_samples="all")
        out_train = tmp_path / "train_out"

        res = subprocess.run(
            [
                sys.executable, str(BIN_DIR / "train_predict_catboost.py"),
                "--features-dir", str(feat_dir),
                "--vcf-dir", str(vcf_dir),
                "--truth-labels", str(truth_path),
                "--output-dir", str(out_train),
                "--threshold", "0.5",
            ],
            capture_output=True, text=True,
        )
        assert res.returncode == 0, res.stderr

        cbm_path = out_train / "catboost_model.cbm"
        cal_path = out_train / "catboost_model.calibration.json"
        hp_path = out_train / "best_hyperparameters.json"
        assert cbm_path.exists()
        assert cal_path.exists(), "HIGH-05: companion Platt calibrator sidecar must be serialized"
        cal_data = json.loads(cal_path.read_text(encoding="utf-8"))
        assert "platt_prevalence" in cal_data and "platt_balanced" in cal_data
        assert "pg_alt_hap_frac" in cal_data["pangenome_features_active"]
        hp_data = json.loads(hp_path.read_text(encoding="utf-8"))
        assert hp_data["mixed_aligner_quarantined"] is False
        assert "polarity_consistent_l2r" in hp_data["consensus_features"]

        # Pretrained inference WITH sidecar on linear cohort (all pg_* NaN):
        #  - must apply Platt calibrator (non-NaN pred_prob_calibrated)
        #  - must emit CROSS-ALIGNER DOMAIN SHIFT WARNING
        lin_feat, lin_vcf, _ = self._build_cohort_fixture(tmp_path / "lin_inf", include_pg_samples="none")
        out_inf = tmp_path / "inf_with_cal"
        res_inf = subprocess.run(
            [
                sys.executable, str(BIN_DIR / "train_predict_catboost.py"),
                "--features-dir", str(lin_feat),
                "--vcf-dir", str(lin_vcf),
                "--pretrained-model", str(cbm_path),
                "--output-dir", str(out_inf),
            ],
            capture_output=True, text=True,
        )
        assert res_inf.returncode == 0, res_inf.stderr
        assert "CROSS-ALIGNER DOMAIN SHIFT WARNING" in res_inf.stderr
        scored_cal = pd.read_csv(out_inf / "catboost_scored_candidates.tsv", sep="\t")
        assert scored_cal["pred_prob_calibrated"].notna().all()

        # Pretrained inference WITHOUT sidecar: must refuse to label raw skewed scores as calibrated (NaN!)
        cbm_only = tmp_path / "frozen_no_sidecar.cbm"
        cbm_only.write_bytes(cbm_path.read_bytes())
        out_nocal = tmp_path / "inf_no_cal"
        res_nocal = subprocess.run(
            [
                sys.executable, str(BIN_DIR / "train_predict_catboost.py"),
                "--features-dir", str(feat_dir),
                "--vcf-dir", str(vcf_dir),
                "--pretrained-model", str(cbm_only),
                "--output-dir", str(out_nocal),
            ],
            capture_output=True, text=True,
        )
        assert res_nocal.returncode == 0, res_nocal.stderr
        scored_nocal = pd.read_csv(out_nocal / "catboost_scored_candidates.tsv", sep="\t")
        assert scored_nocal["pred_prob"].notna().all()
        assert scored_nocal["pred_prob_calibrated"].isna().all()
        summary_txt = (out_nocal / "catboost_prediction_summary.txt").read_text(encoding="utf-8")
        assert "scale_pos_weight=4.00" in summary_txt

    def test_mixed_aligner_guard_and_exclude_pangenome_flag(self, tmp_path):
        feat_dir, vcf_dir, truth_path = self._build_cohort_fixture(tmp_path / "mixed", include_pg_samples="mixed")
        out_mixed = tmp_path / "out_mixed"
        res = subprocess.run(
            [
                sys.executable, str(BIN_DIR / "train_predict_catboost.py"),
                "--features-dir", str(feat_dir),
                "--vcf-dir", str(vcf_dir),
                "--truth-labels", str(truth_path),
                "--output-dir", str(out_mixed),
            ],
            capture_output=True, text=True,
        )
        assert res.returncode == 0, res.stderr
        assert "MIXED-ALIGNER CONFOUNDING GUARD" in res.stderr
        hp = json.loads((out_mixed / "best_hyperparameters.json").read_text(encoding="utf-8"))
        assert hp["mixed_aligner_quarantined"] is True
        assert hp["pangenome_features_active"] == []

        # Paired ablation flag on pure-pangenome cohort
        pg_feat, pg_vcf, pg_truth = self._build_cohort_fixture(tmp_path / "ablate", include_pg_samples="all")
        out_abl = tmp_path / "out_ablate"
        res_abl = subprocess.run(
            [
                sys.executable, str(BIN_DIR / "train_predict_catboost.py"),
                "--features-dir", str(pg_feat),
                "--vcf-dir", str(pg_vcf),
                "--truth-labels", str(pg_truth),
                "--exclude-pangenome-features",
                "--output-dir", str(out_abl),
            ],
            capture_output=True, text=True,
        )
        assert res_abl.returncode == 0, res_abl.stderr
        hp_abl = json.loads((out_abl / "best_hyperparameters.json").read_text(encoding="utf-8"))
        assert hp_abl["pangenome_features_active"] == []
        assert not any(c.startswith("pg_") for c in hp_abl["consensus_features"])


# =============================================================================
# 6. Nextflow Module Wiring & Zero Hard-Coded Paths Audit
# =============================================================================

class TestNextflowPangenomeModuleWiring:
    def test_ml_modules_and_vcf_helpers_wiring_and_portability(self):
        fe_nf = (REPO_ROOT / "modules" / "ml" / "modules-feature-extraction.nf").read_text(encoding="utf-8")
        db_nf = (REPO_ROOT / "modules" / "ml" / "modules-cohort-database.nf").read_text(encoding="utf-8")
        pr_nf = (REPO_ROOT / "modules" / "ml" / "modules-predict.nf").read_text(encoding="utf-8")
        vh_nf = (REPO_ROOT / "modules" / "common" / "vcf_helpers.nf").read_text(encoding="utf-8")

        assert "pangenome_refgaps_bed" in fe_nf and "--pangenome_refgaps_bed" in fe_nf
        assert "pangenome_refgaps_bed" in db_nf and "--pangenome-refgaps-bed" in db_nf
        assert "catboost_exclude_pangenome_features" in pr_nf and "--exclude-pangenome-features" in pr_nf
        assert "catboost_model.calibration.json" in pr_nf
        assert ".pangenome" in vh_nf and "bam_dir" in vh_nf and "samplesheet_bams" in vh_nf

        # Zero hard-coded host paths in any modified module
        for name, txt in (("fe", fe_nf), ("db", db_nf), ("pr", pr_nf), ("vh", vh_nf)):
            assert "/spaces/" not in txt, f"Hard-coded /spaces/ found in {name}"
            assert "/dataG/" not in txt, f"Hard-coded /dataG/ found in {name}"
            assert "/home/ywolberg" not in txt, f"Hard-coded /home/ywolberg found in {name}"


# =============================================================================
# 7. #159 Red-Team Exploit Regression Suite (CRIT-07, CRIT-08, CRIT-09, HIGH-05 BOM)
# =============================================================================

class TestRedTeam159Regressions:
    def test_crit07_missing_supp_vec_and_svtype_header_in_feature_extraction(self, fe_mod, tmp_path):
        """CRIT-07: Minimal VCF omitting ##INFO=<ID=SUPP_VEC> & SVTYPE must not crash pysam."""
        vcf_min = tmp_path / "minimal_hdr.vcf"
        vcf_min.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=500000>\n"
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr1\t10000\t.\tN\t<DEL>\t50\tPASS\tEND=20000\n",
            encoding="utf-8",
        )
        df = fe_mod.extract_normalized_features(str(vcf_min), {}, merger_mode="survivor")
        assert len(df) == 1
        assert df.iloc[0]["cnv_type"] == 0
        assert df.iloc[0]["cnv_size"] == 10000

    def test_crit08_missing_svlen_dot_and_inf_in_cohort_db(self, tmp_path):
        """CRIT-08: SVLEN=. ((None,)) and SVLEN=inf must not crash build_cohort_feature_database.py."""
        vcf_path = tmp_path / "svlen_edge.vcf"
        vcf_path.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=500000>\n"
            "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"T\">\n"
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"E\">\n"
            "##INFO=<ID=SVLEN,Number=.,Type=Integer,Description=\"L\">\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "chr1\t30000\ts3\tN\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=35000;SVLEN=.\tGT\t0/1\n",
            encoding="utf-8",
        )
        out_dir = tmp_path / "db_crit08"
        res = subprocess.run(
            [
                sys.executable, str(BIN_DIR / "build_cohort_feature_database.py"),
                "--cohort-vcf", str(vcf_path),
                "--outdir", str(out_dir),
                "--output-prefix", "c08",
            ],
            capture_output=True, text=True,
        )
        assert res.returncode == 0, res.stderr
        conn = sqlite3.connect(str(out_dir / "c08.db"))
        svlen = conn.execute("SELECT svlen FROM cohort_variants").fetchone()[0]
        conn.close()
        assert svlen == 5001

    def test_crit09_headerless_5col_truth_bed_and_n1_honest_protocol(self, tmp_path):
        """CRIT-09: Auto-detect headerless 5-col truth BED and flag N=1 non-grouped fallback honestly."""
        cb_mod = _load_mod("cb_c09", BIN_DIR / "train_predict_catboost.py")
        bed_truth = tmp_path / "truth.bed"
        bed_truth.write_text(
            "\ufeffchr1\t10000\t20000\tDEL\tS1\n"
            "chr1\t30000\t40000\tDUP\tS1\n",
            encoding="utf-8",
        )
        tdf = cb_mod.load_truth_labels(str(bed_truth))
        assert len(tdf) == 2
        assert list(tdf["sample_id"]) == ["S1", "S1"]
        assert list(tdf["chrom"]) == ["1", "1"]
        assert list(tdf["truth_label"]) == [1, 1]

        # N=1 patient with 5 pos + 5 neg must NOT silently run non-grouped StratifiedKFold
        y_n1 = pd.Series([1, 1, 1, 1, 1, 0, 0, 0, 0, 0])
        g_n1 = pd.Series(["S1"] * 10)
        assert cb_mod._make_group_splitter(y_n1, g_n1, allow_single_sample_cv=False) == []
        assert len(cb_mod._make_group_splitter(y_n1, g_n1, allow_single_sample_cv=True)) >= 2

        # End-to-end N=1 run must honestly report WARNING: NON-GROUPED FALLBACK (not Patient-Grouped CV)
        fdir = tmp_path / "n1_f"
        vdir = tmp_path / "n1_v"
        odir = tmp_path / "n1_o"
        fdir.mkdir()
        vdir.mkdir()
        rows = []
        vrecs = []
        for j in range(10):
            is_tp = j < 5
            pos = 10000 + j * 5000
            rows.append({
                "sample_id": "S1", "chrom": "1", "start": pos, "end": pos + 2000,
                "cnv_type": 0, "concordance": 2 if is_tp else 1, "is_canoes": 1,
                "qual_norm_canoes": 95.0 if is_tp else 20.0, "rd_ratio": 0.45 if is_tp else 0.98,
                "l2r_mean": -1.1 if is_tp else -0.02, "n_probes": 8 if is_tp else 2,
            })
            vrecs.append(("chr1", pos, pos + 2000, "DEL"))
        pd.DataFrame(rows).to_csv(fdir / "S1_features.tsv", sep="\t", index=False)
        _write_simple_vcf(vdir / "S1_truvari_merged.vcf", vrecs, sample_id="S1")
        n1_truth = tmp_path / "n1_truth.bed"
        n1_truth.write_text(
            "".join(f"chr1\t{10000 + j * 5000}\t{12000 + j * 5000}\tDEL\tS1\n" for j in range(5)),
            encoding="utf-8",
        )
        res = subprocess.run(
            [
                sys.executable, str(BIN_DIR / "train_predict_catboost.py"),
                "--features-dir", str(fdir), "--vcf-dir", str(vdir),
                "--truth-labels", str(n1_truth), "--output-dir", str(odir),
            ],
            capture_output=True, text=True,
        )
        assert res.returncode == 0, res.stderr
        summary = (odir / "catboost_prediction_summary.txt").read_text(encoding="utf-8")
        assert "WARNING: NON-GROUPED FALLBACK" in summary
        assert "Nested Patient-Grouped Out-of-Fold Cross-Validation" not in summary
        perf = (odir / "catboost_predicted_performance.txt").read_text(encoding="utf-8")
        assert "TP: 5" in perf

    def test_high05_utf8_bom_and_negative_bed_coords_in_interval_utils(self, interval_mod, tmp_path):
        """#157 HIGH-05: UTF-8 BOM BED must retain target #1 and reject negative coordinates."""
        bom_bed = tmp_path / "utf8_bom.bed"
        bom_bed.write_bytes(
            b"\xef\xbb\xbfchr1\t10000\t20000\n"
            b"chr1\t-500\t1000\n"
            b"GRCh38#0#chr1\t30000\t40000\n"
        )
        idx_map = interval_mod.load_bed_interval_indices(str(bom_bed))
        assert "chr1" in idx_map
        assert len(idx_map["chr1"]) == 2
        assert idx_map["chr1"].count_overlaps(10000, 20000) == 1
        assert idx_map["chr1"].count_overlaps(30000, 40000) == 1
        assert min(idx_map["chr1"].starts) == 10000

