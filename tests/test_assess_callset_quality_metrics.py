#!/usr/bin/env python3
"""
Tests for bin/assess_callset_quality_metrics.py.
"""

import os
import subprocess
import pytest
import pysam

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
BIN_DIR = os.path.join(REPO_ROOT, "bin")
ASSESS_SCRIPT = os.path.join(BIN_DIR, "assess_callset_quality_metrics.py")


def create_test_vcf(vcf_path, records, sample_id="SAMPLE_01"):
    header = pysam.VariantHeader()
    header.contigs.add("chr1", 10000000)
    header.info.add("SVTYPE", 1, "String", "Variant type")
    header.info.add("END", 1, "Integer", "End position")
    header.info.add("SVLEN", 1, "Integer", "Length")
    header.formats.add("GT", 1, "String", "Genotype")
    header.samples.add(sample_id)

    with pysam.VariantFile(vcf_path, "w", header=header) as vf:
        for chrom, start, end, svtype, qual in records:
            rec = header.new_record(contig=chrom, start=start, stop=end, alleles=("N", f"<{svtype}>"))
            rec.qual = qual
            rec.info["SVTYPE"] = svtype
            rec.info["SVLEN"] = end - start
            rec.samples[sample_id]["GT"] = (0, 1)
            vf.write(rec)


def test_assess_callset_quality_metrics(tmp_path):
    vcf1 = str(tmp_path / "sample1.vcf")
    vcf2 = str(tmp_path / "sample2.vcf")
    bed = str(tmp_path / "probes.bed")
    summary = str(tmp_path / "summary.txt")
    csv = str(tmp_path / "metrics.csv")

    create_test_vcf(vcf1, [
        ("chr1", 1000, 3000, "DEL", 80.0),
        ("chr1", 5000, 10000, "DUP", 65.0)
    ], "SAMPLE_01")

    create_test_vcf(vcf2, [
        ("chr1", 20000, 25000, "DEL", 95.0)
    ], "SAMPLE_02")

    with open(bed, "w") as f:
        f.write("chr1\t1200\t1500\n")
        f.write("chr1\t1800\t2100\n")
        f.write("chr1\t6000\t7000\n")

    cmd = [
        os.path.join(REPO_ROOT, "test_env/bin/python3"),
        ASSESS_SCRIPT,
        "--vcf-files", vcf1, vcf2,
        "--stage-name", "Test_Stage",
        "--probes-bed", bed,
        "--output-summary", summary,
        "--output-csv", csv
    ]

    res = subprocess.run(cmd, capture_output=True, text=True)
    assert res.returncode == 0, f"Error: {res.stderr}\nOutput: {res.stdout}"

    assert os.path.exists(summary)
    assert os.path.exists(csv)

    with open(summary) as f:
        content = f.read()
        assert "Total CNV Calls:" in content
        assert "3" in content
        assert "Deletions (DEL):" in content
        assert "Duplications (DUP):" in content
        assert "Median Length:" in content
        assert "Test_Stage" in content
        assert "3-WAY QUALITY METRIC COMPARISON: TOTAL CNVS vs DELETIONS (DEL) vs DUPLICATIONS (DUP)" in content
        assert "Median Length (DEL):" in content
        assert "Median Length (DUP):" in content
        assert "Total Genomic Footprint (DEL):" in content
        assert "Total Genomic Footprint (DUP):" in content
        assert "Median Probes per CNV (DEL):" in content
        assert "Median Probes per CNV (DUP):" in content
        assert "Mean Calls per Sample (DEL):" in content
        assert "Mean Calls per Sample (DUP):" in content


def test_assess_callset_empty_fallback(tmp_path):
    empty_vcf = str(tmp_path / "empty.vcf")
    create_test_vcf(empty_vcf, [], "SAMPLE_EMPTY")
    summary = str(tmp_path / "empty_summary.txt")
    csv = str(tmp_path / "empty_metrics.csv")

    cmd = [
        os.path.join(REPO_ROOT, "test_env/bin/python3"),
        ASSESS_SCRIPT,
        "--vcf-files", empty_vcf,
        "--stage-name", "Empty_Stage",
        "--output-summary", summary,
        "--output-csv", csv
    ]

    res = subprocess.run(cmd, capture_output=True, text=True)
    assert res.returncode == 0
    with open(summary) as f:
        content = f.read()
        assert "Total CNVs: 0" in content


def test_caller_aware_adaptive_sample_burden_disqualification(tmp_path):
    """
    Verify caller-specific floors and adaptive Q75 + 3*IQR fences catch bimodal
    noisy samples in conservative callers (e.g., CLAMMS/CANOES) without falsely
    disqualifying normal ExomeDepth/GATK-gCNV cohorts.
    """
    import json
    import sys

    if BIN_DIR not in sys.path:
        sys.path.insert(0, BIN_DIR)
    import assess_callset_quality_metrics as acqm

    assert acqm.resolve_caller_burden_floor("1_raw_GCNV_Control") == ("gcnv", "raw", 200)
    assert acqm.resolve_caller_burden_floor("2_quality_filtered_GCNV_Control") == ("gcnv", "filtered", 55)
    assert acqm.resolve_caller_burden_floor("1_raw_CLAMMS_Control") == ("clamms", "raw", 50)
    assert acqm.resolve_caller_burden_floor("2_quality_filtered_CLAMMS_Control") == ("clamms", "filtered", 30)
    assert acqm.resolve_caller_burden_floor("1_raw_EXOMEDEPTH_Control") == ("exomedepth", "raw", 300)
    assert acqm.resolve_caller_burden_floor("2_quality_filtered_CNVKIT_Control") == ("cnvkit", "filtered", 20)
    assert acqm.resolve_caller_burden_floor("6_frequency_filtered_rare_CNVs") == ("rare_postmerge", "rare_postmerge", 50)

    # Simulate a 6-sample CLAMMS quality-filtered cohort: 5 clean (3-6 calls) + 1 noisy (60 calls).
    # Legacy flat >200 cutoff would MISS the 60-call outlier; caller-aware floor=30 catches it!
    vcfs = []
    for idx, n_calls in enumerate([3, 4, 5, 5, 6, 60], start=1):
        vp = str(tmp_path / f"s{idx}.vcf")
        recs = [("chr1", 10000 * j, 10000 * j + 2000, "DEL", 80.0) for j in range(1, n_calls + 1)]
        create_test_vcf(vp, recs, f"SAMPLE_{idx:02d}")
        vcfs.append(vp)

    summary = str(tmp_path / "clamms_summary.txt")
    out_json = str(tmp_path / "clamms_summary.json")
    py_exe = os.path.join(REPO_ROOT, "test_env/bin/python3")
    if not os.path.exists(py_exe):
        py_exe = sys.executable

    res = subprocess.run(
        [
            py_exe,
            ASSESS_SCRIPT,
            "--vcf-files", *vcfs,
            "--stage-name", "2_quality_filtered_CLAMMS_Control",
            "--output-summary", summary,
            "--output-json", out_json,
        ],
        capture_output=True,
        text=True,
    )
    assert res.returncode == 0, res.stderr
    payload = json.loads(open(out_json, encoding="utf-8").read())
    sb = payload["sample_burden"]
    assert sb["caller_profile"] == "clamms"
    assert sb["stage_tier"] == "filtered"
    assert sb["caller_floor"] == 30
    assert sb["disqualification_cutoff"] == 30.0
    assert sb["outlier_samples"] == 1
    assert sb["max_calls_per_sample"] == 60


def test_aneuploidy_protection_hom_del_burst_and_opt_in_quarantine(tmp_path):
    """
    Verify:
      1. Scattered hom-DEL burst (>20 1/1 DELs across >=3 chroms) -> POOR_QUALITY_LIBRARY_NOISE (quarantined).
      2. Scattered DEL:DUP > 5:1 polarity collapse -> POOR_QUALITY_LIBRARY_NOISE (quarantined).
      3. Single-chromosome excess burden (>=70% on chr21) -> SUSPECTED_ANEUPLOIDY_OR_LOCALISED (PROTECTED).
      4. quarantine_outlier_samples.py removes ONLY POOR_QUALITY_LIBRARY_NOISE samples & their private records
         while keeping clean samples and the protected chr21 trisomy sample intact.
    """
    import gzip
    import json
    import sys

    cohort_vcf = str(tmp_path / "cohort_rare.vcf")
    samples = ["CLEAN_1", "CLEAN_2", "CLEAN_3", "CLEAN_4", "TRISOMY21", "HOMDEL_NOISE", "POLARITY_NOISE"]

    header = pysam.VariantHeader()
    for c in [f"chr{i}" for i in range(1, 23)]:
        header.contigs.add(c, 50_000_000)
    header.info.add("SVTYPE", 1, "String", "Variant type")
    header.info.add("END", 1, "Integer", "End position")
    header.info.add("SVLEN", 1, "Integer", "Length")
    header.formats.add("GT", 1, "String", "Genotype")
    for s in samples:
        header.samples.add(s)

    def _add_rec(vf, chrom, start, svtype, carriers):
        end = start + 5000
        rec = header.new_record(contig=chrom, start=start, stop=end, alleles=("N", f"<{svtype}>"))
        rec.qual = 90.0
        rec.info["SVTYPE"] = svtype
        rec.info["SVLEN"] = end - start
        for s in samples:
            rec.samples[s]["GT"] = carriers.get(s, (0, 0))
        vf.write(rec)

    with pysam.VariantFile(cohort_vcf, "w", header=header) as vf:
        # Clean samples: 2 balanced calls each
        for idx, s in enumerate(["CLEAN_1", "CLEAN_2", "CLEAN_3", "CLEAN_4"], start=1):
            _add_rec(vf, "chr1", 100_000 * idx, "DEL", {s: (0, 1)})
            _add_rec(vf, "chr2", 100_000 * idx, "DUP", {s: (0, 1)})
        # Shared variant carried by CLEAN_1 and HOMDEL_NOISE (must be KEPT with CLEAN_1!)
        _add_rec(vf, "chr3", 500_000, "DEL", {"CLEAN_1": (0, 1), "HOMDEL_NOISE": (1, 1)})
        # TRISOMY21: 60 heterozygous DUP calls all on chr21 (100% >= 70% on 1 chrom -> PROTECTED!)
        for j in range(1, 61):
            _add_rec(vf, "chr21", 20_000 * j, "DUP", {"TRISOMY21": (0, 1)})
        # HOMDEL_NOISE: 25 homozygous 1/1 DELs scattered across 5 autosomes -> QUARANTINED
        for j in range(1, 26):
            _add_rec(vf, f"chr{(j % 5) + 4}", 20_000 * j, "DEL", {"HOMDEL_NOISE": (1, 1)})
        # POLARITY_NOISE: 30 het DELs & 1 DUP scattered across 6 autosomes (DEL:DUP = 30 > 5) -> QUARANTINED
        for j in range(1, 31):
            _add_rec(vf, f"chr{(j % 6) + 10}", 20_000 * j, "DEL", {"POLARITY_NOISE": (0, 1)})
        _add_rec(vf, "chr16", 900_000, "DUP", {"POLARITY_NOISE": (0, 1)})

    py_exe = os.path.join(REPO_ROOT, "test_env/bin/python3")
    if not os.path.exists(py_exe):
        py_exe = sys.executable

    # 1. Verify assess_callset_quality_metrics.py classification + quarantine TSV
    summary = str(tmp_path / "rare_summary.txt")
    out_json = str(tmp_path / "rare_summary.json")
    q_tsv = str(tmp_path / "rare_quarantine.tsv")
    r1 = subprocess.run(
        [
            py_exe,
            ASSESS_SCRIPT,
            "--vcf-files", cohort_vcf,
            "--stage-name", "6_frequency_filtered_rare_CNVs",
            "--output-summary", summary,
            "--output-json", out_json,
            "--output-quarantine-tsv", q_tsv,
        ],
        capture_output=True,
        text=True,
    )
    assert r1.returncode == 0, r1.stderr
    sb = json.loads(open(out_json, encoding="utf-8").read())["sample_burden"]
    assert sb["poor_quality_noise_samples"] == 2, sb
    assert sb["suspected_aneuploidy_samples"] == 1, sb
    assert sb["hom_del_burst_samples"] == 1, sb
    assert sb["polarity_collapse_samples"] == 2, sb

    # 2. Verify bin/quarantine_outlier_samples.py strips ONLY the 2 noise samples & keeps TRISOMY21 + shared variant
    q_script = os.path.join(BIN_DIR, "quarantine_outlier_samples.py")
    out_vcf = str(tmp_path / "cohort_quarantined.vcf.gz")
    audit_tsv = str(tmp_path / "audit.tsv")
    sum_json = str(tmp_path / "summary.json")
    r2 = subprocess.run(
        [
            py_exe,
            q_script,
            "--input-vcf", cohort_vcf,
            "--output-vcf", out_vcf,
            "--stage-name", "6_frequency_filtered_rare_CNVs",
            "--output-audit-tsv", audit_tsv,
            "--output-summary-json", sum_json,
        ],
        capture_output=True,
        text=True,
    )
    assert r2.returncode == 0, r2.stderr
    qsum = json.loads(open(sum_json, encoding="utf-8").read())
    assert qsum["samples_total"] == 7
    assert qsum["samples_quarantined_noise"] == 2
    assert qsum["samples_protected_aneuploidy"] == 1
    assert qsum["samples_retained"] == 5

    # Inspect resulting VCF columns and kept record count (8 clean + 1 shared + 60 trisomy21 = 69 records)
    with gzip.open(out_vcf, "rt", encoding="utf-8") as fh:
        hdr_samples = []
        n_recs = 0
        for ln in fh:
            if ln.startswith("#CHROM"):
                hdr_samples = ln.strip().split("\t")[9:]
            elif not ln.startswith("#") and ln.strip():
                n_recs += 1
    assert hdr_samples == ["CLEAN_1", "CLEAN_2", "CLEAN_3", "CLEAN_4", "TRISOMY21"], hdr_samples
    assert n_recs == 69, f"Expected 69 kept records (8 clean + 1 shared + 60 trisomy21), got {n_recs}"


