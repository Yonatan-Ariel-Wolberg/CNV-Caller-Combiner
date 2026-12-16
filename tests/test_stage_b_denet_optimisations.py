#!/usr/bin/env python3
"""
Regression tests for all 9 denet-identified Stage B HPC & memory optimisations:
  1. SvABA deterministic singleton PREPARE_SVABA_TARGETS (-resume cache-buster fix).
  2. VG_GIRAFFE_SURJECT_TO_BAM 80.GB attempt-1 memory floor (fixes 70.11 GB OOM cliff).
  3. CANOES & ExomeDepth straggler batching, RUN_CANOES 8h/8G rule, and per-sample count extraction.
  4. EXTRACT_FEATURES CompactMappabilityIndex (<=16 B/row) & O(#CNVs) streaming mappability.
  5. Contract-safe micro-task fusion (fuse_microtasks) + pure-pysam standardise/merge + 15s pollInterval.
  6. JVM ActiveProcessorCount / ParallelGCThreads / ConcGCThreads caps in buildFipsContainerOptions.
  7. Expanded scratch profile + $TMPDIR samtools collate staging + bounded collate/fastq thread split.
  8. Backfill-friendly resource right-sizing in conf/resources.config and nextflow.config.
  9. optimise_resources_from_denet.py canonical_proc_name 100% denet <-> trace.txt join.
"""

from __future__ import annotations

import csv
import gzip
import importlib.util
import json
import math
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pysam
import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent


def _load_module(name: str, rel_path: str):
    path = REPO_ROOT / rel_path
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


# ===========================================================================
# Fix #1: SvABA deterministic singleton PREPARE_SVABA_TARGETS
# ===========================================================================

def test_svaba_uses_deterministic_prepare_targets_singleton():
    txt = (REPO_ROOT / "modules" / "callers" / "modules-svaba.nf").read_text(encoding="utf-8")
    assert "process PREPARE_SVABA_TARGETS" in txt
    assert "PREPARE_SVABA_TARGETS(fasta_fai, target_bed)" in txt
    assert "PREPARE_SVABA_TARGETS.out.merged_bed.first()" in txt
    assert "SLICE_BAM_FOR_SVABA.out.merged_bed.first()" not in txt

    res_cfg = (REPO_ROOT / "conf" / "resources.config").read_text(encoding="utf-8")
    assert "withName: 'PREPARE_SVABA_TARGETS'" in res_cfg


# ===========================================================================
# Fix #2: VG_GIRAFFE_SURJECT_TO_BAM 80.GB attempt-1 memory floor
# ===========================================================================

def test_vg_giraffe_memory_raised_to_80gb():
    res_cfg = (REPO_ROOT / "conf" / "resources.config").read_text(encoding="utf-8")
    m = re.search(r"withName:\s*'VG_GIRAFFE_SURJECT_TO_BAM'\s*\{(.*?)\n\s*\}", res_cfg, re.S)
    assert m is not None
    assert "80.GB * task.attempt" in m.group(1)

    nf_cfg = (REPO_ROOT / "nextflow.config").read_text(encoding="utf-8")
    mv = re.search(r"withLabel:\s*'vg'\s*\{(.*?)\n\s*\}", nf_cfg, re.S)
    assert mv is not None
    assert "80.GB * task.attempt" in mv.group(1)


# ===========================================================================
# Fix #3: CANOES & ExomeDepth straggler batching, RUN_CANOES & per-sample mode
# ===========================================================================

def test_canoes_and_exomedepth_straggler_batching_and_per_sample_mode():
    res_cfg = (REPO_ROOT / "conf" / "resources.config").read_text(encoding="utf-8")
    m_can = re.search(r"withName:\s*'RUN_CANOES'\s*\{(.*?)\n\s*\}", res_cfg, re.S)
    assert m_can is not None
    assert "8.GB * task.attempt" in m_can.group(1)
    assert "8.h * task.attempt" in m_can.group(1)

    m_ed = re.search(r"withName:\s*'RUN_EXOMEDEPTH'\s*\{(.*?)\n\s*\}", res_cfg, re.S)
    assert m_ed is not None
    assert "6.GB * task.attempt" in m_ed.group(1)

    canoes_nf = (REPO_ROOT / "modules" / "callers" / "modules-canoes.nf").read_text(encoding="utf-8")
    assert "memory '5 GB'" not in canoes_nf
    assert "process GEN_READ_COUNTS_PER_SAMPLE" in canoes_nf
    assert 'if [ "${batch_size}" -gt 1 ]' in canoes_nf
    assert "chunk_size=200" in canoes_nf

    ed_nf = (REPO_ROOT / "modules" / "callers" / "modules-exomedepth.nf").read_text(encoding="utf-8")
    assert "memory '8 GB'" not in ed_nf
    assert "params.exomedepth_batch_size      = 8" in ed_nf
    assert "process GEN_EXOMEDEPTH_COUNTS_PER_SAMPLE" in ed_nf
    assert 'if [ "${batch_size}" -gt 1 ]' in ed_nf
    assert "chunk_size=200" in ed_nf

    nf_cfg = (REPO_ROOT / "nextflow.config").read_text(encoding="utf-8")
    assert re.search(r"exomedepth_batch_size\s*=\s*8\b", nf_cfg.split("profiles {")[0])
    assert "canoes_per_sample_counts" in nf_cfg
    assert "exomedepth_per_sample_counts" in nf_cfg

    exec_cfg = (REPO_ROOT / "conf" / "executors.config").read_text(encoding="utf-8")
    assert "canoes_batch_size     = 50" in exec_cfg
    assert "exomedepth_batch_size = 12" in exec_cfg


# ===========================================================================
# Fix #4: Low-RAM CompactMappabilityIndex & O(#CNVs) streaming mappability
# ===========================================================================

def test_compact_mappability_index_bit_exact_and_low_ram(tmp_path):
    fe = _load_module("feature_extraction_stageb", "bin/feature_extraction.py")

    # Mix abutting equal-score runs, unequal scores, unsorted lines, and overlapping intervals
    bed = tmp_path / "map_complex.bed"
    bed.write_text(
        "chr1\t0\t100\t1.0\n"
        "chr1\t100\t200\t1.0\n"     # abuts [0,100) with identical score -> coalesced
        "chr1\t200\t300\t0.5\n"
        "chr1\t400\t500\t0.25\n"
        "chr2\t300\t400\t0.8\n"
        "chr2\t100\t250\t0.4\n"     # unsorted + overlaps [200,300)
        "chr2\t200\t300\t0.6\n",
        encoding="utf-8",
    )
    loaded = fe._load_mappability_bed(str(bed))
    assert isinstance(loaded["chr1"], fe.CompactMappabilityIndex)
    # Coalescing merged [0,100) + [100,200) -> 3 intervals instead of 4
    assert len(loaded["chr1"]) == 3
    assert loaded["chr1"].max_ends is None  # disjoint -> no max_ends array
    assert loaded["chr2"].max_ends is not None  # overlapping -> max_ends allocated

    # Exact float64 checks
    # chr1 [50, 250): 150 bp @ 1.0 + 50 bp @ 0.5 -> 175 / 200 = 0.875
    assert abs(fe._mean_mappability("chr1", 50, 250, loaded) - 0.875) < 1e-12
    # chr1 [300, 400): gap -> NaN
    assert math.isnan(fe._mean_mappability("chr1", 300, 400, loaded))
    # chr2 [150, 350): [100,250) ov=100 @0.4 + [200,300) ov=100 @0.6 + [300,400) ov=50 @0.8 = 140/250 = 0.56
    assert abs(fe._mean_mappability("chr2", 150, 350, loaded) - 0.56) < 1e-12

    # Memory density check: 100,000 alternating disjoint intervals must use <= 16 bytes/row
    n_iv = 100_000
    starts = np.arange(0, n_iv * 10, 10, dtype=np.int32)
    ends = starts + 10
    scores = np.where((np.arange(n_iv) % 2) == 0, 1.0, 0.5)
    idx = fe.CompactMappabilityIndex(starts, ends, scores)
    bytes_per_row = idx.nbytes / float(n_iv)
    assert bytes_per_row <= 16.0, f"Expected <= 16 B/row, got {bytes_per_row:.2f} B/row"
    assert abs(idx.weighted_mean(0, n_iv * 10) - 0.75) < 1e-12


def test_stream_vcf_mappability_matches_index_exact_including_giant_span(tmp_path):
    fe = _load_module("feature_extraction_stageb", "bin/feature_extraction.py")

    # Create a gzipped mappability BED with bare contig names ("1") to test chr normalisation
    bed_gz = tmp_path / "map.bed.gz"
    with gzip.open(bed_gz, "wt", encoding="utf-8") as fh:
        fh.write("1\t0\t1000\t0.8\n")
        fh.write("1\t1000\t2000\t0.4\n")
        fh.write("1\t50000000\t60000000\t0.9\n")
        fh.write("1\t100000000\t100001000\t0.2\n")
        fh.write("chr2\t500\t1500\t0.75\n")

    vcf = tmp_path / "merged.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        "##contig=<ID=chr2,length=242193529>\n"
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr1\t1\t.\tN\t<DEL>\t100\tPASS\tSVTYPE=DEL;END=2000\tGT\t0/1\n"
        "chr1\t501\t.\tN\t<DEL>\t100\tPASS\tSVTYPE=DEL;END=1500\tGT\t0/1\n"
        "chr1\t1\t.\tN\t<DEL>\t100\tPASS\tSVTYPE=DEL;END=120000000\tGT\t0/1\n"
        "chr2\t1001\t.\tN\t<DUP>\t100\tPASS\tSVTYPE=DUP;END=2000\tGT\t0/1\n"
        "chr2\t5000\t.\tN\t<DUP>\t100\tPASS\tSVTYPE=DUP;END=6000\tGT\t0/1\n",
        encoding="utf-8",
    )

    streamed = fe._stream_vcf_mappability(str(bed_gz), str(vcf))
    loaded = fe._load_mappability_bed(str(bed_gz))
    for (nc, qs, qe), val in streamed.items():
        ref_val = fe._mean_mappability(nc, qs, qe, loaded)
        if math.isnan(ref_val):
            assert math.isnan(val)
        else:
            assert abs(val - ref_val) < 1e-12, f"Mismatch on {nc}:{qs}-{qe}: {val} vs {ref_val}"

    # Verify extract_normalized_features end-to-end uses the streaming cache identically
    df = fe.extract_normalized_features(
        merged_vcf=str(vcf),
        tool_vcfs={},
        mappability_file=str(bed_gz),
    )
    assert len(df) == 5
    assert abs(df.loc[0, "mappability"] - 0.6) < 1e-12
    assert abs(df.loc[3, "mappability"] - 0.75) < 1e-12
    assert math.isnan(df.loc[4, "mappability"])


# ===========================================================================
# Fix #5: Micro-task fusion, pure-pysam standardise/merge & 15s pollInterval
# ===========================================================================

def test_standardise_vcf_pysam_reheaders_tags_sorts_and_indexes(tmp_path):
    std = _load_module("standardise_vcf_pysam", "bin/standardise_vcf_pysam.py")

    raw_vcf = tmp_path / "S01.md_EXOMEDEPTH_output.vcf"
    raw_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        "##contig=<ID=chr2,length=242193529>\n"
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tOLD_SAMPLE\n"
        "chr2\t500\t.\tN\t<DUP>\t50\tPASS\tSVTYPE=DUP;END=1500\tGT\t0/1\n"
        "chr1\t2000\t.\tN\t<DEL>\t80\tPASS\tSVTYPE=DEL;END=3000\tGT\t0/1\n"
        "chr1\t100\t.\tN\t<DEL>\t90\tPASS\tSVTYPE=DEL;END=500\tGT\t1/1\n",
        encoding="utf-8",
    )
    out_gz = tmp_path / "S01.raw.exomedepth.cnv.vcf.gz"
    std.standardise_vcf(str(raw_vcf), str(out_gz), "EXOMEDEPTH", sample_id="S01")
    assert out_gz.is_file()
    assert Path(str(out_gz) + ".tbi").is_file()

    with pysam.VariantFile(str(out_gz)) as vf:
        assert list(vf.header.samples) == ["S01"]
        recs = list(vf)
        assert [(r.chrom, r.pos) for r in recs] == [("chr1", 100), ("chr1", 2000), ("chr2", 500)]
        assert all(r.info["TOOL"] == "EXOMEDEPTH" for r in recs)

    # Header-only (0-record) VCF must also compress & index cleanly
    empty_vcf = tmp_path / "S02_EXOMEDEPTH_output.vcf"
    empty_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS02\n",
        encoding="utf-8",
    )
    empty_gz = tmp_path / "S02.raw.exomedepth.cnv.vcf.gz"
    std.standardise_vcf(str(empty_vcf), str(empty_gz), "EXOMEDEPTH", sample_id="S02")
    assert empty_gz.is_file() and Path(str(empty_gz) + ".tbi").is_file()
    with pysam.VariantFile(str(empty_gz)) as vf:
        assert list(vf) == []


def test_merge_sample_vcfs_pysam_splits_multiallelic_filters_alt_and_tags(tmp_path):
    mrg = _load_module("merge_sample_vcfs_pysam", "bin/merge_sample_vcfs_pysam.py")

    v1 = tmp_path / "S1.raw.clamms.cnv.vcf"
    v1.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "##FORMAT=<ID=CN,Number=1,Type=Integer,Description=\"Copy Number\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCLAMMS_NAME\n"
        "chr1\t5000\t.\tN\t<DEL>,<DUP>\t100\tPASS\tSVTYPE=CNV;END=8000\tGT:CN\t0/2:3\n"
        "chr1\t9000\t.\tN\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=9500\tGT:CN\t0/0:2\n",
        encoding="utf-8",
    )
    v2 = tmp_path / "S1.raw.canoes.cnv.vcf"
    v2.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCANOES_NAME\n"
        "chr1\t1000\t.\tN\t<DEL>\t120\tPASS\tSVTYPE=DEL;END=3000\tGT\t0/1\n",
        encoding="utf-8",
    )
    out_gz = tmp_path / "merged_S1.vcf.gz"
    mrg.merge_sample_vcfs("S1", [str(v1), str(v2)], str(out_gz))
    assert out_gz.is_file() and Path(str(out_gz) + ".tbi").is_file()

    with pysam.VariantFile(str(out_gz)) as vf:
        assert list(vf.header.samples) == ["S1"]
        recs = list(vf)
        # Uncalled 0/0 at 9000 dropped; multi-allelic 0/2 at 5000 split to <DUP> with GT=0/1
        assert len(recs) == 2
        assert recs[0].pos == 1000 and recs[0].alts == ("<DEL>",) and recs[0].info["TOOL"] == "CANOES"
        assert recs[1].pos == 5000 and recs[1].alts == ("<DUP>",) and recs[1].info["TOOL"] == "CLAMMS"
        assert recs[1].samples["S1"]["GT"] == (0, 1)


def test_microtask_fusion_processes_and_15s_poll_interval():
    for rel, expected_procs in [
        ("modules/callers/modules-clamms.nf", ["SAMTOOLS_AND_NORMALIZE_DOC", "TRAIN_AND_CALL_CNVS", "CONVERT_AND_INDEX_CLAMMS_VCFS"]),
        ("modules/callers/modules-exomedepth.nf", ["CONVERT_AND_INDEX_EXOMEDEPTH_VCF"]),
        ("modules/callers/modules-cnvkit.nf", ["EXPORT_AND_INDEX_CNVKIT_RESULTS"]),
        ("modules/callers/modules-canoes.nf", ["CONVERT_AND_INDEX_CANOES_VCFS"]),
        ("modules/sv-mergers/modules-truvari.nf", ["TRUVARI_MERGE_AND_COLLAPSE"]),
    ]:
        txt = (REPO_ROOT / rel).read_text(encoding="utf-8")
        assert "params.get('fuse_microtasks', true)" in txt, f"fuse_microtasks toggle missing in {rel}"
        for proc in expected_procs:
            assert f"process {proc}" in txt, f"process {proc} missing in {rel}"

    nf_cfg = (REPO_ROOT / "nextflow.config").read_text(encoding="utf-8")
    assert "fuse_microtasks = true" in nf_cfg
    assert nf_cfg.count("pollInterval    = '15 sec'") >= 2

    exec_cfg = (REPO_ROOT / "conf" / "executors.config").read_text(encoding="utf-8")
    assert "pollInterval    = '15 sec'" in exec_cfg


# ===========================================================================
# Fix #6, #7, #8: JVM caps, scratch/TMPDIR staging & backfill right-sizing
# ===========================================================================

def test_jvm_thread_caps_in_nextflow_config():
    nf_cfg = (REPO_ROOT / "nextflow.config").read_text(encoding="utf-8")
    assert "-XX:ActiveProcessorCount=${taskCpus}" in nf_cfg
    assert "-XX:ParallelGCThreads=${taskCpus}" in nf_cfg
    assert "-XX:ConcGCThreads=${Math.max(1, (int)(taskCpus / 2))}" in nf_cfg
    assert "memory           = { check_max(4.GB * task.attempt, 'memory') }" in nf_cfg


def test_scratch_profile_and_fastq_tmpdir_thread_budget():
    exec_cfg = (REPO_ROOT / "conf" / "executors.config").read_text(encoding="utf-8")
    for proc in (
        "CONVERT_BAM_TO_FASTQ_VERIFIED",
        "CONVERT_CRAM_TO_FASTQ_VERIFIED",
        "VG_GIRAFFE_SURJECT_TO_BAM",
        "FINALISE_PANGENOME_BAM",
        "GEN_READ_COUNTS",
        "GEN_EXOMEDEPTH_COUNTS",
    ):
        assert exec_cfg.count(proc) >= 2, f"{proc} must be in both scratch and biobank profiles"

    for script_name in ("convert_bam_to_fastq_verified.sh", "convert_cram_to_fastq_verified.sh"):
        sh = (REPO_ROOT / "bin" / script_name).read_text(encoding="utf-8")
        assert 'TMP_PREFIX="${TMPDIR:-.}/tmp_collate_' in sh
        assert "T_COLLATE=" in sh and "T_FASTQ=" in sh


def test_backfill_right_sizing_in_resources_config():
    res_cfg = (REPO_ROOT / "conf" / "resources.config").read_text(encoding="utf-8")

    def _block(sel: str) -> str:
        m = re.search(rf"withName:\s*'{re.escape(sel)}'\s*\{{(.*?)\n\s*\}}", res_cfg, re.S)
        assert m is not None, f"withName '{sel}' missing in conf/resources.config"
        return m.group(1)

    assert "clampResource(2, 'cpus')" in _block("SLICE_BAM_FOR_SVABA")
    assert "2.GB * task.attempt" in _block("SLICE_BAM_FOR_SVABA")
    assert "clampResource(6, 'cpus')" in _block("GERMLINE_CNV_CALLER_COHORT")
    assert "8.h * task.attempt" in _block("GERMLINE_CNV_CALLER_COHORT")
    assert "4.GB * task.attempt" in _block("COLLECT_READ_COUNTS")
    assert "4.GB * task.attempt" in _block("(POSTPROCESS_CALLS|POSTPROCESS_CALLS_CASE)")
    assert "8.GB * task.attempt" in _block("GENERATE_WINDOWS")
    assert "4.GB * task.attempt" in _block("RUN_CATBOOST_PREDICT_PROC")
    assert "2.GB * task.attempt" in _block("CLASSIFYCNV_SCORE")


# ===========================================================================
# Fix #9: optimise_resources_from_denet.py 100% denet <-> trace.txt join
# ===========================================================================

def test_denet_optimiser_canonical_proc_name_joins_all_nested_workflows(tmp_path):
    opt = _load_module("optimise_resources_from_denet_stageb", "bin/optimise_resources_from_denet.py")

    cases = {
        "RUN_BENCHMARK_PIPELINE_PHASE2_CALLING_GATK_GCNV_COLLECT_READ_COUNTS": "COLLECT_READ_COUNTS",
        "RUN_BENCHMARK_PIPELINE_PHASE2_CALLING_NORM_CANOES_FULL_NORMALISE_CNV_QUALITY_SCORES_PROC": "NORMALISE_CNV_QUALITY_SCORES_PROC",
        "RUN_BENCHMARK_PIPELINE_PHASE2_CALLING_FILTER_GCNV_FULL": "FILTER_GCNV_FULL",
        "RUN_BENCHMARK_PIPELINE_PHASE2_CALLING_SVABA_RUN_SVABA_ASSEMBLY": "RUN_SVABA_ASSEMBLY",
        "RUN_BENCHMARK_PIPELINE_PHASE3_MERGING_RUN_BREAKPOINT_REFINEMENT_REFINE_CONSENSUS_BREAKPOINTS": "REFINE_CONSENSUS_BREAKPOINTS",
        "RUN_BENCHMARK_PIPELINE_PHASE3_MERGING_TRUVARI_TRUVARI_MERGE_AND_COLLAPSE": "TRUVARI_MERGE_AND_COLLAPSE",
        "RUN_BENCHMARK_PIPELINE_PHASE3_MERGING_MERGE_CONSENSUS_COHORT_RUN_MERGE_CONSENSUS_COHORT": "RUN_MERGE_CONSENSUS_COHORT",
        "RUN_BENCHMARK_PIPELINE_PHASE4_FEATURES_AND_DB_FEATURE_EXTRACTION_EXTRACT_FEATURES": "EXTRACT_FEATURES",
        "RUN_BENCHMARK_PIPELINE_PHASE4_FEATURES_AND_DB_BUILD_COHORT_FEATURE_DATABASE_BUILD_COHORT_FEATURE_DATABASE_PROC": "BUILD_COHORT_FEATURE_DATABASE_PROC",
        "RUN_BENCHMARK_PIPELINE_PHASE4_CATBOOST_RUN_CATBOOST_PREDICT_RUN_CATBOOST_PREDICT_PROC": "RUN_CATBOOST_PREDICT_PROC",
        "RUN_BENCHMARK_PIPELINE_PHASE5_EVALUATION_ASSESS_CALLSET_QUALITY_METRICS": "ASSESS_CALLSET_QUALITY_METRICS",
        "RUN_BENCHMARK_PIPELINE_PHASE6_IAF_FILTER_bcftoolsFlattenCohort_BCFTOOLS_FLATTEN_COHORT": "BCFTOOLS_FLATTEN_COHORT",
        "RUN_BENCHMARK_PIPELINE_PHASE7_ANNOTATE_AND_SCORE_runAnnotSV_RUN_ANNOTSV": "RUN_ANNOTSV",
        "RUN_BENCHMARK_PIPELINE_PHASE7_ANNOTATE_AND_SCORE_runClassifyCNV_RUN_CLASSIFYCNV_CLASSIFYCNV_SCORE": "CLASSIFYCNV_SCORE",
        "RUN_PANGENOME_BAM_REALIGNMENT_RUN_PANGENOME_FASTQ_ALIGNMENT_VG_GIRAFFE_SURJECT_TO_BAM": "VG_GIRAFFE_SURJECT_TO_BAM",
        "RUN_PANGENOME_BAM_REALIGNMENT_CONVERT_BAM_TO_FASTQ_VERIFIED": "CONVERT_BAM_TO_FASTQ_VERIFIED",
    }
    leaves = set(cases.values())
    for raw, expected in cases.items():
        assert opt.canonical_proc_name(raw) == expected, f"Standalone mismatch for {raw}"
        assert opt.canonical_proc_name(raw, known_leaf_names=leaves) == expected, f"Guided mismatch for {raw}"

    # End-to-end CLI join check: denet + trace must produce source='denet+trace' with 0 duplicates
    raw_dir = tmp_path / "raw"
    raw_dir.mkdir()
    (raw_dir / "RUN_PANGENOME_BAM_REALIGNMENT_RUN_PANGENOME_FASTQ_ALIGNMENT_VG_GIRAFFE_SURJECT_TO_BAM.1.1.denet.jsonl").write_text(
        json.dumps({"kind": "tree", "ts_ms": 1000, "aggregated": {"cpu_usage": 1500.0, "mem_rss_kb": 70 * 1024 * 1024, "mem_vms_kb": 75 * 1024 * 1024, "thread_count": 16, "process_count": 1, "disk_read_bytes": 1024**3, "disk_write_bytes": 1024**3, "uptime_secs": 900}}) + "\n",
        encoding="utf-8",
    )
    trace = tmp_path / "pg_trace.txt"
    trace.write_text(
        "task_id\thash\tnative_id\tname\tstatus\texit\tsubmit\tduration\trealtime\t%cpu\tpeak_rss\tpeak_vmem\trchar\twchar\tattempt\tcpus\tmemory\ttime\n"
        "1\taa/1\t10\tRUN_PANGENOME_BAM_REALIGNMENT:RUN_PANGENOME_FASTQ_ALIGNMENT:VG_GIRAFFE_SURJECT_TO_BAM (S1)\tCOMPLETED\t0\t00:00\t15m\t15m\t1450%\t70.1 GB\t75 GB\t2 GB\t1 GB\t1\t16\t64 GB\t12h\n",
        encoding="utf-8",
    )
    out_dir = tmp_path / "opt"
    res = subprocess.run(
        [sys.executable, str(REPO_ROOT / "bin" / "optimise_resources_from_denet.py"),
         "--denet-dir", str(raw_dir), "--trace", str(trace), "--outdir", str(out_dir)],
        capture_output=True, text=True, timeout=30,
    )
    assert res.returncode == 0, res.stderr
    with (out_dir / "resource_optimisation_report.tsv").open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 1
    assert rows[0]["process_name"] == "VG_GIRAFFE_SURJECT_TO_BAM"
    assert rows[0]["source"] == "denet+trace"
    assert "MEM_UNDERALLOCATED_OOM_RISK" in rows[0]["diagnostics"]
