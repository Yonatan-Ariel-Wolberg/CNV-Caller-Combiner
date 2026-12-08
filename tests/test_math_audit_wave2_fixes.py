#!/usr/bin/env python3
"""
Regression test suite for Wave 2 core analytical & telemetry mathematical remediations:
  1. CRIT-04 (`bin/infer_sex_and_ploidy.py`): Preserves `AneuploidyFlag=True`, exact
     sex-chromosome karyotypes (`45,X`, `47,XXY`, `47,XYY`, `47,XXX`, `48,XXXY`, `48,XXYY`),
     and integer `(ChrX_Ploidy, ChrY_Ploidy)` without collapsing aneuploidies to euploid M/F.
  2. HIGH-02 (`bin/refine_breakpoints.py`): Enforces `ro >= min_recip_overlap` on macro CNVs
     (>= 10 kb) to block 1-bp abutting disjoint SV snapping and false `PRECISE` stamping,
     while retaining genuine intronic macro refinements and multi-allelic `INFO/SVTYPE=DUP`.
  3. HIGH-03 (`bin/merge_consensus_cohort.py`): Computes sex- and karyotype-aware non-PAR
     `INFO/AN` and `INFO/AF` on `chrX` (`M + 2F`) and `chrY` (`M`), preserves haploid `(1,)`
     calls instead of coercing to diploid `(0, 1)`, and falls back gracefully without sexinfo.
  4. HIGH-10 (`bin/aggregate_denet_telemetry.py` & `bin/optimise_resources_from_denet.py`):
     IEC binary GiB memory parsing (including PB/PiB), strict separation of peak vs avg CPU
     and physical `disk_read_bytes` vs syscall `rchar`, `dt_ms` time-weighted adaptive polling
     stats, exclusion of short `attach` probe windows from `dur_all`, min-cycle/min-tick floor
     on hardware `perf` IPC/LLC, `GENERATE_WINDOWS` >105% CPU non-downgrade rule, SLURM exit
     143 walltime recognition, and O(N) cohort-matrix memory scaling safety floor.
"""

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pysam
import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
BIN_DIR = REPO_ROOT / "bin"


def _load_bin(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, BIN_DIR / filename)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# =============================================================================
# 1. CRIT-04: bin/infer_sex_and_ploidy.py
# =============================================================================
class TestCrit04SexAneuploidyPreservation:
    def test_aneuploidies_preserved_with_karyotype_and_ploidy_never_collapsed_to_mf(self, tmp_path):
        # Create bedcov files for 46,XX, 46,XY, 45,X, 47,XXY, 47,XYY, 47,XXX
        cases = [
            ("S_XX", 100.0, 0.2, "F", "46,XX", False, 2, 0),
            ("S_XY", 50.0, 50.0, "M", "46,XY", False, 1, 1),
            ("S_45X", 50.0, 0.2, "45,X", "45,X", True, 1, 0),
            ("S_47XXY", 100.0, 50.0, "47,XXY", "47,XXY", True, 2, 1),
            ("S_47XYY", 50.0, 100.0, "47,XYY", "47,XYY", True, 1, 2),
            ("S_47XXX", 150.0, 0.2, "47,XXX", "47,XXX", True, 3, 0),
        ]
        bedcov_files = []
        for sid, x_d, y_d, *_ in cases:
            fp = tmp_path / f"{sid}.per_probe_depth.txt"
            with open(fp, "w", encoding="utf-8") as fh:
                fh.write("Chr\tStart\tEnd\tProbe_ID\tTotal_Per_Base_Depth\tAverage_Probe_Depth\n")
                for c in range(1, 23):
                    fh.write(f"chr{c}\t100000\t101000\tP{c}\t100000\t100.0\n")
                fh.write(f"chrX\t50000000\t50001000\tNX\t{int(x_d * 1000)}\t{x_d}\n")
                fh.write(f"chrY\t15000000\t15001000\tNY\t{int(y_d * 1000)}\t{y_d}\n")
            bedcov_files.append(str(fp))

        out_tsv = tmp_path / "cohort_sex_and_ploidy.tsv"
        clamms_tsv = tmp_path / "clamms_sexinfo.tsv"
        res = subprocess.run(
            [
                sys.executable,
                str(BIN_DIR / "infer_sex_and_ploidy.py"),
                "--bedcov-files",
                *bedcov_files,
                "--output-tsv",
                str(out_tsv),
                "--clamms-sexinfo",
                str(clamms_tsv),
            ],
            capture_output=True,
            text=True,
            check=True,
        )
        assert "[CLINICAL ANEUPLOIDY]" in res.stderr

        # Verify full cohort_sex_and_ploidy.tsv columns & exact integer ploidies
        df = pd.read_csv(out_tsv, sep="\t").set_index("SampleID")
        for sid, _, _, _, exp_kcode, exp_aneu, exp_xp, exp_yp in cases:
            assert bool(df.loc[sid, "AneuploidyFlag"]) is exp_aneu
            assert df.loc[sid, "KaryotypeCode"] == exp_kcode
            assert int(df.loc[sid, "ChrX_Ploidy"]) == exp_xp
            assert int(df.loc[sid, "ChrY_Ploidy"]) == exp_yp

        # Verify clamms_sexinfo.tsv NEVER collapses aneuploidies to euploid M/F
        sexinfo_rows = {}
        for line in clamms_tsv.read_text(encoding="utf-8").splitlines():
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split("\t")
            sexinfo_rows[parts[0]] = parts
        for sid, _, _, exp_col2, exp_kcode, exp_aneu, exp_xp, exp_yp in cases:
            parts = sexinfo_rows[sid]
            assert parts[1] == exp_col2, f"{sid}: expected col2={exp_col2}, got {parts}"
            assert parts[2] == exp_kcode
            assert parts[3] == str(exp_aneu)
            assert int(parts[4]) == exp_xp
            assert int(parts[5]) == exp_yp


# =============================================================================
# 2. HIGH-02: bin/refine_breakpoints.py
# =============================================================================
class TestHigh02MacroBreakpointRefinementRO:
    def _write_vcf(self, path: Path, records: list):
        hdr = pysam.VariantHeader()
        hdr.contigs.add("chr1", 50_000_000)
        hdr.info.add("SVTYPE", 1, "String", "Type")
        hdr.info.add("END", 1, "Integer", "End")
        hdr.info.add("SVLEN", 1, "Integer", "Length")
        hdr.info.add("HOMLEN", 1, "Integer", "Homlen")
        hdr.formats.add("GT", 1, "String", "GT")
        hdr.samples.add("S1")
        with pysam.VariantFile(str(path), "wz", header=hdr) as vf:
            for r in records:
                rec = hdr.new_record(
                    contig="chr1",
                    start=r["start"] - 1,
                    stop=r["end"],
                    alleles=("N", f"<{r['svtype']}>"),
                )
                rec.info["SVTYPE"] = r["svtype"]
                rec.info["SVLEN"] = (r["end"] - r["start"]) * (-1 if r["svtype"] == "DEL" else 1)
                if "HOMLEN" in r:
                    rec.info["HOMLEN"] = r["HOMLEN"]
                rec.filter.add("PASS")
                rec.samples["S1"]["GT"] = (0, 1)
                vf.write(rec)
        pysam.tabix_index(str(path), preset="vcf", force=True)

    def test_macro_cnv_rejects_1bp_abutting_adjacent_sv_and_accepts_high_ro_sv(self, tmp_path):
        cons_vcf = tmp_path / "cons.vcf.gz"
        sv_vcf = tmp_path / "sv.vcf.gz"
        out_vcf = tmp_path / "refined.vcf.gz"

        # Counterexample from HIGH-02:
        # 1) Macro DEL chr1:100,000-110,000 (10,001 bp) vs adjacent SV chr1:110,000-125,000 (15,001 bp):
        #    overlap = 1 bp, delta = 25,000 <= max_delta, RO = 1/15001 = 0.0067% -> MUST BE REJECTED!
        # 2) Genuine macro DEL chr1:300,000-350,000 (50,001 bp) vs intronic SV chr1:292,000-358,000 (66,001 bp):
        #    delta = 16,000, RO = 0.7576 >= 0.20 -> MUST BE ACCEPTED as PRECISE!
        self._write_vcf(
            cons_vcf,
            [
                {"start": 100_000, "end": 110_000, "svtype": "DEL"},
                {"start": 300_000, "end": 350_000, "svtype": "DEL"},
            ],
        )
        self._write_vcf(
            sv_vcf,
            [
                {"start": 110_000, "end": 125_000, "svtype": "DEL", "HOMLEN": 2},
                {"start": 292_000, "end": 358_000, "svtype": "DEL", "HOMLEN": 2},
            ],
        )

        subprocess.run(
            [
                sys.executable,
                str(BIN_DIR / "refine_breakpoints.py"),
                "--consensus-vcf",
                str(cons_vcf),
                "--sv-vcf",
                str(sv_vcf),
                "--output-vcf",
                str(out_vcf),
                "--max-delta",
                "25000",
                "--min-recip-overlap",
                "0.20",
            ],
            check=True,
            capture_output=True,
            text=True,
        )

        with pysam.VariantFile(str(out_vcf)) as vf:
            recs = list(vf)
        assert len(recs) == 2
        # Call 1: 1-bp abutting adjacent SV MUST NOT overwrite coordinates or stamp PRECISE
        assert recs[0].pos == 100_000
        assert recs[0].stop == 110_000
        assert "PRECISE" not in recs[0].info
        assert "IMPRECISE" in recs[0].info
        assert recs[0].info["MECH"] == "UNREFINED"
        # Call 2: genuine macro refinement succeeds
        assert recs[1].pos == 292_000
        assert recs[1].stop == 358_000
        assert "PRECISE" in recs[1].info
        assert recs[1].info["MECH"] == "NHEJ"

    def test_multiallelic_alt_respects_info_svtype_dup(self):
        rb = _load_bin("refine_breakpoints", "refine_breakpoints.py")
        assert rb.normalize_svtype("<DEL>,<DUP>", {"SVTYPE": "DUP"}) == "DUP"
        assert rb.normalize_svtype("<DEL>", {"SVTYPE": "CNV"}) == "DEL"


# =============================================================================
# 3. HIGH-03: bin/merge_consensus_cohort.py
# =============================================================================
class TestHigh03CohortMergeAllosomalANAndHaploidGT:
    def _make_sample_vcf(self, path: Path, sample_id: str, records: list):
        hdr = pysam.VariantHeader()
        hdr.contigs.add("chr1", 248_956_422)
        hdr.contigs.add("chrX", 156_040_895)
        hdr.contigs.add("chrY", 57_227_415)
        hdr.add_meta("ALT", items=[("ID", "DEL"), ("Description", "Deletion")])
        hdr.add_meta("ALT", items=[("ID", "DUP"), ("Description", "Duplication")])
        hdr.info.add("END", 1, "Integer", "End")
        hdr.info.add("SVTYPE", 1, "String", "Type")
        hdr.info.add("SVLEN", 1, "Integer", "Len")
        hdr.info.add("TOOLS", ".", "String", "Tools")
        hdr.formats.add("GT", 1, "String", "GT")
        hdr.formats.add("CONCORDANCE", 1, "Integer", "Conc")
        hdr.formats.add("QUAL_NORM", 1, "Float", "QN")
        hdr.samples.add(sample_id)
        with pysam.VariantFile(str(path), "w", header=hdr) as vf:
            for chrom, pos, end, svtype, gt in records:
                rec = hdr.new_record(
                    contig=chrom,
                    start=pos - 1,
                    stop=end,
                    alleles=("N", f"<{svtype}>"),
                )
                rec.info["SVTYPE"] = svtype
                rec.info["SVLEN"] = -(end - pos) if svtype == "DEL" else (end - pos)
                rec.info["TOOLS"] = "CANOES"
                rec.samples[sample_id]["GT"] = gt
                rec.samples[sample_id]["CONCORDANCE"] = 2
                rec.samples[sample_id]["QUAL_NORM"] = 400.0
                vf.write(rec)

    def test_sex_aware_nonpar_chrx_chry_an_af_and_haploid_gt_preservation(self, tmp_path):
        # 4-sample cohort: 2 euploid males (M1, M2) + 2 euploid females (F1, F2)
        # Expected AN: chr1 = 8, chrX PAR1 = 8, chrX non-PAR = M + 2F = 6, chrY non-PAR = M = 2
        v_m1 = tmp_path / "M1.vcf"
        v_m2 = tmp_path / "M2.vcf"
        v_f1 = tmp_path / "F1.vcf"
        v_f2 = tmp_path / "F2.vcf"
        self._make_sample_vcf(
            v_m1,
            "M1",
            [
                ("chr1", 100_000, 110_000, "DEL", (0, 1)),
                ("chrX", 500_000, 510_000, "DEL", (0, 1)),         # PAR1 (diploid -> AN=8)
                ("chrX", 50_000_000, 50_010_000, "DEL", (1,)),     # non-PAR chrX haploid (1,)
                ("chrY", 15_000_000, 15_010_000, "DEL", (1,)),     # non-PAR chrY haploid (1,)
            ],
        )
        self._make_sample_vcf(v_m2, "M2", [])
        self._make_sample_vcf(
            v_f1,
            "F1",
            [
                ("chrX", 50_000_000, 50_010_000, "DEL", (0, 1)),   # female het carrier on non-PAR chrX
            ],
        )
        self._make_sample_vcf(v_f2, "F2", [])

        sexinfo = tmp_path / "sexinfo.tsv"
        sexinfo.write_text(
            "#SampleID\tSexOrKaryotype\tKaryotypeCode\tAneuploidyFlag\tChrX_Ploidy\tChrY_Ploidy\n"
            "M1\tM\t46,XY\tFalse\t1\t1\n"
            "M2\tM\t46,XY\tFalse\t1\t1\n"
            "F1\tF\t46,XX\tFalse\t2\t0\n"
            "F2\tF\t46,XX\tFalse\t2\t0\n",
            encoding="utf-8",
        )

        out_vcf = tmp_path / "cohort_sexaware.vcf"
        subprocess.run(
            [
                sys.executable,
                str(BIN_DIR / "merge_consensus_cohort.py"),
                "--input-vcfs",
                str(v_m1),
                str(v_m2),
                str(v_f1),
                str(v_f2),
                "--sex-info",
                str(sexinfo),
                "--output-vcf",
                str(out_vcf),
            ],
            check=True,
        )

        with pysam.VariantFile(str(out_vcf)) as vf:
            by_key = {(r.chrom, r.pos): r for r in vf}

        _scalar = lambda v: v[0] if isinstance(v, tuple) else v
        # Autosome: AN = 8, AC = 1, AF = 0.125
        r_auto = by_key[("chr1", 100_000)]
        assert r_auto.info["AN"] == 8 and _scalar(r_auto.info["AC"]) == 1
        assert _scalar(r_auto.info["AF"]) == pytest.approx(1 / 8, abs=1e-5)

        # chrX PAR1: pseudoautosomal -> AN = 8, AC = 1
        r_par = by_key[("chrX", 500_000)]
        assert r_par.info["AN"] == 8 and _scalar(r_par.info["AC"]) == 1

        # chrX non-PAR: AN = M + 2F = 2 + 4 = 6; M1 haploid (1,) + F1 diploid (0,1) -> AC = 2, AF = 2/6
        r_x = by_key[("chrX", 50_000_000)]
        assert r_x.info["AN"] == 6
        assert _scalar(r_x.info["AC"]) == 2
        assert _scalar(r_x.info["AF"]) == pytest.approx(2 / 6, abs=1e-5)
        assert r_x.samples["M1"]["GT"] == (1,)       # Haploid preserved!
        assert r_x.samples["M2"]["GT"] == (0,)       # Hemizygous ref!
        assert r_x.samples["F1"]["GT"] == (0, 1)
        assert r_x.samples["F2"]["GT"] == (0, 0)

        # chrY non-PAR: AN = M = 2; M1 haploid (1,) -> AC = 1, AF = 0.50 (NOT 0.125!)
        r_y = by_key[("chrY", 15_000_000)]
        assert r_y.info["AN"] == 2
        assert _scalar(r_y.info["AC"]) == 1
        assert _scalar(r_y.info["AF"]) == pytest.approx(0.5, abs=1e-5)
        assert r_y.samples["M1"]["GT"] == (1,)
        assert r_y.samples["M2"]["GT"] == (0,)
        assert r_y.samples["F1"]["GT"] == (None,)    # Female has ploidy 0 on chrY
        assert r_y.samples["F2"]["GT"] == (None,)

    def test_haploid_gt_preserved_even_without_sexinfo(self, tmp_path):
        v1 = tmp_path / "S1.vcf"
        self._make_sample_vcf(v1, "S1", [("chrY", 15_000_000, 15_010_000, "DEL", (1,))])
        out_vcf = tmp_path / "cohort_nosex.vcf"
        subprocess.run(
            [
                sys.executable,
                str(BIN_DIR / "merge_consensus_cohort.py"),
                "--input-vcfs",
                str(v1),
                "--output-vcf",
                str(out_vcf),
            ],
            check=True,
        )
        with pysam.VariantFile(str(out_vcf)) as vf:
            recs = list(vf)
        assert len(recs) == 1
        assert recs[0].samples["S1"]["GT"] == (1,)
        assert recs[0].info["AN"] == 1


# =============================================================================
# 4. HIGH-10: bin/aggregate_denet_telemetry.py & bin/optimise_resources_from_denet.py
# =============================================================================
class TestHigh10DenetTelemetryAndOptimiserMath:
    def test_iec_binary_memory_parsing_including_pb_pib(self):
        opt = _load_bin("optimise_resources_from_denet", "optimise_resources_from_denet.py")
        assert opt.parse_mem_gb("1024 MB") == pytest.approx(1.0, rel=1e-9)
        assert opt.parse_mem_gb("1024 MiB") == pytest.approx(1.0, rel=1e-9)
        assert opt.parse_mem_gb("1048576 KB") == pytest.approx(1.0, rel=1e-9)
        assert opt.parse_mem_gb("1 GB") == pytest.approx(1.0, rel=1e-9)
        assert opt.parse_mem_gb("1 GiB") == pytest.approx(1.0, rel=1e-9)
        assert opt.parse_mem_gb("1 TB") == pytest.approx(1024.0, rel=1e-9)
        assert opt.parse_mem_gb("1 PB") == pytest.approx(1024.0 ** 2, rel=1e-9)
        assert opt.parse_mem_gb("2 PiB") == pytest.approx(2.0 * (1024.0 ** 2), rel=1e-9)

    def test_adaptive_polling_dt_weighting_attach_probe_exclusion_and_perf_floor(self, tmp_path):
        agg = _load_bin("aggregate_denet_telemetry", "aggregate_denet_telemetry.py")

        # 1) Adaptive polling: 5 rapid startup ticks (200 ms apart, cpu=5%, rss=100 MB) +
        #    5 steady ticks (1000 ms apart, cpu=100%, rss=2000 MB).
        #    Unweighted mean CPU = 52.5%; dt_ms-weighted mean CPU MUST be > 75%!
        #    Perf has only 12.7M cycles on 1 tick (5 ms bash startup) -> mean_ipc MUST be ""!
        adapt_jsonl = tmp_path / "EXTRACT_FEATURES.1.1.denet.jsonl"
        lines = [json.dumps({"kind": "env", "ts_ms": 0, "host": "n01"})]
        ts = 0
        for i in range(5):
            perf = {"cycles": 12_700_000, "instructions": 10_400_000, "cache_refs": 50_000, "cache_misses": 6_700} if i == 0 else {}
            lines.append(
                json.dumps(
                    {
                        "kind": "tree",
                        "ts_ms": ts,
                        "aggregated": {
                            "cpu_usage": 5.0,
                            "mem_rss_kb": 100 * 1024,
                            "mem_vms_kb": 200 * 1024,
                            "thread_count": 1,
                            "process_count": 1,
                            "disk_read_bytes": 0,
                            "disk_write_bytes": 0,
                            "uptime_secs": i,
                            "perf": perf,
                        },
                    }
                )
            )
            ts += 200
        for i in range(5):
            ts += 1000
            lines.append(
                json.dumps(
                    {
                        "kind": "tree",
                        "ts_ms": ts,
                        "aggregated": {
                            "cpu_usage": 100.0,
                            "mem_rss_kb": 2000 * 1024,
                            "mem_vms_kb": 4000 * 1024,
                            "thread_count": 1,
                            "process_count": 1,
                            "disk_read_bytes": 1024**3,
                            "disk_write_bytes": 0,
                            "uptime_secs": 1 + i,
                        },
                    }
                )
            )
        adapt_jsonl.write_text("\n".join(lines) + "\n", encoding="utf-8")
        rec = agg.parse_jsonl(adapt_jsonl)
        assert rec["mean_cpu_percent"] > 75.0, f"Expected dt-weighted mean CPU > 75%, got {rec['mean_cpu_percent']}"
        assert rec["median_rss_mb"] == pytest.approx(2000.0, abs=1.0)
        assert rec["is_attach_probe"] is False
        assert rec["mean_ipc"] == ""
        assert rec["llc_miss_rate_pct"] == ""

        # 2) Valid multi-tick high-cycle perf workload (>= 1e9 cycles across >= 5 ticks) DOES report IPC/LLC
        perf_jsonl = tmp_path / "HIGH_PERF.1.1.denet.jsonl"
        p_lines = []
        for i in range(6):
            p_lines.append(
                json.dumps(
                    {
                        "kind": "tree",
                        "ts_ms": i * 1000,
                        "aggregated": {
                            "cpu_usage": 100.0,
                            "mem_rss_kb": 512 * 1024,
                            "mem_vms_kb": 1024 * 1024,
                            "thread_count": 1,
                            "process_count": 1,
                            "disk_read_bytes": 0,
                            "disk_write_bytes": 0,
                            "uptime_secs": i,
                            "perf": {
                                "cycles": 500_000_000,
                                "instructions": 1_000_000_000,
                                "cache_refs": 500_000,
                                "cache_misses": 25_000,
                            },
                        },
                    }
                )
            )
        perf_jsonl.write_text("\n".join(p_lines) + "\n", encoding="utf-8")
        rec_p = agg.parse_jsonl(perf_jsonl)
        assert rec_p["mean_ipc"] == pytest.approx(2.0, abs=1e-3)
        assert rec_p["llc_miss_rate_pct"] == pytest.approx(5.0, abs=1e-2)

        # 3) Short live-attach probe (attached at uptime 640s for 11s) sets is_attach_probe=True & duration=651s
        attach_jsonl = tmp_path / "GEN_EXOMEDEPTH_COUNTS.1.1.denet.jsonl"
        attach_jsonl.write_text(
            "\n".join(
                [
                    json.dumps({"kind": "tree", "ts_ms": 1000, "aggregated": {"cpu_usage": 80.0, "mem_rss_kb": 1024**2, "uptime_secs": 640}}),
                    json.dumps({"kind": "tree", "ts_ms": 12000, "aggregated": {"cpu_usage": 80.0, "mem_rss_kb": 1024**2, "uptime_secs": 651}}),
                ]
            )
            + "\n",
            encoding="utf-8",
        )
        rec_a = agg.parse_jsonl(attach_jsonl)
        assert rec_a["is_attach_probe"] is True
        assert rec_a["probe_span_secs"] == pytest.approx(11.0, abs=0.1)
        assert rec_a["duration_secs"] == pytest.approx(651.0, abs=0.1)

    def test_optimiser_cpu_downgrade_exit143_io_separation_and_cohort_scaling_floor(self, tmp_path):
        opt = _load_bin("optimise_resources_from_denet", "optimise_resources_from_denet.py")

        # Short attach probe (11s window on 651s uptime) + physical disk read = 0.2 GB (vs trace rchar = 80 GB!)
        denet_dir = tmp_path / "denet"
        denet_dir.mkdir()
        (denet_dir / "GENERATE_WINDOWS.1.1.denet.jsonl").write_text(
            "\n".join(
                [
                    json.dumps({"kind": "tree", "ts_ms": 1000, "aggregated": {"cpu_usage": 123.1, "mem_rss_kb": 512 * 1024, "disk_read_bytes": 200 * 1024**2, "uptime_secs": 500}}),
                    json.dumps({"kind": "tree", "ts_ms": 12000, "aggregated": {"cpu_usage": 123.1, "mem_rss_kb": 512 * 1024, "disk_read_bytes": 200 * 1024**2, "uptime_secs": 511}}),
                ]
            )
            + "\n",
            encoding="utf-8",
        )

        trace_file = tmp_path / "trace.txt"
        trace_file.write_text(
            "task_id\thash\tnative_id\tname\tstatus\texit\tsubmit\tduration\trealtime\t%cpu\tpeak_rss\tpeak_vmem\trchar\twchar\tattempt\tcpus\tmemory\ttime\n"
            # GENERATE_WINDOWS: 2 CPUs, 123.1% CPU, 80 GB syscall rchar (but denet physical disk_read = 0.2 GB!), 1h real duration
            "1\taa/1\t10\tCLAMMS:GENERATE_WINDOWS (w0)\tCOMPLETED\t0\t00:00\t1h\t1h\t123.1%\t512 MB\t1 GB\t80 GB\t0\t1\t2\t4 GB\t2h\n"
            # SLURM exit 143 walltime kill on RUN_XHMM
            "2\taa/2\t11\tXHMM:RUN_XHMM (x0)\tFAILED\t143\t00:00\t4h\t4h\t95%\t4 GB\t6 GB\t1 GB\t0\t1\t1\t8 GB\t4h\n"
            "3\taa/3\t12\tXHMM:RUN_XHMM (x1)\tCOMPLETED\t0\t00:00\t3h\t3h\t95%\t4 GB\t6 GB\t1 GB\t0\t2\t1\t8 GB\t8h\n"
            # GERMLINE_CNV_CALLER_COHORT on small cohort (2 GB RSS vs 24 GB req) -> MUST NOT shrink to 3 GB!
            "4\taa/4\t13\tGATK_GCNV:GERMLINE_CNV_CALLER_COHORT (s0)\tCOMPLETED\t0\t00:00\t30m\t30m\t400%\t2 GB\t4 GB\t2 GB\t0\t1\t8\t24 GB\t24h\n",
            encoding="utf-8",
        )

        denet_by_proc = opt.load_denet_records([str(denet_dir)])
        trace_by_proc, fails_by_proc = opt.load_trace_records([str(trace_file)])
        rows = {r["process_name"]: r for r in opt.synthesise_recommendations(denet_by_proc, trace_by_proc, fails_by_proc)}

        # 1) GENERATE_WINDOWS at 123.1% CPU MUST NOT downgrade 2 -> 1 or flag CPU_OVERALLOCATED or false IO_BOUND from rchar
        gw = rows["GENERATE_WINDOWS"]
        assert gw["rec_cpus"] == 2, f"GENERATE_WINDOWS throttled to {gw['rec_cpus']} CPU!"
        assert "CPU_OVERALLOCATED" not in gw["diagnostics"]
        assert "IO_BOUND_USE_SCRATCH_OR_SMALLER_BATCH" not in gw["diagnostics"]
        # Attach probe (511s) excluded from dur_all -> max_dur_min reflects real 60.0m trace duration
        assert gw["max_dur_min"] == pytest.approx(60.0, abs=0.1)

        # 2) Exit 143 caught as walltime kill on RUN_XHMM
        xhmm = rows["RUN_XHMM"]
        assert xhmm["timeout_140"] == 1
        assert "TIME_TIMEOUT_RISK" in xhmm["diagnostics"]
        assert xhmm["rec_time_h"] >= 16 or xhmm["rec_time_h"] >= 12  # 8h * 2.0 -> 16h snapped to 24h tier

        # 3) GERMLINE_CNV_CALLER_COHORT protected by O(N) scaling safety floor (>= 16 GB, never 3 GB!)
        gcnv = rows["GERMLINE_CNV_CALLER_COHORT"]
        assert gcnv["rec_mem_gb"] >= 16, f"O(N) cohort caller dangerously shrunk to {gcnv['rec_mem_gb']} GB!"
        assert "COHORT_O_N_MEMORY_SCALING_FLOOR" in gcnv["diagnostics"]


# =============================================================================
# 5. #160 RED-TEAM EXPLOIT REMEDIATION REGRESSION TESTS (CRIT-03..10, HIGH/MED)
# =============================================================================
class TestRedTeam160Fixes:
    def test_crit03_estimate_contamination_af_only_and_uncompressed_vcf(self, tmp_path):
        ec = _load_bin("estimate_contamination", "estimate_contamination.py")
        # Standard AF-only VCF (NO POPMAX_AF / NO GNOMAD_AF headers!) + uncompressed .vcf
        vcf_p = tmp_path / "common_snps.vcf"
        vcf_p.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=1000000>\n"
            '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr1\t10500\trs1\tA\tG\t100\tPASS\tAF=0.35\n"
            "chr1\t50000\trs2\tC\tT\t100\tPASS\tAF=0.40\n",
            encoding="utf-8",
        )
        # 1) Uncompressed .vcf streams gracefully without crashing or returning 0
        snps_plain = ec._load_common_snps(str(vcf_p), [("chr1", 10000, 20000)])
        assert len(snps_plain) == 1 and snps_plain[0][1] == 10499 and snps_plain[0][4] == pytest.approx(0.35)

        # 2) Tabix-indexed AF-only .vcf.gz does NOT crash with ValueError: Invalid header
        vcf_gz = tmp_path / "common_snps.vcf.gz"
        pysam.tabix_compress(str(vcf_p), str(vcf_gz), force=True)
        pysam.tabix_index(str(vcf_gz), preset="vcf", force=True)
        snps_gz = ec._load_common_snps(str(vcf_gz), [("chr1", 10000, 20000)])
        assert len(snps_gz) == 1 and snps_gz[0][4] == pytest.approx(0.35)

    def test_crit04_normalise_no_bel_bytes_and_nan_inf_guarded(self, tmp_path):
        in_vcf = tmp_path / "multi_nan.vcf"
        in_vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=1000000>\n"
            '##ALT=<ID=DEL,Description="Deletion">\n'
            '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
            '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">\n'
            '##INFO=<ID=QUAL_NORM,Number=1,Type=Float,Description="Stale">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
            '##FORMAT=<ID=SQ,Number=1,Type=Float,Description="SQ">\n'
            '##FORMAT=<ID=Q_SOME,Number=1,Type=Float,Description="Q_SOME">\n'
            '##FORMAT=<ID=Q_EXACT,Number=1,Type=Float,Description="Q_EXACT">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
            "chr1\t10000\tv1\tN\t<DEL>\t.\tPASS\tEND=20000;SVTYPE=DEL;QUAL_NORM=nan\tGT:SQ:Q_SOME:Q_EXACT\t0/1:inf:nan:nan\t0/1:60:55:20\n"
            "chr1\t30000\tv2\tN\t<DEL>\t.\tPASS\tEND=40000;SVTYPE=DEL\tGT:SQ:Q_SOME:Q_EXACT\t0/1:60:55:20\t0/1:70:60:25\n",
            encoding="utf-8",
        )
        out_xhmm = tmp_path / "out_xhmm.vcf"
        subprocess.run(
            [
                sys.executable,
                str(BIN_DIR / "normalise_cnv_caller_quality_scores.py"),
                "--input", str(in_vcf),
                "--output", str(out_xhmm),
                "--caller", "xhmm",
            ],
            check=True,
        )
        raw_bytes = out_xhmm.read_bytes()
        assert b"\x07" not in raw_bytes, "Raw ASCII BEL (\\x07) leaked into multi-sample VCF!"
        with pysam.VariantFile(str(out_xhmm)) as vf:
            recs = list(vf)
        # v1 had SQ=inf and stale QUAL_NORM=nan -> MUST NOT coerce to QUAL=1000 or leak nan/inf!
        assert recs[0].qual is None
        assert "QUAL_NORM" not in recs[0].info
        assert recs[0].samples["S1"].get("OQ") is None
        assert recs[0].samples["S2"]["OAS"] == "."
        # v2 valid record succeeds cleanly with no \x07 in S2
        assert recs[1].qual is not None and recs[1].qual > 0
        assert recs[1].samples["S2"]["OAS"] == "."

    def test_crit05_07_08_pysam_end_svlen_missing_svtype_and_samefile(self, tmp_path):
        # VCF with missing ##INFO=<ID=SVTYPE>, drifted SVLEN=-12000 on END=60000, and SVLEN=. on END=35000
        vcf_p = tmp_path / "hostile.vcf"
        vcf_p.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=1000000>\n"
            '##ALT=<ID=DEL,Description="Deletion">\n'
            '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
            '##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="Len">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "chr1\t10000\tv1\tN\t<DEL>\t50\tPASS\tEND=20000;SVLEN=-10001\tGT\t0/1\n"
            "chr1\t30000\tv2\tN\t<DEL>\t50\tPASS\tEND=35000;SVLEN=.\tGT\t0/1\n"
            "chr1\t50000\tv3\tN\t<DEL>\t50\tPASS\tEND=60000;SVLEN=-12000\tGT\t0/1\n"
            "chr1\t70000\tv4\tN\t<DEL>\t50\tPASS\tEND=80000\tGT\t0/1\n",
            encoding="utf-8",
        )
        # 1) vcf_to_classifycnv_bed.py preserves exact END=20000, 35000, 60000, 80000 (0-based starts)
        out_bed = tmp_path / "calls.bed"
        subprocess.run([sys.executable, str(BIN_DIR / "vcf_to_classifycnv_bed.py"), str(vcf_p), str(out_bed)], check=True)
        bed_rows = [ln.split("\t") for ln in out_bed.read_text(encoding="utf-8").strip().splitlines()]
        assert bed_rows == [
            ["chr1", "9999", "20000", "DEL"],
            ["chr1", "29999", "35000", "DEL"],
            ["chr1", "49999", "60000", "DEL"],
            ["chr1", "69999", "80000", "DEL"],
        ], f"Unexpected ClassifyCNV BED coordinates: {bed_rows}"

        # 2) filter_rare_cnvs.py filter_vcf_by_rare_keys retains v1 (END=20000 despite SVLEN=-10001) & handles SameFileError
        rare_keys = tmp_path / "rare_keys.tsv"
        rare_keys.write_text("chr1\t10000\t20000\tDEL\nchr1\t30000\t35000\tDEL\n", encoding="utf-8")
        frc = _load_bin("filter_rare_cnvs", "filter_rare_cnvs.py")
        out_gz = str(tmp_path / "rare_out.vcf.gz")
        out_plain = str(tmp_path / "rare_out.vcf")
        kept = frc.filter_vcf_by_rare_keys(str(vcf_p), str(rare_keys), out_gz, uncompressed_vcf=out_plain)
        assert kept == 2
        assert Path(out_gz).is_file() and Path(out_plain).is_file()

        # 3) classifycnv_annotate_vcf.py & stratify-vcf-by-acmg.py handle missing SVTYPE header + SVLEN=. + exact END
        scoresheet = tmp_path / "Scoresheet.txt"
        scoresheet.write_text(
            "VariantID\tChromosome\tStart\tEnd\tType\tClassification\tTotal score\n"
            "1\tchr1\t49999\t60000\tDEL\tPathogenic\t1.05\n"
            "2\tchr1\t69999\t80000\tDEL\tLikely_pathogenic\t0.92\n",
            encoding="utf-8",
        )
        out_ccnv = tmp_path / "ccnv_annot.vcf.gz"
        subprocess.run(
            [
                sys.executable,
                str(BIN_DIR / "classifycnv_annotate_vcf.py"),
                "--input-vcf", str(vcf_p),
                "--classifycnv-scoresheet", str(scoresheet),
                "--output-vcf", str(out_ccnv),
            ],
            check=True,
        )
        with pysam.VariantFile(str(out_ccnv)) as vf:
            ccnv_recs = list(vf)
        # v2 (SVLEN=.) and v4 (END-only) preserve exact END; v3 matched 49999..60000 despite SVLEN=-12000
        assert "END=35000" in str(ccnv_recs[1])
        assert ccnv_recs[2].info["CLASSIFYCNV_CLASS"] == "Pathogenic"
        assert ccnv_recs[2].info["CLASSIFYCNV_SCORE"] == pytest.approx(1.05)
        assert "END=80000" in str(ccnv_recs[3])
        assert ccnv_recs[3].info["CLASSIFYCNV_CLASS"] == "Likely_pathogenic"

        annotsv_tsv = tmp_path / "annotsv.tsv"
        annotsv_tsv.write_text(
            "AnnotSV_ID\tSV_chrom\tSV_start\tSV_end\tSV_type\tAnnotation_mode\tACMG_class\tAnnotSV_ranking_score\tGene_name\n"
            "a1\tchr1\t50000\t60000\tDEL\tfull\t5\t1.05\tTBX1\n"
            "a2\tchr1\t70000\t80000\tDEL\tfull\t5\t1.00\tSHANK3\n",
            encoding="utf-8",
        )
        out_strat = tmp_path / "strat_out"
        subprocess.run(
            [
                sys.executable,
                str(BIN_DIR / "stratify-vcf-by-acmg.py"),
                "--input-vcf", str(vcf_p),
                "--annotsv-tsv", str(annotsv_tsv),
                "--output-pattern", "acmg{score}.vcf.gz",
                "--outdir", str(out_strat),
            ],
            check=True,
        )
        acmg5_p = out_strat / "acmg5.vcf.gz"
        assert acmg5_p.is_file()
        with pysam.VariantFile(str(acmg5_p)) as vf:
            s5_recs = list(vf)
        assert len(s5_recs) == 2
        assert s5_recs[0].info["ACMG_CLASS"] == "5" and s5_recs[0].info["ANNOTSV_GENES"] == "TBX1"
        assert s5_recs[1].info["ACMG_CLASS"] == "5" and "END=80000" in str(s5_recs[1])

    def test_crit06_query_manifest_sql_injection_blocked(self, tmp_path):
        import sqlite3
        db_p = tmp_path / "test.sqlite"
        conn = sqlite3.connect(str(db_p))
        conn.execute("CREATE TABLE manifest (Thesis_Suite_Code TEXT, Callers TEXT, Min_K INT)")
        conn.execute("CREATE TABLE secret_table (token TEXT)")
        conn.execute("INSERT INTO manifest VALUES ('Suite A1', 'CANOES,CNVkit', 2)")
        conn.execute("INSERT INTO secret_table VALUES ('EXFILTRATED_PWN_TOKEN')")
        conn.commit()
        conn.close()

        # Apostrophe no longer crashes SQL syntax
        r1 = subprocess.run(
            [sys.executable, str(BIN_DIR / "query_manifest.py"), "--db", str(db_p), "--caller", "O'Brien"],
            capture_output=True, text=True,
        )
        assert r1.returncode == 0 and "[Returned 0 row(s)" in r1.stdout

        # OR '1'='1 injection returns 0 rows (NOT Suite A1!)
        r2 = subprocess.run(
            [sys.executable, str(BIN_DIR / "query_manifest.py"), "--db", str(db_p), "--suite", "NONE' OR '1'='1"],
            capture_output=True, text=True,
        )
        assert r2.returncode == 0 and "Suite A1" not in r2.stdout

        # UNION SELECT exfiltration returns 0 rows (NEVER secret token!)
        r3 = subprocess.run(
            [
                sys.executable, str(BIN_DIR / "query_manifest.py"), "--db", str(db_p),
                "--suite", "NONE' UNION SELECT token, 'x', 0 FROM secret_table --",
            ],
            capture_output=True, text=True,
        )
        assert r3.returncode == 0 and "EXFILTRATED_PWN_TOKEN" not in r3.stdout

    def test_high_med_qc_penalties_eval_bed_phen2gene_strvctvre_score_exomedepth(self, tmp_path):
        # 1) compute_sample_qc_penalties.py: NaN/Inf -> Tier 3 (Omega=0.10), empty preserves header, dedup conservative
        qc_in = tmp_path / "qc.tsv"
        qc_in.write_text(
            "SampleID\tMeanDepth\tDuplicationRate\tMeanCorrelation\tTargetBreadth10x\tMappingRate\n"
            "S_CORRUPT\tNaN\tInf\t-Inf\tNaN\tNaN\n"
            "S_DUP\t45.0\t0.10\t0.92\t0.90\t0.99\n"
            "S_DUP\t5.0\t0.60\t0.30\t0.20\t0.50\n",
            encoding="utf-8",
        )
        qc_out = tmp_path / "penalties.tsv"
        cert_out = tmp_path / "certified.txt"
        subprocess.run(
            [
                sys.executable, str(BIN_DIR / "compute_sample_qc_penalties.py"),
                "--qc-summary-tsv", str(qc_in), "--output-tsv", str(qc_out),
                "--certified-samples-out", str(cert_out),
            ],
            check=True,
        )
        qdf = pd.read_csv(qc_out, sep="\t").set_index("SampleID")
        assert len(qdf) == 2
        assert qdf.loc["S_CORRUPT", "QualityTier"] == 3 and qdf.loc["S_CORRUPT", "Omega"] == pytest.approx(0.10)
        assert qdf.loc["S_DUP", "QualityTier"] == 3  # Worst-case duplicate retained
        assert cert_out.read_text(encoding="utf-8").strip() == ""

        empty_qc = tmp_path / "empty_qc.tsv"
        empty_qc.write_text("SampleID\tMeanDepth\tDuplicationRate\tMeanCorrelation\n", encoding="utf-8")
        empty_out = tmp_path / "empty_pen.tsv"
        subprocess.run(
            [sys.executable, str(BIN_DIR / "compute_sample_qc_penalties.py"), "--qc-summary-tsv", str(empty_qc), "--output-tsv", str(empty_out)],
            check=True,
        )
        assert empty_out.read_text(encoding="utf-8").startswith("SampleID\tOmega\tQualityTier")

        # 2) evaluate_caller_performance.py: UCSC track/browser + BOM + negative/non-int coords
        ecp = _load_bin("evaluate_caller_performance", "evaluate_caller_performance.py")
        bed_p = tmp_path / "ucsc.bed"
        bed_p.write_text(
            "\ufeffbrowser position chr1:1-100000\r\n"
            'track name="targets"\r\n'
            "chr1\t-500\t1000\r\n"
            "chr1\tabc\t20000\r\n"
            "chr1\t10000\t20000\r\n",
            encoding="utf-8",
        )
        bdf = ecp.load_bed_file(str(bed_p))
        assert len(bdf) == 1 and int(bdf.iloc[0]["start"]) == 10000 and int(bdf.iloc[0]["end"]) == 20000

        # 3) run_phen2gene_wrapper.py: path traversal rejected, valid sample ID succeeds
        p2g = _load_bin("run_phen2gene_wrapper", "run_phen2gene_wrapper.py")
        with pytest.raises(ValueError, match="Invalid --sample-id"):
            p2g.run_sample_p2g("../ESCAPED_SAMPLE", "HP:0001250", str(tmp_path / "p2g_out"))
        ok_tsv = p2g.run_sample_p2g("S_VALID_01", "", str(tmp_path / "p2g_ok"))
        assert Path(ok_tsv).is_file()

        # 4) annotate_strvctvre.py: .txt TSV sniffed cleanly + Inf coords do not raise OverflowError
        astv = _load_bin("annotate_strvctvre", "annotate_strvctvre.py")
        txt_in = tmp_path / "in.txt"
        txt_in.write_text("SV_chrom\tSV_start\tSV_end\tSV_type\nchr1\t10000\tInf\tDEL\n", encoding="utf-8")
        txt_out = tmp_path / "out.tsv"
        subprocess.run([sys.executable, str(BIN_DIR / "annotate_strvctvre.py"), "--input", str(txt_in), "--output", str(txt_out)], check=True)
        odf = pd.read_csv(txt_out, sep="\t")
        assert list(odf.columns) == ["SV_chrom", "SV_start", "SV_end", "SV_type", "StrVCTVRE_score"]
        assert astv.lookup_strvctvre_tabix(object(), "chr1", "10000", "Inf", "DEL") != astv.lookup_strvctvre_tabix(object(), "chr1", "10000", "Inf", "DEL")  # NaN

        # 5) score_frequency_agnostic.py: ACMG_class=5 with pLI=Inf never silently drops to 0.0 Tier 3
        sfa = _load_bin("score_frequency_agnostic", "score_frequency_agnostic.py")
        sc, tier, crit = sfa.calculate_variant_score(pd.Series({"SV_type": "DEL", "gnomAD_pLI": "Inf", "LOEUF_bin": "-Inf", "ACMG_class": "5"}))
        assert sc >= 70.0 and "Tier 1" in tier and "ACMG_Class_5_Pathogenic" in crit

        # 6) run_exomedepth.R: UTF-8 BOM stripping present
        r_src = (BIN_DIR / "run_exomedepth.R").read_text(encoding="utf-8")
        assert 'fileEncoding = "UTF-8-BOM"' in r_src
