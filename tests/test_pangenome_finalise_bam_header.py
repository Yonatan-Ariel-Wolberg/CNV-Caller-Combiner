#!/usr/bin/env python3
"""
Regression test suite for FINALISE_PANGENOME_BAM (@SQ M5 sanitisation & index ordering)
in `modules/alignment/modules-pangenome.nf`.

Root cause guarded:
  HPRC v2.1 GRCh38 pangenome graphs convert non-ACGTN IUPAC ambiguity codes to 'N' on
  14 primary chromosomes (chr1, chr2, chr3, chr6, chr7, chr9, chr10, chr12, chr13,
  chr16, chr17, chr21, chr22, chrX), causing `vg giraffe --output-format bam` to emit
  @SQ M5 digests that disagree with standard GRCh38 `.dict`/`.interval_list` files
  despite 100% identical contig names (SN) and lengths (LN). HTSJDK/Picard
  (`CollectHsMetrics --VALIDATION_STRINGENCY STRICT`) and GATK reject conflicting
  M5 digests with `SequenceListsDifferException`, whereas clean `@SQ\tSN:<c>\tLN:<len>`
  lines derived strictly from `${fasta_fai}` match any reference dictionary with
  identical SN and LN.

Verifies:
  1. Static module contracts: zero hard-coded paths, clean FAI-derived @SQ emission
     (zero M5 preservation), `samtools index` strictly after final BAM write, and
     explicit post-finalisation M5=0 + .bai freshness verification gates.
  2. Live execution of the exact FINALISE_PANGENOME_BAM script extracted from
     `modules/alignment/modules-pangenome.nf` across:
       - PREFIX fast-path (PanSN GRCh38#0# contigs with conflicting M5/UR + extra FAI contigs)
       - REMAP path (out-of-order Ensembl bare contigs with conflicting M5)
       - Fail-fast error codes (exit 21 missing @RG, exit 23 unknown contig, exit 24 LN mismatch).
"""

import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest


REPO_ROOT = Path(__file__).resolve().parent.parent
PANGENOME_MOD = REPO_ROOT / "modules" / "alignment" / "modules-pangenome.nf"


def _find_samtools() -> str | None:
    found = shutil.which("samtools")
    if found:
        return found
    for cand in ("/opt/exp_soft/bioinf/samtools/1.23/bin/samtools",):
        if Path(cand).is_file() and os.access(cand, os.X_OK):
            return cand
    return None


def _extract_finalise_process(mod_text: str) -> str:
    m = re.search(
        r"process FINALISE_PANGENOME_BAM\s*\{(.+?)(?=\n// ---|\nprocess |\nworkflow |\Z)",
        mod_text,
        re.DOTALL,
    )
    assert m is not None, "FINALISE_PANGENOME_BAM process not found in modules-pangenome.nf"
    return m.group(1)


def _extract_finalise_script(mod_text: str) -> str:
    proc = _extract_finalise_process(mod_text)
    m = re.search(r"script:\s*.*?\n\s*\"\"\"\n(.+?)\n\s*\"\"\"", proc, re.DOTALL)
    assert m is not None, "script block not found in FINALISE_PANGENOME_BAM"
    return m.group(1)


def _render_finalise_script(
    script_tmpl: str,
    *,
    sample_id: str,
    unsorted_bam: Path,
    fasta_fai: Path,
    cpus: int = 2,
    mem_mb: int = 4096,
) -> str:
    """Substitute Nextflow Groovy template variables into the extracted bash script."""
    rendered = script_tmpl
    rendered = rendered.replace("${task.cpus}", str(cpus))
    rendered = rendered.replace("${task_mem_mb}", str(mem_mb))
    rendered = rendered.replace("${sample_id}", sample_id)
    rendered = rendered.replace("${unsorted_bam}", str(unsorted_bam))
    rendered = rendered.replace("${fasta_fai}", str(fasta_fai))
    # Unescape Groovy string escapes (\\t, \\r, \\n, \\$, \\\\) to real bash source
    rendered = rendered.replace("\\$", "$")
    rendered = rendered.replace("\\\\", "\\")
    return rendered


class TestFinalisePangenomeBamStaticContract:
    """Static verification of FINALISE_PANGENOME_BAM header sanitisation & index invariants."""

    def test_zero_hardcoded_host_paths_in_pangenome_module(self):
        txt = PANGENOME_MOD.read_text(encoding="utf-8")
        for forbidden in (
            "/spaces/",
            "/dataG/",
            "/dataB/",
            "/home/ywolberg",
            "/home/phelelani",
            "s3-us-west-2.amazonaws.com",
        ):
            assert forbidden not in txt, f"Hard-coded path/URL '{forbidden}' found in modules-pangenome.nf"

    def test_sq_emitted_cleanly_from_fai_without_preserving_vg_m5(self):
        script = _extract_finalise_script(PANGENOME_MOD.read_text(encoding="utf-8"))
        # Must NOT preserve raw BAM @SQ lines (which carry vg graph-derived M5 tags)
        assert "bam_sq_line" not in script, "FINALISE_PANGENOME_BAM must not copy vg @SQ lines verbatim"
        assert r'print "@SQ\\tSN:" c "\\tLN:" fai_len[c] > hdr_out' in script
        # Must enforce zero M5 tags in final @SQ verification gate
        assert "SQ_M5_CNT" in script
        assert "exit 25" in script

    def test_samtools_index_runs_after_final_bam_write_with_freshness_gate(self):
        script = _extract_finalise_script(PANGENOME_MOD.read_text(encoding="utf-8"))
        markdup_pos = script.rfind('samtools markdup')
        index_pos = script.find('samtools index')
        assert markdup_pos != -1 and index_pos != -1
        assert index_pos > markdup_pos, "samtools index MUST run strictly after final BAM markdup write"
        assert '-nt "${sample_id}.pangenome.bam.bai"' in script
        assert "exit 26" in script


@pytest.mark.skipif(_find_samtools() is None, reason="samtools binary not available")
class TestFinalisePangenomeBamEmpirical:
    """Live execution of the exact FINALISE_PANGENOME_BAM script with real samtools."""

    def _run_finalise(
        self,
        tmp_path: Path,
        sample_id: str,
        sam_text: str,
        fai_text: str,
    ) -> tuple[subprocess.CompletedProcess, Path]:
        samtools = _find_samtools()
        assert samtools is not None
        work = tmp_path / f"work_{sample_id}"
        work.mkdir(parents=True, exist_ok=True)
        in_sam = work / f"{sample_id}.unsorted.sam"
        in_bam = work / f"{sample_id}.pangenome.unsorted.bam"
        fai = work / "ref.fa.fai"
        in_sam.write_text(sam_text, encoding="utf-8")
        fai.write_text(fai_text, encoding="utf-8")

        subprocess.run([samtools, "view", "-bS", "-o", str(in_bam), str(in_sam)], check=True)

        script_tmpl = _extract_finalise_script(PANGENOME_MOD.read_text(encoding="utf-8"))
        bash_src = _render_finalise_script(
            script_tmpl,
            sample_id=sample_id,
            unsorted_bam=in_bam,
            fasta_fai=fai,
        )
        run_sh = work / "run_finalise.sh"
        run_sh.write_text("#!/usr/bin/env bash\n" + bash_src + "\n", encoding="utf-8")

        env = dict(os.environ)
        env["PATH"] = f"{Path(samtools).parent}:{env.get('PATH', '')}"
        res = subprocess.run(
            ["bash", str(run_sh)],
            cwd=str(work),
            env=env,
            capture_output=True,
            text=True,
            timeout=60,
        )
        return res, work

    def test_prefix_fast_path_strips_conflicting_vg_m5_and_indexes_after_write(self, tmp_path):
        samtools = _find_samtools()
        assert samtools is not None
        # Simulate exact HPRC v2.1 chr1 & chr22 conflicting M5 digests + PanSN prefixes
        sam_text = (
            "@HD\tVN:1.6\tSO:unsorted\n"
            "@SQ\tSN:GRCh38#0#chr1\tLN:1000\tM5:2648ae1bacce4ec4b6cf337dcae37816\tUR:file:/fake/hprc.fa\n"
            "@SQ\tSN:GRCh38#0#chr22\tLN:1000\tM5:bd85195c4feed92050f02aabe5664435\n"
            "@RG\tID:S_PREFIX\tSM:S_PREFIX\n"
            "@PG\tID:0\tPN:vg\n"
            "r1\t99\tGRCh38#0#chr1\t100\t60\t50M\t=\t250\t200\t" + "A" * 50 + "\t" + "I" * 50 + "\tRG:Z:S_PREFIX\n"
            "r1\t147\tGRCh38#0#chr1\t250\t60\t50M\t=\t100\t-200\t" + "T" * 50 + "\t" + "I" * 50 + "\tRG:Z:S_PREFIX\n"
            "r2\t99\tGRCh38#0#chr22\t300\t60\t50M\t=\t450\t200\t" + "C" * 50 + "\t" + "I" * 50 + "\tRG:Z:S_PREFIX\n"
            "r2\t147\tGRCh38#0#chr22\t450\t60\t50M\t=\t300\t-200\t" + "G" * 50 + "\t" + "I" * 50 + "\tRG:Z:S_PREFIX\n"
        )
        fai_text = (
            "chr1\t1000\t6\t60\t61\n"
            "chr22\t1000\t1024\t60\t61\n"
            "chr1_KI270762v1_alt\t500\t2050\t60\t61\n"
            "chrUn_decoy\t300\t2570\t60\t61\n"
        )
        res, work = self._run_finalise(tmp_path, "S_PREFIX", sam_text, fai_text)
        assert res.returncode == 0, f"FINALISE failed:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"

        out_bam = work / "S_PREFIX.pangenome.bam"
        out_bai = work / "S_PREFIX.pangenome.bam.bai"
        assert out_bam.is_file() and out_bam.stat().st_size > 0
        assert out_bai.is_file() and out_bai.stat().st_size > 0
        assert out_bai.stat().st_mtime >= out_bam.stat().st_mtime, ".bai must not be older than .bam"

        subprocess.run([samtools, "quickcheck", "-v", str(out_bam)], check=True)
        hdr = subprocess.check_output([samtools, "view", "--no-PG", "-H", str(out_bam)], text=True)
        sq_lines = [l for l in hdr.splitlines() if l.startswith("@SQ\t")]
        assert sq_lines == [
            "@SQ\tSN:chr1\tLN:1000",
            "@SQ\tSN:chr22\tLN:1000",
            "@SQ\tSN:chr1_KI270762v1_alt\tLN:500",
            "@SQ\tSN:chrUn_decoy\tLN:300",
        ], f"Unexpected @SQ lines: {sq_lines}"
        assert all("M5:" not in l and "UR:" not in l for l in sq_lines)

        rg_lines = [l for l in hdr.splitlines() if l.startswith("@RG\t")]
        assert len(rg_lines) == 1
        assert "\tLB:S_PREFIX" in rg_lines[0] and "\tPL:ILLUMINA" in rg_lines[0]

        pg_lines = [l for l in hdr.splitlines() if l.startswith("@PG\t")]
        assert any("PN:vg" in l for l in pg_lines), f"Missing PN:vg in @PG lines: {pg_lines}"

        reads = subprocess.check_output([samtools, "view", str(out_bam)], text=True).splitlines()
        assert len(reads) == 4
        assert {r.split("\t")[2] for r in reads} == {"chr1", "chr22"}

    def test_remap_path_reorders_contigs_and_strips_conflicting_m5(self, tmp_path):
        samtools = _find_samtools()
        assert samtools is not None
        # Reversed order & Ensembl bare contig names force REMAP path
        sam_text = (
            "@HD\tVN:1.6\tSO:unsorted\n"
            "@SQ\tSN:22\tLN:1000\tM5:bd85195c4feed92050f02aabe5664435\n"
            "@SQ\tSN:1\tLN:1000\tM5:2648ae1bacce4ec4b6cf337dcae37816\n"
            "@RG\tID:S_REMAP\tSM:S_REMAP\n"
            "@PG\tID:0\tPN:vg\n"
            "r1\t99\t22\t100\t60\t50M\t=\t200\t150\t" + "A" * 50 + "\t" + "I" * 50 + "\tRG:Z:S_REMAP\n"
            "r1\t147\t22\t200\t60\t50M\t=\t100\t-150\t" + "T" * 50 + "\t" + "I" * 50 + "\tRG:Z:S_REMAP\n"
            "r2\t99\t1\t100\t60\t50M\t=\t200\t150\t" + "C" * 50 + "\t" + "I" * 50 + "\tRG:Z:S_REMAP\n"
            "r2\t147\t1\t200\t60\t50M\t=\t100\t-150\t" + "G" * 50 + "\t" + "I" * 50 + "\tRG:Z:S_REMAP\n"
        )
        fai_text = (
            "chr1\t1000\t6\t60\t61\n"
            "chr22\t1000\t1024\t60\t61\n"
            "chrM\t500\t2050\t60\t61\n"
        )
        res, work = self._run_finalise(tmp_path, "S_REMAP", sam_text, fai_text)
        assert res.returncode == 0, f"REMAP failed:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"

        out_bam = work / "S_REMAP.pangenome.bam"
        out_bai = work / "S_REMAP.pangenome.bam.bai"
        assert out_bai.stat().st_mtime >= out_bam.stat().st_mtime

        hdr = subprocess.check_output([samtools, "view", "--no-PG", "-H", str(out_bam)], text=True)
        sq_lines = [l for l in hdr.splitlines() if l.startswith("@SQ\t")]
        assert sq_lines == [
            "@SQ\tSN:chr1\tLN:1000",
            "@SQ\tSN:chr22\tLN:1000",
            "@SQ\tSN:chrM\tLN:500",
        ]
        reads = subprocess.check_output([samtools, "view", str(out_bam)], text=True).splitlines()
        assert len(reads) == 4
        assert [r.split("\t")[2] for r in reads] == ["chr1", "chr1", "chr22", "chr22"]

    def test_fail_fast_on_contig_length_mismatch_unknown_contig_and_missing_rg(self, tmp_path):
        fai_text = "chr1\t1000\t6\t60\t61\n"
        # 1. Length mismatch -> exit 24
        sam_bad_len = (
            "@HD\tVN:1.6\tSO:unsorted\n"
            "@SQ\tSN:GRCh38#0#chr1\tLN:999\tM5:2648ae1bacce4ec4b6cf337dcae37816\n"
            "@RG\tID:S_LEN\tSM:S_LEN\n"
            "r1\t4\t*\t0\t0\t*\t*\t0\t0\tAAAA\tIIII\n"
        )
        res_len, _ = self._run_finalise(tmp_path, "S_LEN", sam_bad_len, fai_text)
        assert res_len.returncode == 24, f"Expected exit 24 for LN mismatch, got {res_len.returncode}: {res_len.stderr}"

        # 2. Unknown contig -> exit 23
        sam_bad_ctg = (
            "@HD\tVN:1.6\tSO:unsorted\n"
            "@SQ\tSN:GRCh38#0#chr99\tLN:1000\n"
            "@RG\tID:S_CTG\tSM:S_CTG\n"
            "r1\t4\t*\t0\t0\t*\t*\t0\t0\tAAAA\tIIII\n"
        )
        res_ctg, _ = self._run_finalise(tmp_path, "S_CTG", sam_bad_ctg, fai_text)
        assert res_ctg.returncode == 23, f"Expected exit 23 for unknown contig, got {res_ctg.returncode}: {res_ctg.stderr}"

        # 3. Missing @RG -> exit 21
        sam_no_rg = (
            "@HD\tVN:1.6\tSO:unsorted\n"
            "@SQ\tSN:GRCh38#0#chr1\tLN:1000\n"
            "r1\t4\t*\t0\t0\t*\t*\t0\t0\tAAAA\tIIII\n"
        )
        res_rg, _ = self._run_finalise(tmp_path, "S_NORG", sam_no_rg, fai_text)
        assert res_rg.returncode == 21, f"Expected exit 21 for missing @RG, got {res_rg.returncode}: {res_rg.stderr}"
