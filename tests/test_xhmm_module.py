#!/usr/bin/env python3
"""
Tests for the XHMM Nextflow module (modules/callers/modules-xhmm.nf).

Validates that the module correctly implements the XHMM CNV-calling pipeline
for exome sequencing from a cohort, producing per-sample VCF files that:
  1. Only contain CNVs actually called for that sample (GT-based filtering).
  2. Have the 'chr' prefix in the CHROM column of output VCFs.
  3. Use output filenames containing '_XHMM_' so gather_vcfs() can extract
     sample IDs (see main.nf get_id regex).
  4. Handle references both with and without chromosome 'chr' prefix
     in the CALC_GC_XHMM step.
"""

import os
import re

import pytest

NF_MODULE = "modules/callers/modules-xhmm.nf"


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _read_module(repo_root="."):
    path = os.path.join(repo_root, NF_MODULE)
    with open(path) as fh:
        return fh.read()


def _extract_process(module_text, process_name):
    """Return the body of a named process block, or None if not found."""
    match = re.search(
        rf"process {re.escape(process_name)}\s*\{{(.+?)(?=\nprocess |\nworkflow |\Z)",
        module_text,
        re.DOTALL,
    )
    return match.group(1) if match else None


def _extract_script(process_body):
    """Return the heredoc script block content from a process body."""
    match = re.search(r'"""\s*(.+?)\s*"""', process_body, re.DOTALL)
    return match.group(1) if match else ""


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def module_text():
    repo_root = os.path.join(os.path.dirname(__file__), "..")
    return _read_module(repo_root)


@pytest.fixture(scope="module")
def split_vcf_script(module_text):
    body = _extract_process(module_text, "SPLIT_VCF")
    assert body is not None, "SPLIT_VCF process not found in modules-xhmm.nf"
    return _extract_script(body)


@pytest.fixture(scope="module")
def calc_gc_script(module_text):
    body = _extract_process(module_text, "CALC_GC_XHMM")
    assert body is not None, "CALC_GC_XHMM process not found in modules-xhmm.nf"
    return _extract_script(body)


@pytest.fixture(scope="module")
def filter_cnvs_script(module_text):
    body = _extract_process(module_text, "FILTER_XHMM_CNVS")
    return _extract_script(body) if body else ""


# ---------------------------------------------------------------------------
# SPLIT_VCF tests
# ---------------------------------------------------------------------------

class TestSplitVcf:
    """SPLIT_VCF must produce per-sample VCFs named *_XHMM_output.vcf,
    filter by GT (not by FORMAT field missing-value checks), and add
    the 'chr' prefix to the CHROM column."""

    def test_output_glob_contains_xhmm(self, split_vcf_script):
        """Output file glob must contain '_XHMM_output.vcf' so gather_vcfs()
        can strip '_XHMM_...' to recover the sample ID."""
        assert "_XHMM_output.vcf" in split_vcf_script, (
            "SPLIT_VCF output files must be named *_XHMM_output.vcf "
            "(required for gather_vcfs() regex in main.nf)"
        )

    def test_gt_based_filter_used(self, split_vcf_script):
        """SPLIT_VCF must filter by GT (keep only non-ref, non-missing calls)
        rather than checking whether FORMAT float fields equal '.'."""
        # Correct approach: include only variants where GT != 0 (ref) and GT != . (missing)
        assert 'GT!="."' in split_vcf_script, (
            "SPLIT_VCF must exclude missing genotype (GT=\".\") records "
            "to keep only actual CNV calls"
        )
        assert 'GT!="0"' in split_vcf_script, (
            "SPLIT_VCF must exclude reference genotype (GT=\"0\") records "
            "so only samples with actual CNV calls are retained"
        )

    def test_no_format_field_string_comparison(self, split_vcf_script):
        """SPLIT_VCF must NOT use 'FORMAT/EQ=\".\"' style filtering, which is
        fragile for float FORMAT fields; GT-based filtering is correct."""
        assert 'FORMAT/EQ="."' not in split_vcf_script, (
            "SPLIT_VCF should not filter using FORMAT/EQ=\".\" string comparison; "
            "use GT-based filtering instead"
        )
        assert 'FORMAT/SQ="."' not in split_vcf_script, (
            "SPLIT_VCF should not filter using FORMAT/SQ=\".\" string comparison"
        )
        assert 'FORMAT/NDQ="."' not in split_vcf_script, (
            "SPLIT_VCF should not filter using FORMAT/NDQ=\".\" string comparison"
        )

    def test_chr_prefix_added(self, split_vcf_script):
        """SPLIT_VCF must resolve CHROM chr-prefixing against reference FAI (preserving GRCh37/GRCh38 parity)."""
        assert "chr" in split_vcf_script and (
            "!~ /^chr/" in split_vcf_script
            or "!~/^chr/" in split_vcf_script
            or "use_chr_prefix" in split_vcf_script
        ), (
            "SPLIT_VCF must resolve CHROM chr-prefixing consistently against the reference FAI"
        )

    def test_splits_by_sample_using_bcftools_query(self, split_vcf_script):
        """SPLIT_VCF must use 'bcftools query -l' to get the list of samples
        from the multi-sample VCF."""
        assert "bcftools query -l" in split_vcf_script, (
            "SPLIT_VCF must use 'bcftools query -l' to enumerate samples "
            "from the multi-sample XHMM VCF"
        )

    def test_uses_bcftools_view_per_sample(self, split_vcf_script):
        """SPLIT_VCF must call 'bcftools view -s' to extract each sample's column."""
        assert "bcftools view -s" in split_vcf_script, (
            "SPLIT_VCF must use 'bcftools view -s <sample>' to subset the VCF "
            "to a single sample before filtering"
        )


# ---------------------------------------------------------------------------
# CALC_GC_XHMM tests
# ---------------------------------------------------------------------------

class TestCalcGcXhmm:
    """CALC_GC_XHMM must handle references with and without 'chr' prefix."""

    def test_does_not_use_grep_chr_only(self, calc_gc_script):
        """CALC_GC_XHMM must not rely solely on 'grep ^chr', which would
        silently produce empty output for non-chr-prefixed references."""
        # The old broken pattern was: grep "^chr" gc.tmp
        assert 'grep "^chr" gc.tmp' not in calc_gc_script, (
            "CALC_GC_XHMM must not use 'grep \"^chr\" gc.tmp' which fails "
            "for references without a 'chr' chromosome prefix; use "
            "'grep -v \"^@\"' or equivalent instead"
        )

    def test_skips_at_headers(self, calc_gc_script):
        """CALC_GC_XHMM must skip SAM-style '@'-prefixed header lines from
        GATK AnnotateIntervals output."""
        assert (
            ("grep -v" in calc_gc_script and '"^@"' in calc_gc_script)
            or ("!/^@/" in calc_gc_script)
        ), (
            "CALC_GC_XHMM must skip '@'-prefixed header lines in gc.tmp "
            "(e.g., awk '!/^@/' or grep -v '^@')"
        )

    def test_skips_contig_header(self, calc_gc_script):
        """CALC_GC_XHMM must skip the 'CONTIG' column-header line that GATK
        AnnotateIntervals writes at the top of the data block."""
        assert "CONTIG" in calc_gc_script, (
            "CALC_GC_XHMM must filter out the 'CONTIG' column-header line "
            "produced by GATK AnnotateIntervals"
        )

    def test_outputs_locus_gc_txt(self, calc_gc_script):
        """CALC_GC_XHMM must write DATA.locus_GC.txt."""
        assert "DATA.locus_GC.txt" in calc_gc_script, (
            "CALC_GC_XHMM must output DATA.locus_GC.txt"
        )

    def test_outputs_extreme_gc_targets(self, calc_gc_script):
        """CALC_GC_XHMM must write extreme_gc_targets.txt."""
        assert "extreme_gc_targets.txt" in calc_gc_script, (
            "CALC_GC_XHMM must output extreme_gc_targets.txt"
        )


# ---------------------------------------------------------------------------
# FILTER_XHMM_CNVS tests
# ---------------------------------------------------------------------------

class TestFilterXhmmCnvs:
    """Quality filtering must be handled centrally in quality-filters.nf, not in modules-xhmm.nf."""

    def test_no_quality_filtering_in_xhmm_module(self, module_text):
        """modules-xhmm.nf must not perform quality score filtering on calls."""
        body = _extract_process(module_text, "FILTER_XHMM_CNVS")
        assert body is None, (
            "FILTER_XHMM_CNVS should not be present in modules-xhmm.nf; "
            "all quality score filtering is handled centrally in quality-filters.nf."
        )


# ---------------------------------------------------------------------------
# Workflow structure tests
# ---------------------------------------------------------------------------

class TestXhmmWorkflow:
    """The XHMM workflow block must wire processes in the correct order."""

    def _get_workflow_block(self, module_text):
        match = re.search(r'workflow XHMM \{(.+)', module_text, re.DOTALL)
        assert match, "workflow XHMM not found in modules-xhmm.nf"
        return match.group(1)

    def test_split_vcf_in_workflow(self, module_text):
        """SPLIT_VCF must be called in the XHMM workflow."""
        wf = self._get_workflow_block(module_text)
        assert "SPLIT_VCF" in wf, "SPLIT_VCF not called in workflow XHMM"

    def test_bgzip_sort_index_after_split_vcf(self, module_text):
        """BGZIP_SORT_INDEX_VCF must receive raw VCFs from SPLIT_VCF directly."""
        wf = self._get_workflow_block(module_text)
        split_pos = wf.find("SPLIT_VCF")
        bgzip_pos = wf.find("BGZIP_SORT_INDEX_VCF")
        assert split_pos != -1, "SPLIT_VCF not found in workflow XHMM"
        assert bgzip_pos != -1, "BGZIP_SORT_INDEX_VCF not found in workflow XHMM"
        assert split_pos < bgzip_pos, (
            "SPLIT_VCF must precede BGZIP_SORT_INDEX_VCF in XHMM workflow"
        )

    def test_emit_sorted_vcf(self, module_text):
        """XHMM workflow must emit sorted_vcf and sorted_vcf_index channels."""
        wf = self._get_workflow_block(module_text)
        assert "sorted_vcf" in wf, (
            "XHMM workflow emit block must include sorted_vcf"
        )
        assert "sorted_vcf_index" in wf, (
            "XHMM workflow emit block must include sorted_vcf_index"
        )


# ---------------------------------------------------------------------------
# Groovy triple-double-quote escaping tests for embedded Python blocks
# ---------------------------------------------------------------------------

def _groovy_unescape_triple_double_quote(raw_text):
    """Simulate Groovy escape interpolation inside a Nextflow \"\"\" script block."""
    out = []
    i = 0
    n = len(raw_text)
    escapes = {
        "n": "\n",
        "r": "\r",
        "t": "\t",
        "\\": "\\",
        "$": "$",
        '"': '"',
        "'": "'",
    }
    while i < n:
        ch = raw_text[i]
        if ch == "\\" and i + 1 < n:
            nxt = raw_text[i + 1]
            if nxt == "\n":
                i += 2
                continue
            if nxt in escapes:
                out.append(escapes[nxt])
                i += 2
                continue
        out.append(ch)
        i += 1
    return "".join(out)


def _extract_embedded_python(rendered_script):
    """Extract embedded python3 -c '...' or <<'PYEOF' ... PYEOF snippets."""
    snippets = []
    for m in re.finditer(r"python3\s+-c\s+'(.*?)'", rendered_script, re.DOTALL):
        snippets.append(m.group(1))
    for m in re.finditer(r"<<'PYEOF'\n(.*?)\nPYEOF", rendered_script, re.DOTALL):
        snippets.append(m.group(1))
    return snippets


class TestXhmmEmbeddedPythonGroovyEscaping:
    """Prevent Groovy \"\"\" escape interpolation from breaking embedded Python."""

    @pytest.mark.parametrize("process_name", ["COMBINE_DOC", "FILTER_SAMPLES", "RUN_PCA"])
    def test_embedded_python_parses_after_groovy_unescape(self, module_text, process_name):
        import ast

        body = _extract_process(module_text, process_name)
        assert body is not None, f"{process_name} not found in modules-xhmm.nf"
        raw_script = _extract_script(body)
        rendered = _groovy_unescape_triple_double_quote(raw_script)
        snippets = _extract_embedded_python(rendered)
        assert snippets, f"Expected embedded Python block in {process_name}"
        for idx, code in enumerate(snippets):
            try:
                ast.parse(code)
            except SyntaxError as exc:
                pytest.fail(
                    f"{process_name} embedded Python snippet #{idx} failed ast.parse "
                    f"after Groovy triple-double-quote interpolation: {exc}"
                )

    def test_combine_doc_python_strips_md_suffix_at_runtime(self, module_text, tmp_path):
        import subprocess
        import sys

        body = _extract_process(module_text, "COMBINE_DOC")
        rendered = _groovy_unescape_triple_double_quote(_extract_script(body))
        code = _extract_embedded_python(rendered)[0]
        raw_in = tmp_path / "DATA.RD.raw.txt"
        raw_in.write_text("Matrix\tchr1:1-10\nS1.md\t12.5\nS2\t15.0\nS3.md\n", encoding="utf-8")
        proc = subprocess.run(
            [sys.executable, "-c", code],
            cwd=tmp_path,
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 0, proc.stderr
        assert (tmp_path / "DATA.RD.txt").read_text(encoding="utf-8") == (
            "Matrix\tchr1:1-10\nS1\t12.5\nS2\t15.0\nS3\n"
        )
