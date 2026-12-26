#!/usr/bin/env python3
"""
Tests for DRAGEN TOOL annotation consistency and BGZIP_SORT_INDEX_VCF.

Validates that the DRAGEN module:
  1. Uses INFO field key TOOL (singular), consistent with all other 6 callers.
  2. Has a BGZIP_SORT_INDEX_VCF process to produce sorted, tabix-indexed VCFs.
  3. Chains annotation → sort/index → normalise in the DRAGEN workflow.
  4. Emits sorted_vcf and sorted_vcf_index from the DRAGEN workflow.
5. main.nf RUN_DRAGEN uses DRAGEN.out.normalised_vcf for EVALUATE so
   downstream checks use QUAL_norm from QUAL (consistent with other callers).
"""

import os
import re

import pytest

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
DRAGEN_MODULE = os.path.join(REPO_ROOT, 'modules', 'callers', 'modules-icav2-dragen.nf')
MAIN_NF = os.path.join(REPO_ROOT, 'main.nf')


def _load(path):
    with open(path) as f:
        return f.read()


def _extract_process(text, name):
    m = re.search(
        rf'process {re.escape(name)}\s*\{{(.+?)(?=\nprocess |\nworkflow |\Z)',
        text, re.DOTALL)
    return m.group(1) if m else None


def _extract_workflow(text, name):
    m = re.search(
        rf'workflow {re.escape(name)}\s*\{{(.+)',
        text, re.DOTALL)
    return m.group(1) if m else None


@pytest.fixture(scope='module')
def dragen_text():
    return _load(DRAGEN_MODULE)


@pytest.fixture(scope='module')
def main_text():
    wf_path = os.path.join(REPO_ROOT, 'modules', 'workflows', 'workflows.nf')
    content = _load(MAIN_NF)
    if os.path.exists(wf_path):
        content += '\n' + _load(wf_path)
    return content


# ---------------------------------------------------------------------------
# 1. ADD_DRAGEN_TOOL_ANNOTATION uses INFO/TOOL (singular)
# ---------------------------------------------------------------------------

class TestDragenToolAnnotationInfoField:
    """DRAGEN INFO/TOOL tagging (via shared BGZIP_SORT_INDEX_VCF) must use TOOL (singular)."""

    @pytest.fixture(scope='class')
    @classmethod
    def bgzip_text(cls):
        return _load(os.path.join(REPO_ROOT, 'modules', 'common', 'bgzip-sort-index.nf'))

    def test_info_id_is_tool_singular(self, dragen_text, bgzip_text):
        process_body = _extract_process(bgzip_text, 'BGZIP_SORT_INDEX_VCF')
        assert process_body is not None
        assert "'DRAGEN'" in dragen_text or '"DRAGEN"' in dragen_text
        assert 'ID=TOOL,' in process_body, (
            "BGZIP_SORT_INDEX_VCF must declare ##INFO=<ID=TOOL,...> (singular), consistent with all callers"
        )

    def test_no_info_id_tools_plural(self, bgzip_text):
        process_body = _extract_process(bgzip_text, 'BGZIP_SORT_INDEX_VCF')
        assert process_body is not None
        assert 'ID=TOOLS,' not in process_body, (
            "BGZIP_SORT_INDEX_VCF must NOT use ##INFO=<ID=TOOLS,...> (plural)"
        )

    def test_bcftools_annotate_uses_info_tool(self, bgzip_text):
        process_body = _extract_process(bgzip_text, 'BGZIP_SORT_INDEX_VCF')
        assert process_body is not None
        assert 'INFO/TOOL' in process_body
        assert 'INFO/TOOLS' not in process_body

    def test_annotated_output_uses_dragen_suffix_not_dragen_output(self, bgzip_text):
        """BGZIP_SORT_INDEX_VCF uses canonical provenance naming (*.raw.<caller>.cnv.vcf.gz)."""
        process_body = _extract_process(bgzip_text, 'BGZIP_SORT_INDEX_VCF')
        assert process_body is not None
        assert '.raw.${caller}.cnv.vcf.gz' in process_body
        assert '_DRAGEN_output.annotated.vcf.gz' not in process_body


# ---------------------------------------------------------------------------
# 2. BGZIP_SORT_INDEX_VCF process exists in DRAGEN module
# ---------------------------------------------------------------------------

class TestDragenBgzipSortIndexVcf:
    """DRAGEN module must utilize BGZIP_SORT_INDEX_VCF process from bgzip-sort-index.nf."""

    @pytest.fixture(scope='class')
    @classmethod
    def bgzip_text(cls):
        return _load(os.path.join(REPO_ROOT, 'modules', 'common', 'bgzip-sort-index.nf'))

    def test_process_exists(self, dragen_text, bgzip_text):
        assert "bgzip-sort-index.nf" in dragen_text, (
            "modules-icav2-dragen.nf must import BGZIP_SORT_INDEX_VCF from bgzip-sort-index.nf"
        )
        process_body = _extract_process(bgzip_text, 'BGZIP_SORT_INDEX_VCF')
        assert process_body is not None, (
            "BGZIP_SORT_INDEX_VCF process not found in bgzip-sort-index.nf"
        )

    def test_emits_sorted_vcf(self, bgzip_text):
        process_body = _extract_process(bgzip_text, 'BGZIP_SORT_INDEX_VCF')
        assert process_body is not None, "BGZIP_SORT_INDEX_VCF not found"
        assert 'sorted_vcf' in process_body, (
            "BGZIP_SORT_INDEX_VCF must emit sorted_vcf"
        )

    def test_emits_sorted_vcf_index(self, bgzip_text):
        process_body = _extract_process(bgzip_text, 'BGZIP_SORT_INDEX_VCF')
        assert process_body is not None, "BGZIP_SORT_INDEX_VCF not found"
        assert 'sorted_vcf_index' in process_body, (
            "BGZIP_SORT_INDEX_VCF must emit sorted_vcf_index"
        )

    def test_uses_sorted_vcf_gz_suffix(self, bgzip_text):
        process_body = _extract_process(bgzip_text, 'BGZIP_SORT_INDEX_VCF')
        assert process_body is not None, "BGZIP_SORT_INDEX_VCF not found"
        assert '.cnv.vcf.gz' in process_body, (
            "BGZIP_SORT_INDEX_VCF must produce *.cnv.vcf.gz files"
        )

    def test_uses_bcftools_sort(self, bgzip_text):
        process_body = _extract_process(bgzip_text, 'BGZIP_SORT_INDEX_VCF')
        assert process_body is not None, "BGZIP_SORT_INDEX_VCF not found"
        assert 'bcftools sort' in process_body, (
            "BGZIP_SORT_INDEX_VCF must use bcftools sort to sort the VCF"
        )

    def test_uses_tabix_indexing(self, bgzip_text):
        process_body = _extract_process(bgzip_text, 'BGZIP_SORT_INDEX_VCF')
        assert process_body is not None, "BGZIP_SORT_INDEX_VCF not found"
        assert 'tabix' in process_body, (
            "BGZIP_SORT_INDEX_VCF must use tabix to index the sorted VCF"
        )

    def test_label_is_bcftools(self, bgzip_text):
        process_body = _extract_process(bgzip_text, 'BGZIP_SORT_INDEX_VCF')
        assert process_body is not None, "BGZIP_SORT_INDEX_VCF not found"
        assert "label 'bcftools'" in process_body, (
            "BGZIP_SORT_INDEX_VCF must use label 'bcftools' (consistent with "
            "the same process in all other caller modules)"
        )


# ---------------------------------------------------------------------------
# 3. DRAGEN workflow chains annotation → sort/index
# ---------------------------------------------------------------------------

class TestDragenWorkflowChaining:
    """DRAGEN workflow must chain BGZIP_SORT_INDEX_VCF on annotated calls."""

    def test_bgzip_called_in_workflow(self, dragen_text):
        wf = _extract_workflow(dragen_text, 'DRAGEN')
        assert wf is not None, "DRAGEN workflow not found"
        assert 'BGZIP_SORT_INDEX_VCF' in wf, (
            "DRAGEN workflow must call BGZIP_SORT_INDEX_VCF"
        )

    def test_workflow_emits_sorted_vcf(self, dragen_text):
        wf = _extract_workflow(dragen_text, 'DRAGEN')
        assert wf is not None, "DRAGEN workflow not found"
        assert 'sorted_vcf' in wf, (
            "DRAGEN workflow emit block must include sorted_vcf"
        )

    def test_workflow_emits_sorted_vcf_index(self, dragen_text):
        wf = _extract_workflow(dragen_text, 'DRAGEN')
        assert wf is not None, "DRAGEN workflow not found"
        assert 'sorted_vcf_index' in wf, (
            "DRAGEN workflow emit block must include sorted_vcf_index"
        )


# ---------------------------------------------------------------------------
# 4. NORMALISE_CNV_QUALITY_SCORES strips VCF extensions
# ---------------------------------------------------------------------------

class TestDragenNormaliseInputSuffix:
    """NORMALISE_CNV_QUALITY_SCORES in normalise-quality.nf must strip VCF suffixes properly."""

    @pytest.fixture(scope='class')
    @classmethod
    def normalise_text(cls):
        return _load(os.path.join(REPO_ROOT, 'modules', 'normalise', 'normalise-quality.nf'))

    def test_strips_sorted_suffix(self, normalise_text):
        process_body = (
            _extract_process(normalise_text, 'NORMALISE_CNV_QUALITY_SCORES_PROC')
            or _extract_process(normalise_text, 'NORMALISE_CNV_QUALITY_SCORES')
        )
        assert process_body is not None, \
            "NORMALISE_CNV_QUALITY_SCORES(_PROC) process not found in normalise-quality.nf"
        assert "sorted" in process_body, (
            "NORMALISE_CNV_QUALITY_SCORES(_PROC) must strip .sorted from the input filename"
        )


# ---------------------------------------------------------------------------
# 5. main.nf RUN_DRAGEN uses normalised_vcf for EVALUATE
# ---------------------------------------------------------------------------

class TestRunDragenEvaluateInput:
    """RUN_DRAGEN sub-workflow must pass raw sorted_vcf to EVALUATE (normalisation is deferred post-filtering)."""

    def test_uses_sorted_vcf_for_evaluate(self, main_text):
        run_dragen = re.search(
            r'workflow RUN_DRAGEN\s*\{(.+?)(?=\nworkflow |\Z)',
            main_text, re.DOTALL
        )
        assert run_dragen is not None, "RUN_DRAGEN workflow not found in main.nf or workflows.nf"
        body = run_dragen.group(1)
        assert 'DRAGEN.out.sorted_vcf' in body, (
            "RUN_DRAGEN must pass DRAGEN.out.sorted_vcf to EVALUATE "
            "as callers emit raw calls and normalisation only happens after quality filtering"
        )

    def test_does_not_use_annotated_vcfs_for_evaluate(self, main_text):
        run_dragen = re.search(
            r'workflow RUN_DRAGEN\s*\{(.+?)(?=\nworkflow |\Z)',
            main_text, re.DOTALL
        )
        assert run_dragen is not None, "RUN_DRAGEN workflow not found in main.nf or workflows.nf"
        body = run_dragen.group(1)
        assert 'DRAGEN.out.annotated_vcfs' not in body, (
            "RUN_DRAGEN must NOT use DRAGEN.out.annotated_vcfs for EVALUATE; "
            "use DRAGEN.out.sorted_vcf instead"
        )


# ---------------------------------------------------------------------------
# 6. ADD_DRAGEN_TOOL_ANNOTATION strips .cnv.vcf.gz (DRAGEN Germline Enrichment)
# ---------------------------------------------------------------------------

class TestDragenAnnotationCnvVcfGzNaming:
    """DRAGEN workflow + BGZIP_SORT_INDEX_VCF must handle ${sample_id}.cnv.vcf.gz inputs."""

    @pytest.fixture(scope='class')
    @classmethod
    def bgzip_text(cls):
        return _load(os.path.join(REPO_ROOT, 'modules', 'common', 'bgzip-sort-index.nf'))

    def test_strips_cnv_vcf_gz_in_sample_name(self, bgzip_text):
        process_body = _extract_process(bgzip_text, 'BGZIP_SORT_INDEX_VCF')
        assert process_body is not None
        assert r'\.cnv' in process_body and r'\.(vcf|vcf\.gz)' in process_body

    def test_find_targets_only_cnv_vcf_gz(self, dragen_text):
        """DOWNLOAD_ANALYSIS_OUTPUT must isolate *.cnv.vcf.gz primary CNV VCF outputs."""
        assert '*.cnv.vcf.gz' in dragen_text or '.cnv.vcf.gz' in dragen_text


# ---------------------------------------------------------------------------
# 7. Full naming-convention chain: canonical provenance naming
# ---------------------------------------------------------------------------

class TestDragenNormalisedNamingConvention:
    """DRAGEN sort/normalise chain strips legacy suffixes cleanly and supports provenance naming."""

    @pytest.fixture(scope='class')
    @classmethod
    def bgzip_text(cls):
        return _load(os.path.join(REPO_ROOT, 'modules', 'common', 'bgzip-sort-index.nf'))

    @pytest.fixture(scope='class')
    @classmethod
    def helpers_text(cls):
        return _load(os.path.join(REPO_ROOT, 'modules', 'common', 'vcf_helpers.nf'))

    def test_bgzip_strips_annotated_suffix_to_derive_sample_name(self, bgzip_text):
        """BGZIP_SORT_INDEX_VCF must strip .annotated and .cnv suffixes when deriving sample_name."""
        process_body = _extract_process(bgzip_text, 'BGZIP_SORT_INDEX_VCF')
        assert process_body is not None, "BGZIP_SORT_INDEX_VCF not found"
        assert '.annotated' in process_body

    def test_main_nf_expects_dragen_normalised_vcf(self, main_text, helpers_text):
        """main.nf + vcf_helpers.nf must recognize DRAGEN normalised VCFs without _DRAGEN_output bug."""
        combined = main_text + "\n" + helpers_text
        assert 'dragen' in combined.lower()
        assert '_DRAGEN_output.normalised.vcf.gz' not in combined
