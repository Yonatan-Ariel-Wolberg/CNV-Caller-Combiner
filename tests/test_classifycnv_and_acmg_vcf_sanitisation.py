#!/usr/bin/env python3
"""
Regression tests for Suite A5 RUN_CLASSIFYCNV BCF INFO-tag crash:
  1. stratify-vcf-by-acmg.py must sanitise multi-gene AnnotSV semicolon strings
     (e.g. 'CDK11B;SLC35E2B;PLXNB3-AS1') into pipe-delimited VCF-safe INFO values.
  2. classifycnv_annotate_vcf.py must defensively repair legacy semicolon-corrupted
     VCFs without triggering htslib BCF tag overflow (OSError Errno 22).
  3. classifycnv_annotate_vcf.py fuzzy lookup must never crash unpacking mixed
     3-tuple / 4-tuple dictionary keys.
"""

from __future__ import annotations

import gzip
import importlib.util
from pathlib import Path
import subprocess
import sys

REPO_ROOT = Path(__file__).resolve().parent.parent


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    spec.loader.exec_module(mod)
    return mod


def test_stratify_vcf_sanitises_multigene_semicolons(tmp_path: Path):
    strat = _load_module("stratify_vcf", REPO_ROOT / "bin" / "stratify-vcf-by-acmg.py")
    assert strat.sanitize_vcf_info_value("CDK11B;SLC35E2B;PLXNB3-AS1") == "CDK11B|SLC35E2B|PLXNB3-AS1"
    assert strat.sanitize_vcf_info_value("MIR3202-1; MIR3202-2, IRAK1") == "MIR3202-1|MIR3202-2|IRAK1"
    assert strat.sanitize_vcf_info_value("") == "."
    assert strat.sanitize_vcf_info_value("NA") == "."


def test_classifycnv_repairs_legacy_semicolon_vcf_and_fuzzy_matches(tmp_path: Path):
    # Create a legacy corrupted VCF reproducing the exact Suite A5 failure
    bad_vcf = tmp_path / "legacy_corrupted.vcf.gz"
    vcf_text = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n"
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n"
        "##INFO=<ID=ACMG_CLASS,Number=1,Type=String,Description=\"ACMG class\">\n"
        "##INFO=<ID=ANNOTSV_SCORE,Number=1,Type=Float,Description=\"Score\">\n"
        "##INFO=<ID=ANNOTSV_GENES,Number=1,Type=String,Description=\"Genes\">\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr1\t1645961\tNA009SUR\tN\t<DEL>\t500\tPASS\tSVTYPE=DEL;END=1668606;ACMG_CLASS=1;ANNOTSV_SCORE=-1;ANNOTSV_GENES=CDK11B;SLC35E2B;PLXNB3-AS1\tGT\t0/1\n"
        "chr1\t1675931\tNA0012SUR\tN\t<DUP>\t800\tPASS\tSVTYPE=DUP;END=1722917;ACMG_CLASS=5;ANNOTSV_SCORE=1.0;ANNOTSV_GENES=SLC35E2B;MMP23A;CDK11A\tGT\t0/1\n"
    )
    with gzip.open(bad_vcf, "wt", encoding="utf-8") as fh:
        fh.write(vcf_text)

    # Create a ClassifyCNV scoresheet with 1 exact match and 1 fuzzy-offset match (+15 bp)
    scoresheet = tmp_path / "Scoresheet.txt"
    scoresheet.write_text(
        "VariantID\tChromosome\tStart\tEnd\tType\tClassification\tTotal score\tKnown or predicted dosage-sensitive genes\n"
        "v1\tchr1\t1645961\t1668606\tDEL\tBenign\t-1.0\t\n"
        "v2\tchr1\t1675946\t1722917\tDUP\tPathogenic\t1.05\tSLC35E2B; MMP23A\n",
        encoding="utf-8",
    )

    out_vcf = tmp_path / "annotated.vcf.gz"
    res = subprocess.run(
        [
            sys.executable,
            str(REPO_ROOT / "bin" / "classifycnv_annotate_vcf.py"),
            "--input-vcf",
            str(bad_vcf),
            "--classifycnv-scoresheet",
            str(scoresheet),
            "--output-vcf",
            str(out_vcf),
        ],
        capture_output=True,
        text=True,
    )
    assert res.returncode == 0, f"classifycnv_annotate_vcf.py failed:\n{res.stdout}\n{res.stderr}"
    assert out_vcf.is_file()

    # Verify clean VCF output with zero unescaped semicolons in ANNOTSV_GENES or CLASSIFYCNV_DOSAGE_GENES
    out_lines = [
        line for line in gzip.open(out_vcf, "rt", encoding="utf-8") if not line.startswith("#")
    ]
    assert len(out_lines) == 2
    assert "ANNOTSV_GENES=CDK11B|SLC35E2B|PLXNB3-AS1" in out_lines[0]
    assert "CLASSIFYCNV_CLASS=Benign" in out_lines[0]
    assert "ANNOTSV_GENES=SLC35E2B|MMP23A|CDK11A" in out_lines[1]
    assert "CLASSIFYCNV_CLASS=Pathogenic" in out_lines[1]
    assert "CLASSIFYCNV_DOSAGE_GENES=SLC35E2B|MMP23A" in out_lines[1]
