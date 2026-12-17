#!/usr/bin/env python3
"""
Regression tests for Tier 1 Clinical Annotation & Interpretation Wiring:
  1. Collins et al. (Cell 2022) pHaplo / pTriplo dosage sensitivity in score_frequency_agnostic.py
  2. EBI Gene2Phenotype DDG2P mechanism matching (monoallelic LoF, biallelic carrier, dosage gain, prev symbols)
  3. AnnotSV v3.5.10 LOEUF_bin==0 recognition & full-vs-split CDS disruption aggregation
  4. StrVCTVRE dynamic CLI mode (--strvctvre-script + --phylop-bw) and anti-synthesis NaN fallback
  5. AnnotSV native -hpo / Exomiser parameter wiring & HPO sanitisation
  6. Phase 7 wiring (SCORE_ANNOTSV_FUNCTIONAL, PHEN2GENE_COHORT_PRIORITIZATION), standalone modes,
     nextflow_schema.json parity, and zero circularity with Phase 4 CatBoost ML.
"""

import gzip
import importlib.util
import json
import math
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest


REPO_ROOT = Path(__file__).resolve().parent.parent
BIN_DIR = REPO_ROOT / "bin"


def _load_bin(mod_name: str, filename: str):
    spec = importlib.util.spec_from_file_location(mod_name, BIN_DIR / filename)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


class TestFrequencyAgnosticTier1Scoring:
    def test_collins_phaplo_ptriplo_no_double_count_and_dup_upgrade(self, tmp_path):
        sfa = _load_bin("sfa_tier1", "score_frequency_agnostic.py")
        dosage_gz = tmp_path / "collins.tsv.gz"
        with gzip.open(dosage_gz, "wt", encoding="utf-8") as fh:
            fh.write("#gene\tpHaplo\tpTriplo\n")
            fh.write("NSD2\t0.991\t0.420\n")
            fh.write("MECP2\t0.995\t0.985\n")
            fh.write("MODGENE\t0.620\t0.750\n")
            fh.write("BADGENE\tInf\t-0.5\n")

        dmap = sfa.load_dosage_sensitivity_scores(str(dosage_gz))
        assert "NSD2" in dmap and math.isclose(dmap["NSD2"][0], 0.991, rel_tol=1e-6)
        assert "BADGENE" not in dmap

        # 1) DEL on NSD2 WITHOUT ClinGen HI=3 receives +25 Collins pHaplo points
        row_del_no_hi = pd.Series({"SV_type": "DEL", "Gene_name": "NSD2", "HI": ""})
        sc1, _, crit1, det1 = sfa.calculate_variant_score(row_del_no_hi, dosage_map=dmap, return_details=True)
        assert sc1 == 25.0
        assert "Collins_pHaplo_HI(NSD2=0.99)" in crit1
        assert math.isclose(det1["Collins_pHaplo_Max"], 0.991, abs_tol=1e-4)

        # 2) DEL on NSD2 WITH ClinGen HI=3 gets +30 ClinGen ONLY (zero double-counting), still annotates flag
        row_del_hi = pd.Series({"SV_type": "DEL", "Gene_name": "NSD2", "HI": "3"})
        sc2, _, crit2, det2 = sfa.calculate_variant_score(row_del_hi, dosage_map=dmap, return_details=True)
        assert sc2 == 30.0
        assert "ClinGen_Haploinsufficient_Loss" in crit2
        assert "Collins_pHaplo_HI" not in crit2
        assert "Collins_pHaplo_HI(NSD2=0.99)" in det2["Collins_Dosage_Flag"]

        # 3) DUP on MECP2 WITHOUT ClinGen TS=3 receives +25 Collins pTriplo points
        row_dup = pd.Series({"SV_type": "DUP", "Gene_name": "GENE1;MECP2", "TS": ""})
        sc3, _, crit3, det3 = sfa.calculate_variant_score(row_dup, dosage_map=dmap, return_details=True)
        assert sc3 == 25.0
        assert "Collins_pTriplo_TS(MECP2=0.98)" in crit3 or "Collins_pTriplo_TS(MECP2=0.99)" in crit3
        assert math.isclose(det3["Collins_pTriplo_Max"], 0.985, abs_tol=1e-4)

        # 4) Moderate pTriplo on DUP gets +10
        row_mod = pd.Series({"SV_type": "DUP", "Gene_name": "MODGENE"})
        sc4, _, crit4 = sfa.calculate_variant_score(row_mod, dosage_map=dmap)
        assert sc4 == 10.0
        assert "Collins_pTriplo_Moderate" in crit4

    def test_ddg2p_mechanism_matching_and_alias_support(self, tmp_path):
        sfa = _load_bin("sfa_ddg2p", "score_frequency_agnostic.py")
        ddg2p_csv = tmp_path / "DDG2P.csv"
        ddg2p_csv.write_text(
            "g2p id,gene symbol,previous gene symbols,allelic requirement,confidence,variant consequence,molecular mechanism\n"
            "G2P1,NSD2,WHSC1; TRX5,monoallelic_autosomal,definitive,absent gene product,loss of function\n"
            "G2P2,SLX4,,biallelic_autosomal,definitive,absent gene product,loss of function\n"
            "G2P3,PMP22,,monoallelic_autosomal,strong,increased gene product level,gain of function\n"
            "G2P4,WEAKGENE,,monoallelic_autosomal,limited,absent gene product,loss of function\n"
            "G2P5,REFUTEDG,,monoallelic_autosomal,refuted,absent gene product,loss of function\n",
            encoding="utf-8",
        )
        gmap = sfa.load_ddg2p(str(ddg2p_csv))
        assert "NSD2" in gmap and "WHSC1" in gmap
        assert "WEAKGENE" not in gmap and "REFUTEDG" not in gmap

        # Monoallelic LoF DEL matched via previous symbol WHSC1 -> +15
        sc_del, _, crit_del, det_del = sfa.calculate_variant_score(
            pd.Series({"SV_type": "DEL", "Gene_name": "WHSC1"}), ddg2p_map=gmap, return_details=True
        )
        assert sc_del == 15.0
        assert "DDG2P_Monoallelic_LoF(WHSC1)" in crit_del
        assert det_del["DDG2P_Genes"] == "WHSC1"

        # Biallelic LoF DEL -> +5 carrier flag only
        sc_bi, _, crit_bi = sfa.calculate_variant_score(
            pd.Series({"SV_type": "DEL", "Gene_name": "SLX4"}), ddg2p_map=gmap
        )
        assert sc_bi == 5.0
        assert "DDG2P_Biallelic_LoF_Carrier(SLX4)" in crit_bi

        # Increased gene product DUP -> +15
        sc_dup, _, crit_dup = sfa.calculate_variant_score(
            pd.Series({"SV_type": "DUP", "Gene_name": "PMP22"}), ddg2p_map=gmap
        )
        assert sc_dup == 15.0
        assert "DDG2P_Increased_Dosage(PMP22)" in crit_dup

    def test_annotsv_v3510_loeuf_bin_and_full_split_cds_aggregation_cli(self, tmp_path):
        ann_tsv = tmp_path / "annotsv.tsv"
        ann_tsv.write_text(
            "AnnotSV_ID\tAnnotation_mode\tSV_chrom\tSV_start\tSV_end\tSV_length\tSV_type\tGene_name\tLocation\tOverlapped_CDS_percent\tLOEUF_bin\tGnomAD_pLI\tACMG_class\n"
            "4_1850000_1980000_DEL_1\tfull\t4\t1850000\t1980000\t-130000\tDEL\tNSD2;WHSC2\t\t\t0\t0.50\t4\n"
            "4_1850000_1980000_DEL_1\tsplit\t4\t1850000\t1980000\t-130000\tDEL\tNSD2\ttxStart-txEnd\t100\t0\t0.50\tfull=4\n"
            "4_1850000_1980000_DEL_1\tsplit\t4\t1850000\t1980000\t-130000\tDEL\tWHSC2\tintron1\t0\t5\t0.01\tfull=4\n",
            encoding="utf-8",
        )
        out_full = tmp_path / "out_full.tsv"
        subprocess.run(
            [
                sys.executable,
                str(BIN_DIR / "score_frequency_agnostic.py"),
                "--input", str(ann_tsv),
                "--output", str(out_full),
                "--annotation-mode", "full",
            ],
            check=True,
        )
        df = pd.read_csv(out_full, sep="\t")
        assert len(df) == 1
        row = df.iloc[0]
        # LOEUF_bin=0 (+25) + split-aggregated CDS (+15) + span>100kb (+10) = 50 -> ACMG 4 floor = 55
        assert "Low_LOEUF_Bin(0)" in row["Biological_Criteria"]
        assert "Coding_Sequence_Disrupted" in row["Biological_Criteria"]
        assert float(row["Biological_Priority_Score"]) >= 55.0


class TestStrVCTVREDynamicCLI:
    def test_dynamic_cli_mode_scores_novel_exonic_cnvs(self, tmp_path):
        mock_strv = tmp_path / "mock_StrVCTVRE.py"
        mock_strv.write_text(
            "import argparse\n"
            "p = argparse.ArgumentParser()\n"
            "p.add_argument('-i'); p.add_argument('-o'); p.add_argument('-f'); p.add_argument('-a'); p.add_argument('-p', default=None)\n"
            "a = p.parse_args()\n"
            "with open(a.i) as fin, open(a.o, 'w') as fout:\n"
            "    fout.write('chrom\\tstart\\tend\\tsvtype\\tStrVCTVRE\\n')\n"
            "    for line in fin:\n"
            "        c, s, e, t = line.strip().split('\\t')\n"
            "        sc = '0.912' if t == 'DEL' else '0.640'\n"
            "        fout.write(f'{c}\\t{s}\\t{e}\\t{t}\\t{sc}\\n')\n",
            encoding="utf-8",
        )
        dummy_bw = tmp_path / "hg38.phyloP100way.bw"
        dummy_bw.write_bytes(b"BW")
        in_tsv = tmp_path / "ann.tsv"
        in_tsv.write_text(
            "SV_chrom\tSV_start\tSV_end\tSV_type\n"
            "4\t1850001\t1980000\tDEL\n"
            "chr17\t14100001\t15500000\tDUP\n"
            "chr1\t1000\tInf\tDEL\n"
            "chr2\t5000\t6000\tINV\n",
            encoding="utf-8",
        )
        out_tsv = tmp_path / "strv_out.tsv"
        subprocess.run(
            [
                sys.executable,
                str(BIN_DIR / "annotate_strvctvre.py"),
                "--input", str(in_tsv),
                "--output", str(out_tsv),
                "--strvctvre-script", str(mock_strv),
                "--phylop-bw", str(dummy_bw),
                "--genome-build", "GRCh38",
            ],
            check=True,
        )
        df = pd.read_csv(out_tsv, sep="\t")
        assert math.isclose(df.iloc[0]["StrVCTVRE_score"], 0.912, abs_tol=1e-4)
        assert math.isclose(df.iloc[1]["StrVCTVRE_score"], 0.640, abs_tol=1e-4)
        assert pd.isna(df.iloc[2]["StrVCTVRE_score"])
        assert pd.isna(df.iloc[3]["StrVCTVRE_score"])


class TestPhase7Tier1PipelineWiring:
    def test_phase7_wires_functional_and_phen2gene_without_catboost_circularity(self):
        p68 = (REPO_ROOT / "subworkflows" / "phase6_to_8_clinical.nf").read_text(encoding="utf-8")
        assert "SCORE_ANNOTSV_FUNCTIONAL" in p68
        assert "PHEN2GENE_COHORT_PRIORITIZATION" in p68
        assert "prioritized_tsv" in p68
        assert "hpo_annotated" in p68

        # Strict non-circularity: Phase 4 CatBoost ML must NEVER reference Phase 7 clinical scores
        p4 = (REPO_ROOT / "subworkflows" / "phase4_ml.nf").read_text(encoding="utf-8")
        for forbidden in ("SCORE_ANNOTSV_FUNCTIONAL", "PHEN2GENE", "dosage_scores_tsv", "ddg2p_file"):
            assert forbidden not in p4, f"Clinical prior '{forbidden}' leaked into Phase 4 ML!"

    def test_annotsv_hpo_hook_and_schema_parity(self):
        ann_nf = (REPO_ROOT / "modules" / "annotation" / "annotsv.nf").read_text(encoding="utf-8")
        assert "annotsv_hpo" in ann_nf
        assert "-hpo" in ann_nf
        assert "HP:[0-9]{7}" in ann_nf

        schema = json.loads((REPO_ROOT / "nextflow_schema.json").read_text(encoding="utf-8"))
        wf_enum = schema["definitions"]["workflow_options"]["properties"]["workflow"]["enum"]
        assert "functional_scoring" in wf_enum
        assert "phen2gene" in wf_enum
        props = schema["definitions"]["workflow_options"]["properties"]
        for key in (
            "annotsv_hpo",
            "enable_functional_scoring",
            "strvctvre_tabix",
            "strvctvre_script",
            "strvctvre_phylop_bw",
            "strvctvre_python",
            "dosage_scores_tsv",
            "ddg2p_file",
            "functional_annotation_mode",
            "min_score",
            "hpo_manifest",
            "p2g_kb",
            "annotated_tsv",
            "classifycnv_container",
            "strvctvre_container",
            "phen2gene_container",
        ):
            assert key in props, f"nextflow_schema.json missing Tier 1 param '{key}'"

        main_txt = (REPO_ROOT / "main.nf").read_text(encoding="utf-8")
        assert "case['functional_scoring']:" in main_txt
        assert "case['phen2gene']:" in main_txt
        assert len(main_txt.splitlines()) < 1450

    def test_100_percent_containerised_clinical_annotation_labels_and_manifest(self):
        cfg_txt = (REPO_ROOT / "nextflow.config").read_text(encoding="utf-8")
        for lbl in ("classifycnv", "strvctvre", "phen2gene"):
            assert f"withLabel: '{lbl}'" in cfg_txt, f"nextflow.config missing withLabel '{lbl}'"

        fn_nf = (REPO_ROOT / "modules" / "annotation" / "functional-annotation-scoring.nf").read_text(encoding="utf-8")
        assert "label 'strvctvre'" in fn_nf

        p2g_nf = (REPO_ROOT / "modules" / "annotation" / "phen2gene.nf").read_text(encoding="utf-8")
        assert p2g_nf.count("label 'phen2gene'") == 3

        cls_nf = (REPO_ROOT / "modules" / "annotation" / "classifycnv.nf").read_text(encoding="utf-8")
        assert "label 'classifycnv'" in cls_nf
        assert "/opt/ClassifyCNV/ClassifyCNV.py" in cls_nf

        manifest = json.loads((REPO_ROOT / "containers" / "container_manifest.lock.json").read_text(encoding="utf-8"))
        for key in ("classifycnv", "strvctvre", "phen2gene"):
            assert key in manifest["containers"], f"container_manifest.lock.json missing '{key}'"
            assert ":latest" not in manifest["containers"][key]["uri"]

    def test_strict_local_only_execution_zero_cloud_apis_in_clinical_annotation(self):
        """All clinical annotation/scoring/prioritisation tools run strictly locally on HPC
        (zero remote APIs/web uploads; DRAGEN ICAv2 is the sole cloud exception in the pipeline)."""
        for rel in (
            "bin/score_frequency_agnostic.py",
            "bin/annotate_strvctvre.py",
            "bin/run_phen2gene_wrapper.py",
            "modules/annotation/classifycnv.nf",
            "modules/annotation/functional-annotation-scoring.nf",
            "modules/annotation/phen2gene.nf",
        ):
            src = (REPO_ROOT / rel).read_text(encoding="utf-8")
            for forbidden in ("requests.", "urllib.request", "http://", "https://strvctvre", "franklin", "varsome"):
                assert forbidden not in src, f"Unexpected remote/cloud call token '{forbidden}' in {rel}"


