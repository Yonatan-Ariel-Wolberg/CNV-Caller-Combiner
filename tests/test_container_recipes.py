#!/usr/bin/env python3
"""Validate container recipe files for ICAv2 and train workflows."""

from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parent.parent
ICAV2_DOCKERFILE = REPO_ROOT / "containers" / "Dockerfile.icav2"
TRAIN_DOCKERFILE = REPO_ROOT / "containers" / "Dockerfile.train"
SEENV_DOCKERFILE = REPO_ROOT / "containers" / "Dockerfile.seenv"
CLASSIFYCNV_DOCKERFILE = REPO_ROOT / "containers" / "Dockerfile.classifycnv"
STRVCTVRE_DOCKERFILE = REPO_ROOT / "containers" / "Dockerfile.strvctvre"
PHEN2GENE_DOCKERFILE = REPO_ROOT / "containers" / "Dockerfile.phen2gene"
BIN_ICAV2_DOCKERFILE = REPO_ROOT / "bin" / "Dockerfile.icav2"
BIN_TRAIN_DOCKERFILE = REPO_ROOT / "bin" / "Dockerfile.train"
BIN_SEENV_DOCKERFILE = REPO_ROOT / "bin" / "Dockerfile.seenv"
BIN_CLASSIFYCNV_DOCKERFILE = REPO_ROOT / "bin" / "Dockerfile.classifycnv"
BIN_STRVCTVRE_DOCKERFILE = REPO_ROOT / "bin" / "Dockerfile.strvctvre"
BIN_PHEN2GENE_DOCKERFILE = REPO_ROOT / "bin" / "Dockerfile.phen2gene"
MANIFEST_LOCK = REPO_ROOT / "containers" / "container_manifest.lock.json"
README = REPO_ROOT / "README.md"


def test_icav2_dockerfile_exists_and_has_expected_content():
    text = ICAV2_DOCKERFILE.read_text(encoding="utf-8")
    assert "FROM ubuntu:24.04" in text
    assert "software.version=\"2.43.0\"" in text
    assert "ica-linux-amd64.zip" in text
    assert "/usr/local/bin/icav2" in text


def test_train_dockerfile_exists_and_has_expected_content():
    text = TRAIN_DOCKERFILE.read_text(encoding="utf-8")
    assert "FROM python:3.12" in text or "FROM quay.io/condaforge/mambaforge" in text
    assert 'org.opencontainers.image.version="1.0.0"' in text
    assert "catboost" in text
    assert "shap" in text
    assert "scikit-learn" in text
    assert "imbalanced-learn" in text
    assert "pandas" in text
    assert "numpy" in text


def test_seenv_dockerfile_exists_and_has_expected_content():
    text = SEENV_DOCKERFILE.read_text(encoding="utf-8")
    assert "FROM quay.io/condaforge/miniforge3" in text or "FROM quay.io/condaforge/mambaforge" in text
    assert "samtools=1.21" in text
    assert "bedtools=2.31.1" in text
    assert "mosdepth=0.3.14" in text
    assert "pysam=0.22.1" in text
    assert "matplotlib=3.8.4" in text
    assert "pandas=2.2.3" in text
    assert "numpy=1.26.4" in text
    assert "scipy=1.13.1" in text
    assert "MSBradshaw/SeeNV" in text
    assert "95566019d1ac880efe1b658623d74b29314376bc" in text
    assert "USER 10001:10001" in text
    assert "05638fb74bca9a1a0a888b70b084b039771b61362b997bab73487ee0635c1171" in text


def test_readme_documents_docker_build_commands_for_new_recipes():
    text = README.read_text(encoding="utf-8")
    assert "docker build -f bin/Dockerfile.icav2" in text or "containers/Dockerfile.icav2" in text
    assert "docker build -f bin/Dockerfile.train" in text or "containers/Dockerfile.train" in text
    assert "docker build -f bin/Dockerfile.seenv" in text or "containers/Dockerfile.seenv" in text
    assert "containers/Dockerfile.classifycnv" in text
    assert "containers/Dockerfile.strvctvre" in text
    assert "containers/Dockerfile.phen2gene" in text


def test_strvctvre_and_phen2gene_and_classifycnv_recipes_are_pinned_and_self_contained():
    # Tier A (Model-Locked ABI): StrVCTVRE pinned to scikit-learn 1.0.2 / joblib 1.1.1 for rfTrainedAllChromsPy3.joblib
    strv_text = STRVCTVRE_DOCKERFILE.read_text(encoding="utf-8")
    assert "d84b33a8bfed33873c105b534c25f0f5f9ce8ecc" in strv_text
    assert "scikit-learn=1.0.2" in strv_text
    assert "joblib=1.1.1" in strv_text
    assert "USER 10001:10001" in strv_text
    assert (REPO_ROOT / "containers" / "strvctvre.def").is_file()

    # Tier B (Standardised In-House): unified Python 3.12.8 + CIS non-root UID 10001 + WORKDIR /workspace
    p2g_text = PHEN2GENE_DOCKERFILE.read_text(encoding="utf-8")
    assert "FROM python:3.12.8-slim-bookworm" in p2g_text
    assert "47ab30af0751ff4d2060e9bf241c0a758cd0d7a3" in p2g_text
    assert "H2GKBs.zip" in p2g_text
    assert "USER 10001:10001" in p2g_text
    assert (REPO_ROOT / "containers" / "phen2gene.def").is_file()

    cls_text = CLASSIFYCNV_DOCKERFILE.read_text(encoding="utf-8")
    assert "python=3.12.8" in cls_text
    assert "v1.1.1" in cls_text
    assert "USER 10001:10001" in cls_text
    assert (REPO_ROOT / "containers" / "classifycnv.def").is_file()

    import json
    manifest = json.loads(MANIFEST_LOCK.read_text(encoding="utf-8"))
    assert "container_policy" in manifest
    assert "tier_a" in manifest["container_policy"] and "tier_b" in manifest["container_policy"]
    for name, entry in manifest["containers"].items():
        assert entry.get("policy_tier"), f"Missing policy_tier for {name}"
        assert entry.get("base_runtime"), f"Missing base_runtime for {name}"
        assert ":latest" not in entry["uri"], f"Floating :latest URI in manifest for {name}"
        # Every published upstream image must have an immutable sha256 OCI digest OR local SIF SHA-256
        has_dig = bool(entry.get("digest") and str(entry["digest"]).startswith("sha256:"))
        has_sif = bool(entry.get("local_sif_sha256") and str(entry["local_sif_sha256"]).startswith("sha256:"))
        assert has_dig or has_sif, f"Container {name} lacks both OCI digest and local_sif_sha256"


def test_bin_symlinks_exist_and_target_containers():
    assert BIN_ICAV2_DOCKERFILE.is_symlink()
    assert BIN_TRAIN_DOCKERFILE.is_symlink()
    assert BIN_SEENV_DOCKERFILE.is_symlink()
    assert BIN_CLASSIFYCNV_DOCKERFILE.is_symlink()
    assert BIN_STRVCTVRE_DOCKERFILE.is_symlink()
    assert BIN_PHEN2GENE_DOCKERFILE.is_symlink()
    assert BIN_ICAV2_DOCKERFILE.resolve() == ICAV2_DOCKERFILE.resolve()
    assert BIN_TRAIN_DOCKERFILE.resolve() == TRAIN_DOCKERFILE.resolve()
    assert BIN_SEENV_DOCKERFILE.resolve() == SEENV_DOCKERFILE.resolve()
    assert BIN_CLASSIFYCNV_DOCKERFILE.resolve() == CLASSIFYCNV_DOCKERFILE.resolve()
    assert BIN_STRVCTVRE_DOCKERFILE.resolve() == STRVCTVRE_DOCKERFILE.resolve()
    assert BIN_PHEN2GENE_DOCKERFILE.resolve() == PHEN2GENE_DOCKERFILE.resolve()


