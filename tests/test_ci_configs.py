#!/usr/bin/env python3
"""Validate CI configuration files used by GitHub Actions and CircleCI."""

from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parent.parent
CI_WORKFLOW = REPO_ROOT / ".github" / "workflows" / "ci.yml"
TESTS_WORKFLOW = REPO_ROOT / ".github" / "workflows" / "tests.yml"
CODEQL_WORKFLOW = REPO_ROOT / ".github" / "workflows" / "codeql.yml"
DOCKER_PUBLISH_WORKFLOW = REPO_ROOT / ".github" / "workflows" / "docker-publish.yml"
DEPENDABOT_CONFIG = REPO_ROOT / ".github" / "dependabot.yml"
CIRCLECI_CONFIG = REPO_ROOT / ".circleci" / "config.yml"


def _uncommented_lines(text: str) -> str:
    return "\n".join(
        line for line in text.splitlines() if not line.lstrip().startswith("#")
    )


def test_ci_workflow_is_pinned_and_least_privilege():
    text = CI_WORKFLOW.read_text(encoding="utf-8")
    assert "permissions:" in text
    assert "contents: read" in text
    assert "concurrency:" in text
    assert "@master" not in text, "ci.yml must not reference mutable @master actions"
    assert "nextflow_schema.json" in text
    assert "container_manifest.lock.json" in text
    assert "docker-smoke-test:" in text
    assert "-profile standard,test,docker" in text


def test_tests_workflow_runs_repo_test_command():
    text = TESTS_WORKFLOW.read_text(encoding="utf-8")
    assert "python -m pytest -q" in text
    assert "python-tests:" in text
    assert "nextflow-syntax:" in text
    assert "script-syntax:" in text
    assert "concurrency:" in text


def test_tests_workflow_checks_all_bash_shebang_scripts():
    text = TESTS_WORKFLOW.read_text(encoding="utf-8")
    assert "for f in bin/*; do" in text
    assert "head -n 1 \"$f\" | grep -Eq '^#!/(usr/bin/env )?bash'" in text


def test_tests_workflow_parses_r_scripts():
    text = TESTS_WORKFLOW.read_text(encoding="utf-8")
    assert "Parse R scripts" in text
    assert "Rscript --vanilla -e \"parse(file='$f')\"" in text


def test_codeql_workflow_includes_expected_languages():
    active = _uncommented_lines(CODEQL_WORKFLOW.read_text(encoding="utf-8"))
    assert "- language: actions" in active
    assert "- language: python" in active
    assert active.count("build-mode: none") >= 2
    assert "concurrency:" in active


def test_docker_publish_workflow_hardening_and_full_matrix():
    text = DOCKER_PUBLISH_WORKFLOW.read_text(encoding="utf-8")
    assert "permissions:" in text
    assert "contents: read" in text
    assert "paths:" in text
    assert "containers/Dockerfile.*" in text
    assert "cache-from: type=gha" in text
    for dockerfile in (
        "containers/Dockerfile.icav2",
        "containers/Dockerfile.train",
        "containers/Dockerfile.seenv",
        "containers/Dockerfile.denet",
        "containers/Dockerfile.classifycnv",
        "containers/Dockerfile.strvctvre",
        "containers/Dockerfile.phen2gene",
    ):
        assert dockerfile in text, f"Missing {dockerfile} in docker-publish.yml"


def test_dependabot_config_tracks_github_actions():
    text = DEPENDABOT_CONFIG.read_text(encoding="utf-8")
    assert 'package-ecosystem: "github-actions"' in text


def test_tests_workflow_checks_nextflow_syntax():
    text = TESTS_WORKFLOW.read_text(encoding="utf-8")
    assert "nextflow" in text.lower(), (
        "tests.yml must install and run Nextflow to validate .nf file syntax"
    )
    assert "main.nf" in text, (
        "tests.yml must run 'nextflow run main.nf' (e.g. with --help) "
        "to catch Nextflow/Groovy syntax errors in workflow files"
    )


def test_circleci_config_runs_python_tests():
    text = CIRCLECI_CONFIG.read_text(encoding="utf-8")
    assert "test:" in text
    assert "cimg/python:3.11" in text
    assert "pip install" in text
    assert "python -m pytest -q" in text
