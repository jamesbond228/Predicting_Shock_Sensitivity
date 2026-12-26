"""Consistency checks of the packaging metadata."""

from __future__ import annotations

from pathlib import Path

import pytest

ROOT = Path(__file__).parent.parent
DOI = "10.1021/acs.oprd.4c00439"


def _pyproject() -> dict:
    tomllib = pytest.importorskip("tomllib")  # Python >= 3.11
    return tomllib.loads((ROOT / "pyproject.toml").read_text("utf-8"))


def test_license_and_authors() -> None:
    project = _pyproject()["project"]
    assert project["license"] == "MIT"
    assert project["license-files"] == ["LICENSE"]
    assert project["authors"][0]["name"] == "K.Kajiyama"
    assert "License ::" not in " ".join(project["classifiers"])  # SPDX only


def test_license_file() -> None:
    text = (ROOT / "LICENSE").read_text("utf-8")
    assert text.startswith("MIT License")
    assert "K.Kajiyama" in text


def test_paper_is_cited_consistently() -> None:
    assert _pyproject()["project"]["urls"]["Paper"].endswith(DOI)
    for name in ("README.md", "CITATION.cff"):
        text = (ROOT / name).read_text("utf-8")
        assert DOI in text, name
        assert "Beyond the Yoshida Correlation" in text, name
        assert "2025" in text, name
