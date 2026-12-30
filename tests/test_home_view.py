"""Home navigation is a UI-only addition; no input is loaded on first render."""
from pathlib import Path

import pytest


def test_home_navigation(tmp_path, monkeypatch):
    pytest.importorskip("streamlit")
    pytest.importorskip("pysam")
    from streamlit.testing.v1 import AppTest

    app = Path(__file__).resolve().parents[1] / "genomeloom" / "app.py"
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("GENOMELOOM_ENABLE_ANALYSIS", raising=False)
    at = AppTest.from_file(str(app), default_timeout=30).run()
    assert not at.exception and not at.error
    assert at.sidebar.radio(key="workspace_mode").value == "Home"
    assert any(t.value == "GenomeLoom" for t in at.title)
    assert not at.text_input
    assert not at.get("file_uploader")
    assert not any(b.key == "automatic_run" for b in at.button)

    at.button(key="home_genome").click().run()
    assert not at.exception
    assert at.sidebar.radio(key="workspace_mode").value == "Genome viewer"
    assert any(x.label == "Source" for x in at.sidebar.radio)

    at.sidebar.radio(key="workspace_mode").set_value("Home").run()
    at.button(key="home_ecdna").click().run()
    assert not at.exception
    assert at.sidebar.radio(key="workspace_mode").value == "ecDNA analysis"
    assert at.radio(key="guided_workflow").value == "Automatic analysis (GenomeLoom)"

    at.sidebar.radio(key="workspace_mode").set_value("Home").run()
    at.button(key="home_demo").click().run()
    assert not at.exception
    assert at.radio(key="guided_workflow").value == "GenomeLoom reconstruction"
    assert at.radio(key="independent_input_mode").value == "Invented example"
    assert any(b.key == "independent_reconstruct" for b in at.button)

    at.sidebar.radio(key="workspace_mode").set_value("Home").run()
    at.button(key="home_amplicon").click().run()
    assert not at.exception
    assert at.sidebar.radio(key="workspace_mode").value == "Amplicon Explorer"
    assert any(t.value == "Amplicon Explorer" for t in at.title)


def test_preview_is_packaged():
    pytest.importorskip("streamlit")
    from genomeloom.home_view import _PREVIEW
    assert _PREVIEW.is_file()
    assert _PREVIEW.read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
