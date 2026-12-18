"""Sidebar navigation smoke test through Streamlit's public controls."""
from navigation_helpers import navigate_amplicon
from test_graph_read_evidence import _start_app


def test_section_memory_and_workspace_switch(tmp_path,monkeypatch):
    at=_start_app(tmp_path,monkeypatch,"Dashboard")
    assert not at.exception and not at.error
    navigate_amplicon(at,"Classifier features")
    assert not at.exception and not at.error
    at.sidebar.radio(key="amplicon_section").set_value("Explore").run()
    assert at.sidebar.radio(key="amplicon_view_mode").value=="Dashboard"
    assert not at.exception and not at.error
    at.sidebar.radio(key="amplicon_section").set_value("Evidence").run()
    assert at.sidebar.radio(key="amplicon_view_mode").value=="Classifier features"
    at.sidebar.radio(key="workspace_mode").set_value("Genome viewer").run()
    assert not at.exception and not at.error
    at.sidebar.radio(key="workspace_mode").set_value("Amplicon Explorer").run()
    assert at.sidebar.radio(key="amplicon_section").value=="Evidence"
    assert at.sidebar.radio(key="amplicon_view_mode").value=="Classifier features"
    assert not at.exception and not at.error
