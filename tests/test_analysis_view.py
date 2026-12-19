"""The direct sequencing entry point must not replace the original viewer."""
from pathlib import Path
import pytest


def test_guided_analysis_examples_and_workspace_separation(tmp_path,monkeypatch):
    pytest.importorskip("streamlit")
    pytest.importorskip("pysam")
    from streamlit.testing.v1 import AppTest
    app=Path(__file__).resolve().parents[1]/"genomeloom/app.py"
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("GENOMELOOM_ENABLE_ANALYSIS",raising=False)
    at=AppTest.from_file(str(app),default_timeout=30).run()
    assert at.sidebar.radio(key="workspace_mode").value=="Genome viewer"
    at.sidebar.radio(key="workspace_mode").set_value("ecDNA analysis").run()
    assert not at.exception
    assert at.radio(key="guided_workflow").value=="Automatic analysis (GenomeLoom)"
    assert not any(b.key=="automatic_run" for b in at.button)
    at.radio(key="guided_workflow").set_value("New analysis (Decoil)").run()
    assert next(x for x in at.button if x.label=="Check inputs and engine").disabled
    at.radio(key="guided_workflow").set_value("Example results").run()
    assert not at.exception and not at.error
    assert next(x for x in at.metric if x.label=="Reported candidate circles").value=="2"
    assert next(x for x in at.metric if x.label=="Reported traversal length").value=="2,500 bp"
    assert any("Invented demonstration" in x.value for x in at.info)
    assert at.get("plotly_chart")
    assert not any(b.label=="Run ecDNA analysis" for b in at.button)
    at.selectbox(key="guided_circle_example").set_value("18").run()
    assert next(x for x in at.metric if x.label=="Reported traversal length").value=="1,000 bp"
    at.radio(key="guided_layout_example").set_value("Linear").run()
    assert not at.exception and at.get("plotly_chart")
    at.sidebar.radio(key="workspace_mode").set_value("Amplicon Explorer").run()
    assert not at.exception
    assert any("Amplicon Explorer" in t.value for t in at.title)
