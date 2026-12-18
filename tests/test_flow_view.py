from navigation_helpers import navigate_amplicon
from pathlib import Path
import pytest

pytest.importorskip("streamlit")
pytest.importorskip("plotly")

from genomeloom.consistency_view import DEMO_PAIRED_CYCLES, DEMO_PAIRED_GRAPH


def test_flow_view_warning_filters_and_pathless(tmp_path, monkeypatch):
    from streamlit.testing.v1 import AppTest
    app = Path(__file__).resolve().parents[1] / "genomeloom" / "app.py"
    monkeypatch.chdir(tmp_path)
    at = AppTest.from_file(str(app), default_timeout=30).run()
    at.sidebar.radio(key="workspace_mode").set_value("Amplicon Explorer").run()
    navigate_amplicon(at, "Copy-number flow")
    assert not at.exception and not at.error
    assert len(at.metric)==4
    assert any("exceed the review" in x.value for x in at.warning)
    assert at.selectbox(key="flow_group_filter").value=="Over-allocated (strict)"
    assert all(at.dataframe[1].value["allocation_status"]=="Overallocated")
    at.selectbox(key="flow_group_filter").set_value("Parallel groups").run()
    assert at.dataframe[1].value.empty
    at.selectbox(key="flow_vertex_filter").set_value("Path demand imbalance (strict)").run()
    assert at.dataframe[3].value.empty

    cycles = tmp_path / "demo_cycles.txt"
    graph = tmp_path / "demo_graph.txt"
    cycles.write_text("Interval\t1\tchr11\t1000000\t1209999\n")
    graph.write_text(DEMO_PAIRED_GRAPH)
    at.radio(key="consistency_source_mode").set_value("Local paired files").run()
    at.text_input(key="consistency_cycles_local").set_value(str(cycles)).run()
    at.text_input(key="consistency_graph_local").set_value(str(graph)).run()
    assert not at.exception and not at.error
    assert any("No reconstructed paths reported" in x.value for x in at.info)
    assert at.metric[3].value=="N/A"

    broken = tmp_path / "broken_cycles.txt"
    broken.write_text(DEMO_PAIRED_CYCLES.replace("1000000","1000001"))
    at.text_input(key="consistency_cycles_local").set_value(str(broken)).run()
    assert not at.exception and not at.error
    assert any("Copy-number flow not assessed" in x.value for x in at.warning)
    assert len(at.metric)==0
