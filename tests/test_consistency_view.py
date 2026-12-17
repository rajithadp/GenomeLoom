from pathlib import Path
import pytest

pytest.importorskip("streamlit")
pytest.importorskip("plotly")

from genomeloom.consistency_view import DEMO_PAIRED_CYCLES, DEMO_PAIRED_GRAPH


def test_paired_consistency_view_and_local_inputs(tmp_path, monkeypatch):
    from streamlit.testing.v1 import AppTest
    app = Path(__file__).resolve().parents[1] / "genomeloom" / "app.py"
    monkeypatch.chdir(tmp_path)
    at = AppTest.from_file(str(app), default_timeout=30).run()
    at.sidebar.radio(key="workspace_mode").set_value("Amplicon Explorer").run()
    at.radio(key="amplicon_view_mode").set_value("Graph-to-path consistency").run()
    assert not at.exception and not at.error
    assert len(at.metric)==3
    assert all(at.dataframe[0].value["graph_consistent"])
    assert "Tiled" in at.dataframe[1].value["mapping_status"].tolist()
    at.selectbox(key="consistency_path_id").set_value(2).run()
    assert "Linear_end_source" in at.dataframe[2].value["check_type"].tolist()
    cycles = tmp_path / "demo_cycles.txt"
    graph = tmp_path / "demo_graph.txt"
    cycles.write_text(DEMO_PAIRED_CYCLES)
    graph.write_text(DEMO_PAIRED_GRAPH)
    at.radio(key="consistency_source_mode").set_value("Local paired files").run()
    at.text_input(key="consistency_cycles_local").set_value(str(cycles)).run()
    at.text_input(key="consistency_graph_local").set_value(str(graph)).run()
    assert not at.exception and not at.error
    assert all(at.dataframe[0].value["graph_consistent"])
    cycles.write_text("Interval\t1\tchr11\t100\t199\n")
    other = tmp_path / "empty_cycles.txt"
    cycles.rename(other)
    at.text_input(key="consistency_cycles_local").set_value(str(other)).run()
    assert not at.exception and not at.error
    assert any("No reconstructed paths reported" in x.value for x in at.info)
    at.radio(key="amplicon_view_mode").set_value("Breakpoint graph").run()
    assert not at.exception and not at.error
