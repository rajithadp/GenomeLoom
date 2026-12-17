from pathlib import Path
import pytest

pytest.importorskip("streamlit")
pytest.importorskip("plotly")

from genomeloom.breakpoint_graph import DEMO_GRAPH, parse_graph
from genomeloom.graph_view import make_graph_figure, preview_edges


def test_graph_figure_and_source_vertex():
    g = parse_graph(DEMO_GRAPH)
    fig = make_graph_figure(g.edges)
    assert set(fig.layout.yaxis.ticktext) == {"chr8", "chr11", "External / unknown"}
    assert {t.name for t in fig.data if t.showlegend is not False} >= {
        "sequence", "source", "concordant", "discordant", "Vertex"}


def test_graph_view_standalone_and_cycles_switch(tmp_path, monkeypatch):
    from streamlit.testing.v1 import AppTest
    app = Path(__file__).resolve().parents[1] / "genomeloom" / "app.py"
    monkeypatch.chdir(tmp_path)
    at = AppTest.from_file(str(app), default_timeout=30).run()
    at.sidebar.radio(key="workspace_mode").set_value("Amplicon Explorer").run()
    at.radio(key="amplicon_view_mode").set_value("Breakpoint graph").run()
    assert not at.exception and not at.error
    assert len(at.metric) == 4
    assert len(at.dataframe[0].value) == 7
    at.multiselect(key="graph_types").set_value(["discordant"]).run()
    assert len(at.dataframe[0].value) == 2
    path = tmp_path / "test_graph.txt"
    path.write_text(DEMO_GRAPH)
    at.radio(key="graph_source_mode").set_value("Local graph file").run()
    at.text_input(key="graph_local_path").set_value(str(path)).run()
    assert not at.exception and not at.error
    assert len(at.dataframe[0].value) == 2
    at.radio(key="amplicon_view_mode").set_value("Reconstructed paths").run()
    assert not at.exception and not at.error
    assert len(at.dataframe) == 2



def test_large_graph_preview_preserves_edge_type_representation():
    g = parse_graph(DEMO_GRAPH)
    edges = g.sequence_edges * 100 + g.breakpoint_edges
    shown = preview_edges(edges)
    assert len(shown) == 150
    assert {e.kind for e in shown} == {"sequence", "concordant", "discordant", "source"}
