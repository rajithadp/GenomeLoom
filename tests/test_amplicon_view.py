"""Regression tests for the optional explorer (requires UI dependencies)."""
from pathlib import Path

import pytest

pytest.importorskip("streamlit")
pytest.importorskip("plotly")

from genomeloom.amplicon_view import make_path_figure
from genomeloom.amplicons import DEMO_CYCLES, parse_cycles


def test_cyclic_and_linear_figure_geometry():
    cyclic, linear = parse_cycles(DEMO_CYCLES).paths
    circle = make_path_figure(cyclic)
    arcs = [trace for trace in circle.data if trace.type == "barpolar"]
    assert len(arcs) == 4  # repeated fragments have independent positions
    assert sum(t.width[0] for t in arcs) == pytest.approx(360 * .97)
    line = make_path_figure(linear)
    assert len(line.data) == 2 and all(t.type == "bar" for t in line.data)
    assert line.data[1].base[0] == 120_000
    assert line.layout.xaxis.range[-1] == 280_000


def test_optional_workspace_switch(tmp_path, monkeypatch):
    from streamlit.testing.v1 import AppTest
    app = Path(__file__).resolve().parents[1] / "genomeloom" / "app.py"
    monkeypatch.chdir(tmp_path)
    at = AppTest.from_file(str(app), default_timeout=30).run()
    assert not at.exception
    assert at.sidebar.radio(key="workspace_mode").value == "Genome viewer"
    at.sidebar.radio(key="workspace_mode").set_value("Amplicon Explorer").run()
    assert not at.exception
    assert at.title[0].value == "Amplicon Explorer"
    assert len(at.dataframe) == 2
    at.selectbox(key="amplicon_path_id").set_value(2).run()
    assert not at.exception
    assert at.dataframe[1].value["orientation"].tolist() == ["+", "-"]
    at.sidebar.radio(key="workspace_mode").set_value("Genome viewer").run()
    assert not at.exception
