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
    assert [t.theta[0] for t in arcs] == pytest.approx([360 * (sum(f.segment.length_bp for f in cyclic.fragments[:i]) + frag.segment.length_bp/2) / cyclic.length_bp for i,frag in enumerate(cyclic.fragments)])
    assert all(len(label)<=5 for trace in circle.data if trace.type=="scatterpolar" for label in trace.text)
    assert sum(t.width[0] for t in arcs) == pytest.approx(360)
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


def test_local_legacy_and_interval_only_imports(tmp_path, monkeypatch):
    from streamlit.testing.v1 import AppTest
    app = Path(__file__).resolve().parents[1] / "genomeloom" / "app.py"
    monkeypatch.chdir(tmp_path)
    path = tmp_path / "legacy_cycles.txt"
    path.write_text("Segment\t1\tchr11\t100\t199\nSegment\t2\tchr8\t200\t249\n"
                    "Cycle=1;Copy_count=3;Segments=2-,0-,0+,1+\n")
    at = AppTest.from_file(str(app), default_timeout=30).run()
    at.sidebar.radio(key="workspace_mode").set_value("Amplicon Explorer").run()
    at.radio(key="amplicon_source_mode").set_value("Local cycles file").run()
    at.selectbox(key="amplicon_caller").set_value("AmpliconArchitect").run()
    at.text_input(key="amplicon_local_path").set_value(str(path)).run()
    assert not at.exception
    assert not at.error
    assert at.dataframe[1].value["segment_id"].tolist() == [1, 2]
    assert any("Legacy linear path" in item.value for item in at.info)
    empty = tmp_path / "interval_only.txt"
    empty.write_text("Interval\t1\tchr11\t100\t199\n")
    at.text_input(key="amplicon_local_path").set_value(str(empty)).run()
    assert not at.exception
    assert not at.error
    assert not at.dataframe
    assert any("No reconstructed paths reported" in item.value for item in at.info)
