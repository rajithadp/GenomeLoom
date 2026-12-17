"""Interactive comparison and shared project selection regressions."""
from test_graph_read_evidence import _start_app
import test_project_inputs as fixtures
from test_project_inputs import PREFIX
from test_dashboard_data import TWO_PATHS


def test_architecture_demo(tmp_path,monkeypatch):
    at=_start_app(tmp_path,monkeypatch,"Architecture comparison")
    assert not at.error and not at.exception
    assert any("Exact normalized reference traversal match" in x.value for x in at.success)
    assert {m.label:m.value for m in at.metric}["Multiplicity overlap (Jaccard)"]=="100.0%"
    at.selectbox(key="arch_B_path").set_value(2).run()
    assert not at.error and not at.exception
    assert any("Different normalized reported traversals" in x.value for x in at.info)
    assert {m.label:m.value for m in at.metric}["Reference overlap (Jaccard)"]=="100.0%"
    assert {m.label:m.value for m in at.metric}["Multiplicity overlap (Jaccard)"]=="75.0%"


def test_architecture_project_path_selection(tmp_path,monkeypatch):
    f=fixtures.ProjectTests()
    f.setUp()
    try:
        f.write("inputs/"+PREFIX+"_cycles.txt",TWO_PATHS)
        at=_start_app(tmp_path,monkeypatch,"Architecture comparison")
        at.session_state["amplicon_project"]=f.activate()
        at.run()
        assert not at.error and not at.exception
        at.selectbox(key="project_path_id").set_value(2).run()
        assert not at.error and not at.exception
        at.selectbox(key="arch_B_path").set_value(2).run()
        assert not at.error and not at.exception
        assert any("Exact normalized reference traversal match" in x.value for x in at.success)
        at.selectbox(key="arch_B_path").set_value(1).run()
        assert not at.error and not at.exception
        assert any("Different normalized reported traversals" in x.value for x in at.info)
        assert {m.label:m.value for m in at.metric}["Multiplicity overlap (Jaccard)"]=="50.0%"
    finally:
        f.doCleanups()
