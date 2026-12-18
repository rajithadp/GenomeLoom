"""Regression checks for the inventory matrix and retained exact classes."""
from test_graph_read_evidence import _start_app
import test_project_inputs as fixtures
from test_project_inputs import PREFIX
from test_dashboard_data import TWO_PATHS


def test_reconciliation_demo_matrix_and_snapshot(tmp_path,monkeypatch):
    at=_start_app(tmp_path,monkeypatch,"Architecture comparison")
    at.radio(key="architecture_scope").set_value("Entire path inventories").run()
    assert not at.error and not at.exception
    report=at.session_state["architecture_reconciliation_snapshot"]["report"]
    m=report["summary"]
    assert m["n_pairs"]==12
    assert m["n_nonunique_exact_classes"]==1
    assert m["pair_relationship_counts"]["Exact normalized traversal"]==4
    assert {x.label:x.value for x in at.metric}["Compared pairs"]=="12"
    assert len(at.get("plotly_chart"))==1
    at.selectbox(key="reconcile_matrix_metric").set_value("Traversal multiplicity Jaccard").run()
    assert not at.error and not at.exception
    assert at.session_state["architecture_reconciliation_snapshot"]["report"]==report
    from genomeloom.architecture_reconcile_view import matrix_figure
    f=matrix_figure(report,"Exact normalized traversal")
    assert tuple(f.data[0].x)==("B 1","B 2","B 3","B 4")
    assert tuple(f.data[0].y)==("A 1","A 2","A 3")
    assert [list(row) for row in f.data[0].z]==[[1,0,1,0],[0,0,0,0],[1,0,1,0]]
    at.checkbox(key="reconcile_inspect").check().run()
    assert not at.error and not at.exception
    assert any("Exact normalized reference traversal match" in x.value for x in at.success)


def test_reconciliation_project_self_comparison_and_detail(tmp_path,monkeypatch):
    f=fixtures.ProjectTests()
    f.setUp()
    try:
        f.write("inputs/"+PREFIX+"_cycles.txt",TWO_PATHS)
        at=_start_app(tmp_path,monkeypatch,"Architecture comparison")
        at.session_state["amplicon_project"]=f.activate()
        at.run()
        at.radio(key="architecture_scope").set_value("Entire path inventories").run()
        assert not at.error and not at.exception
        snap=at.session_state["architecture_reconciliation_snapshot"]
        r=snap["report"]
        assert r["summary"]["n_pairs"]==4
        assert r["summary"]["n_one_to_one_exact_classes"]==2
        assert r["identical_decoded_input_text"]
        at.selectbox(key="project_path_id").set_value(2).run()
        assert not at.error and not at.exception
        assert at.session_state["architecture_reconciliation_snapshot"]["report"]==r
        at.checkbox(key="reconcile_inspect").check().run()
        assert not at.error and not at.exception
        at.selectbox(key="reconcile_B_"+snap["identity"]).set_value(2).run()
        assert not at.error and not at.exception
        assert any("Exact normalized reference traversal match" in x.value for x in at.success)
    finally:
        f.doCleanups()
