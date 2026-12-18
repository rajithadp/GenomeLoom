"""Interactive regression for one path selection shared across analysis views."""
from navigation_helpers import navigate_amplicon
from test_graph_read_evidence import _start_app
from test_project_inputs import SAMPLE, AMP, PREFIX, HEADER, ROW, GRAPH
from test_dashboard_data import TWO_PATHS
from genomeloom.project_inputs import scan_project, activate_project


def test_dashboard_demo(tmp_path, monkeypatch):
    at = _start_app(tmp_path,monkeypatch,"Dashboard")
    assert not at.error and not at.exception
    assert {m.label:m.value for m in at.metric}["Reported paths"]=="2"
    assert any("Invented dashboard" in x.value for x in at.info)
    at.selectbox(key="dashboard_demo_path").set_value(2).run()
    assert not at.error and not at.exception
    assert any(x.value.startswith("Path 2") for x in at.subheader)


def test_one_project_path_follows_navigation(tmp_path, monkeypatch):
    root=tmp_path/"project"
    inputs=root/"inputs"
    inputs.mkdir(parents=True)
    (inputs/(PREFIX+"_cycles.txt")).write_text(TWO_PATHS)
    (inputs/(PREFIX+"_graph.txt")).write_text(GRAPH)
    run=root/"run"
    run.mkdir()
    (run/"test_amplicon_classification_profiles.tsv").write_text(HEADER+ROW)
    beds=run/"test_classification_bed_files"
    beds.mkdir()
    (beds/(PREFIX+"_ecDNA_1_intervals.bed")).write_text("chr8\t110\t125\n")
    annotations=tmp_path/"regulatory.bed"
    annotations.write_text("chr8\t110\t125\tFixture\n")
    project=activate_project(scan_project(root),pair_id="inputs/"+PREFIX,assembly="GRCh37",
                             origin="0-based inclusive",confirmed=True,
                             profile_id="run/test_amplicon_classification_profiles.tsv",
                             classifier_confirmed=True,classifier_version="2.0.1")
    at=_start_app(tmp_path,monkeypatch,"Dashboard")
    at.session_state["amplicon_project"]=project
    at.run()
    assert not at.error and not at.exception
    assert {m.label:m.value for m in at.metric}["ecDNA+"]=="Positive"
    at.selectbox(key="project_path_id").set_value(2).run()
    assert not at.error and not at.exception
    metrics={m.label:m.value for m in at.metric}
    assert metrics["Reported path length"]=="100 bp"
    assert metrics["Fragment occurrences"]=="2"
    assert metrics["Graph-consistent paths"]=="2/2"

    def navigate(view):
        navigate_amplicon(at, view)
        assert not at.error and not at.exception
        assert at.selectbox(key="project_path_id").value==2

    navigate("Reconstructed paths")
    assert not any(x.label=="Path to inspect" for x in at.selectbox)
    ordered=next(x.value for x in at.dataframe if "order" in x.value.columns)
    assert ordered["path_id"].tolist()==[2,2]
    navigate("Graph-to-path consistency")
    assert not any(x.label=="Path to inspect" for x in at.selectbox)
    checked=next(x.value for x in at.dataframe if "fragment_order" in x.value.columns)
    assert len(checked)==2
    navigate("Copy-number flow")
    assert {m.label:m.value for m in at.metric}["Sequence capacity covered"]=="87.50%"
    navigate("Breakpoint graph")
    navigate("Path annotations")
    at.selectbox(key="annot_assembly").set_value("GRCh37").run()
    at.checkbox(key="annot_confirm_reference").check().run()
    at.radio(key="annot_regulatory_intervals_mode").set_value("Local file").run()
    at.text_input(key="annot_regulatory_intervals_local").set_value(str(annotations)).run()
    assert not at.error and not at.exception
    assert {m.label:m.value for m in at.metric}["Projected pieces"]=="2"
    navigate("Classifier features")
    next(b for b in at.button if b.label=="Import classifier features").click().run()
    assert not at.error and not at.exception
    assert not any(x.label=="Path for spatial overlap" for x in at.selectbox)
    assert {m.label:m.value for m in at.metric}["Path occurrence overlap"]=="30 bp"
    navigate("Integrated report")
    assert not any(x.label=="Report path" for x in at.selectbox)
    next(b for b in at.button if b.label=="Generate integrated evidence report").click().run()
    assert not at.error and not at.exception
    report=at.session_state["integrated_amplicon_snapshot"]["report"]
    assert report["selected_path"]["path_id"]==2
    assert report["flow"]["summary"]["n_paths"]==2
    assert report["classifier_features"]["selected_path_overlaps"][0]["projection"]["path_occurrence_overlap_bp"]==30
    for independent in ("Native reconstructions", "Cross-caller amplicon matching"):
        navigate_amplicon(at, independent)
        assert not at.error and not at.exception
        assert not any(x.label=="Project path" for x in at.selectbox)
        assert not any(x.key=="project_clear" for x in at.button)
        assert at.session_state["amplicon_project"]["id"]==project["id"]
        assert at.session_state["integrated_amplicon_snapshot"]["report"]==report
    navigate("Dashboard")
    assert at.session_state["integrated_amplicon_snapshot"]["report"]==report
    at.session_state["path_profile_result"]={"test_stale":True}
    at.session_state["path_junction_scan_result"]={"test_stale":True}
    at.selectbox(key="project_path_id").set_value(1).run()
    assert not at.error and not at.exception
    assert "integrated_amplicon_snapshot" not in at.session_state
    assert "path_profile_result" not in at.session_state
    assert "path_junction_scan_result" not in at.session_state
    assert "classifier_feature_snapshot" in at.session_state
    navigate_amplicon(at, "Classifier features")
    assert not at.error and not at.exception
    assert {m.label:m.value for m in at.metric}["Path occurrence overlap"]=="15 bp"
    navigate_amplicon(at, "Integrated report")
    assert not any(m.label=="Reported length" for m in at.metric)
    next(b for b in at.button if b.label=="Generate integrated evidence report").click().run()
    assert not at.error and not at.exception
    report2=at.session_state["integrated_amplicon_snapshot"]["report"]
    assert report2["selected_path"]["path_id"]==1
    assert report2["flow"]["summary"]==report["flow"]["summary"]
    at.button(key="project_clear").click().run()
    assert not at.error and not at.exception
    assert not any(x.label=="Project path" for x in at.selectbox)
    assert any(x.label=="Paired input" for x in at.radio)


def test_pathless_project_dashboard(tmp_path, monkeypatch):
    root=tmp_path/"project"
    root.mkdir()
    (root/(PREFIX+"_cycles.txt")).write_text("Interval 1 chr8 100 149\n")
    (root/(PREFIX+"_graph.txt")).write_text(GRAPH)
    project=activate_project(scan_project(root),pair_id=PREFIX,assembly="GRCh37",
                             origin=None,confirmed=True)
    at=_start_app(tmp_path,monkeypatch,"Dashboard")
    at.session_state["amplicon_project"]=project
    at.run()
    assert not at.error and not at.exception
    metrics={m.label:m.value for m in at.metric}
    assert metrics["Reported paths"]=="0"
    assert metrics["Graph-consistent paths"]=="Not assessed"
    assert metrics["Over-allocated groups (review)"]=="Not assessed"
    assert not any(x.label=="Project path" for x in at.selectbox)
    assert any("No classifier profile selected" in x.value for x in at.caption)
