"""Streamlit regression checks for the new independent inventory view."""
from test_graph_read_evidence import _start_app


def test_matching_demo_view(tmp_path,monkeypatch):
    at=_start_app(tmp_path,monkeypatch,"Cross-caller amplicon matching")
    assert not at.error and not at.exception
    values={m.label:m.value for m in at.metric}
    assert values["Compared pairs"]=="12"
    assert values["Positive overlap links"]=="3"
    assert values["Group membership"]=="Identical"
    assert len(at.get("plotly_chart"))==1
    at.selectbox(key="match_metric").set_value("Fraction of input B shared").run()
    assert not at.error and not at.exception
    at.radio(key="match_scenario").set_value("Alternative B origin").run()
    assert not at.error and not at.exception
    at.checkbox(key="match_positive").uncheck().run()
    assert not at.error and not at.exception


def test_matching_local_forms_and_stale_failure(tmp_path,monkeypatch):
    aa,bb=tmp_path/"A",tmp_path/"B"
    aa.mkdir()
    bb.mkdir()
    for folder,start in ((aa,10),(bb,11)):
        (folder/"fixture_amplicon1_graph.txt").write_text(
            f"SequenceEdge: example\nsequence\tchr1:{start}-\tchr1:20+\t1\t1\t10\t1\n")
    at=_start_app(tmp_path,monkeypatch,"Cross-caller amplicon matching")
    at.radio(key="match_mode").set_value("Local graph folders").run()
    for side,folder in (("A",aa),("B",bb)):
        at.text_input(key=f"match_folder_{side}").set_value(str(folder))
        at.text_input(key=f"match_sample_{side}").set_value("Invented")
        at.selectbox(key=f"match_assembly_{side}").set_value("GRCh38")
        at.selectbox(key=f"match_origin_{side}").set_value("0-based inclusive")
    at.checkbox(key="match_confirm").check()
    next(b for b in at.button if b.label=="Compare graph inventories").click().run()
    assert not at.error and not at.exception
    r=at.session_state["amplicon_matching_snapshot"]
    assert r["primary"]["summary"]["n_pairs"]==1
    assert r["primary"]["pairs"][0]["shared_bp"]==10
    assert r["primary"]["specimen_pairing"]=="Unverified specimen pairing"
    assert r["sensitivity"]["status"]=="Assessed"
    at.text_input(key="match_folder_B").set_value(str(tmp_path/"missing"))
    next(b for b in at.button if b.label=="Compare graph inventories").click().run()
    assert at.error and not at.exception
    assert "amplicon_matching_snapshot" not in at.session_state
