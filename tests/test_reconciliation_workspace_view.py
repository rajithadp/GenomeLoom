"""Regression through the existing Amplicon Explorer matching workflow."""
from test_graph_read_evidence import _start_app


def _control(controls,label):
    return next(x for x in controls if x.label==label)


def test_reconciliation_demo_groups_and_origin(tmp_path,monkeypatch):
    at=_start_app(tmp_path,monkeypatch,"Cross-caller amplicon matching")
    at.radio(key="match_workspace_task").set_value("Junction reconciliation").run()
    assert not at.error and not at.exception
    values={m.label:m.value for m in at.metric}
    assert values["Exact oriented pairs"]=="2"
    assert values["Near oriented pairs"]=="1"
    assert len(at.get("plotly_chart"))==1
    assert not any(b.label=="Inspect junction evidence" for b in at.button)
    _control(at.number_input,"Junction proximity window (bp)").set_value(0).run()
    assert not at.error and not at.exception
    assert _control(at.metric,"Near oriented pairs").value=="0"
    _control(at.radio,"Coordinate scenario").set_value("Alternative B origin").run()
    assert not at.error and not at.exception
    assert _control(at.metric,"Exact oriented pairs").value=="0"
    _control(at.selectbox,"Overlap-connected group").select_index(2).run()
    assert not at.error and not at.exception
    assert any("Unmatched overlap group" in i.value for i in at.info)
    assert "junction_workspace_query" not in at.session_state


def test_reconciliation_local_form_and_optional_bam(tmp_path,monkeypatch):
    from test_junction_evidence import make_bam
    folders={s:tmp_path/s for s in ("A","B")}
    for s,path in folders.items():
        path.mkdir()
        (path/"fixture_amplicon1_graph.txt").write_text(
            "SequenceEdge: fixture\nsequence\tchr8:1001-\tchr8:3100+\t1\t1\t2100\t1\n")
        (path/"fixture_amplicon1_cycles.txt").write_text(
            "Segment 1 chr8 1001 3100\nCycle=1;Copy_count=2;Segments=1+\n")
    bam=make_bam(tmp_path)
    at=_start_app(tmp_path,monkeypatch,"Cross-caller amplicon matching")
    at.radio(key="match_mode").set_value("Local graph folders").run()
    for side,folder in folders.items():
        at.text_input(key=f"match_folder_{side}").set_value(str(folder))
        at.text_input(key=f"match_sample_{side}").set_value("Invented")
        at.selectbox(key=f"match_assembly_{side}").set_value("GRCh38")
        at.selectbox(key=f"match_origin_{side}").set_value("1-based inclusive")
    at.checkbox(key="match_confirm").check()
    _control(at.button,"Compare graph inventories").click().run()
    at.radio(key="match_workspace_task").set_value("Junction reconciliation").run()
    _control(at.button,"Build junction comparison").click().run()
    assert at.error and not at.exception
    next(c for c in at.checkbox if c.label.startswith("Confirm selected cycles")).check()
    _control(at.button,"Build junction comparison").click().run()
    assert not at.error and not at.exception
    assert _control(at.metric,"Exact oriented pairs").value=="1"
    _control(at.radio,"BAM datasets to inspect").set_value("Input A").run()
    _control(at.text_input,"Input A indexed BAM path").set_value(str(bam))
    _control(at.text_input,"Input A dataset provenance note").set_value("Invented fixture")
    _control(at.number_input,"Minimum aligned bases").set_value(50)
    _control(at.number_input,"Maximum query gap (bp)").set_value(10)
    _control(at.number_input,"Maximum query overlap (bp)").set_value(10)
    next(c for c in at.checkbox if c.label.startswith("Confirm each BAM")).check()
    _control(at.button,"Inspect junction evidence").click().run()
    assert not at.error and not at.exception
    result=at.session_state["junction_workspace_evidence"]["result"]["dataset_reports"][0]
    assert result["totals"]["n_unique_junctions"]==1
    assert result["scans"][0]["n_candidate_read_keys"]==4
    _control(at.number_input,"Junction proximity window (bp)").set_value(5).run()
    assert "junction_workspace_evidence" not in at.session_state
    assert not at.error and not at.exception
    (folders["A"]/"fixture_amplicon1_graph.txt").write_text("different")
    _control(at.button,"Build junction comparison").click().run()
    assert any("Graph changed" in e.value for e in at.error)
    assert "junction_workspace_query" not in at.session_state
