"""UI regression: load once, navigate, and report using the same sample."""
from test_graph_read_evidence import _start_app
from test_project_inputs import SAMPLE, AMP, PREFIX, HEADER, ROW, CYCLES, GRAPH


def test_project_load_once_and_reuse_in_views(tmp_path, monkeypatch):
    inputs = tmp_path/"inputs"
    inputs.mkdir()
    (inputs/(PREFIX+"_cycles.txt")).write_text(CYCLES)
    (inputs/(PREFIX+"_graph.txt")).write_text(GRAPH)
    run = tmp_path/"run"
    run.mkdir()
    (run/"test_amplicon_classification_profiles.tsv").write_text(HEADER+ROW)
    beds = run/"test_classification_bed_files"
    beds.mkdir()
    (beds/(PREFIX+"_ecDNA_1_intervals.bed")).write_text("chr8\t110\t125\n")
    at = _start_app(tmp_path,monkeypatch,"Reconstructed paths")
    at.text_input(key="project_root").set_value(str(tmp_path))
    at.button(key="project_scan").click().run()
    assert not at.error and not at.exception
    next(x for x in at.selectbox if x.label=="AA pair").set_value("inputs/"+PREFIX).run()
    next(x for x in at.selectbox if x.label=="Project reference assembly").set_value("GRCh37")
    next(x for x in at.selectbox if x.label=="Original AA coordinate origin").set_value("0-based inclusive")
    next(x for x in at.selectbox if x.label=="Classifier profile (optional)").set_value(
        "run/test_amplicon_classification_profiles.tsv")
    next(x for x in at.text_input if x.label=="Classifier version (optional)").set_value("2.0.1")
    next(x for x in at.checkbox if x.label.startswith("Confirm cycles and graph")).check()
    next(x for x in at.checkbox if x.label.startswith("If a profile is selected")).check()
    next(x for x in at.button if x.label=="Load selected project").click().run()
    assert not at.error and not at.exception
    assert at.session_state["amplicon_project"]["sample"]==SAMPLE
    assert at.radio(key="amplicon_view_mode").value=="Dashboard"
    assert at.selectbox(key="project_path_id").value==1
    assert not any(x.label=="Cycles data" for x in at.radio)
    at.radio(key="amplicon_view_mode").set_value("Graph-to-path consistency").run()
    assert not at.error and not at.exception
    assert not any(x.label=="Paired input" for x in at.radio)
    assert {m.label:m.value for m in at.metric}["Consistent under these checks"]=="1"
    at.radio(key="amplicon_view_mode").set_value("Breakpoint graph").run()
    assert not at.error and not at.exception
    assert not any(x.label=="Graph data" for x in at.radio)
    at.radio(key="amplicon_view_mode").set_value("Classifier features").run()
    next(x for x in at.button if x.label=="Import classifier features").click().run()
    assert not at.error and not at.exception
    assert not any(x.label=="Classifier exact sample_name" for x in at.text_input)
    assert {m.label:m.value for m in at.metric}["Path occurrence overlap"]=="15 bp"
    at.radio(key="amplicon_view_mode").set_value("Integrated report").run()
    assert not any(x.label=="Report local classification profile TSV path" for x in at.text_input)
    next(x for x in at.button if x.label=="Generate integrated evidence report").click().run()
    assert not at.error and not at.exception
    result = at.session_state["integrated_amplicon_snapshot"]["report"]
    assert result["classifier"]["status"]=="Matched"
    assert result["classifier"]["declared_amplicon_number"]==AMP
    assert result["classifier_features"]["selected_path_overlaps"][0]["projection"]["unique_reference_overlap_bp"]==15
    assert result["provenance"]["project_selection"]["cycles_relative"]=="inputs/"+PREFIX+"_cycles.txt"
    at.button(key="project_clear").click().run()
    assert not at.error and not at.exception
    assert any(x.label=="Paired input" for x in at.radio)
