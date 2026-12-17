from test_graph_read_evidence import FIXTURE_CYCLES, FIXTURE_GRAPH, _start_app


def test_feature_import_and_optional_path_overlap(tmp_path, monkeypatch):
    cycles = tmp_path/"fixture_cycles.txt"
    graph = tmp_path/"fixture_graph.txt"
    cycles.write_text(FIXTURE_CYCLES)
    graph.write_text(FIXTURE_GRAPH)
    (tmp_path/"invented_amplicon_classification_profiles.tsv").write_text(
        "sample_name\tamplicon_number\tamplicon_decomposition_class\tecDNA+\tBFB+\n"
        "Fixture\tamplicon3\tCyclic\tPositive\tNone detected\n")
    beds = tmp_path/"invented_classification_bed_files"
    beds.mkdir()
    (beds/"Fixture_amplicon3_ecDNA_1_intervals.bed").write_text("chr8\t1002\t1012\n")
    (beds/"Fixture_amplicon3_unknown_1_intervals.bed").write_text("chr1\t1\t20\n")
    at = _start_app(tmp_path,monkeypatch,"Classifier features")
    at.text_input(key="consistency_cycles_local").set_value(str(cycles)).run()
    at.text_input(key="consistency_graph_local").set_value(str(graph)).run()
    at.selectbox(key="consistency_assembly").set_value("GRCh38").run()
    for label,value in [("Classifier local run directory",str(tmp_path)),
                        ("Classifier output prefix","invented"),
                        ("Classifier exact sample_name","Fixture"),
                        ("Classifier exact amplicon_number","amplicon3")]:
        next(x for x in at.text_input if x.label==label).set_value(value)
    next(x for x in at.selectbox if x.label=="Classifier reference assembly").set_value("GRCh38")
    next(x for x in at.checkbox if x.label.startswith("Confirm this run classified")).check()
    next(b for b in at.button if b.label=="Import classifier features").click().run()
    assert not at.exception and not at.error
    result = at.session_state["classifier_feature_snapshot"]["data"]
    assert [f["feature"] for f in result["features"]]==["ecDNA_1","unknown_1"]
    assert not any(m.label=="Path occurrence overlap" for m in at.metric)
    next(x for x in at.selectbox if x.label=="Declared original AA cycles origin").set_value("0-based inclusive").run()
    assert not at.exception and not at.error
    metrics = {m.label:m.value for m in at.metric}
    assert metrics["Unique reference overlap"]=="10 bp"
    assert metrics["Path occurrence overlap"]=="10 bp"


def test_integrated_report_reuses_the_classifier_profile(tmp_path, monkeypatch):
    import io
    import json
    import zipfile
    cycles=tmp_path/"fixture_cycles.txt"
    graph=tmp_path/"fixture_graph.txt"
    cycles.write_text(FIXTURE_CYCLES)
    graph.write_text(FIXTURE_GRAPH)
    profile=tmp_path/"invented_amplicon_classification_profiles.tsv"
    profile.write_text("sample_name\tamplicon_number\tamplicon_decomposition_class\tecDNA+\tBFB+\n"
                       "Fixture\tamplicon3\tCyclic\tPositive\tNone detected\n")
    beds=tmp_path/"invented_classification_bed_files"
    beds.mkdir()
    (beds/"Fixture_amplicon3_ecDNA_1_intervals.bed").write_text("chr8\t1002\t1012\n")
    at=_start_app(tmp_path,monkeypatch,"Integrated report")
    at.radio(key="consistency_source_mode").set_value("Local paired files").run()
    at.text_input(key="consistency_cycles_local").set_value(str(cycles)).run()
    at.text_input(key="consistency_graph_local").set_value(str(graph)).run()
    at.selectbox(key="consistency_assembly").set_value("GRCh38").run()
    at.selectbox(key="report_origin").set_value("0-based inclusive").run()
    for label,value in [("Report declared paired-input sample","Fixture"),
                        ("Report local classification profile TSV path",str(profile)),
                        ("Report classifier amplicon_number","amplicon3")]:
        next(x for x in at.text_input if x.label==label).set_value(value)
    next(x for x in at.selectbox if x.label=="Report classifier assembly").set_value("GRCh38")
    next(x for x in at.checkbox if x.label.startswith("Confirm classifier used")).check()
    next(x for x in at.checkbox if x.label=="Include classifier feature intervals and metadata").check()
    next(b for b in at.button if b.label=="Generate integrated evidence report").click().run()
    assert not at.error and not at.exception
    snapshot=at.session_state["integrated_amplicon_snapshot"]
    section=snapshot["report"]["classifier_features"]
    assert section["status"]=="Partially_assessed" # omitted optional tables
    assert section["selected_path_overlaps"][0]["projection"]["unique_reference_overlap_bp"]==10
    with zipfile.ZipFile(io.BytesIO(snapshot["bundle"])) as z:
        assert json.loads(z.read("amplicon_evidence_report.json"))==snapshot["report"]
        assert "tables/classifier_feature_path_summary.tsv" in z.namelist()
