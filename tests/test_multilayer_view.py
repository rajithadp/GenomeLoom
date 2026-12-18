"""Shared report snapshot regression across the interactive visualisation and report."""
from navigation_helpers import navigate_amplicon
from test_graph_read_evidence import _start_app
import test_project_inputs as fixtures
from test_project_inputs import PREFIX
from test_dashboard_data import TWO_PATHS


def test_visualisation_snapshot_reuse_and_invalidation(tmp_path, monkeypatch):
    f=fixtures.ProjectTests()
    f.setUp()
    try:
        f.write("inputs/"+PREFIX+"_cycles.txt", TWO_PATHS)
        genes=f.write("genes.gtf",'chr8\tdemo\tgene\t111\t125\t.\t+\t.\tgene_id "X"; gene_name "Test";\n')
        project=f.activate()
        at=_start_app(tmp_path,monkeypatch,"Integrated visualisation")
        at.session_state["amplicon_project"]=project
        at.run()
        assert not at.error and not at.exception
        at.selectbox(key="project_path_id").set_value(2).run()
        next(x for x in at.text_input if x.label=="Report local gene GTF path (optional)").set_value(str(genes))
        next(x for x in at.checkbox if x.label.startswith("Confirm paired inputs")).check()
        next(x for x in at.selectbox if x.label=="Report annotation assembly").set_value("GRCh37")
        next(b for b in at.button if b.label=="Generate integrated evidence report").click().run()
        assert not at.error and not at.exception
        r=at.session_state["integrated_amplicon_snapshot"]["report"]
        assert r["selected_path"]["path_id"]==2
        assert len(r["annotations"]["pieces"])==2
        assert r["classifier_features"]["selected_path_overlaps"][0]["projection"]["path_occurrence_overlap_bp"]==30
        assert len(at.get("plotly_chart"))==1
        assert not any(b.label=="Generate integrated evidence report" for b in at.button)
        at.multiselect(key="multilayer_visible_layers").set_value(["Genes","Classifier feature intervals"]).run()
        assert not at.error and not at.exception
        assert at.session_state["integrated_amplicon_snapshot"]["report"]==r
        next(x for x in at.selectbox if x.label=="Inspect fragment occurrence").set_value(2).run()
        assert not at.error and not at.exception
        next(x for x in at.checkbox if x.label=="Focus selected fragment").check().run()
        assert not at.error and not at.exception
        next(x for x in at.radio if x.label=="Reconstruction layout").set_value("Circular tracks").run()
        assert not at.error and not at.exception
        assert len(at.get("plotly_chart"))==1
        assert next(x for x in at.selectbox if x.label=="Inspect fragment occurrence").value==2
        at.selectbox(key="multilayer_figure_profile").set_value("Manuscript").run()
        next(x for x in at.text_input if x.label=="Custom figure title (optional)").set_value("Fixture architecture").run()
        assert not at.error and not at.exception
        assert len(at.get("plotly_chart"))==1
        assert len(at.get("download_button"))>=4
        assert at.session_state["integrated_amplicon_snapshot"]["report"]==r
        navigate_amplicon(at, "Integrated report")
        assert not at.error and not at.exception
        assert at.session_state["integrated_amplicon_snapshot"]["report"]==r
        navigate_amplicon(at, "Integrated visualisation")
        assert not at.error and not at.exception
        assert len(at.get("plotly_chart"))==1
        assert at.session_state["integrated_amplicon_snapshot"]["report"]==r
        at.selectbox(key="project_path_id").set_value(1).run()
        assert not at.error and not at.exception
        assert "integrated_amplicon_snapshot" not in at.session_state
        assert any(b.label=="Generate integrated evidence report" for b in at.button)
        assert not at.get("plotly_chart")
    finally:
        f.doCleanups()


def test_visualisation_demo(tmp_path, monkeypatch):
    at=_start_app(tmp_path,monkeypatch,"Integrated visualisation")
    assert not at.error and not at.exception
    next(b for b in at.button if b.label=="Generate integrated evidence report").click().run()
    assert not at.error and not at.exception
    assert at.session_state["integrated_amplicon_snapshot"]["report"]["provenance"]["synthetic"]
    assert len(at.get("plotly_chart"))==1
