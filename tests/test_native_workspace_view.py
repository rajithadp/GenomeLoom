"""Interactive regression for the independent native reconstruction workspace."""
import pytest
from navigation_helpers import navigate_amplicon

from test_graph_read_evidence import _start_app
from genomeloom.native_workspace_data import DEMO_BED, DEMO_SUMMARY, demo_inventory


def labeled(elements,label):
    return next(x for x in elements if x.label == label)


def test_native_demo_and_comparison(tmp_path,monkeypatch):
    at = _start_app(tmp_path,monkeypatch,"Native reconstructions")
    assert not at.error and not at.exception
    assert labeled(at.metric,"Reported traversal length").value=="2,500 bp"
    assert labeled(at.metric,"Fragment occurrences").value=="4"
    assert at.get("plotly_chart")
    labeled(at.radio,"Path layout").set_value("Linear").run()
    assert not at.error and not at.exception
    labeled(at.selectbox,"Input A record").set_value("18").run()
    assert labeled(at.metric,"Reported traversal length").value=="1,000 bp"
    at.radio(key="native_ws_task").set_value("Compare two reported paths").run()
    labeled(at.selectbox,"Input A record").set_value("0").run()
    next(x for x in at.checkbox if x.label.startswith("Acknowledge the displayed")).check().run()
    labeled(at.button,"Compare native paths").click().run()
    assert not at.error and not at.exception
    assert labeled(at.metric,"Shared unique reference").value=="1,500 bp"
    assert labeled(at.metric,"Exact oriented pairs").value=="3"
    assert any("Exact normalized reference traversal" in x.value for x in at.success)
    assert at.session_state["native_workspace_comparison"]["value"]["BAM_assessment"]=="Not_requested"
    labeled(at.number_input,"Junction proximity window (bp)").set_value(5).run()
    assert "native_workspace_comparison" not in at.session_state
    assert not any(x.label=="Shared unique reference" for x in at.metric)
    assert not at.error and not at.exception


def test_native_local_unresolved(tmp_path,monkeypatch):
    bed,summary=tmp_path/"reconstruct.bed",tmp_path/"summary.txt"
    bed.write_bytes(DEMO_BED)
    summary.write_bytes(DEMO_SUMMARY)
    at=_start_app(tmp_path,monkeypatch,"Native reconstructions")
    at.radio(key="native_ws_input_mode").set_value("Local reconstruction files").run()
    labeled(at.text_input,"Input A local reconstruction BED/TSV path").set_value(str(bed))
    labeled(at.text_input,"Input A optional Decoil summary path").set_value(str(summary))
    labeled(at.button,"Load input A").click().run()
    assert not at.error and not at.exception
    assert labeled(at.metric,"Reported traversal length").value=="2,500 bp"
    rows=next(x.value for x in at.dataframe if "path_start0" in x.value.columns)
    assert "reference_start0" not in rows.columns
    assert len(rows)==4
    assert any("Original coordinate origin: Unresolved" in x.value for x in at.caption)
    labeled(at.selectbox,"Input A record").set_value("18").run()
    navigate_amplicon(at,"Dashboard")
    navigate_amplicon(at,"Native reconstructions")
    assert not at.error and not at.exception
    assert at.radio(key="native_ws_input_mode").value=="Local reconstruction files"
    assert labeled(at.selectbox,"Input A record").value=="18"
    assert labeled(at.metric,"Reported traversal length").value=="1,000 bp"
    labeled(at.text_input,"Input A local reconstruction BED/TSV path").set_value(str(bed)+".missing")
    labeled(at.button,"Load input A").click().run()
    assert at.error and not at.exception
    assert not any(x.label=="Reported traversal length" for x in at.metric)


def test_native_plot_exact_offsets():
    pytest.importorskip("plotly")
    pytest.importorskip("streamlit")
    from genomeloom.native_workspace_view import make_native_figure
    a=demo_inventory("Decoil")
    ring=make_native_figure(a,"0")
    assert sum(sum(x.width) for x in ring.data if x.type=="barpolar")==pytest.approx(360)
    assert sum(len(x.width) for x in ring.data if x.type=="barpolar")==4
    labels=[label for trace in ring.data if trace.type=="scatterpolar" for label in trace.text]
    assert set(labels)=={"1-","2-","3+","4-"}
    assert ring.layout.height==500
    assert sum(len(x.hovertext) for x in ring.data if x.type=="barpolar")==4
    linear=make_native_figure(a,"0",circular_layout=False)
    assert sorted((start,start+width) for x in linear.data for start,width in zip(x.base,x.x))==[
        (0,500),(500,1500),(1500,2000),(2000,2500)]
    assert any("02.00" in hover for x in linear.data for hover in x.hovertext)
    assert any("93.101" in hover for x in linear.data for hover in x.hovertext)
