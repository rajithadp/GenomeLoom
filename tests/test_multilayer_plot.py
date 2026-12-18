"""Renderer geometry checks; no BAM reads or display server required."""
import pytest

pytest.importorskip("plotly")
from genomeloom.multilayer_data import build_multilayer_data
from genomeloom.multilayer_plot import make_multilayer_figure, figure_config, pack_intervals
import test_multilayer_data as fixtures
from test_multilayer_data import report
from test_dashboard_data import TWO_PATHS
import test_project_inputs as fixture


def test_exact_rendered_bars_and_markers():
    f=fixtures.MultilayerTests()
    try:
        data=build_multilayer_data(f.annotated())
        fig=make_multilayer_figure(data)
        assert tuple(fig.layout.xaxis.range)==(0,100)
        fragments=next(t for t in fig.data if t.name=="chr8")
        assert list(fragments.base)==[0,50]
        assert list(fragments.x)==[50,50]
        for layer,key in [("Genes","annotation_pieces"),("Regulatory intervals","annotation_pieces"),
                          ("Classifier feature intervals","classifier_pieces")]:
            traces=[t for t in fig.data if t.name.startswith(layer+" · ")]
            actual=sorted((int(x),int(x+w)) for t in traces for x,w in zip(t.base,t.x))
            expected=sorted((p["path_start0"],p["path_end0"]) for p in data[key] if p["track"]==layer)
            assert actual==expected
        markers=next(t for t in fig.data if t.name=="Graph check present")
        assert sorted(markers.x)==[0,20,50,80,100]
        unavailable=next(t for t in fig.data if t.name=="Not scanned / unavailable")
        assert sorted(unavailable.x)==[0,20,50,80,100]
        assert figure_config(data,fig)["toImageButtonOptions"]["format"]=="svg"
        assert "<html>" in fig.to_html(full_html=True,include_plotlyjs=True)
        stripped=make_multilayer_figure(data,(),labels=False)
        assert len(stripped.data)==1
        assert not stripped.data[0].text
        assert tuple(stripped.layout.xaxis.range)==(0,100)
    finally:
        f.doCleanups()


def test_lane_pack_no_loss_and_touching_not_overlapping():
    rows=[dict(path_start0=a,path_end0=b,record_key=str(i)) for i,(a,b) in enumerate([(0,2),(1,3),(2,4),(4,5)])]
    n,packed=pack_intervals(rows)
    assert n==2
    assert len(packed)==len(rows)
    assert sorted(x["record_key"] for _,x in packed)==["0","1","2","3"]
    d=build_multilayer_data(report(TWO_PATHS,fixture.GRAPH,path_id=2))
    fig=make_multilayer_figure(d,("Graph junction checks",))
    assert {t.name for t in fig.data}=={"chr8","Graph check present"}


def test_completed_bam_snapshot_uses_counts_not_read_keys(tmp_path):
    pytest.importorskip("pysam")
    from test_integrated_report import build
    from test_junction_evidence import make_bam, S
    import json
    r=build(bam_path=str(make_bam(tmp_path)),confirmed=True,sample="Fixture",
            bam_sample="Fixture",bam_assembly="GRCh38",settings=S)
    data=build_multilayer_data(r)
    scan=r["reads"]["profile"]["scans"][0]
    j=data["junctions"][0]
    assert j["n_candidate_read_keys"]==scan["n_candidate_read_keys"]==4
    assert j["n_partner_geometry_observed"]==scan["n_partner_geometry_observed"]
    assert j["scan_id"]==1
    assert j["path_positions0"]==[0,2100]
    fig=make_multilayer_figure(data,("BAM candidate scans",))
    marker=next(t for t in fig.data if t.name=="Partner alignment observed")
    assert list(marker.x)==[0,2100]
    assert all(c[4]=="4" for c in marker.customdata)
    assert "read_name" not in json.dumps(data)
    assert "read_name" not in fig.to_json()
