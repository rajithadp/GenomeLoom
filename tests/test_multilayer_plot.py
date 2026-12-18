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


def test_coordinated_copy_number_and_focus():
    d=build_multilayer_data(report())
    f=make_multilayer_figure(d,selected_fragment=2,focus=True)
    t=next(t for t in f.data if t.name=="Reported graph sequence CN")
    assert t.yaxis=="y2"
    assert list(t.x)==[0,10,20,None,20,35,50,None,50,65,80,None,80,90,100,None]
    assert list(t.y)==[8,8,8,None]*4
    assert list(f.layout.xaxis.range)==[50,100]
    assert len([s for s in f.layout.shapes if s.type=="rect"])==2
    assert len(next(t for t in f.data if t.name=="chr8").x)==2
    incomplete=fixtures.CYCLES.replace("Cycle=1","Segment 2 chrX 10 20\nCycle=1")+"Cycle=2;Copy_count=2;Segments=2+\n"
    d=build_multilayer_data(report(cycles=incomplete))
    fig=make_multilayer_figure(d)
    assert not any(t.name=="Reported graph sequence CN" for t in fig.data)
    assert any("Not assessed" in a.text for a in fig.layout.annotations)


def test_circular_geometry_once_per_occurrence():
    import math
    from genomeloom.multilayer_circular_plot import make_circular_multilayer_figure
    f=fixtures.MultilayerTests()
    try:
        d=build_multilayer_data(f.annotated())
        fig=make_circular_multilayer_figure(d,selected_fragment=2)
        assert fig.layout.polar.angularaxis.direction=="clockwise"
        fragments=next(t for t in fig.data if t.name=="chr8")
        assert list(fragments.width)==[180,180]
        assert list(fragments.theta)==[90,270]
        assert list(fragments.marker.line.width)==[.9,3]
        cn=next(t for t in fig.data if t.name=="Reported graph sequence CN")
        assert list(cn.width)==[72,108,108,72]
        assert list(cn.marker.color)==[8,8,8,8]
        assert list(cn.marker.colorbar.tickvals)==[8]
        for layer,key in [("Genes","annotation_pieces"),("Regulatory intervals","annotation_pieces"),
                          ("Classifier feature intervals","classifier_pieces")]:
            traces=[t for t in fig.data if (t.name or "").startswith(layer+" · ")]
            rendered=[(c[5],c[6]) for t in traces for c in t.customdata]
            assert sorted(rendered)==sorted((r["path_start0"],r["path_end0"]) for r in d[key] if r["track"]==layer)
            assert all(math.isclose(a,360*(c[5]+c[6])/200) and math.isclose(w,360*(c[6]-c[5])/100)
                       for t in traces for a,w,c in zip(t.theta,t.width,t.customdata))
        for name in ("Graph check present","Not scanned / unavailable"):
            t=next(t for t in fig.data if t.name==name)
            assert sorted(t.theta)==[0,72,180,288]
            assert len(t.customdata)==4
        assert figure_config(d,fig,"circular")["toImageButtonOptions"]["filename"].endswith("circular_multilayer")
        assert "<html>" in fig.to_html(full_html=True,include_plotlyjs=True)
        linear=build_multilayer_data(report("Segment 1 chr8 100 149\nCycle=1;Copy_count=3;Segments=0+,1+,0-\n",
                                           fixture.GRAPH,origin=None))
        with pytest.raises(ValueError,match="reported cyclic path"):
            make_circular_multilayer_figure(linear)
    finally:
        f.doCleanups()
