"""Presentation-only regression checks for the compact generated figure."""
from copy import deepcopy
import io
import json

import pytest

from genomeloom.path_annotations import parse_features, project_generated_features
from genomeloom.reconstruction_engine import SearchLimits, demo_graph, reconstruct


def fixture():
    return reconstruct(demo_graph(),SearchLimits(4,2))


@pytest.mark.parametrize("circular",[True,False])
def test_identity_title_is_optional_and_geometry_unchanged(circular):
    pytest.importorskip("plotly")
    from genomeloom.reconstruction_plot import make_generated_candidate_figure
    c=fixture()["candidates"][0]
    saved=deepcopy(c)
    plain=make_generated_candidate_figure(c,circular=circular)
    named=make_generated_candidate_figure(c,circular=circular,title_sample="COLO320DM",
                                         title_assembly="GRCh37")
    assert "COLO320DM" in named.layout.title.text
    assert "GRCh37" in named.layout.title.text
    assert c["id"] in named.layout.title.text
    assert c["id"] not in plain.layout.title.text
    assert named.to_plotly_json()["data"] == plain.to_plotly_json()["data"]
    assert c==saved
    assert named.layout.margin.t>plain.layout.margin.t
    assert named.layout.height-named.layout.margin.t-named.layout.margin.b == (
        plain.layout.height-plain.layout.margin.t-plain.layout.margin.b)
    invented=make_generated_candidate_figure(c,circular=circular,invented_kind="Invented BAM")
    assert "Invented BAM" in invented.layout.title.text


def test_legend_wraps_with_reserved_space_and_full_gene_hover():
    pytest.importorskip("plotly")
    from genomeloom.reconstruction_plot import make_generated_candidate_figure
    c=fixture()["candidates"][0]
    f=c["fragments"][0]
    names=["PVT1","CASC8","ASAP1","VeryLongGeneAnnotationName012345","Gene5","Gene6"]
    features=parse_features(io.StringIO("".join(
        f'{f["chromosome"]}\t{f["start0"]+i}\t{f["start0"]+i+10}\t{name}\t0\t+\n'
        for i,name in enumerate(names))),"BED","Genes")
    _,pieces,_=project_generated_features(c,features,path_assembly="Synthetic",annotation_assembly="Synthetic")
    plain=make_generated_candidate_figure(c)
    annotated=make_generated_candidate_figure(c,gene_pieces=pieces)
    for fig in (plain,annotated):
        m=fig.layout.margin
        assert fig.layout.height-m.t-m.b==600
        assert fig.layout.polar.radialaxis.range==(0,1.27)
        assert fig.layout.legend.entrywidth>=250
        assert fig.layout.legend.entrywidthmode=="pixels"
        assert fig.layout.legend.xanchor=="center"
        assert fig.layout.legend.font.family=="Arial, sans-serif"
        n=sum(t.showlegend is not False for t in fig.data)
        assert m.b>=24*((n+1)//2)+30
    assert annotated.layout.margin.b>plain.layout.margin.b
    long=next(t for t in annotated.data if (t.name or "").startswith("Gene") and "VeryLong" in t.name)
    assert "…" in long.name
    assert names[3] in long.text[0]
    assert len([t for t in annotated.data if (t.name or "").startswith("Gene ") and t.type=="barpolar"])==6


def test_toggle_identity_in_candidate_view():
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest
    report=fixture()
    code=("import json\nfrom genomeloom.reconstruction_view import _results\n"
          f"_results(json.loads({json.dumps(report)!r}), 'identity_fixture')")
    at=AppTest.from_string(code,default_timeout=30).run()
    assert not at.error and not at.exception
    toggle=at.checkbox(key="independent_identity_title_identity_fixture")
    assert toggle.value
    selected=at.selectbox(key="independent_candidate_identity_fixture").value
    def title(at):
        return json.loads(at.get("plotly_chart")[0].proto.spec)["layout"]["title"]["text"]
    assert selected in title(at)
    toggle.uncheck().run()
    assert not at.error and not at.exception
    assert selected not in title(at)
    assert "Invented graph" in title(at)
