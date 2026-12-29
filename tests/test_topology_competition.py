"""Invented terminal walks, ambiguity, bounds and independent replay."""
from copy import deepcopy

import pytest

from genomeloom.reconstruction_engine import SearchLimits,reconstruct
from genomeloom.topology_competition import compare_topologies,canonical_open
from validation.validate_topology_competition import validate_report


def _graph(*, flanks=True, loop=True):
    segments=[dict(id="A",chrom="chr8",start0=100,end0=200,capacity=8)]
    def edge(id,a,sa,b,sb,kind):
        return dict(id=id,a=dict(segment=a,side=sa),b=dict(segment=b,side=sb),kind=kind)
    junctions=[]
    chains=[]
    if loop:
        junctions.append(edge("repeat","A","R","A","L","variant"))
        chains.append(dict(id="repeat_chain",segments=["A+","A+"],junctions=["repeat"]))
    if flanks:
        segments.extend([dict(id="L",chrom="chr8",start0=0,end0=100),
                         dict(id="R",chrom="chr8",start0=200,end0=300)])
        junctions.extend([edge("left","L","R","A","L","reference"),
                          edge("right","A","R","R","L","reference")])
        if loop:
            chains.extend([
                dict(id="flanked",segments=["L+","A+","A+","R+"],junctions=["left","repeat","right"]),
                dict(id="long_periodic",segments=["A+"]*4,junctions=["repeat"]*3),
            ])
    return dict(schema_version=1,sample="Invented",assembly="Synthetic",coordinate_system="0-based half-open",
                segments=segments,junctions=junctions,chains=chains)


def test_tandem_walk_is_explicit_linear_alternative():
    g=_graph()
    r=reconstruct(g,SearchLimits(5,3))
    original=deepcopy(r)
    result=validate_report(r)
    assert r==original
    assert result["n_circular_candidates"]==1
    assert result["n_open_candidates"]==2
    assert result["physical_localisation"]=="Not_assessed"
    assert result["both_searches_complete_within_bounds"]
    comparison=result["circular_comparison"][0]
    assert comparison["n_full_lap_open"]==2
    assert comparison["n_all_variant_types_open"]==2
    assert comparison["full_lap_not_excluded_by_fragment_and_repeat_bounds"]
    assert {p["traversal_length_bp"] for p in result["open_candidates"]}=={400,500}
    for p in result["open_candidates"]:
        assert p["start_port"]["segment"]=="L"
        assert p["end_port"]["segment"]=="R"
        assert p["fragments"][-1]["outgoing_junction"] is None
        assert p["capacity"]["known_capacity_ceiling"]==8/p["segment_multiplicities"]["A"]
        assert p["embedded_circular_ids"]==[r["candidates"][0]["id"]]
    assignments={a["chain_id"]:a["status"] for a in result["chain_comparison"]["assignments"]}
    assert assignments==dict(flanked="Open_only_within_explored_set",
                            long_periodic="Circular_only_within_explored_set",repeat_chain="Both_explored_topologies")


def test_no_exposed_ports_is_not_physical_evidence():
    r=reconstruct(_graph(flanks=False),SearchLimits(3,3))
    result=validate_report(r)
    assert result["n_circular_candidates"]==1
    assert result["n_open_candidates"]==0 and not result["exposed_ports"]
    assert result["physical_localisation"]=="Not_assessed"
    assert result["circular_comparison"][0]["status"]=="No_embedding_found_within_declared_bounds"


def test_reference_only_open_walks_excluded():
    r=reconstruct(_graph(loop=False),SearchLimits(4,3))
    result=validate_report(r)
    assert result["n_open_candidates"]==result["n_circular_candidates"]==0
    assert result["open_search"]["reference_only_skipped"]==2
    assert result["chain_comparison"]["status"]=="Not_supplied"


def test_fragment_repeat_bounds_and_truncation_are_explicit():
    result=compare_topologies(reconstruct(_graph(),SearchLimits(1,1)))
    row=result["circular_comparison"][0]
    assert row["minimum_open_occurrences_for_full_lap"]==2
    assert not row["full_lap_not_excluded_by_fragment_and_repeat_bounds"]
    result=compare_topologies(reconstruct(_graph(),SearchLimits(5,3,1)))
    assert result["n_open_candidates"]==1
    assert result["open_search"]["stop_reason"]=="Candidate_limit"
    assert not result["both_searches_complete_within_bounds"]
    limited=compare_topologies(reconstruct(_graph(),SearchLimits(5,3,300,1)))
    assert limited["open_search"]["stop_reason"]=="Expansion_limit"
    assert limited["physical_localisation"]=="Not_assessed"


def test_replay_rejects_stale_report_and_bam_graph():
    r=reconstruct(_graph(),SearchLimits(5,3))
    damaged=deepcopy(r)
    damaged["candidates"][0]["traversal_length_bp"]+=1
    with pytest.raises(ValueError,match="failed exact graph replay"):
        compare_topologies(damaged)
    damaged=deepcopy(r)
    damaged["bam_evidence"]={"graph":_graph(loop=False),"regions":[]}
    with pytest.raises(ValueError,match="differs"):
        compare_topologies(damaged)
    r["bam_evidence"]={"graph":deepcopy(r["source_graph"]),"regions":[dict(chrom="chr8",start0=0,end0=300)]}
    result=compare_topologies(r)
    assert all(p["selected_region_boundary"] for p in result["exposed_ports"])


def test_no_partial_chain_matching_on_work_limit(monkeypatch):
    import genomeloom.topology_competition as tc
    monkeypatch.setattr(tc,"MAX_CHAIN_WORK",1)
    result=compare_topologies(reconstruct(_graph(),SearchLimits(5,3)))
    assert result["chain_comparison"]["status"]=="Not_assessed_work_limit"
    assert all(a["open_ids"] is None for a in result["chain_comparison"]["assignments"])
    assert all(p["chain_compatibility"]["n_matched_chains"] is None for p in result["open_candidates"])


def test_open_reverse_equivalence_never_rotates():
    states=(("L","+"),("A","+"),("A","+"),("R","+"))
    edges=("left","repeat","right")
    tokens=canonical_open(states,edges)
    assert canonical_open(tuple((s,"-") for s,_ in reversed(states)),tuple(reversed(edges)))==tokens
    assert canonical_open(states[1:]+states[:1],edges)!=tokens


def test_open_plot_no_artificial_closure():
    pytest.importorskip("plotly")
    from genomeloom.reconstruction_plot import make_generated_candidate_figure
    p=compare_topologies(reconstruct(_graph(),SearchLimits(5,3)))["open_candidates"][0]
    fig=make_generated_candidate_figure(p,circular=False)
    assert "open graph walk" in fig.layout.title.text
    assert "Exposed graph endpoint" in [t for t in fig.data if t.type=="bar"][-1].hovertemplate
    assert tuple(fig.layout.xaxis.range)==(0,p["traversal_length_bp"])
    with pytest.raises(ValueError,match="cannot be presented"):
        make_generated_candidate_figure(p,circular=True)


def test_topology_view_explicit_opt_in():
    pytest.importorskip("streamlit")
    import json
    from streamlit.testing.v1 import AppTest
    report=reconstruct(_graph(),SearchLimits(5,3))
    code="""import json
from genomeloom.topology_competition_view import show_topology_competition
show_topology_competition(json.loads(%r), "fixture")
""" % json.dumps(report)
    at=AppTest.from_string(code,default_timeout=30).run()
    assert not at.error and not at.exception and not at.metric
    at.button(key="topology_compare_fixture").click().run()
    assert not at.error and not at.exception
    assert next(m.value for m in at.metric if m.label=="Open graph candidates")=="2"
    assert next(m.value for m in at.metric if m.label=="Circles embedded in an open walk")=="1"
    assert at.get("plotly_chart")
    assert any("Physical localisation not assessed" in w.value for w in at.warning)
