"""Invented fixtures: subdivision, exact paths, branches, limits, and independent oracle."""
from copy import deepcopy
from dataclasses import replace
import random

import pytest

from genomeloom.reference_run_search import (
    ReferenceRunLimits, reconstruct_reference_runs, refinement_witness, _canonical_cycle,
)
from genomeloom.reconstruction_engine import SearchLimits, reconstruct, demo_graph, canonical_cycle
from genomeloom.topology_competition import compare_topologies
from genomeloom.ambiguity_graph import candidate_key
from validation.validate_reference_run_search import oracle, _verify_chains


def seg(name,chrom,a,b):
    return dict(id=name,chrom=chrom,start0=a,end0=b)


def edge(name,a,sa,b,sb,kind="variant"):
    return dict(id=name,a=dict(segment=a,side=sa),b=dict(segment=b,side=sb),kind=kind)


def graph(segments,junctions,chains=()):
    return dict(schema_version=1,sample="Invented",assembly="Synthetic",
                coordinate_system="0-based half-open",segments=segments,
                junctions=junctions,chains=list(chains))


def partition(prefix,chrom,n):
    segments=[seg(f"{prefix}{i}",chrom,i*10,(i+1)*10) for i in range(n)]
    edges=[edge(f"{prefix}r{i}",f"{prefix}{i}","R",f"{prefix}{i+1}","L","reference")
           for i in range(n-1)]
    return segments,edges


def tokens(rows):
    return {tuple(tuple(t) for t in r["canonical_tokens"]) for r in rows}


def check_oracle(g, limits):
    r=reconstruct_reference_runs(g,limits)
    for circular,rows,key in ((True,r["circular_candidates"],"circular_search"),
                             (False,r["open_candidates"],"open_search")):
        completed=r[key]["completed_reference_run_bound"]
        if completed:
            expected=oracle(g,replace(limits,max_reference_runs=completed),circular)
            assert expected is not None
            assert expected==tokens([c for c in rows if c["reference_run_occurrences"]<=completed])
    return r


def test_partition_invariant_simple_circle_and_witness():
    n=40
    coarse=graph([seg("A","chr1",0,n*10)],[edge("cycle","A","R","A","L")])
    ss,jj=partition("A","chr1",n)
    fine=graph(ss,jj+[edge("cycle",f"A{n-1}","R","A0","L")])
    old=reconstruct(coarse)["candidates"][0]
    assert reconstruct(fine)["n_candidates"]==0
    limits=ReferenceRunLimits(1)
    original=deepcopy(fine)
    r=check_oracle(fine,limits)
    assert r["source_graph"]==fine==original
    assert len(r["circular_candidates"])==1
    c=r["circular_candidates"][0]
    assert candidate_key(c,True)==candidate_key(old,True)
    assert c["fragment_occurrences"]==n and c["reference_run_occurrences"]==1
    assert len(c["junction_multiplicities"])==n
    w=refinement_witness(old,fine,limits,circular=True,enumeration=tokens([c]))
    assert w["feasible"] and w["emitted"] and w["reconstructed_atom_occurrences"]==n
    assert r["n_open_candidates"]==0


def test_partition_invariant_open_with_exposed_endpoints():
    n=10
    coarse=graph([seg("A","chr1",0,n*10),seg("B","chr2",0,n*10)],
                 [edge("fuse","A","R","B","L")])
    a,ar=partition("A","chr1",n);b,br=partition("B","chr2",n)
    fine=graph(a+b,ar+br+[edge("fuse","A9","R","B0","L")])
    old=compare_topologies(reconstruct(coarse))["open_candidates"][0]
    assert compare_topologies(reconstruct(fine))["n_open_candidates"]==0
    r=check_oracle(fine,ReferenceRunLimits(2))
    assert r["n_circular_candidates"]==0 and r["n_open_candidates"]==1
    c=r["open_candidates"][0]
    assert c["fragment_occurrences"]==20 and c["reference_run_occurrences"]==2
    assert candidate_key(old,False)==candidate_key(c,False)
    assert c["fragments"][-1]["outgoing_junction"] is None
    assert {c["start_port"]["chrom"],c["end_port"]["chrom"]}=={"chr1","chr2"}
    assert check_oracle(fine,ReferenceRunLimits(1))["n_open_candidates"]==0


def test_missing_reference_transition_is_not_inferred():
    ss,jj=partition("A","chr1",5)
    coarse=graph([seg("A","chr1",0,50)],[edge("cycle","A","R","A","L")])
    broken=graph(ss,jj[:2]+jj[3:]+[edge("cycle","A4","R","A0","L")])
    old=reconstruct(coarse)["candidates"][0]
    w=refinement_witness(old,broken,ReferenceRunLimits(1),circular=True)
    assert not w["feasible"] and w["status"]=="Required_transition_not_declared"
    r=check_oracle(broken,ReferenceRunLimits(4))
    assert r["n_circular_candidates"]==0


def test_open_end_must_remain_exposed():
    a=graph([seg("A","chr1",0,10),seg("B","chr2",0,10)],[edge("AB","A","R","B","L")])
    old=compare_topologies(reconstruct(a))["open_candidates"][0]
    b=deepcopy(a)
    b["junctions"].append(edge("BA","B","R","A","L"))
    w=refinement_witness(old,b,ReferenceRunLimits(3),circular=False)
    assert w["status"]=="Original_open_end_no_longer_exposed"


def test_internal_variant_branch_reference_choice_and_chain():
    g=graph([seg("A","chr1",0,10),seg("B","chr1",10,20),seg("C","chr2",0,10)],
        [edge("ref","A","R","B","L","reference"),edge("close","B","R","A","L"),
         edge("AC","A","R","C","L"),edge("CB","C","R","B","L")],
        [dict(id="read",segments=["A+","C+","B+"],junctions=["AC","CB"])])
    r=check_oracle(g,ReferenceRunLimits(3))
    assert {c["reference_run_occurrences"] for c in r["circular_candidates"]}=={1,3}
    assert r["chain_comparison"]["status"]=="Compared_explored_candidates"
    assert _verify_chains(r)=="PASS"
    assert len(r["chain_comparison"]["assignments"][0]["circular_ids"])==1
    assert r["full_lap_embedding"]=="Not_assessed_in_this_experimental_report"
    assert r["physical_localisation"]=="Not_assessed"


def test_periodic_laps_and_repeat_bounds():
    g=graph([seg("A","chr1",0,10),seg("B","chr1",10,20),seg("C","chr1",20,30)],
            [edge("left","A","R","B","L","reference"),edge("right","B","R","C","L","reference"),
             edge("loop","B","R","B","L")])
    r=check_oracle(g,ReferenceRunLimits(5,3))
    assert r["n_circular_candidates"]==1 and r["n_open_candidates"]==2
    assert {c["reference_run_occurrences"] for c in r["open_candidates"]}=={2,3}
    q=check_oracle(g,ReferenceRunLimits(5,1))
    assert q["n_circular_candidates"]==1 and q["n_open_candidates"]==0
    w=refinement_witness(r["open_candidates"][0],g,ReferenceRunLimits(5,1),circular=False)
    assert w["status"]=="Atom_multiplicity_limit"


def test_candidate_and_expansion_limits_layered():
    g=demo_graph()
    r=check_oracle(g,ReferenceRunLimits(5,3,max_candidates=2))
    assert r["circular_search"]["stop_reason"]=="Candidate_limit"
    assert r["circular_search"]["completed_reference_run_bound"]>=2
    assert {c["reference_run_occurrences"] for c in r["circular_candidates"]}=={2}
    q=reconstruct_reference_runs(g,ReferenceRunLimits(5,3,max_expansions=1))
    assert q["circular_search"]["stop_reason"]=="Expansion_limit"
    assert q["circular_search"]["expansions"]==1
    assert not q["both_searches_complete_within_bounds"]
    assert oracle(g,ReferenceRunLimits(5),True,max_edges=1) is None


def test_partial_enumeration_distinct_from_feasibility():
    g=demo_graph()
    old=reconstruct(g,SearchLimits(8,3))["candidates"]
    search=reconstruct_reference_runs(g,ReferenceRunLimits(5,3,max_candidates=1))
    rows=[refinement_witness(c,g,ReferenceRunLimits(5),circular=True,
                             enumeration=tokens(search["circular_candidates"])) for c in old]
    assert any(w["feasible"] and not w["emitted"] for w in rows)


def test_same_port_foldback_and_reference_only():
    g=graph([seg("A","chr1",0,10),seg("B","chr1",10,20)],
            [edge("ref","A","R","B","L","reference"),
             edge("foldback","B","R","B","R")])
    r=check_oracle(g,ReferenceRunLimits(4,3))
    assert r["n_open_candidates"]==1
    assert r["open_candidates"][0]["reference_run_occurrences"]==2
    g["junctions"].pop()
    r=check_oracle(g,ReferenceRunLimits(4))
    assert r["n_circular_candidates"]==r["n_open_candidates"]==0


def test_native_canonicalization_unchanged():
    states=(("z","-"),("b","+"),("A","-"),("b","+"))
    edges=("J0","J1","J2","J3")
    assert _canonical_cycle(states,edges)==canonical_cycle(states,edges)


def test_random_small_graphs_against_independent_oracle():
    rng=random.Random(2221)
    ss=[seg("A","chr1",0,10),seg("B","chr1",10,20),seg("C","chr2",0,10)]
    ports=[(s["id"],d) for s in ss for d in ("L","R")]
    pairs=[(a,b) for i,a in enumerate(ports) for b in ports[i:]]
    for _ in range(25):
        chosen=rng.sample(pairs,5)
        js=[edge(f"J{i}",*a,*b,"reference" if set((a,b))=={("A","R"),("B","L")} else "variant")
            for i,(a,b) in enumerate(chosen)]
        check_oracle(graph(ss,js),ReferenceRunLimits(3,2))


@pytest.mark.parametrize("limits",[ReferenceRunLimits(0),ReferenceRunLimits(33),
                                   ReferenceRunLimits(4,0),ReferenceRunLimits(4,3,501)])
def test_invalid_limits(limits):
    with pytest.raises(ValueError):
        reconstruct_reference_runs(demo_graph(),limits)


def test_collinear_variant_is_not_a_reference_edge():
    g=graph([seg("A","chr1",0,10),seg("B","chr1",10,20)],
            [edge("declared_variant","A","R","B","L")])
    r=check_oracle(g,ReferenceRunLimits(2))
    assert r["n_open_candidates"]==1
    assert r["open_candidates"][0]["reference_run_occurrences"]==2
    assert check_oracle(g,ReferenceRunLimits(1))["n_open_candidates"]==0


def test_chain_cap_never_returns_partial_matches(monkeypatch):
    import genomeloom.reference_run_search as rr
    monkeypatch.setattr(rr,"MAX_CHAIN_WORK",1)
    r=rr.reconstruct_reference_runs(demo_graph(),rr.ReferenceRunLimits(4))
    assert r["chain_comparison"]["status"]=="Not_assessed_work_limit"
    assert all(x["circular_ids"] is None and x["open_ids"] is None
               for x in r["chain_comparison"]["assignments"])
    assert all(c["chain_compatibility"]["matched_chain_ids"] is None
               for c in r["circular_candidates"]+r["open_candidates"])
