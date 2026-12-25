"""Invented regression fixtures for exact candidate family evidence review."""
from copy import deepcopy

import pytest

from genomeloom.candidate_prioritisation import (
    CandidateReview, GraphProjection, architecture_key, family_id,
)
from genomeloom.reference_run_search import ReferenceRunLimits
from genomeloom.reference_run_topology import reconstruct_and_compare_reference_runs
from validation.validate_candidate_prioritisation import independent_key, projection_oracle
from tests.test_reference_run_topology import loop_graph
from tests.test_reference_run_search import seg, edge, graph


def coarse_and_fine():
    fine=loop_graph(2)
    coarse=loop_graph(1)
    coarse["segments"][1]["end0"]=30
    coarse["segments"][2].update(start0=30,end0=40)
    return coarse,fine


def add(review,g,bound=4,scenario="strict",limit=300,evidence=None,repeats=3):
    r,c=reconstruct_and_compare_reference_runs(g,ReferenceRunLimits(bound,repeats,max_candidates=limit))
    for circular in (True,False):
        for x in r["circular_candidates" if circular else "open_candidates"]:
            assert architecture_key(x,circular)==independent_key(x,g,circular)
    i=dict(sample=g["sample"],scenario_id=scenario,indel_budget_bp=None if scenario=="strict" else 2,
           design="strict" if scenario=="strict" else "joint",max_reference_runs=bound)
    review.add(i,r,c,evidence)
    return r,c


def test_subdivision_invariance_for_both_topologies():
    coarse,fine=coarse_and_fine()
    r=CandidateReview()
    add(r,coarse);add(r,fine,scenario="A001")
    a=r.finish()
    assert len(a["families"])==3
    assert all(f["n_distinct_graphs_observed"]==2 for f in a["families"])
    assert all(f["observed_in_strict_graph"] for f in a["families"])
    assert all(b["n_observed"]==2 for b in a["bounds"])
    assert projection_oracle(r,a)["status"]=="PASS"


def test_duplicate_graph_digests_are_not_double_counted():
    g=loop_graph()
    r=CandidateReview()
    add(r,g);add(r,g,scenario="A001")
    a=r.finish()
    assert all(f["n_distinct_graphs_observed"]==1 for f in a["families"])
    assert all(f["n_scenario_bound_observations"]==2 for f in a["families"])
    assert all(b["n_distinct_graphs"]==1 for b in a["bounds"])


def test_open_and_circular_keys_never_merge():
    spans=(("chr1",0,10,"+"),("chr2",0,10,"-"))
    assert family_id("s","Synthetic",True,spans)!=family_id("s","Synthetic",False,spans)
    assert family_id("s","Synthetic",True,spans)!=family_id("t","Synthetic",True,spans)
    assert family_id("s","GRCh37",True,spans)!=family_id("s","GRCh38",True,spans)


def test_collinear_variant_is_retained_and_ordered():
    g=graph([seg("A","chr1",0,10),seg("B","chr1",10,20)],[
        edge("fuse","A","R","B","L"),edge("close","B","R","A","L")])
    r=CandidateReview(); add(r,g)
    a=r.finish()
    assert len(a["families"])==1
    assert a["families"][0]["reference_run_occurrences"]==2
    assert a["families"][0]["exact_reference_runs"]==[["chr1",0,10,"+"],["chr1",10,20,"+"]]
    assert GraphProjection(g).project((("chr1",0,20,"+"),),True,3).status=="Required_reference_transition_not_declared"


def test_bound_ineligibility_is_not_non_observation():
    g=loop_graph()
    r=CandidateReview();add(r,g,2);add(r,g,4)
    a=r.finish()
    assert any(b["outcome_counts"]=={"Reference_run_limit":1} for b in a["bounds"])
    assert all(b["n_feasible_not_observed_in_incomplete_layer"]==0 for b in a["bounds"])


def test_missing_edge_and_closed_open_endpoint_are_distinct():
    g=loop_graph()
    r=CandidateReview();add(r,g)
    x=deepcopy(g);x["junctions"]=[j for j in x["junctions"] if j["id"]!="loop"]
    add(r,x,scenario="A001")
    y=deepcopy(g);y["junctions"].append(edge("close","Z","R","A","L"))
    add(r,y,scenario="A002")
    a=r.finish()
    assert any(p["projection_status"]=="Required_variant_transition_not_declared" for p in a["projections"])
    assert any(p["projection_status"]=="Original_open_end_no_longer_exposed" for p in a["projections"])
    assert projection_oracle(r,a)["status"]=="PASS"


def test_truncated_search_not_counted_as_incompatible():
    g=loop_graph()
    r=CandidateReview();add(r,g,3);add(r,g,4,limit=1)
    a=r.finish()
    assert any(b["n_feasible_not_observed_in_incomplete_layer"] for b in a["bounds"])
    assert all(b["n_distinct_graphs"]==1 for b in a["bounds"])


def test_strict_support_separate_from_recovered_and_constraints():
    g=loop_graph(chains=[dict(id="read",segments=["B0+","B0+","B0+"],junctions=["loop","loop"])])
    evidence=dict(graph=g,junction_evidence=[dict(junction_id="loop",kind="variant",n_distinct_read_keys=5,
                  n_original_strict_read_keys=0)])
    r=CandidateReview();add(r,g,evidence=evidence,scenario="A001")
    a=r.finish()
    c=next(f for f in a["families"] if f["topology"]=="circular")
    assert c["weakest_variant_support_min"]==5 and c["weakest_strict_support_min"]==0
    assert c["matched_multi_transition_constraints_min"]==1
    assert c["n_observations_using_variant_without_strict_support"]==1
    assert c["n_observations_with_full_lap_partner"]==1
    assert c["dosage_status"]=="Not_assessed"


def test_missing_feasible_candidate_in_complete_layer_is_rejected():
    g=loop_graph()
    review=CandidateReview();add(review,g,3);add(review,g,4)
    k=next(k for k in review.by_graph_bound if k[-2:]==(4,True))
    found,complete,status,limits=review.by_graph_bound[k]
    review.by_graph_bound[k]=({},complete,status,limits)
    with pytest.raises(ValueError,match="completed search layer"):
        review.finish()


def test_duplicate_scenario_rejected():
    g=loop_graph()
    r=CandidateReview();add(r,g)
    with pytest.raises(ValueError,match="Duplicate"):
        add(r,g)


def test_explicit_work_guards_refuse_partial_output():
    r=CandidateReview(max_observations=1)
    with pytest.raises(ValueError,match="observation limit"):
        add(r,loop_graph())
    r=CandidateReview(max_family_graph_pairs=1);add(r,loop_graph())
    with pytest.raises(ValueError,match="projection limit"):
        r.finish()


def test_review_does_not_prefer_absence_of_open_partner():
    r=CandidateReview();add(r,loop_graph())
    a=r.finish()
    # Independent order maintained for each topology; opposite topology
    # compatibility is recorded, not inserted into sorting criteria.
    assert sorted(f["review_order"] for f in a["families"] if f["topology"]=="open")==[1,2]
    assert [f["review_order"] for f in a["families"] if f["topology"]=="circular"]==[1]
