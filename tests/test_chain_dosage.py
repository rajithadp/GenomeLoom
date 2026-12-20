"""Invented chain-conditioned allocations and real API/graph integration."""
from copy import deepcopy
import json

import numpy as np
import pytest

pytest.importorskip("scipy")

from genomeloom.chain_dosage import _allocate, chain_aware_allocation
from genomeloom.relative_dosage import relative_dosage_from_counts
from genomeloom.reconstruction_engine import reconstruct, SearchLimits
from test_relative_dosage import _fixture


def core(depths, columns, matches, *, depth_fraction=1.,chain_fraction=1.,counts=None,
         comparison="Compared_explored_candidates",transitions=None):
    assessed=[dict(segment_id=f"S{i}",relative_depth=d,length_bp=1000) for i,d in enumerate(depths)]
    candidates=[dict(candidate_id=f"P{i}",topology="Circular" if i%2==0 else "Open",
                     capacity_status="All_segments_assessed" if any(v) else "Not_assessed")
                for i,v in enumerate(columns)]
    A=np.array(columns,dtype=int).T
    rows=[]
    for i,ids in enumerate(matches):
        rows.append(dict(chain_id=f"C{i}",n_distinct_read_keys=counts[i] if counts else 2,
                         n_transitions=transitions[i] if transitions else 1,
                         circular_ids=[f"P{j}" for j in ids if j%2==0],
                         open_ids=[f"P{j}" for j in ids if j%2==1]))
    return _allocate(assessed,candidates,A,rows,comparison,depth_fraction,chain_fraction)


def test_same_depth_profile_distinguished_by_ordered_compatibility():
    r=core([10],[[1],[1]],[[0],[1]],transitions=[2,2])
    assert r["n_distinct_depth_chain_profiles"]==2
    assert r["n_multi_transition_objective_chains"]==2
    assert r["maximum_common_ceiling_fraction"]==pytest.approx(.5)
    assert r["maximum_depth_allocated_fraction"]==pytest.approx(1)
    assert [v["depth_only_minimum"] for v in r["chains"]]==pytest.approx([0,0])
    assert [v["chain_conditional_minimum"] for v in r["chains"]]==pytest.approx([5,5])
    assert [v["maximum"] for v in r["candidate_ranges"]]==pytest.approx([5,5])


def test_depth_floor_can_limit_common_chain_objective():
    r=core([10,10],[[1,1],[1,0]],[[0],[1]],depth_fraction=.9)
    assert r["maximum_common_ceiling_fraction"]==pytest.approx(.2)
    assert r["example_allocated_fraction"]==pytest.approx(.9)
    assert [v["minimum"] for v in r["candidate_ranges"]]==pytest.approx([8,2])


def test_pool_only_same_depth_and_chain_profile():
    r=core([10],[[1],[1],[1]],[[0,1],[2]])
    assert r["n_distinct_depth_chain_profiles"]==2
    assert r["maximum_common_ceiling_fraction"]==pytest.approx(.5)
    assert [v["minimum_sum"] for v in r["group_ranges"]]==pytest.approx([5,5])
    assert [v["minimum"] for v in r["candidate_ranges"]]==pytest.approx([0,0,5])
    assert [v["maximum"] for v in r["candidate_ranges"]]==pytest.approx([5,5,5])


def test_counts_descriptive_and_shared_compatibility_not_conserved_read_mass():
    a=core([10],[[1],[1]],[[0],[0],[1]],counts=[1,1,1])
    b=core([10],[[1],[1]],[[0],[0],[1]],counts=[99,15,2])
    assert a["maximum_common_ceiling_fraction"]==b["maximum_common_ceiling_fraction"]==pytest.approx(.5)
    assert [v["maximum"] for v in a["candidate_ranges"]]==[v["maximum"] for v in b["candidate_ranges"]]


def test_missing_unassessed_and_zero_capacity_chains_retained():
    r=core([10,0],[[1,0],[0,0],[0,1]],[[0],[],[1],[2]])
    assert [c["status"] for c in r["chains"]]==["Included","No_matching_explored_candidate",
                                               "No_matching_assessed_candidate","Zero_or_numerically_small_ceiling"]
    assert r["n_objective_chains"]==1
    assert r["maximum_common_ceiling_fraction"]==pytest.approx(1)
    assert next(v for v in r["candidate_ranges"] if v["candidate_id"]=="P1")["maximum"] is None
    r=core([0],[[1]],[[0]])
    assert r["status"]=="No_positive_capacity_chain"
    assert r["maximum_common_ceiling_fraction"] is None
    assert r["candidate_ranges"][0]["maximum"] is None


def test_work_limit_not_treated_as_negative_chain_evidence():
    r=core([10],[[1]],[[0]],comparison="Not_assessed_work_limit")
    assert r["status"]=="Compatibility_not_assessed"
    assert r["chains"][0]["status"]=="Not_assessed_compatibility_work_limit"
    assert r["maximum_common_ceiling_fraction"] is None


def test_range_budget_and_invalid_settings(monkeypatch):
    from genomeloom import chain_dosage
    monkeypatch.setattr(chain_dosage,"MAX_RANGE_GROUPS",1)
    r=core([10],[[1],[1]],[[0],[1]])
    assert r["maximum_common_ceiling_fraction"]==pytest.approx(.5)
    assert r["range_status"]=="Not_computed_group_budget"
    assert all(v["maximum"] is None for v in r["candidate_ranges"])
    with pytest.raises(ValueError):
        core([10],[[1]],[[0]],depth_fraction=.5)


def graph_fixture():
    old,d,m=_fixture()
    g=deepcopy(old["source_graph"])
    g["chains"]=[dict(id="Short",segments=["A+","A+"],junctions=["loop"]),
                 dict(id="Long",segments=["A+"]*4,junctions=["loop"]*3)]
    report=reconstruct(g,SearchLimits(5,3))
    report["bam_evidence"]=dict(old["bam_evidence"],graph=g,chain_evidence=[
        dict(chain_id=c["id"],segments=c["segments"],junctions=c["junctions"],
             n_transitions=len(c["junctions"]),n_distinct_read_keys=2) for c in g["chains"]])
    dosage=relative_dosage_from_counts(report,d,dict(m,graph_sha256=report["graph_sha256"]))
    return report,dosage


def test_real_api_replays_orientation_aware_multitransition_chain():
    report,dosage=graph_fixture()
    old=deepcopy(report),deepcopy(dosage)
    r=chain_aware_allocation(report,dosage,depth_fraction=.9)
    assert (report,dosage)==old
    chains={c["chain_id"]:c for c in r["model"]["chains"]}
    assert chains["Long"]["circular_ids"] and not chains["Long"]["open_ids"]
    assert chains["Short"]["circular_ids"] and chains["Short"]["open_ids"]
    assert r["model"]["n_multi_transition_chains"]==1
    assert json.loads(json.dumps(r,allow_nan=False))==r


def test_refuse_tampered_graph_dosage_or_chain_evidence():
    report,dosage=graph_fixture()
    bad=deepcopy(dosage)
    bad["source"]["bam_header_sha256"]="wrong"
    with pytest.raises(ValueError,match="BAM source"):
        chain_aware_allocation(report,bad)
    bad=deepcopy(report)
    bad["bam_evidence"]["chain_evidence"][0]["junctions"]=["bad"]
    with pytest.raises(ValueError,match="geometry"):
        chain_aware_allocation(bad,dosage)


def test_opt_in_view():
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest
    report,dosage=graph_fixture()
    at=AppTest.from_string("import json\nfrom genomeloom.chain_dosage_view import show_chain_dosage\n"
        "show_chain_dosage(json.loads(%r),json.loads(%r),'fixture')"%(json.dumps(report),json.dumps(dosage))).run()
    assert not at.error and not at.exception and not at.dataframe
    at.button(key="chain_dosage_run_fixture").click().run()
    assert not at.error and not at.exception
    assert len(at.metric)==3 and len(at.dataframe)>=2
    at.number_input(key="chain_depth_fraction_fixture").set_value(95).run()
    assert not at.exception and not at.dataframe
